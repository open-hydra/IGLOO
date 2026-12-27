!> MPI infrastructure for IGLOO: particle-striped ownership, accumulator reduction and rank-tagged
!  output. Every routine is a no-op or an identity in a build without USE_MPI.
module IGLOO_Mod_MPI
#ifdef USE_MPI
  use mpi
#endif
  use, intrinsic :: iso_fortran_env, only: R8 => real64, I8 => int64
  use IGLOO_data_block, only: obj_sourceblock, obj_eulerblock, obj_wallblock

  implicit none
  private

  !> Public state (serial defaults).
  integer, public :: mpi_rank_   = 0
  integer, public :: mpi_size_   = 1
  logical, public :: mpi_is_root = .true.

  public :: mpi_init_env, mpi_finalize_env, mpi_barrier_env
  public :: mpi_abort_all, check_mpi_error, stop_text
  public :: owns_particle
  interface owns_particle
    module procedure owns_particle4, owns_particle8
  end interface owns_particle
  public :: rank_suffix
  public :: mpi_ordered_sum_r8_array, mpi_bcast_r8_array, mpi_bcast_orion, mpi_bcast_i4
  public :: mpi_allreduce_sum_i4_array, mpi_allreduce_max_i4_array, mpi_gather_i8, mpi_allgatherv_r8, mpi_alltoallv_r8
  public :: reduce_accumulators
  public :: mpi_compare_root_r8_array
  public :: store_block_owner, check_block_owner, block_mode, owns_block, block_owner_of
  public :: mpi_allreduce_max_r8_array, mpi_allreduce_min_r8_array, mpi_allreduce_sum_i8_array
  public :: mpi_sum_wall
  public :: region_fail, region_failed, region_fail_check

  !> Block mode (set_block_owner): the rank of each block; unallocated without a map.
  integer, allocatable :: blockOwner(:)

  !> First fatal error raised inside a parcel loop under MPI, reported after the loop joins.
  logical            :: regionFailed = .false.
  logical            :: regionMsgSet = .false.
  character(len=256) :: regionMsg = ''

  !> Chunk size of array reductions (MPI counts are int32).
  integer, parameter :: MAX_CHUNK = 16777216
  !> Chunk of the rank-ordered sum (8 MiB per message) and its message tag.
  integer, parameter :: SUM_CHUNK = 1048576, TAG_SUM = 7101

contains

  !> Initialises MPI (driver only); idempotent when a parent already initialised it.
  subroutine mpi_init_env()
#ifdef USE_MPI
    integer :: ierr, provided
    logical :: already

    call MPI_Initialized(already, ierr)
    call check_mpi_error(ierr)
    if (.not. already) then
      !> MPI_THREAD_FUNNELED: every MPI call is made by the master thread outside the OMP regions.
      call MPI_INIT_THREAD(MPI_THREAD_FUNNELED, provided, ierr)
      call check_mpi_error(ierr)
      if (provided < MPI_THREAD_FUNNELED) then
        write(*,'(A)') ' [IGLOO::MPI] ERROR: MPI does not provide MPI_THREAD_FUNNELED'
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
      endif
    endif
    call MPI_COMM_RANK(MPI_COMM_WORLD, mpi_rank_, ierr); call check_mpi_error(ierr)
    call MPI_COMM_SIZE(MPI_COMM_WORLD, mpi_size_, ierr); call check_mpi_error(ierr)
    mpi_is_root = (mpi_rank_ == 0)
#else
    mpi_rank_   = 0
    mpi_size_   = 1
    mpi_is_root = .true.
#endif
  end subroutine mpi_init_env


  !> Finalises MPI (driver only).
  subroutine mpi_finalize_env()
#ifdef USE_MPI
    integer :: ierr
    call MPI_BARRIER(MPI_COMM_WORLD, ierr)
    call MPI_FINALIZE(ierr)
#endif
  end subroutine mpi_finalize_env


  !> The owner map of obj_IGLOO%set_block_owner, as given (check_block_owner checks it at set-up).
  subroutine store_block_owner(owner)
    integer, intent(in) :: owner(:)
    blockOwner = owner
  end subroutine store_block_owner


  !> At set-up, the mesh's block count nb known: the map holds nb ranks in 0..mpi_size_-1, the same on every rank as on
  !  rank 0 (collective at several ranks; every rank stops on a bad map or on a map some ranks were not given).
  subroutine check_block_owner(nb)
    integer, intent(in) :: nb
    integer, allocatable :: root(:)
    integer :: n(1)
    character(len=160) :: msg
    !> a map on some ranks only: every rank stops
    if (mpi_size_ > 1) then
      n = [merge(1, 0, allocated(blockOwner))]
      call mpi_allreduce_sum_i4_array(n, 1)
      if (n(1) > 0 .and. n(1) < mpi_size_) &
        call mpi_abort_all('IGLOO: set_block_owner: some ranks were given an owner map, others none')
    endif
    if (.not. allocated(blockOwner)) return
    if (size(blockOwner) /= nb) then
      write(msg, '(A,I0,A,I0,A)') 'IGLOO: set_block_owner: ', size(blockOwner), ' owners for a mesh of ', nb, ' blocks'
      call mpi_abort_all(trim(msg))
    endif
    if (any(blockOwner < 0 .or. blockOwner >= mpi_size_)) &
      call mpi_abort_all('IGLOO: set_block_owner: an owner is not a rank of this run (0 to the rank count - 1)')
    root = blockOwner
    n = [0]
    call mpi_bcast_i4(root, nb)
    if (any(root /= blockOwner)) n = [1]
    call mpi_allreduce_sum_i4_array(n, 1)
    if (n(1) > 0) call mpi_abort_all('IGLOO: set_block_owner: the ranks were given different owner maps')
  end subroutine check_block_owner


  !> An owner map is set and the run is decomposed: block mode.
  logical function block_mode()
    block_mode = allocated(blockOwner) .and. mpi_size_ > 1
  end function block_mode


  !> Block b is integrated on this rank: always without a map or at one rank.
  pure logical function owns_block(b)
    integer, intent(in) :: b
    owns_block = .true.
    if (.not. allocated(blockOwner) .or. mpi_size_ <= 1) return
    !> no block (a parcel no cell holds): rank 0's
    if (b < 1) then
      owns_block = mpi_rank_ == 0
      return
    endif
    owns_block = blockOwner(b) == mpi_rank_
  end function owns_block


  !> The rank that integrates block b: this rank without a map or at one rank; rank 0 for b < 1.
  pure integer function block_owner_of(b)
    integer, intent(in) :: b
    block_owner_of = mpi_rank_
    if (.not. allocated(blockOwner) .or. mpi_size_ <= 1) return
    block_owner_of = 0
    if (b >= 1) block_owner_of = blockOwner(b)
  end function block_owner_of


  !> In-place broadcast of an integer array from rank 0.
  subroutine mpi_bcast_i4(arr, n)
    integer, intent(in)    :: n
    integer, intent(inout) :: arr(*)
#ifdef USE_MPI
    integer :: ierr
    if (mpi_size_ <= 1 .or. n <= 0) return
    call MPI_BCAST(arr, n, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_bcast_i4


  !> In-place allreduce MAX over a real(R8) array (exact: a maximum does not depend on the order).
  subroutine mpi_allreduce_max_r8_array(arr, n)
    integer,  intent(in)    :: n
    real(R8), intent(inout) :: arr(*)
#ifdef USE_MPI
    integer :: ierr, i0, cnt
    if (mpi_size_ <= 1 .or. n <= 0) return
    i0 = 1
    do while (i0 <= n)
      cnt = min(MAX_CHUNK, n - i0 + 1)
      call MPI_ALLREDUCE(MPI_IN_PLACE, arr(i0), cnt, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
      call check_mpi_error(ierr)
      i0 = i0 + cnt
    enddo
#endif
  end subroutine mpi_allreduce_max_r8_array


  !> In-place allreduce MIN over a real(R8) array (exact).
  subroutine mpi_allreduce_min_r8_array(arr, n)
    integer,  intent(in)    :: n
    real(R8), intent(inout) :: arr(*)
#ifdef USE_MPI
    integer :: ierr, i0, cnt
    if (mpi_size_ <= 1 .or. n <= 0) return
    i0 = 1
    do while (i0 <= n)
      cnt = min(MAX_CHUNK, n - i0 + 1)
      call MPI_ALLREDUCE(MPI_IN_PLACE, arr(i0), cnt, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, ierr)
      call check_mpi_error(ierr)
      i0 = i0 + cnt
    enddo
#endif
  end subroutine mpi_allreduce_min_r8_array


  !> Block mode, time-accurate: a wall window's sums of every rank, in rank order, on every rank (the faces with wall
  !  sums are the same on every rank: the erosion set-up reads the replicated bc file). Collective.
  subroutine mpi_sum_wall(w)
    type(obj_wallblock), intent(inout) :: w(:)
    integer :: b, f
    if (mpi_size_ <= 1) return
    do b = 1, size(w)
      do f = 1, 6
        if (w(b)%on(f)) call mpi_ordered_sum_r8_array(w(b)%face(f)%acc, size(w(b)%face(f)%acc))
      enddo
    enddo
  end subroutine mpi_sum_wall


  !> In-place allreduce SUM over an int64 array (exact).
  subroutine mpi_allreduce_sum_i8_array(arr, n)
    integer,     intent(in)    :: n
    integer(I8), intent(inout) :: arr(*)
#ifdef USE_MPI
    integer :: ierr
    if (mpi_size_ <= 1 .or. n <= 0) return
    call MPI_ALLREDUCE(MPI_IN_PLACE, arr, n, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_allreduce_sum_i8_array


  !> Barrier over all ranks; no-op at one rank.
  subroutine mpi_barrier_env()
#ifdef USE_MPI
    integer :: ierr
    if (mpi_size_ <= 1) return
    call MPI_BARRIER(MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_barrier_env


  !> Ownership predicate: the parcel of within-group ID ip (a birth: its index) belongs to rank mod(ip-1, mpi_size_).
  pure logical function owns_particle4(ip)
    integer, intent(in) :: ip

    if (mpi_size_ <= 1) then
      owns_particle4 = .true.
    else
      owns_particle4 = (mod(ip - 1, mpi_size_) == mpi_rank_)
    endif
  end function owns_particle4


  !> owns_particle of an int64 parcel ID.
  pure logical function owns_particle8(ip)
    integer(I8), intent(in) :: ip

    if (mpi_size_ <= 1) then
      owns_particle8 = .true.
    else
      owns_particle8 = (mod(ip - 1_I8, int(mpi_size_, I8)) == int(mpi_rank_, I8))
    endif
  end function owns_particle8


  !> Per-rank output shard marker '.rank<r>' (empty at one rank), appended after the sweep tag.
  function rank_suffix() result(sfx)
    character(len=:), allocatable :: sfx
    character(len=16) :: buf

    if (mpi_size_ <= 1) then
      sfx = ''
    else
      write(buf,'(A,I0)') '.rank', mpi_rank_
      sfx = trim(buf)
    endif
  end function rank_suffix


  !> In-place cross-rank SUM over a real(R8) array in rank order, ((v0 + v1) + v2) + ...: rank r
  !  receives the sum of ranks 0..r-1, adds its own part and passes it on; the last rank's total is
  !  broadcast. The same bits on every rank, for every rank placement and collective algorithm.
  subroutine mpi_ordered_sum_r8_array(arr, n)
    integer,  intent(in)    :: n
    !> Assumed-size: callers pass whole (contiguous) accumulator arrays.
    real(R8), intent(inout) :: arr(*)
#ifdef USE_MPI
    real(R8), allocatable :: part(:)
    integer :: ierr, i0, cnt, last
    if (mpi_size_ <= 1 .or. n <= 0) return
    last = mpi_size_ - 1
    allocate(part(min(SUM_CHUNK, n)))
    i0 = 1
    do while (i0 <= n)
      cnt = min(SUM_CHUNK, n - i0 + 1)
      if (mpi_rank_ > 0) then
        call MPI_RECV(part, cnt, MPI_DOUBLE_PRECISION, mpi_rank_-1, TAG_SUM, MPI_COMM_WORLD, &
                      MPI_STATUS_IGNORE, ierr)
        call check_mpi_error(ierr)
        arr(i0:i0+cnt-1) = part(1:cnt) + arr(i0:i0+cnt-1)
      endif
      if (mpi_rank_ < last) then
        call MPI_SEND(arr(i0), cnt, MPI_DOUBLE_PRECISION, mpi_rank_+1, TAG_SUM, MPI_COMM_WORLD, ierr)
        call check_mpi_error(ierr)
      endif
      i0 = i0 + cnt
    enddo
    deallocate(part)
    call mpi_bcast_r8_array(arr, n, last)
#endif
  end subroutine mpi_ordered_sum_r8_array


  !> In-place broadcast of a real(R8) array from rank `root`, chunked against int32 count overflow.
  subroutine mpi_bcast_r8_array(arr, n, root)
    integer,  intent(in)    :: n, root
    real(R8), intent(inout) :: arr(*)
#ifdef USE_MPI
    integer :: ierr, i0, cnt
    if (mpi_size_ <= 1 .or. n <= 0) return
    i0 = 1
    do while (i0 <= n)
      cnt = min(MAX_CHUNK, n - i0 + 1)
      call MPI_BCAST(arr(i0), cnt, MPI_DOUBLE_PRECISION, root, MPI_COMM_WORLD, ierr)
      call check_mpi_error(ierr)
      i0 = i0 + cnt
    enddo
#endif
  end subroutine mpi_bcast_r8_array


  !> Every rank's arr(1:n) against rank 0's, bit for bit (a NaN's payload and the sign of zero count): nd, the same on
  !  every rank, the (rank, element) pairs that differ; -1 when n is not the same on every rank. Collective.
  subroutine mpi_compare_root_r8_array(arr, n, nd)
    integer,  intent(in)  :: n
    real(R8), intent(in)  :: arr(*)
    integer,  intent(out) :: nd
    real(R8), allocatable :: ref(:)
    integer :: k(2), d(1)
    nd = 0
    if (mpi_size_ <= 1) return
    k = [n, -n]
    call mpi_allreduce_max_i4_array(k, 2)
    if (k(1) /= -k(2)) then
      nd = -1
      return
    endif
    if (n <= 0) return
    allocate(ref(n))
    ref = arr(1:n)
    call mpi_bcast_r8_array(ref, n, 0)
    d(1) = count(transfer(ref, 0_I8, n) /= transfer(arr(1:n), 0_I8, n))
    call mpi_allreduce_sum_i4_array(d, 1)
    nd = d(1)
  end subroutine mpi_compare_root_r8_array


  !> Gives every rank rank 0's gas/mesh field: variable names, solution time, data location (the
  !  reader sets it) and, per block, name, dimensions, mesh and variables with their bounds. No-op at
  !  one rank.
  subroutine mpi_bcast_orion(orion)
    use Lib_ORION_data, only: orion_data
    type(orion_data), intent(inout) :: orion
#ifdef USE_MPI
    integer :: hdr(5), dims(21), ierr, b
    if (mpi_size_ <= 1) return
    hdr = 0
    if (mpi_is_root) then
      if (allocated(orion%varnames)) hdr(1:2) = [1, size(orion%varnames)]
      if (allocated(orion%block))    hdr(3:4) = [1, size(orion%block)]
      if (orion%tec%node)            hdr(5)   = 1
    endif
    call MPI_BCAST(hdr, size(hdr), MPI_INTEGER, 0, MPI_COMM_WORLD, ierr); call check_mpi_error(ierr)
    orion%tec%node = (hdr(5) == 1)
    if (hdr(1) == 1) then
      if (.not. mpi_is_root) then
        if (allocated(orion%varnames)) deallocate(orion%varnames)
        allocate(orion%varnames(hdr(2)))
      endif
      call MPI_BCAST(orion%varnames, len(orion%varnames)*hdr(2), MPI_CHARACTER, 0, MPI_COMM_WORLD, ierr)
      call check_mpi_error(ierr)
    endif
    call MPI_BCAST(orion%solutiontime, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
    if (hdr(3) /= 1) return
    if (.not. mpi_is_root) then
      if (allocated(orion%block)) deallocate(orion%block)
      allocate(orion%block(hdr(4)))
    endif
    do b = 1, hdr(4)
      associate(blk => orion%block(b))
      !> dims: Ni Nj Nk | mesh flag, lbound(4), ubound(4) | vars flag, lbound(4), ubound(4)
      dims = 0
      if (mpi_is_root) then
        dims(1:3) = [blk%Ni, blk%Nj, blk%Nk]
        if (allocated(blk%mesh)) then
          dims(4) = 1; dims(5:8) = lbound(blk%mesh); dims(9:12) = ubound(blk%mesh)
        endif
        if (allocated(blk%vars)) then
          dims(13) = 1; dims(14:17) = lbound(blk%vars); dims(18:21) = ubound(blk%vars)
        endif
      endif
      call MPI_BCAST(dims, size(dims), MPI_INTEGER, 0, MPI_COMM_WORLD, ierr); call check_mpi_error(ierr)
      call MPI_BCAST(blk%name, len(blk%name), MPI_CHARACTER, 0, MPI_COMM_WORLD, ierr)
      call check_mpi_error(ierr)
      if (.not. mpi_is_root) then
        blk%Ni = dims(1); blk%Nj = dims(2); blk%Nk = dims(3)
        if (allocated(blk%mesh)) deallocate(blk%mesh)
        if (allocated(blk%vars)) deallocate(blk%vars)
        if (dims(4) == 1) allocate(blk%mesh(dims(5):dims(9), dims(6):dims(10), dims(7):dims(11), dims(8):dims(12)))
        if (dims(13) == 1) &
          allocate(blk%vars(dims(14):dims(18), dims(15):dims(19), dims(16):dims(20), dims(17):dims(21)))
      endif
      if (dims(4) == 1)  call mpi_bcast_r8_array(blk%mesh, size(blk%mesh), 0)
      if (dims(13) == 1) call mpi_bcast_r8_array(blk%vars, size(blk%vars), 0)
      end associate
    enddo
#endif
  end subroutine mpi_bcast_orion


  !> In-place allreduce SUM over an integer array; n must be identical on every rank.
  subroutine mpi_allreduce_sum_i4_array(arr, n)
    integer, intent(in)    :: n
    integer, intent(inout) :: arr(*)          !> assumed-size: whole contiguous arrays
#ifdef USE_MPI
    integer :: ierr, i0, cnt
    if (mpi_size_ <= 1 .or. n <= 0) return
    i0 = 1
    do while (i0 <= n)
      cnt = min(MAX_CHUNK, n - i0 + 1)
      call MPI_ALLREDUCE(MPI_IN_PLACE, arr(i0), cnt, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
      call check_mpi_error(ierr)
      i0 = i0 + cnt
    enddo
#endif
  end subroutine mpi_allreduce_sum_i4_array


  !> In-place allreduce MAX over an integer array; n must be identical on every rank.
  subroutine mpi_allreduce_max_i4_array(arr, n)
    integer, intent(in)    :: n
    integer, intent(inout) :: arr(*)          !> assumed-size: whole contiguous arrays
#ifdef USE_MPI
    integer :: ierr, i0, cnt
    if (mpi_size_ <= 1 .or. n <= 0) return
    i0 = 1
    do while (i0 <= n)
      cnt = min(MAX_CHUNK, n - i0 + 1)
      call MPI_ALLREDUCE(MPI_IN_PLACE, arr(i0), cnt, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
      call check_mpi_error(ierr)
      i0 = i0 + cnt
    enddo
#endif
  end subroutine mpi_allreduce_max_i4_array


  !> Gathers each rank's int64 array loc(1:n) on rank 0: all = the arrays in rank order, cnt(r) = rank r's n (both
  !  allocated on every rank, filled on rank 0; at one rank the array itself). MPI counts are int32: n < 2**31 per rank.
  subroutine mpi_gather_i8(loc, n, all, cnt)
    integer,     intent(in) :: n
    integer(I8), intent(in) :: loc(*)
    integer(I8), allocatable, intent(out) :: all(:)
    integer,     allocatable, intent(out) :: cnt(:)
#ifdef USE_MPI
    integer, allocatable :: displ(:)
    integer :: ierr, r
#endif
    allocate(cnt(0:mpi_size_-1))
    if (mpi_size_ <= 1) then
      cnt(0) = n
      allocate(all(n))
      all = loc(1:n)
      return
    endif
#ifdef USE_MPI
    call MPI_GATHER(n, 1, MPI_INTEGER, cnt, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
    allocate(displ(0:mpi_size_-1))
    displ = 0
    if (mpi_is_root) then
      do r = 1, mpi_size_-1
        displ(r) = displ(r-1) + cnt(r-1)
      enddo
      allocate(all(sum(cnt)))
    else
      allocate(all(1))
    endif
    call MPI_GATHERV(loc, n, MPI_INTEGER8, all, cnt, displ, MPI_INTEGER8, 0, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_gather_i8


  !> Every rank's real64 array loc(1:n) on every rank: all = the arrays in rank order (copied, never summed), cnt(r) =
  !  rank r's n (cnt(0:)); at one rank the array itself. MPI counts are int32: n < 2**31 per rank.
  subroutine mpi_allgatherv_r8(loc, n, all, cnt)
    integer,  intent(in) :: n
    real(R8), intent(in) :: loc(*)
    real(R8), allocatable, intent(out) :: all(:)
    integer,  allocatable, intent(out) :: cnt(:)
#ifdef USE_MPI
    integer, allocatable :: displ(:)
    integer :: ierr, r
#endif
    allocate(cnt(0:mpi_size_-1))
    if (mpi_size_ <= 1) then
      cnt(0) = n
      allocate(all(n))
      all = loc(1:n)
      return
    endif
#ifdef USE_MPI
    call MPI_ALLGATHER(n, 1, MPI_INTEGER, cnt, 1, MPI_INTEGER, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
    allocate(displ(0:mpi_size_-1))
    displ = 0
    do r = 1, mpi_size_-1
      displ(r) = displ(r-1) + cnt(r-1)
    enddo
    allocate(all(max(1, sum(cnt))))
    call MPI_ALLGATHERV(loc, n, MPI_DOUBLE_PRECISION, all, cnt, displ, MPI_DOUBLE_PRECISION, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_allgatherv_r8


  !> Collective, every rank (its counts zero or not): scnt(r) words of sbuf, ranks in order, to rank r; rcnt(r) words
  !  from rank r into rbuf, ranks in order. Both sides know the counts (scnt(0:), rcnt(0:)); no-op at one rank.
  subroutine mpi_alltoallv_r8(sbuf, scnt, rbuf, rcnt)
    real(R8), intent(in)    :: sbuf(*)
    integer,  intent(in)    :: scnt(0:), rcnt(0:)
    real(R8), intent(inout) :: rbuf(*)
#ifdef USE_MPI
    integer, allocatable :: sdsp(:), rdsp(:)
    integer :: r, ierr
    if (mpi_size_ <= 1) return
    allocate(sdsp(0:mpi_size_-1), rdsp(0:mpi_size_-1))
    sdsp(0) = 0; rdsp(0) = 0
    do r = 1, mpi_size_-1
      sdsp(r) = sdsp(r-1) + scnt(r-1)
      rdsp(r) = rdsp(r-1) + rcnt(r-1)
    enddo
    call MPI_ALLTOALLV(sbuf, scnt, sdsp, MPI_DOUBLE_PRECISION, rbuf, rcnt, rdsp, MPI_DOUBLE_PRECISION, &
                       MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
#endif
  end subroutine mpi_alltoallv_r8


  !> Sums the per-rank partial source/euler accumulators, and the wall sums when given, in rank order so
  !  every rank holds the same raw totals. Called inside solve, before finalize (which is nonlinear).
  subroutine reduce_accumulators(srcblock, eulblock, srcSwitch, eulSwitch, wallblock)
    type(obj_sourceblock), intent(inout) :: srcblock(:)
    type(obj_eulerblock),  intent(inout) :: eulblock(:,:)
    logical,               intent(in)    :: srcSwitch, eulSwitch
    type(obj_wallblock),   intent(inout), optional :: wallblock(:)
    integer :: b, fam, f

    if (mpi_size_ <= 1) return

    if (present(wallblock)) then
      do b = 1, size(wallblock)
        do f = 1, 6
          if (wallblock(b)%on(f)) &
            call mpi_ordered_sum_r8_array(wallblock(b)%face(f)%acc, size(wallblock(b)%face(f)%acc))
        enddo
      enddo
    endif

    do b = 1, size(srcblock)
      if (srcSwitch) then
        if (allocated(srcblock(b)%sourceMass)) &
          call mpi_ordered_sum_r8_array(srcblock(b)%sourceMass, size(srcblock(b)%sourceMass))
        if (allocated(srcblock(b)%sourceMom)) &
          call mpi_ordered_sum_r8_array(srcblock(b)%sourceMom,  size(srcblock(b)%sourceMom))
        if (allocated(srcblock(b)%sourceEn)) &
          call mpi_ordered_sum_r8_array(srcblock(b)%sourceEn,   size(srcblock(b)%sourceEn))
        if (allocated(srcblock(b)%absorbed)) &
          call mpi_ordered_sum_r8_array(srcblock(b)%absorbed,   size(srcblock(b)%absorbed))
        if (allocated(srcblock(b)%removed)) &
          call mpi_ordered_sum_r8_array(srcblock(b)%removed,    size(srcblock(b)%removed))
        if (allocated(srcblock(b)%held)) &
          call mpi_ordered_sum_r8_array(srcblock(b)%held,       size(srcblock(b)%held))
        if (allocated(srcblock(b)%depN)) &
          call mpi_allreduce_sum_i4_array(srcblock(b)%depN, size(srcblock(b)%depN))
        if (allocated(srcblock(b)%depA)) &
          call mpi_ordered_sum_r8_array(srcblock(b)%depA,       size(srcblock(b)%depA))
      endif
      if (eulSwitch) then
        do fam = 1, size(eulblock, 2)
          if (allocated(eulblock(b,fam)%density)) &
            call mpi_ordered_sum_r8_array(eulblock(b,fam)%density,     size(eulblock(b,fam)%density))
          if (allocated(eulblock(b,fam)%velocity)) &
            call mpi_ordered_sum_r8_array(eulblock(b,fam)%velocity,    size(eulblock(b,fam)%velocity))
          if (allocated(eulblock(b,fam)%temperature)) &
            call mpi_ordered_sum_r8_array(eulblock(b,fam)%temperature, size(eulblock(b,fam)%temperature))
          if (allocated(eulblock(b,fam)%np)) &
            call mpi_ordered_sum_r8_array(eulblock(b,fam)%np,          size(eulblock(b,fam)%np))
        enddo
      endif
    enddo

  end subroutine reduce_accumulators


  !> error stop with a message built at run time: ifx 2023 writes garbage for a stop code that is an expression
  !> (a concatenation, a trim), not for a variable.
  subroutine stop_text(text)
    character(len=*), intent(in) :: text
    error stop text
  end subroutine stop_text


  !> Records a fatal error inside a parcel loop (any thread; the first message is kept). The caller
  !  abandons its parcel; region_fail_check aborts every rank once the loop has joined.
  subroutine region_fail(message)
    character(len=*), intent(in) :: message
    !$OMP CRITICAL (igloo_region_fail)
    if (.not. regionMsgSet) then
      regionMsg    = message
      regionMsgSet = .true.
    endif
    !$OMP END CRITICAL (igloo_region_fail)
    !$OMP ATOMIC WRITE
    regionFailed = .true.
  end subroutine region_fail


  !> True once a parcel of the current loop has failed (read by every thread).
  logical function region_failed()
    logical :: f
    !$OMP ATOMIC READ
    f = regionFailed
    region_failed = f
  end function region_failed


  !> After a parcel loop has joined (master thread, so MPI_THREAD_FUNNELED holds): aborts every rank
  !  with the recorded message.
  subroutine region_fail_check()
    if (regionFailed) call mpi_abort_all(trim(regionMsg))
  end subroutine region_fail_check


  !> Aborts every rank; the fatal path to use wherever MPI may be live.
  subroutine mpi_abort_all(message)
    character(len=*), intent(in) :: message
#ifdef USE_MPI
    integer :: ierr
    write(*,'(A,I0,A,A)') ' [IGLOO rank ', mpi_rank_, '] ABORT: ', trim(message)
    flush(6)
    call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
#else
    write(*,'(A,A)') ' [IGLOO] ABORT: ', trim(message)
    error stop 1
#endif
  end subroutine mpi_abort_all


  !> Aborts on a non-success MPI return code.
  subroutine check_mpi_error(ierr)
    integer, intent(in) :: ierr
#ifdef USE_MPI
    integer :: abort_ierr
    if (ierr /= MPI_SUCCESS) then
      write(*,'(A,I0,A,I0)') ' [IGLOO rank ', mpi_rank_, '] MPI error code: ', ierr
      flush(6)
      call MPI_ABORT(MPI_COMM_WORLD, 1, abort_ierr)
    endif
#endif
  end subroutine check_mpi_error

end module IGLOO_Mod_MPI
