!> A parcel's particle records: the rows of each stream held as numbers while the parcel is integrated, formatted by
!  IGLOO_fmt at its end and handed as one byte block per stream to that stream's writer, which writes the blocks of a
!  parcel loop in slot (parcel) order: a block that arrives before its turn waits in memory, within a budget over every
!  stream, or else in the stream's spill file. Under MPI each file (a rank's shard) is indexed, one row per header line
!  and parcel block, and the index is gathered on the root rank for the merge.
module IGLOO_records
  use, intrinsic :: iso_fortran_env, only: R8 => real64, I8 => int64, I4 => int32
  use IGLOO_fmt, only: fmtSpec, fmt_compile, fmt_row, fmt_int, KF, KE, KES, KI, KJ
  use IGLOO_Mod_Timing, only: tm_window
  use IGLOO_Mod_MPI, only: mpi_size_, mpi_rank_, mpi_is_root, mpi_gather_i8, mpi_abort_all, region_fail, &
                           mpi_allreduce_sum_i4_array, block_mode
  use IGLOO_variables, only: partBin
  use, intrinsic :: iso_c_binding, only: c_char, c_int, c_long, c_null_char
  use Lib_AtomicFile, only: atomic_part_name, atomic_commit, atomic_abort, atomic_in_place, remove_path, sync_path
  use IGLOO_Mod_FileClose, only: close_output
  implicit none
  private
  public :: recList, rec_setup, rec_row_layout, rec_emit, rec_emit_traj, rec_push, rec_break, ps_open, ps_create, ps_text, &
            ps_zone, ps_close, ps_begin, ps_end, ps_head, rec_layout, ps_layout, ps_head_fits, ps_head_bin
  public :: rec_id_layout, rec_wide_ids, ps_head_put
  public :: rec_slot_segment
  public :: rec_tail_sum, rec_row_end, rec_at_row_end, rec_cut, rec_truncate, rec_crc64

  !> The bytes of a record's end that a population file checks at a continuation (rec_tail_sum)
  integer(I8), parameter, public :: REC_TAIL = 4096_I8
  !> CRC-64/XZ's table (rec_crc64), built at its first call
  integer(I8) :: crcTab(0:255) = 0_I8
  logical :: crcReady = .false.

  interface
    !> libc truncate(2): a file cut in place to length bytes (length an off_t: long on ILP32 and LP64 Linux)
    function c_truncate(path, length) bind(C, name='truncate') result(rc)
      import :: c_char, c_int, c_long
      character(kind=c_char), intent(in) :: path(*)
      integer(c_long), value :: length
      integer(c_int) :: rc
    end function c_truncate
  end interface

  !> The largest parcel ID the narrow ID columns (J8; the plane file's 2J10) print apart from the field before them
  integer(I8), parameter, public :: ID_NARROW_MAX = 9999999_I8

  !> The streams (one file each per material)
  integer, parameter, public :: STR_TRAJ = 1, STR_EXIT = 2, STR_PLANE = 3, STR_SNAP = 4, STR_SCAT = 5, STR_INJ = 6
  !> The record layouts: trajectory and snapshot rows (t: time, f: frozen fraction, s: surface temperature), exit
  !  records, plane crossings, scatter rows (their weight last), injection records, a time-accurate run's snapshot rows
  !  and its release records
  integer, parameter, public :: L_ROW = 1, L_ROW_T = 2, L_ROW_F = 3, L_ROW_TF = 4, L_ROW_S = 5, L_ROW_TS = 6, &
                                L_EXIT = 7, L_EXIT_T = 8, L_EXIT_F = 9, L_EXIT_TF = 10, L_PLANE = 11, &
                                L_SCAT = 12, L_SCAT_F = 13, L_INJ = 14, L_POP = 15, L_INJ_T = 16
  integer, parameter :: NLAY = 16
  character(len=72) :: LAYFMT(NLAY) = [character(len=72) :: &
    '(7F12.6,2E13.6E2,J8)', '(7F12.6,2E13.6E2,J8,ES16.8E2)', '(7F12.6,2E13.6E2,J8,F10.6)', &
    '(7F12.6,2E13.6E2,J8,ES16.8E2,F10.6)', '(7F12.6,2E13.6E2,J8,F12.6)', '(7F12.6,2E13.6E2,J8,ES16.8E2,F12.6)', &
    '(6F12.6,2E13.6E2,J8,I5,E13.6E2)', '(6F12.6,2E13.6E2,J8,ES16.8E2,I5,E13.6E2)', &
    '(6F12.6,2E13.6E2,J8,I5,E13.6E2,F10.6)', '(6F12.6,2E13.6E2,J8,ES16.8E2,I5,E13.6E2,F10.6)', &
    '(I3,7F12.6,2E13.6E2,2ES16.8E2,F10.6,2J10,ES16.8E2,I3)', '(7F12.6,2E13.6E2,J8,E13.6E2)', &
    '(7F12.6,2E13.6E2,J8,F10.6,E13.6E2)', '(7F12.6,2E13.6E2,2ES16.8E2,J8)', '(7F12.6,2E13.6E2,J8,ES16.8E2)', &
    '(7F12.6,2E13.6E2,2ES16.8E2,J8,ES16.8E2)']
  character, parameter :: LF = achar(10)
  !> The largest block of one parcel and stream [characters], 1 GiB: a default integer indexes it with room to spare
  integer(I8), parameter :: MAXBLK = 1073741824_I8
  character(len=11), parameter :: STRNAME(6) = [character(len=11) :: 'trajectory', 'exit', 'plane', 'snapshot', &
                                                'scatter', 'injection']

  !> The compiled layouts: written once by rec_setup, outside the parcel loops
  type(fmtSpec) :: spec(NLAY)
  logical :: ready = .false.
  !> The sweep writes its particle files (solve sets it); off: no row is pushed, formatted or written
  logical, public :: recOn = .true.

  !> One stream's rows of a parcel, v(:, k) row k in the layout lay (integer columns hold exact integers); a trajectory's
  !  images after the first: brk(:, j) = (its first row, its number)
  type :: recList
    real(R8), allocatable :: v(:,:)
    integer :: n = 0
    integer :: lay = 0
    integer, allocatable :: brk(:,:)
    integer :: nbrk = 0
    !> the rows reached MAXBLK: the rows after are dropped and the parcel's block fails the run
    logical :: full = .false.
    !> a sweep without files: its rows and trajectory images counted, not stored, for the same MAXBLK guard
    integer :: cnt = 0, cbrk = 0, cbrkAt = 0
  end type recList

  !> A window slot: no block yet, nothing (left) to write, a block held in memory, a block in the spill file
  integer, parameter :: ST_WAIT = 0, ST_NONE = 1, ST_MEM = 2, ST_SPILL = 3

  !> A block held in memory
  type :: heldBlock
    character(len=:), allocatable :: b
  end type heldBlock

  !> A particle file's writer: its unit and the window of the current parcel loop (slots first..last of the group's
  !  loop, next = the first slot not written yet), each slot's state, parcel ID, held block, or spill offset and length;
  !  under MPI the file's index, ix(:, j) = (group, key, offset, length) of item j in file order, and the next offset;
  !  the file's name, the temporary name it is written under and the mode of Lib_AtomicFile when it takes its name at
  !  ps_close (a file opened by ps_create), the first failed open, write or close (0: none; nothing is written after it)
  type :: partStream
    logical :: on = .false.
    integer :: unit = 0
    character(len=:), allocatable :: name, part, mode
    integer :: ios = 0
    logical :: opened = .false.
    integer :: first = 1, last = 0, next = 1, group = 0
    integer, allocatable :: st(:), nb(:)
    integer(I8), allocatable :: id(:)
    integer(I8), allocatable :: off(:)
    type(heldBlock), allocatable :: mem(:)
    logical :: spillOpen = .false.
    integer :: spill = 0
    integer(I8) :: spillEnd = 1
    integer(I8), allocatable :: ix(:,:)
    integer :: nix = 0
    integer(I8) :: pos = 1
    !> trajectories: the current group's zone title, `ZONE T="Mat <mat> Group<g, I3>`
    character(len=:), allocatable :: zone
    !> binary: the rows' layout, a row's columns, the columns before the layout's (group[, parent, image])
    integer :: lay = 0, ncol = 0, nlead = 0
  end type partStream

  !> A particle file's index gathered on the root rank: rows(4*j-3:4*j) = (group, key, offset, length) of item j, rank
  !  by rank in file order; cnt(r) = the values from rank r. Key 0, or group 0, marks a line every shard holds. status:
  !  the first failed open, write, close or rename of a rank's shard (0: every shard is in place), the same on every
  !  rank; a failed file leaves no shard.
  type, public :: partIndex
    integer(I8), allocatable :: rows(:)
    integer, allocatable :: cnt(:)
    integer :: status = 0
  end type partIndex

  type(partStream) :: ps(6)
  !> The files are indexed (decomposed runs)
  logical :: indexOn = .false.
  !> Block mode: a parcel item's group word is group + SEG_RADIX*segment (segment 0: the group, as today)
  integer, parameter, public :: SEG_RADIX = 1024
  logical :: segOn = .false.
  integer, allocatable :: segWin(:)
  logical, allocatable :: segShow(:)
  !> The bytes the windows may hold in memory over every stream (IGLOO_IOBUF_BYTES, a test hook; default 64 MiB)
  integer(I8) :: budget = 67108864_I8
  !> Bytes held now; the current window's high-water of held bytes, spilled bytes and largest block
  integer(I8) :: held = 0, heldMax = 0, spilled = 0, largest = 0

contains

  !> Compile the layouts and read the window budget (serial, before the first parcel loop).
  subroutine rec_setup()
    integer :: k, st
    character(len=40) :: val
    if (ready) return
    do k = 1, NLAY
      call fmt_compile(spec(k), trim(LAYFMT(k)))
    enddo
    call get_environment_variable('IGLOO_IOBUF_BYTES', val, status=st)
    if (st == 0) then
      read(val, *, iostat=st) budget
      if (st /= 0 .or. budget < 0) call mpi_abort_all('IGLOO: IGLOO_IOBUF_BYTES must be an integer >= 0 [bytes]')
    elseif (st == -1) then
      call mpi_abort_all('IGLOO: IGLOO_IOBUF_BYTES must be an integer >= 0 [bytes]')
    endif
    ready = .true.
  end subroutine rec_setup


  !> The trajectory, snapshot and scatter layouts of the material at hand (serial, outside the parcel loops): X Y Z,
  !  U V W (mech), T (thermo), d_p, m_p, ID, then the layout's tail, then nad non-dimensional columns (before the
  !  scatter weight).
  subroutine rec_row_layout(mech, thermo, nad, wideId)
    logical, intent(in) :: mech, thermo
    integer, intent(in) :: nad
    !> ID columns J20 (rec_wide_ids), J8 otherwise
    logical, intent(in) :: wideId
    character(len=:), allocatable :: base, ad
    character(len=2) :: c
    integer :: k
    call rec_id_layout(wideId)
    base = '(3F12.6'
    if (mech) base = base//',3F12.6'
    if (thermo) base = base//',F12.6'
    if (wideId) then
      base = base//',2E13.6E2,J20'
    else
      base = base//',2E13.6E2,J8'
    endif
    ad = ''
    if (nad > 0) then
      write(c, '(I2)') nad
      ad = ','//trim(adjustl(c))//'E13.6E2'
    endif
    LAYFMT(L_ROW)    = base//ad//')'
    LAYFMT(L_ROW_T)  = base//',ES16.8E2'//ad//')'
    LAYFMT(L_ROW_F)  = base//',F10.6'//ad//')'
    LAYFMT(L_ROW_TF) = base//',ES16.8E2,F10.6'//ad//')'
    LAYFMT(L_ROW_S)  = base//',F12.6'//ad//')'
    LAYFMT(L_ROW_TS) = base//',ES16.8E2,F12.6'//ad//')'
    LAYFMT(L_SCAT)   = base//ad//',E13.6E2)'
    LAYFMT(L_SCAT_F) = base//',F10.6'//ad//',E13.6E2)'
    do k = 1, NLAY
      select case (k)
      case (L_ROW, L_ROW_T, L_ROW_F, L_ROW_TF, L_ROW_S, L_ROW_TS, L_SCAT, L_SCAT_F)
        call fmt_compile(spec(k), trim(LAYFMT(k)))
      end select
    enddo
  end subroutine rec_row_layout


  !> A steady sweep's ID columns are 20 characters wide when the material sheds breakup children or idTop, the largest
  !  ID the sweep can write, is above ID_NARROW_MAX; else 8 (the plane file's 10). A time-accurate run's are always
  !  wide: its IDs grow with every release.
  pure logical function rec_wide_ids(child, idTop) result(wide)
    logical,     intent(in) :: child
    integer(I8), intent(in) :: idTop
    wide = child .or. idTop > ID_NARROW_MAX
  end function rec_wide_ids


  !> The layouts with an ID column other than the trajectory rows' (exit, plane, injection, snapshot): ID J20 and the
  !  plane's ID and parent 2J20 when wide (rec_wide_ids), else the defaults J8 and 2J10; compiled.
  subroutine rec_id_layout(wide)
    logical, intent(in) :: wide
    character(len=:), allocatable :: idf, idp
    integer :: k
    idf = 'J8'; idp = '2J10'
    if (wide) then
      idf = 'J20'; idp = '2J20'
    endif
    LAYFMT(L_EXIT)    = '(6F12.6,2E13.6E2,'//idf//',I5,E13.6E2)'
    LAYFMT(L_EXIT_T)  = '(6F12.6,2E13.6E2,'//idf//',ES16.8E2,I5,E13.6E2)'
    LAYFMT(L_EXIT_F)  = '(6F12.6,2E13.6E2,'//idf//',I5,E13.6E2,F10.6)'
    LAYFMT(L_EXIT_TF) = '(6F12.6,2E13.6E2,'//idf//',ES16.8E2,I5,E13.6E2,F10.6)'
    LAYFMT(L_PLANE)   = '(I3,7F12.6,2E13.6E2,2ES16.8E2,F10.6,'//idp//',ES16.8E2,I3)'
    LAYFMT(L_INJ)     = '(7F12.6,2E13.6E2,2ES16.8E2,'//idf//')'
    LAYFMT(L_POP)     = '(7F12.6,2E13.6E2,'//idf//',ES16.8E2)'
    LAYFMT(L_INJ_T)   = '(7F12.6,2E13.6E2,2ES16.8E2,'//idf//',ES16.8E2)'
    do k = 1, NLAY
      select case (k)
      case (L_EXIT, L_EXIT_T, L_EXIT_F, L_EXIT_TF, L_PLANE, L_INJ, L_POP, L_INJ_T)
        call fmt_compile(spec(k), trim(LAYFMT(k)))
      end select
    enddo
  end subroutine rec_id_layout


  !> Append one row of layout lay (a type(recList) dummy: a class one costs each entry of the caller a set-up).
  subroutine rec_push(list, row, lay)
    type(recList), intent(inout) :: list
    real(R8), intent(in) :: row(:)
    integer, intent(in) :: lay
    real(R8), allocatable :: tmp(:,:)
    if (list%full) return
    if (.not. recOn) then
      if (int(list%cnt + 1, I8)*(spec(lay)%maxlen + 1) > MAXBLK) then
        list%full = .true.
      else
        list%cnt = list%cnt + 1
        list%lay = lay
      endif
      return
    endif
    if (int(list%n + 1, I8)*(spec(lay)%maxlen + 1) > MAXBLK) then
      list%full = .true.
      return
    endif
    if (.not. allocated(list%v)) allocate(list%v(size(row), 16))
    if (list%n == size(list%v, 2)) then
      allocate(tmp(size(list%v, 1), 2*size(list%v, 2)))
      tmp(:, 1:list%n) = list%v(:, 1:list%n)
      call move_alloc(tmp, list%v)
    endif
    list%n = list%n + 1
    list%v(:, list%n) = row
    list%lay = lay
  end subroutine rec_push


  !> The rows pushed from now on start image k of the trajectory (a 201 wrap); an image left without rows is dropped.
  subroutine rec_break(list, k)
    type(recList), intent(inout) :: list
    integer, intent(in) :: k
    integer, allocatable :: tmp(:,:)
    if (.not. recOn) then
      if (list%cbrkAt /= list%cnt + 1) then
        list%cbrk = list%cbrk + 1
        list%cbrkAt = list%cnt + 1
      endif
      return
    endif
    if (list%nbrk > 0) then
      if (list%brk(1, list%nbrk) == list%n + 1) then
        list%brk(2, list%nbrk) = k
        return
      endif
    endif
    if (.not. allocated(list%brk)) allocate(list%brk(2, 4))
    if (list%nbrk == size(list%brk, 2)) then
      allocate(tmp(2, 2*size(list%brk, 2)))
      tmp(:, 1:list%nbrk) = list%brk(:, 1:list%nbrk)
      call move_alloc(tmp, list%brk)
    endif
    list%nbrk = list%nbrk + 1
    list%brk(:, list%nbrk) = [list%n + 1, k]
  end subroutine rec_break


  !> The trajectory block of slot (parcel id, shed or burnt out by parent, 0 if injected): one ordered zone per image
  !  with rows, `<zone title> ID <id> parent <parent>[ image <k>]", I=<rows>, ZONETYPE=ORDERED, DATAPACKING=POINT`, then
  !  its rows; the list is emptied.
  subroutine rec_emit_traj(list, slot, id, parent)
    type(recList), intent(inout) :: list
    integer,     intent(in) :: slot
    integer(I8), intent(in) :: id, parent
    character(len=:), allocatable :: buf
    integer :: k, n, b, r0, r1, img
    integer(I8) :: nbuf
    if (.not. recOn) then
      call countEmit(list, STR_TRAJ, id)
      return
    endif
    if (partBin) then
      call rec_emit_bin(list, STR_TRAJ, slot, id, parent)
      return
    endif
    nbuf = int(list%n, I8)*(spec(max(list%lay, 1))%maxlen + 1) + int(list%nbrk + 1, I8)*(len(ps(STR_TRAJ)%zone) + 128)
    if (list%n == 0 .or. list%full .or. nbuf > MAXBLK) then
      if (list%full .or. nbuf > MAXBLK) call tooLarge(STR_TRAJ, id)
      call ps_hand(STR_TRAJ, slot, id, '')
      list%n = 0
      list%nbrk = 0
      list%full = .false.
      return
    endif
    allocate(character(len=int(nbuf)) :: buf)
    n = 0
    r0 = 1
    img = 0
    do b = 0, list%nbrk
      r1 = list%n
      if (b < list%nbrk) r1 = list%brk(1, b+1) - 1
      if (r1 >= r0) then
        call put(ps(STR_TRAJ)%zone//' ID ')
        call fmt_int(int(id, I8), 0, buf, n)
        call put(' parent ')
        call fmt_int(int(parent, I8), 0, buf, n)
        !> block mode: the rank's piece of a trajectory in more than one
        if (segOn) then
          if (segShow(slot)) then
            call put(' segment ')
            call fmt_int(int(segWin(slot), I8), 0, buf, n)
          endif
        endif
        if (img > 0) then
          call put(' image ')
          call fmt_int(int(img, I8), 0, buf, n)
        endif
        call put('", I=')
        call fmt_int(int(r1 - r0 + 1, I8), 0, buf, n)
        call put(', ZONETYPE=ORDERED, DATAPACKING=POINT'//LF)
        do k = r0, r1
          call fmt_row(spec(list%lay), list%v(:, k), buf, n)
          n = n + 1
          buf(n:n) = LF
        enddo
      endif
      if (b < list%nbrk) then
        r0 = list%brk(1, b+1)
        img = list%brk(2, b+1)
      endif
    enddo
    call ps_hand(STR_TRAJ, slot, id, buf(1:n))
    list%n = 0
    list%nbrk = 0
  contains
    subroutine put(t)
      character(len=*), intent(in) :: t
      buf(n+1:n+len(t)) = t
      n = n + len(t)
    end subroutine put
  end subroutine rec_emit_traj


  !> Format the rows of list into one block and hand it to stream's writer as the block of slot (parcel id), an empty
  !  block included; the list is emptied.
  subroutine rec_emit(list, stream, slot, id)
    type(recList), intent(inout) :: list
    integer,     intent(in) :: stream, slot
    integer(I8), intent(in) :: id
    character(len=:), allocatable :: buf
    integer :: k, n
    if (.not. recOn) then
      call countEmit(list, stream, id)
      return
    endif
    if (partBin) then
      call rec_emit_bin(list, stream, slot, id, 0_I8)
      return
    endif
    if (list%n == 0 .or. list%full) then
      if (list%full) call tooLarge(stream, id)
      call ps_hand(stream, slot, id, '')
      list%n = 0
      list%full = .false.
      return
    endif
    allocate(character(len=list%n*(spec(list%lay)%maxlen + 1)) :: buf)
    n = 0
    do k = 1, list%n
      call fmt_row(spec(list%lay), list%v(:, k), buf, n)
      n = n + 1
      buf(n:n) = LF
    enddo
    call ps_hand(stream, slot, id, buf(1:n))
    list%n = 0
  end subroutine rec_emit


  !> A sweep without files: the MAXBLK guard of the block the parcel would hand (rec_emit, rec_emit_traj, rec_emit_bin)
  !  on the counted rows, so it stops on the parcel and the row a writing sweep stops on; the counters are reset.
  subroutine countEmit(list, stream, id)
    type(recList), intent(inout) :: list
    integer,     intent(in) :: stream
    integer(I8), intent(in) :: id
    integer(I8) :: nb
    nb = 0
    if (list%cnt > 0 .and. partBin) then
      nb = int(8*(merge(3, 1, stream == STR_TRAJ) + spec(list%lay)%nf), I8)*list%cnt
    elseif (list%cnt > 0 .and. stream == STR_TRAJ) then
      nb = int(list%cnt, I8)*(spec(list%lay)%maxlen + 1) + int(list%cbrk + 1, I8)*(len(ps(STR_TRAJ)%zone) + 128)
    endif
    if (list%full .or. nb > MAXBLK) call tooLarge(stream, id)
    list%cnt = 0; list%cbrk = 0; list%cbrkAt = 0; list%full = .false.
  end subroutine countEmit


  !> A parcel whose records of one stream passed MAXBLK: the loop fails, and the run stops after it with the reason.
  subroutine tooLarge(stream, id)
    integer,     intent(in) :: stream
    integer(I8), intent(in) :: id
    character(len=320) :: msg
    write(msg, '(A,I0,A,A,A)') 'IGLOO: parcel ', id, ' made more than 1 GiB of ', trim(STRNAME(stream)), &
      ' records in one sweep: it does not leave the domain. Set [IGLOO-Parameters] time-end to end such parcels'
    call region_fail(trim(msg))
  end subroutine tooLarge


  !> Hand the block of slot (parcel id) to stream's writer, under that stream's critical section.
  subroutine ps_hand(stream, slot, id, blk)
    integer,     intent(in) :: stream, slot
    integer(I8), intent(in) :: id
    character(len=*), intent(in) :: blk
    select case (stream)
    case (STR_TRAJ)
      !$OMP CRITICAL (igloo_rec_traj)
      call ps_put(ps(STR_TRAJ), slot, id, blk)
      !$OMP END CRITICAL (igloo_rec_traj)
    case (STR_EXIT)
      !$OMP CRITICAL (igloo_rec_exit)
      call ps_put(ps(STR_EXIT), slot, id, blk)
      !$OMP END CRITICAL (igloo_rec_exit)
    case (STR_PLANE)
      !$OMP CRITICAL (igloo_rec_plane)
      call ps_put(ps(STR_PLANE), slot, id, blk)
      !$OMP END CRITICAL (igloo_rec_plane)
    case (STR_SNAP)
      !$OMP CRITICAL (igloo_rec_snap)
      call ps_put(ps(STR_SNAP), slot, id, blk)
      !$OMP END CRITICAL (igloo_rec_snap)
    case (STR_SCAT)
      !$OMP CRITICAL (igloo_rec_scat)
      call ps_put(ps(STR_SCAT), slot, id, blk)
      !$OMP END CRITICAL (igloo_rec_scat)
    case (STR_INJ)
      !$OMP CRITICAL (igloo_rec_inj)
      call ps_put(ps(STR_INJ), slot, id, blk)
      !$OMP END CRITICAL (igloo_rec_inj)
    end select
  end subroutine ps_hand


  !> The block of slot (parcel id; under the stream's critical section): written now when it is the next slot, else
  !  held, in memory while the bytes held over every stream stay within the budget, else in the spill file; then the
  !  ready slots that follow are written.
  subroutine ps_put(s, slot, id, blk)
    type(partStream), intent(inout) :: s
    integer,     intent(in) :: slot
    integer(I8), intent(in) :: id
    character(len=*), intent(in) :: blk
    integer :: i
    integer(I8) :: n, h
    !> inside the parcel loop: a defect fails the loop, which aborts after the join
    if (.not. s%on .or. slot < s%first .or. slot > s%last) then
      call region_fail('IGLOO: a particle block outside an open file''s window')
      return
    endif
    i = slot - s%first + 1
    if (s%st(i) /= ST_WAIT) then
      call region_fail('IGLOO: a parcel handed two blocks to one particle file')
      return
    endif
    n = len(blk, kind=I8)
    !$OMP ATOMIC UPDATE
    largest = max(largest, n)
    s%id(i) = id
    if (slot == s%next) then
      if (n > 0) call ps_out(s, blk, gword(s%group, slot), id)
      s%st(i) = ST_NONE
      s%next = s%next + 1
      call ps_drain(s)
    elseif (n == 0) then
      s%st(i) = ST_NONE
    else
      !$OMP ATOMIC CAPTURE
      held = held + n
      h = held
      !$OMP END ATOMIC
      if (h <= budget) then
        s%mem(i)%b = blk
        s%st(i) = ST_MEM
        !$OMP ATOMIC UPDATE
        heldMax = max(heldMax, h)
      else
        !$OMP ATOMIC UPDATE
        held = held - n
        if (.not. s%spillOpen) then
          open(newunit=s%spill, status='scratch', access='stream', form='unformatted')
          s%spillOpen = .true.
        endif
        write(s%spill, pos=s%spillEnd) blk
        s%off(i) = s%spillEnd
        s%nb(i) = int(n)
        s%spillEnd = s%spillEnd + n
        s%st(i) = ST_SPILL
        !$OMP ATOMIC UPDATE
        spilled = spilled + n
      endif
    endif
  end subroutine ps_put


  !> Write the ready slots from next on, freeing each, up to the first slot without its block.
  subroutine ps_drain(s)
    type(partStream), intent(inout) :: s
    character(len=:), allocatable :: tmp
    integer :: i
    integer(I8) :: n
    do while (s%next <= s%last)
      i = s%next - s%first + 1
      select case (s%st(i))
      case (ST_WAIT)
        exit
      case (ST_MEM)
        n = len(s%mem(i)%b, kind=I8)
        call ps_out(s, s%mem(i)%b, gword(s%group, s%next), s%id(i))
        deallocate(s%mem(i)%b)
        !$OMP ATOMIC UPDATE
        held = held - n
      case (ST_SPILL)
        allocate(character(len=s%nb(i)) :: tmp)
        read(s%spill, pos=s%off(i)) tmp
        call ps_out(s, tmp, gword(s%group, s%next), s%id(i))
        deallocate(tmp)
      end select
      s%st(i) = ST_NONE
      s%next = s%next + 1
    enddo
  end subroutine ps_drain


  !> Stream k's file is open on unit, empty (master, outside the parcel loops). name: the file's name, for the warning
  !  on a failure; ios: the status of its open (nonzero: nothing is written, the stream drops its bytes).
  subroutine ps_open(k, unit, name, ios)
    integer, intent(in) :: k, unit
    character(len=*), intent(in), optional :: name
    integer, intent(in), optional :: ios
    ps(k)%on = .true.
    ps(k)%unit = unit
    ps(k)%first = 1; ps(k)%last = 0; ps(k)%next = 1; ps(k)%group = 0
    indexOn = mpi_size_ > 1
    ps(k)%nix = 0
    ps(k)%pos = 1
    if (indexOn .and. .not. allocated(ps(k)%ix)) allocate(ps(k)%ix(4, 1024))
    ps(k)%name = ''
    if (present(name)) ps(k)%name = name
    if (allocated(ps(k)%part)) deallocate(ps(k)%part)
    ps(k)%ios = 0
    if (present(ios)) ps(k)%ios = ios
    ps(k)%opened = ps(k)%ios == 0
  end subroutine ps_open


  !> Stream k's file name, a whole file of this sweep: written under the temporary name of Lib_AtomicFile and put in
  !  the place of name at ps_close, in mode ('true', 'nosync', 'false': in place). A rank's shard is renamed without
  !  the sync: the merged file takes mode (master, outside the parcel loops).
  subroutine ps_create(k, name, mode)
    integer, intent(in) :: k
    character(len=*), intent(in) :: name, mode
    integer :: u, ios
    character(len=:), allocatable :: m, part
    m = trim(mode)
    if (mpi_size_ > 1 .and. .not. atomic_in_place(m)) m = 'nosync'
    part = atomic_part_name(name, m)
    u = 0
    open(newunit=u, file=part, access='stream', form='unformatted', status='replace', iostat=ios)
    call ps_open(k, u, name, ios)
    ps(k)%part = part
    ps(k)%mode = m
  end subroutine ps_create


  !> The zone title of stream k's next group (master, outside the parcel loops): `ZONE T="Mat <mat> Group<g, I3>`.
  subroutine ps_zone(k, title)
    integer, intent(in) :: k
    character(len=*), intent(in) :: title
    ps(k)%zone = title
  end subroutine ps_zone


  !> A header or zone line of stream k's file (master, outside the parcel loops): group 0 or key 0, a line every rank's
  !  shard holds.
  subroutine ps_text(k, text, group, key)
    integer, intent(in) :: k, group, key
    character(len=*), intent(in) :: text
    if (.not. recOn .or. partBin) return
    call ps_out(ps(k), text, group, int(key, I8))
  end subroutine ps_text


  !> Write bytes to the stream's file; when decomposed, index them as (group, key, offset, length). After a failed open
  !  or write nothing more is written.
  subroutine ps_out(s, bytes, group, key)
    type(partStream), intent(inout) :: s
    character(len=*), intent(in) :: bytes
    integer,     intent(in) :: group
    integer(I8), intent(in) :: key
    integer(I8), allocatable :: tmp(:,:)
    if (s%ios /= 0) return
    write(s%unit, iostat=s%ios) bytes
    if (s%ios /= 0) return
    if (.not. indexOn) return
    if (s%nix == size(s%ix, 2)) then
      allocate(tmp(4, 2*size(s%ix, 2)))
      tmp(:, 1:s%nix) = s%ix(:, 1:s%nix)
      call move_alloc(tmp, s%ix)
    endif
    s%nix = s%nix + 1
    s%ix(:, s%nix) = [int(group, I8), int(key, I8), s%pos, len(bytes, kind=I8)]
    s%pos = s%pos + len(bytes, kind=I8)
  end subroutine ps_out


  !> Close stream k's file and its spill file (a scratch file, deleted). Decomposed: the index must tile the file, and it
  !  is gathered on the root rank into idx after the close, so the root opens no shard before its rank closed it
  !  (collective: every rank closes the same streams in the same order). A file of ps_create takes its name, or is
  !  removed after a failure; a file the close left cut (close_output) is a failure. Decomposed, the ranks agree on
  !  idx%status, the first failure of any rank's shard: a failure removes every rank's shard and the merge warns. A
  !  failure of a file that is not merged is a warning of the root rank; the run goes on.
  subroutine ps_close(k, idx)
    integer, intent(in) :: k
    type(partIndex), intent(inout) :: idx
    integer(I8) :: p
    integer :: ios, r
    integer, allocatable :: st(:)
    if (.not. ps(k)%on) return
    if (indexOn) then
      if (ps(k)%ios == 0) then
        inquire(unit=ps(k)%unit, pos=p)
        if (p /= ps(k)%pos) call mpi_abort_all('IGLOO: a particle file holds bytes its block index does not')
      endif
    endif
    if (ps(k)%spillOpen) close(ps(k)%spill)
    ps(k)%spillOpen = .false.
    !> a unit whose open failed is not open; the file it is open on: the temporary name of ps_create, else the name
    if (ps(k)%opened) then
      if (allocated(ps(k)%part)) then
        ios = close_output(ps(k)%unit, ps(k)%part)
      else
        ios = close_output(ps(k)%unit, ps(k)%name)
      endif
      if (ps(k)%ios == 0) ps(k)%ios = ios
    endif
    ps(k)%on = .false.
    ps(k)%opened = .false.
    if (indexOn) call mpi_gather_i8(ps(k)%ix, 4*ps(k)%nix, idx%rows, idx%cnt)
    if (allocated(ps(k)%part)) then
      if (ps(k)%ios == 0) then
        ps(k)%ios = atomic_commit(ps(k)%part, ps(k)%name, ps(k)%mode)
      else
        call atomic_abort(ps(k)%part, ps(k)%name)
      endif
    endif
    idx%status = ps(k)%ios
    if (indexOn) then
      !> every rank's status, so that the shards are all in place or none
      allocate(st(0:mpi_size_-1))
      st = 0
      st(mpi_rank_) = ps(k)%ios
      call mpi_allreduce_sum_i4_array(st, mpi_size_)
      idx%status = 0
      do r = 0, mpi_size_-1
        if (st(r) == 0) cycle
        idx%status = st(r)
        exit
      enddo
      !> a shard is a part of the merged file: none stays when one failed (the merge warns)
      if (idx%status /= 0) call remove_path(ps(k)%name)
      return
    endif
    if (idx%status /= 0 .and. mpi_is_root) &
      write(*,'(A,I0,A)') ' [WARNING] '//ps(k)%name//' was not written (status ', idx%status, ')'
  end subroutine ps_close


  !> Open the window of a parcel loop of group over slots first..last on every open stream; skip marks the slots whose
  !  parcel is not integrated here (master, before the loop).
  subroutine ps_begin(first, last, skip, group)
    integer, intent(in) :: first, last, group
    logical, intent(in) :: skip(first:)
    integer :: k, n
    n = max(last - first + 1, 0)
    segOn = block_mode()
    if (segOn) then
      if (group >= SEG_RADIX) call mpi_abort_all('IGLOO: block mode: a material with more than 1023 groups')
      if (allocated(segWin)) deallocate(segWin, segShow)
      allocate(segWin(first:max(first, last)), segShow(first:max(first, last)))
      segWin = 0; segShow = .false.
    endif
    do k = 1, size(ps)
      if (.not. ps(k)%on) cycle
      call ps_grow(ps(k), n)
      ps(k)%first = first; ps(k)%last = last; ps(k)%next = first; ps(k)%spillEnd = 1; ps(k)%group = group
      if (n > 0) ps(k)%st(1:n) = merge(ST_NONE, ST_WAIT, skip(first:last))
      call ps_drain(ps(k))
    enddo
    held = 0; heldMax = 0; spilled = 0; largest = 0
  end subroutine ps_begin


  !> Block mode: the segment of the parcel in slot (its blocks' index items carry it; show: its trajectory zone is
  !  titled with it); a no-op otherwise. Distinct slots: race-free inside the parcel loop.
  subroutine rec_slot_segment(slot, seg, show)
    integer, intent(in) :: slot, seg
    logical, intent(in) :: show
    if (.not. segOn) return
    if (seg >= SEG_RADIX) then
      call region_fail('IGLOO: block mode: a parcel crossed more than 1023 rank faces')
      return
    endif
    if (slot < lbound(segWin, 1) .or. slot > ubound(segWin, 1)) return
    segWin(slot) = seg
    segShow(slot) = show
  end subroutine rec_slot_segment


  !> An index item's group word: the group; in block mode group + SEG_RADIX*(the slot's segment).
  integer function gword(group, slot)
    integer, intent(in) :: group, slot
    gword = group
    if (.not. segOn) return
    if (slot >= lbound(segWin, 1) .and. slot <= ubound(segWin, 1)) gword = group + SEG_RADIX*segWin(slot)
  end function gword


  !> Room for n slots.
  subroutine ps_grow(s, n)
    type(partStream), intent(inout) :: s
    integer, intent(in) :: n
    if (allocated(s%st)) then
      if (size(s%st) >= n) return
      deallocate(s%st, s%nb, s%id, s%off, s%mem)
    endif
    allocate(s%st(max(n, 1)), s%nb(max(n, 1)), s%id(max(n, 1)), s%off(max(n, 1)), s%mem(max(n, 1)))
  end subroutine ps_grow


  !> Close the window of the loop just joined (master, after the failure check): write what is left, check that every
  !  slot was written and nothing is held, and hand the window's figures to the timing report.
  subroutine ps_end()
    integer :: k
    do k = 1, size(ps)
      if (.not. ps(k)%on) cycle
      call ps_drain(ps(k))
      if (ps(k)%next <= ps(k)%last) call mpi_abort_all('IGLOO: a parcel of the loop left no block for a particle file')
    enddo
    if (held /= 0) call mpi_abort_all('IGLOO: the particle-file window still holds bytes after its loop')
    call tm_window(budget, heldMax, spilled, largest)
  end subroutine ps_end


  !> The layout of stream's rows for the material at hand (time: out-time; frozen: a group solidifies; surface: a P2T
  !  material's surface temperature in the trajectory rows), as trajRow, snapRow and writeExitRow choose it.
  pure integer function rec_layout(stream, time, frozen, surface) result(lay)
    integer, intent(in) :: stream
    logical, intent(in) :: time, frozen, surface
    select case (stream)
    case (STR_TRAJ)
      if (surface) then
        lay = merge(L_ROW_TS, L_ROW_S, time)
      elseif (time .and. frozen) then
        lay = L_ROW_TF
      elseif (time) then
        lay = L_ROW_T
      elseif (frozen) then
        lay = L_ROW_F
      else
        lay = L_ROW
      endif
    case (STR_EXIT)
      lay = L_EXIT
      if (time .and. frozen) then
        lay = L_EXIT_TF
      elseif (time) then
        lay = L_EXIT_T
      elseif (frozen) then
        lay = L_EXIT_F
      endif
    case (STR_PLANE)
      lay = L_PLANE
    case (STR_SNAP)
      lay = merge(L_ROW_TF, L_ROW_T, frozen)
    case (STR_SCAT)
      lay = merge(L_SCAT_F, L_SCAT, frozen)
    case default
      lay = L_INJ
    end select
  end function rec_layout


  !> Stream k's header (master, outside the parcel loops; text: the `variables=` line, LF included). Text files: the
  !  line. Binary files: magic, version, stream, sizes, per column a name, a numpy type and the text descriptor, the
  !  material, the line and the zone line of a file with one zone (the scatter file, a time-accurate run's exit
  !  records; '' for the others); the columns are group[, parent, image] then layout lay's fields.
  subroutine ps_head(k, text, matName, ngroups, lay, zone)
    integer, intent(in) :: k, ngroups, lay
    character(len=*), intent(in) :: text, matName, zone
    if (.not. recOn) return
    if (.not. partBin) then
      call ps_out(ps(k), text, 0, 0_I8)
      return
    endif
    call ps_layout(k, lay)
    call ps_out(ps(k), ps_head_bin(k, text, matName, ngroups, lay, zone), 0, 0_I8)
  end subroutine ps_head


  !> The header of stream k's binary particle file (ps_head's bytes; after rec_setup): magic, version, stream,
  !  header and row sizes, the columns (name, type, descriptor), the material, the variables text and the zone.
  !  narrow: the ID columns' descriptors at the narrow widths (I8, the plane's I10), the rest as compiled.
  function ps_head_bin(k, text, matName, ngroups, lay, zone, narrow) result(hb)
    integer, intent(in) :: k, ngroups, lay
    character(len=*), intent(in) :: text, matName, zone
    logical, intent(in), optional :: narrow
    character(len=:), allocatable :: hb
    character(len=6), parameter :: LEAD(3) = [character(len=6) :: 'group', 'parent', 'image']
    character(len=16), allocatable :: nm(:)
    character(len=:), allocatable :: line
    character(len=16) :: name
    character(len=8) :: w8, ty, ds
    character(len=4) :: w4
    integer :: nlead, nc, c, h, p
    line = text
    if (len(line) > 0) then
      if (line(len(line):) == LF) line = line(:len(line)-1)
    endif
    call header_names(line, nm)
    nlead = 1
    if (k == STR_TRAJ) nlead = 3
    nc = nlead + spec(lay)%nf
    if (size(nm) /= spec(lay)%nf) call mpi_abort_all('IGLOO: the names and the layout of a binary particle file disagree')
    h = 8*((56 + 32*nc + len_trim(matName) + len(line) + len(zone) + 7)/8)
    allocate(character(len=h) :: hb)
    hb = repeat(achar(0), h)
    hb(1:8)   = 'IGLOOPRT'
    hb(9:12)  = transfer(1_I4, w4)
    hb(13:16) = transfer(int(k, I4), w4)
    hb(17:24) = transfer(int(h, I8), w8)
    hb(25:32) = transfer(int(8*nc, I8), w8)
    hb(33:36) = transfer(int(nc, I4), w4)
    hb(37:40) = transfer(int(ngroups, I4), w4)
    hb(41:44) = transfer(int(len_trim(matName), I4), w4)
    hb(45:48) = transfer(int(len(line), I4), w4)
    hb(49:52) = transfer(int(len(zone), I4), w4)
    p = 56
    do c = 1, nc
      if (c <= nlead) then
        name = LEAD(c); ty = '<i8'; ds = '-'
      else
        name = nm(c - nlead); ty = '<f8'
        if (spec(lay)%kind(c - nlead) == KI .or. spec(lay)%kind(c - nlead) == KJ) ty = '<i8'
        ds = descriptor(spec(lay), c - nlead)
        if (present(narrow)) then
          if (narrow .and. spec(lay)%kind(c - nlead) == KJ) write(ds, '(A,I0)') 'I', merge(10, 8, lay == L_PLANE)
        endif
      endif
      hb(p+1:p+16) = name; hb(p+17:p+24) = ty; hb(p+25:p+32) = ds
      p = p + 32
    enddo
    hb(p+1:p+len_trim(matName)) = trim(matName); p = p + len_trim(matName)
    hb(p+1:p+len(line)) = line; p = p + len(line)
    hb(p+1:p+len(zone)) = zone
  end function ps_head_bin


  !> Stream k's binary rows take layout lay in a file whose header is already written (a file appended to; master,
  !  outside the parcel loops).
  subroutine ps_layout(k, lay)
    integer, intent(in) :: k, lay
    ps(k)%nlead = merge(3, 1, k == STR_TRAJ)
    ps(k)%lay   = lay
    ps(k)%ncol  = ps(k)%nlead + spec(lay)%nf
  end subroutine ps_layout


  !> The file at path begins with head (a particle file's header: ps_head_bin's bytes, or a text file's first lines).
  logical function ps_head_fits(path, head) result(ok)
    character(len=*), intent(in) :: path, head
    character(len=:), allocatable :: got
    integer(I8) :: n
    integer :: u, ios
    ok = .false.
    open(newunit=u, file=path, status='old', access='stream', form='unformatted', action='read', iostat=ios)
    if (ios /= 0) return
    inquire(unit=u, size=n)
    if (n >= len(head, kind=I8)) then
      allocate(character(len=len(head)) :: got)
      read(u, iostat=ios) got
      ok = ios == 0 .and. got == head
    endif
    close(u)
  end function ps_head_fits


  !> The first len(head) bytes of the binary particle file at path replaced by head, a header of the same size (a
  !  continued file begun at the narrow ID columns takes the wide descriptors; its rows are kept).
  subroutine ps_head_put(path, head)
    character(len=*), intent(in) :: path, head
    integer :: u, ios
    open(newunit=u, file=path, status='old', access='stream', form='unformatted', action='readwrite', iostat=ios)
    if (ios /= 0) call mpi_abort_all('IGLOO: '//path//': its header cannot be rewritten')
    write(u, pos=1, iostat=ios) head
    close(u)
    if (ios /= 0) call mpi_abort_all('IGLOO: '//path//': its header cannot be rewritten')
  end subroutine ps_head_put


  !> The text descriptor of field j of a layout: Fw.d, Ew.dEe, ESw.dEe or Iw.
  function descriptor(sp, j) result(ds)
    type(fmtSpec), intent(in) :: sp
    integer, intent(in) :: j
    character(len=8) :: ds
    select case (sp%kind(j))
    case (KF)
      write(ds, '(A,I0,A,I0)') 'F', sp%w(j), '.', sp%d(j)
    case (KE)
      write(ds, '(A,I0,A,I0,A,I0)') 'E', sp%w(j), '.', sp%d(j), 'E', sp%e(j)
    case (KES)
      write(ds, '(A,I0,A,I0,A,I0)') 'ES', sp%w(j), '.', sp%d(j), 'E', sp%e(j)
    case default
      write(ds, '(A,I0)') 'I', sp%w(j)
    end select
  end function descriptor


  !> The quoted names of a `variables=` line, each a plain name (clean_name).
  subroutine header_names(line, nm)
    character(len=*), intent(in) :: line
    character(len=16), allocatable, intent(out) :: nm(:)
    integer :: i, j, q
    q = 0
    do i = 1, len(line)
      if (line(i:i) == '"') q = q + 1
    enddo
    allocate(nm(q/2))
    q = 0; j = 1
    do i = 1, len(line)
      if (line(i:i) /= '"') cycle
      q = q + 1
      if (mod(q, 2) == 1) then
        j = i + 1
      else
        nm(q/2) = clean_name(line(j:i-1))
      endif
    enddo
  end subroutine header_names


  !> A Tecplot name as a plain one: <greek>a</greek> -> alpha, <sub> -> _, </sub> dropped.
  function clean_name(s) result(t)
    character(len=*), intent(in) :: s
    character(len=:), allocatable :: t
    t = swap(swap(swap(s, '<greek>a</greek>', 'alpha'), '<sub>', '_'), '</sub>', '')
  end function clean_name


  !> s with every occurrence of a replaced by b.
  recursive function swap(s, a, b) result(t)
    character(len=*), intent(in) :: s, a, b
    character(len=:), allocatable :: t
    integer :: i
    i = index(s, a)
    if (i == 0) then
      t = s
    else
      t = s(:i-1)//b//swap(s(i+len(a):), a, b)
    endif
  end function swap


  !> The rows of list as one binary block of stream's file (slot, parcel id; a trajectory's parent): per row the group,
  !  a trajectory's parent and image, then the layout's fields, an I field as int64 and the others as real64.
  subroutine rec_emit_bin(list, stream, slot, id, parent)
    type(recList), intent(inout) :: list
    integer,     intent(in) :: stream, slot
    integer(I8), intent(in) :: id, parent
    character(len=:), allocatable :: buf
    character(len=8) :: w8
    integer(I8) :: grp
    integer :: k, c, n, b, img, lay, nc, nlead
    !> the header's figures and the loop's group, set by the master before the loop
    lay = ps(stream)%lay; nc = ps(stream)%ncol; nlead = ps(stream)%nlead; grp = int(ps(stream)%group, I8)
    if (list%n == 0 .or. list%full .or. int(8*nc, I8)*list%n > MAXBLK) then
      if (list%full .or. int(8*nc, I8)*list%n > MAXBLK) call tooLarge(stream, id)
      call ps_hand(stream, slot, id, '')
    elseif (list%lay /= lay .or. spec(lay)%nf + nlead /= nc) then
      call region_fail('IGLOO: a parcel''s rows do not match the layout of its binary particle file')
      call ps_hand(stream, slot, id, '')
    else
      allocate(character(len=8*nc*list%n) :: buf)
      n = 0; b = 0; img = 0
      do k = 1, list%n
        !> a trajectory's image: that of the last break at or before row k
        do while (b < list%nbrk)
          if (list%brk(1, b+1) > k) exit
          b = b + 1
          img = list%brk(2, b)
        enddo
        call put(transfer(grp, w8))
        if (nlead == 3) then
          call put(transfer(int(parent, I8), w8))
          call put(transfer(int(img, I8), w8))
        endif
        do c = 1, spec(lay)%nf
          if (spec(lay)%kind(c) == KI) then
            call put(transfer(as_i8(list%v(c, k)), w8))
          else
            call put(transfer(list%v(c, k), w8))
          endif
        enddo
      enddo
      call ps_hand(stream, slot, id, buf)
    endif
    list%n = 0; list%nbrk = 0; list%full = .false.
  contains
    subroutine put(w)
      character(len=8), intent(in) :: w
      buf(n+1:n+8) = w
      n = n + 8
    end subroutine put
  end subroutine rec_emit_bin


  !> An I field's value as int64 (each one an int32 cast, so nint = fmt_row's int); NaN, Inf, |x| >= 2**53: -huge.
  elemental integer(I8) function as_i8(x)
    real(R8), intent(in) :: x
    as_i8 = -huge(1_I8)
    if (abs(x) < 9007199254740992._R8) as_i8 = nint(x, I8)
  end function as_i8


  !> CRC-64/XZ of the bytes b: the reflected ECMA-182 polynomial, initial value and final xor all ones (check value of
  !  '123456789': 995DC9BBDF1939FA). Shifts and xors only (serial: the table is built at the first call).
  integer(I8) function rec_crc64(b) result(c)
    character(len=*), intent(in) :: b
    integer(I8) :: v, poly
    integer :: i, j
    if (.not. crcReady) then
      poly = ior(ishft(int(z'C96C5795', I8), 32), int(z'D7870F42', I8))
      do i = 0, 255
        v = int(i, I8)
        do j = 1, 8
          if (btest(v, 0)) then
            v = ieor(ishft(v, -1), poly)
          else
            v = ishft(v, -1)
          endif
        enddo
        crcTab(i) = v
      enddo
      crcReady = .true.
    endif
    c = not(0_I8)
    do i = 1, len(b)
      c = ieor(crcTab(iand(ieor(c, iand(int(ichar(b(i:i)), I8), 255_I8)), 255_I8)), ishft(c, -8))
    enddo
    c = not(c)
  end function rec_crc64


  !> The check a population file keeps of a record: rec_crc64 of the last min(n, REC_TAIL) of the first n bytes of the
  !  file at path; ios 0 when read.
  subroutine rec_tail_sum(path, n, crc, ios)
    character(len=*), intent(in)  :: path
    integer(I8),      intent(in)  :: n
    integer(I8),      intent(out) :: crc
    integer,          intent(out) :: ios
    character(len=:), allocatable :: b
    integer(I8) :: k
    integer :: u
    crc = 0_I8
    ios = 0
    k = max(0_I8, min(n, REC_TAIL))
    allocate(character(len=k) :: b)
    if (k > 0_I8) then
      open(newunit=u, file=path, status='old', access='stream', form='unformatted', action='read', iostat=ios)
      if (ios /= 0) return
      read(u, pos=n-k+1_I8, iostat=ios) b
      close(u)
      if (ios /= 0) return
    endif
    crc = rec_crc64(b)
  end subroutine rec_tail_sum


  !> The first n bytes of the record at path end a row (or its header) of a file whose header is head: binary, n is
  !  the header's size H plus whole rows of its size R (both in head); text, n reaches past head and its byte n is a
  !  line feed.
  logical function rec_row_end(path, n, head, binary) result(ok)
    character(len=*), intent(in) :: path, head
    integer(I8),      intent(in) :: n
    logical,          intent(in) :: binary
    integer(I8) :: h, r
    character :: c
    integer :: u, ios
    ok = .false.
    if (binary) then
      if (len(head) < 32) return
      h = transfer(head(17:24), 0_I8)
      r = transfer(head(25:32), 0_I8)
      ok = r > 0_I8 .and. n >= h
      if (ok) ok = mod(n - h, r) == 0_I8
      return
    endif
    if (n < len(head, kind=I8)) return
    open(newunit=u, file=path, status='old', access='stream', form='unformatted', action='read', iostat=ios)
    if (ios /= 0) return
    read(u, pos=n, iostat=ios) c
    close(u)
    ok = ios == 0 .and. c == LF
  end function rec_row_end


  !> The first n bytes of the record at path end a row of it, against its own header (rec_row_end: binary, the header
  !  size and the row size the file holds; text, a line feed at byte n).
  logical function rec_at_row_end(path, n, binary) result(ok)
    character(len=*), intent(in) :: path
    integer(I8),      intent(in) :: n
    logical,          intent(in) :: binary
    character(len=32) :: h
    integer :: u, ios
    ok = .false.
    if (.not. binary) then
      ok = rec_row_end(path, n, '', .false.)
      return
    endif
    open(newunit=u, file=path, status='old', access='stream', form='unformatted', action='read', iostat=ios)
    if (ios /= 0) return
    read(u, pos=1, iostat=ios) h
    close(u)
    if (ios == 0) ok = rec_row_end(path, n, h, .true.)
  end function rec_at_row_end


  !> The record at path cut in place to its first n bytes (POSIX truncate: no copy, the inode and the mode kept), then
  !  forced to the disk when sync; status 0 when cut, -1 a failed truncate, -2 a length past off_t, else the read's
  !  status; synced: the sync's errno after a cut (0 when synced or not asked). bytes, rows: what the cut drops,
  !  counted from the bytes past n (r > 0: the whole binary rows of r bytes; r = 0: the text lines, by their line
  !  feeds).
  subroutine rec_cut(path, n, sync, r, rows, bytes, status, synced)
    character(len=*), intent(in)  :: path
    integer(I8),      intent(in)  :: n, r
    logical,          intent(in)  :: sync
    integer(I8),      intent(out) :: rows, bytes
    integer,          intent(out) :: status, synced
    integer(I8), parameter :: CHUNK = 67108864_I8
    character(len=:), allocatable :: b
    integer(I8) :: sz, p, k, i
    integer :: ui
    rows = 0_I8; bytes = 0_I8
    status = -2
    synced = 0
    if (n < 0_I8 .or. n > int(huge(0_c_long), I8)) return
    open(newunit=ui, file=path, status='old', access='stream', form='unformatted', action='read', iostat=status)
    if (status /= 0) return
    inquire(unit=ui, size=sz)
    bytes = sz - n
    if (r > 0_I8) then
      rows = bytes/r
    else
      p = n + 1_I8
      do while (p <= sz .and. status == 0)
        k = min(CHUNK, sz - p + 1_I8)
        allocate(character(len=k) :: b)
        read(ui, pos=p, iostat=status) b
        if (status == 0) then
          do i = 1_I8, k
            if (b(i:i) == LF) rows = rows + 1_I8
          enddo
        endif
        deallocate(b)
        p = p + k
      enddo
    endif
    close(ui)
    if (status /= 0) return
    status = rec_truncate(path, n)
    if (status == 0 .and. sync) synced = sync_path(path)
  end subroutine rec_cut


  !> The file at path set in place to a length of n bytes (POSIX truncate: past its end, zero bytes added; a symbolic
  !  link followed): 0 when set, -1 a truncate that failed, -2 a length below 0 or past off_t.
  integer function rec_truncate(path, n) result(status)
    character(len=*), intent(in) :: path
    integer(I8),      intent(in) :: n
    status = -2
    if (n < 0_I8 .or. n > int(huge(0_c_long), I8)) return
    status = int(c_truncate(trim(path)//c_null_char, int(n, c_long)))
  end function rec_truncate

end module IGLOO_records
