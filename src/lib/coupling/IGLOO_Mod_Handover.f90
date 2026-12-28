!> Block mode: parcels handed between MPI ranks in one round. Each rank lists the packets it sends with their
!  destination ranks (outbox_add); every rank exchanges its counts with every rank (MPI_Alltoall), then its packets
!  (MPI_Alltoallv); a receiver gets them in (source rank, send order). Serial, outside OpenMP regions
!  (MPI_THREAD_FUNNELED); exchange_packets is collective.
module IGLOO_Mod_Handover
  use, intrinsic :: iso_fortran_env, only: I8 => int64
#ifdef USE_MPI
  use mpi
#endif
  use IGLOO_Mod_MPI, only: mpi_size_, check_mpi_error, mpi_abort_all
  implicit none
  private
  public :: outbox_add, outbox_clear, exchange_packets

  !> Where a time-accurate hand-over happens: a stage of a step, the end of its events (the steady sweep's is
  !  obj_IGLOO's handOverSweep)
  integer, parameter, public :: HO_STAGE = 1, HO_EVENTS = 2

  !> The packets this rank sends in one round: words w(1:nw); packet j is w(off(j)+1 : off(j)+len(j)), for rank dest(j)
  type, public :: outbox
    integer(I8), allocatable :: w(:)
    integer,     allocatable :: dest(:), off(:), len(:)
    integer :: nw = 0, np = 0
  end type outbox

contains

  !> Empty the box, keeping its storage.
  subroutine outbox_clear(ob)
    type(outbox), intent(inout) :: ob
    ob%nw = 0; ob%np = 0
  end subroutine outbox_clear


  !> Append packet pk for rank dest.
  subroutine outbox_add(ob, pk, dest)
    type(outbox), intent(inout) :: ob
    integer(I8),  intent(in)    :: pk(:)
    integer,      intent(in)    :: dest
    integer(I8), allocatable :: tw(:)
    integer,     allocatable :: ti(:)
    if (dest < 0 .or. dest >= mpi_size_) call mpi_abort_all('IGLOO: a parcel handed to a rank that does not exist')
    if (.not. allocated(ob%w)) allocate(ob%w(1024), ob%dest(64), ob%off(64), ob%len(64))
    if (ob%nw + size(pk) > size(ob%w)) then
      allocate(tw(max(2*size(ob%w), ob%nw + size(pk))))
      tw(1:ob%nw) = ob%w(1:ob%nw)
      call move_alloc(tw, ob%w)
    endif
    if (ob%np == size(ob%dest)) then
      allocate(ti(2*ob%np)); ti(1:ob%np) = ob%dest(1:ob%np); call move_alloc(ti, ob%dest)
      allocate(ti(2*ob%np)); ti(1:ob%np) = ob%off(1:ob%np);  call move_alloc(ti, ob%off)
      allocate(ti(2*ob%np)); ti(1:ob%np) = ob%len(1:ob%np);  call move_alloc(ti, ob%len)
    endif
    ob%np = ob%np + 1
    ob%dest(ob%np) = dest; ob%off(ob%np) = ob%nw; ob%len(ob%np) = size(pk)
    ob%w(ob%nw+1:ob%nw+size(pk)) = pk
    ob%nw = ob%nw + size(pk)
  end subroutine outbox_add


  !> One round, collective (every rank calls it, its box empty or not): the packets of ob to their ranks; rw(1:nr) the
  !  words this rank receives, rank 0's packets first, each rank's in its send order (word 3 of a packet is its length).
  !  ob is emptied. At one rank nothing moves (nr = 0).
  subroutine exchange_packets(ob, rw, nr)
    type(outbox), intent(inout) :: ob
    integer(I8), allocatable, intent(out) :: rw(:)
    integer,     intent(out) :: nr
#ifdef USE_MPI
    integer, allocatable :: scnt(:), sdsp(:), rcnt(:), rdsp(:), fill(:)
    integer(I8), allocatable :: sw(:)
    integer :: r, j, ierr
#endif
    nr = 0
    if (mpi_size_ <= 1) then
      allocate(rw(0))
      call outbox_clear(ob)
      return
    endif
#ifdef USE_MPI
    allocate(scnt(0:mpi_size_-1), sdsp(0:mpi_size_-1), rcnt(0:mpi_size_-1), rdsp(0:mpi_size_-1), &
             fill(0:mpi_size_-1))
    scnt = 0
    do j = 1, ob%np
      scnt(ob%dest(j)) = scnt(ob%dest(j)) + ob%len(j)
    enddo
    sdsp(0) = 0
    do r = 1, mpi_size_-1
      sdsp(r) = sdsp(r-1) + scnt(r-1)
    enddo
    !> the send buffer by destination, each destination's packets in send order
    allocate(sw(max(1, ob%nw)))
    fill = sdsp
    do j = 1, ob%np
      sw(fill(ob%dest(j))+1 : fill(ob%dest(j))+ob%len(j)) = ob%w(ob%off(j)+1 : ob%off(j)+ob%len(j))
      fill(ob%dest(j)) = fill(ob%dest(j)) + ob%len(j)
    enddo
    call MPI_ALLTOALL(scnt, 1, MPI_INTEGER, rcnt, 1, MPI_INTEGER, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
    rdsp(0) = 0
    do r = 1, mpi_size_-1
      rdsp(r) = rdsp(r-1) + rcnt(r-1)
    enddo
    nr = sum(rcnt)
    allocate(rw(max(1, nr)))
    call MPI_ALLTOALLV(sw, scnt, sdsp, MPI_INTEGER8, rw, rcnt, rdsp, MPI_INTEGER8, MPI_COMM_WORLD, ierr)
    call check_mpi_error(ierr)
    call outbox_clear(ob)
#endif
  end subroutine exchange_packets

end module IGLOO_Mod_Handover
