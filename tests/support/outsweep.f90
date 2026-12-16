!> The non-writing sweep (obj_IGLOO%set_output): three sweeps of one pinned population through a steady gas,
!  sweep 0 written untagged, sweep 1 not written (tag -n), sweep 2 written (tag -s2); with the argument `all` (the
!  reference run) every sweep written under the same tags, with `first` sweep 0 not written and sweeps 1 and 2 written.
!  After each solve the source, euler and wall arrays are dumped raw to OUTPUT/mem-<sweep>.bin; tools/check_outsweep.py
!  compares them, the files and the printed lines.
program outsweep
  use IGLOO_module,  only: obj_IGLOO
  use IGLOO_Mod_MPI, only: mpi_init_env, mpi_finalize_env
  implicit none
  type(obj_IGLOO) :: s
  character(len=3), parameter :: TAGS(0:2) = [character(len=3) :: '', '-n', '-s2']
  character(len=1) :: c
  character(len=8) :: mode   !> 'all': the reference run, every sweep written; 'first': sweep 0 not written
  logical :: wr
  integer :: sweep, u, nArr
  integer(8) :: nVal, nNonZero

  call mpi_init_env()
  mode = ''
  if (command_argument_count() > 0) call get_command_argument(1, mode)
  call s%setup_static()
  do sweep = 0, 2
    write(*,'(/A,I0,A/)') ' ======== outsweep: SWEEP ', sweep, ' ========'
    wr = sweep /= 1 .or. mode == 'all'
    if (mode == 'first') wr = sweep /= 0
    call s%set_output(wr, trim(TAGS(sweep)))
    call s%reset_state()
    call s%solve()
    write(c,'(I1)') sweep
    call dump('OUTPUT/mem-'//c//'.bin')
    call s%writeout()
  enddo
  call mpi_finalize_env()

contains

  !> The arrays a parent reads after a solve, raw, in a fixed order; the witness line counts them.
  subroutine dump(file)
    character(len=*), intent(in) :: file
    integer :: b, f
    open(newunit=u, file=file, access='stream', form='unformatted', status='replace')
    nArr = 0; nVal = 0; nNonZero = 0
    do b = 1, size(s%source)
      if (allocated(s%source(b)%sourceMass)) call put4(s%source(b)%sourceMass)
      if (allocated(s%source(b)%sourceMom))  call put4(s%source(b)%sourceMom)
      if (allocated(s%source(b)%sourceEn))   call put3(s%source(b)%sourceEn)
      do f = 1, size(s%euler, 2)
        if (allocated(s%euler(b,f)%density))     call put3(s%euler(b,f)%density)
        if (allocated(s%euler(b,f)%velocity))    call put4(s%euler(b,f)%velocity)
        if (allocated(s%euler(b,f)%temperature)) call put3(s%euler(b,f)%temperature)
        if (allocated(s%euler(b,f)%np))          call put3(s%euler(b,f)%np)
      enddo
      if (allocated(s%wall)) then
        do f = 1, 6
          if (allocated(s%wall(b)%face(f)%acc)) call put4(s%wall(b)%face(f)%acc)
        enddo
      endif
    enddo
    close(u)
    write(*,'(A,A,A,I0,A,I0,A,I0,A)') ' [outsweep] ', file, ': ', nArr, ' arrays, ', nVal, ' values, ', nNonZero, &
      ' non-zero'
  end subroutine dump

  subroutine put3(a)
    real(8), intent(in) :: a(:,:,:)
    write(u) a
    nArr = nArr + 1; nVal = nVal + size(a, kind=8); nNonZero = nNonZero + count(a /= 0._8, kind=8)
  end subroutine put3

  subroutine put4(a)
    real(8), intent(in) :: a(:,:,:,:)
    write(u) a
    nArr = nArr + 1; nVal = nVal + size(a, kind=8); nNonZero = nNonZero + count(a /= 0._8, kind=8)
  end subroutine put4

end program outsweep
