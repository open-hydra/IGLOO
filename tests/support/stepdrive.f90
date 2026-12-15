!> A coupler of IGLOO's time-accurate population, on the case's gas-file. Run in a case directory:
!
!    pop <a.bin> <b.bin>    the population of input.ini written to a.bin, read back, written to b.bin
!
!  Numbers go to OUTPUT/step-log.txt (ES24.16E3); the case's check.py reads them.
program stepdrive
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  use IGLOO_module,         only: obj_IGLOO
  use IGLOO_Mod_MPI,        only: mpi_init_env, mpi_finalize_env
  use IGLOO_Mod_Population, only: writePopulation, readPopulation
  implicit none
  type(obj_IGLOO) :: igloo
  character(len=256) :: mode
  integer :: lg

  call mpi_init_env()
  call get_command_argument(1, mode)
  open(newunit=lg, file='OUTPUT/step-log.txt', status='replace', action='write')
  select case (trim(mode))
  case ('pop'); call run_pop()
  case default
    write(*,'(a)') ' usage: stepdrive pop <a.bin> <b.bin>'
    error stop 1
  end select
  close(lg)
  call mpi_finalize_env()

contains

  character(len=256) function sarg(k)
    integer, intent(in) :: k
    call get_command_argument(k, sarg)
  end function sarg


  subroutine run_pop()
    character(len=:), allocatable :: why
    real(R8) :: t
    integer  :: m, g, nlive
    call igloo%setup()
    call writePopulation(igloo%material, trim(sarg(2)), 0._R8)
    call emptyPopulation()
    call readPopulation(igloo%material, igloo%geoblock, trim(sarg(2)), t, why)
    if (len(why) > 0) then
      write(*,'(a)') ' [FAIL] read back: '//why
      error stop 1
    endif
    nlive = 0
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        nlive = nlive + igloo%material(m)%group(g)%nparticles
      enddo
    enddo
    call writePopulation(igloo%material, trim(sarg(3)), t)
    write(lg, '(a,es24.16e3)') 'POP time ', t
    write(lg, '(a,i0)') 'POP live ', nlive
  end subroutine run_pop


  !> Every slot of every group overwritten and the counts zeroed: the read-back must rebuild the population itself.
  subroutine emptyPopulation()
    integer :: m, g, ip
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        associate(gr => igloo%material(m)%group(g))
        do ip = 1, gr%nactive
          gr%particle(ip)%ID = 0; gr%particle(ip)%i = 0; gr%particle(ip)%rngState = 0
          gr%particle(ip)%time = -1._R8; gr%particle(ip)%npdot = 0._R8; gr%particle(ip)%mdot = 0._R8
          gr%particle(ip)%m = 0._R8; gr%particle(ip)%d = 0._R8; gr%particle(ip)%taU = 0._R8
        enddo
        gr%nactive = 0; gr%nparticles = 0; gr%lastID = 0
        end associate
      enddo
    enddo
  end subroutine emptyPopulation

end program stepdrive
