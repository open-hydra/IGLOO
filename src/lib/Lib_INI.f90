!> Runtime INI reader — keep in sync with the registry config/Register_IGLOO.f90 (the constants of the materials,
!  and their entries in it, are config/Material_Constants.f90's).
module IGLOO_IO_INI
  use, intrinsic :: iso_fortran_env, only : R8 => real64, int64
  use finer, only: file_ini
  implicit none
  private
  public :: read_IGLOO_input, reread_guards
  public :: select_material_models, finalize_material_models, read_breakup_constants, refuse_models_file

  type(file_ini), public :: fini   !> input.ini, as read_IGLOO_input loads it
  integer                :: error


contains


  !> The parcel guards of [IGLOO-Numerics], and time-end when it was set at start-up, read again from input.ini at
  !  the start of every sweep. A missing or invalid key keeps the value in force.
  subroutine reread_guards()
    use IGLOO_variables, only: nMaxRefl, tEnd, snapOn, setbackFrac, cornerOn
    use IGLOO_Mod_MPI,   only: mpi_is_root
    implicit none
    type(file_ini) :: f
    integer  :: e, n
    real(R8) :: t
    character(len=16) :: word
    call f%load(filename='input.ini', error=e)
    if (e /= 0) return
    call f%get(section_name='IGLOO-Numerics', option_name='max-reflections', val=n, error=e)
    if (e == 0 .and. n > 0) nMaxRefl = n
    call f%get(section_name='IGLOO-Numerics', option_name='graze-standoff', val=t, error=e)
    if (e == 0 .and. t > 0._R8) then
      setbackFrac = t
      if (mpi_is_root) write(*,'(A,ES10.3,A)') ' [IGLOO] graze-standoff of this sweep: ', setbackFrac, &
                                               ' parcel diameters'
    elseif (e == 0) then
      if (mpi_is_root) write(*,'(A,ES10.3,A)') ' [IGLOO] graze-standoff must be > 0: ignored, in force ', &
                                               setbackFrac, ' parcel diameters'
    endif
    word = ''
    call f%get(section_name='IGLOO-Numerics', option_name='corner-clear', val=word, error=e)
    if (e == 0 .and. (trim(adjustl(word)) == 'on' .or. trim(adjustl(word)) == 'off')) then
      cornerOn = trim(adjustl(word)) == 'on'
      if (mpi_is_root) write(*,'(A)') ' [IGLOO] corner-clear of this sweep: '//trim(adjustl(word))
    endif
    if (snapOn) then
      call f%get(section_name='IGLOO-Parameters', option_name='time-end', val=t, error=e)
      if (e == 0 .and. t > 0._R8) tEnd = t
    endif
    if (mpi_is_root) write(*,'(A,I0,A,ES10.3,A)') ' [IGLOO] guards of this sweep: max-reflections = ', nMaxRefl, &
                                                   ', time-end = ', tEnd, ' s'
  end subroutine reread_guards


  !> Reads input.ini: [IGLOO-Parameters], [IGLOO-IO], [IGLOO-Numerics], [IGLOO-Physics], [IGLOO-BC], [IGLOO-Erosion].
  !  The sections of the constants of the materials are read with the phase file (IGLOO_Material_Constants).
  subroutine read_IGLOO_input(method,srcSwitch,eulSwitch,gasfile,pos0,vel0,temp0,mdot,diam)
    use IGLOO_variables, only: llen, threshold, timeAccurate, populationFile
    implicit none
    character(len=2),      intent(out) :: method
    logical,               intent(out) :: srcSwitch, eulSwitch
    character(len=llen),   intent(out) :: gasfile
    real(R8), allocatable, intent(out) :: pos0(:,:), vel0(:,:), mdot(:), diam(:), temp0(:)

    call fini%load(filename='input.ini')
    call check_sections()
    call read_parameters()
    call read_time_accurate()
    call read_io(srcSwitch,eulSwitch,gasfile)
    call read_numerics()
    call read_physics()
    call read_bc(method,pos0,vel0,temp0,mdot,diam)
    call read_erosion()
    if (timeAccurate) then
      call check_time_accurate()
    elseif (len_trim(populationFile) > 0) then
      error stop 'IGLOO: [IGLOO-Parameters] population is read by a time-accurate run only'
    endif
  end subroutine read_IGLOO_input


  !> [IGLOO-Numerics] time-accurate (true or false, default false) and step-tolerance (> 0, default 1e-3).
  subroutine read_time_accurate()
    use IGLOO_variables, only: timeAccurate, stepTol
    implicit none
    character(len=100) :: word
    timeAccurate = .false.
    word = 'false'
    call fini%get(section_name='IGLOO-Numerics', option_name='time-accurate', val=word, error=error)
    if (error /= 0) word = 'false'
    select case (trim(adjustl(word)))
    case ('true', 'TRUE', 'True', 'T', '.true.')
      timeAccurate = .true.
    case ('false', 'FALSE', 'False', 'F', '.false.')
      timeAccurate = .false.
    case default
      write(*,'(A)') ' [ERROR] [IGLOO-Numerics] time-accurate = '//trim(word)//' is not valid: true or false'
      error stop 'IGLOO: [IGLOO-Numerics] time-accurate must be true or false'
    end select
    stepTol = 1.e-3_R8
    if (inSection('IGLOO-Numerics', 'step-tolerance')) then
      call fini%get(section_name='IGLOO-Numerics', option_name='step-tolerance', val=stepTol, error=error)
      if (error /= 0 .or. .not. (stepTol > 0._R8 .and. stepTol < huge(1._R8))) &
        error stop 'IGLOO: [IGLOO-Numerics] step-tolerance must be a number > 0'
    endif
  end subroutine read_time_accurate


  !> What a time-accurate run does not take: a body force, several MPI ranks, probe-ids, time-end and the
  !  equivalent eulerian field (out-file E, E+S, ALL; out-file absent is S). One notice lists the keys of the steady
  !  sweep it reads and ignores.
  subroutine check_time_accurate()
    use IGLOO_variables,   only: bodyForce, probeOn, snapOn, eulerSwitch, perCell
    use IGLOO_Mod_MPI,     only: mpi_size_, mpi_is_root, block_mode
    implicit none
    character(len=:), allocatable :: txt
    if (eulerSwitch) error stop 'IGLOO: [IGLOO-Numerics] time-accurate = true writes the coupling source only: '// &
                                'set [IGLOO-IO] out-file = S'
    if (bodyForce) error stop 'IGLOO: [IGLOO-Numerics] time-accurate = true takes no [IGLOO-Physics] body-accel'
    if (mpi_size_ > 1 .and. .not. block_mode()) error stop 'IGLOO: [IGLOO-Numerics] time-accurate = true runs on '// &
      'one MPI rank, or on several with an owner map (set_block_owner)'
    if (probeOn) error stop 'IGLOO: [IGLOO-Numerics] time-accurate = true takes no [IGLOO-Parameters] probe-ids'
    if (snapOn) error stop 'IGLOO: [IGLOO-Numerics] time-accurate = true takes no [IGLOO-Parameters] time-end'
    if (perCell > 0) then
      !> an injecting run takes the pinning keys and out-injection
      txt = keysSet('IGLOO-Numerics', [character(len=16) :: 'ode-solver', 'max-steps-ode', 'relative-tol', &
                    'absolute-tol', 'fail-after', 'max-inner-iter', 'mass-tol', 'max-reflections', &
                    'mollify', 'mollify-passes'])// &
            keysSet('IGLOO-IO', [character(len=16) :: 'out-traj', 'out-scatter', 'out-time', &
                    'traj-variables', 'print-dcell', 'print-dtime', 'print-ds', 'fsample-traj', 'scatter-floor', &
                    'stokes-length', 'plane-x'])// &
            keysSet('IGLOO-BC', [character(len=16) :: 'x', 'y', 'z', 'mdot', 'diam', 'temp0', 'up', 'vp', 'wp'])
    else
      txt = keysSet('IGLOO-Numerics', [character(len=16) :: 'ode-solver', 'max-steps-ode', 'relative-tol', &
                    'absolute-tol', 'fail-after', 'max-inner-iter', 'mass-tol', 'mdot-max', 'max-reflections', &
                    'mollify', 'mollify-passes'])// &
            keysSet('IGLOO-IO', [character(len=16) :: 'out-traj', 'out-scatter', 'out-injection', 'out-time', &
                    'traj-variables', 'print-dcell', 'print-dtime', 'print-ds', 'fsample-traj', 'scatter-floor', &
                    'stokes-length', 'plane-x'])// &
            keysSet('IGLOO-BC', [character(len=16) :: 'ds', 'ds-degen', 'x', 'y', 'z', 'mdot', 'diam', 'temp0', &
                    'up', 'vp', 'wp', 'fsample'])
    endif
    if (mpi_is_root .and. len(txt) > 0) write(*,'(A)') ' [IGLOO] time-accurate: keys of the steady sweep, '// &
                                                       'without effect here:'//txt
  end subroutine check_time_accurate


  !> The keys of the list set in the section, as ' [section] k1 k2 ...'; '' when none is.
  function keysSet(section, keys) result(txt)
    character(len=*), intent(in) :: section, keys(:)
    character(len=:), allocatable :: txt
    integer :: i
    txt = ''
    do i = 1, size(keys)
      if (inSection(section, trim(keys(i)))) txt = txt//' '//trim(keys(i))
    enddo
    if (len(txt) > 0) txt = ' ['//section//']'//txt
  end function keysSet


  !> True when the option is set in this section (FiNeR's own presence test searches every section).
  logical function inSection(section, option)
    character(len=*), intent(in) :: section, option
    inSection = fini%index(section_name=section, option_name=option) > 0
  end function inSection


  !> [IGLOO-Parameters]: phase name, end time, seed, probe IDs.
  subroutine read_parameters()
    use IGLOO_variables
    use IGLOO_Mod_MPI,   only: stop_text
    implicit none
    character(len=100) :: phaseName
    integer            :: n

    !> phase: ATLAS phase name => INPUT/<phase>-{phase.txt,properties.dat,bc.txt}; absent keeps the prefix in force.
    call fini%get(section_name='IGLOO-Parameters', option_name='phase', val=phaseName, error=error)
    if (error==0 .and. len_trim(adjustl(phaseName))>0) then
      phaseName = adjustl(phaseName)
      if (index(trim(phaseName),'-')>0) error stop '[ERROR] [IGLOO-Parameters] phase must not contain "-"'
      if (len_trim(phaseName)+1 > len(IGLOO_phase_prefix)) error stop '[ERROR] [IGLOO-Parameters] phase name too long'
      IGLOO_phase_prefix = trim(phaseName)//'-'
    endif
    !> Parcel end time [s]; absent or <= 0 = off (integrate until the parcel leaves the domain)
    call fini%get(section_name='IGLOO-Parameters', option_name='time-end', val=tEnd, error=error)
    if (error/=0 .or. .not.(tEnd>0._R8)) tEnd = huge(1._R8)
    snapOn = tEnd < huge(1._R8)
    !> The initial population of a time-accurate run; absent = empty.
    populationFile = ''
    call fini%get(section_name='IGLOO-Parameters', option_name='population', val=populationFile, error=error)
    if (error /= 0) populationFile = ''
    populationFile = adjustl(populationFile)
    !> RNG seed for stochastic injection-diameter sampling (optional; default 42)
    call fini%get(section_name='IGLOO-Parameters', option_name='seed', val=rng_seed, error=error)
    if (error/=0) rng_seed = 42
    !> probe-ids: debug subset of particle IDs (IDs and a-b intervals); absent => all.
    if (inSection('IGLOO-Parameters','probe-ids')) then
      n = fini%count_values(section_name='IGLOO-Parameters', option_name='probe-ids')
      if (n > 0) then
        block
          character(len=40) :: toks(n)
          integer :: t, ios, st
          integer(int64) :: d, lo, hi, ntot
          call fini%get(section_name='IGLOO-Parameters', option_name='probe-ids', val=toks, error=error)
          ntot = 0
          do t = 1, n
            call parse_id_token(toks(t), lo, hi, ios)
            if (ios /= 0) call stop_text('[ERROR] [IGLOO-Parameters] probe-ids: bad token "'//trim(toks(t))//'"')
            !> the list holds at most huge(1) IDs; hi - lo is exact once lo >= 0 or hi <= huge + lo
            if (lo < 0_int64) then
              if (hi > huge(1_int64) + lo) call stop_text('[ERROR] [IGLOO-Parameters] probe-ids: more than '// &
                                                         '2147483647 IDs (at "'//trim(toks(t))//'")')
            endif
            if (hi - lo >= int(huge(1), int64) - ntot) &
              call stop_text('[ERROR] [IGLOO-Parameters] probe-ids: more than 2147483647 IDs (at "'//trim(toks(t))//'")')
            ntot = ntot + (hi - lo + 1)
          enddo
          allocate(probeIDs(ntot), stat=st)
          if (st /= 0) call stop_text('[ERROR] [IGLOO-Parameters] probe-ids: the list of its IDs cannot be allocated')
          ntot = 0
          do t = 1, n
            call parse_id_token(toks(t), lo, hi, ios)
            do d = lo, hi; ntot = ntot + 1; probeIDs(ntot) = d; enddo
          enddo
          probeOn = .true.
        end block
      endif
    endif
    if (probeOn) write(*,'(a,i0,a)') '  >> PROBE MODE: integrating ', size(probeIDs), &
                                     ' selected particle ID(s) only [DEBUG]'

  contains

    !> Parse a probe-ids token (64-bit IDs): "N" => lo=hi=N; "A-B" => lo=A,hi=B. ios/=0 on malformed/reversed.
    subroutine parse_id_token(tok, lo, hi, ios)
      character(len=*), intent(in)  :: tok
      integer(int64),   intent(out) :: lo, hi
      integer,          intent(out) :: ios
      character(len=len(tok)) :: s
      integer :: d
      s = adjustl(tok)
      d = index(trim(s), '-')
      if (d > 1) then
        read(s(1:d-1), *, iostat=ios) lo
        if (ios == 0) read(s(d+1:), *, iostat=ios) hi
      else
        read(s, *, iostat=ios) lo
        hi = lo
      endif
      if (ios == 0 .and. hi < lo) ios = 1
    end subroutine parse_id_token

  end subroutine read_parameters


  !> [IGLOO-IO]: gas file, output switches, scatter cloud, trajectory rows, planes, timing.
  subroutine read_io(srcSwitch,eulSwitch,gasfile)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use IGLOO_variables
    use IGLOO_Mod_Timing,  only: timingOn
    use IGLOO_Mod_MPI,     only: mpi_is_root
    use IGLOO_Lib_Erosion, only: lowercase
    implicit none
    logical,             intent(out) :: srcSwitch, eulSwitch
    character(len=llen), intent(out) :: gasfile
    character(len=100) :: requiredOut
    character(len=100) :: word
    integer            :: n

    !> TEC gas solution file
    call fini%get(section_name='IGLOO-IO', option_name='gas-file', val=gasfile, error=error)
    !> out-file: E (equivalent eulerian), S (coupling source), E+S / ALL (both; default). Whole-token match.
    requiredOut = 'E+S'
    call fini%get(section_name='IGLOO-IO', option_name='out-file', val=requiredOut, error=error)
    if (error/=0 .or. len_trim(requiredOut)==0) requiredOut = 'E+S'   ! absent or blank = both
    if ((error/=0 .or. len_trim(requiredOut)==0 .or. trim(requiredOut)=='E+S') .and. timeAccurate .and. &
        .not. inSection('IGLOO-IO','out-file')) requiredOut = 'S'     ! time-accurate: the source only
    select case (trim(adjustl(requiredOut)))
    case ('E','e')
      eulerSwitch = .true.
      write(*,*) ' >> Output field: equivalent eulerian'
    case ('S','s')
      sourceSwitch = .true.
      write(*,*) ' >> Output field: gas coupling source'
    case ('E+S','e+s','S+E','s+e','ES','es','SE','se','ALL','all','All','both','BOTH','Both')   ! hydra's MI2 cases write ALL
      eulerSwitch  = .true.
      sourceSwitch = .true.
      write(*,*) ' >> Output fields: gas coupling source & equivalent eulerian'
    case default
      write(*,'(A)') ' [ERROR] [IGLOO-IO] out-file = '//trim(requiredOut)//' is not valid: E, S, E+S or ALL'
      error stop 'IGLOO: unknown out-file token'
    end select
    srcSwitch = sourceSwitch
    eulSwitch = eulerSwitch
    !> Particles' trajectories output-printing sampling frequency
    call fini%get(section_name='IGLOO-IO', option_name='fsample-traj', val=trajSample, error=error)
    if (error/=0) trajSample = 100
    !> scatter-floor = F >= 0: no parcel's marker rate below F times the mean stream's; absent = 0.1.
    scatterFloor = 0.1_R8
    if (inSection('IGLOO-IO','scatter-floor')) then
      if (fini%count_values(section_name='IGLOO-IO', option_name='scatter-floor') /= 1) &
        error stop 'IGLOO: [IGLOO-IO] scatter-floor must be a number >= 0'
      call fini%get(section_name='IGLOO-IO', option_name='scatter-floor', val=scatterFloor, error=error)
      if (error/=0 .or. .not. ieee_is_finite(scatterFloor) .or. scatterFloor < 0._R8) &
        error stop 'IGLOO: [IGLOO-IO] scatter-floor must be a number >= 0'
    endif
    !> Trajectory rows: print-dcell present = the diagnostic crossing cadence; else print-ds, then print-dtime
    dcellSet = inSection('IGLOO-IO','print-dcell')
    iprint = 1
    if (dcellSet) then
      call fini%get(section_name='IGLOO-IO', option_name='print-dcell', val=iprint, error=error)
      if (error/=0 .or. iprint<1) error stop 'IGLOO: [IGLOO-IO] print-dcell must be an integer >= 1'
    endif
    dtprint = -1._R8
    if (inSection('IGLOO-IO','print-dtime')) then
      call fini%get(section_name='IGLOO-IO', option_name='print-dtime', val=dtprint, error=error)
      if (error/=0) error stop 'IGLOO: [IGLOO-IO] print-dtime must be a number [s]'
    endif
    dsprint = -1._R8
    if (inSection('IGLOO-IO','print-ds')) then
      call fini%get(section_name='IGLOO-IO', option_name='print-ds', val=dsprint, error=error)
      if (error/=0) error stop 'IGLOO: [IGLOO-IO] print-ds must be a number [m]'
    endif
    !> out-time: present and not an off-token => the parcel time closes every row (default off)
    call fini%get(section_name='IGLOO-IO', option_name='out-time', val=word, error=error)
    timeOn = error==0 .and. .not.is_off_token(word)
    !> timing: present and not an off-token => [IGLOO-timing] report after each writeout (default off)
    call fini%get(section_name='IGLOO-IO', option_name='timers', val=word, error=error)
    timingOn = error==0 .and. .not.is_off_token(word)
    !> out-traj / out-scatter: parsed as strings, any off-token => off, anything else => on.
    call fini%get(section_name='IGLOO-IO', option_name='out-traj', val=word, error=error)
    trajOn = .not.( error==0 .and. is_off_token(word) )
    call fini%get(section_name='IGLOO-IO', option_name='out-scatter', val=word, error=error)
    scatOn = .not.( error==0 .and. is_off_token(word) )
    call fini%get(section_name='IGLOO-IO', option_name='out-injection', val=word, error=error)
    injOn = .not.( error==0 .and. is_off_token(word) )
    !> particle-format: ascii (absent) or binary, the rows in the host's byte order, which must be little-endian
    partBin = .false.
    if (inSection('IGLOO-IO','particle-format')) then
      word = ''
      call fini%get(section_name='IGLOO-IO', option_name='particle-format', val=word, error=error)
      select case (lowercase(trim(adjustl(word))))
      case ('ascii')
      case ('binary')
        partBin = .true.
        if (iachar(transfer(1, 'a')) /= 1) error stop 'IGLOO: [IGLOO-IO] particle-format = binary needs a little-endian host'
      case default
        error stop 'IGLOO: [IGLOO-IO] particle-format must be ascii or binary'
      end select
    endif
    !> field-format: ascii (absent) or szplt, the grid files through ORION's TecIO writer (a build with TecIO only)
    fieldSzplt = .false.
    if (inSection('IGLOO-IO','field-format')) then
      word = ''
      call fini%get(section_name='IGLOO-IO', option_name='field-format', val=word, error=error)
      select case (lowercase(trim(adjustl(word))))
      case ('ascii')
      case ('szplt')
#ifdef IGLOO_TECIO
        fieldSzplt = .true.
#else
        error stop 'IGLOO: [IGLOO-IO] field-format = szplt needs a build with TecIO (USE_TECIO=ON)'
#endif
      case default
        error stop 'IGLOO: [IGLOO-IO] field-format must be ascii or szplt'
      end select
    endif
    !> atomic-output: how each whole output file takes the place of the previous one; absent = IGLOO_atomic_default
    !  ('true', or the coupler's value)
    if (inSection('IGLOO-IO','atomic-output')) then
      word = ''
      call fini%get(section_name='IGLOO-IO', option_name='atomic-output', val=word, error=error)
      select case (lowercase(trim(adjustl(word))))
      case ('true', 'nosync', 'false')
        atomic_output = lowercase(trim(adjustl(word)))
      case default
        error stop 'IGLOO: [IGLOO-IO] atomic-output must be true, nosync or false'
      end select
      if (mpi_is_root) write(*,'(A)') '  >> Output files: atomic-output = '//trim(atomic_output)
    else
      select case (trim(IGLOO_atomic_default))
      case ('true', 'nosync', 'false')
        atomic_output = IGLOO_atomic_default
      case default
        error stop 'IGLOO: the default of [IGLOO-IO] atomic-output a coupler sets must be true, nosync or false'
      end select
      if (mpi_is_root) write(*,'(A)') '  >> Output files: atomic-output = '//trim(atomic_output)//' (the default)'
    endif
    !> traj-variables: the column groups of the trajectory, scatter and snapshot rows (absent = mech thermo). Tokens
    !  mech, thermo, adim, any case.
    rowMech = .true.; rowThermo = .true.; rowAdim = .false.
    call read_groups('traj-variables', rowMech, rowThermo, rowAdim)
    !> stokes-length [m] > 0: the length of the rows' Stokes number; absent or <= 0 = the parcel's cell
    stokesLen = 0._R8
    if (inSection('IGLOO-IO','stokes-length')) then
      call fini%get(section_name='IGLOO-IO', option_name='stokes-length', val=stokesLen, error=error)
      if (error/=0 .or. .not. ieee_is_finite(stokesLen)) &
        error stop 'IGLOO: [IGLOO-IO] stokes-length must be a number [m]'
    endif
    !> The trajectory row rule in force, once (root); silent on the diagnostic crossing cadence
    if (trajOn .and. mpi_is_root) then
      if (dcellSet) then
        if (dsprint>0._R8) write(*,'(A)') '  >> print-ds ignored: print-dcell sets the diagnostic crossing cadence'
      elseif (dsprint>0._R8) then
        write(*,'(A,ES12.5,A)') '  >> Trajectory rows: one at each print-ds = ', dsprint, ' m from the last row'
        if (dtprint>0._R8) write(*,'(A)') '  >> print-dtime ignored: print-ds is set'
      elseif (dtprint>0._R8) then
        write(*,'(A,ES12.5,A)') '  >> Trajectory rows: one at each print-dtime = ', dtprint, ' s since the last row'
      else
        write(*,'(A)') '  >> Trajectory rows: the first and the last (print-ds and print-dtime unset)'
      endif
    endif
    !> plane-x = x1 x2 ... [m]: planes normal to x whose crossings planes-<mat>.dat records; absent = no file.
    planeOn = .false.
    if (allocated(planeX)) deallocate(planeX)
    if (inSection('IGLOO-IO','plane-x')) then
      n = fini%count_values(section_name='IGLOO-IO', option_name='plane-x')
      if (n < 1) error stop 'IGLOO: [IGLOO-IO] plane-x is empty'
      block
        character(len=64) :: toks(n)
        integer :: t, ios
        call fini%get(section_name='IGLOO-IO', option_name='plane-x', val=toks, error=error)
        allocate(planeX(n))
        do t = 1, n
          read(toks(t), *, iostat=ios) planeX(t)
          if (ios /= 0) error stop 'IGLOO: [IGLOO-IO] plane-x must be a list of x positions [m]'
          if (.not. ieee_is_finite(planeX(t))) error stop 'IGLOO: [IGLOO-IO] plane-x must be a list of x positions [m]'
        enddo
        planeOn = .true.
      end block
    endif

  contains

    !> The groups of key in [IGLOO-IO]: when the key is there, exactly those it names (all: the three; none: none).
    subroutine read_groups(key, mech, thermo, adim)
      character(len=*), intent(in)    :: key
      logical,          intent(inout) :: mech, thermo, adim
      character(len=24), allocatable :: toks(:)
      integer :: t, nt
      if (.not. inSection('IGLOO-IO', key)) return
      mech = .false.; thermo = .false.; adim = .false.
      nt = fini%count_values(section_name='IGLOO-IO', option_name=key)
      if (nt < 1) return
      allocate(toks(nt))
      call fini%get(section_name='IGLOO-IO', option_name=key, val=toks, error=error)
      do t = 1, nt
        select case (lowercase(trim(adjustl(toks(t)))))
        case ('mech');   mech = .true.
        case ('thermo'); thermo = .true.
        case ('adim');   adim = .true.
        case ('all');    mech = .true.; thermo = .true.; adim = .true.
        case ('none')
        case default
          write(*,'(A)') ' [ERROR] [IGLOO-IO] '//key//': unknown token "'//trim(toks(t))// &
                         '": mech, thermo, adim, all or none'
          error stop 'IGLOO: unknown traj-variables token'
        end select
      enddo
    end subroutine read_groups

  end subroutine read_io


  !> [IGLOO-Numerics]: gas reconstruction order, mdot-max, mollification; the ODE solver, its steps and tolerances, the
  !  forced failure of the carried-material model (8). The parcel guards are reread_guards'.
  subroutine read_numerics()
    use IGLOO_variables
    use IGLOO_Lib_Mollify, only: DEFAULT_MOLLIFY_PASSES
    implicit none
    character(len=100) :: mollify_word, massWord
    integer            :: gasOrder

    !> Gas background (recontruction) approximation order
    call fini%get(section_name='IGLOO-Numerics', option_name='gas-order', val=gasOrder, error=error)
    if (error/=0) then
      gasOrder=2
      ord2=.true.
      write(*,*) ' >> Defaulting to 2nd order rebuilding of the gas phase'
    else if (gasOrder==2) then
      ord2=.true.
    else if (gasOrder/=1) then
      write(*,'(A,I0,A)') ' [ERROR] [IGLOO-Numerics] gas-order = ', gasOrder, ' is not valid (1 or 2)'
      error stop 'IGLOO: gas-order must be 1 or 2'
    endif
    !> Maximum mass flow rate per particle trajectory (g/s)
    call fini%get(section_name='IGLOO-Numerics', option_name='mdot-max', val=mdotMax, error=error)
    if (error==0) then; mdotMax = mdotMax*1e-3_R8; else; mdotMax = 0._R8; endif  ! g/s -> kg/s; absent = off
    !> mollify (on|off, default on) and mollify-passes (default DEFAULT_MOLLIFY_PASSES; 0 => off).
    call fini%get(section_name='IGLOO-Numerics', option_name='mollify', val=mollify_word, error=error)
    if (error/=0) then
      mollifyOn = .true.
    else
      select case (trim(adjustl(mollify_word)))
      case ('off','OFF','Off','false','FALSE','False','no','NO','No','0','F','f')
        mollifyOn = .false.
      case default
        mollifyOn = .true.
      end select
    endif
    call fini%get(section_name='IGLOO-Numerics', option_name='mollify-passes', val=mollifyPasses, error=error)
    if (error/=0) mollifyPasses = DEFAULT_MOLLIFY_PASSES
    if (.not. mollifyOn) mollifyPasses = 0
    if (timeAccurate .and. mollifyPasses > 0) then
      write(*,'(A)') ' [IGLOO] time-accurate: the stage source is not mollified (mollify off)'
      mollifyOn = .false.; mollifyPasses = 0
    endif
    if (mollifyPasses > 0) then
      write(*,'(a,i0,a)') '  >> Field mollification ON: ', mollifyPasses, ' binomial pass(es)'
    else
      write(*,*) ' >> Field mollification OFF'
    endif
    iopt = 0

    call fini%get(section_name='IGLOO-Numerics', option_name='ode-solver', val=ode_word, error=error)
    if (error/=0) ode_word='H-sdirk4'
    select case (trim(ode_word))
      ! case ('dvodef90')
      case ('H-sdirk4', 'H-dopri5')
        ! valid (H-dopri5 requires the patched OSlo dopri5)
      case default
        write(*,*)
        write(*,*) "Wrong ode-solver input ---> "//trim(ode_word)
        write(*,*) "Choose one of the following :"
        ! write(*,*) "- dvodef90 "
        write(*,*) "- H-dopri5 "
        write(*,*) "- H-sdirk4 "
        write(*,*)
        error stop 'IGLOO: unknown ode-solver'
    end select

    call fini%get(section_name='IGLOO-Numerics', option_name='max-steps-ode', val=iopt(1), error=error)
    if (error/=0) iopt(1)=100000

    call fini%get(section_name='IGLOO-Numerics', option_name='relative-tol', val=rtol, error=error)
    if (error/=0) rtol=1d-10

    call fini%get(section_name='IGLOO-Numerics', option_name='absolute-tol', val=atol, error=error)
    if (error/=0) atol=1d-10

    call fini%get(section_name='IGLOO-Numerics', option_name='fail-after', val=failAfter, error=error)
    if (error/=0) failAfter = 0._R8

    call fini%get(section_name='IGLOO-Numerics', option_name='max-inner-iter', val=maxInnerIter, error=error)
    if (error/=0) maxInnerIter = 10
    if (maxInnerIter < 1) error stop 'IGLOO: max-inner-iter must be at least 1'

    call fini%get(section_name='IGLOO-Numerics', option_name='mass-tol', val=massWord, error=error)
    if (error/=0) massWord = 'burnout'
    select case (trim(massWord))
      case ('burnout'); massTolBurnout = .true.
      case ('off');     massTolBurnout = .false.
      case default
        write(*,*) "Wrong mass-tol input ---> "//trim(massWord)//" (burnout or off)"
        error stop 'IGLOO: unknown mass-tol'
    end select
  end subroutine read_numerics


  !> [IGLOO-Physics]: drag, heat and blowing, the same for every material, and the words of the models each material
  !  takes its own from (select_material_models); the body acceleration.
  subroutine read_physics()
    use IGLOO_variables
    use IGLOO_Lib_Drag,        only: assign_drag
    use IGLOO_Lib_Heat,        only: assign_heat
    use IGLOO_Lib_Evaporation, only: assign_blowing
    implicit none
    integer :: n

    !> Drag coefficient law definition
    call fini%get(section_name='IGLOO-Physics', option_name='drag', val=drag_word, error=error)
    call assign_drag(drag_word,dragSelect)
    !> Nusselt number law definition
    call fini%get(section_name='IGLOO-Physics', option_name='heat-transfer', val=heat_word, error=error)
    call assign_heat(heat_word,heatSelect)
    call fini%get(section_name='IGLOO-Physics', option_name='evaporation-blowing', val=blowing_word, error=error)
    if (error/=0) blowing_word = 'none'
    call assign_blowing(blowing_word, blowSelect)
    call model_words('evaporation',           'none',  evaporation_word)
    call model_words('evaporation-interface', 'VLE',   interface_word)
    call model_words('liquid-conduction',     'ITC',   liquid_word)
    call model_words('boiling',               'clamp', boiling_word)
    call model_words('combustion',            'none',  combustion_word)
    call model_words('carry',                 'none',  carry_word)
    call model_words('solidification',        'off',   solidification_word)
    call model_words('breakup',               'none',  breakup_word)
    !> body-accel = gx gy gz [m/s^2]: optional uniform body acceleration.
    if (inSection('IGLOO-Physics','body-accel')) then
      n = fini%count_values(section_name='IGLOO-Physics', option_name='body-accel')
      if (n /= 3) error stop '[ERROR] [IGLOO-Physics] body-accel: expected 3 values (gx gy gz) [m/s^2]'
      call fini%get(section_name='IGLOO-Physics', option_name='body-accel', val=bodyAccel, error=error)
      bodyForce = any(bodyAccel /= 0._R8)
    endif
    if (bodyForce) write(*,'(a,3es12.4,a)') '  >> Body acceleration ON: g_body =', bodyAccel, ' [m/s^2]'
    srcBodyForce = sourceSwitch .and. bodyForce

  contains

    subroutine model_words(key, default, words)
      character(len=*), intent(in)  :: key, default
      character(len=*), intent(out) :: words
      character(len=:), allocatable :: text
      words = default
      if (.not. inSection('IGLOO-Physics', key)) return
      call fini%get_string(section_name='IGLOO-Physics', option_name=key, val=text, error=error)
      if (error /= 0) return
      if (len_trim(text) > len(words)) error stop 'IGLOO: the value of a key of [IGLOO-Physics] is too long'
      if (len_trim(text) > 0) words = adjustl(text)
    end subroutine model_words

  end subroutine read_physics


  !> What input.ini would lose stops the run: an [IGLOO-*] section that is not read (those of earlier versions too,
  !  each key with its new place), a section given twice (FiNeR hands out the first), and a key its section does not
  !  hold. The keys are the registry's. A constant is checked with the phase file (IGLOO_Material_Constants).
  subroutine check_sections()
    use IGLOO_Register,       only: Register_IGLOO_Params
    use IGLOO_Input_Registry, only: reg
    use IGLOO_Material_Constants, only: removed_constant
    implicit none
    character(len=16), parameter :: checked(6) = [character(len=16) :: 'IGLOO-Parameters', 'IGLOO-IO', &
                                                  'IGLOO-Numerics', 'IGLOO-Physics', 'IGLOO-BC', 'IGLOO-Erosion']
    character(len=:), allocatable :: sections(:), pairs(:), section
    integer :: s
    logical :: unread, twice, unknown, empty

    if (reg%size == 0) call Register_IGLOO_Params()
    unread = .false.; twice = .false.; unknown = .false.
    call fini%get_sections_list(sections)
    if (.not. allocated(sections)) return
    do s = 1, size(sections)
      section = trim(sections(s))
      if (index(section, 'IGLOO-') /= 1) cycle
      if (any(sections(:s-1) == sections(s))) cycle
      if (count(sections == sections(s)) > 1) then
        write(*,'(a)') ' [ERROR] input.ini gives ['//section//'] more than once: only the first would be read, merge them'
        twice = .true.
      endif
      if (.not. registered(section)) then
        !> without keys there is nothing to lose
        empty = .true.
        do while (fini%loop(section_name=section, option_pairs=pairs))
          if (empty) write(*,'(a)') ' [ERROR] input.ini: ['//section//'] is not a section IGLOO reads; its keys go to'
          empty = .false.; unread = .true.
          write(*,'(a)') '           '//trim(pairs(1))//'  -->  '//place(trim(pairs(1)))
        enddo
      elseif (any(checked == section)) then
        do while (fini%loop(section_name=section, option_pairs=pairs))
          if (registered(section, trim(pairs(1)))) cycle
          write(*,'(a)') ' [ERROR] input.ini: ['//section//'] has no key '//trim(pairs(1))//'  -->  '// &
                         place(trim(pairs(1)))
          unknown = .true.
        enddo
      endif
    enddo
    if (unread)  error stop 'IGLOO: a section of input.ini is not read'
    if (twice)   error stop 'IGLOO: a section of input.ini is given twice'
    if (unknown) error stop 'IGLOO: unknown key in a section of input.ini'

  contains

    !> The registry holds this section, or this key of it.
    logical function registered(section, key)
      character(len=*), intent(in)           :: section
      character(len=*), intent(in), optional :: key
      integer :: k
      registered = .true.
      do k = 1, reg%size
        if (reg%params(k)%section /= section) cycle
        if (.not. present(key)) return
        if (reg%params(k)%name == key) return
      enddo
      registered = .false.
    end function registered

    !> Where a key goes: that of an earlier version under its new name, any other in the first section that holds it.
    function place(key) result(text)
      character(len=*), intent(in)  :: key
      character(len=:), allocatable :: text
      character(len=9), parameter :: old(9)  = [character(len=9) :: 'Mv', 'Lv', 'cpv', 'Le', 'mu', 'heat', &
        'interface', 'blowing', 'timing']
      character(len=40), parameter :: new(9) = [character(len=40) :: '[IGLOO-Evaporation] vapour-molar-mass', &
        '[IGLOO-Phase] latent-heat', '[IGLOO-Evaporation] vapour-specific-heat', &
        '[IGLOO-Evaporation] lewis-number', '[IGLOO-Phase] mu-liq', &
        '[IGLOO-Physics] heat-transfer', '[IGLOO-Physics] evaporation-interface', &
        '[IGLOO-Physics] evaporation-blowing', '[IGLOO-IO] timers']
      integer :: k

      if (len(removed_constant(key)) > 0) then
        text = key//' '//removed_constant(key)
        return
      endif
      do k = 1, size(old)
        if (old(k) /= key) cycle
        text = trim(new(k))
        return
      enddo
      do k = 1, reg%size
        if (reg%params(k)%name /= key) cycle
        text = '['//reg%params(k)%section//']'
        return
      enddo
      text = 'no key of IGLOO: correct or remove it (docs/user/reference/registry.md lists them)'
    end function place

  end subroutine check_sections


  !> INPUT/<prefix>models.txt, which earlier versions read, stops the run: its constants would be left out.
  subroutine refuse_models_file(prefix)
    implicit none
    character(len=*), intent(in) :: prefix
    logical :: exists

    inquire(file='INPUT/'//trim(prefix)//'models.txt', exist=exists)
    if (.not. exists) return
    write(*,'(a)') ' [ERROR] INPUT/'//trim(prefix)//'models.txt is not read: give its constants on the material '// &
      'lines of the phase file (as ATLAS GPB does) or in input.ini, the models in [IGLOO-Physics], and remove the file'
    error stop 'IGLOO: the models file is not read'
  end subroutine refuse_models_file


  !> The constants of breakup model sel at their published defaults (bpOut by slot, the TAB product-size method and
  !  its scale); those that are given replace them (apply_constants).
  subroutine read_breakup_constants(sel, bpOut, methodOut, scaleOut)
    use IGLOO_variables,   only: pi
    use IGLOO_Lib_Breakup, only: tabScale
    implicit none
    integer,               intent(in)  :: sel
    real(R8), allocatable, intent(out) :: bpOut(:)
    integer,               intent(out) :: methodOut
    real(R8),              intent(out) :: scaleOut

    methodOut = 1;  scaleOut = 1._R8
    select case (sel)
    case (1)            !> Pilch-Erdman: Cd, B
      allocate(bpOut(2))
      bpOut = [1._R8, 0.116_R8]
    case (2)            !> Reitz-Diawakar: WeBag, Cb, Cstrip, Cs (Reitz and Diwakar 1987: Cb = pi, Cs = 20)
      allocate(bpOut(4))
      bpOut = [6._R8, pi, 0.5_R8, 20._R8]
    case (3)            !> Reitz-KHRT: B0, B1, Ctau, CRT, mShedLim, WeLimit
      allocate(bpOut(6))
      bpOut = [0.61_R8, 20._R8, 1._R8, 0.1_R8, 0.03_R8, 6._R8]
    case (4)            !> TAB: Comega, Cmu, WeCrit (stored doubled), n; Rosin-Rammler product sizes
      allocate(bpOut(4))
      bpOut = [8._R8, 5._R8, 2._R8*6._R8, 3.5_R8]
      methodOut = 2
      scaleOut  = tabScale(methodOut, bpOut(4))
    case (5)            !> ETAB (Tanner 1998): k1, k2, WeCrit (stored doubled), WeTrans, Comega, Cmu
      allocate(bpOut(6))
      bpOut = [0.2222_R8, 0.2222_R8, 2._R8*6._R8, 80._R8, 8._R8, 5._R8]
    end select
  end subroutine read_breakup_constants


  !> The models of material i: its word of each key of [IGLOO-Physics].
  subroutine select_material_models(i, mat)
    use IGLOO_data_phases, only: obj_material
    use IGLOO_variables,   only: evaporation_word, interface_word, liquid_word, boiling_word, combustion_word, &
                                 carry_word, solidification_word, breakup_word
    use IGLOO_Lib_Evaporation, only: assign_evaporation, assign_liquid, assign_interface, assign_boiling, &
                                     assign_combustion, assign_solidification, assign_carry
    use IGLOO_Lib_Breakup,     only: assign_breakup
    implicit none
    integer,            intent(in)    :: i
    type(obj_material), intent(inout) :: mat
    logical :: injected

    mat%evapWord = model_word('evaporation', evaporation_word, i)
    call assign_evaporation(mat%evapWord, mat%evapSelect)
    call assign_interface(model_word('evaporation-interface', interface_word, i), mat%intfSelect)
    call assign_liquid(model_word('liquid-conduction', liquid_word, i), mat%liqSelect)
    call assign_boiling(model_word('boiling', boiling_word, i), mat%boilSelect)
    call assign_solidification(model_word('solidification', solidification_word, i), mat%solidSelect)
    mat%brkupWord = model_word('breakup', breakup_word, i)
    call assign_breakup(mat%brkupWord, mat%brkupSelect, mat%brkupEqOde, mat%brkupEvent, mat%brkupHasChild)
    !> a material with 0 groups is never injected (its parcels are born): one word for every material does not make it
    !  burn or carry, a word of its own does
    injected = mat%ngroups > 0
    call assign_combustion(model_word('combustion', combustion_word, i, injected), mat%combSelect)
    call assign_carry(model_word('carry', carry_word, i, injected), mat%carryOn, mat%carryLaw)
    !> Combustion and evaporation are mutually exclusive per material
    if (mat%combSelect > 0 .and. mat%evapSelect > 0) then
      write(*,'(a,i0,a)') '[WARNING] IGLOO: combustion set with evaporation also configured for material ', &
        i, ': a particle either burns or evaporates -- DISABLING evaporation for this material.'
      mat%evapSelect = 0
    endif
  end subroutine select_material_models


  !> The word of material m, for all its groups, in the value of a key of [IGLOO-Physics]: one for every material (none
  !  when shared is false), or one per material. Words beyond the materials are ignored with a warning; too few stop
  !  the run.
  function model_word(key, text, m, shared) result(word)
    use IGLOO_variables,          only: nm
    use IGLOO_Material_Constants, only: next_word, count_words
    use IGLOO_Mod_MPI,            only: mpi_is_root
    implicit none
    character(len=*), intent(in)           :: key, text
    integer,          intent(in)           :: m
    logical,          intent(in), optional :: shared
    character(len=50) :: word
    integer :: n, k, p

    n = count_words(text)
    if (n /= 1 .and. n < nm) then
      write(*,'(a,i0,a,i0,a)') ' [ERROR] [IGLOO-Physics] '//key//' carries ', n, ' words for ', nm, &
        ' material(s): give one for all of them, or one per material'
      error stop 'IGLOO: too few words in a key of [IGLOO-Physics]'
    endif
    if (n == 1 .and. nm > 1 .and. present(shared)) then
      if (.not. shared) then
        word = 'none'
        return
      endif
    endif
    p = 1
    do k = 1, merge(1, m, n == 1)
      call next_word(text, p, word)
    enddo
    !> after the last material's word come the ignored ones
    if (n > nm .and. m == nm .and. mpi_is_root) write(*,'(a,i0,a,i0,a)') '[WARNING] IGLOO: [IGLOO-Physics] '//key// &
      ' carries ', n, ' words for ', nm, ' material(s): each material takes one word, in order, for all its groups; '// &
      'used: '//trim(text(:p-1))//'; ignored: '//trim(adjustl(text(p:)))
  end function model_word


  !> After the models and the constants: T-nuc's default, TAB's product-size scale, the log of the resolved models.
  subroutine finalize_material_models(imat, mat)
    use IGLOO_data_phases, only: obj_material
    use IGLOO_Lib_Breakup, only: tabScale
    implicit none
    integer,            intent(in)    :: imat
    type(obj_material), intent(inout) :: mat

    if (mat%solidSelect > 0 .and. mat%Tnuc <= 0._R8) mat%Tnuc = 0.8_R8*mat%Tmelt   ! supercooling default
    if (mat%brkupSelect == 4) mat%bpScale = tabScale(mat%bpMethod, mat%bp(4))
    !> Log the resolved per-material selection.
    write(*,'(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,es10.3)') '  >> [material ', imat, '] evap=', mat%evapSelect, &
      ' liq=', mat%liqSelect, ' intf=', mat%intfSelect, ' boil=', mat%boilSelect, ' comb=', mat%combSelect, &
      ' solid=', mat%solidSelect, ' alpha-e=', mat%alphaE
    if (len_trim(mat%carriedName) > 0 .and. .not. mat%resOn .and. mat%carryLaw == 0) write(*,'(a,i0,a,es10.3)') &
      '  >> [material ', imat, '] carried='//trim(mat%carriedName)//' share=', mat%carryShare
    if (len_trim(mat%carriedName) > 0 .and. mat%resOn .and. mat%carryLaw == 0) write(*,'(a,i0,a,es10.3,a,es10.3)') &
      '  >> [material ', imat, '] carried='//trim(mat%carriedName)//' share=', mat%carryShare, ' residue=on d-residue=', &
      mat%dRes
    !> under the law the share kept is the law's
    if (len_trim(mat%carriedName) > 0 .and. .not. mat%resOn .and. mat%carryLaw > 0) write(*,'(a,i0,a)') &
      '  >> [material ', imat, '] carried='//trim(mat%carriedName)//' carry=Gallier21'
    if (len_trim(mat%carriedName) > 0 .and. mat%resOn .and. mat%carryLaw > 0) write(*,'(a,i0,a,es10.3)') &
      '  >> [material ', imat, '] carried='//trim(mat%carriedName)//' carry=Gallier21 residue=on d-residue=', mat%dRes
    if (mat%carry0 > 0._R8) write(*,'(a,i0,a,es10.3)') '  >> [material ', imat, '] carried-0=', mat%carry0
    if (mat%carryYield > 0._R8) write(*,'(a,i0,a,es23.16)') '  >> [material ', imat, '] yield=', mat%carryYield
    if (mat%brkupSelect > 0) call log_breakup()

  contains

    !> The constants of the material's breakup model, WeCrit as written.
    subroutine log_breakup()
      use IGLOO_Lib_Breakup, only: NBRKTOK, BRKTOK, BRKTOK_MODEL, BRKTOK_SLOT
      character(len=512) :: line
      character(len=16)  :: buf
      real(R8) :: v
      integer  :: k, j
      line = ''
      do k = 1, NBRKTOK
        if (BRKTOK_MODEL(k) /= mat%brkupSelect) cycle
        j = BRKTOK_SLOT(k)
        if (j == 0) then
          write(buf,'(i0)') mat%bpMethod
        else
          v = mat%bp(j)
          if (index(BRKTOK(k), 'WeCrit') > 0) v = 0.5_R8*v
          write(buf,'(es10.3)') v
        endif
        line = trim(line)//' '//BRKTOK(k)(index(BRKTOK(k), '-')+1:len_trim(BRKTOK(k)))//'='//trim(adjustl(buf))
      enddo
      write(*,'(a,i0,a)') '  >> [material ', imat, '] breakup='//trim(mat%brkupWord)//' constants:'//trim(line)
    end subroutine log_breakup

  end subroutine finalize_material_models


  !> [IGLOO-BC]: injection spacing and degeneracy floor, then either explicit DB positions (x, y, z
  !  with mdot, diam, temp0, up/vp/wp) or the FB boundary method with its sampling frequency.
  subroutine read_bc(method,pos0,vel0,temp0,mdot,diam)
    use IGLOO_variables
    use IGLOO_Mod_MPI, only: mpi_is_root
    implicit none
    character(len=2),      intent(inout) :: method
    real(R8), allocatable, intent(out)   :: pos0(:,:), vel0(:,:), mdot(:), diam(:), temp0(:)
    character(len=100)    :: word
    real(R8)              :: fixVal
    real(R8), allocatable :: x(:), y(:), z(:)
    integer  :: xSize, ySize, zSize, maxSize, i
    logical  :: condition

    !> Particle spacing at the boundary (cm)
    call fini%get(section_name='IGLOO-BC', option_name='ds', val=ds, error=error)
    ds = ds*1e-2_R8      ! cm -> m
    if (error/=0) ds = 0.0

    !> ds-degen (cm): no injection in boundary cells thinner than this.
    call fini%get(section_name='IGLOO-BC', option_name='ds-degen', val=dsDegen, error=error)
    dsDegen = dsDegen*1e-2_R8
    if (error/=0) dsDegen = 0.0

    !> DB method: explicit particle positions (x, y, z) listed in [IGLOO-BC].
    method = 'DB'
    if (inSection('IGLOO-BC','x').or. &
        inSection('IGLOO-BC','y').or. &
        inSection('IGLOO-BC','z')) then
      if (inSection('IGLOO-BC','x')) then; xSize = fini%count_values(section_name='IGLOO-BC', option_name='x')
        else; xSize = 0; endif
      if (inSection('IGLOO-BC','y')) then; ySize = fini%count_values(section_name='IGLOO-BC', option_name='y')
        else; ySize = 0; endif
      if (inSection('IGLOO-BC','z')) then; zSize = fini%count_values(section_name='IGLOO-BC', option_name='z')
        else; zSize = 0; endif
      condition = .true.
      if     (xSize>1) then
        condition = (ySize==xSize.or.ySize==0.or.ySize==1).and.(zSize==xSize.or.zSize==0.or.zSize==1)
      elseif (ySize>1) then
        condition = (zSize==ySize.or.zSize==0.or.zSize==1)
      endif
      if (condition) then
        maxSize = max(xSize,ySize,zSize)
        allocate(x(1:maxSize))
        allocate(y(1:maxSize))
        allocate(z(1:maxSize))
      else
        error stop ( '[ERROR] x, y or z coordinates of injection points have diffent sizes' )
      endif
      if     (xSize==maxSize) then; call fini%get(section_name='IGLOO-BC', option_name='x', val=x     , error=error)
      elseif (xSize==1)       then; call fini%get(section_name='IGLOO-BC', option_name='x', val=fixVal, error=error)
                                    x(:) = fixVal
      else;   x(:) = 0._R8;   endif
      if     (ySize==maxSize) then; call fini%get(section_name='IGLOO-BC', option_name='y', val=y     , error=error)
      elseif (ySize==1)       then; call fini%get(section_name='IGLOO-BC', option_name='y', val=fixVal, error=error)
                                    y(:) = fixVal
      else;   y(:) = 0._R8;   endif
      if     (zSize==maxSize) then; call fini%get(section_name='IGLOO-BC', option_name='z', val=z     , error=error)
      elseif (zSize==1)       then; call fini%get(section_name='IGLOO-BC', option_name='z', val=fixVal, error=error)
                                    z(:) = fixVal
      else;   z(:) = 0._R8;   endif
      if (method=='DB') then
        allocate(pos0(1:maxSize,1:3))
        do i = 1, maxSize
          pos0(i,:) = [x(i), y(i), z(i)]
        enddo

        if (.not.inSection('IGLOO-BC','mdot')) then
          write(*,*) ' Define the mdot and diameter values associated to each particle'
          write(*,*) '  as two array of the same size of x, y (and eventually z)'
          error stop ( '[ERROR] Particles initialized via (x,y,z): specify mdot = ...' )
        endif
        allocate(mdot(1:maxSize))
        xSize = fini%count_values(section_name='IGLOO-BC', option_name='mdot')
        if     (xSize==maxSize) then; call fini%get(section_name='IGLOO-BC', option_name='mdot', val=mdot  , error=error)
        elseif (xSize==1)       then; call fini%get(section_name='IGLOO-BC', option_name='mdot', val=fixVal, error=error)
                                      mdot(:) = fixVal; endif
        if (error/=0) error stop ( '[ERROR] Particles initialized via (x,y,z): specify mdot = ...' )

        if (.not.inSection('IGLOO-BC','diam')) then
          write(*,*) ' Define the mdot and diameter values associated to each particle'
          write(*,*) '  as two array of the same size of x, y (and eventually z)'
          error stop ( '[ERROR] Particles initialized via (x,y,z): specify diam = ...' )
        endif
        allocate(diam(1:maxSize))
        xSize = fini%count_values(section_name='IGLOO-BC', option_name='diam')
        if     (xSize==maxSize) then; call fini%get(section_name='IGLOO-BC', option_name='diam', val=diam  , error=error)
        elseif (xSize==1)       then; call fini%get(section_name='IGLOO-BC', option_name='diam', val=fixVal, error=error)
                                      diam(:) = fixVal; endif
        if (error/=0) error stop ( '[ERROR] Particles initialized via (x,y,z): specify diam = ...' )

        allocate(temp0(1:maxSize))
        allocate(vel0 (1:maxSize,1:3))
        vel0 = 10._R8 * threshold 

        if (inSection('IGLOO-BC','temp0')) then
          xSize = fini%count_values(section_name='IGLOO-BC', option_name='temp0')
          if     (xSize==maxSize) then; call fini%get(section_name='IGLOO-BC', option_name='temp0', val=temp0  , error=error)
          elseif (xSize==1)       then; call fini%get(section_name='IGLOO-BC', option_name='temp0', val=fixVal, error=error)
                                        temp0(:) = fixVal
          else; error stop ( '[ERROR] Particles initialization: wrong length of temperature array' ); endif
        else
          temp0(:) = 0._R8
        endif

        if (inSection('IGLOO-BC','up').or. &
            inSection('IGLOO-BC','vp').or. &
            inSection('IGLOO-BC','wp')) then
          if (inSection('IGLOO-BC','up')) then; xSize = fini%count_values(section_name='IGLOO-BC', option_name='up')
            else; xSize = 0; endif
          if (inSection('IGLOO-BC','vp')) then; ySize = fini%count_values(section_name='IGLOO-BC', option_name='vp')
            else; ySize = 0; endif
          if (inSection('IGLOO-BC','wp')) then; zSize = fini%count_values(section_name='IGLOO-BC', option_name='wp')
            else; zSize = 0; endif
          condition = .true.
          if     (xSize>1) then
            condition = (xSize==maxSize).and.(ySize==maxSize.or.ySize==0.or.ySize==1).and.(zSize==maxSize.or.zSize==0.or.zSize==1)
          elseif (ySize>1) then
            condition = (ySize==maxSize).and.(zSize==maxSize.or.zSize==0.or.zSize==1)
          endif

          if (condition) then
            if     (xSize==maxSize) then; call fini%get(section_name='IGLOO-BC', option_name='up', val=x     , error=error)
            elseif (xSize==1)       then; call fini%get(section_name='IGLOO-BC', option_name='up', val=fixVal, error=error)
                                          x(:) = fixVal
            else;   x(:) = 0._R8;   endif
            if     (ySize==maxSize) then; call fini%get(section_name='IGLOO-BC', option_name='vp', val=y     , error=error)
            elseif (ySize==1)       then; call fini%get(section_name='IGLOO-BC', option_name='vp', val=fixVal, error=error)
                                          y(:) = fixVal
            else;   y(:) = 0._R8;   endif
            if     (zSize==maxSize) then; call fini%get(section_name='IGLOO-BC', option_name='wp', val=z     , error=error)
            elseif (zSize==1)       then; call fini%get(section_name='IGLOO-BC', option_name='wp', val=fixVal, error=error)
                                          z(:) = fixVal
            else;   z(:) = 0._R8;   endif
            do i = 1, maxSize
              vel0(i,:) = [x(i), y(i), z(i)]
            enddo
          else
            write(*,'(a)')    ' [ERROR] up, vp, wp velocity components have different sizes.'
            write(*,'(a,i0,a,i0,a,i0,a,i0)')                                              &
                 '         up = ', xSize, ',  vp = ', ySize, ',  wp = ', zSize,           &
                 '   against particle count ', maxSize
            write(*,'(a)')    '         Each must have that many values, or exactly 1, or be absent.'
            write(*,'(a)')    '         CHECK THE SPACING FIRST: separate values by a SINGLE space.'
            write(*,'(a)')    '         Two or more spaces are counted as extra values.'
            error stop 'IGLOO: up/vp/wp size mismatch in [IGLOO-BC]'
          endif
        endif
      endif
    else
      method = 'FB'
    endif
    !> FB method : sampling frequency
    call fini%get(section_name='IGLOO-BC', option_name='fsample', val=fsample, error=error)
    if (error/=0) fsample = 1
    !> parcels-per-cell: - = not set, else digits only (a list-directed read takes 1.5 as 1); a steady run ignores it
    perCell = -1
    if (inSection('IGLOO-BC', 'parcels-per-cell')) then
      word = ''
      call fini%get(section_name='IGLOO-BC', option_name='parcels-per-cell', val=word, error=error)
      word = adjustl(word)
      if (trim(word) /= '-') then
        if (timeAccurate) then
          if (error /= 0 .or. len_trim(word) == 0 .or. len_trim(word) > 9) &
            error stop 'IGLOO: [IGLOO-BC] parcels-per-cell must be an integer from 0 to 999999999'
          if (verify(trim(word), '0123456789') /= 0) &
            error stop 'IGLOO: [IGLOO-BC] parcels-per-cell must be an integer from 0 to 999999999'
          read(word, *) perCell
        elseif (mpi_is_root) then
          write(*,'(A)') ' [IGLOO] [IGLOO-BC] parcels-per-cell is read by a time-accurate run only: ignored'
        endif
      endif
    endif
  end subroutine read_bc


  !> [IGLOO-Erosion]: wall erosion by particle impact, absent = off (no OUTPUT/wall.tec). model: one token per
  !  material of the phase file; wall-density [kg/m^3]; the constants of the models, each as given (one value per
  !  material, or the wall's Hv, a, b), checked against the phase file and the models by checkErosionInput.
  subroutine read_erosion()
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use IGLOO_Lib_Erosion, only: erosionOn, eroModelWord, rhoWall, NERO_KEYS, eroKeyName, eroIn, &
                                 NERO_WALL, eroWallName, eroWall, eroWallGiven
    implicit none
    integer :: n, i
    real(R8), allocatable :: vals(:)

    if (allocated(eroModelWord)) deallocate(eroModelWord)
    rhoWall   = 0._R8
    do i = 1, NERO_KEYS
      eroIn(i)%given = .false.
      if (allocated(eroIn(i)%v)) deallocate(eroIn(i)%v)
    enddo
    eroWall = 0._R8; eroWallGiven = .false.
    erosionOn = fini%has_section(section_name='IGLOO-Erosion')
    if (.not. erosionOn) return
    if (.not. inSection('IGLOO-Erosion','model')) &
      error stop 'IGLOO: [IGLOO-Erosion] model is missing (one token per material of the phase file)'
    n = fini%count_values(section_name='IGLOO-Erosion', option_name='model')
    if (n < 1) error stop 'IGLOO: [IGLOO-Erosion] model is empty'
    allocate(eroModelWord(n))
    call fini%get(section_name='IGLOO-Erosion', option_name='model', val=eroModelWord, error=error)
    call fini%get(section_name='IGLOO-Erosion', option_name='wall-density', val=rhoWall, error=error)
    if (error /= 0 .or. .not. ieee_is_finite(rhoWall) .or. .not. (rhoWall > 0._R8)) &
      error stop 'IGLOO: [IGLOO-Erosion] wall-density [kg/m^3] is missing or not positive'
    do i = 1, NERO_KEYS
      if (.not. erosion_reals(trim(eroKeyName(i)), vals)) cycle
      eroIn(i)%given = .true.
      call move_alloc(vals, eroIn(i)%v)
    enddo
    do i = 1, NERO_WALL
      if (.not. erosion_reals(trim(eroWallName(i)), vals)) cycle
      if (size(vals) /= 1) then
        write(*,'(A,I0,A)') ' [ERROR] [IGLOO-Erosion] '//trim(eroWallName(i))//': ', size(vals), &
          ' values for the one wall material'
        error stop 'IGLOO: [IGLOO-Erosion] a wall constant takes one value'
      endif
      eroWallGiven(i) = .true.
      eroWall(i) = vals(1)
    enddo
    write(*,*) ' >> Output field: wall erosion (wall.tec)'

  contains

    !> The values of key in [IGLOO-Erosion], each a finite number; .false. when the key is absent.
    logical function erosion_reals(key, x) result(given)
      character(len=*),      intent(in)  :: key
      real(R8), allocatable, intent(out) :: x(:)
      integer :: nv, t, ios
      character(len=64), allocatable :: toks(:)

      given = inSection('IGLOO-Erosion', key)
      if (.not. given) return
      nv = fini%count_values(section_name='IGLOO-Erosion', option_name=key)
      if (nv < 1) then
        write(*,'(A)') ' [ERROR] [IGLOO-Erosion] '//key//' has no value'
        error stop 'IGLOO: [IGLOO-Erosion] a constant that is not a number'
      endif
      allocate(toks(nv), x(nv))
      call fini%get(section_name='IGLOO-Erosion', option_name=key, val=toks, error=error)
      do t = 1, nv
        read(toks(t), *, iostat=ios) x(t)
        if (ios == 0) then
          if (.not. ieee_is_finite(x(t))) ios = 1
        endif
        if (ios /= 0) then
          write(*,'(A)') ' [ERROR] [IGLOO-Erosion] '//key//': "'//trim(toks(t))//'" is not a finite number'
          error stop 'IGLOO: [IGLOO-Erosion] a constant that is not a number'
        endif
      enddo
    end function erosion_reals

  end subroutine read_erosion


  !> True if `word` is an off-token (off / false / no / 0 / F, any case).
  logical function is_off_token(word)
    character(len=*), intent(in) :: word
    select case (trim(adjustl(word)))
    case ('off','OFF','Off','false','FALSE','False','no','NO','No','0','F','f')
      is_off_token = .true.
    case default
      is_off_token = .false.
    end select
  end function is_off_token


end module IGLOO_IO_INI
