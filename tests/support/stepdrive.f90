!> A gas solver's coupler against IGLOO's step interface (src/lib/coupling/IGLOO_Mod_Step.f90), on the frozen gas of
!  the case's gas-file. Run in a case directory; the first argument picks the mode:
!
!    pop <a.bin> <b.bin>                       the population of input.ini written to a.bin, read back, written to b.bin
!    popstat <a.bin>                           the population of input.ini written to a.bin with a status (POPSTAT;
!                                              under a map, each rank's in its own log)
!    run <n> <dt> <steps> <out.bin> [<in.bin>|- [<t0>]]
!                                              steps of dt with n stages (in.bin read first, then set_time(t0)):
!                                              next_step, give_step, Shared_Step_Begin, Shared_Step_Stage(k)
!                                              (Shared_Step_Events after the last), Shared_Step_End; the gas books kept
!                                              with the same rows; the parcels' books from parcel_totals; t = run_time
!    reoffer <n> <dt> <steps> <out.bin>         run, with a second next_step inside step 1 (after its first stage) and
!                                              step 2 given against that offer (no next_step of its own); that
!                                              offer printed (stdout)
!    reoffer2 <n> <dt> <steps> <out.bin>        reoffer, and a third next_step inside step 2 between Shared_Step_Begin
!                                              and its first stage, step 3 given against that offer (printed)
!    impact <n> <dt> <steps> <out.bin>          run, then writeout (the wall file) and, per slot freed by an exit, its
!                                              exit code and cell, position and impact velocity (IMPACT lines)
!    vary <n> <dt>[,<dt2>] <steps> <out.bin> <a> <p>
!                                              run without a population file, dt at odd and dt2 at even steps; before
!                                              the offer of step s every 401/411 face cell's mdotGas and uGasFace at
!                                              f(s) = 1 + a mod(s - 1, p) times their set-up values (VARY s f dt)
!    offer <n> [<ghost>]                       the offer's records and give_step's answers; with <ghost>, every
!                                              value of the gas ghost ring (gas order 2) set to it after setup
!    begin <n>                                 Shared_Step_Begin without a step give_step accepted (stops)
!    birth                                     add_birth_rate of material 2 (a 0-group line) in cell (10, 3, 3)
!                                              (stops); if it returns, BIRTH |why|, one 1-stage step, then LIVE
!                                              <parcels of material 2> <births queued>
!    seq <call>                                one step of 1 stage, then <call> (stage, events or end) without
!                                              Shared_Step_Begin (stops)
!    stages                                    next_step(3), give_step of the offer, Shared_Step_Begin(1) (stops)
!    lost                                      one 1-stage step at the offer, the first parcel marked lost before the
!                                              events; then a second step without a lost parcel
!    clockref <what> [<in.bin>]                set_time(-1) (negative), set_time after a step (late), set_time off a
!                                              binary file's time (binary, in.bin), a binary file off set_time's
!                                              time (setbin, in.bin), write_population off the clock (write): each
!                                              stops
!    gas <what>                                the first parcel's cell given a NaN temperature (nan-t), a temperature
!                                              of -1 K (neg-t) or a NaN conductivity (nan-k), then next_step(1) (stops)
!    out <n> <dt>[,<dt2>] <steps> <every> <rule> <last> <s0> <k0> <out.bin> [<in.bin>|- [<t0>]]
!                                              steps with n stages (in.bin read first, then set_time(t0)) of dt, or
!                                              dt at odd and dt2 at even global steps, and a coupler's outputs:
!                                              after each step whose global index s0 + s is a multiple of every, tag
!                                              -<k> (k counts on from k0), and at the end (last 1: the run's last
!                                              write, untagged, in place of a write due at the last step; last 2: after
!                                              it; last 0: none); rule keep (set_output, tag ''), number (set_output,
!                                              the tag), off (set_output(.false., tag)), gap (off at the first
!                                              numbered output, number after it), none (no call), reset (no
!                                              call, reset_state before each step); each output: writeout, then the
!                                              population to OUTPUT/popout<tag>.bin; out.bin after the last output;
!                                              the times are run_time's
!    midout                                    one step of 1 stage begun, its stage taken, then writeout (stops)
!    midpop                                    the same, then write_population(OUTPUT/midpop.bin) (stops)
!    midpop0                                   one step of 1 stage begun (BEGUN), then write_population before its
!                                              stage (stops)
!    midrates <n> <dt>                         one step of n stages at dt; next_step(n) and relaxation_time before it
!                                              and after its first stage, printed (stdout); the step then finished
!    factor <points.txt>                       drag_factor at each line's Re, slip Mach number and Tp/Tg
!    reread <n> <pop>                          next_step(n), read_population(pop) (no step between), next_step(n)
!    readstate <pop> [<pop2>]                  read_population(pop), READ <t> |<why>| (why empty when read), then the
!                                              SITE lines, INJ 0 and per group BASE <m> <g> <idBase> and LIVE <m> <g>
!                                              <n> <idmax> (n slots in flight, the largest ID among them, 0 if none)
!                                              whatever the read gave (no step); with pop2, READ1 <t> |<why>| of pop,
!                                              then pop2 read on the state pop left and the lines of the second read
!
!    refuse-inside <what>                      under a map: a 2-stage step begun and its first stage taken, then
!                                              next_step (next) or relaxation_time (tau) inside it (stops)
!    truncate <path> <n>                       the records' cut-back (IGLOO_records rec_truncate) of path to n bytes:
!                                              TRUNC <status>
!
!  Options, anywhere after the mode: --owner r1,r2,... (set_block_owner before setup_static); --poison (after set-up
!  the gas of every block another rank owns, interior and ring, set to 1e30); --gas-stage <eps> (run: before stage k of
!  step s, n stages a step, the x-velocity of every cell of this rank's blocks set to its set-up value times
!  1 + eps ((s - 1) n + k - 1)); --bookabs (BOOKABS after START and each STEP: the live parcels, sum M, sum |Mv|
!  per component, sum |Me|, sum |y Mv_z| + |z Mv_y|, over every rank); --deposits (the deposits' tally, STAGE <s> <k>
!  and DEP lines into OUTPUT/deposits.txt after each stage); --probe-deposits (after the first stage: deposits
!  allocated T|F); --source-ranks (after each stage SRCRANK <s> <k> <n> <d>: every rank's sources against rank 0's,
!  n values, d differing, -1 when a size differs); --pop-rank <r> <path> (readstate: rank r reads path; every rank
!  writes its READ and BASE <m> <g> <idBase> <lastID> lines into its rank log); --reread <s> <path> (run: after step s,
!  read_population(path), then REREAD <s> <t> in the log); --after-step <s> <command> (out and run, repeatable: after
!  the run's step s, rank 0 runs the shell command, an obstacle of a test placed or removed between steps; every rank
!  waits); --fsize <s> <n> (out and run, repeatable: from the run's step s on, each step runs with the soft file-size
!  limit at n bytes, n < 0 none, and every rank back at the start's after it, so that only the records of the steps
!  take it; SIGXFSZ blocked: a write past it fails); --sizes (out and run: RECSIZE <s> <file> <bytes> of each
!  material's exit and release record after each step, -1 without a file); --save <path> (readstate: after the reads,
!  write_population(path) at run_time, then SAVED <status> in the log).
!  Numbers go to OUTPUT/step-log.txt (ES24.16E3), written by rank 0; under a map each rank's PARCEL and FREE lines go
!  to OUTPUT/step-log.rank<r>.txt. The case's check.py reads them. Exit 1 on a refused step.
!  With injection sites, run writes SITE m g s (face cell, cell, code, points, pending, last, releases) and POINT at START.
!  With injection sites, run writes INJ <step> (injected_totals summed over the materials) after START and each STEP,
!  and with several materials INJM <step> <m> (material m's injected_totals) after each INJ.
!  On an axisymmetric wedge, run writes ANG <step> after START and each BOOK: the parcels' sum (x X M v)_x and the
!  gas's angular book, sum r_c q_theta of the sources (r_c a cell centre's radius) kept with the books' rows.
program stepdrive
  use, intrinsic :: iso_fortran_env, only: R8 => real64, int64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use IGLOO_module,       only: obj_IGLOO
  use IGLOO_Mod_MPI,      only: mpi_init_env, mpi_finalize_env, mpi_rank_, mpi_size_, mpi_abort_all, block_mode, &
                                mpi_ordered_sum_r8_array, mpi_compare_root_r8_array, owns_block, mpi_barrier_env
  use IGLOO_data_block,   only: writeDeposits
  use IGLOO_Lib_Mollify,  only: blockField
  use Lib_Equations,      only: toMeridian
  use IGLOO_Mod_Step,     only: time_accurate, next_step, give_step, Shared_Step_Begin, Shared_Step_Stage, &
                                Shared_Step_Events, Shared_Step_End, write_population, read_population, &
                                relaxation_time, parcel_totals, set_time, run_time, drag_factor, injected_totals
  use IGLOO_Mod_Exchange, only: gas_rate, add_birth_rate
  use IGLOO_variables,    only: axisym, ord2, depTally
  use, intrinsic :: iso_c_binding, only: c_int, c_long, c_ptr, c_null_ptr
  !$ use omp_lib, only: omp_get_max_threads
  implicit none
  !> libc's struct rlimit (rlim_t: unsigned long; RLIM_INFINITY reads -1)
  type, bind(C) :: rlimitT
    integer(c_long) :: cur, mx
  end type rlimitT
  interface
    integer(c_int) function c_getrlimit(res, rl) bind(C, name='getrlimit')
      import :: c_int, rlimitT
      integer(c_int), value :: res
      type(rlimitT) :: rl
    end function c_getrlimit
    integer(c_int) function c_setrlimit(res, rl) bind(C, name='setrlimit')
      import :: c_int, rlimitT
      integer(c_int), value :: res
      type(rlimitT) :: rl
    end function c_setrlimit
    !> sigset_t: 1024 bits
    integer(c_int) function c_sigemptyset(set) bind(C, name='sigemptyset')
      import :: c_int, c_long
      integer(c_long) :: set(16)
    end function c_sigemptyset
    integer(c_int) function c_sigaddset(set, sig) bind(C, name='sigaddset')
      import :: c_int, c_long
      integer(c_long) :: set(16)
      integer(c_int), value :: sig
    end function c_sigaddset
    integer(c_int) function c_sigprocmask(how, set, old) bind(C, name='sigprocmask')
      import :: c_int, c_long, c_ptr
      integer(c_int), value :: how
      integer(c_long) :: set(16)
      type(c_ptr), value :: old
    end function c_sigprocmask
  end interface
  !> Linux: RLIMIT_FSIZE, SIGXFSZ, SIG_BLOCK
  integer(c_int), parameter :: RLIM_FSIZE = 1, SIG_XFSZ = 25, SIG_BLOCK_ = 0
  type(obj_IGLOO) :: igloo
  character(len=256) :: mode, arg
  integer :: lg, lgp, lgd
  character(len=256), allocatable :: av(:)
  integer :: nav, popRank, rereadStep
  integer, allocatable :: owner(:)
  logical :: poisonOn, bookAbs, deposits, probeDep, srcRanks, blockRun, sizesOn
  character(len=256) :: popRankPath, rereadPath, savePath
  real(R8) :: gasStage
  type(blockField), allocatable :: uStage(:)
  !> --after-step: the steps and their commands; --fsize: the steps from which a file-size limit holds, its bytes
  integer, allocatable :: afterSteps(:), fsSteps(:)
  character(len=256), allocatable :: afterCmds(:)
  integer(int64), allocatable :: fsBytes(:)
  !> the soft file-size limit at the start, read at the first --fsize step
  type(rlimitT) :: fsStart
  logical :: fsRead = .false.

  call mpi_init_env()
  call parseArgs()
  mode = av(1)
  blockRun = allocated(owner) .and. mpi_size_ > 1
  if (mpi_rank_ == 0) then
    open(newunit=lg, file='OUTPUT/step-log.txt', status='replace', action='write')
  else
    open(newunit=lg, file='/dev/null', status='old', action='write')
  endif
  lgp = lg
  if (blockRun) then
    write(arg, '(a,i0,a)') 'OUTPUT/step-log.rank', mpi_rank_, '.txt'
    open(newunit=lgp, file=trim(arg), status='replace', action='write')
  endif
  if (deposits .and. mpi_rank_ == 0) open(newunit=lgd, file='OUTPUT/deposits.txt', status='replace', action='write')
  select case (trim(mode))
  case ('pop');   call run_pop()
  case ('popstat'); call run_popstat()
  case ('run');   call run_run()
  case ('reoffer'); call run_run()
  case ('reoffer2'); call run_run()
  case ('impact'); call run_run()
  case ('vary');  call run_run()
  case ('offer'); call run_offer()
  case ('begin'); call run_begin()
  case ('birth'); call run_birth()
  case ('seq');   call run_seq()
  case ('stages'); call run_stages()
  case ('gas');   call run_gas()
  case ('lost');  call run_lost()
  case ('clockref'); call run_clockref()
  case ('out');   call run_out()
  case ('midout'); call run_midout()
  case ('midpop', 'midpop0'); call run_midout()
  case ('midrates'); call run_midrates()
  case ('factor'); call run_factor()
  case ('reread'); call run_reread()
  case ('readstate'); call run_readstate()
  case ('refuse-inside'); call run_refuse_inside()
  case ('truncate'); call run_truncate()
  case default
    write(*,'(a)') ' usage: stepdrive pop|popstat|run|reoffer|reoffer2|impact|vary|offer|begin|seq|stages|gas|lost|' // &
                   'clockref|out|midout|midpop|midpop0|midrates|factor|reread|readstate|birth|refuse-inside|truncate ...'
    error stop 1
  end select
  close(lg)
  if (lgp /= lg) close(lgp)
  if (deposits .and. mpi_rank_ == 0) close(lgd)
  call mpi_finalize_env()

contains

  integer function iarg(k)
    integer, intent(in) :: k
    arg = sarg(k)
    read(arg, *) iarg
  end function iarg

  real(R8) function rarg(k)
    integer, intent(in) :: k
    arg = sarg(k)
    read(arg, *) rarg
  end function rarg

  character(len=256) function sarg(k)
    integer, intent(in) :: k
    sarg = ''
    if (k >= 1 .and. k <= nav) sarg = av(k)
  end function sarg


  !> The arguments into av (nav of them) without the options, which set the module's switches.
  subroutine parseArgs()
    character(len=256) :: a
    integer :: k, na, i, n, p0
    integer :: s
    integer(int64) :: nb
    integer(c_long) :: set(16)
    poisonOn = .false.; bookAbs = .false.; deposits = .false.; probeDep = .false.; srcRanks = .false.
    popRank = -1; popRankPath = ''; rereadStep = -1; rereadPath = ''; gasStage = 0._R8
    savePath = ''; sizesOn = .false.
    allocate(afterSteps(0), afterCmds(0), fsSteps(0), fsBytes(0))
    na = command_argument_count()
    allocate(av(max(na, 1))); av = ''
    nav = 0; k = 1
    do while (k <= na)
      call get_command_argument(k, a)
      select case (trim(a))
      case ('--owner')
        k = k + 1; call get_command_argument(k, a)
        n = 1
        do i = 1, len_trim(a)
          if (a(i:i) == ',') n = n + 1
        enddo
        allocate(owner(n)); p0 = 1; n = 0
        do i = 1, len_trim(a) + 1
          if (i > len_trim(a)) then
            n = n + 1; read(a(p0:len_trim(a)), *) owner(n)
          elseif (a(i:i) == ',') then
            n = n + 1; read(a(p0:i-1), *) owner(n); p0 = i + 1
          endif
        enddo
      case ('--poison');         poisonOn = .true.
      case ('--gas-stage')
        k = k + 1; call get_command_argument(k, a); read(a, *) gasStage
      case ('--bookabs');        bookAbs = .true.
      case ('--deposits');       deposits = .true.
      case ('--probe-deposits'); probeDep = .true.
      case ('--source-ranks');   srcRanks = .true.
      case ('--pop-rank')
        k = k + 1; call get_command_argument(k, a); read(a, *) popRank
        k = k + 1; call get_command_argument(k, popRankPath)
      case ('--reread')
        k = k + 1; call get_command_argument(k, a); read(a, *) rereadStep
        k = k + 1; call get_command_argument(k, rereadPath)
      case ('--after-step')
        k = k + 1; call get_command_argument(k, a); read(a, *) s
        k = k + 1; call get_command_argument(k, a)
        afterSteps = [afterSteps, s]
        afterCmds = [character(len=256) :: afterCmds, a]
      case ('--fsize')
        k = k + 1; call get_command_argument(k, a); read(a, *) s
        k = k + 1; call get_command_argument(k, a); read(a, *) nb
        !> SIGXFSZ blocked before the OpenMP threads start: a write past the limit fails with EFBIG
        if (size(fsSteps) == 0) then
          if (c_sigemptyset(set) /= 0) error stop 'stepdrive: --fsize: sigemptyset failed'
          if (c_sigaddset(set, SIG_XFSZ) /= 0) error stop 'stepdrive: --fsize: sigaddset failed'
          if (c_sigprocmask(SIG_BLOCK_, set, c_null_ptr) /= 0) error stop 'stepdrive: --fsize: SIGXFSZ not blocked'
        endif
        fsSteps = [fsSteps, s]
        fsBytes = [fsBytes, nb]
      case ('--sizes');          sizesOn = .true.
      case ('--save')
        k = k + 1; call get_command_argument(k, savePath)
      case default
        nav = nav + 1; av(nav) = a
      end select
      k = k + 1
    enddo
  end subroutine parseArgs


  !> set_block_owner (a map given), the deposits' tally, setup; --poison: the unowned blocks' gas; --gas-stage: the
  !  owned blocks' set-up x-velocity kept.
  subroutine doSetup()
    integer :: b
    if (allocated(owner)) call igloo%set_block_owner(owner)
    if (deposits) depTally = .true.
    call igloo%setup()
    if (poisonOn) then
      do b = 1, size(igloo%gasblock)
        if (owns_block(b)) cycle
        associate(gb => igloo%gasblock(b))
        gb%density = 1.e30_R8; gb%velocity = 1.e30_R8; gb%temperature = 1.e30_R8
        gb%mil = 1.e30_R8; gb%kl = 1.e30_R8; gb%gam = 1.e30_R8; gb%R = 1.e30_R8
        end associate
      enddo
    endif
    if (gasStage /= 0._R8) then
      allocate(uStage(size(igloo%gasblock)))
      do b = 1, size(igloo%gasblock)
        if (.not. owns_block(b)) cycle
        associate(gb => igloo%gasblock(b))
        allocate(uStage(b)%q(gb%Nx, gb%Ny, gb%Nz))
        uStage(b)%q = gb%velocity(1, 1:gb%Nx, 1:gb%Ny, 1:gb%Nz)
        end associate
      enddo
    endif
  end subroutine doSetup


  !> --gas-stage: the x-velocity of every cell of this rank's blocks, its set-up value times f.
  subroutine stageGas(f)
    real(R8), intent(in) :: f
    integer :: b
    do b = 1, size(igloo%gasblock)
      if (.not. owns_block(b)) cycle
      associate(gb => igloo%gasblock(b))
      gb%velocity(1, 1:gb%Nx, 1:gb%Ny, 1:gb%Nz) = uStage(b)%q*f
      end associate
    enddo
  end subroutine stageGas


  !> After stage k of step s: the deposits' dump (--deposits), whether they are allocated (--probe-deposits, after
  !  the first stage), every rank's sources against rank 0's (--source-ranks).
  subroutine afterStage(s, k)
    integer, intent(in) :: s, k
    integer :: b, c, nv, nd, ntot, dtot
    logical :: anyDep
    if (deposits .and. mpi_rank_ == 0) then
      write(lgd, '(a,i0,1x,i0)') 'STAGE ', s, k
      call writeDeposits(igloo%source, lgd)
    endif
    if (probeDep .and. s == 1 .and. k == 1) then
      anyDep = .false.
      if (allocated(igloo%source)) then
        do b = 1, size(igloo%source)
          anyDep = anyDep .or. allocated(igloo%source(b)%depN)
        enddo
      endif
      if (mpi_rank_ == 0) write(*,'(a,l1)') ' [stepdrive] deposits allocated: ', anyDep
    endif
    if (srcRanks) then
      ntot = 0; dtot = 0
      do b = 1, size(igloo%geoblock)
        do c = 1, 3
          call cmpRoot(b, c, nv, nd)
          ntot = ntot + max(nv, 0)
          if (nd < 0) then
            dtot = -1
          elseif (dtot >= 0) then
            dtot = dtot + nd
          endif
        enddo
      enddo
      write(lg, '(a,4(1x,i0))') 'SRCRANK ', s, k, ntot, dtot
    endif
  end subroutine afterStage


  !> Block b's source field c (1 mass, 2 momentum, 3 energy) against rank 0's: nv values, nd differing (-1: a size
  !  differs between the ranks); an unallocated array takes part with no values.
  subroutine cmpRoot(b, c, nv, nd)
    integer, intent(in)  :: b, c
    integer, intent(out) :: nv, nd
    real(R8), allocatable :: v(:)
    allocate(v(0))
    if (allocated(igloo%source)) then
      if (b <= size(igloo%source)) then
        associate(sb => igloo%source(b))
        select case (c)
        case (1)
          if (allocated(sb%sourceMass)) v = reshape(sb%sourceMass, [size(sb%sourceMass)])
        case (2)
          if (allocated(sb%sourceMom)) v = reshape(sb%sourceMom, [size(sb%sourceMom)])
        case (3)
          if (allocated(sb%sourceEn)) v = reshape(sb%sourceEn, [size(sb%sourceEn)])
        end select
        end associate
      endif
    endif
    nv = size(v)
    call mpi_compare_root_r8_array(v, nv, nd)
  end subroutine cmpRoot


  !> BOOKABS: the live parcels and the sums of the books' terms in absolute value, over every rank.
  subroutine writeBookAbs(s)
    integer, intent(in) :: s
    real(R8) :: a(7), mv(3), u(7)
    integer :: m, g, ip
    a = 0._R8
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        do ip = 1, igloo%material(m)%group(g)%nactive
          associate(p => igloo%material(m)%group(g)%particle(ip))
          if (p%time < 0._R8) cycle
          u = p%taU(1:7)
          mv = toMeridian(u(4:6), u(1:3))
          a = a + [1._R8, abs(p%mdot), abs(mv), abs(u(7)), abs(u(2)*u(6)) + abs(u(3)*u(5))]
          end associate
        enddo
      enddo
    enddo
    if (block_mode()) call mpi_ordered_sum_r8_array(a, 7)
    write(lg, '(a,i0,1x,i0,6(1x,es24.16e3))') 'BOOKABS ', s, nint(a(1)), a(2:7)
  end subroutine writeBookAbs


  subroutine run_pop()
    character(len=:), allocatable :: why
    real(R8) :: t
    integer  :: m, g, nlive
    call doSetup()
    call write_population(igloo, trim(sarg(2)), 0._R8)
    call emptyPopulation()
    call read_population(igloo, trim(sarg(2)), t, why)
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
    call write_population(igloo, trim(sarg(3)), t)
    write(lg, '(a,es24.16e3)') 'POP time ', t
    write(lg, '(a,i0)') 'POP live ', nlive
  end subroutine run_pop


  !> The population to a.bin with write_population's status, logged as POPSTAT <status>: a coupler's call (under a
  !  map every rank's status, each in its own log).
  subroutine run_popstat()
    integer :: st
    call doSetup()
    st = -999
    call write_population(igloo, trim(sarg(2)), 0._R8, status=st)
    write(lgp, '(a,i0)') 'POPSTAT ', st
  end subroutine run_popstat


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
        gr%nactive = 0; gr%nparticles = 0; gr%lastID = 0; gr%idBase = 0; gr%freeHint = 1
        end associate
      enddo
    enddo
  end subroutine emptyPopulation


  !> The parcels' totals over every material: mass, momentum (3), energy [kg, kg m/s, J] (parcel_totals).
  function parcelTotals() result(s)
    real(R8) :: s(5), ms, mo(3), en
    integer :: m
    s = 0._R8
    do m = 1, size(igloo%material)
      call parcel_totals(igloo, m, ms, mo, en)
      s = s + [ms, mo, en]
    enddo
  end function parcelTotals


  !> Some group has injection sites.
  logical function hasSites()
    integer :: m, g
    hasSites = .false.
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        if (allocated(igloo%material(m)%group(g)%site)) hasSites = hasSites .or. size(igloo%material(m)%group(g)%site) > 0
      enddo
    enddo
  end function hasSites


  !> What the sites released over every material: mass, momentum (3), energy, and their pending mass (injected_totals).
  function injTotals() result(s)
    real(R8) :: s(6), ms, mo(3), en, pe
    integer :: m
    s = 0._R8
    do m = 1, size(igloo%material)
      call injected_totals(igloo, m, ms, mo, en, pe)
      s = s + [ms, mo, en, pe]
    enddo
  end function injTotals


  !> Material m's injected_totals after step s (INJM line).
  subroutine writeInjM(s)
    integer, intent(in) :: s
    real(R8) :: ms, mo(3), en, pe
    integer  :: m
    if (size(igloo%material) < 2) return
    do m = 1, size(igloo%material)
      call injected_totals(igloo, m, ms, mo, en, pe)
      write(lg, '(a,i0,1x,i0,6(1x,es24.16e3))') 'INJM ', s, m, ms, mo, en, pe
    enddo
  end subroutine writeInjM


  !> The face cells of codes 401 and 411 (b, f, m, n) with their set-up mdotGas and uGasFace.
  subroutine inletCells(at, md0, u0)
    integer,  allocatable, intent(out) :: at(:,:)
    real(R8), allocatable, intent(out) :: md0(:), u0(:,:)
    integer :: b, f, m, n, c, pass
    do pass = 1, 2
      c = 0
      do b = 1, size(igloo%geoblock)
        do f = 1, 6
          do n = 1, igloo%geoblock(b)%face(f)%Nn
            do m = 1, igloo%geoblock(b)%face(f)%Nm
              select case (igloo%geoblock(b)%face(f)%cell(m, n)%bcdef)
              case (401, 411)
                c = c + 1
                if (pass == 2) then
                  at(:, c) = [b, f, m, n]
                  md0(c)   = igloo%geoblock(b)%face(f)%cell(m, n)%mdotGas
                  u0(:, c) = igloo%geoblock(b)%face(f)%cell(m, n)%uGasFace
                endif
              end select
            enddo
          enddo
        enddo
      enddo
      if (pass == 1) allocate(at(4, c), md0(c), u0(3, c))
    enddo
  end subroutine inletCells


  !> Each site and its points (SITE, POINT lines).
  subroutine writeSites()
    integer :: m, g, s, k
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        if (.not. allocated(igloo%material(m)%group(g)%site)) cycle
        do s = 1, size(igloo%material(m)%group(g)%site)
          associate(st => igloo%material(m)%group(g)%site(s))
          write(lg, '(a,13(1x,i0),2(1x,es24.16e3),1x,i0)') 'SITE ', m, g, s, st%key, st%cell, st%code, &
            size(st%pts, 2), st%pending, st%tLast, st%nReleased
          do k = 1, size(st%pts, 2)
            write(lg, '(a,4(1x,i0),3(1x,es24.16e3))') 'POINT ', m, g, s, k, st%pts(:, k)
          enddo
          end associate
        enddo
      enddo
    enddo
  end subroutine writeSites


  !> What the parcels give the gas over every geometry cell [N, W], stage k.
  function gasTotals() result(q)
    real(R8) :: q(4)
    integer :: b, i, j, k
    q = 0._R8
    do b = 1, size(igloo%geoblock)
      do k = 1, igloo%geoblock(b)%Nz; do j = 1, igloo%geoblock(b)%Ny; do i = 1, igloo%geoblock(b)%Nx
        q = q + gas_rate(igloo, b, i, j, k)
      enddo; enddo; enddo
    enddo
  end function gasTotals


  !> The gas's rate of angular momentum about the x axis: each cell's azimuthal momentum source times its centre's radius.
  function gasAngular() result(q)
    real(R8) :: q, r(4)
    integer :: b, i, j, k
    q = 0._R8
    do b = 1, size(igloo%geoblock)
      do k = 1, igloo%geoblock(b)%Nz; do j = 1, igloo%geoblock(b)%Ny; do i = 1, igloo%geoblock(b)%Nx
        r = gas_rate(igloo, b, i, j, k)
        q = q + norm2(igloo%geoblock(b)%center(2:3, i, j, k))*r(3)
      enddo; enddo; enddo
    enddo
  end function gasAngular


  !> The parcels' angular momentum about the x axis, sum (x X M v)_x over those in flight [kg m2/s].
  function parcelAngular() result(L)
    real(R8) :: L, u(6), Lr(1)
    integer :: m, g, ip
    L = 0._R8
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        do ip = 1, igloo%material(m)%group(g)%nactive
          if (igloo%material(m)%group(g)%particle(ip)%time < 0._R8) cycle
          u = igloo%material(m)%group(g)%particle(ip)%taU(1:6)
          L = L + u(2)*u(6) - u(3)*u(5)
        enddo
      enddo
    enddo
    if (block_mode()) then
      Lr(1) = L
      call mpi_ordered_sum_r8_array(Lr, 1)
      L = Lr(1)
    endif
  end function parcelAngular


  subroutine run_run()
    real(R8), parameter :: RKC(3,3) = reshape([1._R8, 0._R8, 0._R8, 1._R8, 0.5_R8, 0._R8, 1._R8, 0.25_R8, 2._R8/3._R8], &
                                              [3,3], order=[2,1])
    character(len=:), allocatable :: why
    real(R8) :: dt, t, off, off2, Gb(4), Gb0(4), P0(5), dts(2), va, fs, GL, GL0
    real(R8), allocatable :: md0(:), u0(:,:)
    integer,  allocatable :: at(:,:)
    integer  :: n, nSteps, s, k, m, g, ip, b, i, j, kk, vp, c, ios
    logical  :: reoffer, window, vary
    n = iarg(2); nSteps = iarg(4)
    reoffer = trim(mode) == 'reoffer' .or. trim(mode) == 'reoffer2'
    window  = trim(mode) == 'reoffer2'
    vary    = trim(mode) == 'vary'
    if (vary) then
      arg = sarg(3)
      read(arg, *, iostat=ios) dts
      if (ios /= 0) then
        read(arg, *) dts(1)
        dts(2) = dts(1)
      endif
      dt = dts(1)
      va = rarg(6); vp = iarg(7)
      if (vp < 1) error stop 'stepdrive: vary: p must be 1 or more'
    else
      dt = rarg(3)
    endif
    off2 = 0._R8
    call doSetup()
    if (vary) call inletCells(at, md0, u0)
    if (.not. vary .and. nav >= 6 .and. trim(sarg(6)) /= '-') then
      call read_population(igloo, trim(sarg(6)), t, why)
      if (len(why) > 0) then
        write(*,'(a)') ' [FAIL] '//why
        error stop 1
      endif
    endif
    if (.not. vary .and. nav >= 7) call set_time(igloo, rarg(7))
    t = run_time(igloo)
    if (.not. time_accurate(igloo)) error stop 'stepdrive: input.ini sets no [IGLOO-Numerics] time-accurate = true'
    P0 = parcelTotals()
    Gb = 0._R8
    GL = 0._R8
    write(lg, '(a,i0,a,es24.16e3,5(1x,es24.16e3))') 'START ', n, ' ', t, P0
    if (bookAbs) call writeBookAbs(0)
    if (axisym) write(lg, '(a,i0,2(1x,es24.16e3))') 'ANG ', 0, parcelAngular(), GL
    if (hasSites()) then
      call writeSites()
      write(lg, '(a,i0,6(1x,es24.16e3))') 'INJ ', 0, injTotals()
      call writeInjM(0)
    endif
    do s = 1, nSteps
      if (vary) then
        dt = dts(2 - mod(s, 2))
        fs = 1._R8 + va*real(mod(s - 1, vp), R8)
        do c = 1, size(md0)
          igloo%geoblock(at(1, c))%face(at(2, c))%cell(at(3, c), at(4, c))%mdotGas  = fs*md0(c)
          igloo%geoblock(at(1, c))%face(at(2, c))%cell(at(3, c), at(4, c))%uGasFace = fs*u0(:, c)
        enddo
        write(lg, '(a,i0,2(1x,es24.16e3))') 'VARY ', s, fs, dt
      endif
      call stepLimit(s)
      if ((reoffer .and. s == 2) .or. (window .and. s == 3)) then
        off = off2
      else
        off = next_step(igloo, n)
      endif
      call give_step(igloo, dt, why)
      if (len(why) > 0) then
        write(*,'(a,es24.16e3,a,es24.16e3)') ' [FAIL] step refused: '//why//', dt ', dt, ', offer ', off
        error stop 1
      endif
      call Shared_Step_Begin(igloo, n)
      if (window .and. s == 2) then
        off2 = next_step(igloo, n)
        write(*,'(a,es24.16e3)') ' [stepdrive] offer inside step 2 before its first stage ', off2
      endif
      Gb0 = Gb
      GL0 = GL
      do k = 1, n
        if (gasStage /= 0._R8) call stageGas(1._R8 + gasStage*real((s - 1)*n + k - 1, R8))
        call Shared_Step_Stage(igloo, k)
        if (reoffer .and. s == 1 .and. k == 1) then
          off2 = next_step(igloo, n)
          write(*,'(a,es24.16e3)') ' [stepdrive] offer inside step 1 ', off2
        endif
        Gb = Gb0 + RKC(n, k)*(Gb - Gb0 + dt*gasTotals())
        if (axisym) GL = GL0 + RKC(n, k)*(GL - GL0 + dt*gasAngular())
        call afterStage(s, k)
        if (k == n) call Shared_Step_Events(igloo)
      enddo
      call Shared_Step_End(igloo)
      call stepDone(s)
      t = run_time(igloo)
      write(lg, '(a,i0,7(1x,es24.16e3))') 'STEP ', s, t, off, parcelTotals()
      if (bookAbs) call writeBookAbs(s)
      if (hasSites()) then
        write(lg, '(a,i0,6(1x,es24.16e3))') 'INJ ', s, injTotals()
        call writeInjM(s)
      endif
      write(lg, '(a,4(1x,es24.16e3))') 'BOOK ', Gb
      if (axisym) write(lg, '(a,i0,2(1x,es24.16e3))') 'ANG ', s, parcelAngular(), GL
      if (s == rereadStep) then
        call read_population(igloo, trim(rereadPath), t, why)
        if (len(why) > 0) then
          write(*,'(a)') ' [FAIL] '//why
          error stop 1
        endif
        write(lg, '(a,i0,1x,es24.16e3)') 'REREAD ', s, t
      endif
    enddo
    write(lg, '(a,es24.16e3)') 'TAU ', relaxation_time(igloo)
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        do ip = 1, igloo%material(m)%group(g)%nactive
          associate(p => igloo%material(m)%group(g)%particle(ip))
          if (p%time < 0._R8) then
            write(lgp, '(a,4(1x,i0))') 'FREE ', m, g, ip, p%ID
          else
            write(lgp, '(a,5(1x,i0),9(1x,es24.16e3))') 'PARCEL ', m, g, ip, p%ID, p%i(1), p%stateVar(1:6), p%tp, &
                                                       p%time, p%d
          endif
          end associate
        enddo
      enddo
    enddo
    do b = 1, size(igloo%geoblock)
      do kk = 1, igloo%geoblock(b)%Nz; do j = 1, igloo%geoblock(b)%Ny; do i = 1, igloo%geoblock(b)%Nx
        write(lg, '(a,4(1x,i0),4(1x,es24.16e3))') 'SRC ', b, i, j, kk, gas_rate(igloo, b, i, j, kk)
      enddo; enddo; enddo
    enddo
    call write_population(igloo, trim(sarg(5)), t)
    if (trim(mode) /= 'impact') return
    call igloo%writeout()
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        do ip = 1, igloo%material(m)%group(g)%nactive
          associate(p => igloo%material(m)%group(g)%particle(ip))
          if (p%time < 0._R8 .and. p%exitCode /= 0) write(lg, '(a,9(1x,i0),6(1x,es24.16e3))') 'IMPACT ', m, g, ip, &
            p%ID, p%exitCode, p%exitCell, p%stateVar(1:3), p%vImp
          end associate
        enddo
      enddo
    enddo
  end subroutine run_run


  subroutine say(tag, why)
    character(len=*), intent(in) :: tag, why
    write(lg, '(a)') 'OFFER '//tag//' |'//why//'|'
  end subroutine say


  subroutine run_offer()
    character(len=:), allocatable :: why
    real(R8) :: off, off2
    integer  :: n, k
    n = iarg(2)
    call doSetup()
    if (nav >= 3) call setRing(rarg(3))
    call give_step(igloo, 1.e-6_R8, why);                           call say('before-next', why)
    call write_population(igloo, 'OUTPUT/pre.bin', 0._R8)
    off  = next_step(igloo, n)
    off2 = next_step(igloo, n)
    call write_population(igloo, 'OUTPUT/post.bin', 0._R8)
    write(lg, '(a,2(1x,es24.16e3))') 'OFFERED ', off, off2
    write(lg, '(a,es24.16e3)') 'TAU ', relaxation_time(igloo)
    if (.not. time_accurate(igloo)) then
      call give_step(igloo, 1.e-6_R8, why);                         call say('steady', why)
      return
    endif
    call give_step(igloo, off*(1._R8 + 1.e-9_R8), why);              call say('longer', why)
    call give_step(igloo, -1._R8, why);                              call say('negative', why)
    call give_step(igloo, 0._R8, why);                               call say('zero', why)
    call give_step(igloo, ieee_value(1._R8, ieee_quiet_nan), why);   call say('nan', why)
    call give_step(igloo, off*(1._R8 + 1.e-13_R8), why);             call say('within', why)
    call give_step(igloo, off, why);                                 call say('taken', why)
    call Shared_Step_Begin(igloo, n)
    do k = 1, n
      call Shared_Step_Stage(igloo, k)
      if (k == n) call Shared_Step_Events(igloo)
    enddo
    call Shared_Step_End(igloo)
    call give_step(igloo, off, why);                                 call say('stale', why)
  end subroutine run_offer


  !> Every gas block's ghost ring (gas order 2: the arrays' layer 0 and N+1) set to v, the fields a ring fill writes.
  subroutine setRing(v)
    real(R8), intent(in) :: v
    integer :: b, i, j, k, n(3), k0
    do b = 1, size(igloo%gasblock)
      associate(gb => igloo%gasblock(b))
      if (lbound(gb%velocity, 2) /= 0) cycle
      n = [ubound(gb%velocity, 2), ubound(gb%velocity, 3), ubound(gb%velocity, 4)]; k0 = lbound(gb%velocity, 4)
      do k = k0, n(3); do j = 0, n(2); do i = 0, n(1)
        if (i > 0 .and. i < n(1) .and. j > 0 .and. j < n(2) .and. (k0 == 1 .or. (k > 0 .and. k < n(3)))) cycle
        gb%density(:, i, j, k) = v; gb%velocity(:, i, j, k) = v; gb%temperature(i, j, k) = v
        gb%mil(i, j, k) = v; gb%kl(i, j, k) = v; gb%gam(i, j, k) = v; gb%R(i, j, k) = v
      enddo; enddo; enddo
      end associate
    enddo
    write(lg, '(a,es24.16e3)') 'RING ', v
  end subroutine setRing


  subroutine run_factor()
    real(R8) :: re, ma, tr
    integer  :: u, ios
    call doSetup()
    open(newunit=u, file=trim(sarg(2)), status='old', action='read')
    do
      read(u, *, iostat=ios) re, ma, tr
      if (ios /= 0) exit
      write(lg, '(a,4(1x,es24.16e3))') 'FACTOR ', re, ma, tr, drag_factor(re, ma, tr)
    enddo
    close(u)
  end subroutine run_factor


  subroutine run_reread()
    character(len=:), allocatable :: why
    real(R8) :: off, off2, t
    integer  :: n
    n = iarg(2)
    call doSetup()
    off = next_step(igloo, n)
    call read_population(igloo, trim(sarg(3)), t, why)
    if (len(why) > 0) then
      write(lg, '(a)') 'REREAD |'//why//'|'
      error stop 1
    endif
    off2 = next_step(igloo, n)
    write(lg, '(a,2(1x,es24.16e3))') 'OFFERED ', off, off2
  end subroutine run_reread


  subroutine run_readstate()
    character(len=:), allocatable :: why
    real(R8) :: t
    integer :: m, g, ip, nLive, ios
    integer(int64) :: idMax
    call doSetup()
    if (popRank == mpi_rank_) then
      call read_population(igloo, trim(popRankPath), t, why)
    else
      call read_population(igloo, trim(sarg(2)), t, why)
    endif
    if (popRank >= 0) then
      write(lgp, '(a,es24.16e3,a)') 'READ ', t, ' |'//why//'|'
      do m = 1, size(igloo%material)
        do g = 1, igloo%material(m)%ngroups
          write(lgp, '(a,4(1x,i0))') 'BASE ', m, g, igloo%material(m)%group(g)%idBase, igloo%material(m)%group(g)%lastID
        enddo
      enddo
    endif
    if (nav >= 3) then
      write(lg, '(a,es24.16e3,a)') 'READ1 ', t, ' |'//why//'|'
      call read_population(igloo, trim(sarg(3)), t, why)
    endif
    write(lg, '(a,es24.16e3,a)') 'READ ', t, ' |'//why//'|'
    call writeSites()
    write(lg, '(a,i0,6(1x,es24.16e3))') 'INJ ', 0, injTotals()
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        write(lg, '(a,3(1x,i0))') 'BASE ', m, g, igloo%material(m)%group(g)%idBase
        nLive = 0; idMax = 0_int64
        do ip = 1, igloo%material(m)%group(g)%nactive
          if (igloo%material(m)%group(g)%particle(ip)%time >= 0._R8) then
            nLive = nLive + 1
            idMax = max(idMax, igloo%material(m)%group(g)%particle(ip)%ID)
          endif
        enddo
        write(lg, '(a,4(1x,i0))') 'LIVE ', m, g, nLive, idMax
      enddo
    enddo
    if (len_trim(savePath) > 0) then
      call write_population(igloo, trim(savePath), run_time(igloo), ios)
      write(lg, '(a,i0)') 'SAVED ', ios
    endif
  end subroutine run_readstate


  !> Under a map: a 2-stage step begun and its first stage taken, then next_step (next) or relaxation_time (tau)
  !  inside it (stops).
  subroutine run_refuse_inside()
    character(len=:), allocatable :: why
    real(R8) :: off, r
    call doSetup()
    off = next_step(igloo, 2)
    call give_step(igloo, off, why)
    call Shared_Step_Begin(igloo, 2)
    call Shared_Step_Stage(igloo, 1)
    write(lg, '(a)') 'BEGUN'
    flush(lg)
    select case (trim(sarg(2)))
    case ('next'); off = next_step(igloo, 2)
    case ('tau');  r = relaxation_time(igloo)
    case default;  error stop 'stepdrive: refuse-inside next|tau'
    end select
    write(lg, '(a)') 'RETURNED '//trim(sarg(2))
  end subroutine run_refuse_inside


  subroutine run_begin()
    real(R8) :: off
    integer  :: n
    n = iarg(2)
    call doSetup()
    off = next_step(igloo, n)
    write(lg, '(a,es24.16e3)') 'OFFERED ', off
    call Shared_Step_Begin(igloo, n)
  end subroutine run_begin


  subroutine run_birth()
    character(len=:), allocatable :: why
    real(R8) :: off
    call doSetup()
    call add_birth_rate(igloo, 2, 1, 10, 3, 3, 1.e-6_R8, [1._R8, 0._R8, 0._R8], 600._R8, 1.e-5_R8, why)
    write(lg, '(a)') 'BIRTH |'//why//'|'
    off = next_step(igloo, 1)
    call give_step(igloo, min(off, 1.e-4_R8), why)
    call Shared_Step_Begin(igloo, 1)
    call Shared_Step_Stage(igloo, 1)
    call Shared_Step_Events(igloo)
    call Shared_Step_End(igloo)
    write(lg, '(a,i0,1x,i0)') 'LIVE ', igloo%material(2)%group(1)%nactive, igloo%material(2)%births%n
  end subroutine run_birth


  subroutine run_seq()
    character(len=:), allocatable :: why
    real(R8) :: off
    call doSetup()
    off = next_step(igloo, 1)
    call give_step(igloo, off, why)
    call Shared_Step_Begin(igloo, 1)
    call Shared_Step_Stage(igloo, 1)
    call Shared_Step_Events(igloo)
    call Shared_Step_End(igloo)
    write(lg, '(a)') 'STEP 1 ended'
    select case (trim(sarg(2)))
    case ('stage');  call Shared_Step_Stage(igloo, 1)
    case ('events'); call Shared_Step_Events(igloo)
    case ('end');    call Shared_Step_End(igloo)
    end select
    write(lg, '(a)') 'RETURNED '//trim(sarg(2))
  end subroutine run_seq


  subroutine run_stages()
    character(len=:), allocatable :: why
    real(R8) :: off
    call doSetup()
    off = next_step(igloo, 3)
    call give_step(igloo, off, why)
    write(lg, '(a,es24.16e3,a)') 'OFFERED ', off, ' |'//why//'|'
    call Shared_Step_Begin(igloo, 1)
    write(lg, '(a)') 'RETURNED begin'
  end subroutine run_stages


  subroutine run_lost()
    character(len=:), allocatable :: why
    real(R8) :: off
    integer  :: s
    call doSetup()
    do s = 1, 2
      off = next_step(igloo, 1)
      call give_step(igloo, off, why)
      call Shared_Step_Begin(igloo, 1)
      call Shared_Step_Stage(igloo, 1)
      if (s == 1) igloo%material(1)%group(1)%particle(1)%lost = .true.
      call Shared_Step_Events(igloo)
      call Shared_Step_End(igloo)
      write(lg, '(a,i0,1x,i0)') 'LIVE ', s, igloo%material(1)%group(1)%nparticles
    enddo
  end subroutine run_lost


  subroutine run_clockref()
    character(len=:), allocatable :: why
    real(R8) :: off, t
    call doSetup()
    select case (trim(sarg(2)))
    case ('negative')
      call set_time(igloo, -1._R8)
    case ('late')
      off = next_step(igloo, 1)
      call give_step(igloo, min(off, 1.e-4_R8), why)
      call Shared_Step_Begin(igloo, 1)
      call Shared_Step_Stage(igloo, 1)
      call Shared_Step_Events(igloo)
      call Shared_Step_End(igloo)
      write(lg, '(a)') 'STEP 1 ended'
      call set_time(igloo, 0.5_R8)
    case ('binary')
      call read_population(igloo, trim(sarg(3)), t, why)
      write(lg, '(a,es24.16e3,a)') 'READ ', t, ' |'//why//'|'
      call set_time(igloo, t + 1.e-3_R8)
    case ('setbin')
      call set_time(igloo, 0.25_R8)
      call read_population(igloo, trim(sarg(3)), t, why)
      write(lg, '(a,es24.16e3,a)') 'READ ', t, ' |'//why//'|'
    case ('write')
      call set_time(igloo, 0.25_R8)
      call write_population(igloo, 'OUTPUT/w.bin', 0._R8)
    end select
    write(lg, '(a)') 'RETURNED '//trim(sarg(2))
  end subroutine run_clockref


  subroutine run_gas()
    real(R8) :: off
    integer  :: c(4)
    call doSetup()
    c = igloo%material(1)%group(1)%particle(1)%i
    write(lg, '(a,4(1x,i0))') 'CELL', c
    associate(gb => igloo%gasblock(c(1)))
    select case (trim(sarg(2)))
    case ('nan-t'); gb%temperature(c(2), c(3), c(4)) = ieee_value(1._R8, ieee_quiet_nan)
    case ('neg-t'); gb%temperature(c(2), c(3), c(4)) = -1._R8
    case ('nan-k'); gb%kl(c(2), c(3), c(4)) = ieee_value(1._R8, ieee_quiet_nan)
    end select
    end associate
    off = next_step(igloo, 1)
    write(lg, '(a,es24.16e3)') 'OFFERED ', off
  end subroutine run_gas


  !> One step of n stages and dt: next_step, give_step, Shared_Step_Begin, the stages (Shared_Step_Events after the
  !  last), Shared_Step_End; a refused step stops the driver.
  subroutine oneStep(n, dt)
    integer,  intent(in) :: n
    real(R8), intent(in) :: dt
    character(len=:), allocatable :: why
    real(R8) :: off
    integer  :: k
    off = next_step(igloo, n)
    call give_step(igloo, dt, why)
    if (len(why) > 0) then
      write(*,'(a,es24.16e3,a,es24.16e3)') ' [FAIL] step refused: '//why//', dt ', dt, ', offer ', off
      error stop 1
    endif
    call Shared_Step_Begin(igloo, n)
    do k = 1, n
      call Shared_Step_Stage(igloo, k)
      if (k == n) call Shared_Step_Events(igloo)
    enddo
    call Shared_Step_End(igloo)
  end subroutine oneStep


  !> One output after global step sg at time t: set_output by the rule, writeout, the population to
  !  OUTPUT/popout<tag>.bin; the line OUT <sg> <t> |<tag>|.
  subroutine outputAt(rule, numbered, sg, t)
    character(len=*), intent(in) :: rule, numbered
    integer,          intent(in) :: sg
    real(R8),         intent(in) :: t
    character(len=:), allocatable :: tag
    tag = numbered
    if (rule == 'keep' .or. rule == 'none' .or. rule == 'reset') tag = ''
    select case (rule)
    case ('keep', 'number'); call igloo%set_output(.true., tag)
    case ('off');            call igloo%set_output(.false., tag)
    case ('none', 'reset')
    case default;            error stop 'stepdrive: out: the rule is keep, number, off, gap, none or reset'
    end select
    call igloo%writeout()
    call write_population(igloo, 'OUTPUT/popout'//tag//'.bin', t)
    write(lg, '(a,i0,1x,es24.16e3,a)') 'OUT ', sg, t, ' |'//tag//'|'
  end subroutine outputAt


  !> The rule of one output: gap is off at the first numbered output and number after it.
  function ruleAt(rule, first) result(r)
    character(len=*), intent(in) :: rule
    logical,          intent(in) :: first
    character(len=:), allocatable :: r
    r = rule
    if (rule == 'gap') then
      r = 'number'
      if (first) r = 'off'
    endif
  end function ruleAt


  subroutine run_out()
    character(len=:), allocatable :: why, rule
    character(len=16) :: buf
    real(R8) :: dts(2), t
    integer  :: n, nSteps, every, last, s0, k, k0, s, ios
    n = iarg(2); nSteps = iarg(4); every = iarg(5); rule = trim(sarg(6)); last = iarg(7)
    s0 = iarg(8); k = iarg(9); k0 = k
    !> one step length, or two: dt at odd global steps, dt2 at even ones
    arg = sarg(3)
    read(arg, *, iostat=ios) dts
    if (ios /= 0) then
      read(arg, *) dts(1)
      dts(2) = dts(1)
    endif
    if (every < 1) error stop 'stepdrive: out: every must be 1 or more'
    call doSetup()
    if (nav >= 11 .and. trim(sarg(11)) /= '-') then
      call read_population(igloo, trim(sarg(11)), t, why)
      if (len(why) > 0) then
        write(*,'(a)') ' [FAIL] '//why
        error stop 1
      endif
    endif
    if (nav >= 12) call set_time(igloo, rarg(12))
    if (.not. time_accurate(igloo)) error stop 'stepdrive: input.ini sets no [IGLOO-Numerics] time-accurate = true'
    t = run_time(igloo)
    do s = 1, nSteps
      if (rule == 'reset') call igloo%reset_state()
      call stepLimit(s)
      call oneStep(n, dts(2 - mod(s0 + s, 2)))
      call stepDone(s)
      t = run_time(igloo)
      if (mod(s0 + s, every) /= 0 .or. (s == nSteps .and. last == 1)) cycle
      k = k + 1
      write(buf, '(a,i0)') '-', k
      call outputAt(ruleAt(rule, k == k0 + 1), trim(buf), s0 + s, t)
    enddo
    if (last > 0) call outputAt(ruleAt(rule, .false.), '', s0 + nSteps, t)
    call write_population(igloo, trim(sarg(10)), t)
  end subroutine run_out


  !> --fsize: before step s, the soft file-size limit of the last --fsize at or before s (none: as at the start; a
  !  limit below 0: the start's), so that only the files the step writes take it.
  subroutine stepLimit(s)
    integer, intent(in) :: s
    type(rlimitT) :: rl
    integer :: i, nthr
    if (.not. any(fsSteps <= s)) return
    if (.not. fsRead) then
      !> the OpenMP runtime set up before any limit (its files written whole)
      nthr = 1
      !$ nthr = omp_get_max_threads()
      if (nthr < 1) error stop 'stepdrive: --fsize: no OpenMP thread'
      if (c_getrlimit(RLIM_FSIZE, fsStart) /= 0) error stop 'stepdrive: --fsize: getrlimit failed'
      fsRead = .true.
    endif
    rl = fsStart
    do i = 1, size(fsSteps)
      if (fsSteps(i) <= s) rl%cur = merge(fsStart%cur, int(fsBytes(i), c_long), fsBytes(i) < 0_int64)
    enddo
    if (c_setrlimit(RLIM_FSIZE, rl) /= 0) error stop 'stepdrive: --fsize: setrlimit failed'
  end subroutine stepLimit


  !> After step s: the file-size limit of the start back (--fsize), the records' sizes (--sizes), the commands of
  !  --after-step s.
  subroutine stepDone(s)
    integer, intent(in) :: s
    if (fsRead) then
      if (c_setrlimit(RLIM_FSIZE, fsStart) /= 0) error stop 'stepdrive: --fsize: setrlimit failed'
    endif
    call recSizes(s)
    call afterStepCommands(s)
  end subroutine stepDone


  !> --sizes: RECSIZE <s> <file> <bytes> of each material's exit and release record after step s (-1: no file).
  subroutine recSizes(s)
    use IGLOO_variables, only: IGLOO_phase_prefix, partBin
    integer, intent(in) :: s
    character(len=10), parameter :: STEM(2) = [character(len=10) :: 'outloc-', 'injection-']
    character(len=:), allocatable :: f
    integer(int64) :: nb
    integer :: m, k
    logical :: there
    if (.not. sizesOn .or. mpi_rank_ /= 0) return
    do m = 1, size(igloo%material)
      do k = 1, 2
        f = trim(IGLOO_phase_prefix)//trim(STEM(k))//trim(igloo%material(m)%matName)//merge('.bin', '.dat', partBin)
        inquire(file='OUTPUT/'//f, exist=there)
        nb = -1_int64
        if (there) inquire(file='OUTPUT/'//f, size=nb)
        write(lg, '(a,i0,a,i0)') 'RECSIZE ', s, ' '//f//' ', nb
      enddo
    enddo
  end subroutine recSizes


  !> --after-step: rank 0 runs the commands of step s in their order (a failure stops every rank), then every rank
  !  waits for each.
  subroutine afterStepCommands(s)
    integer, intent(in) :: s
    integer :: i, es, cs
    do i = 1, size(afterSteps)
      if (afterSteps(i) /= s) cycle
      if (mpi_rank_ == 0) then
        es = -1; cs = -1
        call execute_command_line(trim(afterCmds(i)), exitstat=es, cmdstat=cs)
        if (cs /= 0 .or. es /= 0) call mpi_abort_all('stepdrive: --after-step: '//trim(afterCmds(i))//' failed')
        write(lg, '(a,i0,a)') 'AFTER ', s, ' '//trim(afterCmds(i))
      endif
      call mpi_barrier_env()
    enddo
  end subroutine afterStepCommands


  !> truncate <path> <n>: rec_truncate's status, no set-up.
  subroutine run_truncate()
    use IGLOO_records, only: rec_truncate
    integer(int64) :: n
    arg = sarg(3)
    read(arg, *) n
    write(lg, '(a,i0)') 'TRUNC ', rec_truncate(trim(sarg(2)), n)
  end subroutine run_truncate


  subroutine run_midout()
    character(len=:), allocatable :: why
    real(R8) :: off
    call doSetup()
    off = next_step(igloo, 1)
    call give_step(igloo, off, why)
    call Shared_Step_Begin(igloo, 1)
    write(lg, '(a)') 'BEGUN'
    if (trim(mode) /= 'midpop0') then
      call Shared_Step_Stage(igloo, 1)
      write(lg, '(a)') 'STAGE 1 taken'
    endif
    if (trim(mode) == 'midpop' .or. trim(mode) == 'midpop0') then
      flush(lg)
      call write_population(igloo, 'OUTPUT/midpop.bin', run_time(igloo))
      write(lg, '(a)') 'RETURNED write_population'
      return
    endif
    call igloo%writeout()
    write(lg, '(a)') 'RETURNED writeout'
  end subroutine run_midout


  subroutine run_midrates()
    character(len=:), allocatable :: why
    real(R8) :: dt, off, tau
    integer  :: n, k
    n = iarg(2); dt = rarg(3)
    call doSetup()
    off = next_step(igloo, n)
    tau = relaxation_time(igloo)
    write(*,'(a,2es24.16e3)') ' [stepdrive] before step 1: offer, relaxation time ', off, tau
    call give_step(igloo, dt, why)
    if (len(why) > 0) then
      write(*,'(a,es24.16e3,a,es24.16e3)') ' [FAIL] step refused: '//why//', dt ', dt, ', offer ', off
      error stop 1
    endif
    call Shared_Step_Begin(igloo, n)
    do k = 1, n
      call Shared_Step_Stage(igloo, k)
      if (k == 1) then
        off = next_step(igloo, n)
        tau = relaxation_time(igloo)
        write(*,'(a,2es24.16e3)') ' [stepdrive] inside step 1: offer, relaxation time ', off, tau
      endif
      if (k == n) call Shared_Step_Events(igloo)
    enddo
    call Shared_Step_End(igloo)
  end subroutine run_midrates

end program stepdrive
