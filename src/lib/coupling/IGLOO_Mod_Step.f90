!> One shared time step of a time-accurate IGLOO with a gas solver, stage by stage (ODE model 1: drag and heat).
!
!  The gas solver's step, for one coupling step: the gas at t^n handed (as for a sweep) -> next_step -> give_step ->
!  Shared_Step_Begin -> for k = 1 .. n: [the gas of stage state k-1 handed, k > 1] -> Shared_Step_Stage(k) ->
!  (k = n: Shared_Step_Events) -> the gas's own stage k -> Shared_Step_End. Every call is made outside parallel
!  regions and opens its own. After Shared_Step_Stage(k), igloo%source holds stage k's rates on geometry cells
!  [N, W; mass 0], read through gas_rate and exchange_rate (IGLOO_Mod_Exchange).
!  With [IGLOO-BC] parcels-per-cell > 0, next_step rates the inlet sites' releases and Shared_Step_Begin makes them.
!
!  Each parcel's conserved state U = (x, P = M v, E = M (h + |v|^2/2)) advances in the gas solver's Shu-Osher rows:
!  U_k = U_0 + c_k (U_(k-1) - U_0 + dt R(U_(k-1))), c = (1), (1, 1/2), (1, 1/4, 2/3).
module IGLOO_Mod_Step
  use, intrinsic :: iso_fortran_env, only: R8 => real64, I8 => int64
  use IGLOO_module, only: obj_IGLOO, agreeImportFlags
  implicit none
  private
  public :: time_accurate, set_time, run_time, next_step, give_step
  public :: Shared_Step_Begin, Shared_Step_Stage, Shared_Step_Events, Shared_Step_End
  public :: write_population, read_population, take_removed, relaxation_time, parcel_totals, drag_factor
  public :: injected_totals

  !> What the burn-out of a cell removed: mass [kg], momentum [kg m/s], energy [J] (zero: no parcel loses mass)
  type, public :: removed_t
    real(R8) :: mass = 0._R8
    real(R8) :: momentum(3) = 0._R8
    real(R8) :: energy = 0._R8
  end type removed_t

  !> The Shu-Osher rows, row n for n stages (MOSE's and ICE's)
  real(R8), parameter :: RKC(3,3) = reshape([1._R8, 0._R8,  0._R8,        &
                                             1._R8, 0.5_R8, 0._R8,        &
                                             1._R8, 0.25_R8, 2._R8/3._R8], [3,3], order=[2,1])
  !> The gas slots of a sample (rho, u(3), T, mu, gamma, R, k, the material's fraction)
  integer, parameter :: NG = 10
  !> The Reynolds number at which a parcel without slip takes its drag time
  real(R8), parameter :: RE_FLOOR = 1.e-6_R8
  !> Mirror rounds of a stage lookup or an end-of-step relocation
  integer, parameter :: MAX_ROUNDS = 3
  !> Connection and periodic passes of a stage lookup whose state lies past a k-plane
  integer, parameter :: MAX_PASSES = 4
  !> The drag factor's table: nodes Re_i = 10**(RE_LG0 + (i - 0.5)/RE_NPD), i = 1 .. RE_NN
  integer,  parameter :: RE_NPD = 200, RE_NN = 2800
  real(R8), parameter :: RE_LG0 = -6._R8
  !> At node i the largest 1 + dln(Cd Re)/dln Re of the drag law over the nodes up to i, at least 1 (first offer)
  real(R8), allocatable :: dragTab(:)
  !> The Mach-dependent laws' table: Re nodes 10**(-6 + i/MT_NPD), i = 0 .. MT_NR; Ma 0 (j = 0) and nodes
  !  10**(-4 + (j - 1)/MT_NPD), j = 1 .. MT_NM (Ma 1e-4 .. MA_TOP)
  integer,  parameter :: MT_NPD = 50, MT_NR = 700, MT_NM = 251
  !> The table's largest slip Mach number, the largest Tp/Tg of Henderson's tiers, the margin over the sampled maximum
  real(R8), parameter :: MA_TOP = 10._R8, TR_TOPS(3) = [20._R8, 100._R8, 1000._R8], MT_MARGIN = 1.005_R8
  !> At node (i, j) the largest 1 + dln(Cd Re)/dln w along the slip over the nodes up to (i, j) and the law's
  !  (gamma, Tp/Tg) samples, times the margin (built at the first offer that needs it)
  type :: machTable
    real(R8), allocatable :: v(:,:)
  end type machTable
  !> Tier t: Henderson's samples up to Tp/Tg TR_TOPS(t); the other laws take tier 1 at any Tp/Tg
  type(machTable) :: machTab(3)
  !> A notice when a Henderson parcel's Tp/Tg first takes tier 2 or 3
  logical :: trTold(2:3) = .false.
  !> The largest r1 per stage count: one step keeps the parcel enthalpy within 1 % of the slip kinetic energy
  real(R8), parameter :: R1CAP(3) = [0.1_R8, 0.4472135954999579_R8, 0.4631302700374247_R8]
  !> A notice per stage count when the cap first binds
  logical :: capTold(3) = .false.

  !> A record's state (obj_IGLOO recState): no record of the run at the path; the run's record; from a binary
  !  population file, to settle at the first step (settleRecords): cut to recLen, begun anew, appended to as it stands
  !  (a record the run does not write keeps it for its saves); the run's record with a step's failed write it could
  !  not cut off, its length unknown until the record is begun anew
  integer, parameter :: RS_NONE = 0, RS_RUN = 1, RS_CUT = 2, RS_ANEW = 3, RS_OLD = 4, RS_LOST = 5
  !> settleRecords' verdicts: not written by this run, as it stands, cut, begun anew over a file, begun (no file),
  !  appended to without a length; and its refusals: other columns, the other format's twin, shorter, a length off
  !  a row, other bytes, a file that cannot be read, one to cut that cannot be written
  integer, parameter :: V_SKIP = 0, V_ASIS = 1, V_CUT = 2, V_ANEW = 3, V_NEW = 4, V_OLD = 5, &
                        R_COLS = 21, R_TWIN = 22, R_SHORT = 23, R_ROW = 24, R_CHECK = 25, R_READ = 26, R_WRITE = 27, &
                        R_WIDE = 28
  !> The column names of the exit and the release records
  character(len=*), parameter :: EXIT_VARS = ' variables="X","Y","Z","T","|u<sub>p</sub>|","<greek>a</greek>","M",'// &
                                             '"Af","ID","time","bc","d<sub>p</sub>"'//achar(10)
  character(len=*), parameter :: INJ_VARS = ' variables="X","Y","Z","U","V","W","T","d<sub>p</sub>","m<sub>p</sub>",'// &
                                            '"M","N","ID","time"'//achar(10)

  !> Per geometry cell of a block (dual cell at gas order 2): the largest parcel rate and the sum of the gas-side rates
  type :: cellRates
    real(R8), allocatable :: mx(:,:,:,:), sm(:,:,:,:)
  end type cellRates

contains

  !> [IGLOO-Numerics] time-accurate.
  logical function time_accurate(igloo)
    use IGLOO_variables, only: timeAccurate
    type(obj_IGLOO), intent(in) :: igloo
    time_accurate = timeAccurate
  end function time_accurate


  !> The run's simulation time [s], given by the parent before the first step (after setup and read_population):
  !  the clock, and the time of every parcel a text population gave; a binary population's time must agree.
  subroutine set_time(igloo, time)
    use IGLOO_variables,      only: timeAccurate
    use IGLOO_Mod_MPI,        only: stop_text
    use IGLOO_Mod_Population, only: siteClocks
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    type(obj_IGLOO), intent(inout) :: igloo
    real(R8),        intent(in)    :: time
    character(len=160) :: msg
    integer :: m, g, ip

    if (.not. timeAccurate) error stop 'IGLOO: set_time: [IGLOO-Numerics] time-accurate is false'
    if (.not. (ieee_is_finite(time) .and. time >= 0._R8)) error stop 'IGLOO: set_time: the time must be finite and >= 0'
    if (igloo%taStep > 0) error stop 'IGLOO: set_time: a step has begun (the clock advances with the steps)'
    igloo%taTimeSet = .true.
    if (igloo%taClockFixed) then
      if (.not. sameTime(time, igloo%taClock)) then
        write(msg, '(A,ES24.16E3,A,ES24.16E3,A)') 'IGLOO: set_time: ', time, ' s is not the binary population''s time ', &
          igloo%taClock, ' s'
        call stop_text(trim(msg))
      endif
      return
    endif
    igloo%taClock = time
    call siteClocks(igloo%material, time)
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        associate(gr => igloo%material(m)%group(g))
        do ip = 1, gr%nactive
          if (gr%particle(ip)%time < 0._R8) cycle
          gr%particle(ip)%time = time; gr%particle(ip)%timeOld = time
        enddo
        end associate
      enddo
    enddo
  end subroutine set_time


  !> The run's clock [s]: set_time's time or the binary population's, advanced by every step that ended.
  real(R8) function run_time(igloo)
    type(obj_IGLOO), intent(in) :: igloo
    run_time = igloo%taClock
  end function run_time


  !> Two times equal to round-off (1e-12 relative).
  logical function sameTime(a, b)
    real(R8), intent(in) :: a, b
    sameTime = abs(a - b) <= 1.e-12_R8*max(abs(a), abs(b))
  end function sameTime


  !> The largest step [s] IGLOO takes with a gas solver of nStages stages, on the gas handed last: r1 / rate_c,
  !  smallest over the cells parcels load (gas order 2: the cells of their dual cells), rate_c the larger of the slip
  !  and the heat bound; huge(1._R8) when no parcel bounds it. Writes the offer record and, between steps, part%igas.
  !  Between steps a parcel is rated in its cell; inside a step at its stage state, in the cell (gas order 2: the dual
  !  cell) the next stage locates that state in (stageRates), which its rates load.
  !  With no step begun it also rates the releases due at the clock, after the live slots (offerReleases).
  real(R8) function next_step(igloo, nStages) result(dt)
    use IGLOO_variables,  only: timeAccurate, stepTol, nb, ord2, mesh2D
    use IGLOO_Mod_MPI,    only: region_fail_check, mpi_is_root, block_mode, owns_block, mpi_ordered_sum_r8_array, &
                                mpi_allreduce_max_r8_array, mpi_allreduce_min_r8_array
    type(obj_IGLOO), intent(inout) :: igloo
    integer,         intent(in)    :: nStages
    real(R8), allocatable :: rt(:,:)
    type(cellRates), allocatable :: cr(:)
    integer,  allocatable :: dl(:,:)
    real(R8) :: r1, rate, q(2), reMax, maMax, trMax, fd, w(3), d1(1)
    integer  :: m, g, ip, b, i, j, k, n(3)
    logical  :: fresh

    dt = huge(1._R8)
    if (.not. timeAccurate) return
    !> block mode: a stage state's cell may be another rank's
    if (block_mode() .and. igloo%taStage /= 0) error stop 'IGLOO: block mode: next_step inside a step'
    if (nStages < 1 .or. nStages > 3) error stop 'IGLOO: next_step: the gas solver''s stages must be 1, 2 or 3'
    r1 = min(1._R8, (real(factorial(nStages + 1), R8)*stepTol)**(1._R8/real(nStages + 1, R8)))
    if (r1 > R1CAP(nStages)) then
      r1 = R1CAP(nStages)
      if (mpi_is_root .and. .not. capTold(nStages)) write(*,'(A,ES10.3,A,I0,A,F6.4,A)') ' [IGLOO] step-tolerance ', &
        stepTol, ': the step bound of a ', nStages, '-stage step takes r1 = ', r1, &
        ' (one step keeps the parcel enthalpy within 1 % of the slip kinetic energy)'
      capTold(nStages) = .true.
    endif
    allocate(cr(nb))
    do b = 1, nb
      n = [igloo%geoblock(b)%Nx, igloo%geoblock(b)%Ny, igloo%geoblock(b)%Nz]
      !> at gas order 2 the sums are the dual cells'
      if (ord2) n = [n(1) + 1, n(2) + 1, merge(1, n(3) + 1, mesh2D)]
      allocate(cr(b)%mx(2, n(1), n(2), n(3)))
      allocate(cr(b)%sm(2, n(1), n(2), n(3)))
      cr(b)%mx = 0._R8; cr(b)%sm = 0._R8
    enddo
    !> no step in progress: the parcels are at the start of the step this offer is for
    fresh = igloo%taStage == 0
    !> the ghost ring from the interior, as each stage takes it: the face rule's gas velocity reads it
    if (ord2 .and. fresh) call igloo%fillGhostRing()
    reMax = -1._R8; maMax = 0._R8; trMax = 0._R8
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        associate(gr => igloo%material(m)%group(g), mat => igloo%material(m))
        if (gr%nactive == 0) cycle
        if (allocated(rt)) deallocate(rt)
        if (allocated(dl)) deallocate(dl)
        allocate(rt(7, gr%nactive))
        allocate(dl(4, gr%nactive))
        !$OMP PARALLEL DO SCHEDULE(STATIC)
        do ip = 1, gr%nactive
          rt(:, ip) = 0._R8
          dl(:, ip) = gr%particle(ip)%i
          if (gr%particle(ip)%time < 0._R8) cycle
          if (.not. fresh) then
            call stageRates(gr%particle(ip), igloo%geoblock, igloo%gasblock, mat%cpTab, rt(:, ip), dl(:, ip), mat%epsTab)
            cycle
          endif
          rt(:, ip) = parcelRates(gr%particle(ip), igloo%geoblock, igloo%gasblock, mat%cpTab, mat%epsTab)
          if (ord2) then
            dl(2:4, ip) = dualCellOf(igloo%gasblock(gr%particle(ip)%i(1)), gr%particle(ip)%i, gr%particle(ip)%taU(1:3), &
                                     gr%particle(ip)%taU(4:6))
            gr%particle(ip)%igas = dl(2:4, ip)
          endif
        enddo
        !$OMP END PARALLEL DO
        call region_fail_check()
        !> the cell sums in slot order (dual cells at gas order 2): the same offer at every thread count
        do ip = 1, gr%nactive
          if (gr%particle(ip)%time < 0._R8) cycle
          b = dl(1, ip); i = dl(2, ip); j = dl(3, ip); k = dl(4, ip)
          cr(b)%mx(1, i, j, k) = max(cr(b)%mx(1, i, j, k), rt(1, ip))
          cr(b)%mx(2, i, j, k) = max(cr(b)%mx(2, i, j, k), rt(3, ip))
          cr(b)%sm(1, i, j, k) = cr(b)%sm(1, i, j, k) + rt(2, ip)
          cr(b)%sm(2, i, j, k) = cr(b)%sm(2, i, j, k) + rt(4, ip)
          reMax = max(reMax, rt(5, ip))
          maMax = max(maMax, rt(6, ip))
          trMax = max(trMax, rt(7, ip))
        enddo
        end associate
      enddo
    enddo
    igloo%nCand = 0
    if (fresh .and. igloo%taStages == 0) call offerReleases(igloo, cr, reMax, maMax, trMax)
    !> block mode: each cell's parcels are on its block's rank; the sums over the ranks (a vertex class spans blocks)
    if (block_mode()) then
      do b = 1, nb
        call mpi_ordered_sum_r8_array(cr(b)%sm, size(cr(b)%sm))
        call mpi_allreduce_max_r8_array(cr(b)%mx, size(cr(b)%mx))
      enddo
      w = [reMax, maMax, trMax]
      call mpi_allreduce_max_r8_array(w, 3)
      reMax = w(1); maMax = w(2); trMax = w(3)
    endif
    if (ord2) call dualSums(igloo, cr)
    !> the slip channel's factor, the drag law's upper limit up to the parcels' largest Reynolds and slip Mach numbers
    fd = drag_factor(reMax, maMax, trMax)
    !> one loop nest per gas order: a branch on it inside the nest is miscompiled by ifx 2023.1 at -O3
    if (ord2) then
      do b = 1, nb
        if (.not. owns_block(b)) cycle
        do k = 1, igloo%geoblock(b)%Nz; do j = 1, igloo%geoblock(b)%Ny; do i = 1, igloo%geoblock(b)%Nx
          q = cellBound(igloo%gasblock(b), igloo%geoblock(b), cr(b), i, j, k)
          rate = max(fd*q(1), q(2))
          if (rate > tiny(1._R8)) dt = min(dt, r1/rate)
        enddo; enddo; enddo
      enddo
    else
      do b = 1, nb
        if (.not. owns_block(b)) cycle
        do k = 1, igloo%geoblock(b)%Nz; do j = 1, igloo%geoblock(b)%Ny; do i = 1, igloo%geoblock(b)%Nx
          rate = max(fd*(cr(b)%mx(1, i, j, k) + cr(b)%sm(1, i, j, k)), cr(b)%mx(2, i, j, k) + cr(b)%sm(2, i, j, k))
          if (rate > tiny(1._R8)) dt = min(dt, r1/rate)
        enddo; enddo; enddo
      enddo
    endif
    !> block mode: the offer of every rank, the same on each (hydra takes it as it is)
    if (block_mode()) then
      d1 = dt
      call mpi_allreduce_min_r8_array(d1, 1)
      dt = d1(1)
    endif
    igloo%offerDt     = dt
    igloo%offerStep   = igloo%taStep + 1
    igloo%offerStages = nStages
    igloo%candStep    = igloo%taStep + 1
  end function next_step


  !> The releases due at the clock, after the live slots in site order: rated in their cells, kept in the offer record.
  subroutine offerReleases(igloo, cr, reMax, maMax, trMax)
    use IGLOO_variables,  only: ord2, perCell
    use IGLOO_particles,  only: obj_particle
    use IGLOO_Mod_Inject, only: siteCandidates
    use IGLOO_Mod_MPI,    only: region_fail_check
    type(obj_IGLOO), intent(inout) :: igloo
    type(cellRates), intent(inout) :: cr(:)
    real(R8),        intent(inout) :: reMax, maMax, trMax
    type(obj_particle), allocatable :: cand(:)
    integer,  allocatable :: at(:)
    real(R8) :: rt(7)
    integer  :: m, g, c, n, dl(4)

    if (perCell <= 0) return
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        call siteCandidates(igloo%material(m)%group(g), igloo%material(m), igloo%geoblock, igloo%gasblock, &
                            igloo%taClock, cand, at, n)
        do c = 1, n
          rt = parcelRates(cand(c), igloo%geoblock, igloo%gasblock, igloo%material(m)%cpTab, igloo%material(m)%epsTab)
          dl = cand(c)%i
          if (ord2) then
            dl(2:4) = dualCellOf(igloo%gasblock(dl(1)), cand(c)%i, cand(c)%taU(1:3), cand(c)%taU(4:6))
            cand(c)%igas = dl(2:4)
          endif
          cr(dl(1))%mx(1, dl(2), dl(3), dl(4)) = max(cr(dl(1))%mx(1, dl(2), dl(3), dl(4)), rt(1))
          cr(dl(1))%mx(2, dl(2), dl(3), dl(4)) = max(cr(dl(1))%mx(2, dl(2), dl(3), dl(4)), rt(3))
          cr(dl(1))%sm(1, dl(2), dl(3), dl(4)) = cr(dl(1))%sm(1, dl(2), dl(3), dl(4)) + rt(2)
          cr(dl(1))%sm(2, dl(2), dl(3), dl(4)) = cr(dl(1))%sm(2, dl(2), dl(3), dl(4)) + rt(4)
          reMax = max(reMax, rt(5))
          maMax = max(maMax, rt(6))
          trMax = max(trMax, rt(7))
          call pushCandidate(igloo, cand(c), m, g, at(c))
        enddo
      enddo
    enddo
    call region_fail_check()
  end subroutine offerReleases


  !> Parcel p of site s of group g of material m appended to the offer record.
  subroutine pushCandidate(igloo, p, m, g, s)
    use IGLOO_particles, only: obj_particle
    type(obj_IGLOO),    intent(inout) :: igloo
    type(obj_particle), intent(in)    :: p
    integer,            intent(in)    :: m, g, s
    type(obj_particle), allocatable :: tmp(:)
    integer, allocatable :: ta(:,:)
    integer :: n

    if (.not. allocated(igloo%offerCand)) allocate(igloo%offerCand(16), igloo%offerAt(3, 16))
    if (igloo%nCand == size(igloo%offerCand)) then
      n = 2*size(igloo%offerCand)
      allocate(tmp(n), ta(3, n))
      tmp(1:igloo%nCand) = igloo%offerCand(1:igloo%nCand)
      ta(:, 1:igloo%nCand) = igloo%offerAt(:, 1:igloo%nCand)
      call move_alloc(tmp, igloo%offerCand)
      call move_alloc(ta, igloo%offerAt)
    endif
    igloo%nCand = igloo%nCand + 1
    igloo%offerCand(igloo%nCand) = p
    igloo%offerAt(:, igloo%nCand) = [m, g, s]
  end subroutine pushCandidate


  !> Take dt for the next step, or say why not (why = '' when taken).
  subroutine give_step(igloo, dt, why)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use IGLOO_variables, only: timeAccurate
    type(obj_IGLOO), intent(inout) :: igloo
    real(R8),        intent(in)    :: dt
    character(len=:), allocatable, intent(out) :: why

    if (.not. timeAccurate) then
      why = 'IGLOO is not time-accurate'
    elseif (.not. (ieee_is_finite(dt) .and. dt > 0._R8)) then
      why = 'the step is not a positive finite number'
    elseif (igloo%offerStep /= igloo%taStep + 1) then
      why = 'next_step has not given the step IGLOO can take'
    elseif (dt - igloo%offerDt > 1.e-12_R8*igloo%offerDt) then
      why = 'the step is longer than IGLOO can take (next_step)'
    else
      why = ''
      igloo%givenDt   = dt
      igloo%givenStep = igloo%taStep + 1
    endif
  end subroutine give_step


  !> Start the step give_step accepted: its index, stages, the offer's releases, each parcel's U_0 and step-start state.
  subroutine Shared_Step_Begin(igloo, nStages)
    use IGLOO_variables, only: timeAccurate, absColumns, sourceSwitch, eulerSwitch
    use IGLOO_Mod_MPI,   only: stop_text, block_mode, mpi_allreduce_max_r8_array, mpi_abort_all
    type(obj_IGLOO), intent(inout) :: igloo
    integer,         intent(in)    :: nStages
    integer :: m, g, ip
    real(R8) :: w(2)
    character(len=120) :: msg

    if (.not. timeAccurate) error stop 'IGLOO: Shared_Step_Begin: [IGLOO-Numerics] time-accurate is false'
    if (igloo%givenStep /= igloo%taStep + 1) &
      error stop 'IGLOO: Shared_Step_Begin: give_step has not accepted a step for this step (next_step, give_step first)'
    if (nStages < 1 .or. nStages > 3) error stop 'IGLOO: Shared_Step_Begin: the stages must be 1, 2 or 3'
    if (nStages /= igloo%offerStages) then
      write(msg, '(A,I0,A,I0)') 'IGLOO: Shared_Step_Begin: the step was offered for ', igloo%offerStages, &
        ' stages (next_step), begun with ', nStages
      call stop_text(trim(msg))
    endif
    if (igloo%taStage /= 0) error stop 'IGLOO: Shared_Step_Begin: the previous step has not ended (Shared_Step_End)'
    call agreeImportFlags()
    if (absColumns) error stop 'IGLOO: a time-accurate run takes no absorption or removal'
    !> block mode: one step on every rank (a handed parcel takes the receiver's)
    if (block_mode()) then
      w = [igloo%givenDt, -igloo%givenDt]
      call mpi_allreduce_max_r8_array(w, 2)
      if (.not. (w(1) == -w(2))) then
        write(msg, '(A,ES24.16E3,A,ES24.16E3)') 'IGLOO: Shared_Step_Begin: the ranks gave different steps, from ', &
          -w(2), ' to ', w(1)
        call mpi_abort_all(trim(msg))
      endif
    endif
    igloo%taStep   = igloo%taStep + 1
    igloo%taDt     = igloo%givenDt
    igloo%taStages = nStages
    igloo%taEvents = .false.
    sourceSwitch = .true.
    eulerSwitch  = .false.
    if (igloo%taStep == 1) call startRecords(igloo)
    call commitReleases(igloo)
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        associate(gr => igloo%material(m)%group(g))
        !> no associate on a parcel inside the region: ifx loses its writes there
        !$OMP PARALLEL DO SCHEDULE(STATIC)
        do ip = 1, gr%nactive
          if (gr%particle(ip)%time < 0._R8) cycle
          gr%particle(ip)%taU0 = gr%particle(ip)%taU
          gr%particle(ip)%oldstate(1:6) = gr%particle(ip)%stateVar(1:6)
          gr%particle(ip)%timeOld = gr%particle(ip)%time
          gr%particle(ip)%iold = gr%particle(ip)%i
        enddo
        !$OMP END PARALLEL DO
        end associate
      enddo
    enddo
  end subroutine Shared_Step_Begin


  !> The offer's releases of this step into free slots, site order (serial); then every site's pending mass grows by
  !  its rate dt. Block mode: the owner of a site's block alone places its parcel and grows its pending mass (the face
  !  records are that rank's); every owner's site columns (released, M, M v, M e, pending) then go to every rank,
  !  copied and never summed, and each rank books them in (material, group, site) order: the sites, lastID and the
  !  released totals the same on every rank and, at a fixed step, those of one rank bit for bit.
  subroutine commitReleases(igloo)
    use IGLOO_variables,      only: perCell, injOn
    use IGLOO_Mod_Population, only: takeSlot
    use IGLOO_Mod_Inject,     only: siteRate
    use IGLOO_Mod_MPI,        only: block_mode, owns_block, block_owner_of, mpi_rank_, mpi_size_, mpi_abort_all, &
                                    mpi_allgatherv_r8
    type(obj_IGLOO), intent(inout) :: igloo
    !> per site in (material, group, site) order: released (1) or not, M, M v (3), M e, the pending mass after the step
    real(R8), allocatable :: col(:,:), mine(:), all(:)
    integer,  allocatable :: off(:,:), own(:), nRel(:), cnt(:)
    integer     :: c, m, g, s, ip, k(4), j, n, r
    integer(I8) :: id

    if (perCell <= 0) return
    if (igloo%candStep /= igloo%taStep) igloo%nCand = 0
    !> the flat index of site s of group g of material m: off(m, g) + s; own: the rank of its block
    allocate(off(size(igloo%material), max(1, maxval(igloo%material(:)%ngroups))))
    n = 0
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        off(m, g) = n
        if (allocated(igloo%material(m)%group(g)%site)) n = n + size(igloo%material(m)%group(g)%site)
      enddo
    enddo
    allocate(col(7, n), own(n))
    col = 0._R8
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        if (.not. allocated(igloo%material(m)%group(g)%site)) cycle
        do s = 1, size(igloo%material(m)%group(g)%site)
          own(off(m, g) + s) = block_owner_of(igloo%material(m)%group(g)%site(s)%key(1))
        enddo
      enddo
    enddo
    do c = 1, igloo%nCand
      m = igloo%offerAt(1, c); g = igloo%offerAt(2, c); s = igloo%offerAt(3, c)
      if (igloo%offerCand(c)%ID /= igloo%material(m)%group(g)%idBase + int(s, I8) + &
          int(size(igloo%material(m)%group(g)%site), I8)*int(igloo%material(m)%group(g)%site(s)%nReleased, I8)) then
        if (block_mode()) call mpi_abort_all('IGLOO: [BUG] Shared_Step_Begin: a release ID off the cell rule')
        error stop 'IGLOO: [BUG] Shared_Step_Begin: a release ID off the cell rule'
      endif
      call takeSlot(igloo%material(m)%group(g), ip)
      igloo%material(m)%group(g)%particle(ip) = igloo%offerCand(c)
      igloo%material(m)%group(g)%nparticles = igloo%material(m)%group(g)%nparticles + 1
      j = off(m, g) + s
      col(1, j) = 1._R8
      col(2, j) = igloo%offerCand(c)%mdot
      col(3:5, j) = igloo%offerCand(c)%taU(4:6)
      col(6, j) = igloo%offerCand(c)%taU(7)
    enddo
    !> a released site starts from nothing pending; every site of this rank's blocks then grows by its rate dt
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        if (.not. allocated(igloo%material(m)%group(g)%site)) cycle
        do s = 1, size(igloo%material(m)%group(g)%site)
          k = igloo%material(m)%group(g)%site(s)%key
          if (.not. owns_block(k(1))) cycle
          j = off(m, g) + s
          if (col(1, j) > 0.5_R8) igloo%material(m)%group(g)%site(s)%pending = 0._R8
          col(7, j) = igloo%material(m)%group(g)%site(s)%pending + &
            siteRate(igloo%geoblock(k(1))%face(k(2))%cell(k(3), k(4)), igloo%material(m)%group(g)%famID)*igloo%taDt
        enddo
      enddo
    enddo
    !> block mode: every owner's columns to every rank, in rank order and each rank's site order
    if (block_mode()) then
      allocate(mine(7*count(own == mpi_rank_)))
      r = 0
      do j = 1, n
        if (own(j) /= mpi_rank_) cycle
        mine(r+1:r+7) = col(:, j)
        r = r + 7
      enddo
      call mpi_allgatherv_r8(mine, r, all, cnt)
      r = 0
      do c = 0, mpi_size_ - 1
        if (cnt(c) /= 7*count(own == c)) call mpi_abort_all('IGLOO: [BUG] Shared_Step_Begin: a rank''s site columns')
        do j = 1, n
          if (own(j) /= c) cycle
          col(:, j) = all(r+1:r+7)
          r = r + 7
        enddo
      enddo
    endif
    !> the books, in (material, group, site) order on every rank: the order one rank adds its candidates in
    allocate(nRel(size(igloo%material)))
    nRel = 0
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        if (.not. allocated(igloo%material(m)%group(g)%site)) cycle
        do s = 1, size(igloo%material(m)%group(g)%site)
          j = off(m, g) + s
          if (col(1, j) > 0.5_R8) then
            id = igloo%material(m)%group(g)%idBase + int(s, I8) + &
                 int(size(igloo%material(m)%group(g)%site), I8)*int(igloo%material(m)%group(g)%site(s)%nReleased, I8)
            igloo%material(m)%group(g)%lastID = max(igloo%material(m)%group(g)%lastID, id)
            igloo%material(m)%group(g)%site(s)%tLast     = igloo%taClock
            igloo%material(m)%group(g)%site(s)%nReleased = igloo%material(m)%group(g)%site(s)%nReleased + 1
            igloo%material(m)%relMass = igloo%material(m)%relMass + col(2, j)
            igloo%material(m)%relMom  = igloo%material(m)%relMom + col(3:5, j)
            igloo%material(m)%relEn   = igloo%material(m)%relEn + col(6, j)
            nRel(m) = nRel(m) + 1
          endif
          igloo%material(m)%group(g)%site(s)%pending = col(7, j)
        enddo
      enddo
    enddo
    if (injOn) call writeReleases(igloo, nRel)
    igloo%nCand = 0
    igloo%candStep = -1
  end subroutine commitReleases


  !> The step's rows of the release record, injection-<material>.dat|.bin, in site order; opened at a run's first step.
  !  nRel(m): material m's releases of the step over every rank (block mode: each rank writes its shard, the root
  !  merges them by (group, site), the one-rank order).
  subroutine writeReleases(igloo, nRel)
    use IGLOO_records, only: rec_setup, recList, rec_push, rec_emit, ps_begin, ps_end, STR_INJ, L_INJ_T
    type(obj_IGLOO), intent(inout) :: igloo
    integer,         intent(in)    :: nRel(:)
    character(len=:), allocatable :: fname
    logical :: newFile
    integer(I8) :: held
    type(recList)   :: rows
    logical, allocatable :: skip(:)
    integer :: m, g, c, k, n

    call rec_setup()
    do m = 1, size(igloo%material)
      if (.not. hasSites(igloo, m)) cycle
      !> the material's releases over every rank: each rank opens (and closes, collectively) the same files
      if (nRel(m) == 0 .and. igloo%taStep /= 1) cycle
      call openStepRecord(igloo, m, STR_INJ, fname, newFile, held)
      do g = 1, igloo%material(m)%ngroups
        n = 0
        do c = 1, igloo%nCand
          if (igloo%offerAt(1, c) == m .and. igloo%offerAt(2, c) == g) n = n + 1
        enddo
        if (n == 0) cycle
        allocate(skip(n))
        skip = .false.
        call ps_begin(1, n, skip, g)
        k = 0
        do c = 1, igloo%nCand
          if (igloo%offerAt(1, c) /= m .or. igloo%offerAt(2, c) /= g) cycle
          k = k + 1
          call rec_push(rows, [igloo%offerCand(c)%stateVar(1:6), igloo%offerCand(c)%tp, igloo%offerCand(c)%d, &
                               igloo%offerCand(c)%m, igloo%offerCand(c)%mdot, igloo%offerCand(c)%npdot, &
                               transfer(igloo%offerCand(c)%ID, 0._R8), igloo%offerCand(c)%time], L_INJ_T)
          !> the shard index's key is the site: a group's rows of a step go in site order, their IDs need not
          call rec_emit(rows, STR_INJ, k, int(igloo%offerAt(3, c), I8))
        enddo
        call ps_end()
        deallocate(skip)
      enddo
      call closeStepRecord(igloo, m, STR_INJ, fname, newFile, held)
    enddo
  end subroutine writeReleases


  !> Opens stream's file of material m for a step's rows: a record this run must begin (a new run's, one settled to
  !  begin anew, or one it finds no file of) replaces it with the header lines, else the rows are appended (a run
  !  continued from a binary population file settled each record at its first step, settleRecords). A record of the
  !  steps, written in place: a file that cannot be opened or written is a warning at ps_close, and the step's rows are
  !  dropped whole (closeStepRecord): a file the step appended to is cut back to the bytes it held at the open, one the
  !  step began is removed (a link, pipe or device kept, a link's target emptied; a file whose removal is refused
  !  emptied), one it could not open is left as it was (block mode: the same at the root's merge). The record stays to
  !  begin (igloo%recBegin) while the step that was to begin it failed; the next step that writes it begins it again,
  !  never appending to the previous run's file. held: the bytes fname held at the open of a file appended to (-1
  !  unknown), 0 for one begun, -2 when no byte of the step reaches fname here (the open failed; block mode: the root's
  !  merge writes it).
  subroutine openStepRecord(igloo, m, stream, fname, newFile, held)
    use IGLOO_variables, only: partBin
    use IGLOO_Mod_MPI,   only: block_mode, mpi_rank_, mpi_bcast_i4
    use IGLOO_records,   only: ps_open, ps_head, ps_layout, ps_text, rec_id_layout
    use IGLOO_IO,        only: shard_name
    type(obj_IGLOO),  intent(inout) :: igloo
    integer,          intent(in) :: m, stream
    !> the file of the step's rows (block mode: the root's merge target), and whether this step begins it
    character(len=:), allocatable, intent(out) :: fname
    logical,                       intent(out) :: newFile
    integer(I8),                   intent(out) :: held
    character(len=:), allocatable :: stem, zoneWord, recWord, vars, zone, shard
    character, parameter :: LF = achar(10)
    integer :: u, ios, lay, fl(1)
    logical :: there

    !> a time-accurate run's IDs grow with every release: its ID columns are 20 characters wide
    call rec_id_layout(.true.)
    call recordDef(stream, stem, zoneWord, recWord, vars, lay)
    fname = recPath(igloo, m, stream, partBin)
    zone = 'Zone T="Mat '//trim(igloo%material(m)%matName)//' '//zoneWord//'"'
    !> whether fname exists: in block mode the root's answer, broadcast (another node's file-system cache may lag)
    fl = 0
    if (.not. block_mode() .or. mpi_rank_ == 0) then
      inquire(file=fname, exist=there)
      if (there) fl(1) = 1
    endif
    if (block_mode()) call mpi_bcast_i4(fl, 1)
    there = fl(1) == 1
    newFile = igloo%recBegin(stream, m) .or. .not. there
    !> a length lost by a failed cut-back stays unknown until the record is begun anew
    if (newFile .or. igloo%recState(stream, m) /= RS_LOST) igloo%recState(stream, m) = RS_RUN
    u = 0
    held = 0_I8
    shard = fname
    if (block_mode()) then
      !> block mode: this rank's shard, a new one each step (the root merges the shards into fname, mergeStepShards)
      shard = shard_name(fname(1:len(fname)-4), mpi_rank_, fname(len(fname)-3:))
      open(newunit=u, file=shard, access='stream', form='unformatted', status='replace', iostat=ios)
    elseif (newFile) then
      open(newunit=u, file=fname, access='stream', form='unformatted', status='replace', iostat=ios)
    else
      !> the size of the closed file by its name, as settleRecords takes it
      inquire(file=fname, size=held)
      !> for writing only: a file it cannot write fails the open under every compiler (nothing to cut back)
      open(newunit=u, file=fname, access='stream', form='unformatted', status='old', position='append', &
           action='write', iostat=ios)
    endif
    if (block_mode() .or. ios /= 0) held = -2_I8
    call ps_open(stream, u, shard, ios)
    if (newFile) then
      call ps_head(stream, vars, igloo%material(m)%matName, igloo%material(m)%ngroups, lay, zone)
      call ps_text(stream, zone//LF, 0, 0)
    elseif (partBin) then
      call ps_layout(stream, lay)
    endif
  end subroutine openStepRecord


  !> The records at a run's first step (Shared_Step_Begin, before it writes anything): a new run begins each; a run
  !  continued from a binary population file settles them (settleRecords).
  subroutine startRecords(igloo)
    use IGLOO_records, only: STR_EXIT, STR_INJ
    type(obj_IGLOO), intent(inout) :: igloo
    if (allocated(igloo%recBegin)) then
      if (size(igloo%recBegin, 2) /= size(igloo%material)) deallocate(igloo%recBegin)
    endif
    if (.not. allocated(igloo%recBegin)) allocate(igloo%recBegin(max(STR_EXIT, STR_INJ), size(igloo%material)))
    igloo%recBegin = .not. igloo%taContinued
    call recStates(igloo)
    if (igloo%taContinued) call settleRecords(igloo)
  end subroutine startRecords


  !> A continued run's records, every one this run writes, before its first step writes anything, materials in order,
  !  the exit record before the release record. First each record's verdict against what the population file read
  !  recorded (recState, recLen, recSum): as it stands when it has that length and check; cut when longer, the length
  !  ends a row and the check matches; begun anew when the save held no record of the run (a file there replaced, a
  !  notice); appended to as it stands, with a warning, when the file recorded no length; refused for other columns,
  !  the run's records in the other particle format, a file shorter than the length, a length off a row, other
  !  bytes, a file it cannot read, or one to cut it cannot open for writing. A refusal stops the run with every file
  !  as it was; else the cuts are made, in place: a truncate that fails stops the run (that record as it was), a sync
  !  that fails after it warns. A record the run does not write keeps the state read. Block mode: the root reads,
  !  checks and cuts; every rank takes its verdicts and stops alike.
  subroutine settleRecords(igloo)
    use IGLOO_variables, only: partBin, atomic_output
    use IGLOO_Mod_MPI,   only: stop_text, block_mode, mpi_rank_, mpi_bcast_i4, mpi_bcast_r8_array
    use IGLOO_records,   only: ps_head_fits, ps_head_bin, ps_head_put, STR_EXIT, STR_INJ, rec_row_end, rec_tail_sum, &
                               rec_cut, rec_setup, rec_id_layout
    type(obj_IGLOO), intent(inout) :: igloo
    integer, parameter :: STR(2) = [STR_EXIT, STR_INJ]
    character, parameter :: LF = achar(10)
    character(len=:), allocatable :: fname, twin, zone, binHead, oldHead, txtHead, stem, zoneWord, recWord, vars, why
    !> per (record, material): the verdict, the root's file size for a refusal's text (int64 bits), a header to widen
    integer, allocatable :: vd(:,:), wide(:,:), fs(:,:)
    real(R8), allocatable :: sz(:,:)
    integer :: m, k, lay, nm, st(3), ios, u, synced
    integer(I8) :: fsize, chk, nrow, nbyte
    logical :: there, twinOn, ok

    !> the records' layouts, as at their opening
    call rec_setup()
    call rec_id_layout(.true.)
    nm = size(igloo%material)
    allocate(vd(2, nm), wide(2, nm), sz(2, nm), fs(2, nm))
    vd = V_SKIP; wide = 0; sz = 0._R8; fs = 0
    if (.not. block_mode() .or. mpi_rank_ == 0) then
      do m = 1, nm
        do k = 1, 2
          if (.not. recWritten(igloo, m, STR(k))) cycle
          call recordDef(STR(k), stem, zoneWord, recWord, vars, lay)
          fname = recPath(igloo, m, STR(k), partBin)
          twin  = recPath(igloo, m, STR(k), .not. partBin)
          zone = 'Zone T="Mat '//trim(igloo%material(m)%matName)//' '//zoneWord//'"'
          binHead = ps_head_bin(STR(k), vars, igloo%material(m)%matName, igloo%material(m)%ngroups, lay, zone)
          oldHead = ps_head_bin(STR(k), vars, igloo%material(m)%matName, igloo%material(m)%ngroups, lay, zone, &
                                narrow=.true.)
          txtHead = vars//zone//LF
          inquire(file=fname, exist=there)
          inquire(file=twin, exist=twinOn)
          if (twinOn) then
            if (partBin) then
              twinOn = ps_head_fits(twin, txtHead)
            else
              twinOn = ps_head_fits(twin, binHead) .or. ps_head_fits(twin, oldHead)
            endif
          endif
          if (twinOn) then
            vd(k, m) = R_TWIN
            cycle
          endif
          if (igloo%recState(STR(k), m) == RS_ANEW) then
            vd(k, m) = merge(V_ANEW, V_NEW, there)
            cycle
          endif
          if (.not. there) then
            vd(k, m) = V_NEW
            cycle
          endif
          !> a file it cannot read is refused as such, not as other columns
          open(newunit=u, file=fname, status='old', access='stream', form='unformatted', action='read', iostat=ios)
          if (ios /= 0) then
            vd(k, m) = R_READ
            fs(k, m) = ios
            cycle
          endif
          close(u)
          if (partBin) then
            if (ps_head_fits(fname, binHead)) then
              ok = .true.
            elseif (ps_head_fits(fname, oldHead)) then
              ok = .true.
              wide(k, m) = 1
            else
              ok = .false.
            endif
          else
            ok = ps_head_fits(fname, txtHead)
          endif
          if (.not. ok) then
            vd(k, m) = R_COLS
            cycle
          endif
          if (igloo%recState(STR(k), m) /= RS_CUT) then
            vd(k, m) = V_OLD
            cycle
          endif
          inquire(file=fname, size=fsize)
          sz(k, m) = transfer(fsize, 0._R8)
          if (partBin) then
            ok = rec_row_end(fname, igloo%recLen(STR(k), m), binHead, .true.)
          else
            ok = rec_row_end(fname, igloo%recLen(STR(k), m), txtHead, .false.)
          endif
          if (fsize < igloo%recLen(STR(k), m)) then
            vd(k, m) = R_SHORT
          elseif (.not. ok) then
            vd(k, m) = R_ROW
          else
            call rec_tail_sum(fname, igloo%recLen(STR(k), m), chk, ios)
            if (ios /= 0 .or. chk /= igloo%recSum(STR(k), m)) then
              vd(k, m) = R_CHECK
            elseif (fsize > igloo%recLen(STR(k), m)) then
              vd(k, m) = V_CUT
            else
              vd(k, m) = V_ASIS
            endif
          endif
        enddo
      enddo
      !> a record the changes write into (a cut, a header widened) must take them: opened for writing, nothing written
      do m = 1, nm
        do k = 1, 2
          if (vd(k, m) /= V_CUT .and. (wide(k, m) == 0 .or. vd(k, m) >= R_COLS)) cycle
          fname = recPath(igloo, m, STR(k), partBin)
          open(newunit=u, file=fname, status='old', access='stream', form='unformatted', action='write', &
               iostat=ios)
          if (ios /= 0) then
            fs(k, m) = ios
            vd(k, m) = merge(R_WRITE, R_WIDE, vd(k, m) == V_CUT)
          else
            close(u)
          endif
        enddo
      enddo
    endif
    if (block_mode()) then
      call mpi_bcast_i4(vd, 2*nm)
      call mpi_bcast_i4(fs, 2*nm)
      call mpi_bcast_r8_array(sz, 2*nm, 0)
    endif
    !> a refusal before any change: the first in order, the same text on every rank
    do m = 1, nm
      do k = 1, 2
        if (vd(k, m) < R_COLS) cycle
        call recordDef(STR(k), stem, zoneWord, recWord, vars, lay)
        fname = recPath(igloo, m, STR(k), partBin)
        twin  = recPath(igloo, m, STR(k), .not. partBin)
        why = ': the record and the population file do not belong together (move '//fname//' aside under a name not '// &
              'yet used: the continued run then begins it anew)'
        select case (vd(k, m))
        case (R_TWIN)
          why = 'IGLOO: '//twin//' holds '//recWord//' records of this run in the other particle-format: a continued '// &
                'run appends to '//fname//' (continue in that format, or move '//twin//' aside)'
        case (R_COLS)
          why = 'IGLOO: '//fname//' holds no '//recWord//' records of this run''s columns: a continued run appends to it'
        case (R_SHORT)
          why = 'IGLOO: '//fname//' holds '//i8text(transfer(sz(k, m), 0_I8))//' bytes, fewer than the '// &
                i8text(igloo%recLen(STR(k), m))//' the population file recorded at the save (rows that never reached '// &
                'the disk, or another run''s file)'//why
        case (R_ROW)
          why = 'IGLOO: '//fname//': the length the population file recorded at the save, '// &
                i8text(igloo%recLen(STR(k), m))//' bytes, does not end a row of it'//why
        case (R_READ)
          why = 'IGLOO: '//fname//' cannot be read (status '//i8text(int(fs(k, m), I8))//'): a continued run checks '// &
                'it against the population file (make it readable, or move it aside under a name not yet used: the '// &
                'continued run then begins it anew)'
        case (R_WRITE)
          why = 'IGLOO: '//fname//' cannot be written (status '//i8text(int(fs(k, m), I8))//'): it is to be cut to '// &
                'the '//i8text(igloo%recLen(STR(k), m))//' bytes the population file recorded at the save (make it '// &
                'writable, or move it aside under a name not yet used: the continued run then begins it anew)'
        case (R_WIDE)
          why = 'IGLOO: '//fname//' cannot be written (status '//i8text(int(fs(k, m), I8))//'): its header is to '// &
                'take this run''s ID width, I20 (make it writable, or move it aside under a name not yet used: the '// &
                'continued run then begins it anew)'
        case default
          why = 'IGLOO: '//fname//': its first '//i8text(igloo%recLen(STR(k), m))//' bytes are not those the '// &
                'population file checked at the save'//why
        end select
        call stop_text(why)
      enddo
    enddo
    !> the changes, by the rank that writes the files: the cuts, the notices and warnings, a header widened
    st = 0
    if (.not. block_mode() .or. mpi_rank_ == 0) then
      outer: do m = 1, nm
        do k = 1, 2
          if (vd(k, m) == V_SKIP) cycle
          fname = recPath(igloo, m, STR(k), partBin)
          select case (vd(k, m))
          case (V_CUT)
            call recordDef(STR(k), stem, zoneWord, recWord, vars, lay)
            zone = 'Zone T="Mat '//trim(igloo%material(m)%matName)//' '//zoneWord//'"'
            binHead = ps_head_bin(STR(k), vars, igloo%material(m)%matName, igloo%material(m)%ngroups, lay, zone)
            call rec_cut(fname, igloo%recLen(STR(k), m), trim(atomic_output) == 'true', &
                         merge(transfer(binHead(25:32), 0_I8), 0_I8, partBin), nrow, nbyte, ios, synced)
            if (ios /= 0) then
              st = [ios, k, m]
              exit outer
            endif
            write(*,'(A,I0,A,I0,A)') ' [IGLOO] '//fname//': ', nrow, ' rows after the restart state dropped (', &
              nbyte, ' bytes)'
            !> as an output whose sync fails at its commit: a warning, the run goes on
            if (synced /= 0) write(*,'(A,I0,A)') ' [WARNING] '//fname//' was cut to the '// &
              i8text(igloo%recLen(STR(k), m))//' bytes the population file recorded at the save, but could not be '// &
              'forced to the disk (status ', synced, ')'
          case (V_ANEW)
            write(*,'(A)') ' [IGLOO] '//fname//': the population file records no row of it at the save: begun anew, '// &
              'the file there replaced'
          case (V_OLD)
            write(*,'(A)') ' [WARNING] '//fname//': the population file read records no length of it: appended to '// &
              'as it stands, so its rows after the restart state, if any, stay in it twice (a population file '// &
              'written by this IGLOO is cut exactly)'
          end select
          !> a binary file begun at the 8-character ID column takes the wide descriptor once its checks have passed
          if (wide(k, m) == 1) then
            call recordDef(STR(k), stem, zoneWord, recWord, vars, lay)
            zone = 'Zone T="Mat '//trim(igloo%material(m)%matName)//' '//zoneWord//'"'
            call ps_head_put(fname, ps_head_bin(STR(k), vars, igloo%material(m)%matName, igloo%material(m)%ngroups, &
                                                lay, zone))
          endif
        enddo
      enddo outer
    endif
    if (block_mode()) call mpi_bcast_i4(st, 3)
    if (st(1) /= 0) then
      fname = recPath(igloo, st(3), STR(st(2)), partBin)
      call stop_text('IGLOO: '//fname//' could not be cut to the '//i8text(igloo%recLen(STR(st(2)), st(3)))// &
                     ' bytes the population file recorded at the save (status '//i8text(int(st(1), I8))// &
                     '): the record is as it was')
    endif
    do m = 1, nm
      do k = 1, 2
        igloo%recBegin(STR(k), m) = vd(k, m) == V_ANEW .or. vd(k, m) == V_NEW
        !> a record this run does not write keeps the state read, for every later save (recordsAtSave)
        if (vd(k, m) /= V_SKIP) igloo%recState(STR(k), m) = RS_RUN
      enddo
    enddo
  end subroutine settleRecords


  !> A record of the steps: its file stem, zone word, row word, column names and layout.
  subroutine recordDef(stream, stem, zoneWord, recWord, vars, lay)
    use IGLOO_records, only: STR_EXIT, L_EXIT_T, L_INJ_T
    integer, intent(in) :: stream
    character(len=:), allocatable, intent(out) :: stem, zoneWord, recWord, vars
    integer, intent(out) :: lay
    if (stream == STR_EXIT) then
      stem = 'outloc-'; zoneWord = 'exits'; recWord = 'exit'; vars = EXIT_VARS; lay = L_EXIT_T
    else
      stem = 'injection-'; zoneWord = 'releases'; recWord = 'release'; vars = INJ_VARS; lay = L_INJ_T
    endif
  end subroutine recordDef


  !> The path of material m's record of stream, in the binary or the text particle format.
  function recPath(igloo, m, stream, binary) result(path)
    use IGLOO_variables, only: IGLOO_phase_prefix
    use IGLOO_records,   only: STR_EXIT
    type(obj_IGLOO), intent(in) :: igloo
    integer,         intent(in) :: m, stream
    logical,         intent(in) :: binary
    character(len=:), allocatable :: path
    path = 'OUTPUT/'//trim(IGLOO_phase_prefix)//trim(merge('outloc-   ', 'injection-', stream == STR_EXIT))// &
           trim(igloo%material(m)%matName)//merge('.bin', '.dat', binary)
  end function recPath


  !> Material m has injection sites (it writes a release record).
  logical function hasSites(igloo, m) result(has)
    type(obj_IGLOO), intent(in) :: igloo
    integer,         intent(in) :: m
    integer :: g
    has = .false.
    do g = 1, igloo%material(m)%ngroups
      if (allocated(igloo%material(m)%group(g)%site)) has = has .or. size(igloo%material(m)%group(g)%site) > 0
    enddo
  end function hasSites


  !> This run writes material m's record of stream: the exit record always, the release record with sites and
  !  [IGLOO-IO] out-injection on.
  logical function recWritten(igloo, m, stream) result(on)
    use IGLOO_variables, only: injOn
    use IGLOO_records,   only: STR_EXIT
    type(obj_IGLOO), intent(in) :: igloo
    integer,         intent(in) :: m, stream
    on = stream == STR_EXIT
    if (.not. on) on = injOn .and. hasSites(igloo, m)
  end function recWritten


  !> Stage k: every parcel's rates at U_(k-1) against the gas handed last, their deposit into igloo%source (zeroed
  !  first, geometry cells on return), and U_k.
  subroutine Shared_Step_Stage(igloo, k)
    use IGLOO_variables,  only: ord2, nb, depTally
    use IGLOO_data_block, only: combineInterfaceDual, keepDeposits
    use IGLOO_allocation, only: allocateAccumulators
    use IGLOO_Mod_MPI,    only: block_mode, reduce_accumulators
    use IGLOO_Mod_Handover, only: HO_STAGE
    use IGLOO_IC,         only: initialize_fields
    use IGLOO_Mod_MPI,    only: region_fail_check
    type(obj_IGLOO), intent(inout) :: igloo
    integer,         intent(in)    :: k
    integer  :: m, g, ip, b
    real(R8) :: c

    if (igloo%taStages == 0) error stop 'IGLOO: Shared_Step_Stage: no step has begun (Shared_Step_Begin first)'
    if (k /= igloo%taStage + 1 .or. k > igloo%taStages) error stop 'IGLOO: Shared_Step_Stage: stages out of order'
    c = RKC(igloo%taStages, k)
    !> block mode: every parcel to the rank of the block its stage state lies in (stage 1: its own cell's)
    if (block_mode() .and. k > 1) call hand_over(igloo, HO_STAGE)
    !> the gas of this stage: the ghost ring from the interior the coupler wrote
    if (ord2) call igloo%fillGhostRing()
    !> stage k's deposit from zero, at the deposit shape (dual cells at gas order 2)
    do b = 1, nb
      if (allocated(igloo%source(b)%sourceMass)) deallocate(igloo%source(b)%sourceMass)
      if (allocated(igloo%source(b)%sourceMom))  deallocate(igloo%source(b)%sourceMom)
      if (allocated(igloo%source(b)%sourceEn))   deallocate(igloo%source(b)%sourceEn)
    enddo
    call allocateAccumulators(igloo%source, igloo%euler, .true., .false.)
    call initialize_fields(igloo%source, igloo%euler, .true., .false.)
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        associate(gr => igloo%material(m)%group(g), mat => igloo%material(m))
        if (gr%nactive == 0) cycle
        !> the group's right-hand-side set-up, outside the parallel region
        call gr%setup_particleODE(1, 0)
        !$OMP PARALLEL DO SCHEDULE(DYNAMIC)
        do ip = 1, gr%nactive
          if (gr%particle(ip)%time < 0._R8) cycle
          call stageParcel(gr%particle(ip), c, igloo%taDt, k, igloo%geoblock, igloo%gasblock, igloo%source, &
                           mat%hTab, mat%rhoTab, mat%epsTab)
        enddo
        !$OMP END PARALLEL DO
        call region_fail_check()
        end associate
      enddo
    enddo
    !> block mode: the stage's deposits of every rank, summed in rank order before the cross-block classes
    if (block_mode()) call reduce_accumulators(igloo%source, igloo%euler, .true., .false.)
    !> the steady path's reduction to geometry cells, without the mollifier
    if (allocated(igloo%classes)) call combineInterfaceDual(igloo%source, igloo%euler, igloo%classes, igloo%gasblock)
    !> depTally (test drivers): the sums finalize receives, beside their counts
    if (depTally) call keepDeposits(igloo%source)
    do b = 1, nb
      call igloo%source(b)%finalize(igloo%geoblock(b))
    enddo
    igloo%taStage = k
  end subroutine Shared_Step_Stage


  !> After the last stage: each parcel's boundary events on x^n -> x^(n+1), its time advanced by dt; a parcel that
  !  leaves frees its slot and writes its exit record (OUTPUT/<prefix>outloc-<material>.dat, .bin: particle-format).
  subroutine Shared_Step_Events(igloo)
    use IGLOO_Mod_MPI,   only: region_fail_check, mpi_is_root
    use IGLOO_records,   only: rec_setup, ps_begin, ps_end, STR_EXIT, L_EXIT_T
    use IGLOO_Lib_Erosion, only: erosionOn
    use IGLOO_Mod_MPI,   only: block_mode, mpi_allreduce_sum_i4_array
    use IGLOO_Mod_Handover, only: HO_EVENTS
    type(obj_IGLOO), intent(inout) :: igloo
    integer :: nl(1)
    logical, allocatable :: skip(:)
    !> per slot: the wall cell its parcel left through (block, face, m, n; 0: none), its eroded mass and mass [kg]
    integer,  allocatable :: hit(:,:)
    real(R8), allocatable :: dep(:,:)
    character(len=:), allocatable :: fname
    integer :: m, g, ip, nLost
    logical :: newFile
    integer(I8) :: held

    if (igloo%taStages == 0) error stop 'IGLOO: Shared_Step_Events: no step has begun (Shared_Step_Begin first)'
    if (igloo%taStage /= igloo%taStages .or. igloo%taEvents) &
      error stop 'IGLOO: Shared_Step_Events: after the last stage, once a step'
    call rec_setup()
    nLost = 0
    do m = 1, size(igloo%material)
      call openStepRecord(igloo, m, STR_EXIT, fname, newFile, held)
      do g = 1, igloo%material(m)%ngroups
        associate(gr => igloo%material(m)%group(g))
        if (gr%nactive == 0) cycle
        if (allocated(skip)) deallocate(skip, hit, dep)
        allocate(skip(gr%nactive), hit(4, gr%nactive), dep(2, gr%nactive))
        hit = 0; dep = 0._R8
        do ip = 1, gr%nactive
          skip(ip) = gr%particle(ip)%time < 0._R8
        enddo
        call ps_begin(1, gr%nactive, skip, g)
        !$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nLost)
        do ip = 1, gr%nactive
          if (skip(ip)) cycle
          call eventsParcel(gr%particle(ip), ip, igloo%taDt, igloo%geoblock, igloo%material(m)%hTab, &
                            igloo%material(m)%rhoTab, nLost, hit(:, ip), dep(:, ip))
        enddo
        !$OMP END PARALLEL DO
        call region_fail_check()
        call ps_end()
        !> the wall impacts into the open window in slot order: the same sums at every thread count
        if (erosionOn) then
          do ip = 1, gr%nactive
            if (hit(1, ip) > 0) call addImpact(igloo%wall, m, hit(:, ip), dep(:, ip))
          enddo
        endif
        gr%nparticles = count(gr%particle(1:gr%nactive)%time >= 0._R8)
        !> the first free slot, from which takeSlot searches
        gr%freeHint = gr%nactive + 1
        do ip = 1, gr%nactive
          if (gr%particle(ip)%time < 0._R8) then
            gr%freeHint = ip
            exit
          endif
        enddo
        end associate
      enddo
      !> block mode: the ranks' exit records of this step into the file, by (group, ID)
      call closeStepRecord(igloo, m, STR_EXIT, fname, newFile, held)
    enddo
    !> block mode: every parcel to the rank of its end-of-step cell; the lost parcels of every rank
    if (block_mode()) then
      call hand_over(igloo, HO_EVENTS)
      nl = nLost
      call mpi_allreduce_sum_i4_array(nl, 1)
      nLost = nl(1)
    endif
    if (mpi_is_root .and. nLost > 0) write(*,'(A,I0,A,I0,A)') ' [WARNING] step ', igloo%taStep, ': ', nLost, &
      ' parcel(s) whose end position no cell holds: ended, bc 0 in the exit records'
    igloo%taEvents = .true.
  end subroutine Shared_Step_Events


  !> End the step: the offer and the accepted step are spent, no step is begun, the wall window is dt longer;
  !  igloo%source keeps the last stage's rates.
  subroutine Shared_Step_End(igloo)
    type(obj_IGLOO), intent(inout) :: igloo
    if (igloo%taStages == 0) error stop 'IGLOO: Shared_Step_End: no step has begun (Shared_Step_Begin first)'
    if (igloo%taStage /= igloo%taStages .or. .not. igloo%taEvents) &
      error stop 'IGLOO: Shared_Step_End: before the events of the step (Shared_Step_Events)'
    igloo%taStage = 0
    igloo%taStages = 0
    igloo%taEvents = .false.
    !> the same sum as each parcel's time (timeOld + dt in the events)
    igloo%taClock = igloo%taClock + igloo%taDt
    !> the wall window's duration: the steps' own sum (a clock difference would lose the clock's leading digits)
    igloo%winSpan = igloo%winSpan + igloo%taDt
    !> block mode: the hand-over witness (collective)
    call igloo%reportHandover()
  end subroutine Shared_Step_End


  !> The population to path (binary, exact) at the run's clock, between steps: version 4, with the sites, the wall
  !  window and the exit and release records' lengths and checks (recordsAtSave: a record never fails the save). time:
  !  the parent's clock [s], equal to run_time. A failed write leaves no file, a failed open leaves path as it was:
  !  status, when present, is its status (0: written), else a warning and the run goes on. path is written in place:
  !  the caller that keeps the previous file through the write gives a temporary name (Lib_AtomicFile). Block mode:
  !  the root writes, every rank returns its status.
  subroutine write_population(igloo, path, time, status)
    use IGLOO_Mod_Population, only: writePopulation
    use IGLOO_Mod_MPI,        only: stop_text, block_mode, mpi_sum_wall, mpi_is_root, mpi_barrier_env, mpi_bcast_i4
    use IGLOO_Lib_Erosion,    only: erosionOn, zeroWall
    use IGLOO_data_block,     only: obj_wallblock
    use IGLOO_data_phases,    only: obj_material
    type(obj_IGLOO),  intent(in) :: igloo
    character(len=*), intent(in) :: path
    real(R8),         intent(in) :: time
    integer, optional, intent(out) :: status
    type(obj_wallblock), allocatable :: last(:), openW(:)
    type(obj_material),  allocatable :: gathered(:)
    integer(I8), allocatable :: recs(:,:,:)
    integer :: st(1)
    character(len=160) :: msg
    if (igloo%taStages /= 0) error stop 'IGLOO: write_population: inside a time-accurate step (Shared_Step_End first)'
    if (.not. sameTime(time, igloo%taClock)) then
      write(msg, '(A,ES24.16E3,A,ES24.16E3,A)') 'IGLOO: write_population: time ', time, ' s is not the run''s clock ', &
        igloo%taClock, ' s (run_time)'
      call stop_text(trim(msg))
    endif
    !> the records as they stand, by the writing rank
    if (.not. block_mode() .or. mpi_is_root) call recordsAtSave(igloo, path, recs)
    !> block mode: every rank's live parcels on root (collective), which alone writes the file
    if (block_mode()) call gatherPopulation(igloo, gathered)
    if (.not. erosionOn) then
      if (.not. block_mode()) then
        call writePopulation(igloo%material, path, igloo%taClock, status=status, records=recs)
      elseif (mpi_is_root) then
        call writePopulation(gathered, path, igloo%taClock, status=status, records=recs)
      endif
    else
      !> block mode: the open window of every rank, summed in rank order (a copy: each rank's own sums go on)
      openW = igloo%wall
      if (block_mode()) call mpi_sum_wall(openW)
      if (allocated(igloo%wallLast)) then
        last = igloo%wallLast
      else
        last = igloo%wall
        call zeroWall(last)
      endif
      if (.not. block_mode()) then
        call writePopulation(igloo%material, path, igloo%taClock, openW, last, igloo%winSpan, igloo%lastSpan, &
                             status=status, records=recs)
      elseif (mpi_is_root) then
        call writePopulation(gathered, path, igloo%taClock, openW, last, igloo%winSpan, igloo%lastSpan, &
                             status=status, records=recs)
      endif
    endif
    if (block_mode()) then
      !> block mode: the root's status on every rank (collective whether status is given or not)
      st = 0
      if (mpi_is_root .and. present(status)) st(1) = status
      call mpi_bcast_i4(st, 1)
      if (present(status)) status = st(1)
      !> the file is whole before any rank goes on (a read of it follows on every rank)
      call mpi_barrier_env()
    endif
  end subroutine write_population


  !> The population from path, text or binary by its first bytes, replacing the parcels; time: the binary file's
  !  time [s] (0 for a text file); why = '' when read. A binary file continues a run: read before the first step,
  !  its exit and release records are cut to what they were at its save (settleRecords, at the first step) and
  !  appended to; its time is the clock (set_time's, if given before, to 1e-12) and, with [IGLOO-Erosion], its wall
  !  window goes on (a file without one: the window opens empty here); a text file's parcels take the clock.
  !  Injection sites: a version-3 or -4 file with sites restores their state and the released totals; any other
  !  starts them at the clock.
  subroutine read_population(igloo, path, time, why)
    use IGLOO_Mod_Population, only: readPopulation, siteClocks, keepOwned, basesAtLast
    use IGLOO_Lib_Erosion,    only: erosionOn, zeroWall
    use IGLOO_Mod_MPI,        only: stop_text, mpi_is_root, block_mode, mpi_allreduce_max_i4_array
    use IGLOO_records,        only: STR_EXIT, STR_INJ
    type(obj_IGLOO),  intent(inout) :: igloo
    character(len=*), intent(in)    :: path
    real(R8),         intent(out)   :: time
    character(len=:), allocatable, intent(out) :: why
    character(len=160) :: msg
    logical :: binary, hasWin, hasRec
    integer :: m, g, ip, fl(1), k
    integer(I8), allocatable :: recs(:,:,:)
    integer, parameter :: STR(2) = [STR_EXIT, STR_INJ]
    !> before the first step no record stays armed by an earlier read (a refused read arms none)
    if (igloo%taStep == 0) then
      call recStates(igloo)
      igloo%recState = RS_NONE
    endif
    !> the offer's releases are of the population replaced
    igloo%nCand = 0
    igloo%candStep = -1
    hasWin = .false.
    if (.not. erosionOn) then
      call readPopulation(igloo%material, igloo%geoblock, path, time, why, binary, records=recs, hasRec=hasRec)
    else
      if (.not. allocated(igloo%wallLast)) then
        igloo%wallLast = igloo%wall
        call zeroWall(igloo%wallLast)
      endif
      call readPopulation(igloo%material, igloo%geoblock, path, time, why, binary, igloo%wall, igloo%wallLast, &
                          igloo%winSpan, igloo%lastSpan, hasWin, recs, hasRec)
      if (len(why) == 0 .and. .not. hasWin) then
        call zeroWall(igloo%wall)
        call zeroWall(igloo%wallLast)
        igloo%winSpan = 0._R8; igloo%lastSpan = 0._R8
        if (mpi_is_root) write(*,'(A)') ' [IGLOO] time-accurate: '//path//' holds no wall window: '// &
                                        'the wall window opens empty here'
      endif
      !> block mode: the open window read is the sum over the ranks: rank 0 holds it, the others start from zero
      if (len(why) == 0 .and. block_mode() .and. .not. mpi_is_root) call zeroWall(igloo%wall)
    endif
    !> block mode: one verdict on every rank (each read the whole file), then each keeps the parcels of its blocks
    if (block_mode()) then
      fl = merge(1, 0, len(why) > 0)
      call mpi_allreduce_max_i4_array(fl, 1)
      if (fl(1) > 0 .and. len(why) == 0) then
        why = 'IGLOO: read_population: another rank could not read '//path
        call basesAtLast(igloo%material)
      endif
      if (len(why) == 0) call keepOwned(igloo%material)
    endif
    igloo%taContinued = len(why) == 0 .and. binary
    if (len(why) > 0) return
    !> a binary file read before the first step continues a run: each record to settle at its first step (to cut, to
    !  begin anew, as it stands without a length); a file read inside a run leaves its records as they are
    call recStates(igloo)
    if (igloo%taStep == 0) then
      do m = 1, size(igloo%material)
        do k = 1, 2
          if (.not. binary) then
            igloo%recState(STR(k), m) = RS_NONE
          elseif (.not. hasRec) then
            igloo%recState(STR(k), m) = RS_OLD
          else
            igloo%recLen(STR(k), m) = recs(1, k, m)
            igloo%recSum(STR(k), m) = recs(2, k, m)
            if (recs(1, k, m) == -1_I8) then
              igloo%recState(STR(k), m) = RS_ANEW
            elseif (recs(1, k, m) < 0_I8) then
              igloo%recState(STR(k), m) = RS_OLD
            else
              igloo%recState(STR(k), m) = RS_CUT
            endif
          endif
        enddo
      enddo
    endif
    !> a binary file's parcels keep their times and its time is the clock; a text file's take the clock
    igloo%taClockFixed = binary
    if (binary) then
      if (igloo%taTimeSet .and. .not. sameTime(time, igloo%taClock)) then
        write(msg, '(A,ES24.16E3,A,ES24.16E3,A)') 'IGLOO: read_population: the binary population''s time ', time, &
          ' s is not set_time''s ', igloo%taClock, ' s'
        call stop_text(trim(msg))
      endif
      igloo%taClock = time
      return
    endif
    call siteClocks(igloo%material, igloo%taClock)
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        associate(gr => igloo%material(m)%group(g))
        do ip = 1, gr%nactive
          if (gr%particle(ip)%time < 0._R8) cycle
          gr%particle(ip)%time = igloo%taClock; gr%particle(ip)%timeOld = igloo%taClock
        enddo
        end associate
      enddo
    enddo
  end subroutine read_population


  !> What the parcels of material m that left whole in geometry cell (b,i,j,k) took away, then zeroed: none (no
  !  parcel loses mass).
  subroutine take_removed(igloo, m, b, i, j, k, x)
    type(obj_IGLOO), intent(inout) :: igloo
    integer,         intent(in)    :: m, b, i, j, k
    type(removed_t), intent(out)   :: x
    x = removed_t()
  end subroutine take_removed


  !> The parcels in flight of material m: mass [kg], momentum [kg m/s], energy M (h + |v|^2/2) [J] on IGLOO's datum
  !  (the conserved set; on a wedge each momentum turned to the meridian plane: axial, radial, azimuthal); serial, in
  !  slot order.
  subroutine parcel_totals(igloo, m, mass, momentum, energy)
    use Lib_Equations, only: toMeridian
    use IGLOO_Mod_MPI, only: block_mode, mpi_ordered_sum_r8_array
    type(obj_IGLOO), intent(in)  :: igloo
    integer,         intent(in)  :: m
    real(R8),        intent(out) :: mass, momentum(3), energy
    integer :: g, ip
    real(R8) :: s(5)

    mass = 0._R8; momentum = 0._R8; energy = 0._R8
    if (m < 1 .or. m > size(igloo%material)) error stop 'IGLOO: parcel_totals: no material of that index'
    do g = 1, igloo%material(m)%ngroups
      associate(gr => igloo%material(m)%group(g))
      do ip = 1, gr%nactive
        if (gr%particle(ip)%time < 0._R8) cycle
        mass     = mass     + gr%particle(ip)%mdot
        momentum = momentum + toMeridian(gr%particle(ip)%taU(4:6), gr%particle(ip)%taU(1:3))
        energy   = energy   + gr%particle(ip)%taU(7)
      enddo
      end associate
    enddo
    !> block mode: the totals of every rank's parcels, in rank order (the same on each rank)
    if (block_mode()) then
      s = [mass, momentum, energy]
      call mpi_ordered_sum_r8_array(s, 5)
      mass = s(1); momentum = s(2:4); energy = s(5)
    endif
  end subroutine parcel_totals


  !> Material m's released mass, M v, M (h + |v|^2/2) since the origin run of a file with sites, and its pending mass.
  subroutine injected_totals(igloo, m, mass, momentum, energy, pending)
    type(obj_IGLOO), intent(in)  :: igloo
    integer,         intent(in)  :: m
    real(R8),        intent(out) :: mass, momentum(3), energy, pending
    integer :: g, s

    if (m < 1 .or. m > size(igloo%material)) error stop 'IGLOO: injected_totals: no material of that index'
    mass     = igloo%material(m)%relMass
    momentum = igloo%material(m)%relMom
    energy   = igloo%material(m)%relEn
    pending  = 0._R8
    do g = 1, igloo%material(m)%ngroups
      if (.not. allocated(igloo%material(m)%group(g)%site)) cycle
      do s = 1, size(igloo%material(m)%group(g)%site)
        pending = pending + igloo%material(m)%group(g)%site(s)%pending
      enddo
    enddo
  end subroutine injected_totals


  !> The largest drag time [s] over the parcels in flight, on the gas handed last; 0 without parcels. Inside a step
  !  each parcel at its stage state, in the cell the next stage locates that state in (stageRates).
  real(R8) function relaxation_time(igloo) result(tau)
    use IGLOO_Mod_MPI, only: region_fail_check, block_mode, mpi_allreduce_max_r8_array
    type(obj_IGLOO), intent(in) :: igloo
    real(R8) :: rt(7), t1(1)
    integer  :: m, g, ip, dl(4)
    tau = 0._R8
    !> block mode: a stage state's cell may be another rank's
    if (block_mode() .and. igloo%taStage > 0) error stop 'IGLOO: block mode: relaxation_time inside a step'
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        associate(gr => igloo%material(m)%group(g))
        do ip = 1, gr%nactive
          if (gr%particle(ip)%time < 0._R8) cycle
          if (igloo%taStage > 0) then
            call stageRates(gr%particle(ip), igloo%geoblock, igloo%gasblock, igloo%material(m)%cpTab, rt, dl, &
                            igloo%material(m)%epsTab)
          else
            rt = parcelRates(gr%particle(ip), igloo%geoblock, igloo%gasblock, igloo%material(m)%cpTab, &
                             igloo%material(m)%epsTab)
          endif
          if (rt(1) > 0._R8) tau = max(tau, 1._R8/rt(1))
        enddo
        end associate
      enddo
    enddo
    call region_fail_check()
    !> block mode: the largest over the ranks (the same on each rank)
    if (block_mode()) then
      t1 = tau
      call mpi_allreduce_max_r8_array(t1, 1)
      tau = t1(1)
    endif
  end function relaxation_time


  ! ---------------------------------------------------------------------------------------------------------------

  !> One parcel's stage: rates at its stage state U_(k-1), deposit, U_k (c the row's coefficient).
  subroutine stageParcel(part, c, dt, k, geoblock, gasblock, source, hTab, rhoTab, epsTab)
    use IGLOO_particles,      only: obj_particle
    use IGLOO_data_block,     only: obj_block, obj_flowblock, obj_sourceblock
    use IGLOO_variables,      only: ord2, mesh2D, axisDir, depTally, nsm
    use IGLOO_VectorModule,   only: rotateVector
    use Lib_Equations,        only: toMeridian
    use IGLOO_Mod_Population, only: primFromCons
    use IGLOO_Mod_MPI,        only: region_fail, owns_block
    use Lib_RHS,              only: rhsStandard, packAuxVars, nauxvar, nauxstate, ind_sxi
    type(obj_particle),    intent(inout) :: part
    real(R8),              intent(in)    :: c, dt
    integer,               intent(in)    :: k
    type(obj_block),       intent(in)    :: geoblock(:)
    type(obj_flowblock),   intent(in)    :: gasblock(:)
    type(obj_sourceblock), intent(inout) :: source(:)
    real(R8),              intent(in)    :: hTab(:), rhoTab(:)
    real(R8), intent(in), optional       :: epsTab(:)
    real(R8), allocatable :: gas(:,:), gasVert(:,:)
    real(R8) :: aux(max(1, nauxvar)), auxst(max(1, nauxstate)), gasS(NG), Z(7), F(7)
    real(R8) :: M, x(3), P(3), E, v(3), xl(3), vl(3), a(3), aL(3), dh, RP(3), RE, nrm(3, 2*MAX_ROUNDS)
    real(R8) :: aM(3), rot(2*MAX_ROUNDS)
    integer  :: cell(4), dual(3), nNodes, nMir, r, b, s
    character(len=160) :: msg

    M = part%mdot
    x = part%taU(1:3); P = part%taU(4:6); E = part%taU(7)
    v = P/M
    !> the thermal slot of U_(k-1): primFromCons set it (parcelTemperature) with the parcel's other primitives
    Z(7) = part%stateVar(7)
    !> the cell whose gas the stage state sees (stage 1: the step-start state, inside part%i)
    if (k == 1) then
      cell = part%i; xl = x; vl = v; nMir = 0; rot = 0._R8
    else
      call locateStage(geoblock, part%i, part%taU0(1:3), x, v, cell, xl, vl, nMir, nrm, rot)
    endif
    b = cell(1)
    !> block mode: another rank's block holds no gas here (zero viscosity: no drag, no heat)
    if (.not. owns_block(b)) then
      write(msg, '(A,I0,A,I0,A,I0)') 'IGLOO: Shared_Step_Stage: parcel ', part%ID, ' rated in block ', b, &
        ' of another rank at stage ', k
      call region_fail(trim(msg))
      return
    endif
    nNodes = 1
    if (ord2) nNodes = merge(4, 8, mesh2D)
    allocate(gas(NG, nNodes), gasVert(3, nNodes))
    if (ord2) then
      !> the first stage is the step's start: its dual cell is the one next_step located there, used once
      if (k == 1 .and. all(part%igas > 0)) then
        dual = part%igas
        part%igas = 0
      else
        dual = dualCellOf(gasblock(b), cell, xl, vl)
      endif
      call gasblock(b)%gasProperties(gas, dual, part%mID)
      call gasblock(b)%getVertices(dual, gasVert, mesh2D)
    else
      dual = cell(2:4)
      call gasblock(b)%gasProperties(gas, dual, part%mID)
      gasVert = 0._R8
    endif
    gasS = gas(:, 1)
    call packAuxVars(part, nauxvar, aux(1:nauxvar))
    auxst = 0._R8
    if (ind_sxi > 0) auxst(ind_sxi:ind_sxi+2) = 0.5_R8
    Z(1:3) = xl; Z(4:6) = vl
    call rhsStandard(7, 0._R8, Z, F, aux(1:nauxvar), nauxvar, auxst(1:max(1, nauxstate)), nauxstate, hTab, rhoTab, &
                     gas, gasVert, gasS, NG, nNodes, epsTabM=epsTab)
    if (any(.not. (abs(F) < 1.e30_R8))) then
      write(msg, '(A,I0,A,4(1X,I0))') 'IGLOO: time-accurate stage: parcel ', part%ID, &
        ' has no finite right-hand side (T <= 0 or a non-finite state) in cell', cell
      call region_fail(trim(msg))
      return
    endif
    aL = F(4:6)
    dh = F(7)
    if (.not. part%varCp) dh = part%cp*F(7)
    !> back through the lookup's mirror images and wedge turns to the parcel's own frame
    a = aL
    do r = nMir, 1, -1
      if (rot(r) /= 0._R8) then
        a = rotateVector(a, axisDir, -rot(r))
      else
        a = a - 2._R8*dot_product(a, nrm(:, r))*nrm(:, r)
      endif
    enddo
    RP = M*a
    RE = M*(dh + dot_product(v, a))
    !> what the parcel loses, as rates, in the cell (dual cell at gas order 2) of the lookup state, in its meridian frame,
    !  the share rounded before the update
    aM = M*toMeridian(aL, xl)
    do s = 1, 3
      !$OMP ATOMIC UPDATE
      source(b)%sourceMom(s, dual(1), dual(2), dual(3)) = source(b)%sourceMom(s, dual(1), dual(2), dual(3)) - aM(s)
      if (depTally) call source(b)%countDeposit(nsm() + s, dual(1), dual(2), dual(3), aM(s))
    enddo
    !$OMP ATOMIC UPDATE
    source(b)%sourceEn(dual(1), dual(2), dual(3)) = source(b)%sourceEn(dual(1), dual(2), dual(3)) - RE
    if (depTally) call source(b)%countDeposit(nsm() + 4, dual(1), dual(2), dual(3), RE)
    !> U_k
    part%taU(1:3) = part%taU0(1:3) + c*(x - part%taU0(1:3) + dt*v)
    part%taU(4:6) = part%taU0(4:6) + c*(P - part%taU0(4:6) + dt*RP)
    part%taU(7)   = part%taU0(7)   + c*(E - part%taU0(7)   + dt*RE)
    call primFromCons(part, hTab, rhoTab)
  end subroutine stageParcel


  !> The dual cell of gas block gb holding x, moving along v (a velocity or the momentum: the face rule takes its
  !  direction), in the neighbourhood of geometry cell `cell` (the nearest one when none holds it): findDualCell on a
  !  probe parcel.
  function dualCellOf(gb, cell, x, v) result(dual)
    use IGLOO_particles,  only: obj_particle
    use IGLOO_data_block, only: obj_flowblock
    type(obj_flowblock), intent(in) :: gb
    integer,             intent(in) :: cell(4)
    real(R8),            intent(in) :: x(3), v(3)
    integer :: dual(3)
    type(obj_particle) :: probe
    allocate(probe%stateVar(3))
    probe%stateVar = x
    probe%i = cell
    call probe%findDualCell(gb, vel=v)
    dual = probe%igas
  end function dualCellOf


  !> The cell whose gas a stage state xs (velocity vs) sees, and the state the lookup takes: the ray from x0 in the
  !  step-start cell c0 to xs followed through the faces in order. Past a connection (101, 103) or a periodic face (201)
  !  its place in the partner cell, or on a wedge, the state past a k-plane, the ray on in the partner cell from the
  !  crossing; past a symmetry plane (300, a 200 that is not a wedge face) its mirror image, the plane's normal in
  !  nrm(:, r), the ray on from the crossing towards the image; past a wedge face target, velocity and
  !  ray turned by the sector, the ray on from the turned crossing (rot(r) the turns between two mirrors, merged, nrm 0);
  !  past any other face, a plane after MAX_ROUNDS - 1 mirrors, a wedge face after wedgeTurnCap turns, or a connection
  !  after MAX_PASSES passes, the crossing point in the boundary cell. Changes nothing.
  subroutine locateStage(geoblock, c0, x0, xs, vs, cell, xl, vl, nMir, nrm, rot)
    use IGLOO_data_block,            only: obj_block
    use IGLOO_variables,             only: mesh2D, axisym, delthe, axisDir, wedgeTurnCap
    use IGLOO_VectorModule,          only: rotateVector
    use IGLOO_particles,             only: searchInBlock, outOfSector
    use IGLOO_bcBox,                 only: checkBoundary, periodicTransport, faceAzimuth, wedgeAzimTol, minDist
    use IGLOO_RayFaceIntersection3D, only: isPointInsideCell
    type(obj_block), intent(in)  :: geoblock(:)
    integer,         intent(in)  :: c0(4)
    real(R8),        intent(in)  :: x0(3), xs(3), vs(3)
    integer,         intent(out) :: cell(4), nMir
    real(R8),        intent(out) :: xl(3), vl(3), nrm(3, 2*MAX_ROUNDS)
    real(R8), intent(out), optional :: rot(2*MAX_ROUNDS)
    real(R8) :: vert(3,8), org(3), ipt(3), pt(3), nn(3), az, rt
    integer  :: b, ijk(3), f, m, n, loc(3), partner(4), round, step, nStep, nPlane, nTurn, fIn, nPass
    logical  :: noB, hit, lastTurn

    xl = xs; vl = vs; nMir = 0; nrm = 0._R8; nPlane = 0; nTurn = 0; fIn = 0; nPass = 0; lastTurn = .false.
    if (present(rot)) rot = 0._R8
    b = c0(1); ijk = c0(2:4); org = x0
    cell = c0
    do round = 1, MAX_ROUNDS*(wedgeTurnCap + 1) + MAX_PASSES + 1
      nStep = geoblock(b)%Nx + geoblock(b)%Ny + geoblock(b)%Nz + 2
      noB = .true.
      do step = 1, nStep
        call geoblock(b)%getVertices(ijk, vert)
        if (isPointInsideCell(xl, vert, mesh2D) .and. .not. outOfSector(xl)) then
          cell = [b, ijk]
          return
        endif
        f = 0
        call checkBoundary(geoblock(b), vert, xl, org, vl, ijk(1), ijk(2), ijk(3), ipt, f, m, n, noB, hit)
        !> a turned ray whose origin lies outside the face it was turned onto enters the cell through it
        if (fIn > 0) then
          if (.not. noB .and. hit .and. f == fIn) then
            fIn = 0
            call goOn(org, ipt, xl)
            cycle
          endif
          fIn = 0
        endif
        if (.not. noB) exit
        !> past a face between two cells: the ray goes on from its crossing, set back into the next cell
        if (hit) call goOn(org, ipt, xl)
      enddo
      cell = [b, ijk]
      if (noB) return                                  ! the walk did not end: the last cell reached
      associate(bc => geoblock(b)%face(f)%cell(m, n))
      select case (bc%bcdef)
      case (101, 103)
        if (bc%connection(1) > 0 .and. outOfSector(xl) .and. nPass < MAX_PASSES) then
          !> past a k-plane: the ray on in the partner cell from the crossing
          nPass = nPass + 1
          org = merge(ipt, bc%center, hit)
          if (norm2(xl - org) > minDist) org = org + minDist*(xl - org)/norm2(xl - org)
          ijk = bc%connection(2:4)
          b = bc%connection(1)
          cycle
        endif
        if (bc%connection(1) > 0 .and. .not. outOfSector(xl)) then
          if (searchInBlock(geoblock(bc%connection(1)), xl, bc%connection(2:4), 0, .false., bc%center, vl, loc)) then
            cell = [bc%connection(1), loc]
            return
          endif
        endif
        xl = merge(ipt, bc%center, hit)
        return
      case (201)
        pt = xl
        call periodicTransport(geoblock, bc, pt, partner)
        if (outOfSector(pt) .and. nPass < MAX_PASSES) then
          !> past a k-plane: target and ray moved by the period, the ray on in the partner cell from the crossing
          nPass = nPass + 1
          org = merge(ipt, bc%center, hit) + (pt - xl)
          xl = pt
          if (norm2(xl - org) > minDist) org = org + minDist*(xl - org)/norm2(xl - org)
          ijk = partner(2:4)
          b = partner(1)
          cycle
        endif
        if (.not. outOfSector(pt)) then
          if (searchInBlock(geoblock(partner(1)), pt, partner(2:4), 0, .false., x0, vl, loc)) then
            cell = [partner(1), loc]; xl = pt
            return
          endif
        endif
        xl = merge(ipt, bc%center, hit)
        return
      case (200, 300)
        nn = bc%normal
        if (norm2(nn) <= 0._R8) then
          xl = merge(ipt, bc%center, hit)
          return
        endif
        az = 0._R8
        if (axisym .and. bc%bcdef == 200) az = faceAzimuth(vert, f, bc%normal)
        if (.not. (abs(az) < huge(1._R8))) then
          xl = merge(ipt, bc%center, hit)
          return
        endif
        if (abs(az) > wedgeAzimTol) then
          !> a wedge face, not a mirror round: target, velocity and ray turned by the sector, the ray on from the turned
          !  crossing set back towards the target; consecutive turns merged into one entry
          if (nTurn == wedgeTurnCap) then
            xl = merge(ipt, bc%center, hit)
            return
          endif
          nTurn = nTurn + 1
          rt = -sign(abs(delthe), az)
          if (.not. lastTurn) nMir = nMir + 1
          lastTurn = .true.
          if (present(rot)) rot(nMir) = rot(nMir) + rt
          xl = rotateVector(xl, axisDir, rt)
          vl = rotateVector(vl, axisDir, rt)
          org = rotateVector(merge(ipt, bc%center, hit), axisDir, rt)
          if (norm2(xl - org) > minDist) org = org + minDist*(xl - org)/norm2(xl - org)
          fIn = 11 - f
        else
          if (nPlane == MAX_ROUNDS - 1) then
            xl = merge(ipt, bc%center, hit)
            return
          endif
          nPlane = nPlane + 1; nTurn = 0; lastTurn = .false.
          nMir = nMir + 1
          nn = nn/norm2(nn)
          nrm(:, nMir) = nn
          xl = xl - 2._R8*dot_product(xl - bc%center, nn)*nn
          vl = vl - 2._R8*dot_product(vl, nn)*nn
          org = merge(ipt, bc%center, hit)
          if (norm2(xl - org) > minDist) org = org + minDist*(xl - org)/norm2(xl - org)
        endif
      case default
        xl = merge(ipt, bc%center, hit)
        return
      end select
      end associate
    enddo
  end subroutine locateStage


  !> A ray from org towards x past a crossing c on its segment: org moves to c, set back minDist towards x.
  subroutine goOn(org, c, x)
    use IGLOO_bcBox, only: minDist
    real(R8), intent(inout) :: org(3)
    real(R8), intent(in)    :: c(3), x(3)
    real(R8) :: d2, s
    d2 = dot_product(x - org, x - org)
    if (d2 <= minDist**2) return
    s = dot_product(c - org, x - org)/d2
    if (s > 0._R8 .and. s < 1._R8) org = c + minDist*(x - org)/sqrt(d2)
  end subroutine goOn


  !> One parcel's end of step: time + dt, then the relocation of x^(n+1) from the step-start cell (the steady path's
  !  updateCell: connections, periodic transport, exits) with a symmetry plane's mirror image of the end state (the
  !  step's chord then goes on from the plane, mirrored: mirrorChord); on a wedge the chord followed through the faces in
  !  order, turned by the sector at each wedge face (updateCell); after MAX_ROUNDS mirrors one more pass, whose mirror
  !  is a loss. An exit writes the record and frees the slot, an exit through a wall cell gives hit and dep
  !  ([IGLOO-Erosion], wallHit); a parcel no cell holds adds 1 to nLost.
  subroutine eventsParcel(part, slot, dt, geoblock, hTab, rhoTab, nLost, hit, dep)
    use IGLOO_particles,             only: obj_particle, outOfSector
    use IGLOO_data_block,            only: obj_block
    use IGLOO_variables,             only: mesh2D, axisym, axisDir
    use IGLOO_VectorModule,          only: rotateVector
    use IGLOO_bcBox,                 only: axisymFold, minDist
    use IGLOO_RayFaceIntersection3D, only: isPointInsideCell, reachTol, cellSpan
    use IGLOO_Mod_Population,        only: primFromCons
    use IGLOO_records,               only: recList, rec_push, rec_emit, STR_EXIT, L_EXIT_T
    use IGLOO_Lib_Erosion,           only: erosionOn
    type(obj_particle), intent(inout) :: part
    integer,            intent(in)    :: slot
    real(R8),           intent(in)    :: dt
    type(obj_block),    intent(in)    :: geoblock(:)
    real(R8),           intent(in)    :: hTab(:), rhoTab(:)
    integer,            intent(inout) :: nLost
    integer,            intent(out)   :: hit(4)
    real(R8),           intent(out)   :: dep(2)
    type(recList) :: lExit
    real(R8) :: vert(3,8), a(6), e(6), pl(6), turn, tt, tAll, sh(3)
    integer  :: round, b, nRefl
    logical  :: refl, wrp, anyRefl, resolved

    hit = 0; dep = 0._R8
    part%time = part%timeOld + dt
    part%iold = part%i
    part%exitFace = 0
    b = part%i(1)
    call geoblock(b)%getVertices(part%i(2:4), vert)
    resolved = isPointInsideCell(part%stateVar(1:3), vert, mesh2D, crossedFace=part%exitFace)
    if (outOfSector(part%stateVar(1:3))) resolved = .false.
    anyRefl = .false.; nRefl = 0; tAll = 0._R8
    !> each pass ends in a mirror, an exit or a cell; a pass after MAX_ROUNDS mirrors, its mirror a loss
    do round = 1, MAX_ROUNDS + 1
      if (resolved) exit
      a = part%oldstate(1:6); e = part%stateVar(1:6)
      call part%updateCell(geoblock, reflected=refl, wrapped=wrp, mirror=.true., plane=pl, shift=sh, turned=tt)
      tAll = tAll + tt
      !> the chord as the walk took it: turned by the pass's wedge faces, past a 201 face on the partner's side
      if (tt /= 0._R8) then
        a(1:3) = rotateVector(a(1:3), axisDir, tt); a(4:6) = rotateVector(a(4:6), axisDir, tt)
        e(1:3) = rotateVector(e(1:3), axisDir, tt); e(4:6) = rotateVector(e(4:6), axisDir, tt)
      endif
      if (wrp) then
        a(1:3) = a(1:3) + sh; e(1:3) = e(1:3) + sh
      endif
      if (part%gone .or. .not. refl) then
        !> an exit or a cell, after MAX_ROUNDS mirrors too
        resolved = .true.
        exit
      endif
      nRefl = nRefl + 1
      if (nRefl > MAX_ROUNDS) exit
      anyRefl = .true.
      !> mirrored about a symmetry plane: the image may lie outside another plane of the same corner
      b = part%i(1)
      call geoblock(b)%getVertices(part%i(2:4), vert)
      resolved = isPointInsideCell(part%stateVar(1:3), vert, mesh2D, crossedFace=part%exitFace)
      if (outOfSector(part%stateVar(1:3))) then
        resolved = .false.
      elseif (.not. resolved) then
        resolved = part%findParticle(geoblock)
      endif
      if (.not. resolved) then
        !> tol: the cell's band, at least the set-back minDist plus an allowance for the rounding of the start's distance d
        call mirrorChord(part, a, e, pl, geoblock(b)%center(:, part%i(2), part%i(3), part%i(4)), &
                         max(reachTol(cellSpan(vert), maxval(abs(vert))), minDist + 64._R8*epsilon(1._R8)*maxval(abs(vert))))
        part%iold = part%i
      endif
    enddo
    !> a guard for round-off on a k-plane: the end of a walk that held it, in the sector by construction, turned into
    !  it, its cell tested
    if (axisym .and. resolved .and. .not. (part%gone .or. part%lost)) then
      call axisymFold(part%stateVar, rotation=turn)
      if (turn /= 0._R8) then
        tAll = tAll + turn
        b = part%i(1)
        call geoblock(b)%getVertices(part%i(2:4), vert)
        if (.not. isPointInsideCell(part%stateVar(1:3), vert, mesh2D)) resolved = part%findParticle(geoblock)
      endif
    endif
    !> a mirror past MAX_ROUNDS, a chord past wedgeTurnCap wedge faces or a lost locator: the parcel ends lost
    if (.not. resolved .or. part%lost) then
      part%gone = .true.; part%exitCode = 0
      nLost = nLost + 1
    endif
    if (part%gone) then
      if (erosionOn .and. part%exitCode /= 0) call wallHit(part, geoblock, hit, dep)
      call rec_push(lExit, [part%stateVar(1:3), part%tp, norm2(part%stateVar(4:6)), part%angle, part%mdot, part%Af, &
                            transfer(part%ID, 0._R8), part%time, real(part%exitCode, R8), part%d], L_EXIT_T)
      part%time = -1._R8
    else
      part%taU(1:3) = part%stateVar(1:3)
      if (anyRefl) then
        part%taU(4:6) = part%mdot*part%stateVar(4:6)
      elseif (tAll /= 0._R8) then
        part%taU(4:6) = rotateVector(part%taU(4:6), axisDir, tAll)
      endif
      call primFromCons(part, hTab, rhoTab)
    endif
    call rec_emit(lExit, STR_EXIT, slot, part%ID)
  end subroutine eventsParcel


  !> The step's chord after a mirror whose image no cell holds: from its crossing of the plane, set back minDist inside,
  !  with the velocity interpolated there along the chord (a to e, as at a wall) and mirrored, so a later crossing
  !  is the mirrored chord's (a start past the plane within tol, the cell's containment band or a set-back past another
  !  plane, is a crossing at the start); without a crossing on the chord, from the cell centre with the start velocity
  !  mirrored.
  subroutine mirrorChord(part, a, e, pl, centre, tol)
    use IGLOO_particles, only: obj_particle
    use IGLOO_bcBox,     only: minDist
    type(obj_particle), intent(inout) :: part
    real(R8),           intent(in)    :: a(6), e(6), pl(6), centre(3), tol
    real(R8) :: den, s, d, n(3), vr(3)

    n = pl(4:6)
    den = dot_product(e(1:3) - a(1:3), n)
    s = -1._R8; d = huge(1._R8)
    if (norm2(n) > 0._R8 .and. den /= 0._R8) then
      d = dot_product(pl(1:3) - a(1:3), n)
      s = d/den
    endif
    if (s < 0._R8 .and. abs(d) <= tol) s = 0._R8
    if (s >= 0._R8 .and. s <= 1._R8) then
      vr = a(4:6) + s*(e(4:6) - a(4:6))
      part%oldstate(1:3) = a(1:3) + s*(e(1:3) - a(1:3)) - sign(minDist, den)*n
      part%oldstate(4:6) = vr - 2._R8*dot_product(vr, n)*n
    else
      part%oldstate(1:3) = centre
      part%oldstate(4:6) = a(4:6) - 2._R8*dot_product(a(4:6), n)*n
    endif
  end subroutine mirrorChord


  !> A parcel that left through a wall cell (Lib_Erosion isWallCode): the cell (block, face, m, n) and what the parcel
  !  brings it, its eroded mass M E (E the material's law at the crossing velocity and its angle from the face) and its
  !  mass M [kg]; cell 0 for another exit.
  subroutine wallHit(part, geoblock, cell, dep)
    use IGLOO_particles,   only: obj_particle
    use IGLOO_data_block,  only: obj_block
    use IGLOO_Lib_Erosion, only: isWallCode, erosionRatio
    type(obj_particle), intent(in)  :: part
    type(obj_block),    intent(in)  :: geoblock(:)
    integer,            intent(out) :: cell(4)
    real(R8),           intent(out) :: dep(2)
    real(R8) :: vmag, nmag, sinA, nrm(3)
    integer  :: b, f, i, j

    cell = 0; dep = 0._R8
    b = part%exitCell(1); f = part%exitCell(2); i = part%exitCell(3); j = part%exitCell(4)
    if (b < 1 .or. f < 1) return
    if (.not. isWallCode(geoblock(b)%face(f)%cell(i, j))) return
    nrm  = geoblock(b)%face(f)%cell(i, j)%normal
    vmag = norm2(part%vImp)
    nmag = norm2(nrm)
    sinA = 0._R8
    if (vmag > 0._R8 .and. nmag > 0._R8) sinA = min(1._R8, abs(dot_product(part%vImp, nrm))/(vmag*nmag))
    cell = [b, f, i, j]
    dep  = [part%mdot*erosionRatio(part%mID, vmag, asin(sinA), part%d, part%rho), part%mdot]
  end subroutine wallHit


  !> One wall impact into the open window's sums of material m: cell (block, face, m, n), dep (eroded mass, mass).
  subroutine addImpact(wall, m, cell, dep)
    use IGLOO_data_block, only: obj_wallblock
    type(obj_wallblock), intent(inout) :: wall(:)
    integer,             intent(in)    :: m, cell(4)
    real(R8),            intent(in)    :: dep(2)
    wall(cell(1))%face(cell(2))%acc(:, m, cell(3), cell(4)) = wall(cell(1))%face(cell(2))%acc(:, m, cell(3), cell(4)) &
                                                              + dep
  end subroutine addImpact


  !> Inside a step: a parcel's rates (parcelRates) at its stage state, on the gas of the cell locateStage finds that
  !  state in, as the next stage does (past a plane: its mirror image's velocity), and the cell they load, dl = (block,
  !  cell; gas order 2: the dual cell the next stage takes there).
  subroutine stageRates(part, geoblock, gasblock, cpTab, rt, dl, epsTab)
    use IGLOO_particles,  only: obj_particle
    use IGLOO_data_block, only: obj_block, obj_flowblock
    use IGLOO_variables,  only: ord2
    type(obj_particle),  intent(in)  :: part
    type(obj_block),     intent(in)  :: geoblock(:)
    type(obj_flowblock), intent(in)  :: gasblock(:)
    real(R8),            intent(in)  :: cpTab(:)
    real(R8),            intent(out) :: rt(7)
    integer,             intent(out) :: dl(4)
    real(R8), intent(in), optional   :: epsTab(:)
    real(R8) :: xl(3), vl(3), nrm(3, 2*MAX_ROUNDS)
    integer  :: cell(4), nMir

    call locateStage(geoblock, part%i, part%taU0(1:3), part%taU(1:3), part%taU(4:6)/part%mdot, cell, xl, vl, nMir, nrm)
    rt = parcelRates(part, geoblock, gasblock, cpTab, epsTab, cell, vl, xl)
    dl = cell
    if (ord2) dl(2:4) = dualCellOf(gasblock(cell(1)), cell, xl, vl)
  end subroutine stageRates


  !> A parcel's drag and heat rates on the gas of its cell (the cell value): 1/tau, phi/tau, 1/tau_T, phi_T/tau_T,
  !  phi = M/(rho_g V_c), phi_T = M c_p/(rho_g V_c c_v,g) (gas order 2: M/tau, M c_p/tau_T); radiation at max(T_g, T_p)^3;
  !  the drag's Reynolds number, slip Mach number and Tp/Tg. cell, vel, pos: the cell, the parcel velocity rated and its
  !  position (absent: part%i, the parcel's own velocity and position); on a wedge the cell's gas velocity is turned to
  !  the azimuth of the position.
  function parcelRates(part, geoblock, gasblock, cpTab, epsTab, cell, vel, pos) result(rt)
    use IGLOO_particles,       only: obj_particle
    use IGLOO_data_block,      only: obj_block, obj_flowblock
    use IGLOO_variables,       only: pi, dragSelect, heatSelect, ord2
    use IGLOO_Lib_Drag,        only: drag
    use IGLOO_Lib_Heat,        only: heat, sigmaSB
    use IGLOO_Lib_Properties,  only: tableValue, Tmin, Tmax
    use IGLOO_Mod_MPI,         only: region_fail, owns_block, block_owner_of, mpi_rank_
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    type(obj_particle),  intent(in) :: part
    type(obj_block),     intent(in) :: geoblock(:)
    type(obj_flowblock), intent(in) :: gasblock(:)
    real(R8),            intent(in) :: cpTab(:)
    real(R8), intent(in), optional  :: epsTab(:)
    integer,  intent(in), optional  :: cell(4)
    real(R8), intent(in), optional  :: vel(3), pos(3)
    real(R8) :: rt(7), xp(3)
    real(R8) :: rhog, ug(3), Tg, mug, gam, Rg, kg, slip, Re, ReE, Ma, Pr, Nu, Cd, hc, cpj, eps, phi, phiT, V, vp(3)
    real(R8), parameter :: piOver8 = 0.39269908169872415_R8
    integer  :: b, i, j, k, c(4)
    character(len=160) :: msg

    c = part%i
    if (present(cell)) c = cell
    vp = part%stateVar(4:6)
    if (present(vel)) vp = vel
    xp = part%stateVar(1:3)
    if (present(pos)) xp = pos
    b = c(1); i = c(2); j = c(3); k = c(4)
    rt = 0._R8
    !> block mode: a parcel rated on a rank that does not own its block (its gas is not there)
    if (.not. owns_block(b)) then
      write(msg, '(A,I0,A,I0,A,I0,A,I0)') 'IGLOO: time-accurate offer: parcel ', part%ID, ' rated on rank ', mpi_rank_, &
        ' in block ', b, ' of rank ', block_owner_of(b)
      call region_fail(trim(msg))
      return
    endif
    associate(gb => gasblock(b))
    rhog = sum(gb%density(:, i, j, k)); ug = gb%velocity(:, i, j, k); Tg = gb%temperature(i, j, k)
    mug = gb%mil(i, j, k); gam = gb%gam(i, j, k); Rg = gb%R(i, j, k); kg = gb%kl(i, j, k)
    end associate
    ug = toAzimuth(ug, xp)
    rt = 0._R8
    !> a gas that is not finite, or not above 0 K, stops the run (a cell never drops out of the bound)
    if (.not. (all(ieee_is_finite([rhog, ug, Tg, mug, gam, Rg, kg])) .and. Tg > 0._R8)) then
      write(msg, '(A,I0,A,4(1X,I0))') 'IGLOO: time-accurate offer: parcel ', part%ID, &
        ' sees a gas that is not finite or not above 0 K in cell', c
      call region_fail(trim(msg))
      return
    endif
    if (.not. (rhog > 0._R8 .and. mug > 0._R8)) return
    slip = norm2(ug - vp)
    Re   = rhog*slip*part%d/mug
    ReE  = max(Re, RE_FLOOR)
    Ma   = slip/sqrt(gam*Rg*Tg)
    Cd   = drag(ReE, Ma, gam, part%tp/Tg, dragSelect)
    rt(1) = piOver8*Cd*part%d*ReE*mug/part%m
    Pr = mug*gam*Rg/((gam - 1._R8)*kg)
    Nu = heat(Re, Pr, Ma, heatSelect)
    hc = Nu*kg*pi*part%d
    eps = part%emissivity
    if (present(epsTab)) eps = tableValue(epsTab, Tmin, Tmax, part%tp)
    if (eps > 0._R8) hc = hc + 4._R8*eps*sigmaSB*pi*part%d*part%d*max(Tg, part%tp)**3
    cpj = part%cp
    if (part%varCp) cpj = tableValue(cpTab, Tmin, Tmax, part%tp)
    rt(3) = hc/(part%m*cpj)
    V    = geoblock(b)%cellVol(i, j, k)
    phi  = part%mdot/(rhog*V)
    phiT = part%mdot*cpj/(rhog*V*Rg/(gam - 1._R8))
    if (ord2) then
      rt(2) = part%mdot*rt(1)
      rt(4) = part%mdot*cpj*rt(3)
    else
      rt(2) = phi*rt(1)
      rt(4) = phiT*rt(3)
    endif
    rt(5) = ReE
    rt(6) = Ma
    rt(7) = part%tp/Tg
    if (.not. all(ieee_is_finite(rt(1:5)))) then
      write(msg, '(A,I0,A,4(1X,I0))') 'IGLOO: time-accurate offer: parcel ', part%ID, &
        ' has a drag or heat rate that is not finite in cell', c
      call region_fail(trim(msg))
      rt = 0._R8
    endif
  end function parcelRates


  !> A meridian-frame vector v turned to the azimuth of p about axisDir (a wedge; else v).
  pure function toAzimuth(v, p) result(va)
    use IGLOO_variables,    only: axisym, axisDir, refDir
    use IGLOO_VectorModule, only: cross, rotateVector
    real(R8), intent(in) :: v(3), p(3)
    real(R8) :: va(3), s
    va = v
    if (.not. axisym) return
    s = dot_product(p, cross(axisDir, refDir))
    if (s /= 0._R8) va = rotateVector(v, axisDir, atan2(s, dot_product(p, refDir)))
  end function toAzimuth


  !> Gas order 2: sums x2 per axis of interior-filled ghosts first, then vertex classes take their members' sums and maxima
  subroutine dualSums(igloo, cr)
    use IGLOO_variables, only: mesh2D
    type(obj_IGLOO), intent(in)    :: igloo
    type(cellRates), intent(inout) :: cr(:)
    real(R8) :: s(2), x(2)
    integer  :: c, n, b, i, j, k, ni, nj, nk

    do b = 1, size(cr)
      ni = size(cr(b)%sm, 2); nj = size(cr(b)%sm, 3); nk = size(cr(b)%sm, 4)
      do k = 1, nk; do j = 1, nj; do i = 1, ni
        if (i > 1 .and. i < ni .and. j > 1 .and. j < nj .and. (mesh2D .or. (k > 1 .and. k < nk))) cycle
        cr(b)%sm(:, i, j, k) = ringFactor(igloo%geoblock(b), i, j, k)*cr(b)%sm(:, i, j, k)
      enddo; enddo; enddo
    enddo
    if (allocated(igloo%classes)) then
      do c = 1, size(igloo%classes)
        associate(cm => igloo%classes(c)%m)
        s = 0._R8; x = 0._R8
        do n = 1, size(cm, 2)
          s = s + cr(cm(1, n))%sm(:, cm(2, n), cm(3, n), cm(4, n))
          x = max(x, cr(cm(1, n))%mx(:, cm(2, n), cm(3, n), cm(4, n)))
        enddo
        do n = 1, size(cm, 2)
          cr(cm(1, n))%sm(:, cm(2, n), cm(3, n), cm(4, n)) = s
          cr(cm(1, n))%mx(:, cm(2, n), cm(3, n), cm(4, n)) = x
        enddo
        end associate
      enddo
    endif
  end subroutine dualSums


  !> 2 per axis along which dual cell (gi, gj, gk) holds ghost nodes of a face that is not a connection
  real(R8) function ringFactor(geo, gi, gj, gk) result(f)
    use IGLOO_data_block, only: obj_block
    use IGLOO_variables,  only: mesh2D
    type(obj_block), intent(in) :: geo
    integer,         intent(in) :: gi, gj, gk
    f = 1._R8
    if (gi == 1)          f = f*faceFactor(1, gj, gk)
    if (gi == geo%Nx + 1) f = f*faceFactor(2, gj, gk)
    if (gj == 1)          f = f*faceFactor(3, gi, gk)
    if (gj == geo%Ny + 1) f = f*faceFactor(4, gi, gk)
    if (.not. mesh2D .and. gk == 1)          f = f*faceFactor(5, gi, gj)
    if (.not. mesh2D .and. gk == geo%Nz + 1) f = f*faceFactor(6, gi, gj)
  contains
    !> 1 when every cell of face fc next to the dual cell is a connection, 2 otherwise
    real(R8) function faceFactor(fc, ga, gb)
      integer, intent(in) :: fc, ga, gb
      integer :: a, c
      faceFactor = 1._R8
      do c = max(gb - 1, 1), min(gb, size(geo%face(fc)%cell, 2))
        do a = max(ga - 1, 1), min(ga, size(geo%face(fc)%cell, 1))
          select case (geo%face(fc)%cell(a, c)%bcdef)
          case (101, 103, 201)
            if (geo%face(fc)%cell(a, c)%connection(1) > 0) cycle
          end select
          faceFactor = 2._R8
        enddo
      enddo
    end function faceFactor
  end function ringFactor


  !> Gas order 2: slip and heat bounds of cell (i, j, k), its dual cells' sums shared as finalizeSRC shares a deposit
  function cellBound(gb, geo, c, i, j, k) result(q)
    use IGLOO_data_block, only: obj_block, obj_flowblock
    use IGLOO_variables,  only: toll, mesh2D
    type(obj_flowblock), intent(in) :: gb
    type(obj_block),     intent(in) :: geo
    type(cellRates),     intent(in) :: c
    integer,             intent(in) :: i, j, k
    real(R8) :: q(2), sm(2), w, gm, cv
    integer  :: da, db, dc, oct, gi, gj, gk

    q = 0._R8; sm = 0._R8
    do dc = 0, 1; do db = 0, 1; do da = 0, 1
      oct = 1 + da + 2*db + 4*dc
      gi = i + da; gj = j + db; gk = merge(1, k + dc, mesh2D)
      if (geo%dualW(gi, gj, gk) > toll) then
        w = geo%subVol(oct, i, j, k)/geo%dualW(gi, gj, gk)
        q = max(q, c%mx(:, gi, gj, gk))
        sm = sm + w*c%sm(:, gi, gj, gk)
      endif
    enddo; enddo; enddo
    gm = sum(gb%density(:, i, j, k))*geo%cellVol(i, j, k)
    cv = gb%R(i, j, k)/(gb%gam(i, j, k) - 1._R8)
    if (gm > 0._R8) q(1) = q(1) + sm(1)/gm
    if (gm*cv > 0._R8) q(2) = q(2) + sm(2)/(gm*cv)
  end function cellBound


  !> The drag factor at the parcels' largest Reynolds number, slip Mach number and Tp/Tg (1: Stokes, NoDrag, no parcel,
  !  reMax < 0); the Mach-dependent laws read the (Re, Ma) table
  real(R8) function drag_factor(reMax, maMax, trMax) result(f)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use IGLOO_variables, only: dragSelect
    use IGLOO_Lib_Drag,  only: drag
    real(R8), intent(in) :: reMax, maMax, trMax
    real(R8), parameter :: H = 1.e-6_R8
    real(R8) :: re, s, run, den
    integer  :: i

    f = 1._R8
    if (dragSelect == 2 .or. dragSelect == 14 .or. reMax < 0._R8) return
    if (dragSelect >= 10 .and. dragSelect <= 13) then
      f = machFactor(reMax, maMax, trMax)
      return
    endif
    if (.not. allocated(dragTab)) then
      allocate(dragTab(RE_NN))
      den = log(1._R8 + H) - log(1._R8 - H)
      run = 1._R8
      do i = 1, RE_NN
        re = 10._R8**(RE_LG0 + (real(i, R8) - 0.5_R8)/real(RE_NPD, R8))
        s = (log(drag(re*(1._R8 + H), 0._R8, 1.4_R8, 1._R8, dragSelect)*re*(1._R8 + H)) &
             - log(drag(re*(1._R8 - H), 0._R8, 1.4_R8, 1._R8, dragSelect)*re*(1._R8 - H)))/den
        if (ieee_is_finite(s)) run = max(run, 1._R8 + s)
        dragTab(i) = run
      enddo
    endif
    i = ceiling((log10(max(reMax, RE_FLOOR)) - RE_LG0)*real(RE_NPD, R8) + 0.5_R8)
    f = dragTab(min(max(i, 1), RE_NN))
  end function drag_factor


  !> The factor of a Mach-dependent law (Carlson-Hoglund, Henderson, Crowe, Hermsen) at the parcels' largest Reynolds
  !  and slip Mach numbers, under Henderson from the tier of their largest Tp/Tg (this offer's alone); a slip Mach
  !  number above MA_TOP or, under Henderson, a Tp/Tg above the last tier stops the run
  real(R8) function machFactor(reMax, maMax, trMax) result(f)
    use IGLOO_variables, only: dragSelect, drag_word
    use IGLOO_Mod_MPI,   only: mpi_is_root, stop_text
    real(R8), intent(in) :: reMax, maMax, trMax
    character(len=200) :: msg
    integer :: t

    if (maMax > MA_TOP) then
      write(msg, '(A,ES12.5,A,F4.1,A)') 'IGLOO: time-accurate offer: a parcel''s slip Mach number ', maMax, &
        ' exceeds ', MA_TOP, ', the end of the step bound''s drag factor table of '//trim(drag_word)
      call stop_text(trim(msg))
    endif
    t = 1
    if (dragSelect == 11) then
      if (trMax > TR_TOPS(3)) then
        write(msg, '(A,ES12.5,A,F6.1,A)') 'IGLOO: time-accurate offer: a parcel''s Tp/Tg ', trMax, ' exceeds ', &
          TR_TOPS(3), ', the end of the step bound''s drag factor tables of Henderson'
        call stop_text(trim(msg))
      endif
      t = 1 + count(trMax > TR_TOPS(1:2))
      if (t > 1) then
        if (.not. trTold(t)) then
          if (mpi_is_root) write(*,'(A,ES10.3,A,F6.1)') ' [IGLOO] time-accurate: a parcel''s Tp/Tg is ', trMax, &
            ': the step bound takes Henderson''s drag factor table up to Tp/Tg ', TR_TOPS(t)
          trTold(t) = .true.
        endif
      endif
    endif
    if (.not. allocated(machTab(t)%v)) call buildMachTab(t)
    f = machTab(t)%v(machRow(reMax), machCol(maMax))
  end function machFactor


  !> The table's row of the first Re node at or above re (clamped to the table)
  integer function machRow(re)
    real(R8), intent(in) :: re
    machRow = min(max(ceiling((log10(max(re, RE_FLOOR)) + 6._R8)*real(MT_NPD, R8)), 0), MT_NR)
  end function machRow


  !> The table's column of the first Ma node at or above ma (0: Ma 0; clamped to the table)
  integer function machCol(ma)
    real(R8), intent(in) :: ma
    machCol = 0
    if (ma > 0._R8) machCol = min(max(ceiling((log10(ma) + 4._R8)*real(MT_NPD, R8)), 0), MT_NM - 1) + 1
  end function machCol


  !> Tier t of the (Re, Ma) table of a Mach-dependent law: the largest slope over its (gamma, Tp/Tg) samples at every
  !  node, the one-sided slopes at the laws' branch ends merged into the nodes that hold them, the running maximum in
  !  Re and in Ma, the margin
  subroutine buildMachTab(t)
    use IGLOO_variables, only: dragSelect
    integer, intent(in) :: t
    !> Henderson's Tp/Tg samples; tier t takes the first NTR(t)
    integer,  parameter :: NTR(3) = [9, 13, 19]
    real(R8), parameter :: GAM(3) = [1._R8, 4._R8/3._R8, 5._R8/3._R8]
    real(R8), parameter :: TRS(19) = [0._R8, 0.1_R8, 0.3_R8, 0.6_R8, 1._R8, 2._R8, 4._R8, 9._R8, 20._R8, &
                                      30._R8, 45._R8, 67._R8, 100._R8, &
                                      150._R8, 220._R8, 330._R8, 470._R8, 680._R8, 1000._R8]
    real(R8), parameter :: H = 1.e-6_R8
    real(R8), allocatable :: sg(:), st(:), tab(:,:)
    real(R8) :: re, ma, k1(4)
    integer  :: i, j, a, c

    !> samples: Carlson-Hoglund none, Crowe and Hermsen gamma x Tp/Tg (0, 1, 20), Henderson gamma x its tier's Tp/Tg
    select case (dragSelect)
    case (10)
      sg = [1.4_R8]; st = [1._R8]
    case (11)
      sg = [((GAM(a), c = 1, NTR(t)), a = 1, 3)]; st = [((TRS(c), c = 1, NTR(t)), a = 1, 3)]
    case default
      sg = [((GAM(a), c = 1, 3), a = 1, 3)]; st = [([0._R8, 1._R8, 20._R8], a = 1, 3)]
    end select
    allocate(tab(0:MT_NR, 0:MT_NM))
    !$OMP PARALLEL DO PRIVATE(i, j, re, ma) SCHEDULE(DYNAMIC, 4)
    do i = 0, MT_NR
      re = 10._R8**(-6._R8 + real(i, R8)/real(MT_NPD, R8))
      do j = 0, MT_NM
        ma = 0._R8
        if (j > 0) ma = 10._R8**(-4._R8 + real(j - 1, R8)/real(MT_NPD, R8))
        tab(i, j) = sampledSlope(re, ma)
      enddo
    enddo
    !$OMP END PARALLEL DO
    !> Henderson's branches end at Ma 1 and 1.75: the slope on each side, its points within that side
    if (dragSelect == 11) then
      k1 = [1._R8 - 2._R8*H, 1._R8 + 2._R8*H, 1.75_R8*(1._R8 - 2._R8*H), 1.75_R8*(1._R8 + 2._R8*H)]
      do i = 0, MT_NR
        re = 10._R8**(-6._R8 + real(i, R8)/real(MT_NPD, R8))
        do a = 1, 4
          tab(i, machCol(k1(a))) = max(tab(i, machCol(k1(a))), sampledSlope(re, k1(a)))
        enddo
      enddo
    endif
    !> Wen-Yu's plateau from Re 1000 (Carlson-Hoglund, Crowe, Hermsen): the slope on each side
    if (dragSelect /= 11) then
      k1(1:2) = [1000._R8*(1._R8 - 2._R8*H), 1000._R8*(1._R8 + 2._R8*H)]
      do j = 0, MT_NM
        ma = 0._R8
        if (j > 0) ma = 10._R8**(-4._R8 + real(j - 1, R8)/real(MT_NPD, R8))
        do a = 1, 2
          tab(machRow(k1(a)), j) = max(tab(machRow(k1(a)), j), sampledSlope(k1(a), ma))
        enddo
      enddo
    endif
    do j = 0, MT_NM
      do i = 0, MT_NR
        if (i > 0) tab(i, j) = max(tab(i, j), tab(i - 1, j))
        if (j > 0) tab(i, j) = max(tab(i, j), tab(i, j - 1))
      enddo
    enddo
    call move_alloc(tab, machTab(t)%v)
    machTab(t)%v = MT_MARGIN*machTab(t)%v
  contains
    !> At least 1: the largest 1 + dln(Cd Re)/dln w over the samples, Re and Ma both scaled by 1 +- H
    real(R8) function sampledSlope(re, ma) result(v)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use IGLOO_Lib_Drag, only: drag
      real(R8), intent(in) :: re, ma
      real(R8) :: s, den
      integer  :: k
      den = log(1._R8 + H) - log(1._R8 - H)
      v = 1._R8
      do k = 1, size(sg)
        s = (log(drag(re*(1._R8 + H), ma*(1._R8 + H), sg(k), st(k), dragSelect)*re*(1._R8 + H)) &
             - log(drag(re*(1._R8 - H), ma*(1._R8 - H), sg(k), st(k), dragSelect)*re*(1._R8 - H)))/den
        if (ieee_is_finite(s)) v = max(v, 1._R8 + s)
      enddo
    end function sampledSlope
  end subroutine buildMachTab


  pure integer function factorial(n)
    integer, intent(in) :: n
    integer :: i
    factorial = 1
    do i = 2, n
      factorial = factorial*i
    enddo
  end function factorial


  !> Block mode, time-accurate (collective): every live parcel whose destination block another rank owns goes to that
  !  rank as a TA packet and frees its slot -- HO_STAGE: the block its stage state lies in, located from its cell at
  !  the step's start as stageParcel locates it; HO_EVENTS: its end-of-step cell's. A received parcel takes a slot
  !  (takeSlot), in (source rank, send order), and is rebuilt as readBinary rebuilds a population record.
  subroutine hand_over(igloo, tag)
    use, intrinsic :: iso_fortran_env, only: I8 => int64
    use IGLOO_Mod_MPI,        only: block_owner_of, mpi_rank_
    use IGLOO_Mod_Handover,   only: outbox, outbox_add, exchange_packets, HO_STAGE
    use IGLOO_Mod_Packet,     only: pack_parcel, unpack_parcel, packet_words, packet_header, PK_TA
    use IGLOO_Mod_Population, only: takeSlot, primFromCons
    type(obj_IGLOO), intent(inout) :: igloo
    integer,         intent(in)    :: tag
    type(outbox) :: ob
    integer(I8), allocatable :: rw(:), pk(:)
    integer  :: m, g, ip, nr, pos, n, mm, gg, lay, dest, cell(4), nMir
    real(R8) :: xl(3), vl(3), nrm(3, 2*MAX_ROUNDS)
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        associate(gr => igloo%material(m)%group(g))
        do ip = 1, gr%nactive
          associate(p => gr%particle(ip))
          if (p%time < 0._R8) cycle
          if (tag == HO_STAGE) then
            call locateStage(igloo%geoblock, p%i, p%taU0(1:3), p%taU(1:3), p%taU(4:6)/p%mdot, cell, xl, vl, nMir, nrm)
          else
            cell = p%i
          endif
          dest = block_owner_of(cell(1))
          if (dest /= mpi_rank_) then
            allocate(pk(packet_words(p, PK_TA)))
            call pack_parcel(p, m, g, PK_TA, pk)
            call outbox_add(ob, pk, dest)
            igloo%nHanded(tag) = igloo%nHanded(tag) + 1_I8
            deallocate(pk)
            p%time = -1._R8
          endif
          end associate
        enddo
        gr%nparticles = count(gr%particle(1:gr%nactive)%time >= 0._R8)
        end associate
      enddo
    enddo
    call exchange_packets(ob, rw, nr)
    pos = 0
    do while (pos < nr)
      call packet_header(rw(pos+1:pos+5), lay, n, mm, gg)
      associate(gr => igloo%material(mm)%group(gg))
      call takeSlot(gr, ip)
      call unpack_parcel(rw(pos+1:pos+n), gr%particle(ip))
      associate(part => gr%particle(ip))
      part%parentID = 0; part%newborn = .false.
      part%exitFace = 0; part%gasExitFace = 0; part%lost = .false.; part%exitCode = 0; part%exitCell = 0
      part%angle = 0._R8; part%Af = 0._R8
      part%gone = .false.; part%wasin = .true.
      call primFromCons(part, igloo%material(mm)%hTab, igloo%material(mm)%rhoTab)
      end associate
      gr%nparticles = gr%nparticles + 1
      end associate
      pos = pos + n
    enddo
  end subroutine hand_over


  !> Block mode: every rank's live parcels as TA packets on root, into gathered: igloo's materials, each group holding the
  !  parcels in rank order, then each rank's slot order, with no free slot (root's; the others' gathered is not set).
  !  Collective.
  subroutine gatherPopulation(igloo, gathered)
    use, intrinsic :: iso_fortran_env, only: I8 => int64
    use IGLOO_data_phases,    only: obj_material
    use IGLOO_Mod_MPI,        only: mpi_is_root
    use IGLOO_Mod_Handover,   only: outbox, outbox_add, exchange_packets
    use IGLOO_Mod_Packet,     only: pack_parcel, unpack_parcel, packet_words, packet_header, PK_TA
    use IGLOO_Mod_Population, only: takeSlot
    type(obj_IGLOO), intent(in) :: igloo
    type(obj_material), allocatable, intent(out) :: gathered(:)
    type(outbox) :: ob
    integer(I8), allocatable :: rw(:), pk(:)
    integer :: m, g, ip, nr, pos, n, mm, gg, lay
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        associate(gr => igloo%material(m)%group(g))
        do ip = 1, gr%nactive
          if (gr%particle(ip)%time < 0._R8) cycle
          allocate(pk(packet_words(gr%particle(ip), PK_TA)))
          call pack_parcel(gr%particle(ip), m, g, PK_TA, pk)
          call outbox_add(ob, pk, 0)
          deallocate(pk)
        enddo
        end associate
      enddo
    enddo
    call exchange_packets(ob, rw, nr)
    if (.not. mpi_is_root) return
    gathered = igloo%material
    do m = 1, size(gathered)
      do g = 1, gathered(m)%ngroups
        gathered(m)%group(g)%nactive = 0
        gathered(m)%group(g)%nparticles = 0
      enddo
    enddo
    pos = 0
    do while (pos < nr)
      call packet_header(rw(pos+1:pos+5), lay, n, mm, gg)
      associate(gr => gathered(mm)%group(gg))
      call takeSlot(gr, ip)
      call unpack_parcel(rw(pos+1:pos+n), gr%particle(ip))
      gr%nparticles = gr%nparticles + 1
      end associate
      pos = pos + n
    enddo
  end subroutine gatherPopulation


  !> Closes stream's record of material m after a step's rows (collective); block mode: the ranks' shards merged into
  !  fname by the root. A step whose write failed leaves no row of it (dropStep, by the writing rank): the file it
  !  appended to cut back to held, the one it began removed or emptied and the record left to begin; a cut-back that
  !  fails leaves the record's length unknown (RS_LOST). Block mode: every rank takes the root's status and outcome.
  subroutine closeStepRecord(igloo, m, stream, fname, newFile, held)
    use IGLOO_records, only: ps_close, partIndex
    use IGLOO_Mod_MPI, only: block_mode
    type(obj_IGLOO),  intent(inout) :: igloo
    integer,          intent(in)    :: m, stream
    character(len=*), intent(in)    :: fname
    logical,          intent(in)    :: newFile
    integer(I8),      intent(in)    :: held
    type(partIndex) :: idx
    integer :: st(2)
    call ps_close(stream, idx)
    if (block_mode()) then
      call mergeStepShards(fname, idx, newFile, st)
    else
      st = [idx%status, 0]
      if (st(1) /= 0 .and. held > -2_I8) st(2) = dropStep(fname, newFile, held)
    endif
    if (newFile) then
      igloo%recBegin(stream, m) = st(1) /= 0
      if (st(1) /= 0) igloo%recState(stream, m) = RS_NONE
    elseif (st(2) /= 0) then
      igloo%recState(stream, m) = RS_LOST
    endif
  end subroutine closeStepRecord


  !> The rows of a step whose write to fname failed, dropped by the rank that wrote it in place: a file the step began
  !  removed (a path the atomic files write in place kept, emptied through it when it can be; one whose removal is
  !  refused emptied), else cut back to the held bytes it held before the step; one warning. 0, else the cut-back's
  !  status (a begun file: 0).
  integer function dropStep(fname, newFile, held) result(st)
    use IGLOO_records,  only: rec_truncate
    use Lib_AtomicFile, only: remove_path, atomic_part_name
    character(len=*), intent(in) :: fname
    logical,          intent(in) :: newFile
    integer(I8),      intent(in) :: held
    character(len=:), allocatable :: how
    logical :: there
    integer :: k
    st = 0
    if (newFile) then
      if (atomic_part_name(fname, 'true') == fname) then
        !> a link, pipe or device stays: emptied through it (a pipe or device refuses, holding nothing)
        k = rec_truncate(fname, 0_I8)
        how = 'emptied (kept at its path)'
        if (k /= 0) how = 'kept at its path, not emptied (status '//i8text(int(k, I8))//')'
      else
        call remove_path(fname)
        inquire(file=fname, exist=there)
        how = 'removed'
        if (there) then
          !> a removal refused (a directory without write permission): emptied instead
          k = rec_truncate(fname, 0_I8)
          how = 'emptied (kept at its path)'
          if (k /= 0) how = 'could neither be removed nor emptied (status '//i8text(int(k, I8))//')'
        endif
      endif
      write(*,'(A)') ' [WARNING] '//fname//': the step''s rows dropped, the file '//how//': the next step that '// &
        'writes the record begins it'
      return
    endif
    st = rec_truncate(fname, held)
    if (st == 0) then
      write(*,'(A)') ' [WARNING] '//fname//': the step''s rows dropped, the record cut back to the '//i8text(held)// &
        ' bytes it held before the step'
    else
      write(*,'(A)') ' [WARNING] '//fname//': the step''s rows could not be cut off (status '//i8text(int(st, I8))// &
        '): the record''s length is unknown to the saves of this run'
    endif
  end function dropStep


  !> The records' states for the run's materials, allocated as none.
  subroutine recStates(igloo)
    use IGLOO_records, only: STR_EXIT, STR_INJ
    type(obj_IGLOO), intent(inout) :: igloo
    if (allocated(igloo%recState)) then
      if (size(igloo%recState, 2) == size(igloo%material)) return
      deallocate(igloo%recState, igloo%recLen, igloo%recSum)
    endif
    allocate(igloo%recState(max(STR_EXIT, STR_INJ), size(igloo%material)))
    allocate(igloo%recLen(max(STR_EXIT, STR_INJ), size(igloo%material)), &
             igloo%recSum(max(STR_EXIT, STR_INJ), size(igloo%material)))
    igloo%recState = RS_NONE
    igloo%recLen = -1_I8
    igloo%recSum = 0_I8
  end subroutine recStates


  !> What the population file at path records of each record at a save, per material, exit then release: its length
  !  [bytes] and its check (rec_tail_sum). A record the run has opened (recState RS_RUN): its file as it stands, forced
  !  to the disk first when atomic-output = true; a file whose end is not a row's end, or that cannot be read or
  !  synced: -2, unknown, with one warning; no file: -1. A record with a step's failed write it could not cut off
  !  (RS_LOST): -2 with the warning, no file looked at. Every other record, no file looked at: what the population
  !  file read gave (the length and check of a record to settle, -1, or -2 for one without a length), -1 without a
  !  read. A save never fails for a record's sake.
  subroutine recordsAtSave(igloo, path, recs)
    use IGLOO_variables, only: partBin, atomic_output
    use IGLOO_records,   only: STR_EXIT, STR_INJ, rec_tail_sum, rec_at_row_end
    use Lib_AtomicFile,  only: sync_path
    type(obj_IGLOO),  intent(in) :: igloo
    character(len=*), intent(in) :: path
    integer(I8), allocatable, intent(out) :: recs(:,:,:)
    integer, parameter :: STR(2) = [STR_EXIT, STR_INJ]
    character(len=:), allocatable :: fname, why
    integer(I8) :: n, crc
    integer :: m, k, st, u
    logical :: there, sync
    allocate(recs(2, 2, size(igloo%material)))
    recs(1, :, :) = -1_I8
    recs(2, :, :) = 0_I8
    sync = trim(atomic_output) == 'true'
    do m = 1, size(igloo%material)
      do k = 1, 2
        st = RS_NONE
        if (allocated(igloo%recState)) then
          if (size(igloo%recState, 2) == size(igloo%material)) st = igloo%recState(STR(k), m)
        endif
        select case (st)
        case (RS_CUT)
          recs(:, k, m) = [igloo%recLen(STR(k), m), igloo%recSum(STR(k), m)]
        case (RS_OLD)
          recs(:, k, m) = [-2_I8, 0_I8]
        case (RS_RUN, RS_LOST)
          fname = recPath(igloo, m, STR(k), partBin)
          why = ''
          if (st == RS_LOST) then
            why = 'a step''s failed write could not be cut off'
          else
            inquire(file=fname, exist=there)
            if (.not. there) cycle
          endif
          if (len(why) == 0 .and. sync) then
            st = sync_path(fname)
            if (st /= 0) why = 'its sync failed (status '//i8text(int(st, I8))//')'
          endif
          if (len(why) == 0) then
            open(newunit=u, file=fname, status='old', access='stream', form='unformatted', action='read', iostat=st)
            if (st /= 0) then
              why = 'it cannot be read (status '//i8text(int(st, I8))//')'
            else
              inquire(unit=u, size=n)
              close(u)
              !> an end off the rows: a write the run did not see fail, or a cut from outside it
              if (.not. rec_at_row_end(fname, n, partBin)) why = 'its end is not a row''s end'
            endif
          endif
          if (len(why) == 0) then
            call rec_tail_sum(fname, n, crc, st)
            if (st /= 0) why = 'it cannot be read (status '//i8text(int(st, I8))//')'
          endif
          if (len(why) > 0) then
            recs(:, k, m) = [-2_I8, 0_I8]
            write(*,'(A)') ' [WARNING] '//fname//': its length at the save is unknown ('//why//'): '//path// &
              ' records none of it, and a run continued from it appends to the record as it stands'
          else
            recs(:, k, m) = [n, crc]
          endif
        end select
      enddo
    enddo
  end subroutine recordsAtSave


  !> An int64 as text.
  function i8text(n) result(t)
    integer(I8), intent(in) :: n
    character(len=:), allocatable :: t
    character(len=24) :: b
    write(b, '(I0)') n
    t = trim(b)
  end function i8text


  !> Block mode: a step's shards of one record (exit: keyed by ID; release: by site) into fname by the root, by (group,
  !  key) (the header lines once, when newFile; else appended), then every rank waits, so that its next inquire of
  !  fname sees the file. Collective: every rank receives the root's status (0: written; else the step's rows of every
  !  rank dropped, the root's warning) and the outcome of its dropStep (0, else a cut-back that failed). The step that
  !  begins the record replaces it whole, or keeps the previous file ([IGLOO-IO] atomic-output; false, or a link, pipe
  !  or device at fname: the file it wrote in place dropped, dropStep); the later steps append in place, a failed append
  !  cut back to the size before the merge.
  subroutine mergeStepShards(fname, idx, newFile, status)
    use IGLOO_IO,      only: merge_sorted_stream
    use IGLOO_records, only: partIndex
    use IGLOO_Mod_MPI, only: mpi_is_root, mpi_barrier_env, mpi_bcast_i4
    character(len=*), intent(in)  :: fname
    type(partIndex),  intent(in)  :: idx
    logical,          intent(in)  :: newFile
    integer,          intent(out) :: status(2)
    integer(I8) :: held
    logical :: touched
    status = 0
    if (mpi_is_root) then
      held = 0_I8
      !> the size of the closed file by its name, as settleRecords takes it
      if (.not. newFile) inquire(file=fname, size=held)
      call merge_sorted_stream(fname(1:len(fname)-4), idx, fname(len(fname)-3:), .not. newFile, status=status(1), &
                               touched=touched)
      if (status(1) /= 0 .and. touched) status(2) = dropStep(fname, newFile, held)
    endif
    call mpi_bcast_i4(status, 2)
    call mpi_barrier_env()
  end subroutine mergeStepShards

end module IGLOO_Mod_Step
