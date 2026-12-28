!> Block-mode driver (steady): a parent's role against IGLOO under an owner map, on a frozen gas.
!    blocksweep [--owner r1,r2,...] [--gas <file>] <mode>
!  modes: --setup-only           each rank prints its rank faces (block, face)
!         --dump-pin             each rank writes OUTPUT/pin-dump.rank<r>.txt: every inflow cell's block, face, m, n,
!                                mdotGas and uGasFace as hex words; per group nInjected, lastID, then every pinned
!                                parcel (time-accurate: every parcel in flight): ID, iInj, and pInj, vInj, dInj, tpInj,
!                                mdotInj, rngState as hex words, then (time-accurate) 'block' and its cell's block
!         --partner-check        the unowned blocks' gas poisoned with 1e30, the partner layers handed from the gas
!                                file and checked (checkPartnerSet), the ghost rings filled; each rank writes
!                                OUTPUT/ring.rank<r>.txt: every owned block's ring entries (index outside 1..N) as hex
!                                words; --ring-all: its interior too, and each entry's node position ('node' x y z)
!         --handover-selftest    rank r sends rank mod(r+k, P) a FULL packet of parcel 100 r + k, k = 0..P-1, and rank
!                                mod(r+1, P) three packets of parcels with the IDs 1, 0x7FF0000000000001 and
!                                0x7FF8000000000001; every packet must arrive bit for bit, in source-rank order; rank 0
!                                broadcasts those IDs' bits as doubles, which every rank must receive bit for bit;
!                                then a second round on the same outbox: every rank but the last sends rank d a
!                                packet of parcel 1000 + 10 r + d with src + d + 1 state words, the last rank
!                                sends nothing
!         --sweeps N             N x (reset_state, the partner layers at gas order 2, solve, writeout)
!         --no-partner           with --sweeps or --partner-check: no partner layers handed (the refusal legs)
!         --poison-layer2        with --partner-check: layer 2 handed as 1e30 (does the ring read it)
!         --reset-again          with --partner-check: after the check, reset_state(gas) and the check again, no
!                                layer handed in between (refused)
!         --shift-inj ID X       after setup_static: the pinned parcel ID's injection point moved to x = X (its y, z
!                                kept), outside its injection cell
!         --deposits             with --sweeps: depTally on; root writes OUTPUT/deposits-<s>.txt after sweep s
!                                (SWEEP s, then writeDeposits: every block's DEP lines; with the Eulerian moments on,
!                                writeEulTally: EULN and every family's and block's EUA lines)
!         --probe-deposits       with --sweeps: after sweep 1 root prints "deposits allocated: T|F"
!         --source-ranks         with --sweeps: after each solve every rank's own igloo%source against rank 0's, bit
!                                for bit; root prints "sweep <s> sources on every rank: <n> values, <d> differ"
!                                (d = -1: an array's size differs between the ranks)
!         --late-owner           setup_static, then set_block_owner (refused)
!         --bad-partner KIND     setup_static, then one set_partner_face call with one argument out of its range:
!                                block (beyond the mesh), owner (a block another rank owns), face (7), layer (3),
!                                species (density one species more), vcomp (velocity of 4 components), or density,
!                                velocity, temperature, mil, kl, gam, R (that array one cell longer than the face)
!         --gas-ramp M EPS       with --sweeps and --gas: sweep s <= M hands the gas with U times 1 + EPS (M + 1 - s),
!                                every later sweep the file's gas
!         --euler-at S on|off    with --sweeps: the Eulerian moments switched on or off from sweep S on (the
!                                public eulSwitch, set before that sweep's reset_state); root prints the switch
!         --births P             with --sweeps: before the first sweep, P passes, each birth_pass then one birth of
!                                material B in the middle cell of every block this rank owns, ascending (mass
!                                1e-5 (1 + b/10 + p/100) kg/s in block b of pass p, 5 m/s along x, 600 K, 20 um); a
!                                refused birth prints its reason
!         --births-only B        with --births: block B's births only
!         --births-no-repass     with --births: birth_pass before the first pass only
!         --births-extra-pass    with --births: rank 0 calls birth_pass once more before the first pass
!         --birth-base N         with --births: material B's births' IDs from N + 1 (its birthBase set to N)
!         --offer B              with --sweeps: before the first sweep, on the rank that owns block B only, material
!                                A offered 1e-8 kg/s to absorb in every cell of B with i + j + k even (at 10 m/s along
!                                x, 600 K) and asked 1e-9 kg/s to remove in every other cell of B; after each solve root
!                                prints per block the sums of the absorbed and removed mass and of the held mass
!                                (OFFERSUM <s> <b> <absorbed> <removed> <held>, or OFFERSUM <s> <b> none)
!         --offer-kind K         with --offer: both (default), offer (the offers only) or remove (the removals only)
!         --foreign-offer        with --sweeps: before the first sweep each rank offers material A mass and asks mass
!                                in cell (1,1,1) of the first block another rank owns, and prints both refusals and
!                                whether anything was posted (the offer and removal arrays, the flag)
!         --seg-start P          with --sweeps: after sweep 1 every arrival's hand-over count set to P (its
!                                continuation's segment to P - 1: the next sweep resumes it as its P-th piece), each
!                                rank printing how many it set; the count exists only in an arrival's continuation
!  --owner-rank R LIST: rank R takes the map LIST in place of --owner's (the ranks given different maps).
!  --no-owner-rank R: rank R calls no set_block_owner (one rank without a map).
!  --gas: the gas file, read by every rank (external_gas); required for the partner layers.
program blocksweep
  use, intrinsic :: iso_fortran_env, only: R8 => real64, I8 => int64
  use IGLOO_module,       only: obj_IGLOO, rankFaceCell, partnerCell
  use IGLOO_IO,           only: read_TECsolfile
  use IGLOO_Mod_MPI,      only: mpi_init_env, mpi_finalize_env, mpi_rank_, mpi_size_, mpi_abort_all, owns_block, &
                                mpi_barrier_env, &
                                mpi_bcast_r8_array, mpi_compare_root_r8_array
  use IGLOO_Mod_Handover, only: outbox, outbox_add, exchange_packets
  use IGLOO_Mod_Packet,   only: pack_parcel, unpack_parcel, packet_words, PK_FULL, PK_HEAD
  use IGLOO_particles,    only: obj_particle
  use IGLOO_data_block,   only: fillGhostPartners, writeDeposits, writeEulTally
  use IGLOO_variables,    only: ord2, timeAccurate, depTally
  use IGLOO_Mod_Exchange, only: add_birth_rate, birth_pass, material_id, add_absorption_rate, add_removal_rate, &
                                absorption_packet
  use Lib_ORION_data,     only: orion_data
  implicit none
  type(obj_IGLOO)    :: igloo
  type(orion_data)   :: gas, gas0
  character(len=512) :: arg, gasfile, mode
  integer, allocatable :: owner(:)
  integer :: na, k, nsw, s
  integer(I8) :: shiftID
  real(R8) :: shiftX
  logical :: haveGas, noPartner, poisonL2, resetAgain, ringAll, probe, ranksrc = .false.
  integer :: ownRank, noOwnRank, rampM, nBirthPass, birthOnly, birthBase0
  real(R8) :: rampEps
  logical :: noRepass, extraPass
  integer :: segStart, eulAt, offerBlock
  character(len=8) :: offerKind
  logical :: foreign
  logical :: eulOn
  character(len=512) :: ownList, badKind

  call mpi_init_env()
  gasfile = ''; mode = ''; nsw = 0; noPartner = .false.; shiftID = 0; shiftX = 0._R8; probe = .false.
  ownRank = -1; ownList = ''; badKind = ''; noOwnRank = -1; poisonL2 = .false.; resetAgain = .false.; ringAll = .false.
  rampM = 0; rampEps = 0._R8; nBirthPass = 0; birthOnly = 0; noRepass = .false.; extraPass = .false.; segStart = -1
  birthBase0 = -1
  eulAt = 0; eulOn = .false.; offerBlock = 0; offerKind = 'both'; foreign = .false.
  na = command_argument_count()
  k = 1
  do while (k <= na)
    call get_command_argument(k, arg)
    select case (trim(arg))
    case ('--owner')
      k = k + 1; call get_command_argument(k, arg); call parseOwner(trim(arg))
    case ('--gas')
      k = k + 1; call get_command_argument(k, gasfile)
    case ('--sweeps')
      k = k + 1; call get_command_argument(k, arg); read(arg, *) nsw; mode = '--sweeps'
    case ('--no-partner')
      noPartner = .true.
    case ('--deposits')
      depTally = .true.
    case ('--probe-deposits')
      probe = .true.
    case ('--source-ranks')
      ranksrc = .true.
    case ('--gas-ramp')
      k = k + 1; call get_command_argument(k, arg); read(arg, *) rampM
      k = k + 1; call get_command_argument(k, arg); read(arg, *) rampEps
    case ('--births')
      k = k + 1; call get_command_argument(k, arg); read(arg, *) nBirthPass
    case ('--offer-kind')
      k = k + 1; call get_command_argument(k, offerKind)
      if (all(offerKind /= ['both    ', 'offer   ', 'remove  '])) call mpi_abort_all('blocksweep: --offer-kind '// &
        trim(offerKind)//': both, offer or remove')
    case ('--foreign-offer')
      foreign = .true.
    case ('--offer')
      k = k + 1; call get_command_argument(k, arg); read(arg, *) offerBlock
    case ('--births-only')
      k = k + 1; call get_command_argument(k, arg); read(arg, *) birthOnly
    case ('--birth-base')
      k = k + 1; call get_command_argument(k, arg); read(arg, *) birthBase0
    case ('--seg-start')
      k = k + 1; call get_command_argument(k, arg); read(arg, *) segStart
    case ('--euler-at')
      k = k + 1; call get_command_argument(k, arg); read(arg, *) eulAt
      k = k + 1; call get_command_argument(k, arg)
      if (trim(arg) /= 'on' .and. trim(arg) /= 'off') call mpi_abort_all('blocksweep: --euler-at S on|off')
      eulOn = trim(arg) == 'on'
    case ('--births-no-repass')
      noRepass = .true.
    case ('--births-extra-pass')
      extraPass = .true.
    case ('--poison-layer2')
      poisonL2 = .true.
    case ('--reset-again')
      resetAgain = .true.
    case ('--ring-all')
      ringAll = .true.
    case ('--no-owner-rank')
      k = k + 1; call get_command_argument(k, arg); read(arg, *) noOwnRank
    case ('--shift-inj')
      k = k + 1; call get_command_argument(k, arg); read(arg, *) shiftID
      k = k + 1; call get_command_argument(k, arg); read(arg, *) shiftX
    case ('--owner-rank')
      k = k + 1; call get_command_argument(k, arg); read(arg, *) ownRank
      k = k + 1; call get_command_argument(k, ownList)
    case ('--bad-partner')
      k = k + 1; call get_command_argument(k, badKind); mode = '--bad-partner'
    case ('--setup-only', '--dump-pin', '--partner-check', '--handover-selftest', '--late-owner')
      mode = arg
    case default
      call mpi_abort_all('blocksweep: unknown argument '//trim(arg))
    end select
    k = k + 1
  enddo
  if (len_trim(mode) == 0) call mpi_abort_all('blocksweep: no mode')

  if (trim(mode) == '--handover-selftest') then
    write(*,'(A,I0)') ' [blocksweep] MPI ranks = ', mpi_size_
    call selftest()
    call mpi_finalize_env()
    stop
  endif

  if (ownRank == mpi_rank_) then
    if (allocated(owner)) deallocate(owner)
    call parseOwner(trim(ownList))
  endif
  if (allocated(owner) .and. trim(mode) /= '--late-owner' .and. noOwnRank /= mpi_rank_) &
    call igloo%set_block_owner(owner)
  haveGas = len_trim(gasfile) > 0
  if (haveGas) then
    call read_TECsolfile(trim(gasfile), gas)
    call igloo%setup_static(gas)
  else
    call igloo%setup_static()
  endif
  write(*,'(A,I0,A)') ' [blocksweep] rank ', mpi_rank_, ': set-up done'
  flush(6)
  call mpi_barrier_env()   !> every rank's line out before a refusal of the next call aborts them
  if (shiftID > 0) call shiftInj()

  select case (trim(mode))
  case ('--setup-only')
    call printRankFaces()
  case ('--late-owner')
    call igloo%set_block_owner(owner)
    write(*,'(A,I0,A)') ' [blocksweep] rank ', mpi_rank_, ': set_block_owner after setup_static returned'
  case ('--bad-partner')
    call badPartner(trim(badKind))
  case ('--dump-pin')
    call dumpPin()
  case ('--partner-check')
    if (.not. haveGas) call mpi_abort_all('blocksweep: --partner-check needs --gas')
    call igloo%reset_state(gas)
    call poison()
    if (.not. noPartner) call handPartners()
    call igloo%checkPartnerSet()
    if (resetAgain) then
      write(*,'(A,I0,A)') ' [blocksweep] rank ', mpi_rank_, ': partner check passed'
      flush(6)
      call igloo%reset_state(gas)
      call igloo%checkPartnerSet()
      write(*,'(A,I0,A)') ' [blocksweep] rank ', mpi_rank_, ': partner check after a second reset returned'
    endif
    do s = 1, size(igloo%gasblock)
      call igloo%gasblock(s)%fillGhostGradient(igloo%geoblock(s))
    enddo
    call fillGhostPartners(igloo%gasblock, igloo%geoblock)
    call dumpRings()
  case ('--sweeps')
    if (ord2 .and. size(igloo%rank_faces(), 2) > 0 .and. .not. haveGas .and. .not. noPartner) &
      call mpi_abort_all('blocksweep: the partner layers need --gas')
    if (rampM > 0 .and. .not. haveGas) call mpi_abort_all('blocksweep: --gas-ramp needs --gas')
    if (rampM > 0) gas0 = gas
    if (nBirthPass > 0) call addBirths()
    if (offerBlock > 0) call addOffers()
    if (foreign) call foreignOffers()
    do s = 1, nsw
      if (rampM > 0) call rampGas(s)
      if (eulAt > 0 .and. s == eulAt) then
        igloo%eulSwitch = eulOn
        if (mpi_rank_ == 0) write(*,'(A,I0,A,L1)') ' [blocksweep] sweep ', s, ': Eulerian moments ', eulOn
      endif
      if (haveGas) then
        call igloo%reset_state(gas)
      else
        call igloo%reset_state()
      endif
      if (ord2 .and. .not. noPartner) call handPartners()
      call igloo%solve()
      if (offerBlock > 0) call offerSums(s)
      if (ranksrc) call sourceRanks(s)
      call igloo%writeout()
      if (depTally) call dumpDeposits(s)
      if (probe .and. s == 1 .and. mpi_rank_ == 0) write(*,'(A,L1)') ' [blocksweep] deposits allocated: ', &
        any([(allocated(igloo%source(k)%depN), k = 1, size(igloo%source))])
      if (segStart >= 1 .and. s == 1) call presetSegments()
    enddo
  end select
  call mpi_finalize_env()

contains

  !> --seg-start: every arrival of this rank resumes in the next sweep as its segStart-th piece.
  subroutine presetSegments()
    integer :: m, g, a, n
    n = 0
    if (allocated(igloo%arrivals)) then
      do g = 1, size(igloo%arrivals, 2)
        do m = 1, size(igloo%arrivals, 1)
          do a = 1, igloo%arrivals(m, g)%n
            igloo%arrivals(m, g)%cont(a)%segment = segStart - 1
            n = n + 1
          enddo
        enddo
      enddo
    endif
    write(*,'(A,I0,A,I0,A,I0)') ' [blocksweep] rank ', mpi_rank_, ': hand-over count set to ', segStart, &
      ' on arrivals: ', n
  end subroutine presetSegments

  !> The gas of sweep s: the file's, its U times 1 + rampEps (rampM + 1 - s) while s <= rampM.
  subroutine rampGas(sw)
    integer, intent(in) :: sw
    integer :: b, v, iu
    real(R8) :: f
    iu = 0
    do v = 4, size(gas%varnames)
      if (trim(adjustl(gas%varnames(v))) == 'U') iu = v - 3
    enddo
    if (iu == 0) call mpi_abort_all('blocksweep: --gas-ramp: the gas holds no U')
    f = 1._R8
    if (sw <= rampM) f = 1._R8 + rampEps*real(rampM + 1 - sw, R8)
    do b = 1, size(gas%block)
      gas%block(b)%vars(iu, :, :, :) = gas0%block(b)%vars(iu, :, :, :)*f
    enddo
    if (mpi_rank_ == 0 .and. sw <= rampM) write(*,'(A,I0,A,ES12.5)') ' [blocksweep] sweep ', sw, ': gas U times ', f
  end subroutine rampGas

  !> --offer: material A's offers and removals in block offerBlock, on its owner only (see the header).
  subroutine addOffers()
    character(len=:), allocatable :: why
    integer :: i, j, kk, iA, n
    if (.not. owns_block(offerBlock)) return
    iA = material_id(igloo, 'A')
    n = 0
    associate(g => igloo%geoblock(offerBlock))
    do kk = 1, g%Nz; do j = 1, g%Ny; do i = 1, g%Nx
      why = ''
      if (mod(i + j + kk, 2) == 0) then
        if (offerKind /= 'remove') call add_absorption_rate(igloo, iA, offerBlock, i, j, kk, &
                                 absorption_packet(igloo, iA, 1.e-8_R8, [10._R8, 0._R8, 0._R8], 600._R8), why)
      else
        if (offerKind /= 'offer') call add_removal_rate(igloo, iA, offerBlock, i, j, kk, 1.e-9_R8, why)
      endif
      if (len(why) > 0) call mpi_abort_all('blocksweep: --offer refused: '//why)
      n = n + 1
    enddo; enddo; enddo
    end associate
    write(*,'(A,I0,A,I0,A,I0)') ' [blocksweep] rank ', mpi_rank_, ': offers and removals in block ', offerBlock, &
      ': ', n
  end subroutine addOffers

  !> --foreign-offer: an offer and a removal in another rank's block, the refusals printed (see the header).
  subroutine foreignOffers()
    use IGLOO_variables, only: absColumns
    character(len=:), allocatable :: why
    integer :: b, c, iA
    b = 0
    do c = size(igloo%geoblock), 1, -1
      if (.not. owns_block(c)) b = c
    enddo
    if (b == 0) then
      write(*,'(A,I0,A)') ' [blocksweep] rank ', mpi_rank_, ': no block of another rank'
      return
    endif
    iA = material_id(igloo, 'A')
    call add_absorption_rate(igloo, iA, b, 1, 1, 1, &
                             absorption_packet(igloo, iA, 1.e-8_R8, [10._R8, 0._R8, 0._R8], 600._R8), why)
    write(*,'(A,I0,A,I0,2A)') ' [blocksweep] rank ', mpi_rank_, ': offer in block ', b, ': ', why
    call add_removal_rate(igloo, iA, b, 1, 1, 1, 1.e-9_R8, why)
    write(*,'(A,I0,A,I0,2A)') ' [blocksweep] rank ', mpi_rank_, ': removal in block ', b, ': ', why
    write(*,'(A,I0,A,3(1X,L1))') ' [blocksweep] rank ', mpi_rank_, ': posted after the refusals:', &
      any([(allocated(igloo%source(c)%offered), c = 1, size(igloo%source))]), &
      any([(allocated(igloo%source(c)%asked), c = 1, size(igloo%source))]), absColumns
  end subroutine foreignOffers

  !> --offer: root prints per block the sums of the absorbed and removed mass and of the held mass after sweep sw.
  subroutine offerSums(sw)
    integer, intent(in) :: sw
    integer :: b
    if (mpi_rank_ /= 0) return
    do b = 1, size(igloo%source)
      associate(src => igloo%source(b))
      if (allocated(src%absorbed)) then
        write(*,'(A,2(1X,I0),3(1X,ES24.16E3))') ' OFFERSUM', sw, b, sum(src%absorbed(1,:,:,:,:)), &
          sum(src%removed(1,:,:,:,:)), sum(src%held)
      else
        write(*,'(A,2(1X,I0),A)') ' OFFERSUM', sw, b, ' none'
      endif
      end associate
    enddo
  end subroutine offerSums

  !> The births of --births (see the header).
  subroutine addBirths()
    character(len=:), allocatable :: why
    integer :: p, b, iB
    iB = material_id(igloo, 'B')
    if (birthBase0 >= 0) igloo%material(iB)%birthBase = birthBase0
    if (extraPass .and. mpi_rank_ == 0) call birth_pass(igloo)
    do p = 1, nBirthPass
      if (p == 1 .or. .not. noRepass) call birth_pass(igloo)
      do b = 1, size(igloo%geoblock)
        if (.not. owns_block(b) .or. (birthOnly > 0 .and. b /= birthOnly)) cycle
        associate(g => igloo%geoblock(b))
        call add_birth_rate(igloo, iB, b, (g%Nx + 1)/2, (g%Ny + 1)/2, (g%Nz + 1)/2, &
                            1.e-5_R8*(1._R8 + 0.1_R8*b + 0.01_R8*p), [5._R8, 0._R8, 0._R8], 600._R8, 20.e-6_R8, why)
        end associate
        if (len(why) > 0) write(*,'(A,I0,A,I0,A,I0,A)') ' [blocksweep] rank ', mpi_rank_, ': birth of block ', b, &
          ' in pass ', p, ' refused: '//why
      enddo
    enddo
    flush(6)
  end subroutine addBirths

  !> Every rank's own igloo%source (mass rows, momentum, energy) against rank 0's, bit for bit; root prints the values
  !  compared and how many differ (-1: an array's size differs between the ranks).
  subroutine sourceRanks(sw)
    integer, intent(in) :: sw
    real(R8) :: none(1)
    integer :: b, nv, nd, d
    nv = 0; nd = 0
    none = 0._R8
    do b = 1, size(igloo%source)
      if (allocated(igloo%source(b)%sourceMass)) then
        call mpi_compare_root_r8_array(igloo%source(b)%sourceMass, size(igloo%source(b)%sourceMass), d)
        nv = nv + size(igloo%source(b)%sourceMass)
      else
        call mpi_compare_root_r8_array(none, 0, d)
      endif
      nd = merge(-1, nd + d, nd < 0 .or. d < 0)
      if (allocated(igloo%source(b)%sourceMom)) then
        call mpi_compare_root_r8_array(igloo%source(b)%sourceMom, size(igloo%source(b)%sourceMom), d)
        nv = nv + size(igloo%source(b)%sourceMom)
      else
        call mpi_compare_root_r8_array(none, 0, d)
      endif
      nd = merge(-1, nd + d, nd < 0 .or. d < 0)
      if (allocated(igloo%source(b)%sourceEn)) then
        call mpi_compare_root_r8_array(igloo%source(b)%sourceEn, size(igloo%source(b)%sourceEn), d)
        nv = nv + size(igloo%source(b)%sourceEn)
      else
        call mpi_compare_root_r8_array(none, 0, d)
      endif
      nd = merge(-1, nd + d, nd < 0 .or. d < 0)
    enddo
    if (mpi_rank_ == 0) write(*,'(A,I0,A,I0,A,I0,A)') ' [blocksweep] sweep ', sw, ' sources on every rank: ', nv, &
      ' values, ', nd, ' differ'
  end subroutine sourceRanks

  !> depTally: root writes OUTPUT/deposits-<sw>.txt, SWEEP sw and every block's deposit cells (writeDeposits).
  subroutine dumpDeposits(sw)
    integer, intent(in) :: sw
    character(len=64) :: fn
    integer :: lu
    if (mpi_rank_ /= 0) return
    write(fn, '(A,I0,A)') 'OUTPUT/deposits-', sw, '.txt'
    open(newunit=lu, file=trim(fn), status='replace', action='write')
    write(lu, '(A,I0)') 'SWEEP ', sw
    call writeDeposits(igloo%source, lu)
    call writeEulTally(lu)
    close(lu)
  end subroutine dumpDeposits

  !> The pinned parcel shiftID's injection point to x = shiftX (every rank alike; reset_state keeps pInj).
  subroutine shiftInj()
    integer :: m, g, ip, nfound
    nfound = 0
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        do ip = 1, igloo%material(m)%group(g)%nparticles
          if (igloo%material(m)%group(g)%particle(ip)%ID /= shiftID) cycle
          igloo%material(m)%group(g)%particle(ip)%pInj(1) = shiftX
          nfound = nfound + 1
        enddo
      enddo
    enddo
    if (nfound /= 1) call mpi_abort_all('blocksweep: --shift-inj: no single pinned parcel of that ID')
    if (mpi_rank_ == 0) write(*,'(A,I0,A,ES24.16E3)') ' [blocksweep] shifted the injection point of parcel ', &
      shiftID, ' to x = ', shiftX
  end subroutine shiftInj


  subroutine parseOwner(list)
    character(len=*), intent(in) :: list
    integer :: n, i, p0
    n = 1
    do i = 1, len(list)
      if (list(i:i) == ',') n = n + 1
    enddo
    allocate(owner(n))
    p0 = 1; n = 0
    do i = 1, len(list) + 1
      if (i > len(list)) then
        n = n + 1; read(list(p0:), *) owner(n)
      elseif (list(i:i) == ',') then
        n = n + 1; read(list(p0:i-1), *) owner(n); p0 = i + 1
      endif
    enddo
  end subroutine parseOwner

  subroutine printRankFaces()
    integer, allocatable :: rf(:,:)
    integer :: j
    rf = igloo%rank_faces()
    do j = 1, size(rf, 2)
      write(*,'(A,I0,A,I0,A,I0)') ' [blocksweep] rank ', mpi_rank_, ' rank face: block ', rf(1, j), ' face ', rf(2, j)
    enddo
  end subroutine printRankFaces

  !> One set_partner_face call with the argument KIND out of its range, the others valid (the first rank face).
  subroutine badPartner(kind)
    character(len=*), intent(in) :: kind
    integer, allocatable :: rf(:,:)
    real(R8), allocatable :: den(:,:,:), vel(:,:,:), tt(:,:), ml(:,:), kk(:,:), gm(:,:), rr(:,:)
    integer :: b, f, layer, nm, nn, j, ns, vc, e(7), en(7)
    rf = igloo%rank_faces()
    if (size(rf, 2) == 0) call mpi_abort_all('blocksweep: --bad-partner needs a rank face (gas order 2, a map)')
    b = rf(1, 1); f = rf(2, 1); layer = 1
    nm = igloo%geoblock(b)%face(f)%Nm; nn = igloo%geoblock(b)%face(f)%Nn
    select case (kind)
    case ('block');  b = size(igloo%geoblock) + 1
    case ('owner')
      do j = 1, size(igloo%geoblock)
        if (.not. owns_block(j)) b = j
      enddo
      f = 1; nm = igloo%geoblock(b)%face(1)%Nm; nn = igloo%geoblock(b)%face(1)%Nn
    case ('face');   f = 7
    case ('layer');  layer = 3
    case ('species', 'vcomp', 'density', 'velocity', 'temperature', 'mil', 'kl', 'gam', 'R')
    case ('density-n', 'velocity-n', 'temperature-n', 'mil-n', 'kl-n', 'gam-n', 'R-n')
    case default
      call mpi_abort_all('blocksweep: --bad-partner block|owner|face|layer|species|vcomp|density|velocity|'// &
                         'temperature|mil|kl|gam|R, or an array name with -n')
    end select
    !> the extents along m (e) and n (en) of density, velocity, temperature, mil, kl, gam, R: one cell more for the
    !  array named (along n for a name ending in -n)
    e = nm; en = nn
    ns = size(igloo%gasblock(1)%density, 1); vc = 3
    select case (kind)
    case ('species');     ns = ns + 1
    case ('vcomp');       vc = 4
    case ('density');     e(1) = nm + 1
    case ('velocity');    e(2) = nm + 1
    case ('temperature'); e(3) = nm + 1
    case ('mil');         e(4) = nm + 1
    case ('kl');          e(5) = nm + 1
    case ('gam');         e(6) = nm + 1
    case ('R');           e(7) = nm + 1
    case ('density-n');     en(1) = nn + 1
    case ('velocity-n');    en(2) = nn + 1
    case ('temperature-n'); en(3) = nn + 1
    case ('mil-n');         en(4) = nn + 1
    case ('kl-n');          en(5) = nn + 1
    case ('gam-n');         en(6) = nn + 1
    case ('R-n');           en(7) = nn + 1
    end select
    allocate(den(ns, e(1), en(1)), vel(vc, e(2), en(2)), tt(e(3), en(3)), ml(e(4), en(4)), kk(e(5), en(5)), &
             gm(e(6), en(6)), rr(e(7), en(7)))
    den = 1._R8; vel = 0._R8; tt = 1._R8; ml = 1._R8; kk = 1._R8; gm = 1._R8; rr = 1._R8
    call igloo%set_partner_face(b, f, layer, den, vel, tt, ml, kk, gm, rr)
    write(*,'(A,I0,A)') ' [blocksweep] rank ', mpi_rank_, ': set_partner_face '//kind//' returned'
  end subroutine badPartner

  !> n as text.
  function itoa(n) result(t)
    integer, intent(in) :: n
    character(len=12) :: t
    write(t, '(I0)') n
  end function itoa

  !> The 64 bits of x as 16 hex digits.
  function hx(x) result(t)
    real(R8), intent(in) :: x
    character(len=16) :: t
    write(t, '(Z16.16)') transfer(x, 0_I8)
  end function hx

  subroutine dumpPin()
    character(len=64) :: fn
    integer :: u, m, g, ip, c, b, f, n, mm
    write(fn, '(A,I0,A)') 'OUTPUT/pin-dump.rank', mpi_rank_, '.txt'
    open(newunit=u, file=trim(fn), status='replace', action='write')
    do b = 1, size(igloo%geoblock)
      do f = 1, 6
        do n = 1, igloo%geoblock(b)%face(f)%Nn
          do mm = 1, igloo%geoblock(b)%face(f)%Nm
            associate(cell => igloo%geoblock(b)%face(f)%cell(mm, n))
            select case (cell%bcdef)
            case (401:403, 411, 413)
              write(u, '(A,4(1X,I0),*(1X,A))') 'inflow', b, f, mm, n, hx(cell%mdotGas), (hx(cell%uGasFace(c)), c = 1, 3)
            end select
            end associate
          enddo
        enddo
      enddo
    enddo
    do m = 1, size(igloo%material)
      do g = 1, igloo%material(m)%ngroups
        associate(gr => igloo%material(m)%group(g))
        write(u, '(A,3(1X,I0),1X,I0)') 'group', m, g, gr%nInjected, gr%lastID
        do ip = 1, merge(gr%nactive, gr%nparticles, timeAccurate)
          associate(p => gr%particle(ip))
          if (timeAccurate .and. p%time < 0._R8) cycle
          if (timeAccurate) then
            write(u, '(I0,4(1X,I0),*(1X,A))') p%ID, p%iInj, (hx(p%pInj(c)), c = 1, 3), (hx(p%vInj(c)), c = 1, 3), &
              hx(p%dInj), hx(p%tpInj), hx(p%mdotInj), hx(transfer(p%rngState, 0._R8)), 'block', trim(itoa(p%i(1)))
          else
            write(u, '(I0,4(1X,I0),*(1X,A))') p%ID, p%iInj, (hx(p%pInj(c)), c = 1, 3), (hx(p%vInj(c)), c = 1, 3), &
              hx(p%dInj), hx(p%tpInj), hx(p%mdotInj), hx(transfer(p%rngState, 0._R8))
          endif
          end associate
        enddo
        end associate
      enddo
    enddo
    close(u)
  end subroutine dumpPin

  !> The gas of every block another rank owns: 1e30 (finite, so 0*1e30 = 0 leaves no trace; a NaN would).
  subroutine poison()
    integer :: b
    do b = 1, size(igloo%gasblock)
      if (owns_block(b)) cycle
      associate(gb => igloo%gasblock(b))
      gb%density = 1.e30_R8; gb%velocity = 1.e30_R8; gb%temperature = 1.e30_R8
      gb%mil = 1.e30_R8; gb%kl = 1.e30_R8; gb%gam = 1.e30_R8; gb%R = 1.e30_R8
      end associate
    enddo
  end subroutine poison

  !> Every rank face's two partner layers from the gas file, with import_gas's name binding (src/lib/allocation.f90).
  subroutine handPartners()
    integer, allocatable :: rf(:,:)
    real(R8), allocatable :: den(:,:,:), vel(:,:,:), tt(:,:), ml(:,:), kk(:,:), gm(:,:), rr(:,:)
    integer :: j, b, f, layer, m, n, c(3), pb, v, sp, ns
    character(len=64) :: vn
    logical :: rDone
    rf = igloo%rank_faces()
    ns = 0
    do v = 1, size(gas%varnames)
      vn = adjustl(gas%varnames(v))
      if (index(vn, 'Roi(') > 0 .or. index(vn, 'rho(') > 0) ns = ns + 1
    enddo
    do j = 1, size(rf, 2)
      b = rf(1, j); f = rf(2, j)
      associate(face => igloo%geoblock(b)%face(f))
      do layer = 1, 2
        allocate(den(ns, face%Nm, face%Nn), vel(3, face%Nm, face%Nn), tt(face%Nm, face%Nn), ml(face%Nm, face%Nn), &
                 kk(face%Nm, face%Nn), gm(face%Nm, face%Nn), rr(face%Nm, face%Nn))
        den = 0._R8; vel = 0._R8; tt = 0._R8; ml = 0._R8; kk = 0._R8; gm = 0._R8; rr = 0._R8
        do n = 1, face%Nn
          do m = 1, face%Nm
            if (.not. rankFaceCell(face%cell(m, n))) cycle
            pb = face%cell(m, n)%connection(1)
            c = partnerCell(igloo%geoblock(pb), face%cell(m, n), layer)
            sp = 0; rDone = .false.
            do v = 4, size(gas%varnames)
              vn = adjustl(gas%varnames(v))
              associate(x => gas%block(pb)%vars(v-3, c(1), c(2), c(3)))
              if (index(vn, 'Roi(') > 0 .or. index(vn, 'rho(') > 0) then
                sp = sp + 1; den(sp, m, n) = x
              endif
              select case (trim(vn))
              case ('U', 'u'); vel(1, m, n) = x
              case ('V', 'v'); vel(2, m, n) = x
              case ('W', 'w'); vel(3, m, n) = x
              case ('T'); tt(m, n) = x
              case ('MIL', 'mil'); ml(m, n) = x
              case ('KL', 'kl'); kk(m, n) = x
              case ('GAM', 'gam'); gm(m, n) = x
              case ('R', 'r')
                if (.not. rDone) rr(m, n) = x
                rDone = .true.
              end select
              end associate
            enddo
          enddo
        enddo
        if (poisonL2 .and. layer == 2) then
          den = 1.e30_R8; vel = 1.e30_R8; tt = 1.e30_R8; ml = 1.e30_R8; kk = 1.e30_R8; gm = 1.e30_R8; rr = 1.e30_R8
        endif
        call igloo%set_partner_face(b, f, layer, den, vel, tt, ml, kk, gm, rr)
        deallocate(den, vel, tt, ml, kk, gm, rr)
      enddo
      end associate
    enddo
  end subroutine handPartners

  !> Every owned block's ghost ring (the entries with an index outside 1..N), variable by variable, as hex words.
  subroutine dumpRings()
    character(len=64) :: fn
    integer :: u, b, i, j, k, sp
    write(fn, '(A,I0,A)') 'OUTPUT/ring.rank', mpi_rank_, '.txt'
    open(newunit=u, file=trim(fn), status='replace', action='write')
    do b = 1, size(igloo%gasblock)
      if (.not. owns_block(b)) cycle
      associate(gb => igloo%gasblock(b))
      do k = lbound(gb%temperature, 3), ubound(gb%temperature, 3)
        do j = lbound(gb%temperature, 2), ubound(gb%temperature, 2)
          do i = lbound(gb%temperature, 1), ubound(gb%temperature, 1)
            if (i >= 1 .and. i <= gb%Nx .and. j >= 1 .and. j <= gb%Ny .and. k >= 1 .and. k <= gb%Nz .and. &
                .not. ringAll) cycle
            write(u, '(4(I0,1X),*(A,1X))', advance='no') b, i, j, k, &
              (hx(gb%density(sp, i, j, k)), sp = 1, size(gb%density, 1)), &
              hx(gb%velocity(1, i, j, k)), hx(gb%velocity(2, i, j, k)), hx(gb%velocity(3, i, j, k)), &
              hx(gb%temperature(i, j, k)), hx(gb%mil(i, j, k)), hx(gb%kl(i, j, k)), hx(gb%gam(i, j, k)), &
              hx(gb%R(i, j, k))
            !> --ring-all: the node position too, where the block has a node
            if (ringAll .and. k >= lbound(gb%node, 4) .and. k <= ubound(gb%node, 4)) &
              write(u, '(A,3(1X,A))', advance='no') 'node', hx(gb%node(1, i, j, k)), hx(gb%node(2, i, j, k)), &
                                                    hx(gb%node(3, i, j, k))
            write(u, '(A)') ''
          enddo
        enddo
      enddo
      end associate
    enddo
    close(u)
  end subroutine dumpRings

  !> The hand-over round of mpi-handover; the odd IDs (a subnormal, a signalling and a quiet NaN bit pattern) as
  !  int64 packet words and as doubles.
  subroutine selftest()
    integer(I8), parameter :: ODD(3) = [1_I8, 9218868437227405313_I8, 9221120237041090561_I8]
    type(outbox) :: ob
    type(obj_particle) :: p
    integer(I8), allocatable :: pk(:), rw(:), ids(:)
    real(R8) :: dv(3)
    integer :: kk, nr, pos, nw, src, nbad, q, ne, ne2
    nbad = 0
    !> every component of p defined (zero words past the header and the sizes): a packet carries no undefined bits
    nw = packet_words(p, PK_FULL); allocate(pk(nw)); call pack_parcel(p, 1, 1, PK_FULL, pk)
    pk(PK_HEAD+4:) = 0_I8
    call unpack_parcel(pk, p); deallocate(pk)
    do kk = 0, mpi_size_ - 1
      p%ID = 100_I8*mpi_rank_ + kk
      nw = packet_words(p, PK_FULL); allocate(pk(nw)); call pack_parcel(p, 1, 1, PK_FULL, pk)
      call outbox_add(ob, pk, mod(mpi_rank_ + kk, mpi_size_)); deallocate(pk)
    enddo
    do q = 1, 3
      p%ID = ODD(q)
      nw = packet_words(p, PK_FULL); allocate(pk(nw)); call pack_parcel(p, 1, 1, PK_FULL, pk)
      call outbox_add(ob, pk, mod(mpi_rank_ + 1, mpi_size_)); deallocate(pk)
    enddo
    call exchange_packets(ob, rw, nr)
    !> expected, in source-rank order: from rank src its parcel 100 src + mod(r - src, P), then its three odd IDs if
    !  mod(src + 1, P) = r
    allocate(ids(4*mpi_size_)); ne = 0
    do src = 0, mpi_size_ - 1
      ne = ne + 1; ids(ne) = 100_I8*src + modulo(mpi_rank_ - src, mpi_size_)
      if (mod(src + 1, mpi_size_) == mpi_rank_) then
        ids(ne+1:ne+3) = ODD; ne = ne + 3
      endif
    enddo
    pos = 0
    do q = 1, ne
      p%ID = ids(q)
      nw = packet_words(p, PK_FULL); allocate(pk(nw)); call pack_parcel(p, 1, 1, PK_FULL, pk)
      if (pos + nw > nr) then
        nbad = nbad + 1
      elseif (any(rw(pos+1:pos+nw) /= pk)) then
        nbad = nbad + 1
      endif
      pos = pos + nw; deallocate(pk)
    enddo
    if (pos /= nr) nbad = nbad + 1
    dv = transfer(ODD, 0._R8, 3)
    if (mpi_rank_ /= 0) dv = 0._R8
    call mpi_bcast_r8_array(dv, 3, 0)
    if (any(transfer(dv, 0_I8, 3) /= ODD)) nbad = nbad + 1
    !> round 2: one silent rank, packets of unequal lengths, the outbox the first round emptied
    if (mpi_rank_ < mpi_size_ - 1) then
      do kk = 0, mpi_size_ - 1
        call sizedParcel(p, mpi_rank_, kk)
        nw = packet_words(p, PK_FULL); allocate(pk(nw)); call pack_parcel(p, 1, 1, PK_FULL, pk)
        call outbox_add(ob, pk, kk); deallocate(pk)
      enddo
    endif
    call exchange_packets(ob, rw, nr)
    pos = 0; ne2 = 0
    do src = 0, mpi_size_ - 2
      call sizedParcel(p, src, mpi_rank_)
      nw = packet_words(p, PK_FULL); allocate(pk(nw)); call pack_parcel(p, 1, 1, PK_FULL, pk)
      if (pos + nw > nr) then
        nbad = nbad + 1
      elseif (any(rw(pos+1:pos+nw) /= pk)) then
        nbad = nbad + 1
      endif
      pos = pos + nw; ne2 = ne2 + 1; deallocate(pk)
    enddo
    if (pos /= nr) nbad = nbad + 1
    if (nbad > 0) then
      write(*,'(A,I0,A,I0,A)') '[FAIL] blocksweep handover-selftest: rank ', mpi_rank_, ', ', nbad, ' mismatch(es)'
      call mpi_abort_all('blocksweep: handover-selftest failed')
    endif
    write(*,'(A,I0,A,I0,A,I0,A)') '[PASS] blocksweep handover-selftest: rank ', mpi_rank_, ', ', ne, &
      ' packets bit for bit, the odd IDs as doubles too; round 2: ', ne2, ' packets of unequal lengths'
  end subroutine selftest

  !> Round 2's parcel from src to dst: ID 1000 + 10 src + dst, src + dst + 1 state words.
  subroutine sizedParcel(p, src, dst)
    type(obj_particle), intent(inout) :: p
    integer, intent(in) :: src, dst
    integer :: j
    p%ID = 1000_I8 + 10_I8*src + dst
    if (allocated(p%stateVar)) deallocate(p%stateVar)
    allocate(p%stateVar(src + dst + 1))
    p%stateVar = [(0.5_R8*j + src, j = 1, src + dst + 1)]
  end subroutine sizedParcel

end program blocksweep
