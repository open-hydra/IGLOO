!> The parcel population of a time-accurate run: its slots, the conserved state of a parcel and the population file
!  (text for an initial condition, binary for a restart; one reader for both).
module IGLOO_Mod_Population
  use, intrinsic :: iso_fortran_env, only: R8 => real64, I4 => int32, I8 => int64
  use IGLOO_Mod_FileClose, only: close_output
  implicit none
  private
  public :: takeSlot, primFromCons, consFromPrim, readPopulation, writePopulation, loadPopulation, keepOwned
  public :: resetSites, siteClocks, basesAtLast

  !> The binary file's first bytes and layout versions (2: the wall window after the slots; 3: birth records and sites;
  !  4: 64-bit IDs, the birth records, the parts word, the sites with each group's ID base; 3 is read, not written)
  character(len=8), parameter :: POP_MAGIC = 'IGLOOPOP', WIN_MAGIC = 'IGLOOWIN', INJ_MAGIC = 'IGLOOINJ'
  !> Version 4's section of the records (bit 4 of the parts word): per material, the exit then the release record
  character(len=8), parameter :: REC_MAGIC = 'IGLOOREC'
  integer(I4),      parameter :: POP_VERSION = 1_I4, POP_WALL_VERSION = 2_I4, POP_INJ_VERSION = 3_I4, &
                                 POP_ID64_VERSION = 4_I4

contains

  !> The first free slot of gr from its hint, else a new one after the last, set up for the group (serial: setupRHS).
  subroutine takeSlot(gr, ip)
    use IGLOO_data_phases, only: obj_group
    use IGLOO_particles,   only: obj_particle
    type(obj_group), intent(inout) :: gr
    integer,         intent(out)   :: ip
    type(obj_particle), allocatable :: tmp(:)
    integer :: n

    do ip = max(gr%freeHint, 1), gr%nactive
      if (gr%particle(ip)%time < 0._R8) exit
    enddo
    if (ip > gr%nactive) then
      ip = gr%nactive + 1
      if (.not. allocated(gr%particle)) allocate(gr%particle(0))
      if (ip > size(gr%particle)) then
        n = max(2*size(gr%particle), ip, 16)
        allocate(tmp(n))
        tmp(1:gr%nactive) = gr%particle(1:gr%nactive)
        call move_alloc(tmp, gr%particle)
        gr%particle(gr%nactive+1:)%time = -1._R8   !> grown slots are free (the type's default time 0 is live)
      endif
      gr%nactive = ip
    endif
    call gr%setup_particleODE(ip, ip)
    call gr%assign_group2particle(ip, ip)
    gr%freeHint = ip + 1
  end subroutine takeSlot


  !> Every site of the groups at its start (no pending mass, no release, its release clock t) and nothing released.
  subroutine resetSites(material, t)
    use IGLOO_data_phases, only: obj_material
    type(obj_material), intent(inout) :: material(:)
    real(R8),           intent(in)    :: t
    integer :: m, g, s

    do m = 1, size(material)
      material(m)%relMass = 0._R8
      material(m)%relMom  = 0._R8
      material(m)%relEn   = 0._R8
      if (.not. allocated(material(m)%group)) cycle
      do g = 1, size(material(m)%group)
        if (.not. allocated(material(m)%group(g)%site)) cycle
        do s = 1, size(material(m)%group(g)%site)
          material(m)%group(g)%site(s)%pending   = 0._R8
          material(m)%group(g)%site(s)%tLast     = t
          material(m)%group(g)%site(s)%nReleased = 0
        enddo
      enddo
    enddo
  end subroutine resetSites


  !> Every site's release clock at t (the run's clock when it starts).
  subroutine siteClocks(material, t)
    use IGLOO_data_phases, only: obj_material
    type(obj_material), intent(inout) :: material(:)
    real(R8),           intent(in)    :: t
    integer :: m, g, s

    do m = 1, size(material)
      if (.not. allocated(material(m)%group)) cycle
      do g = 1, size(material(m)%group)
        if (.not. allocated(material(m)%group(g)%site)) cycle
        do s = 1, size(material(m)%group(g)%site)
          material(m)%group(g)%site(s)%tLast = t
        enddo
      enddo
    enddo
  end subroutine siteClocks


  !> The conserved state of a parcel at x, v, T: position, momentum M v, total energy M (h(T) + |v|^2/2), M = mdot.
  subroutine consFromPrim(part, x, v, T, hTab)
    use IGLOO_particles,      only: obj_particle
    use IGLOO_Lib_Properties, only: lookupTab
    type(obj_particle), intent(inout) :: part
    real(R8),           intent(in)    :: x(3), v(3), T, hTab(:)
    real(R8) :: h
    if (part%varCp) then
      h = lookupTab(hTab, T)
    else
      h = part%cp*T + part%hOff
    endif
    part%taU(1:3) = x
    part%taU(4:6) = part%mdot*v
    part%taU(7)   = part%mdot*(h + 0.5_R8*dot_product(v, v))
  end subroutine consFromPrim


  !> The primitive state of a parcel from its conserved one (model 1): position, velocity, enthalpy or temperature
  !  slot, temperature, and the density and diameter of a varying density.
  subroutine primFromCons(part, hTab, rhoTab)
    use IGLOO_particles,      only: obj_particle
    use IGLOO_Lib_Properties, only: tableValue, Tmin, Tmax
    use IGLOO_variables,      only: sixOverPi, oneThird
    type(obj_particle), intent(inout) :: part
    real(R8),           intent(in)    :: hTab(:), rhoTab(:)
    real(R8) :: v(3), h

    v = part%taU(4:6)/part%mdot
    h = part%taU(7)/part%mdot - 0.5_R8*dot_product(v, v)
    part%stateVar(1:3) = part%taU(1:3)
    part%stateVar(4:6) = v
    call parcelTemperature(part, h, hTab)
    if (part%varRho) then
      part%rho = tableValue(rhoTab, Tmin, Tmax, part%tp)
      part%d   = (sixOverPi*part%m/part%rho)**oneThird
    endif
  end subroutine primFromCons


  !> A parcel's thermal state at specific enthalpy h (cp, or the table's inversion); rhsStandard inverts its Z(7) itself.
  subroutine parcelTemperature(part, h, hTab)
    use IGLOO_particles,      only: obj_particle
    use IGLOO_Lib_Properties, only: comp_TfromTab
    type(obj_particle), intent(inout) :: part
    real(R8),           intent(in)    :: h, hTab(:)

    if (part%varCp) then
      part%hp = h
      part%tp = comp_TfromTab(hTab, h)
      part%stateVar(7) = h
    else
      part%tp = (h - part%hOff)/part%cp
      part%stateVar(7) = part%tp
    endif
  end subroutine parcelTemperature


  !> Block mode: every parcel whose cell's block this rank does not own is freed (time = -1, slot positions kept,
  !  nparticles recounted). Nothing at one rank or without a map.
  subroutine keepOwned(material)
    use IGLOO_data_phases, only: obj_material
    use IGLOO_Mod_MPI,     only: block_mode, owns_block
    type(obj_material), intent(inout) :: material(:)
    integer :: m, g, ip
    if (.not. block_mode()) return
    do m = 1, size(material)
      do g = 1, material(m)%ngroups
        associate(gr => material(m)%group(g))
        do ip = 1, gr%nactive
          if (gr%particle(ip)%time < 0._R8) cycle
          if (.not. owns_block(gr%particle(ip)%i(1))) gr%particle(ip)%time = -1._R8
        enddo
        gr%nparticles = count(gr%particle(1:gr%nactive)%time >= 0._R8)
        end associate
      enddo
    enddo
  end subroutine keepOwned


  !> Setup of a time-accurate run: every group must be ODE model 1 without breakup, then the initial
  !  population of [IGLOO-Parameters] population, an empty one without the key; clock: the run's clock, the binary
  !  file's time (fixed) or 0.
  !  Injection sites: a version-3 or -4 file with sites restores their state and the released totals; any other
  !  starts them at the clock.
  subroutine loadPopulation(material, geoblock, clock, fixed)
    use IGLOO_data_phases, only: obj_material
    use IGLOO_data_block,  only: obj_block
    use IGLOO_variables,   only: populationFile
    use IGLOO_Mod_MPI,     only: stop_text, mpi_is_root
    type(obj_material), intent(inout) :: material(:)
    type(obj_block),    intent(in)    :: geoblock(:)
    real(R8),           intent(out)   :: clock
    logical,            intent(out)   :: fixed
    character(len=:), allocatable :: why
    real(R8) :: t
    integer  :: m, g
    logical  :: binary

    do m = 1, size(material)
      do g = 1, material(m)%ngroups
        associate(gr => material(m)%group(g))
        if (gr%evapSelect > 0 .or. gr%combSelect > 0 .or. gr%solidSelect > 0 .or. gr%brkupSelect > 0) &
          call stop_text('IGLOO: [IGLOO-Numerics] time-accurate = true takes drag and heat only (ODE model 1): '// &
                         'material '//trim(material(m)%matName)//' evaporates, burns, solidifies or breaks up')
        end associate
      enddo
    enddo
    clock = 0._R8; fixed = .false.
    if (len_trim(populationFile) == 0) then
      if (mpi_is_root) write(*,'(A)') ' [IGLOO] time-accurate: no [IGLOO-Parameters] population, the run starts empty'
      return
    endif
    call readPopulation(material, geoblock, trim(populationFile), t, why, binary)
    if (len(why) > 0) call stop_text(why)
    if (binary) then
      clock = t; fixed = .true.
    endif
    if (.not. mpi_is_root) return
    if (binary) then
      !> a new run from the file's parcels and time: its exit records start anew
      write(*,'(A)') ' [IGLOO] time-accurate: population read from '//trim(populationFile)//' (binary): a new run '// &
                     'from its parcels at its time, its exit records replaced (read_population continues a run)'
    else
      write(*,'(A)') ' [IGLOO] time-accurate: population read from '//trim(populationFile)
    endif
  end subroutine loadPopulation


  !> Read a population file into the groups, replacing their parcels: binary (it begins with POP_MAGIC), else text.
  !  time: the binary file's time [s], 0 for a text file. why = '' when read, else the reason and nothing replaced
  !  is guaranteed only up to the line or slot named.
  subroutine readPopulation(material, geoblock, path, time, why, binary, wall, last, span, lastSpan, hasWin, &
                            records, hasRec)
    use IGLOO_data_phases, only: obj_material
    use IGLOO_data_block,  only: obj_block, obj_wallblock
    type(obj_material), intent(inout) :: material(:)
    type(obj_block),    intent(in)    :: geoblock(:)
    character(len=*),   intent(in)    :: path
    real(R8),           intent(out)   :: time
    character(len=:), allocatable, intent(out) :: why
    logical, optional,  intent(out)   :: binary    !> the file is a binary population file
    !> all four or none: a version-2 file's wall window (readWindow); hasWin: the file held one
    type(obj_wallblock), optional, intent(inout) :: wall(:), last(:)
    real(R8),            optional, intent(inout) :: span, lastSpan
    logical,             optional, intent(out)   :: hasWin
    !> the record section (writePopulation's records), when the file holds one (hasRec)
    integer(I8), allocatable, optional, intent(out) :: records(:,:,:)
    logical,                  optional, intent(out) :: hasRec
    character(len=8) :: head
    integer :: u, ios

    why = ''; time = 0._R8
    if (present(binary)) binary = .false.
    if (present(hasWin)) hasWin = .false.
    if (present(hasRec)) hasRec = .false.
    open(newunit=u, file=path, status='old', access='stream', form='unformatted', action='read', iostat=ios)
    if (ios /= 0) then
      why = 'IGLOO: the population file '//path//' cannot be opened'
      return
    endif
    head = ''
    read(u, iostat=ios) head
    close(u)
    if (ios == 0 .and. head == POP_MAGIC) then
      if (present(binary)) binary = .true.
      call readBinary(material, geoblock, path, time, why, wall, last, span, lastSpan, hasWin, records, hasRec)
    else
      call readText(material, geoblock, path, why)
    endif
    !> a refused read: each group numbers on above its last ID given as the read leaves it (its parcels stay)
    if (len(why) > 0) call basesAtLast(material)
  end subroutine readPopulation


  !> Every group's ID base at its last ID given (after a refused read, or a read another rank refused).
  subroutine basesAtLast(material)
    use IGLOO_data_phases, only: obj_material
    type(obj_material), intent(inout) :: material(:)
    integer :: m, g
    do m = 1, size(material)
      do g = 1, material(m)%ngroups
        material(m)%group(g)%idBase = material(m)%group(g)%lastID
      enddo
    enddo
  end subroutine basesAtLast


  !> The text population: the header `material x y z u v w T d N` (each parcel joins group 1 of its material) or
  !  `material group x y z u v w T d N` (group: the material's group, 1 to its count), then one parcel per line (SI;
  !  N the number of particles). IDs in file order from 1 within each group.
  subroutine readText(material, geoblock, path, why)
    use IGLOO_data_phases,    only: obj_material
    use IGLOO_data_block,     only: obj_block
    use IGLOO_particles,      only: obj_particle
    use IGLOO_Lib_Statistics, only: rngSeedFor
    use IGLOO_Mod_MPI,        only: mpi_is_root
    use IGLOO_variables,      only: axisym
    use IGLOO_bcBox,          only: axisymFold
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    type(obj_material), intent(inout) :: material(:)
    type(obj_block),    intent(in)    :: geoblock(:)
    character(len=*),   intent(in)    :: path
    character(len=:), allocatable, intent(inout) :: why
    character(len=*), parameter :: HEAD = 'material x y z u v w T d N', HEADG = 'material group x y z u v w T d N'
    character,        parameter :: Q = achar(39)
    character(len=1024) :: line
    character(len=64)   :: name, gtok
    character(len=:), allocatable :: hdr
    real(R8) :: x(3), v(3), T, d, N, s6(6)
    integer  :: u, ios, nl, nt, nTok, m, g, gi, ip, nTurn, nFold
    integer, allocatable :: noGroup(:)
    logical  :: hasGroup
    type(obj_particle) :: probe

    do m = 1, size(material)
      do g = 1, material(m)%ngroups
        material(m)%group(g)%nactive = 0
        material(m)%group(g)%nparticles = 0
        material(m)%group(g)%lastID = 0
        material(m)%group(g)%idBase = 0
        material(m)%group(g)%freeHint = 1
      enddo
    enddo
    call resetSites(material, 0._R8)
    nFold = 0
    allocate(probe%stateVar(7), probe%oldstate(7))
    open(newunit=u, file=path, status='old', action='read', form='formatted', iostat=ios)
    read(u, '(A)', iostat=ios) line
    if (ios /= 0) then
      why = 'IGLOO: the population file '//path//' holds no header line'
      close(u); return
    endif
    !> the header picks the form: without the group column, or with it
    hdr = oneBlank(line)
    if (hdr == HEAD) then
      hasGroup = .false.; nTok = 10
    elseif (hdr == HEADG) then
      hasGroup = .true.; nTok = 11
    else
      why = 'IGLOO: population file '//path//': the header line must be '//Q//HEAD//Q//' or '//Q//HEADG//Q
      close(u); return
    endif
    allocate(noGroup(size(material)))
    noGroup = 0
    nl = 1
    do
      read(u, '(A)', iostat=ios) line
      if (ios < 0) exit
      nl = nl + 1
      if (ios > 0) then
        why = 'IGLOO: the population file '//path//' cannot be read at line '//itoa(nl)
        exit
      endif
      if (len_trim(line) == 0) cycle
      !> list-directed READ takes ',' and '/' as separators ('/' ends it): whole blank-separated tokens only
      if (scan(line, ',/') > 0) then
        why = 'IGLOO: population file '//path//', line '//itoa(nl)//': blank-separated tokens only (no , or /)'
        exit
      endif
      nt = countTokens(line)
      if (nt /= nTok) then
        why = 'IGLOO: population file '//path//', line '//itoa(nl)//': '//itoa(nTok)//' tokens ('//hdr//'), found '// &
              itoa(nt)
        exit
      endif
      gtok = '1'
      if (hasGroup) then
        read(line, *, iostat=ios) name, gtok, x, v, T, d, N
      else
        read(line, *, iostat=ios) name, x, v, T, d, N
      endif
      if (ios /= 0) then
        why = 'IGLOO: population file '//path//', line '//itoa(nl)//': a number cannot be read'
        exit
      endif
      if (.not. (all(ieee_is_finite(x)) .and. all(ieee_is_finite(v)) .and. ieee_is_finite(T) .and. &
                 ieee_is_finite(d) .and. ieee_is_finite(N) .and. T > 0._R8 .and. d > 0._R8 .and. N > 0._R8)) then
        why = 'IGLOO: population file '//path//', line '//itoa(nl)//': x, u finite, T, d and N positive and finite'
        exit
      endif
      m = 0
      do g = 1, size(material)
        if (trim(material(g)%matName) == trim(name)) m = g
      enddo
      if (m == 0) then
        why = 'IGLOO: population file '//path//', line '//itoa(nl)//': no material '//trim(name)
        exit
      endif
      if (material(m)%bornOnly) then
        why = 'IGLOO: population file '//path//', line '//itoa(nl)//': material '//trim(name)// &
              ' has no group (a born-only line)'
        exit
      endif
      !> the group: digits only (a list-directed read of 1.5 gives 1 under ifx), 1 to the material's count
      gi = 0
      if (len_trim(gtok) <= 9 .and. verify(trim(gtok), '0123456789') == 0) then
        read(gtok, *, iostat=ios) gi
        if (ios /= 0) gi = 0
      endif
      if (gi < 1 .or. gi > material(m)%ngroups) then
        why = 'IGLOO: population file '//path//', line '//itoa(nl)//': group '//trim(gtok)//' is not a group of '// &
              'material '//trim(name)//' (1 to '//itoa(material(m)%ngroups)//')'
        exit
      endif
      if (.not. hasGroup) noGroup(m) = noGroup(m) + 1
      !> on a wedge a parcel outside the sector is turned into it, position and velocity
      if (axisym) then
        s6 = [x, v]
        call axisymFold(s6, nSect=nTurn)
        if (nTurn > 0) then
          x = s6(1:3); v = s6(4:6); nFold = nFold + 1
        endif
      endif
      probe%stateVar(1:3) = x; probe%oldstate(1:3) = x; probe%oldstate(4:6) = v
      probe%i = 0; probe%exitFace = 0
      if (.not. probe%findParticle(geoblock)) then
        why = 'IGLOO: population file '//path//', line '//itoa(nl)//': the parcel lies outside the domain'
        exit
      endif
      associate(gr => material(m)%group(gi))
      call takeSlot(gr, ip)
      associate(part => gr%particle(ip))
      gr%lastID = gr%lastID + 1
      part%ID = gr%lastID; part%parentID = 0; part%newborn = .false.; part%shedChild = .false.
      part%rngState = rngSeedFor(gr%famID, part%ID)
      part%i = probe%i; part%iold = probe%i; part%igas = 0; part%exitFace = 0; part%gasExitFace = 0
      part%iInj = 0; part%fInj = 0
      part%gone = .false.; part%wasin = .true.; part%lost = .false.; part%exitCode = 0; part%exitCell = 0
      part%time = 0._R8; part%timeOld = 0._R8; part%angle = 0._R8; part%Af = 0._R8
      part%tp = T; part%d = d
      call part%computeMass(material(m)%rhoTab)
      part%npdot = N
      part%mdot  = N*part%m
      call consFromPrim(part, x, v, T, material(m)%hTab)
      part%taU0 = part%taU
      call primFromCons(part, material(m)%hTab, material(m)%rhoTab)
      part%oldstate = part%stateVar
      end associate
      gr%nparticles = gr%nparticles + 1
      end associate
    enddo
    close(u)
    !> the sites number their releases above the population's largest ID
    do m = 1, size(material)
      do g = 1, material(m)%ngroups
        material(m)%group(g)%idBase = material(m)%group(g)%lastID
      enddo
    enddo
    !> without the column, one notice per material of several groups
    if (len(why) > 0 .or. .not. mpi_is_root) return
    do m = 1, size(material)
      if (noGroup(m) > 0 .and. material(m)%ngroups > 1) &
        write(*,'(A)') ' [IGLOO] '//itoa(noGroup(m))//' parcels of '//trim(material(m)%matName)// &
                       ' read without a group: assigned to group 1 of '//itoa(material(m)%ngroups)
    enddo
    if (nFold > 0) write(*,'(A)') ' [IGLOO] population file '//path//': '//itoa(nFold)// &
                                  ' parcels outside the wedge sector turned into it (position and velocity)'
  end subroutine readText


  !> The binary population (layout in writePopulation): every slot of every group back in its place; a parcel in
  !  flight must lie in the cell it names (a file of this mesh); version 2: then the wall window (readWindow).
  !  Version 3: the birth records, then the sites (readSites); versions 1 and 2 start the sites empty at the file's time.
  !  Version 4: 64-bit IDs and lastID, the parts word (1: sites, 2: wall window, 4: the records), each group's ID base
  !  with its sites; without sites (and in versions 1 to 3) a group's ID base is its lastID.
  !  A file sets the sites, the released totals and the ID bases only when read whole (else the sites and totals stay
  !  at resetSites' and readPopulation sets each group's base to its lastID).
  subroutine readBinary(material, geoblock, path, time, why, wall, last, span, lastSpan, hasWin, records, hasRec)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use IGLOO_data_phases,           only: obj_material
    use IGLOO_data_block,            only: obj_block, obj_wallblock
    use IGLOO_particles,             only: obj_particle
    use IGLOO_variables,             only: mesh2D
    use IGLOO_RayFaceIntersection3D, only: isPointInsideCell
    use IGLOO_Mod_MPI,               only: mpi_is_root
    type(obj_material), intent(inout) :: material(:)
    type(obj_block),    intent(in)    :: geoblock(:)
    character(len=*),   intent(in)    :: path
    real(R8),           intent(out)   :: time
    character(len=:), allocatable, intent(inout) :: why
    type(obj_wallblock), optional, intent(inout) :: wall(:), last(:)
    real(R8),            optional, intent(inout) :: span, lastSpan
    logical,             optional, intent(inout) :: hasWin    !> set .true. when the file held a wall window
    integer(I8), allocatable, optional, intent(out) :: records(:,:,:)
    logical,                  optional, intent(inout) :: hasRec
    character(len=8) :: head
    character(len=:), allocatable :: name
    integer(I4) :: ver, nmat, nlen, ng, lastID, nslot, id, loc(4), inj(5), flag, nsite, parts
    integer(I8) :: rng, id8, last8, base8
    real(R8)    :: r(12), tot(5)
    character   :: extra
    type(obj_particle), allocatable :: tmp(:)
    character(len=:), allocatable :: bad
    integer(I4), allocatable :: fkey(:,:), frel(:)
    real(R8),    allocatable :: fval(:,:)
    !> the injection section as read: totals per material; pending, tLast, releases per run site in site order
    real(R8),    allocatable :: sTot(:,:), sVal(:,:)
    integer(I4), allocatable :: sRel(:)
    !> and each group's ID base, (g, m): the file's lastID, or version 4's base read with the sites
    integer(I8), allocatable :: sBase(:,:)
    !> the record section as read: (length, check) of the exit and the release record per material
    integer(I8), allocatable :: rec(:,:,:)
    real(R8) :: vert(3,8)
    integer :: u, ios, m, g, ip, s, nrun
    logical :: outS

    open(newunit=u, file=path, status='old', access='stream', form='unformatted', action='read', iostat=ios)
    read(u, iostat=ios) head, ver
    if (ios /= 0) goto 900
    if (ver /= POP_VERSION .and. ver /= POP_WALL_VERSION .and. ver /= POP_INJ_VERSION .and. ver /= POP_ID64_VERSION) then
      why = 'IGLOO: the population file '//path//' has layout version '//itoa(int(ver))//', this IGLOO reads '// &
            itoa(int(POP_VERSION))//' to '//itoa(int(POP_ID64_VERSION))
      close(u); return
    endif
    read(u, iostat=ios) time, nmat
    if (ios /= 0) goto 900
    !> version 4: the sections after the slots (1: the injection section, 2: the wall window, 4: the records)
    parts = 0
    if (ver == POP_ID64_VERSION) then
      read(u, iostat=ios) parts
      if (ios /= 0) goto 900
      if (iand(parts, not(7_I4)) /= 0) then
        why = 'IGLOO: the population file '//path//' holds the sections word '//itoa(int(parts))// &
              ': bits other than 1 (sites), 2 (wall window) and 4 (records) are unknown'
        close(u); return
      endif
    endif
    call resetSites(material, time)
    if (nmat /= size(material)) then
      why = 'IGLOO: the population file '//path//' holds '//itoa(int(nmat))//' materials, the run '// &
            itoa(size(material))
      close(u); return
    endif
    allocate(sBase(max(1, maxval(material(:)%ngroups)), size(material)))
    sBase = 0_I8
    do m = 1, size(material)
      read(u, iostat=ios) nlen
      if (ios /= 0 .or. nlen < 0) goto 900
      if (allocated(name)) deallocate(name)
      allocate(character(len=nlen) :: name)
      read(u, iostat=ios) name, ng
      if (ios /= 0) goto 900
      if (name /= trim(material(m)%matName) .or. ng /= material(m)%ngroups) then
        why = 'IGLOO: the population file '//path//': material '//itoa(m)//' is '//name//' with '// &
              itoa(int(ng))//' group(s), the run''s '//trim(material(m)%matName)//' has '//itoa(material(m)%ngroups)
        close(u); return
      endif
      do g = 1, material(m)%ngroups
        associate(gr => material(m)%group(g))
        if (ver == POP_ID64_VERSION) then
          read(u, iostat=ios) last8, nslot
        else
          read(u, iostat=ios) lastID, nslot
          last8 = int(lastID, I8)
        endif
        if (ios /= 0 .or. nslot < 0) goto 900
        !> a largest ID given is never negative (IDs start at 1)
        if (last8 < 0_I8) then
          why = 'IGLOO: the population file '//path//': material '//trim(material(m)%matName)//' group '//itoa(g)// &
                ' has a negative largest ID given: '//itoa8(last8)
          close(u); return
        endif
        if (.not. allocated(gr%particle)) allocate(gr%particle(0))
        if (size(gr%particle) < nslot) then
          allocate(tmp(nslot))
          call move_alloc(tmp, gr%particle)
        endif
        gr%nactive = int(nslot); gr%nparticles = 0; gr%lastID = last8; gr%freeHint = 1; gr%particle(1:int(nslot))%time = -1._R8
        sBase(g, m) = last8
        if (nslot > 0) then
          call gr%setup_particleODE(1, int(nslot))
          call gr%assign_group2particle(1, int(nslot))
        endif
        do ip = 1, int(nslot)
          inj = 0
          if (ver == POP_ID64_VERSION) then
            read(u, iostat=ios) id8, loc, rng, r, inj
          elseif (ver == POP_INJ_VERSION) then
            read(u, iostat=ios) id, loc, rng, r, inj
            id8 = int(id, I8)
          else
            read(u, iostat=ios) id, loc, rng, r
            id8 = int(id, I8)
          endif
          if (ios /= 0) goto 900
          !> a parcel in flight: its cell in this mesh, its position inside it
          bad = ''
          if (r(1) >= 0._R8) then
            if (loc(1) < 1 .or. loc(1) > size(geoblock)) then
              bad = 'names block '//itoa(int(loc(1)))//', the mesh has '//itoa(size(geoblock))
            elseif (any(loc(2:4) < 1) .or. loc(2) > geoblock(loc(1))%Nx .or. loc(3) > geoblock(loc(1))%Ny .or. &
                    loc(4) > geoblock(loc(1))%Nz) then
              bad = 'names cell '//cellText(loc)//', outside its block'
            else
              call geoblock(loc(1))%getVertices(int(loc(2:4)), vert)
              if (.not. isPointInsideCell(r(6:8), vert, mesh2D, sectorOut=outS)) then
                bad = 'lies outside the cell it names, '//cellText(loc)
              elseif (outS) then
                bad = 'lies outside the wedge sector, in cell '//cellText(loc)
              endif
            endif
          endif
          if (len(bad) > 0) then
            why = 'IGLOO: the population file '//path//': parcel '//itoa8(id8)//' of '//trim(material(m)%matName)// &
                  ' '//bad//' (a file of another mesh?)'
            close(u); return
          endif
          !> a parcel in flight has N, M, m and d positive and finite, as the text reader requires of N and d
          if (r(1) >= 0._R8 .and. .not. all(r(2:5) > 0._R8 .and. r(2:5) < huge(1._R8))) then
            why = 'IGLOO: the population file '//path//': parcel '//itoa8(id8)//' of '//trim(material(m)%matName)// &
                  ' has an N, M, m or d that is not positive and finite'
            close(u); return
          endif
          !> no parcel in flight holds an ID above its group's largest one given: the sites number on from it
          if (r(1) >= 0._R8 .and. id8 > last8) then
            why = 'IGLOO: the population file '//path//': parcel '//itoa8(id8)//' of '//trim(material(m)%matName)// &
                  ' holds an ID above its group''s largest ID given, '//itoa8(last8)
            close(u); return
          endif
          associate(part => gr%particle(ip))
          part%ID = id8; part%i = int(loc); part%rngState = rng
          part%time = r(1); part%npdot = r(2); part%mdot = r(3); part%m = r(4); part%d = r(5)
          part%taU = r(6:12); part%taU0 = part%taU
          part%parentID = 0; part%newborn = .false.; part%shedChild = .false.; part%iold = part%i; part%igas = 0
          part%iInj = int(inj(1:4)); part%fInj = int(inj(5))
          part%exitFace = 0; part%gasExitFace = 0; part%lost = .false.; part%exitCode = 0; part%exitCell = 0
          part%angle = 0._R8; part%Af = 0._R8
          part%gone = part%time < 0._R8; part%wasin = .not. part%gone
          if (.not. part%gone) then
            call primFromCons(part, material(m)%hTab, material(m)%rhoTab)
            part%oldstate = part%stateVar; part%timeOld = part%time
            gr%nparticles = gr%nparticles + 1
          endif
          end associate
        enddo
        end associate
      enddo
    enddo
    flag = merge(1_I4, 0_I4, ver == POP_WALL_VERSION .or. iand(parts, 2_I4) /= 0)
    if (ver == POP_INJ_VERSION .or. iand(parts, 1_I4) /= 0) then
      call readSites()
      if (len(why) > 0) then
        close(u); return
      endif
    endif
    if (flag == 1) then
      call readWindow(u, path, why, wall, last, span, lastSpan)
      if (len(why) > 0) then
        close(u); return
      endif
      if (present(hasWin)) hasWin = .true.
      if (.not. present(wall) .and. mpi_is_root) write(*,'(A)') ' [IGLOO] the population file '//path// &
        ' holds a wall window: read past (a new run, or a run without [IGLOO-Erosion])'
    endif
    if (iand(parts, 4_I4) /= 0) then
      call readRecords()
      if (len(why) > 0) then
        close(u); return
      endif
    endif
    read(u, iostat=ios) extra
    close(u)
    if (ios == 0) then
      if (iand(parts, 4_I4) /= 0) then
        why = 'IGLOO: the population file '//path//' holds bytes past its records'
      elseif (flag == 1) then
        why = 'IGLOO: the population file '//path//' holds bytes past its wall window'
      elseif (ver == POP_INJ_VERSION .or. iand(parts, 1_I4) /= 0) then
        why = 'IGLOO: the population file '//path//' holds bytes past its injection sites'
      else
        why = 'IGLOO: the population file '//path//' holds bytes past its last slot'
      endif
      return
    endif
    if (ver == POP_INJ_VERSION .or. iand(parts, 1_I4) /= 0) call setSites()
    call setBases()
    if (iand(parts, 4_I4) /= 0 .and. present(records)) then
      records = rec
      if (present(hasRec)) hasRec = .true.
    endif
    return
900 continue
    close(u)
    why = 'IGLOO: the population file '//path//' ends before its last slot'
  contains
    !> The injection section (version 3, or 4 with sites) into sTot, sVal, sRel and, version 4, each group's ID base
    !  into sBase, each value checked, once count and keys are the run's; version 3's window flag.
    subroutine readSites()
      character(len=8) :: tag
      character(len=:), allocatable :: at
      integer :: k
      integer(I8) :: q
      if (ver == POP_ID64_VERSION) then
        read(u, iostat=ios) tag
      else
        read(u, iostat=ios) tag, flag
      endif
      if (ios /= 0 .or. tag /= INJ_MAGIC .or. (flag /= 0 .and. flag /= 1)) then
        why = 'IGLOO: the population file '//path//' holds no injection section after its slots'
        return
      endif
      k = 0
      do m = 1, size(material)
        do g = 1, material(m)%ngroups
          if (allocated(material(m)%group(g)%site)) k = k + size(material(m)%group(g)%site)
        enddo
      enddo
      allocate(sTot(5, size(material)), sVal(2, k), sRel(k))
      k = 0
      do m = 1, size(material)
        read(u, iostat=ios) tot
        if (ios /= 0) goto 910
        if (.not. all(ieee_is_finite(tot))) then
          why = 'IGLOO: the population file '//path//': material '//trim(material(m)%matName)//' has a released '// &
                'total that is not finite: mass '//rtoa(tot(1))//' kg, momentum ('//rtoa(tot(2))//', '//rtoa(tot(3))// &
                ', '//rtoa(tot(4))//') kg m/s, energy '//rtoa(tot(5))//' J'
          return
        endif
        sTot(:, m) = tot
        do g = 1, material(m)%ngroups
          if (ver == POP_ID64_VERSION) then
            read(u, iostat=ios) base8
            if (ios /= 0) goto 910
            !> a base is a largest ID given, and lastID never falls: not negative, not above the group's lastID
            at = 'IGLOO: the population file '//path//': material '//trim(material(m)%matName)//' group '//itoa(g)
            if (base8 < 0_I8) then
              why = at//' has a negative ID base: '//itoa8(base8)
              return
            endif
            if (base8 > material(m)%group(g)%lastID) then
              why = at//' has the ID base '//itoa8(base8)//', above its largest ID given, '// &
                    itoa8(material(m)%group(g)%lastID)
              return
            endif
            sBase(g, m) = base8
          endif
          read(u, iostat=ios) nsite
          if (ios /= 0 .or. nsite < 0) goto 910
          if (allocated(fkey)) deallocate(fkey, fval, frel)
          allocate(fkey(4, nsite), fval(2, nsite), frel(nsite))
          do s = 1, int(nsite)
            read(u, iostat=ios) fkey(:, s), fval(:, s), frel(s)
            if (ios /= 0) goto 910
          enddo
          nrun = 0
          if (allocated(material(m)%group(g)%site)) nrun = size(material(m)%group(g)%site)
          if (nsite /= nrun) then
            why = 'IGLOO: the population file '//path//': material '//trim(material(m)%matName)//' group '// &
                  itoa(g)//' holds '//itoa(int(nsite))//' injection sites, the run '//itoa(nrun)
            return
          endif
          do s = 1, nrun
            if (any(fkey(:, s) /= material(m)%group(g)%site(s)%key)) then
              why = 'IGLOO: the population file '//path//': material '//trim(material(m)%matName)//' group '// &
                    itoa(g)//', '//itoa(int(nsite))//' injection sites in the file and '//itoa(nrun)//' in the run: '// &
                    'site '//itoa(s)//' is face cell '//cellText(fkey(:, s))//' in the file, '// &
                    cellText(int(material(m)%group(g)%site(s)%key, I4))//' in the run'
              return
            endif
          enddo
          do s = 1, nrun
            at = 'IGLOO: the population file '//path//': material '//trim(material(m)%matName)//' group '// &
                 itoa(g)//', injection site '//itoa(s)//' (face cell '//cellText(fkey(:, s))//')'
            if (.not. (ieee_is_finite(fval(1, s)) .and. fval(1, s) >= 0._R8)) then
              why = at//' has a pending mass that is not finite and >= 0: '//rtoa(fval(1, s))//' kg'
              return
            endif
            if (.not. ieee_is_finite(fval(2, s))) then
              why = at//' has a last release time that is not finite: '//rtoa(fval(2, s))//' s'
              return
            endif
            if (frel(s) < 0) then
              why = at//' has a negative release count: '//itoa(int(frel(s)))
              return
            endif
            k = k + 1
            sVal(:, k) = fval(:, s)
            sRel(k) = frel(s)
          enddo
          !> a parcel above the base holds base + s + S k of site s (the cell rule): its k must be below the site's
          !  count, else the site gives that ID again
          do ip = 1, material(m)%group(g)%nactive
            if (material(m)%group(g)%particle(ip)%time < 0._R8 .or. nrun == 0) cycle
            q = material(m)%group(g)%particle(ip)%ID - sBase(g, m) - 1_I8
            if (q < 0_I8) cycle
            s = int(mod(q, int(nrun, I8))) + 1
            if (q/int(nrun, I8) >= int(frel(s), I8)) then
              why = 'IGLOO: the population file '//path//': material '//trim(material(m)%matName)//' group '// &
                    itoa(g)//': parcel '//itoa8(material(m)%group(g)%particle(ip)%ID)//' holds an ID that '// &
                    'injection site '//itoa(s)//' gives again from its release count '//itoa(int(frel(s)))// &
                    ' (ID base '//itoa8(sBase(g, m))//')'
              return
            endif
          enddo
        enddo
      enddo
      return
910   why = 'IGLOO: the population file '//path//' ends before its last injection site'
    end subroutine readSites

    !> The record section into rec: per material, the exit then the release record's length [bytes] (-1: none at the
    !  save, -2: unknown) and check.
    subroutine readRecords()
      character(len=8) :: tag
      read(u, iostat=ios) tag
      if (ios /= 0 .or. tag /= REC_MAGIC) then
        why = 'IGLOO: the population file '//path//' holds no records where its sections word puts them'
        return
      endif
      allocate(rec(2, 2, size(material)))
      do m = 1, size(material)
        read(u, iostat=ios) rec(:, :, m)
        if (ios /= 0) then
          why = 'IGLOO: the population file '//path//' ends before its last record'
          return
        endif
        if (any(rec(1, :, m) < -2_I8)) then
          why = 'IGLOO: the population file '//path//': material '//trim(material(m)%matName)//' has a record '// &
                'length below -2: '//itoa8(minval(rec(1, :, m)))
          return
        endif
      enddo
    end subroutine readRecords

    !> The injection section read by readSites into the run's sites and released totals.
    subroutine setSites()
      integer :: k
      k = 0
      do m = 1, size(material)
        material(m)%relMass = sTot(1, m); material(m)%relMom = sTot(2:4, m); material(m)%relEn = sTot(5, m)
        do g = 1, material(m)%ngroups
          if (.not. allocated(material(m)%group(g)%site)) cycle
          do s = 1, size(material(m)%group(g)%site)
            k = k + 1
            material(m)%group(g)%site(s)%pending   = sVal(1, k)
            material(m)%group(g)%site(s)%tLast     = sVal(2, k)
            material(m)%group(g)%site(s)%nReleased = int(sRel(k))
          enddo
        enddo
      enddo
    end subroutine setSites

    !> The ID bases staged by the slot loop and readSites into the run's groups.
    subroutine setBases()
      do m = 1, size(material)
        do g = 1, material(m)%ngroups
          material(m)%group(g)%idBase = sBase(g, m)
        enddo
      enddo
    end subroutine setBases

    function cellText(c) result(t)
      integer(I4), intent(in) :: c(4)
      character(len=:), allocatable :: t
      t = '('//itoa(int(c(1)))//','//itoa(int(c(2)))//','//itoa(int(c(3)))//','//itoa(int(c(4)))//')'
    end function cellText

    function rtoa(x) result(t)
      real(R8), intent(in) :: x
      character(len=:), allocatable :: t
      character(len=24) :: b
      write(b, '(ES13.6)') x
      t = trim(adjustl(b))
    end function rtoa
  end subroutine readBinary


  !> Write the population to path (exactly that file; a caller that wants the previous file kept through the write
  !  gives it a temporary name and renames it, Lib_AtomicFile). A failed write or close, or a file the close left cut
  !  (close_output), leaves no file at path, a failed open leaves it as it was: status, when present, is the
  !  failure's status (0: written), else the failure is a warning and the run goes on. Version 4 (the reader also takes
  !  1 to 3: 1 int32 IDs and lastID, no birth record, no parts word, 124 bytes a slot; 2 the same and the wall window
  !  after the slots), stream access, native byte order:
  !    'IGLOOPOP' (8 bytes) | version int32 = 4 | time real64 | nmat int32 | parts int32 (1: the injection section
  !      follows, + 2: the wall window, + 4: the records, always written)
  !    per material: nameLen int32 | name (nameLen bytes) | ngroups int32
  !      per group: lastID int64 | nslot int32
  !        per slot 1..nslot (free slots too, time < 0): ID int64 | i(1:4) int32 | rngState int64 |
  !          time, N, M, m, d, U(1:7) real64 (U = x(3), P(3), E) | iInj(1:4), fInj int32 (the birth record)
  !          -> 148 bytes a slot
  !    parts 1: 'IGLOOINJ' (8 bytes)
  !      per material: released mass, momentum(3), energy real64
  !        per group: idBase int64 | nsite int32 | per site: key (b, f, m, n) int32 | pending, tLast real64 |
  !          nReleased int32 -> 36 B
  !    (version 3, read only: version 1's slots + the birth record, 144 bytes; after them 'IGLOOINJ' | window int32,
  !    then version 4's section without idBase)
  !    parts 2 (version 2 after its slots): 'IGLOOWIN' (8 bytes) | span, lastSpan real64 | nface int32
  !      per wall face (block-major, faces 1-6): block, face int32 | shape(acc) 4 x int32 |
  !        the open window's acc, then the last closed window's, real64 (column-major)
  !    parts 4: 'IGLOOREC' (8 bytes)
  !      per material: the exit record's length, check, the release record's length, check int64 -> 32 B (a length -1:
  !      no record of the run at the save; -2: its length unknown)
  subroutine writePopulation(material, path, time, wall, last, span, lastSpan, status, records)
    use IGLOO_data_phases, only: obj_material
    use IGLOO_data_block,  only: obj_wallblock
    type(obj_material), intent(in) :: material(:)
    character(len=*),   intent(in) :: path
    real(R8),           intent(in) :: time
    !> all four or none: the wall window (version 2)
    type(obj_wallblock), optional, intent(in) :: wall(:), last(:)
    real(R8),            optional, intent(in) :: span, lastSpan
    integer,             optional, intent(out) :: status
    !> per material, exit then release record: its length at the save [bytes] (-1: none, -2: unknown) and its check
    integer(I8),         intent(in) :: records(:,:,:)
    integer :: u, ios, cios, m, g, ip, b, f, nf, s
    logical :: inj

    inj = .false.
    do m = 1, size(material)
      do g = 1, material(m)%ngroups
        if (allocated(material(m)%group(g)%site)) inj = inj .or. size(material(m)%group(g)%site) > 0
      enddo
    enddo
    open(newunit=u, file=path, status='replace', access='stream', form='unformatted', action='write', iostat=ios)
    if (ios /= 0) then
      call failed(.false.)
      return
    endif
    !> each write after the first that failed is skipped
    write(u, iostat=ios) POP_MAGIC, POP_ID64_VERSION, time, int(size(material), I4), &
                         merge(1_I4, 0_I4, inj) + merge(2_I4, 0_I4, present(wall)) + 4_I4
    do m = 1, size(material)
      if (ios == 0) write(u, iostat=ios) int(len_trim(material(m)%matName), I4), trim(material(m)%matName), &
                                         int(material(m)%ngroups, I4)
      do g = 1, material(m)%ngroups
        associate(gr => material(m)%group(g))
        if (ios == 0) write(u, iostat=ios) gr%lastID, int(gr%nactive, I4)
        do ip = 1, gr%nactive
          associate(part => gr%particle(ip))
          if (ios == 0) write(u, iostat=ios) part%ID, int(part%i, I4), part%rngState, part%time, part%npdot, &
                                             part%mdot, part%m, part%d, part%taU, int(part%iInj, I4), int(part%fInj, I4)
          end associate
        enddo
        end associate
      enddo
    enddo
    if (inj) then
      if (ios == 0) write(u, iostat=ios) INJ_MAGIC
      do m = 1, size(material)
        if (ios == 0) write(u, iostat=ios) material(m)%relMass, material(m)%relMom, material(m)%relEn
        do g = 1, material(m)%ngroups
          if (ios == 0) write(u, iostat=ios) material(m)%group(g)%idBase
          if (.not. allocated(material(m)%group(g)%site)) then
            if (ios == 0) write(u, iostat=ios) 0_I4
            cycle
          endif
          if (ios == 0) write(u, iostat=ios) int(size(material(m)%group(g)%site), I4)
          do s = 1, size(material(m)%group(g)%site)
            if (ios == 0) write(u, iostat=ios) int(material(m)%group(g)%site(s)%key, I4), &
                                               material(m)%group(g)%site(s)%pending, &
                                               material(m)%group(g)%site(s)%tLast, &
                                               int(material(m)%group(g)%site(s)%nReleased, I4)
          enddo
        enddo
      enddo
    endif
    if (present(wall)) then
      nf = 0
      do b = 1, size(wall)
        nf = nf + count(wall(b)%on)
      enddo
      if (ios == 0) write(u, iostat=ios) WIN_MAGIC, span, lastSpan, int(nf, I4)
      do b = 1, size(wall)
        do f = 1, 6
          if (.not. wall(b)%on(f)) cycle
          if (ios == 0) write(u, iostat=ios) int(b, I4), int(f, I4), int(shape(wall(b)%face(f)%acc), I4), &
                                             wall(b)%face(f)%acc, last(b)%face(f)%acc
        enddo
      enddo
    endif
    if (ios == 0) write(u, iostat=ios) REC_MAGIC
    do m = 1, size(material)
      if (ios == 0) write(u, iostat=ios) records(:, :, m)
    enddo
    if (ios == 0) then
      ios = close_output(u, path)
      if (ios == 0) then
        if (present(status)) status = 0
        return
      endif
    else
      close(u, status='delete', iostat=cios)
    endif
    call failed(.true.)

  contains

    !> After a failure: the file a write or close left cut removed; the status, or the warning
    subroutine failed(cut)
      logical, intent(in) :: cut
      integer :: v, dios
      logical :: there
      if (cut) then
        inquire(file=path, exist=there)
        if (there) then
          open(newunit=v, file=path, status='old', iostat=dios)
          if (dios == 0) close(v, status='delete', iostat=dios)
        endif
      endif
      if (present(status)) then
        status = ios
      else
        write(*,'(A,I0,A)') ' [WARNING] '//path//' was not written (status ', ios, ')'
      endif
    end subroutine failed

  end subroutine writePopulation


  !> The wall window of a version-2 file on unit u, after its slots: into wall, last, span and lastSpan when given
  !  (each of the run's wall faces once, its shape checked before it is read; another mesh's are refused and the run's
  !  window is changed only when all is read), else read past (its sums within the file); why = '' when read.
  subroutine readWindow(u, path, why, wall, last, span, lastSpan)
    use IGLOO_data_block, only: obj_wallblock
    integer,          intent(in) :: u
    character(len=*), intent(in) :: path
    character(len=:), allocatable, intent(inout) :: why
    type(obj_wallblock), optional, intent(inout) :: wall(:), last(:)
    real(R8),            optional, intent(inout) :: span, lastSpan
    type(obj_wallblock), allocatable :: tw(:), tl(:)
    logical, allocatable :: seen(:,:)
    character(len=8) :: mag
    real(R8) :: sp(2)
    real(R8), allocatable :: a(:)
    integer(I4) :: nf, bf(2), sh(4)
    integer(I8) :: pos, fsize, nb
    integer :: ios, j, b, f, q, nOn

    read(u, iostat=ios) mag, sp, nf
    if (ios /= 0 .or. mag /= WIN_MAGIC .or. nf < 0) then
      why = 'IGLOO: the population file '//path//' ends before its wall window'
      return
    endif
    if (present(wall)) then
      nOn = 0
      do b = 1, size(wall)
        nOn = nOn + count(wall(b)%on)
      enddo
      if (nOn /= nf) then
        why = 'IGLOO: the population file '//path//' holds a wall window of '//itoa(int(nf))//' face(s), the run '// &
              itoa(nOn)//' (a file of another mesh?)'
        return
      endif
      tw = wall
      if (present(last)) tl = last
      allocate(seen(size(wall), 6))
      seen = .false.
    endif
    inquire(unit=u, size=fsize)
    do j = 1, int(nf)
      read(u, iostat=ios) bf, sh
      if (ios /= 0 .or. any(sh < 1)) then
        why = 'IGLOO: the population file '//path//' ends before its wall window'
        return
      endif
      if (present(wall)) then
        b = int(bf(1)); f = int(bf(2))
        if (b < 1 .or. b > size(wall) .or. f < 1 .or. f > 6) then
          why = 'IGLOO: the population file '//path//': its wall window names a face this mesh has not'
          return
        endif
        if (.not. wall(b)%on(f)) then
          why = 'IGLOO: the population file '//path//': its wall window names a face this mesh has not'
          return
        endif
        if (seen(b, f)) then
          why = 'IGLOO: the population file '//path//': its wall window names a wall face twice'
          return
        endif
        if (any(shape(wall(b)%face(f)%acc) /= sh)) then
          why = 'IGLOO: the population file '//path//': its wall window does not fit this run''s wall faces'
          return
        endif
        seen(b, f) = .true.
        if (present(last)) then
          read(u, iostat=ios) tw(b)%face(f)%acc, tl(b)%face(f)%acc
        else
          read(u, iostat=ios) tw(b)%face(f)%acc
          if (ios == 0) then
            allocate(a(size(tw(b)%face(f)%acc)))
            read(u, iostat=ios) a
            deallocate(a)
          endif
        endif
      else
        !> read past: the face's two sums must lie inside the file (bounded before each product)
        inquire(unit=u, pos=pos)
        nb = 2_I8
        do q = 1, 4
          if (int(sh(q), I8) > (fsize/8_I8)/nb) exit
          nb = nb*int(sh(q), I8)
        enddo
        if (q <= 4 .or. 8_I8*nb > fsize - pos + 1_I8) then
          why = 'IGLOO: the population file '//path//' ends before its wall window'
          return
        endif
        allocate(a(nb))
        read(u, iostat=ios) a
        deallocate(a)
      endif
      if (ios /= 0) then
        why = 'IGLOO: the population file '//path//' ends before its wall window'
        return
      endif
    enddo
    if (present(wall)) then
      wall = tw
      if (present(last)) last = tl
    endif
    if (present(span)) span = sp(1)
    if (present(lastSpan)) lastSpan = sp(2)
  end subroutine readWindow


  !> The blank-separated tokens of a line, joined by one blank.
  pure function oneBlank(line) result(s)
    character(len=*), intent(in)  :: line
    character(len=:), allocatable :: s
    logical :: inTok
    integer :: k
    s = ''; inTok = .false.
    do k = 1, len_trim(line)
      if (line(k:k) == ' ' .or. line(k:k) == achar(9)) then
        inTok = .false.
      else
        if (.not. inTok .and. len(s) > 0) s = s//' '
        inTok = .true.; s = s//line(k:k)
      endif
    enddo
  end function oneBlank


  !> The blank-separated tokens of a line.
  pure integer function countTokens(line) result(n)
    character(len=*), intent(in) :: line
    logical :: inTok
    integer :: k
    n = 0; inTok = .false.
    do k = 1, len_trim(line)
      if (line(k:k) == ' ' .or. line(k:k) == achar(9)) then
        inTok = .false.
      elseif (.not. inTok) then
        inTok = .true.; n = n + 1
      endif
    enddo
  end function countTokens


  !> An integer as text.
  pure function itoa(i) result(s)
    integer, intent(in) :: i
    character(len=:), allocatable :: s
    character(len=16) :: buf
    write(buf, '(I0)') i
    s = trim(buf)
  end function itoa


  pure function itoa8(i) result(s)
    integer(I8), intent(in) :: i
    character(len=:), allocatable :: s
    character(len=24) :: buf
    write(buf, '(I0)') i
    s = trim(buf)
  end function itoa8

end module IGLOO_Mod_Population
