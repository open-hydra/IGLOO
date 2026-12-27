!> Top-level IGLOO object: geometry, gas, feedback fields and materials, with the
!  setup / reset_state / solve / writeout entry points.
module IGLOO_module
  use, intrinsic :: iso_fortran_env, only : R8 => real64, I8 => int64
  use IGLOO_data_block, only: obj_block, obj_flowblock, obj_sourceblock, obj_eulerblock, fillGhostPartners, &
                              buildInterfaceLinks, reportNonAligned, mollifyEulerBlocks, mollifySourceBlocks, &
                              hasConnectedFaces, buildGhostLinks, vertexClass, combineInterfaceDual, obj_wallblock
  use IGLOO_data_phases, only: obj_material, CHILD_GENS, childID, childGen, childGenCap
  use IGLOO_particles,   only: obj_particle
  use IGLOO_Lib_Mollify, only: cellLink, linkDonors
  use IGLOO_overlap,     only: overlapMap, mirroredTotals
  use IGLOO_records,     only: partIndex
  use IGLOO_particles,   only: obj_particle
  use IGLOO_Mod_Packet,  only: integrateCont
  use IGLOO_Mod_Handover, only: outbox
  implicit none

  !> Block mode, steady: the parcels handed to this rank at a sweep's end, and their loop locals.
  type, public :: arrivalSet
    type(obj_particle),  allocatable :: part(:)
    type(integrateCont), allocatable :: cont(:)
    integer :: n = 0
  end type arrivalSet

  !> Block mode, steady: the hand-over counts the residues drained into a material's group start from, by slot
  type :: handList
    integer, allocatable :: v(:)
  end type handList

  type, public :: obj_IGLOO
    type(obj_block),       allocatable :: geoblock(:)
    type(obj_flowblock),   allocatable :: gasblock(:)
    !> The 101, 201 and 102 face cells and their partner cells or layer-1 donors, built once after the
    !  bc read.
    type(cellLink),        allocatable :: links(:)
    type(linkDonors) :: donors
    !> Gas-order 2 with a 101 or 201 face: the vertex classes of the dual across those faces, built once.
    type(vertexClass),     allocatable :: classes(:)
    !> A face cell carries 101, 103, 201, 102 or 100: solve reports the block changes.
    logical :: connFaces = .false.
    !> Chimera faces only: each cell's covering cells in the other blocks and its coverage count.
    type(overlapMap) :: ovl
    !> Chimera faces only: what the overlap mirror and the smoothing's chimera halo added to each block's
    !  source; valid as `source`.
    type(mirroredTotals),  allocatable :: mirrored(:)
    !> Valid only between a solve and the next reset_state (which deallocates them).
    type(obj_sourceblock), allocatable :: source(:)
    type(obj_eulerblock),  allocatable :: euler(:,:)
    !> [IGLOO-Erosion]: the wall-impact sums per block, zeroed by every solve, valid like source; time-accurate: the
    !  open window's sums (eroded mass, mass [kg]), wallLast the last closed window's, winSpan and lastSpan their
    !  durations [s] (the sums of their steps).
    type(obj_wallblock),   allocatable :: wall(:), wallLast(:)
    real(R8) :: winSpan = 0._R8, lastSpan = 0._R8
    type(obj_material),    allocatable :: material(:)
    logical :: eulSwitch, srcSwitch
    !> Sweep bookkeeping: setup_static ran; reset_state ran since the last solve.
    logical :: staticDone    = .false.
    logical :: stateIsFresh  = .false.
    !> Output generation: -1 before the first reset_state, 0 on the first sweep (untagged files).
    integer :: sweep = -1
    !> Time-accurate step (IGLOO_Mod_Step): the step index, the offer, the step and the stages it is for, the step
    !  give_step accepted and the step it is for, the step taken, its stages and the last one done, its events done;
    !  a run continued from a binary population file (read_population) appends its exit records.
    integer  :: taStep = 0, offerStep = -1, offerStages = 0, givenStep = -1, taStages = 0, taStage = 0
    real(R8) :: offerDt = 0._R8, givenDt = 0._R8, taDt = 0._R8
    logical  :: taEvents = .false., taContinued = .false.
    !> The offer's releases (next_step between steps): their parcels, (material, group, site), the step they are for
    type(obj_particle), allocatable :: offerCand(:)
    integer,            allocatable :: offerAt(:,:)
    integer :: nCand = 0, candStep = -1
    !> The run's clock [s] (every live parcel's time); fixed: by a binary population's time; set: given by set_time
    real(R8) :: taClock = 0._R8
    logical  :: taClockFixed = .false., taTimeSet = .false.
    !> set_output called; the parent's write choice and file tag, in force from the next solve (time-accurate: the
    !  next writeout) until the next call
    logical :: outSet   = .false.
    logical :: outWrite = .true.
    character(len=:), allocatable :: outTag
    !> The last solve wrote its particle files; their tag (unallocated before the first solve)
    logical :: wroteLast = .true.
    character(len=:), allocatable :: tagLast
    !> MPI: the last solve's particle-file indices (stream, material), gathered on the root rank for the merge
    type(partIndex),       allocatable :: pidx(:,:)
    !> Block mode, gas order 2: the owned blocks' faces with a rank-face cell, rankFace(1:2, k) = (block, face), and
    !  the layers the coupler handed, partnerSet(layer, face, block)
    integer, allocatable :: rankFace(:,:)
    logical, allocatable :: partnerSet(:,:,:)
    !> Block mode, steady: the parcels other ranks handed this rank at the last sweep's end, per (material, group), with
    !  their loop locals (the next solve continues them, the next hand-over replaces them); this sweep's outgoing ones
    type(arrivalSet), allocatable :: arrivals(:,:)
    type(outbox) :: sweepBox
    !> Births (birth_pass): the open pass and the last block added in it
    integer :: birthPass = 0, birthLast = 0
    !> Block mode: the parcels this rank handed over since setup_static, at the stages of a time-accurate step, at its
    !  events, at the ends of steady sweeps
    integer(I8) :: nHanded(3) = 0_I8
    !> Block mode, steady: the most hand-overs of one parcel this rank packed since setup_static
    integer :: handMax = 0
    !> the total of the last witness line (reportHandover)
    integer(I8) :: nHandShown = 0_I8
  contains
    procedure, pass(self) :: setup
    procedure, pass(self) :: setup_static
    procedure, pass(self) :: reset_state
    procedure, pass(self) :: set_block_owner
    procedure, pass(self) :: set_partner_face
    procedure, pass(self) :: rank_faces
    procedure, pass(self) :: checkPartnerSet
    procedure, pass(self) :: appendArrivals
    procedure, pass(self) :: arrivalConts
    procedure, pass(self) :: boxHanded
    procedure, pass(self) :: handOverSweep
    procedure, pass(self) :: reportHandover
    procedure, pass(self) :: set_ghost_face
    procedure, pass(self) :: sweepTag
    procedure, pass(self) :: set_output
    procedure, pass(self) :: fileTag
    procedure, pass(self) :: solve
    procedure, pass(self) :: getSourceTerms
    procedure, pass(self) :: writeout
  end type obj_IGLOO

contains

  !> Single-sweep entry point: setup_static followed by reset_state.
  subroutine setup(self, external_gas)
    use Lib_ORION_data
    implicit none
    class(obj_IGLOO), intent(inout)        :: self
    type(orion_data), intent(in), optional :: external_gas

    call self%setup_static(external_gas)
    call self%reset_state()

  end subroutine setup


  !> Once-only setup: input parsing, gas import (`external_gas` or the Tecplot file), block and
  !  geometry allocation, BC tagging and particle pinning; replicated identically on every rank.
  subroutine setup_static(self, external_gas)
    use omp_lib
    use IGLOO_IO
    use IGLOO_IC
    use IGLOO_particles
    use IGLOO_variables
    use IGLOO_allocation
    use IGLOO_IO_INI, only: read_IGLOO_input
    use IGLOO_Lib_Statistics, only: initRandomSeed, statAbort
    use IGLOO_overlap,        only: hasChimeraFaces, buildOverlapMap
    use IGLOO_Mod_MPI,        only: mpi_is_root, mpi_size_, stop_text, check_block_owner, block_mode, mpi_abort_all
    use IGLOO_Mod_Timing,     only: tm_phase, TM_IDLE, TM_INPUT, TM_GASREAD, TM_BLOCKS, TM_IMPORT, TM_PIN
    use IGLOO_Mod_Population, only: loadPopulation, keepOwned
    use IGLOO_Mod_Inject,     only: inletCensus, buildSites
    use IGLOO_Lib_Erosion,    only: erosionOn, eroModelWord, checkErosionInput, setupWall, describeErosion
    use Lib_ORION_data
    implicit none
    class(obj_IGLOO), intent(inout)        :: self
    type(orion_data), intent(in), optional :: external_gas
    type(orion_data)     :: own_gas
    character(len=llen)  :: gasfile
    real(8), allocatable :: pos0(:,:), vel0(:,:), mdot(:), diam(:), temp0(:)
    integer              :: m, g, fam, nthreads, nGhostIn, nGhostMiss, nGhostFar, b, b2, nMoved, nWallFace, nDrop
    integer,  allocatable :: nDualColl(:), nDualFold(:), firstFold(:,:)
    integer               :: nEdgeMoved, nEdgeFixed, nSym(3), nSymFit(3)
    real(R8), allocatable :: worstFold(:)
    character(len=16)    :: dualCodes
    integer, allocatable :: npair(:,:), ncut(:,:), resCount(:)
    character(len=2)     :: method
    integer              :: nTaIn, badCode, nSite, nPoint, nPts, nIn, badB, badF
    character(len=160)   :: codeMsg
    character(len=32)    :: capText
    integer              :: capSt

    if (self%staticDone) then
      write(*,*) ' [IGLOO] setup_static already completed -- repeat call ignored'
      write(*,*) '         (mesh, gas import and pinning are static; use reset_state per sweep)'
      return
    endif

    !> Informational prints are root-gated; contract violations print on every rank.
    if (mpi_is_root) call print_header()
    !> test hook: a per-call shed cap below the child-ID radix (the shed-cap gate); unset, the radix
    call get_environment_variable('IGLOO_TEST_MAX_SHED', capText, status=capSt)
    if (capSt == 0) read(capText, *) shedCap

    nthreads = 1
# if defined (_OPENMP)
    nthreads = OMP_GET_MAX_THREADS()   !> outside the region: no shared write to race on
# endif
    if (nthreads>1 .and. mpi_is_root) then
      write(*,*)" OpenMP threads = ", nthreads
    endif
    !> Rank count, printed only when actually decomposed.
    if (mpi_size_>1 .and. mpi_is_root) then
      write(*,'(A,I0)')" MPI ranks = ", mpi_size_
    endif

    call tm_phase(TM_INPUT)
    call read_IGLOO_input(method,self%srcSwitch,self%eulSwitch,gasfile,pos0,vel0,temp0,mdot,diam)
    call tm_phase(TM_GASREAD)
    if (present(external_gas)) then
      call copyORION(external_gas,own_gas)
    else
      if (mpi_is_root) write(*,*)' >> Background flow field => ',trim(gasfile)
      call read_TECsolfile(gasfile,own_gas)
    endif

    call tm_phase(TM_INPUT)
    call read_cdp_properties(IGLOO_phase_prefix,self%material)
    call checkErosionInput(nm)
    call tm_phase(TM_BLOCKS)
    call allocate_blocks(own_gas,self%material,self%geoblock,self%gasblock, &
                         self%source,self%euler,self%srcSwitch,self%eulSwitch)
    !> Block mode: the owner map of every rank is rank 0's, one rank per block
    call check_block_owner(nb)
    if (block_mode() .and. mpi_is_root) write(*,'(A,I0,A,I0,A)') ' [IGLOO] block mode: ', nb, ' blocks on ', &
      mpi_size_, ' ranks (each integrates the parcels of its blocks)'
    !> 2D mesh: drop the out-of-plane body-acceleration component.
    if (mesh2D .and. bodyForce .and. bodyAccel(3) /= 0._R8) then
      write(*,*) ' [WARNING] 2D mesh: zeroing out-of-plane body-accel z-component'
      bodyAccel(3) = 0._R8
      bodyForce    = any(bodyAccel /= 0._R8)
      srcBodyForce = sourceSwitch .and. bodyForce
    endif
    call tm_phase(TM_IMPORT)
    call import_gas(own_gas,self%gasblock)
    call tm_phase(TM_INPUT)
    !> 2.5D notice: DB injection with an out-of-plane velocity.
    if (mesh2D .and. mpi_is_root) then
      if (allocated(vel0)) then
        if (any(vel0(:,3) /= 0._R8 .and. abs(vel0(:,3)) < threshold)) &
          write(*,'(A)') '  >> DB injection carries wp /= 0 (2.5D)'
      endif
    endif
    call read_cdp_bc_file(IGLOO_phase_prefix,self%material,self%geoblock,self%gasblock)
    !> Block mode: every block's inflow cells hold its owner's gas flow, as one rank's do (pinning reads them)
    if (block_mode()) call shareInflowGas(self%geoblock)
    !> [IGLOO-Erosion]: the faces holding a wall cell and their sums (an empty entry per block otherwise).
    call setupWall(self%geoblock, self%wall, nm, nWallFace)
    if (erosionOn .and. mpi_is_root) then
      write(*,'(A,I0,A)') ' [IGLOO] wall erosion: ', nWallFace, ' block face(s) with wall cells (codes 301, 103, 104)'
      do m = 1, nm
        write(*,'(A)') '         material '//trim(self%material(m)%matName)//': '//trim(adjustl(eroModelWord(m)))
        if (len(describeErosion(m)) > 0) write(*,'(A)') '           '//describeErosion(m)
      enddo
      if (nWallFace == 0) write(*,'(A)') ' [WARNING] [IGLOO-Erosion] no wall cell in the boundary file: no OUTPUT/wall.tec'
    endif
    call tm_phase(TM_BLOCKS)
    call buildInterfaceLinks(self%geoblock, self%links, self%donors)
    if (mpi_is_root) call reportNonAligned(self%links)
    !> Block mode: no chimera (102) or 103 connection across two ranks' blocks
    if (block_mode()) call refuseCrossRank(self%geoblock)
    self%connFaces = hasConnectedFaces(self%geoblock)
    if (timeAccurate .and. hasChimeraFaces(self%geoblock)) &
      error stop 'IGLOO: [IGLOO-Numerics] time-accurate = true takes no chimera face (102)'
    !> Time-accurate inlet faces need parcels-per-cell; an injecting run takes no code the pinning finds no payload in
    nTaIn = 0
    if (timeAccurate) then
      call inletCensus(self%geoblock, nTaIn, badCode)
      if (nTaIn > 0 .and. perCell < 0) error stop 'IGLOO: [IGLOO-Numerics] time-accurate = true with inlet faces '// &
                                                  'needs [IGLOO-BC] parcels-per-cell (0 = no injection)'
      if (perCell > 0 .and. badCode > 0) then
        write(codeMsg, '(A,I0,A)') 'IGLOO: [IGLOO-Numerics] time-accurate = true injects through codes 401-403, '// &
          '411 and 413 only: the bc file holds code ', badCode, ' (no inlet payload)'
        call stop_text(trim(codeMsg))
      endif
    endif
    !> The steady face pinning reads each pinned cell's inlet payload; a 0-group line pins nothing
    if (.not. timeAccurate .and. method == 'FB' .and. .not. all(self%material(:)%bornOnly)) then
      call inletCensus(self%geoblock, nIn, badCode, badB, badF)
      if (badCode > 0) then
        write(codeMsg, '(A,3(I0,A))') 'IGLOO: a steady run injects through codes 401-403, 411 and 413 only: the bc '// &
          'file holds code ', badCode, ' on block ', badB, ' face ', badF, ' (no inlet payload)'
        call stop_text(trim(codeMsg))
      endif
    endif
    if (hasChimeraFaces(self%geoblock)) then
      call buildOverlapMap(self%geoblock, self%ovl, npair, ncut)
      if (mpi_is_root) then
        do b = 1, size(npair, 1); do b2 = 1, size(npair, 2)
          if (npair(b, b2) > 0) write(*,'(A,3(I0,A))') ' [IGLOO] chimera overlap: ', npair(b, b2), &
            ' cells of block ', b, ' covered by block ', b2
          if (ncut(b, b2) > 0) write(*,'(A,3(I0,A))') ' [IGLOO] chimera overlap: ', ncut(b, b2), &
            ' cells of block ', b, ' cut by the boundary of block ', b2
        enddo; enddo
      endif
    endif
    if (ord2) then
      call assembleInterfaceDual(self%geoblock, self%gasblock, self%links, self%classes, nMoved, dualCodes, &
                                 nEdgeMoved, nEdgeFixed)
      if (mpi_is_root .and. nMoved > 0) write(*,'(A,2(I0,A))') ' [IGLOO] gas-order-2 dual across ' &
        //trim(dualCodes)//' faces: ', size(self%classes), ' vertex classes, ', nMoved, ' ghost nodes at partner centres'
      if (mpi_is_root .and. nEdgeMoved + nEdgeFixed > 0) write(*,'(A,2(I0,A))') ' [IGLOO] gas-order-2 dual ring: ', &
        nEdgeMoved, ' edge ghost nodes from the partner blocks, ', nEdgeFixed, ' completed as parallelograms'
      call symmetryDual(self%geoblock, self%gasblock, nSym, nSymFit)
      if (mpi_is_root .and. sum(nSym) > 0) write(*,'(A,3(I0,A))') ' [IGLOO] gas-order-2 ghosts of symmetry planes: ', &
        nSym(1), ' mirror nodes behind a plane, ', nSym(2), ' behind the edge of two planes, ', nSym(3), &
        ' behind the corner of three'
      if (mpi_is_root .and. sum(nSym) > 0) write(*,'(A,3(I0,A))') ' [IGLOO] even fit at symmetry planes: ', nSymFit(1), &
        ' of the nodes behind a plane, ', nSymFit(2), ' behind an edge and ', nSymFit(3), &
        ' behind a corner have the next node on the normal; the others are plain mirror images'
      call buildGhostLinks(self%gasblock, self%geoblock, nGhostIn, nGhostMiss, nGhostFar)
      !> Block mode: the rank faces the coupler fills (set_partner_face), and what the ghost links read of them
      if (block_mode()) call buildRankFaces(self)
      if (mpi_is_root .and. nGhostIn + nGhostMiss > 0) write(*,'(A,2(I0,A))') &
        ' [IGLOO] ghost nodes at connected faces: ', nGhostIn, ' interpolated, ', nGhostMiss, ' not covered'
      if (mpi_is_root .and. nGhostFar > 0) write(*,'(A,I0)') &
        ' [IGLOO] chimera ghost nodes located away from their ATLAS donors: ', nGhostFar
      !> the dual cells no point-in-cell test tiles, counted once: a search that none of them accepts takes the
      !  nearest candidate (findDualCell)
      allocate(nDualColl(nb), nDualFold(nb), firstFold(3, nb), worstFold(nb))
      call scanDualCells(self%gasblock, nDualColl, nDualFold, worstFold, firstFold)
      if (mpi_is_root .and. sum(nDualColl) + sum(nDualFold) > 0) then
        write(*,'(A,2(I0,A))') ' [IGLOO] gas-order-2 dual cells: ', sum(nDualColl), ' collapsed (coincident nodes), ', &
          sum(nDualFold), ' folded (a corner Jacobian not positive)'
        do b = 1, nb
          if (nDualFold(b) > 0) write(*,'(A,I0,A,I0,A,F7.3,A,3(1X,I0))') ' [WARNING] block ', b, ': ', nDualFold(b), &
            ' folded dual cell(s), worst scaled Jacobian ', worstFold(b), ', first at dual cell', firstFold(:, b)
        enddo
      endif
      deallocate(nDualColl, nDualFold, firstFold, worstFold)
    endif
    call tm_phase(TM_PIN)
    call initRandomSeed(rng_seed)   ! before pinning: stochastic injection diameters
    !> block mode: a release's draw is its site's rank's alone, so its failure ends every rank
    if (block_mode()) statAbort => mpi_abort_all
    fam = 0
    nSite = 0
    nPoint = 0
    do m = 1, nm
      self%material(m)%mID = m
      if (self%material(m)%bornOnly) cycle
      allocate(self%material(m)%group(1:self%material(m)%ngroups))
      call self%material(m)%assign_material2group()
      do g = 1, self%material(m)%ngroups
        fam = fam + 1
        associate(gr => self%material(m)%group(g))
        gr%gID   = g
        gr%famID = fam
        if (timeAccurate .and. nTaIn > 0 .and. perCell > 0) then
          !> Time-accurate injection: the steady pinning of the inlet faces, its points the group's sites
          call pin_particles(gr, self%geoblock, self%gasblock, 'FB', pos0,vel0,temp0,mdot,diam, fam, gr%nparticles)
          call dropZeroFlow(gr, self%geoblock, fam, nDrop)
          if (mpi_is_root .and. nDrop > 0) write(*,'(A,I0,A,I0,A)') ' [IGLOO] family ', fam, ': ', nDrop, &
            ' parcel(s) of inlet cells with a zero loading (field 1 = 0) not injected'
          call buildSites(gr, self%geoblock, nPts)
          nSite  = nSite + size(gr%site)
          nPoint = nPoint + nPts
        elseif (timeAccurate) then
          !> Time-accurate: no pinned population; the parcels come from the population file
          gr%nparticles = 0
          gr%nactive    = 0
          allocate(gr%particle(0))
        else
        call pin_particles(gr, self%geoblock, self%gasblock, method, pos0,vel0,temp0,mdot,diam, fam, gr%nparticles)
        !> A boundary parcel of a cell that injects nothing for this family -- a 401 of field 1 zero (ATLAS's 401 of
        !  krho 0, a phase without inlet keys at an inflow grain), a 402/403 of gp zero -- would carry zero mass from
        !  the inlet to its exit: dropped once every parcel is pinned, so the parcels kept keep their pinning draws (the
        !  per-parcel streams, seeded from the ID each sweep, follow the IDs the kept parcels are renumbered to).
        call dropZeroFlow(gr, self%geoblock, fam, nDrop)
        if (mpi_is_root .and. nDrop > 0) write(*,'(A,I0,A,I0,A)') ' [IGLOO] family ', fam, ': ', nDrop, &
          ' parcel(s) of inlet cells with a zero loading (field 1 = 0) not injected'
        endif
        !> Pin-time census, never overwritten.
        gr%nInjected = gr%nparticles
        gr%lastID    = gr%nInjected
        !> every child generation's IDs must fit an int64 (every rank stops: the same numbers on each)
        if (gr%brkupHasChild .and. childGenCap(gr%nInjected) < CHILD_GENS) then
          write(*,'(A,I0,A,I0,A)') ' [IGLOO] family ', fam, ': ', gr%nInjected, ' pinned parcels shed breakup children: '// &
            'the IDs of their 4th generation would pass 2**63 - 1 (at most 9214148 pinned parcels in such a family)'
          error stop 'IGLOO: a family that sheds breakup children has more than 9214148 pinned parcels'
        endif
        end associate
      enddo
    enddo
    if (mpi_is_root .and. timeAccurate .and. nTaIn > 0 .and. perCell > 0) write(*,'(A,I0,A,I0,A,I0)') &
      ' IGLOO: time-accurate injection: ', nSite, ' sites, ', nPoint, ' points, parcels-per-cell = ', perCell
    !> Each born-only line: one group, never injected, after every injected family.
    do m = 1, nm
      if (.not. self%material(m)%bornOnly) cycle
      self%material(m)%ngroups = 1
      allocate(self%material(m)%group(1:1))
      call self%material(m)%assign_material2group()
      fam = fam + 1
      associate(gr => self%material(m)%group(1))
      gr%gID       = 1
      gr%famID     = fam
      gr%nInjected = 0
      gr%nparticles = 0
      gr%nactive   = 0
      allocate(gr%particle(0))
      end associate
    enddo
    nfam = fam
    !> The ID offset of each residue-on group's residues in its carried material: the parcels of the earlier groups
    !  naming it; a coupler's births come after every residue.
    allocate(resCount(nm)); resCount = 0
    do m = 1, nm
      do g = 1, self%material(m)%ngroups
        associate(gr => self%material(m)%group(g))
        if (gr%resOn) then
          gr%resBase = resCount(gr%carriedID)
          resCount(gr%carriedID) = resCount(gr%carriedID) + gr%nInjected
        endif
        end associate
      enddo
    enddo
    do m = 1, nm
      self%material(m)%birthBase = resCount(m)
    enddo
    !> Time-accurate: model 1 only, then the initial population
    if (timeAccurate) call loadPopulation(self%material, self%geoblock, self%taClock, self%taClockFixed)
    !> block mode: each rank keeps the parcels of its blocks (every rank read the whole file)
    if (timeAccurate) call keepOwned(self%material)
    call tm_phase(TM_IDLE)
    self%staticDone = .true.

  end subroutine setup_static


  !> Per-sweep state restore: puts the pinned population back to its injection state and
  !  re-imports the gas when `external_gas` is given. Must run before every `solve`.
  subroutine reset_state(self, external_gas)
    use IGLOO_variables,      only: nm, nb, timeAccurate
    use IGLOO_allocation,     only: import_gas
    use IGLOO_Lib_Statistics, only: rngSeedFor
    use Lib_ORION_data
    implicit none
    class(obj_IGLOO), intent(inout)        :: self
    type(orion_data), intent(in), optional :: external_gas
    type(orion_data) :: own_gas
    integer :: m, g, ip, b, fam

    !> Next output generation (shared by the solve/writeout pair).
    self%sweep = self%sweep + 1

    !> Re-import the gas field values (the mesh is static); cell%mdotGas is not refreshed.
    if (present(external_gas)) then
      call copyORION(external_gas, own_gas)
      call import_gas(own_gas, self%gasblock)
      !> the import zeroes the unowned blocks, the partner layers with them: they are handed again
      if (allocated(self%partnerSet)) self%partnerSet = .false.
    endif

    !> A parent's ghost faces hold for one sweep only.
    do b = 1, nb
      self%gasblock(b)%ghostExternal = .false.
    enddo
    !> Time-accurate: the population persists; the step interface advances it (IGLOO_Mod_Step).
    if (timeAccurate) return

    !> Absorption and removal: the mass each material held per cell last sweep, the shares of this sweep's.
    call keepHeldMass(self%source)
    !> Drop last sweep's source/euler accumulators (all of them); solve re-allocates them at the right shape.
    if (allocated(self%mirrored)) deallocate(self%mirrored)
    do b = 1, nb
      if (allocated(self%source(b)%sourceMass)) deallocate(self%source(b)%sourceMass)
      if (allocated(self%source(b)%sourceMom))  deallocate(self%source(b)%sourceMom)
      if (allocated(self%source(b)%sourceEn))   deallocate(self%source(b)%sourceEn)
      do fam = 1, size(self%euler, 2)
        if (allocated(self%euler(b,fam)%density))     deallocate(self%euler(b,fam)%density)
        if (allocated(self%euler(b,fam)%velocity))    deallocate(self%euler(b,fam)%velocity)
        if (allocated(self%euler(b,fam)%temperature)) deallocate(self%euler(b,fam)%temperature)
        if (allocated(self%euler(b,fam)%np))          deallocate(self%euler(b,fam)%np)
      enddo
    enddo

    do m = 1, nm
      do g = 1, self%material(m)%ngroups
        associate(gr => self%material(m)%group(g))
        !> Counts: drop last sweep's children and restore the pin-time census.
        gr%nparticles = gr%nInjected
        gr%nactive    = gr%nInjected
        if (size(gr%particle) /= gr%nInjected) &
          call resizeParticleArray(gr%particle, gr%nInjected)
        !> Shed and residue lists are re-allocated by solve.
        if (allocated(gr%shed))  deallocate(gr%shed)
        if (allocated(gr%resid)) deallocate(gr%resid)

        !> Restore each particle's injection state (same stochastic diameter draw every sweep).
        do ip = 1, gr%nInjected
          associate(part => gr%particle(ip))
          part%ID = ip
          part%parentID = 0
          part%newborn  = .false.
          part%shedChild = .false.
          !> Re-seed the particle's RNG stream from (rng_seed, famID, ID).
          part%rngState = rngSeedFor(gr%famID, part%ID)
          part%d  = part%dInj
          !> Assigned/DB streams only: BC streams re-derive tp and mdot at injection.
          if (all(part%iInj == [0,0,0,0])) then
            part%tp   = part%tpInj
            part%mdot = part%mdotInj
          endif
          !> time == 0 is integrate's "needs injection init" flag.
          part%time        = 0._R8
          part%lost        = .false.
          part%exitFace    = 0
          part%gasExitFace = 0
          part%Af          = 0._R8
          part%exitCode    = 0
          part%exitCell    = 0
          part%gone  = .false.
          part%wasin = .false.
          part%Ncell = 0
          part%angle = 0._R8
          !> block mode: a pinned parcel starts unhanded, with no sheds on other ranks
          part%handTo = 0
          part%nShed  = 0
          part%i     = part%iInj
          part%iold  = [0,0,0,0]
          end associate
        enddo

        !> ODE sizing first, then group properties.
        call gr%setup_particleODE()
        call gr%assign_group2particle()
        end associate
      enddo
    enddo

    self%stateIsFresh = .true.

  end subroutine reset_state


  !> A parent's gas ghost ring on face f of block b, for the next solve only (reset_state drops it):
  !  the values at the face's ghost nodes over its interior range, gas-order 2. They replace the
  !  ring's own fill there (a non-positive scalar falls back to the interior cell's), a connected
  !  face keeps them instead of the interpolated ones, and the edge and corner nodes beside the face
  !  are extrapolated from them. Call after reset_state, before solve.
  subroutine set_ghost_face(self, b, f, density, velocity, temperature, mil, kl, gam, R)
    use IGLOO_variables, only: ord2
    implicit none
    class(obj_IGLOO), intent(inout) :: self
    integer,          intent(in)    :: b, f
    real(R8),         intent(in)    :: density(:,:,:), velocity(:,:,:)
    real(R8),         intent(in)    :: temperature(:,:), mil(:,:), kl(:,:), gam(:,:), R(:,:)
    if (.not. ord2) error stop 'IGLOO: set_ghost_face: the ghost ring exists only under gas-order 2'
    if (b < 1 .or. b > size(self%gasblock)) error stop 'IGLOO: set_ghost_face: the block is not in the mesh'
    call self%gasblock(b)%setGhostFace(f, density, velocity, temperature, mil, kl, gam, R)
  end subroutine set_ghost_face


  !> Block mode: owner(b) = the rank that integrates block b, the same array on every rank (setup_static checks
  !  it). Before setup_static. Without it, or at one rank, the parcels are striped over the ranks (owns_particle).
  subroutine set_block_owner(self, owner)
    use IGLOO_Mod_MPI, only: store_block_owner, mpi_abort_all
    implicit none
    class(obj_IGLOO), intent(inout) :: self
    integer,          intent(in)    :: owner(:)
    if (self%staticDone) call mpi_abort_all('IGLOO: set_block_owner: after setup_static (call it before)')
    call store_block_owner(owner)
  end subroutine set_block_owner


  !> Block mode, gas order 2: the gas of the partner cells behind face f of owned block b, layer 1 (the partner's
  !  cell at the face) or 2 (the next one inward; a partner one cell thick repeats layer 1), over the face's cell range;
  !  the face's cells that are no rank face are skipped. No-op at gas order 1, at one rank, without a map.
  subroutine set_partner_face(self, b, f, layer, density, velocity, temperature, mil, kl, gam, R)
    use IGLOO_variables, only: ord2
    use IGLOO_Mod_MPI,   only: block_mode, owns_block, mpi_abort_all
    implicit none
    class(obj_IGLOO), intent(inout) :: self
    integer,          intent(in)    :: b, f, layer
    real(R8),         intent(in)    :: density(:,:,:), velocity(:,:,:)
    real(R8),         intent(in)    :: temperature(:,:), mil(:,:), kl(:,:), gam(:,:), R(:,:)
    integer :: m, n, c(3), nm, nn
    if (.not. (ord2 .and. block_mode())) return
    if (b < 1 .or. b > size(self%geoblock)) call mpi_abort_all('IGLOO: set_partner_face: the block is not in the mesh')
    if (.not. owns_block(b)) call mpi_abort_all('IGLOO: set_partner_face: a block another rank owns')
    if (f < 1 .or. f > 6 .or. layer < 1 .or. layer > 2) call mpi_abort_all('IGLOO: set_partner_face: face 1-6, layer 1 or 2')
    associate(face => self%geoblock(b)%face(f))
    nm = face%Nm; nn = face%Nn
    if (size(density, 1) /= size(self%gasblock(b)%density, 1)) &
      call mpi_abort_all('IGLOO: set_partner_face: density does not hold the gas''s species count')
    if (size(density, 2) /= nm .or. size(density, 3) /= nn) &
      call mpi_abort_all('IGLOO: set_partner_face: density is not the face''s cell range')
    if (size(velocity, 1) /= 3) call mpi_abort_all('IGLOO: set_partner_face: velocity does not hold 3 components')
    if (size(velocity, 2) /= nm .or. size(velocity, 3) /= nn) &
      call mpi_abort_all('IGLOO: set_partner_face: velocity is not the face''s cell range')
    if (size(temperature, 1) /= nm .or. size(temperature, 2) /= nn) &
      call mpi_abort_all('IGLOO: set_partner_face: temperature is not the face''s cell range')
    if (size(mil, 1) /= nm .or. size(mil, 2) /= nn) &
      call mpi_abort_all('IGLOO: set_partner_face: mil is not the face''s cell range')
    if (size(kl, 1) /= nm .or. size(kl, 2) /= nn) &
      call mpi_abort_all('IGLOO: set_partner_face: kl is not the face''s cell range')
    if (size(gam, 1) /= nm .or. size(gam, 2) /= nn) &
      call mpi_abort_all('IGLOO: set_partner_face: gam is not the face''s cell range')
    if (size(R, 1) /= nm .or. size(R, 2) /= nn) &
      call mpi_abort_all('IGLOO: set_partner_face: R is not the face''s cell range')
    do n = 1, face%Nn
      do m = 1, face%Nm
        if (.not. rankFaceCell(face%cell(m,n))) cycle
        associate(cell => face%cell(m,n), gb => self%gasblock(face%cell(m,n)%connection(1)))
        c = partnerCell(self%geoblock(cell%connection(1)), cell, layer)
        gb%density(:, c(1), c(2), c(3)) = density(:, m, n)
        gb%velocity(:, c(1), c(2), c(3)) = velocity(:, m, n)
        gb%temperature(c(1), c(2), c(3)) = temperature(m, n)
        gb%mil(c(1), c(2), c(3)) = mil(m, n); gb%kl(c(1), c(2), c(3)) = kl(m, n)
        gb%gam(c(1), c(2), c(3)) = gam(m, n); gb%R(c(1), c(2), c(3))  = R(m, n)
        end associate
      enddo
    enddo
    end associate
    if (allocated(self%partnerSet)) self%partnerSet(layer, f, b) = .true.
  end subroutine set_partner_face


  !> Block mode, gas order 2: the faces (block, face) of the owned blocks holding a rank-face cell; empty otherwise.
  function rank_faces(self) result(rf)
    implicit none
    class(obj_IGLOO), intent(in) :: self
    integer, allocatable :: rf(:,:)
    if (allocated(self%rankFace)) then
      rf = self%rankFace
    else
      allocate(rf(2, 0))
    endif
  end function rank_faces


  !> Block mode, gas order 2: every rank face's two layers were handed (set_partner_face) at least once.
  subroutine checkPartnerSet(self)
    use IGLOO_Mod_MPI, only: mpi_abort_all
    implicit none
    class(obj_IGLOO), intent(in) :: self
    character(len=200) :: msg
    integer :: k, g
    if (.not. allocated(self%rankFace)) return
    do k = 1, size(self%rankFace, 2)
      do g = 1, 2
        if (self%partnerSet(g, self%rankFace(2,k), self%rankFace(1,k))) cycle
        write(msg, '(A,I0,A,I0,A,I0,A)') 'IGLOO: block mode: the partner gas of block ', self%rankFace(1,k), &
          ' face ', self%rankFace(2,k), ' layer ', g, ' was never handed (set_partner_face)'
        call mpi_abort_all(trim(msg))
      enddo
    enddo
  end subroutine checkPartnerSet


  !> A face cell connected (101, 201) to a block another rank owns.
  logical function rankFaceCell(cell)
    use IGLOO_data_block, only: obj_bc_cell
    use IGLOO_Mod_MPI,    only: owns_block
    implicit none
    type(obj_bc_cell), intent(in) :: cell
    rankFaceCell = .false.
    if (cell%bcdef /= 101 .and. cell%bcdef /= 201) return
    if (cell%connection(1) <= 0) return
    rankFaceCell = .not. owns_block(cell%connection(1))
  end function rankFaceCell


  !> The partner cell of a connected face cell at layer g (1: the cell at the partner's face connectionFace, 2: the next
  !  one inward, a partner one cell thick repeating layer 1): MOSE's ghost layer g of the face.
  function partnerCell(pgeo, cell, g) result(c)
    use IGLOO_data_block, only: obj_bc_cell
    implicit none
    type(obj_block),   intent(in) :: pgeo
    type(obj_bc_cell), intent(in) :: cell
    integer,           intent(in) :: g
    integer :: c(3), np(3), ax, d
    integer, parameter :: INWARD(6) = [1, -1, 1, -1, 1, -1]
    np = [pgeo%Nx, pgeo%Ny, pgeo%Nz]
    ax = (cell%connectionFace + 1)/2
    d = min(g, np(ax)) - 1
    c = cell%connection(2:4)
    c(ax) = c(ax) + d*INWARD(cell%connectionFace)
  end function partnerCell


  !> Block mode: each block's inflow cells (401-403, 411, 413) take mdotGas and uGasFace from the block's owner, the
  !  only rank whose gas they were seeded from (initMdotGas); every rank then pins every block as one rank does.
  subroutine shareInflowGas(geoblock)
    use IGLOO_Mod_MPI, only: mpi_bcast_r8_array, block_owner_of
    implicit none
    type(obj_block), intent(inout) :: geoblock(:)
    real(R8), allocatable :: v(:)
    integer :: b, f, m, n, k, pass
    do b = 1, size(geoblock)
      do pass = 1, 3
        k = 0
        do f = 1, 6
          do n = 1, geoblock(b)%face(f)%Nn
            do m = 1, geoblock(b)%face(f)%Nm
              associate(cell => geoblock(b)%face(f)%cell(m,n))
              select case (cell%bcdef)
              case (401:403, 411, 413)
                if (pass == 2) v(k+1:k+4) = [cell%mdotGas, cell%uGasFace]
                if (pass == 3) then
                  cell%mdotGas = v(k+1); cell%uGasFace = v(k+2:k+4)
                endif
                k = k + 4
              end select
              end associate
            enddo
          enddo
        enddo
        if (pass == 1) then
          if (k == 0) exit
          allocate(v(k))
        endif
        if (pass == 2) call mpi_bcast_r8_array(v, k, block_owner_of(b))
      enddo
      if (allocated(v)) deallocate(v)
    enddo
  end subroutine shareInflowGas


  !> Block mode: a chimera (102) face cell with a donor in a block, or a 103 face cell connected to a block,
  !  that another rank owns stops the run (chimera across ranks is not supported; MOSE takes 103 as a wall, IGLOO as a
  !  connection).
  subroutine refuseCrossRank(geoblock)
    use IGLOO_Mod_MPI, only: block_owner_of, mpi_abort_all
    implicit none
    type(obj_block), intent(in) :: geoblock(:)
    character(len=240) :: msg
    integer :: b, f, m, n, d
    do b = 1, size(geoblock)
      do f = 1, 6
        do n = 1, geoblock(b)%face(f)%Nn
          do m = 1, geoblock(b)%face(f)%Nm
            associate(cell => geoblock(b)%face(f)%cell(m,n))
            select case (cell%bcdef)
            case (102)
              do d = 1, cell%chimN(1)
                if (block_owner_of(cell%chimDonor(d,1)) == block_owner_of(b)) cycle
                write(msg, '(A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'IGLOO: block mode: block ', b, ' (rank ', &
                  block_owner_of(b), ') face ', f, ' is a chimera face (102) with donor block ', cell%chimDonor(d,1), &
                  ' on rank ', block_owner_of(cell%chimDonor(d,1)), ': chimera across ranks is not supported'
                call mpi_abort_all(trim(msg))
              enddo
            case (103)
              if (cell%connection(1) <= 0) cycle
              if (block_owner_of(cell%connection(1)) == block_owner_of(b)) cycle
              write(msg, '(A,I0,A,I0,A,I0,A,I0,A)') 'IGLOO: block mode: block ', b, ' face ', f, &
                ' is a 103 face connected to block ', cell%connection(1), ' on rank ', &
                block_owner_of(cell%connection(1)), ': a 103 connection across ranks is not supported'
              call mpi_abort_all(trim(msg))
            end select
            end associate
          enddo
        enddo
      enddo
    enddo
  end subroutine refuseCrossRank


  !> Block mode, gas order 2: the faces of the owned blocks holding a rank-face cell (rank_faces), and the refusal of a
  !  ghost link of an owned block whose dual cell, in another rank's block, reads with a weight a cell outside the
  !  two layers set_partner_face fills (a ring node of that block: the cells its linear fill reads, 1-2 or N-1..N
  !  along each direction it lies beyond).
  subroutine buildRankFaces(self)
    use IGLOO_variables,  only: mesh2D
    use IGLOO_Mod_MPI,    only: owns_block, mpi_abort_all, mpi_allreduce_sum_i4_array, mpi_rank_
    implicit none
    class(obj_IGLOO), intent(inout) :: self
    type :: cellMask
      logical, allocatable :: c(:,:,:)
    end type cellMask
    type(cellMask), allocatable :: cov(:)
    integer, allocatable :: tmp(:,:)
    integer :: b, f, m, n, g, l, k, nn, idx(3,8), lo(3), hi(3), i, j, kk, np(3), c(3), nf
    character(len=240) :: msg
    logical :: any101
    integer :: nbad(1)
    nf = merge(4, 6, mesh2D)
    allocate(cov(size(self%gasblock)), tmp(2, 6*size(self%geoblock)))
    nn = 0
    do b = 1, size(self%geoblock)
      if (.not. owns_block(b)) cycle
      do f = 1, nf
        any101 = .false.
        do n = 1, self%geoblock(b)%face(f)%Nn
          do m = 1, self%geoblock(b)%face(f)%Nm
            associate(cell => self%geoblock(b)%face(f)%cell(m,n))
            if (.not. rankFaceCell(cell)) cycle
            any101 = .true.
            np = [self%geoblock(cell%connection(1))%Nx, self%geoblock(cell%connection(1))%Ny, &
                  self%geoblock(cell%connection(1))%Nz]
            if (.not. allocated(cov(cell%connection(1))%c)) then
              allocate(cov(cell%connection(1))%c(np(1), np(2), np(3)))
              cov(cell%connection(1))%c = .false.
            endif
            do g = 1, 2
              c = partnerCell(self%geoblock(cell%connection(1)), cell, g)
              cov(cell%connection(1))%c(c(1), c(2), c(3)) = .true.
            enddo
            end associate
          enddo
        enddo
        if (any101) then
          nn = nn + 1
          tmp(:, nn) = [b, f]
        endif
      enddo
    enddo
    self%rankFace = tmp(:, 1:nn)
    allocate(self%partnerSet(2, 6, size(self%geoblock)))
    self%partnerSet = .false.
    !> every weighted node of every link into another rank's block: the cells it reads must be covered
    nbad = 0
    do b = 1, size(self%gasblock)
      if (.not. owns_block(b)) cycle
      do l = 1, size(self%gasblock(b)%glink)
        associate(gl => self%gasblock(b)%glink(l))
        if (gl%sb <= 0) cycle
        if (owns_block(gl%sb)) cycle
        np = [self%gasblock(gl%sb)%Nx, self%gasblock(gl%sb)%Ny, self%gasblock(gl%sb)%Nz]
        call dualNodeList(gl%sc, mesh2D, nn, idx)
        do k = 1, nn
          if (gl%w(k) == 0._R8) cycle
          do i = 1, 3
            lo(i) = idx(i,k); hi(i) = idx(i,k)
            if (idx(i,k) < 1)     then; lo(i) = 1;           hi(i) = min(2, np(i)); endif
            if (idx(i,k) > np(i)) then; lo(i) = max(np(i) - 1, 1); hi(i) = np(i);   endif
          enddo
          do kk = lo(3), hi(3); do j = lo(2), hi(2); do i = lo(1), hi(1)
            if (allocated(cov(gl%sb)%c)) then
              if (cov(gl%sb)%c(i, j, kk)) cycle
            endif
            if (nbad(1) == 0) write(msg, '(A,I0,A,3(1X,I0),A,I0,A)') 'IGLOO: block mode, gas order 2: a ghost node '// &
              'of block ', b, ' at', gl%gi, gl%gj, gl%gk, ' reads a cell of block ', gl%sb, &
              ' (another rank''s) beyond the two layers at the shared face'
            nbad(1) = nbad(1) + 1
          enddo; enddo; enddo
        enddo
        end associate
      enddo
    enddo
    !> one verdict on every rank: a rank that found such a node names the first, then every rank stops
    if (nbad(1) > 0) write(*,'(A,I0,A)') ' [IGLOO rank ', mpi_rank_, '] '//trim(msg)
    call mpi_allreduce_sum_i4_array(nbad, 1)
    if (nbad(1) > 0) call mpi_abort_all('IGLOO: block mode, gas order 2: a ghost node reads a cell of another '// &
      'rank''s block beyond the two layers at the shared face: not supported across ranks')
  end subroutine buildRankFaces


  !> The dual nodes of dual cell c in getVertices order (obj_block's dualNodes, which is private there).
  pure subroutine dualNodeList(c, planar, nn, idx)
    implicit none
    integer, intent(in)  :: c(3)
    logical, intent(in)  :: planar
    integer, intent(out) :: nn, idx(3,8)
    if (planar) then
      nn = 4
      idx(:,1:4) = reshape([c(1)-1, c(2)-1, 1,  c(1), c(2)-1, 1,  c(1), c(2), 1,  c(1)-1, c(2), 1], [3, 4])
    else
      nn = 8
      idx = reshape([c(1)-1, c(2)-1, c(3)-1,  c(1)-1, c(2)-1, c(3),  c(1)-1, c(2), c(3),  c(1)-1, c(2), c(3)-1, &
                     c(1),   c(2)-1, c(3)-1,  c(1),   c(2)-1, c(3),  c(1),   c(2), c(3),  c(1),   c(2), c(3)-1], [3, 8])
    endif
  end subroutine dualNodeList


  !> Block mode: the parcels handed over since setup_static, summed over the ranks, printed by root when the total
  !  moved since the last line (a run's last such line is its total; none without a hand-over), with steady sweeps the
  !  most hand-overs of one parcel. Collective; nothing at one rank or without a map.
  subroutine reportHandover(self)
    use IGLOO_Mod_MPI, only: block_mode, mpi_allreduce_sum_i8_array, mpi_allreduce_max_i4_array, mpi_is_root
    implicit none
    class(obj_IGLOO), intent(inout) :: self
    integer(I8) :: c(3)
    integer :: h(1)
    if (.not. block_mode()) return
    c = self%nHanded
    call mpi_allreduce_sum_i8_array(c, 3)
    !> the steady sweeps' most of one parcel (c(3) is the same on every rank)
    h(1) = 0
    if (c(3) > 0) then
      h(1) = self%handMax
      call mpi_allreduce_max_i4_array(h, 1)
    endif
    if (sum(c) == self%nHandShown) return
    self%nHandShown = sum(c)
    if (.not. mpi_is_root) return
    if (c(3) > 0) then
      write(*,'(A,I0,A,I0,A,I0,A,I0,A,I0)') ' [IGLOO] block mode: parcels handed over ', sum(c), &
        ' (stages ', c(1), ', events ', c(2), ', sweeps ', c(3), '), the most of one parcel ', h(1)
    else
      write(*,'(A,I0,A,I0,A,I0,A,I0,A)') ' [IGLOO] block mode: parcels handed over ', sum(c), &
        ' (stages ', c(1), ', events ', c(2), ', sweeps ', c(3), ')'
    endif
  end subroutine reportHandover


  !> The births' IDs less birthBase (gid) and their count over the ranks (nAll): at one rank or without a map their
  !  order, e; in block mode offset(pass, block) + k over the (pass, block) counts of every rank (pass-major, then
  !  block), k the birth's place among this rank's births of its (pass, block), and root prints the births per pass
  !  of material matName when there are any. Collective in block mode (every rank, births or none).
  subroutine birthIDs(births, nPass, nbk, matName, gid, nAll)
    use IGLOO_data_phases, only: shedList
    use IGLOO_Mod_MPI,     only: block_mode, mpi_allreduce_sum_i4_array, mpi_allreduce_max_i4_array, mpi_abort_all, &
                                 mpi_size_, mpi_rank_, mpi_is_root
    implicit none
    type(shedList), intent(in) :: births
    integer,        intent(in) :: nPass, nbk
    character(len=*), intent(in) :: matName
    integer(I8), allocatable, intent(out) :: gid(:)
    integer,        intent(out) :: nAll
    integer, allocatable :: cnt(:), off(:), kin(:)
    integer :: e, k, np, pr(2), rmx, rmn, p
    character(len=200) :: msg
    allocate(gid(max(1, births%n)))
    do e = 1, births%n
      gid(e) = int(e, I8)
    enddo
    nAll = births%n
    if (.not. block_mode()) return
    !> the same number of birth passes on every rank (the offsets need it): the most and the fewest, with a rank each
    pr = [nPass*mpi_size_ + mpi_rank_, -nPass*mpi_size_ + mpi_rank_]
    call mpi_allreduce_max_i4_array(pr, 2)
    rmx = modulo(pr(1), mpi_size_); rmn = modulo(pr(2), mpi_size_)
    if ((pr(1) - rmx)/mpi_size_ /= -(pr(2) - rmn)/mpi_size_) then
      write(msg, '(A,I0,A,I0,A,I0,A,I0)') 'IGLOO: block mode: birth_pass was called ', (pr(1) - rmx)/mpi_size_, &
        ' times on rank ', rmx, ' and ', -(pr(2) - rmn)/mpi_size_, ' on rank ', rmn
      call mpi_abort_all(trim(msg))
    endif
    np = nPass + 1
    allocate(cnt(np*nbk), off(np*nbk), kin(np*nbk))
    cnt = 0
    do e = 1, births%n
      k = births%item(e)%pass*nbk + births%item(e)%ipos(1)
      cnt(k) = cnt(k) + 1
    enddo
    call mpi_allreduce_sum_i4_array(cnt, np*nbk)
    off(1) = 0
    do k = 2, np*nbk
      off(k) = off(k-1) + cnt(k-1)
    enddo
    nAll = sum(cnt)
    !> the births witness, for a host's checks: per pass, pass 0 first (births before the first birth_pass)
    if (mpi_is_root .and. nAll > 0) write(*,'(A,A,A,*(1X,I0))') ' [IGLOO] block mode: births drained per pass (', &
      trim(matName), '):', (sum(cnt(p*nbk+1:p*nbk+nbk)), p = 0, nPass)
    kin = 0
    do e = 1, births%n
      k = births%item(e)%pass*nbk + births%item(e)%ipos(1)
      kin(k) = kin(k) + 1
      gid(e) = int(off(k) + kin(k), I8)
    enddo
  end subroutine birthIDs


  !> A group's number in a zone title: three columns right-justified (I3), whole past 999.
  function groupWord(g) result(w)
    integer, intent(in) :: g
    character(len=:), allocatable :: w
    character(len=12) :: b
    if (g < 1000) then
      write(b, '(I3)') g
      w = b(1:3)
    else
      write(b, '(I0)') g
      w = trim(b)
    endif
  end function groupWord


  !> The scatter pre-pass: this rank computes parcel p's terms (block mode: it owns the block whose gas they read, the
  !  injection cell's, or for a database stream the cell holding its injection point, rank 0's if none; always without
  !  block mode).
  logical function termHere(p, geoblock)
    use IGLOO_Mod_MPI,   only: block_mode, owns_block
    use IGLOO_variables, only: nb
    implicit none
    type(obj_particle), intent(in) :: p
    type(obj_block),    intent(in) :: geoblock(nb)
    type(obj_particle) :: q
    integer :: b
    termHere = .true.
    if (.not. block_mode()) return
    b = p%iInj(1)
    if (b < 1) then
      q = p
      q%stateVar(1:3) = q%pInj; q%i = 0
      b = 0
      if (q%findParticle(geoblock)) b = q%i(1)
    endif
    termHere = owns_block(b)
  end function termHere


  !> Block mode, steady: the arrivals of (m, g) appended after the group's parcels.
  subroutine appendArrivals(self, m, g)
    implicit none
    class(obj_IGLOO), intent(inout) :: self
    integer,          intent(in)    :: m, g
    integer :: n0, n
    if (.not. allocated(self%arrivals)) return
    associate(gr => self%material(m)%group(g), ar => self%arrivals(m, g))
    if (ar%n == 0) return
    n0 = gr%nparticles; n = n0 + ar%n
    if (n > size(gr%particle)) call resizeParticleArray(gr%particle, max(2*size(gr%particle), n))
    gr%particle(n0+1:n) = ar%part(1:ar%n)
    gr%nparticles = n
    gr%nactive    = n
    end associate
  end subroutine appendArrivals


  !> Block mode, steady: the continuations of the arrival slots arrFirst.. of (m, g) in cont(first:) (pass 1).
  subroutine arrivalConts(self, m, g, first, arrFirst, cont)
    implicit none
    class(obj_IGLOO),    intent(in)    :: self
    integer,             intent(in)    :: m, g, first, arrFirst
    type(integrateCont), intent(inout) :: cont(first:)
    integer :: a
    if (.not. allocated(self%arrivals)) return
    associate(ar => self%arrivals(m, g))
    do a = 1, ar%n
      cont(arrFirst + a - 1) = ar%cont(a)
    enddo
    end associate
  end subroutine arrivalConts


  !> Block mode, steady: the parcels of slots first..last of (m, g) stopped at a rank face, packed (FULL packet, then the
  !  continuation) for the rank of the block they entered; a shedding parent's packet counts this call's sheds in nShed
  !  (its children here take their ordinals from the slot's own nShed).
  subroutine boxHanded(self, m, g, first, last, cont)
    use IGLOO_Mod_MPI,      only: block_owner_of
    use IGLOO_Mod_Handover, only: outbox_add
    use IGLOO_Mod_Packet,   only: pack_parcel, packet_words, pack_cont, PK_FULL, PK_CONTWORDS
    implicit none
    class(obj_IGLOO),    intent(inout) :: self
    integer,             intent(in)    :: m, g, first, last
    type(integrateCont), intent(in)    :: cont(first:)
    type(obj_particle) :: pc
    type(integrateCont) :: cc
    integer(I8), allocatable :: pk(:)
    integer :: ip, nw
    associate(gr => self%material(m)%group(g))
    do ip = first, last
      if (gr%particle(ip)%handTo == 0 .or. gr%particle(ip)%gone) cycle
      pc = gr%particle(ip)
      if (gr%brkupHasChild) pc%nShed = pc%nShed + gr%shed(ip)%n
      nw = packet_words(pc, PK_FULL)
      allocate(pk(nw + PK_CONTWORDS))
      call pack_parcel(pc, m, g, PK_FULL, pk(1:nw))
      !> this hand-over counted in the parcel's own
      cc = cont(ip); cc%handed = cc%handed + 1
      self%handMax = max(self%handMax, cc%handed)
      call pack_cont(cc, pk(nw+1:nw+PK_CONTWORDS))
      call outbox_add(self%sweepBox, pk, block_owner_of(pc%handTo))
      self%nHanded(3) = self%nHanded(3) + 1_I8
      deallocate(pk)
    enddo
    end associate
  end subroutine boxHanded


  !> Block mode, steady (collective, end of solve): the packed parcels to their ranks in one round; what this rank
  !  receives replaces its arrivals, in (source rank, send order).
  subroutine handOverSweep(self)
    use IGLOO_Mod_Handover, only: exchange_packets
    use IGLOO_Mod_Packet,   only: unpack_parcel, packet_header, unpack_cont, PK_CONTWORDS, PK_HEAD
    implicit none
    class(obj_IGLOO), intent(inout) :: self
    integer(I8), allocatable :: rw(:)
    type(obj_particle),  allocatable :: tp(:)
    type(integrateCont), allocatable :: tc(:)
    integer :: nr, pos, n, lay, m, g
    call exchange_packets(self%sweepBox, rw, nr)
    if (.not. allocated(self%arrivals)) allocate(self%arrivals(size(self%material), maxval(self%material(:)%ngroups)))
    self%arrivals(:,:)%n = 0
    pos = 0
    do while (pos < nr)
      call packet_header(rw(pos+1:pos+PK_HEAD), lay, n, m, g)
      associate(ar => self%arrivals(m, g))
      if (.not. allocated(ar%part)) allocate(ar%part(4), ar%cont(4))
      if (ar%n == size(ar%part)) then
        allocate(tp(2*ar%n), tc(2*ar%n))
        tp(1:ar%n) = ar%part(1:ar%n); tc(1:ar%n) = ar%cont(1:ar%n)
        call move_alloc(tp, ar%part); call move_alloc(tc, ar%cont)
      endif
      ar%n = ar%n + 1
      call unpack_parcel(rw(pos+1:pos+n), ar%part(ar%n))
      call unpack_cont(rw(pos+n+1:pos+n+PK_CONTWORDS), ar%cont(ar%n))
      ar%part(ar%n)%handTo = 0
      end associate
      pos = pos + n + PK_CONTWORDS
    enddo
  end subroutine handOverSweep


  !> Filename tag of the current output generation: empty on sweep 0, '-sweep<N>' afterwards.
  function sweepTag(self) result(tag)
    implicit none
    class(obj_IGLOO), intent(in)  :: self
    character(len=:), allocatable :: tag
    character(len=16) :: buf

    if (self%sweep <= 0) then
      tag = ''
    else
      write(buf,'(A,I0)') '-sweep', self%sweep
      tag = trim(buf)
    endif

  end function sweepTag


  !> The parent's output choice for the next sweeps: write = the sweep writes its particle files and writeout its grid
  !  files; tag = the text that replaces the sweep tag in every file name of that sweep ('' = untagged).
  subroutine set_output(self, write, tag)
    implicit none
    class(obj_IGLOO), intent(inout) :: self
    logical,          intent(in)    :: write
    character(len=*), intent(in)    :: tag
    if (index(tag, '/') > 0) error stop 'IGLOO: set_output: a file tag holds no /'
    self%outSet   = .true.
    self%outWrite = write
    self%outTag   = trim(tag)
  end subroutine set_output


  !> The tag of the next solve's files: set_output's, else the sweep tag.
  function fileTag(self) result(tag)
    implicit none
    class(obj_IGLOO), intent(in)  :: self
    character(len=:), allocatable :: tag
    if (self%outSet) then
      tag = self%outTag
    else
      tag = self%sweepTag()
    endif
  end function fileTag


  !> A particle file's name: OUTPUT/<prefix><kind><material><tag><rank suffix><ext>.
  function partFileName(kind, matName, tag, ext) result(fn)
    use IGLOO_variables, only: IGLOO_phase_prefix
    use IGLOO_Mod_MPI,   only: rank_suffix
    implicit none
    character(len=*), intent(in)  :: kind, matName, tag, ext
    character(len=:), allocatable :: fn
    fn = 'OUTPUT/'//trim(IGLOO_phase_prefix)//kind//trim(matName)//tag//trim(rank_suffix())//ext
  end function partFileName


  !> Integrate every particle of every material through the gas field: opens the per-material
  !  output files, sizes the scatter quantum, runs the OpenMP particle loop (with the child
  !  generation loop for shedding models), then reduces and finalizes the source/euler fields.
  subroutine solve(self)
    use IGLOO_IO_INI, only: reread_guards
    use Lib_Integration,  only: integrate
    use IGLOO_particles,  only: obj_particle
    use IGLOO_variables,  only: ode_word,iopt,rtol,atol, ord2, nm, nsm, nb, pi, timeAccurate, &
                                eulerSwitch, sourceSwitch, unitTraj, unitScat, &
                                unitExit, IGLOO_phase_prefix, srcBodyForce,    &
                                trajOn, scatOn, dNscat, npFloor, scatterFloor, trajSample, threshold, &
                                probeOn, probeIDs, axisym, nSectorFold, nMultiFold, nStencilRefresh, &
                                nConnHit, nSweepHit, nRimExit, nInjNoCell, nDualMiss, nInjMoved, nKHRTwarn, &
                                nInjNoRatio, &
                                unitSnap, snapOn, timeOn, tEnd, frozenOn, unitPlane, planeOn, unitInj, injOn, rowMech, rowThermo, rowAdim, adimBrk, nAdim, &
                                massTolBurnout, kMassTol, partBin
    use IGLOO_IC,         only: initialize_fields
    use IGLOO_allocation, only: allocateAccumulators
    use IGLOO_Lib_Properties, only: lookupTab, tableValue, Tmin, Tmax   !> child hand-off (enthalpy slot), births' density
    use IGLOO_Lib_Statistics, only: rngSeedFor
    use IGLOO_Mod_MPI,        only: mpi_size_, mpi_abort_all, owns_particle, block_mode, &
                                    mpi_allreduce_sum_i4_array, mpi_is_root, rank_suffix, &
                                    owns_block,                                           &
                                    mpi_allreduce_max_i4_array,                           &
                                    reduce_accumulators, region_fail_check, mpi_ordered_sum_r8_array
    use IGLOO_Mod_Timing,     only: tm_phase, tm_nest, tm_unnest, tm_parcel_begin, tm_parcel_end, &
                                    TM_IDLE, TM_ACCUM, TM_GHOST, TM_SOLVE, TM_LOOP, TM_CENSUS, &
                                    TM_REDUCE, TM_FINALIZE, TM_SMOOTH
    use IGLOO_Mod_Footprint,  only: record_footprint
    use IGLOO_overlap,        only: mirrorSource, mirrorEuler, resetCuts
    use IGLOO_Lib_Combustion, only: carryLawPath
    use IGLOO_records,        only: rec_setup, rec_row_layout, ps_open, ps_text, ps_zone, ps_close, ps_begin, ps_end, recOn, &
                                    STR_TRAJ, STR_EXIT, STR_PLANE, STR_SNAP, STR_SCAT, STR_INJ, ps_head, rec_layout, &
                                    rec_wide_ids
    use IGLOO_Lib_Erosion,    only: zeroWall
    use IGLOO_data_block,     only: keepDeposits, startEulTally, eulAbs, eulDepN
    use IGLOO_variables,      only: depTally
    use oslo
    use omp_lib
    implicit none
    class(obj_IGLOO), intent(inout) :: self
    !> Passes of a shedding group: generation 0, then one per child generation
    integer, parameter :: maxLoop=CHILD_GENS+1
    integer :: m, g, ip, iota, ch, e, start, nEnd, oldStart, oldEnd, newSize, b, fam, pass, m2, nShow
    integer :: resGlobal(1)
    integer :: loopCounter, maxShedSeen, genCap, lp
    !> Per pass of a shedding group: its children and the most one parcel shed (this rank's until the passes end)
    integer :: kidsLoop(maxLoop), shedMaxLoop(maxLoop)
    integer :: childLocal, pidx
    integer :: foldStat(2), noCell(1), khrtWarn(1), nEul(1)
    type(obj_sourceblock), allocatable :: noSrc(:)   !> depTally: no source, the Eulerian magnitudes alone
    !> Per material: the parcels whose LK fixed point was not bracketed in a right-hand side
    integer, allocatable :: nLKfail(:)
    integer, allocatable :: hKid(:)   !> block mode: each new child's start count, its parent's hand-overs
    type(handList), allocatable :: resHand(:)   !> block mode: each material's drained residues' start counts
    ! logical, allocatable :: famDone(:)
    real(R8), allocatable :: relTol(:), absTol(:), exch(:,:)
    !> A consuming group's burnout slot: its burnout mass [kg] (mass-tol = burnout), 0 otherwise
    real(R8) :: mbGrp
    logical  :: consumeGrp
    !> block mode, steady: each slot's continuation (an arrival's in pass 1; none at one rank, contP then null: absent);
    !  the births' IDs less birthBase and their count over the ranks; the group's first arrival slot; the scatter
    !  pre-pass's terms
    type(integrateCont), allocatable, target :: contArr(:)
    type(integrateCont), pointer :: contP
    integer(I8), allocatable :: bgid(:)
    integer :: arrFirst, nBirthAll, nVisit, kT, kB0
    real(R8), allocatable :: tN(:), tV(:)
    !> The slots of a parcel loop whose parcel is not integrated here (probe filter, MPI ownership)
    logical, allocatable :: skipIp(:)
    !> Pass 1: the generation-0 IDs met so far
    logical, allocatable :: idSeen(:)
    !> Scatter-cloud weight-quantum (dNscat) auto-sizing scratch.
    integer  :: c, nStreams, nValid
    real(R8) :: Lref, xmin(3), xmax(3), Ndot, Vsum, Vref, tauRef, vsp, rRes, cLaw, zEnd, rhoB
    type(obj_particle) :: ptmp   ! throwaway copy for the inject-only pre-pass
    character(len=4) :: fHead    !> the frozen-fraction header entry, blank for a material that does not solidify
    character(len=:), allocatable :: rowHead, adHead   !> the row files' leading columns and adim columns
    character(len=10) :: tsHead  !> the trajectory file's surface-temperature entry, blank for a material without P2T
    character(len=:), allocatable :: g3   !> a group's number as its zone line prints it (groupWord)
    character, parameter :: LF = achar(10)
    character(len=4)  :: pext    !> the particle files' extension

    !> A time-accurate population advances by the step interface (IGLOO_Mod_Step), never by a sweep.
    if (timeAccurate) error stop 'IGLOO: [IGLOO-Numerics] time-accurate = true: solve is the steady sweep, a '// &
                                 'coupler advances the population by the step interface (IGLOO_Mod_Step)'
    !> Refuse to run on a stale particle state.
    if (.not. self%stateIsFresh) then
      write(*,'(A)') ' [IGLOO::solve] particle state is not fresh.'
      write(*,'(A)') '   Call reset_state() before each solve() (setup() does it for the first).'
      error stop 1
    endif
    self%stateIsFresh = .false.
    !> This sweep's files: the parent's choice (set_output), else written under the sweep tag
    self%wroteLast = .not. self%outSet .or. self%outWrite
    self%tagLast   = self%fileTag()
    pext = merge('.bin', '.dat', partBin)
    if (self%outSet .and. mpi_is_root) then
      if (self%wroteLast) then
        write(*,'(A)') ' [IGLOO] this sweep writes its files, tag "'//self%tagLast//'"'
      else
        write(*,'(A)') ' [IGLOO] this sweep writes no particle or grid file'
      endif
    endif
    nSectorFold = 0; nMultiFold = 0; nStencilRefresh = 0; nConnHit = 0; nSweepHit = 0; nRimExit = 0
    nInjNoCell = 0; nDualMiss = 0; nInjMoved = 0; nKHRTwarn = 0
    nInjNoRatio = 0
    allocate(nLKfail(nm)); nLKfail = 0

    sourceSwitch = self%srcSwitch
    eulerSwitch  = self%eulSwitch
    !> Allocate and zero the source/euler accumulators.
    call tm_phase(TM_ACCUM)
    !> under MPI an offer or a removal is posted on one rank: its flags agreed before the accumulators and the tracking
    call agreeImportFlags()
    call allocateAccumulators(self%source, self%euler, sourceSwitch, eulerSwitch)
    call initialize_fields(self%source,self%euler,sourceSwitch,eulerSwitch)
    if (depTally) call startEulTally(self%euler, eulerSwitch)
    if (allocated(self%ovl%cuts)) call resetCuts(self%ovl%cuts, nsm(), size(self%euler, 2), sourceSwitch, eulerSwitch)
    call zeroWall(self%wall)
    call record_footprint(self%geoblock, self%gasblock, self%source, self%euler)
    call tm_phase(TM_GHOST)
    if (ord2) then
      !> block mode: every rank face's partner layers were handed (set_partner_face)
      call self%checkPartnerSet()
      do m = 1, nb
        call self%gasblock(m)%fillGhostGradient(self%geoblock(m))
      enddo
      call fillGhostPartners(self%gasblock, self%geoblock)
    endif
    call tm_phase(TM_SOLVE)

    !> Domain length scale (bounding-box diagonal) for the scatter weight-quantum estimate.
    xmin =  huge(1._R8); xmax = -huge(1._R8)
    do b = 1, nb
      do c = 1, 3
        xmin(c) = min(xmin(c), minval(self%geoblock(b)%node(c,:,:,:)))
        xmax(c) = max(xmax(c), maxval(self%geoblock(b)%node(c,:,:,:)))
      enddo
    enddo
    Lref = norm2(xmax - xmin)

    !> The particle files' record layouts, compiled once; the files' indices of this solve (MPI).
    call rec_setup()
    recOn = self%wroteLast
    if (allocated(self%pidx)) deallocate(self%pidx)
    allocate(self%pidx(6, nm))

    !> Two passes: every injected material before every born-only one (they receive residues), whatever the line order.
    do pass = 1, 2
    do m = 1, nm
      if (self%material(m)%bornOnly .neqv. (pass == 2)) cycle
      material: associate(mat => self%material(m))
      !> A material of which a group solidifies ends every particle-file row with f.
      frozenOn = any(mat%group(1:mat%ngroups)%solidSelect > 0)
      fHead = ''; if (frozenOn) fHead = ',"f"'
      !> A P2T material's trajectory rows end with the surface temperature (thermo).
      tsHead = ''; if (mat%liqSelect == 1 .and. rowThermo) tsHead = ',"T<sub>s"'
      !> traj-variables: the columns of the trajectory, snapshot and scatter rows, and their layouts.
      adimBrk = mat%brkupSelect > 0
      nAdim = 0
      if (rowAdim) nAdim = 3 + merge(1, 0, rowThermo) + merge(2, 0, adimBrk)
      !> the births' IDs and their count over the ranks, before the layout and the scatter pre-pass read them (block
      !  mode: collective, every rank, births or none)
      nBirthAll = 0
      if (mat%bornOnly) call birthIDs(mat%births, self%birthPass, nb, mat%matName, bgid, nBirthAll)
      !> the ID columns wide when the material sheds children or its sweep can write an ID above 9 999 999
      call rec_row_layout(rowMech, rowThermo, nAdim, rec_wide_ids(mat%brkupHasChild, sweepIdTop(mat, nBirthAll)))
      rowHead = ' variables="X","Y","Z"'
      if (rowMech) rowHead = rowHead//',"U","V","W"'
      if (rowThermo) rowHead = rowHead//',"T"'
      rowHead = rowHead//',"d<sub>p","m<sub>p","ID"'
      adHead = ''
      if (rowAdim) then
        adHead = ',"St","Re<sub>p","Ma<sub>p"'
        if (rowThermo) adHead = adHead//',"Nu"'
        if (adimBrk) adHead = adHead//',"We","Oh"'
      endif
      !> Per-material output files: <kind>-<material><sweeptag><ranksuffix>.dat (rank suffix empty at one rank).
      if (trajOn .and. self%wroteLast) then
        open(newunit=unitTraj, file=partFileName('trajectories-', mat%matName, self%tagLast, pext), &
             access='stream', form='unformatted', status='replace')
        call ps_open(STR_TRAJ, unitTraj)
        if (timeOn) then
          call ps_head(STR_TRAJ, rowHead//',"time"'//trim(fHead)//trim(tsHead)//adHead//LF, mat%matName, mat%ngroups, &
                       rec_layout(STR_TRAJ, timeOn, frozenOn, mat%liqSelect == 1 .and. rowThermo), '')
        else
          call ps_head(STR_TRAJ, rowHead//trim(fHead)//trim(tsHead)//adHead//LF, mat%matName, mat%ngroups, &
                       rec_layout(STR_TRAJ, timeOn, frozenOn, mat%liqSelect == 1 .and. rowThermo), '')
        endif
      endif
      if (self%wroteLast) then
        open(newunit=unitExit, file=partFileName('outloc-', mat%matName, self%tagLast, pext), &
             access='stream', form='unformatted', status='replace')
        call ps_open(STR_EXIT, unitExit)
      endif
      if (timeOn) then
        call ps_head(STR_EXIT, ' variables="X","Y","Z","T","|u<sub>p</sub>|","<greek>a</greek>","mdot","Af","ID","time",'// &
                     '"bc","d<sub>p</sub>"'//trim(fHead)//LF, mat%matName, mat%ngroups, &
                     rec_layout(STR_EXIT, timeOn, frozenOn, .false.), '')
      else
        call ps_head(STR_EXIT, ' variables="X","Y","Z","T","|u<sub>p</sub>|","<greek>a</greek>","mdot","Af","ID",'// &
                     '"bc","d<sub>p</sub>"'//trim(fHead)//LF, mat%matName, mat%ngroups, &
                     rec_layout(STR_EXIT, timeOn, frozenOn, .false.), '')
      endif
      !> One record per injected parcel: its state at injection (a born-only material injects none).
      if (injOn .and. self%wroteLast) then
        open(newunit=unitInj, file=partFileName('injection-', mat%matName, self%tagLast, pext), &
             access='stream', form='unformatted', status='replace')
        call ps_open(STR_INJ, unitInj)
        call ps_head(STR_INJ, ' variables="X","Y","Z","U","V","W","T","d<sub>p","m<sub>p","mdot","npdot","ID"'//LF, &
                     mat%matName, mat%ngroups, rec_layout(STR_INJ, timeOn, frozenOn, .false.), '')
      endif
      !> One record per plane crossing.
      if (planeOn .and. self%wroteLast) then
        open(newunit=unitPlane, file=partFileName('planes-', mat%matName, self%tagLast, pext), &
             access='stream', form='unformatted', status='replace')
        call ps_open(STR_PLANE, unitPlane)
        call ps_head(STR_PLANE, ' variables="plane","X","Y","Z","U","V","W","T","d<sub>p","m<sub>p","mdot","npdot",'// &
                     '"f","ID","parent","time","dir"'//LF, mat%matName, mat%ngroups, &
                     rec_layout(STR_PLANE, timeOn, frozenOn, .false.), '')
      endif
      !> Parcels still in the domain at time-end, one record each.
      if (snapOn .and. self%wroteLast) then
        open(newunit=unitSnap, file=partFileName('snapshot-', mat%matName, self%tagLast, pext), &
             access='stream', form='unformatted', status='replace')
        call ps_open(STR_SNAP, unitSnap)
        call ps_head(STR_SNAP, rowHead//',"time"'//trim(fHead)//adHead//LF, mat%matName, mat%ngroups, &
                     rec_layout(STR_SNAP, timeOn, frozenOn, .false.), '')
      endif

      !> Scatter cloud: one zone per material; auto-size the weight quantum dNscat to ~trajSample points per stream.
      dNscat = 0._R8; npFloor = 0._R8
      if (scatOn) then
        !> A sweep that writes no file sizes the scatter quantum all the same (npRef, the pass's counts)
        if (self%wroteLast) then
          open(newunit=unitScat, file=partFileName('scatter-', mat%matName, self%tagLast, pext), &
               access='stream', form='unformatted', status='replace')
          call ps_open(STR_SCAT, unitScat)
        endif
        call ps_head(STR_SCAT, rowHead//trim(fHead)//adHead//',"weight"'//LF, mat%matName, mat%ngroups, &
                     rec_layout(STR_SCAT, timeOn, frozenOn, .false.), 'Zone T="Mat '//trim(mat%matName)//' scatter"')
        call ps_text(STR_SCAT, 'Zone T="Mat '//trim(mat%matName)//' scatter"'//LF, 0, 1)
        !> Serial inject-only pre-pass over ALL particles (replicated on every rank so dNscat is
        !  identical everywhere): resolves each stream's npdot and injection speed.
        Ndot = 0._R8; nStreams = 0; Vsum = 0._R8; nValid = 0
        !> Each stream's two terms (tN: its Ndot term, 0 if none; tV: its speed if below threshold, else -1) in the
        !  visit order below; block mode: by the rank that holds the gas they read (termHere), +0 elsewhere, summed over
        !  the ranks (one nonzero contributor: the term bit for bit), then accumulated in that order on every rank
        nVisit = 0
        if (mat%bornOnly) then
          do m2 = 1, nm
            do g = 1, self%material(m2)%ngroups
              if (self%material(m2)%group(g)%resOn .and. self%material(m2)%group(g)%carriedID == m) &
                nVisit = nVisit + self%material(m2)%group(g)%nInjected
            enddo
          enddo
          nVisit = nVisit + nBirthAll
        else
          do g = 1, mat%ngroups
            nVisit = nVisit + mat%group(g)%nparticles
          enddo
        endif
        if (allocated(tN)) deallocate(tN, tV)
        allocate(tN(max(1, nVisit)), tV(max(1, nVisit)))
        tN = 0._R8; tV = 0._R8; kT = 0
        !> A born-only line: its residue-on parents' streams at their injection state (its residues are rank-local).
        if (mat%bornOnly) then
          do m2 = 1, nm
            do g = 1, self%material(m2)%ngroups
              associate(pgr => self%material(m2)%group(g))
              if (.not. (pgr%resOn .and. pgr%carriedID == m)) cycle
              call pgr%setup_particleODE()
              do ip = 1, pgr%nInjected
                kT = kT + 1
                if (.not. termHere(pgr%particle(ip), self%geoblock)) cycle
                ptmp = pgr%particle(ip)
                ptmp%d = ptmp%dInj
                !> a database parent at the injection state reset_state restores, then its gas fallbacks
                if (all(ptmp%iInj == [0,0,0,0])) then
                  ptmp%stateVar(4:6) = ptmp%vInj
                  ptmp%tp = ptmp%tpInj; ptmp%mdot = ptmp%mdotInj
                  call ptmp%injectionGasState(self%geoblock, self%gasblock)
                endif
                call ptmp%resolveInjectionRate(self%geoblock, self%gasblock, self%material(m2)%rhoTab)
                !> residues per parent droplet: one, or the carried mass over a residue's at d-residue
                rRes = 1._R8
                if (pgr%carryLaw > 0) then
                  !> the carried mass at burnout on the law's path, m_p0 zEnd, over a residue's
                  if (pgr%dRes > 0._R8) then
                    call carryLawPath(ptmp%d, pgr%nBurn, pgr%carryYield, pgr%carry0, ptmp%rho, pgr%rhoCar, cLaw, zEnd)
                    rRes = zEnd*ptmp%d**3/ &
                      (((1._R8 - pgr%carry0)/ptmp%rho + pgr%carry0/pgr%rhoCar)*pgr%rhoCar*pgr%dRes**3)
                  endif
                elseif (pgr%carry0 > 0._R8) then
                  !> the carried mass at burnout with its share at injection, m_p0 (x0 + xi nu (1 - x0)), over a residue's
                  if (pgr%dRes > 0._R8) rRes = (pgr%carry0 + pgr%carryShare*pgr%carryYield*(1._R8 - pgr%carry0))*ptmp%d**3 / &
                    (((1._R8 - pgr%carry0)/ptmp%rho + pgr%carry0/pgr%rhoCar)*pgr%rhoCar*pgr%dRes**3)
                else
                  if (pgr%dRes > 0._R8) rRes = pgr%carryShare*pgr%carryYield*ptmp%rho*ptmp%d**3/(pgr%rhoCar*pgr%dRes**3)
                endif
                if (ptmp%npdot > 0._R8) tN(kT) = ptmp%npdot*rRes
                vsp = norm2(ptmp%stateVar(4:6))
                tV(kT) = -1._R8
                if (vsp < threshold) tV(kT) = vsp
              enddo
              nStreams = nStreams + pgr%nInjected
              end associate
            enddo
          enddo
          !> its births at their birth state, at their IDs' places (block mode: every rank's)
          kB0 = kT
          do e = 1, mat%births%n
            associate(rec => mat%births%item(e))
            rhoB = mat%rho
            if (mat%rhoVariable) rhoB = tableValue(mat%rhoTab, Tmin, Tmax, rec%temp)
            tN(kB0 + bgid(e)) = rec%npdot*rec%mass/(pi/6._R8*rhoB*rec%diam**3)
            vsp = norm2(rec%vel)
            tV(kB0 + bgid(e)) = -1._R8
            if (vsp < threshold) tV(kB0 + bgid(e)) = vsp
            end associate
          enddo
          kT = kB0 + nBirthAll
          nStreams = nStreams + nBirthAll
        endif
        do g = 1, mat%ngroups
          if (mat%bornOnly) exit
          associate(gr => mat%group(g))
          call gr%setup_particleODE()
          do ip = 1, gr%nparticles
            kT = kT + 1
            if (.not. termHere(gr%particle(ip), self%geoblock)) cycle
            !> Throwaway copy keeps the real particle pristine.
            ptmp = gr%particle(ip)
            !> DB/assigned streams: seed the velocity as integrate does, then the gas fallbacks at the injection cell.
            if (all(ptmp%iInj == [0,0,0,0])) then
              ptmp%stateVar(4:6) = ptmp%vInj
              call ptmp%injectionGasState(self%geoblock, self%gasblock)
            endif
            call ptmp%resolveInjectionRate(self%geoblock, self%gasblock, mat%rhoTab)
            if (ptmp%npdot > 0._R8) tN(kT) = ptmp%npdot
            vsp = norm2(ptmp%stateVar(4:6))
            tV(kT) = -1._R8
            if (vsp < threshold) tV(kT) = vsp
          enddo
          nStreams = nStreams + gr%nparticles
          end associate
        enddo
        if (block_mode()) then
          call mpi_ordered_sum_r8_array(tN, size(tN))
          call mpi_ordered_sum_r8_array(tV, size(tV))
        endif
        do kT = 1, nVisit
          Ndot = Ndot + tN(kT)
          if (tV(kT) >= 0._R8) then; Vsum = Vsum + tV(kT); nValid = nValid + 1; endif
        enddo
        Vref   = 1._R8; if (nValid>0 .and. Vsum>0._R8) Vref = Vsum/real(nValid,R8)
        tauRef = Lref / max(Vref, 1.e-30_R8)           ! domain transit time at injection speed
        if (Ndot>0._R8 .and. nStreams>0) &
          dNscat = Ndot*tauRef / real(max(trajSample*nStreams,1), R8)
        if (.not. (dNscat>0._R8)) dNscat = 0._R8       ! guard NaN/neg => scatter silently skipped
        if (dNscat>0._R8) npFloor = scatterFloor*Ndot/real(nStreams,R8)   ! the floor: F times the mean stream's rate
        if (mpi_is_root) &
          write(*,'(A,A,A,ES10.3,A,I0,A)') '     >> scatter cloud [',trim(mat%matName),     &
              ']: dNscat=',dNscat,' droplets/pt (nominal ~',trajSample,                      &
              '/stream; realized varies with residence — raise fsample-traj for a denser cloud)'
      endif

      call reread_guards()
      if (mpi_is_root) then
        write(*,*)" Compute particles dynamics for material: ",trim(mat%matName)
        if (mat%cpVariable .and. mat%solidSelect == 0) write(*,*) ' >> Solving enthalpy equation'
      endif
      do g = 1, mat%ngroups
        group: associate(gr => mat%group(g))
        !> A born-only line: the coupler's births join its residues
        if (mat%bornOnly .and. mat%births%n > 0) &
          call drainBirths(gr, mat%births, mat%birthBase, mat%hTab, mat%rhoTab, self%gasblock, bgid)
        !> block mode: the parcels handed to this rank at the last sweep's end join the group (slots arrFirst on),
        !  before its ODE set-up, consumeGrp and the tolerances are taken (a rank whose only parcels are arrivals takes
        !  the group's model from them)
        arrFirst = gr%nparticles + 1
        if (block_mode()) call self%appendArrivals(m, g)
        call gr%setup_particleODE()
        if (allocated(relTol)) deallocate(relTol); allocate(relTol(gr%neq)); relTol(:) = rtol
        if (allocated(absTol)) deallocate(absTol); allocate(absTol(gr%neq)); absTol(:) = atol
        !> Exclude the body-force accumulators (output quadratures) from the error norm.
        if (srcBodyForce .and. (gr%evapSelect > 0 .or. gr%combSelect > 0)) then
          if (eulerSwitch) then       ! neq-1 is a real euler moment, keep it controlled
            relTol(gr%neq)          = 1.e30_R8; absTol(gr%neq)          = 1.e30_R8
          else                        ! J,W both appended
            relTol(gr%neq-1:gr%neq) = 1.e30_R8; absTol(gr%neq-1:gr%neq) = 1.e30_R8
          endif
        endif
        !> The burnout slot of a consuming model: an absolute tolerance below the group's burnout mass.
        consumeGrp = .false.; mbGrp = 0._R8
        if (gr%nparticles > 0) consumeGrp = any(gr%particle(1)%model == [2, 4, 5, 8])
        if (consumeGrp .and. massTolBurnout) then
          mbGrp = groupBurnoutMass(mat, g)
          absTol(8) = min(atol, kMassTol*mbGrp)
        endif
        call setup_odesolver(N=gr%neq,solver=ode_word,RT=relTol,AT=absTol,iopt=iopt)

        !> A born-only line's parcels live on the ranks that made them: the banner counts them over every rank.
        nShow = gr%nparticles
        if (mat%bornOnly) then
          resGlobal = [gr%nparticles]
          call mpi_allreduce_sum_i4_array(resGlobal, 1)
          nShow = resGlobal(1)
        endif
        if (mpi_is_root) then
          write(*,'(A,I3,A,I6)')"     Group",g," => number of particles = ", nShow
          if (mat%bornOnly) write(*,'(A,I0,A)') '        - born parcels only (residues and births: ', nShow, ')'
          write(*,'(A,I2,A)') '     >> ODE system (neq=', gr%neq, '):'
          if (consumeGrp .and. massTolBurnout) write(*,'(A,ES10.3,A,ES10.3,A)') &
            '        - mass slot absolute-tol = ', absTol(8), ' kg (mass-tol = burnout, burnout mass ', mbGrp, ' kg)'
          if (consumeGrp .and. .not.massTolBurnout) write(*,'(A,ES10.3,A)') &
            '        - mass slot absolute-tol = ', absTol(8), ' kg (mass-tol = off)'
          if (gr%evapSelect/=0) write(*,*) '       - evaporation --> ', trim(gr%evapWord)
          if (gr%combSelect==1 .and. gr%carriedID == 0) write(*,*) '       - combustion  --> Beckstead d^n burn law'
          if (gr%combSelect==2) write(*,*) '       - combustion  --> direct d2 burn law'
          if (gr%combSelect/=0 .and. gr%carriedID > 0 .and. gr%carryLaw == 0) write(*,'(A)') '        - combustion  --> '// &
            'Beckstead d^n burn law, carrying '//trim(gr%carriedName)//' (constant share)'
          if (gr%combSelect/=0 .and. gr%carriedID > 0 .and. gr%carryLaw > 0) write(*,'(A)') '        - combustion  --> '// &
            'Beckstead d^n burn law, carrying '//trim(gr%carriedName)//' (carry=Gallier21)'
          if (gr%solidSelect/=0 .and. .not.gr%brkupEqOde) &
            write(*,*) '       - solidification --> supercooling + recalescence (model 6)'
          if (gr%solidSelect/=0 .and. gr%brkupEqOde) &
            write(*,*) '       - solidification --> supercooling + recalescence (model 7)'
          if (gr%brkupEqOde   ) write(*,*) '       - breakup     --> ', trim(gr%brkupWord)
          if (gr%evapSelect==0 .and. gr%combSelect==0 .and. .not.gr%brkupEqOde) &
            write(*,*) '       - constant particle mass and size'
          if (eulerSwitch) write(*,*) '       - eulerian field included'
        endif

        g3 = groupWord(g)
        !> trajectories: one zone per parcel image, titled by its group, ID, parent and image
        if (trajOn) call ps_zone(STR_TRAJ, 'ZONE T="Mat '//trim(mat%matName)//' Group'//g3)
        call ps_text(STR_EXIT, 'Zone T="Mat '//trim(mat%matName)//' Group'//g3//'"'//LF, g, 0)
        if (snapOn) call ps_text(STR_SNAP, 'Zone T="Mat '//trim(mat%matName)//' Group'//g3//'"'//LF, g, 0)
        if (injOn) call ps_text(STR_INJ, 'Zone T="Mat '//trim(mat%matName)//' Group'//g3//'"'//LF, g, 0)
        if (planeOn) call ps_text(STR_PLANE, 'Zone T="Mat '//trim(mat%matName)//' Group'//g3//'"'//LF, g, 0)

        if (gr%brkupHasChild) then
          if (allocated(gr%shed)) deallocate(gr%shed)
          allocate(gr%shed(1:gr%nparticles))
          gr%nactive = gr%nparticles
          start = 1;  nEnd = gr%nactive
          loopCounter = 0
          kidsLoop = 0; shedMaxLoop = 0
          !> Generation 0 = the pinned parents, IDs 1..nInjected (= lastID in a steady run; the ID space is per group);
          !  a child's ID is childID of its parent's and its ordinal, on this rank alone; generation genCap (=
          !  CHILD_GENS, set-up refuses less) sheds nothing, as the last pass did.
          genCap = childGenCap(gr%nInjected)

          do while (loopCounter < maxLoop)
            loopCounter = loopCounter + 1
            !> Grow the shed-list array before resetting the window.
            if (size(gr%shed) < nEnd) call resizeShedArray(gr%shed, nEnd)
            !> Empty each list in the window, with room reserved outside the parallel region.
            do ip = start, nEnd
              gr%shed(ip)%n = 0
              call gr%shed(ip)%reserve(1)
            enddo

            !> The probe filter, and the MPI ownership filter on the parent generation only.
            if (allocated(skipIp)) deallocate(skipIp)
            allocate(skipIp(start:nEnd))
            do ip = start, nEnd
              skipIp(ip) = .false.
              if (probeOn) skipIp(ip) = .not.any(gr%particle(ip)%ID==probeIDs)
              if (loopCounter == 1) then
                if (block_mode()) then
                  !> block mode: a pinned parcel by the rank of its injection cell's block (rank 0 without one), an
                  !  arrival (slots arrFirst on) here
                  if (ip < arrFirst) skipIp(ip) = skipIp(ip) .or. .not.owns_block(gr%particle(ip)%iInj(1))
                else
                  skipIp(ip) = skipIp(ip) .or. .not.owns_particle(gr%particle(ip)%ID)
                endif
              endif
            enddo
            !> the continuations: an arrival's own in pass 1, none otherwise
            if (allocated(contArr)) deallocate(contArr)
            if (block_mode()) allocate(contArr(start:nEnd))
            if (loopCounter == 1 .and. block_mode()) call self%arrivalConts(m, g, start, arrFirst, contArr)
            if (loopCounter > 1 .and. allocated(contArr) .and. allocated(hKid)) contArr(start:nEnd)%handed = hKid
            if (loopCounter == 1 .and. allocated(contArr)) call residueCounts(resHand, m, g, contArr)
            call ps_begin(start, nEnd, skipIp, g)

            call tm_phase(TM_LOOP)
            !$OMP PARALLEL DO SCHEDULE(DYNAMIC) PRIVATE(contP)
            do ip = start, nEnd
              if (skipIp(ip)) cycle
              call tm_parcel_begin()
              contP => null(); if (allocated(contArr)) contP => contArr(ip)
              call integrate(gr%particle(ip),self%geoblock,self%gasblock,self%source,self%euler(:,gr%famID), &
                             mat%hTab,mat%cpTab,mat%rhoTab,mat%mupTab,mat%sigTab,mat%psatTab,    &
                             mat%LvTab,mat%cpvTab, slot=ip, shed=gr%shed(ip), &
                             noShed=(childGen(gr%nInjected, gr%particle(ip)%ID) >= genCap), wallblock=self%wall, &
                             klTab=mat%klTab, epsTab=mat%epsTab, cuts=self%ovl%cuts, cont=contP)
              call tm_parcel_end()
            enddo
            !$OMP END PARALLEL DO
            call region_fail_check()
            call countLKFail(gr%particle(start:nEnd), nLKfail(m))
            call ps_end()
            call tm_phase(TM_CENSUS)

            !> This pass's children and the most one parcel shed, on this rank (no census across the ranks).
            oldStart = start
            oldEnd   = nEnd
            childLocal  = 0
            maxShedSeen = 0
            do ip = oldStart, oldEnd
              childLocal  = childLocal + gr%shed(ip)%n
              maxShedSeen = max(maxShedSeen, gr%shed(ip)%n)
            enddo
            !> Pass-1 invariants: generation-0 IDs are distinct in 1..lastID; non-owned parents shed nothing. Over the
            !  pinned slots 1..nInjected only: an arrival (block mode, slots arrFirst on) is the live copy of a parcel of
            !  any generation, whose pinned copy on this rank is never integrated.
            if (loopCounter == 1) then
              if (allocated(idSeen)) deallocate(idSeen)
              allocate(idSeen(gr%lastID))
              idSeen = .false.
              do ip = oldStart, min(oldEnd, gr%nInjected)
                if (gr%particle(ip)%ID < 1_I8 .or. gr%particle(ip)%ID > int(gr%lastID, I8)) &
                  call mpi_abort_all('generation-0 IDs lie outside 1..lastID')
                pidx = int(gr%particle(ip)%ID)
                if (idSeen(pidx)) call mpi_abort_all('generation-0 IDs repeat within the group')
                idSeen(pidx) = .true.
                !> the ownership the pass took: block mode, the injection cell's block (not the cell the parcel ended in)
                if (block_mode()) then
                  if (.not.owns_block(gr%particle(ip)%iInj(1)) .and. gr%shed(ip)%n /= 0) &
                    call mpi_abort_all('non-owned parent shed a child (ownership gate leak)')
                elseif (.not.owns_particle(gr%particle(ip)%ID) .and. gr%shed(ip)%n /= 0) then
                  call mpi_abort_all('non-owned parent shed a child (ownership gate leak)')
                endif
              enddo
            endif
            !> block mode: the parcels this pass stopped at a rank face, packed for the sweep's hand-over
            if (block_mode()) call self%boxHanded(m, g, oldStart, oldEnd, contArr)
            kidsLoop(loopCounter)    = childLocal
            shedMaxLoop(loopCounter) = maxShedSeen

            if (childLocal > 0) then
              !> Grow the particle array (geometric 2x) for this rank's children.
              newSize = gr%nactive + childLocal
              if (newSize > size(gr%particle)) then
                call resizeParticleArray(gr%particle, max(2*size(gr%particle), newSize))
              endif

              start = gr%nactive + 1
              nEnd  = newSize
              call gr%setup_particleODE(start, nEnd)
              call gr%assign_group2particle(start, nEnd)

              !> Drain the shed lists in ascending parent index and hand each child its full
              !  initial state (integrate skips its injection-init block for time > 0).
              ch = 0
              if (allocated(hKid)) deallocate(hKid)
              if (block_mode()) then; allocate(hKid(start:nEnd)); hKid = 0; endif
              do ip = oldStart, oldEnd
              do e  = 1, gr%shed(ip)%n
                ch   = ch + 1
                iota = oldEnd + ch
                !> block mode: the child starts from its parent's hand-over count
                if (allocated(hKid)) hKid(iota) = contArr(ip)%handed
                associate(kid => gr%particle(iota), src => gr%shed(ip)%item(e))
                !> The ID from the parent's ID and the child's ordinal on its list; iota is the local storage slot.
                kid%ID            = childID(gr%nInjected, gr%particle(ip)%ID, gr%particle(ip)%nShed + e)
                !> Own RNG stream, seeded from the ID.
                kid%rngState      = rngSeedFor(gr%famID, kid%ID)
                kid%stateVar(1:3) = src%pos
                kid%stateVar(4:6) = src%vel
                kid%tp            = src%temp
                kid%d             = src%diam
                kid%npdot         = src%npdot
                kid%npRef         = src%npRef
                kid%time          = src%time
                kid%parentID      = src%parent
                kid%newborn       = .true.
                kid%shedChild     = .true.
                !> cell/gas locators inherited from the parent at the shed point
                kid%i       = src%ipos
                kid%igas    = src%igas
                kid%igasOld = src%igas
                kid%xi0     = 0.5_R8
                !> at gas order 2 the dual cell of the face rule at the child's own position and velocity
                if (ord2) then
                  call kid%findDualCell(self%gasblock(src%ipos(1)), seed=src%igas)
                  kid%igasOld = kid%igas
                endif
                !> fresh trajectory bookkeeping
                kid%Ncell = 0; kid%gone = .false.; kid%wasin = .false.; kid%angle = 0._R8
                kid%lost  = .false.; kid%exitCode = 0; kid%exitCell = 0
                !> parcel mass state: m from (rho, d), then the parcel flow mdot = npdot*m
                call kid%computeMass(mat%rhoTab)
                kid%m0   = kid%m
                kid%n0   = kid%npdot
                kid%mdot = kid%npdot * kid%m
                !> ODE state: enthalpy/temperature slot, then the model-3 count slot
                if (kid%varCp .and. kid%solidSelect == 0) then
                  kid%stateVar(7) = lookupTab(mat%hTab, kid%tp)
                else
                  kid%stateVar(7) = kid%tp
                endif
                select case (kid%model)
                case(2,5); kid%stateVar(8) = kid%m
                case(3);   kid%stateVar(8) = kid%npdot
                case(4);   kid%stateVar(8) = kid%m; kid%stateVar(9) = kid%npdot
                !> model 7: the parent's phase carried, never re-derived from the temperature
                case(7);   kid%solidPhase = src%phase; kid%fSolid = 0._R8
                           kid%stateVar(8) = 0._R8; kid%stateVar(9) = kid%npdot
                end select
                if (eulerSwitch)    kid%stateVar(kid%nOde+1:kid%neq) = 0._R8
                if (kid%bodyAccum)  kid%stateVar(kid%neq-1 :kid%neq) = 0._R8
                kid%npold   = kid%npdot
                kid%oldState = kid%stateVar
                end associate
              enddo
              enddo
              gr%nactive = newSize
            else
              exit
            endif
          enddo
          call tm_phase(TM_SOLVE)
          !> Each pass's children over every rank, once the passes are over (each rank's passes end on their own)
          call mpi_allreduce_sum_i4_array(kidsLoop, maxLoop)
          call mpi_allreduce_max_i4_array(shedMaxLoop, maxLoop)
          if (mpi_is_root) then
            do lp = 1, maxLoop
              if (kidsLoop(lp) == 0) exit
              write(*,*)"       Loop",lp," => number of children = ", kidsLoop(lp)
              if (shedMaxLoop(lp) > 1) write(*,'(A,I0,A)')                                  &
                  "                             (max ",shedMaxLoop(lp)," sheds from one parcel)"
            enddo
          endif

          !> Trim excess capacity and sync nparticles (both rank-local after a solve).
          if (size(gr%particle) > gr%nactive) then
            call resizeParticleArray(gr%particle, gr%nactive)
          endif
          gr%nparticles = gr%nactive
        else
          !> One residue list per parent, with room reserved outside the parallel region.
          if (gr%resOn) then
            if (allocated(gr%resid)) deallocate(gr%resid)
            allocate(gr%resid(1:gr%nparticles))
            do ip = 1, gr%nparticles
              gr%resid(ip)%n = 0
              call gr%resid(ip)%reserve(1)
            enddo
          endif
          !> The probe and MPI ownership filters; a born-only line's parcels live on the rank that made them: no filter.
          if (allocated(skipIp)) deallocate(skipIp)
          allocate(skipIp(1:gr%nparticles))
          do ip = 1, gr%nparticles
            skipIp(ip) = .false.
            if (mat%bornOnly) cycle
            if (probeOn) skipIp(ip) = .not.any(gr%particle(ip)%ID==probeIDs)
            if (block_mode()) then
              !> block mode: a pinned parcel by the rank of its injection cell's block; an arrival here
              if (ip < arrFirst) skipIp(ip) = skipIp(ip) .or. .not.owns_block(gr%particle(ip)%iInj(1))
            else
              skipIp(ip) = skipIp(ip) .or. .not.owns_particle(gr%particle(ip)%ID)
            endif
          enddo
          if (allocated(contArr)) deallocate(contArr)
          if (block_mode()) allocate(contArr(1:max(1, gr%nparticles)))
          if (block_mode()) call self%arrivalConts(m, g, 1, arrFirst, contArr)
          if (allocated(contArr)) call residueCounts(resHand, m, g, contArr)
          call ps_begin(1, gr%nparticles, skipIp, g)

          call tm_phase(TM_LOOP)
          !$OMP PARALLEL DO SCHEDULE(DYNAMIC) PRIVATE(contP)
          do ip = 1,gr%nparticles
            if (skipIp(ip)) cycle
            call tm_parcel_begin()
            contP => null(); if (allocated(contArr)) contP => contArr(ip)
            if (gr%resOn) then
              call integrate(gr%particle(ip),self%geoblock,self%gasblock,self%source,self%euler(:,gr%famID), &
                              mat%hTab,mat%cpTab,mat%rhoTab,mat%mupTab,mat%sigTab,mat%psatTab, &
                              mat%LvTab,mat%cpvTab, slot=ip, resid=gr%resid(ip), wallblock=self%wall, klTab=mat%klTab, &
                              epsTab=mat%epsTab, cuts=self%ovl%cuts, cont=contP)
            else
              call integrate(gr%particle(ip),self%geoblock,self%gasblock,self%source,self%euler(:,gr%famID), &
                              mat%hTab,mat%cpTab,mat%rhoTab,mat%mupTab,mat%sigTab,mat%psatTab, &
                              mat%LvTab,mat%cpvTab, slot=ip, wallblock=self%wall, klTab=mat%klTab, epsTab=mat%epsTab, &
                              cuts=self%ovl%cuts, cont=contP)
            endif
            call tm_parcel_end()
          enddo
          !$OMP END PARALLEL DO
          call region_fail_check()
          call countLKFail(gr%particle(1:gr%nparticles), nLKfail(m))
          call ps_end()
          !> block mode: the parcels this loop stopped at a rank face, packed for the sweep's hand-over
          if (block_mode()) call self%boxHanded(m, g, 1, gr%nparticles, contArr)
          !> The residues of this group's parcels join its carried material's group, on this rank.
          if (gr%resOn .and. allocated(contArr)) then
            if (.not. allocated(resHand)) allocate(resHand(nm))
            call drainResidues(self%material(gr%carriedID)%group(1), gr, self%material(gr%carriedID)%hTab, &
                               self%material(gr%carriedID)%rhoTab, self%gasblock, cont=contArr, &
                               hand=resHand(gr%carriedID)%v)
          elseif (gr%resOn) then
            call drainResidues(self%material(gr%carriedID)%group(1), gr, self%material(gr%carriedID)%hTab, &
                               self%material(gr%carriedID)%rhoTab, self%gasblock)
          endif
          call tm_phase(TM_SOLVE)
        endif
        end associate group
      enddo
      end associate material
      !> MPI: each file's index to the root rank, every rank in the same order (collective)
      if (trajOn) call ps_close(STR_TRAJ, self%pidx(STR_TRAJ, m))
      if (scatOn) call ps_close(STR_SCAT, self%pidx(STR_SCAT, m))
      if (snapOn) call ps_close(STR_SNAP, self%pidx(STR_SNAP, m))
      if (planeOn) call ps_close(STR_PLANE, self%pidx(STR_PLANE, m))
      if (injOn) call ps_close(STR_INJ, self%pidx(STR_INJ, m))
      call ps_close(STR_EXIT, self%pidx(STR_EXIT, m))
    enddo
    enddo

    !> Sum the partial grid sums across ranks, in rank order, before finalize, which is nonlinear.
    call tm_phase(TM_REDUCE)
    !> block mode: the parcels stopped at rank faces this sweep to their blocks' ranks (they replace the arrivals)
    if (block_mode()) call self%handOverSweep()
    call self%reportHandover()
    call reduce_accumulators(self%source, self%euler, sourceSwitch, eulerSwitch, self%wall)
    if (depTally .and. eulerSwitch) then
      allocate(noSrc(nb))
      call reduce_accumulators(noSrc, eulAbs, .false., .true.)
      nEul(1) = eulDepN
      call mpi_allreduce_sum_i4_array(nEul, 1)
      eulDepN = nEul(1)
    endif
    call tm_phase(TM_FINALIZE)
    !> Chimera: the cut records summed in rank order, then the overlap mirror on the summed deposits (the deposit
    !  cells: geometry cells at gas order 1, dual cells at gas order 2).
    if (allocated(self%ovl%cuts)) then
      if (allocated(self%ovl%cuts%acc))  call mpi_ordered_sum_r8_array(self%ovl%cuts%acc,  size(self%ovl%cuts%acc))
      if (allocated(self%ovl%cuts%accE)) call mpi_ordered_sum_r8_array(self%ovl%cuts%accE, size(self%ovl%cuts%accE))
    endif
    if (allocated(self%ovl%blk)) then
      if (sourceSwitch) call mirrorSource(self%source, self%ovl, self%mirrored)
      if (eulerSwitch) then
        do m = 1, nm
          do g = 1, self%material(m)%ngroups
            fam = self%material(m)%group(g)%famID
            if (ord2) then
              call mirrorEuler(self%euler(:, fam), self%gasblock, self%ovl, fam)
            else
              call mirrorEuler(self%euler(:, fam), self%geoblock, self%ovl, fam)
            endif
          enddo
        enddo
      endif
    endif
    !> One dual cell per 101 vertex class, before the nonlinear finalize.
    if (allocated(self%classes)) call combineInterfaceDual(self%source, self%euler, self%classes, self%gasblock)
    if (allocated(self%classes) .and. allocated(noSrc)) call combineInterfaceDual(noSrc, eulAbs, self%classes, &
                                                                                  self%gasblock)
    !> depTally (test drivers): the sums finalize receives, beside their counts; a chimera mirror adds after them
    if (depTally) then
      if (allocated(self%ovl%blk)) &
        error stop 'IGLOO: depTally with a chimera (102) overlap: the mirror adds to the sums after the counts'
      call keepDeposits(self%source)
    endif

    !> Finalize the source/euler fields: reduce to geoblock shape under ord2, mollify across the
    !  blocks, normalize the eulerian moments.
    if (sourceSwitch) then
      do b = 1, nb
        call self%source(b)%finalize(self%geoblock(b))
      enddo
      call tm_nest(TM_SMOOTH)
      allocate(exch(nsm() + 4, nb))
      call mollifySourceBlocks(self%source, self%geoblock, self%links, self%donors, exch)
      call tm_unnest()
      !> the chimera halo's exchange joins the mirrored totals: Sum over blocks - mirrored = once-counted
      if (allocated(self%mirrored)) then
        do b = 1, nb
          self%mirrored(b)%mass = self%mirrored(b)%mass + exch(1:nsm(), b)
          self%mirrored(b)%mom  = self%mirrored(b)%mom  + exch(nsm()+1:nsm()+3, b)
          self%mirrored(b)%en   = self%mirrored(b)%en   + exch(nsm()+4, b)
        enddo
        if (mpi_is_root) then
          do b = 1, nb
            write(*,'(A,I0,A,*(1X,ES23.15E3))') ' [IGLOO] chimera overlap: block ', b, &
              ' mirrored source (mass, momentum, energy):', self%mirrored(b)%mass, self%mirrored(b)%mom, &
              self%mirrored(b)%en
          enddo
        endif
      endif
    endif
    if (eulerSwitch) then
      do m = 1, nm
        do g = 1, self%material(m)%ngroups
          fam = self%material(m)%group(g)%famID
          do b = 1, nb
            call self%euler(b, fam)%reduce(self%geoblock(b))
            if (allocated(noSrc)) call eulAbs(b, fam)%reduce(self%geoblock(b))
          enddo
          call tm_nest(TM_SMOOTH)
          call mollifyEulerBlocks(self%euler(:, fam), self%geoblock, self%links, self%donors)
          call tm_unnest()
          do b = 1, nb
            call self%euler(b, fam)%normalize(self%material(m)%hTab, &
                                             self%material(m)%cpVariable .and. self%material(m)%solidSelect == 0)
          enddo
        enddo
      enddo
    endif
    call tm_phase(TM_SOLVE)

    !> Wedge fold counters.
    if (axisym) then
      foldStat = [nSectorFold, nMultiFold]
      call mpi_allreduce_sum_i4_array(foldStat, 2)
      if (mpi_is_root .and. sum(foldStat) > 0) write(*,'(A,I0,A,I0,A)') '     - wedge sector folds: ', &
                                                 foldStat(1), ' (multi-sector: ', foldStat(2), ')'
    endif
    if (self%connFaces) call reportBlockChanges()
    noCell = [nInjNoCell]
    call mpi_allreduce_sum_i4_array(noCell, 1)
    if (mpi_is_root .and. noCell(1) > 0) write(*,'(A,I0,A)') ' [WARNING] ', noCell(1), &
      ' parcel(s) whose injection point no cell holds: not integrated'
    noCell = [nDualMiss]
    call mpi_allreduce_sum_i4_array(noCell, 1)
    if (mpi_is_root .and. noCell(1) > 0) write(*,'(A,I0,A)') ' [WARNING] ', noCell(1), &
      ' gas dual-cell search(es) that no dual cell of the block accepted: the nearest candidate taken'
    noCell = [nInjMoved]
    call mpi_allreduce_sum_i4_array(noCell, 1)
    if (mpi_is_root .and. noCell(1) > 0) write(*,'(A,I0,A)') ' [IGLOO] ', noCell(1), &
      ' parcel(s) whose injection point lies outside its injection cell: given to the cell that holds it'
    noCell = [nInjNoRatio]
    call mpi_allreduce_sum_i4_array(noCell, 1)
    if (mpi_is_root .and. noCell(1) > 0) write(*,'(A,I0,A)') ' [IGLOO] ', noCell(1), &
      ' parcel(s) of a 411/413 inlet given the speed ratio 1, no march over delta: the reference gas speed (411: of'// &
      ' the face, 413: of the injection cell) is 0 or not finite'
    if (any(self%material(:)%brkupSelect == 3)) then
      khrtWarn = [nKHRTwarn]
      call mpi_allreduce_sum_i4_array(khrtWarn, 1)
      if (mpi_is_root .and. khrtWarn(1) > 0) write(*,'(A,I0,A)') &
        ' [WARNING] Reitz-KHRT outside its hypotheses (Oh > 1 or rho_g/rho_p > 0.1) in ', khrtWarn(1), &
        ' model evaluations'
    endif
    call mpi_allreduce_sum_i4_array(nLKfail, nm)
    if (mpi_is_root) then
      do m = 1, nm
        if (nLKfail(m) > 0) write(*,'(A,A,A,I0,A)') ' [WARNING] LK-interface: material ', &
          trim(self%material(m)%matName), ': the Langmuir-Knudsen fixed point not bracketed in ', nLKfail(m), &
          ' parcel(s); their rate is the bracket''s best estimate'
      enddo
    endif
    if (mpi_is_root) then
      if (snapOn) then
        write(*,'(A,ES16.8E2,A)') '  Stop condition : time-end = ', tEnd, ' s reached, or the particle left the domain'
      else
        write(*,*)" Stop condition : All particles out of domain!"
      endif
    endif
    call tm_phase(TM_IDLE)

  end subroutine solve


  !> The lowest burnout mass min(epsBurn m0, mBurnAbs) [kg] of group g's injected parcels: m0 = pi/6 rho d^3 at each
  !  injected diameter and the material's lowest density (its table, rho-solid, the carried material at injection).
  pure function groupBurnoutMass(mat, g) result(mb)
    use IGLOO_variables, only: pi, epsBurn, mBurnAbs
    implicit none
    type(obj_material), intent(in) :: mat
    integer,            intent(in) :: g
    real(R8) :: mb, rhoLo, d
    integer  :: ip

    mb = mBurnAbs
    associate(gr => mat%group(g))
    if (gr%rhoVariable) then
      rhoLo = minval(mat%rhoTab, mask=mat%rhoTab > 0._R8)
    else
      rhoLo = gr%rho
    endif
    if (gr%rhoSol > 0._R8) rhoLo = min(rhoLo, gr%rhoSol)
    if (gr%carry0 > 0._R8 .and. gr%rhoCar > 0._R8) rhoLo = min(rhoLo, gr%rhoCar)
    if (rhoLo > 0._R8 .and. rhoLo < huge(rhoLo)) then
      do ip = 1, gr%nparticles
        d = gr%particle(ip)%dInj
        if (d > 0._R8) mb = min(mb, epsBurn*pi/6._R8*rhoLo*d**3)
      enddo
    endif
    end associate
  end function groupBurnoutMass


  !> Drag force and heat rate exerted on the gas by np particles of material mID at the given state.
  pure function getSourceTerms(self,gas,vel,Tp,rhop,np,mID) result(FdragQdot)
    use, intrinsic :: iso_fortran_env, only : R8 => real64
    use IGLOO_Lib_Properties, only: tableValue, Tmin, Tmax
    use IGLOO_variables,      only: pi, dragSelect, heatSelect
    use IGLOO_Lib_Drag
    use IGLOO_Lib_Heat
    implicit none
    class(obj_IGLOO), intent(in) :: self
    integer,          intent(in) :: mID
    real(R8),         intent(in) :: gas(9), vel(3), Tp, np, rhop
    real(R8) :: FdragQdot(4), vdiff(3), Fdrag(3)
    real(R8) :: rhog, Tg, gamma, mug, kg, Rg
    real(R8) :: Re, Ma, Tr, Pr, Nu, Cd, slip, Qdot, d, rhom, eps
    real(R8), parameter :: oneThird =0.33333333333333333_R8, &
                           sixOverPi=1.90985931710274403_R8, &
                           piOver8  =0.39269908169872415_R8
    
    if (self%material(mID)%rhoVariable) then
      rhom = tableValue(self%material(mID)%rhoTab, Tmin, Tmax, Tp)
    else
      rhom = self%material(mID)%rho
    endif
    rhog  = gas(1)
    vdiff = gas(2:4)-vel
    Tg = gas(5); gamma = gas(6); Rg = gas(7); mug = gas(8); kg = gas(9)
    slip  = norm2(vdiff)
    d  = (sixOverPi*rhop/(rhom*np+1e-20))**oneThird
    Re = rhog*slip*d/mug
    Ma = slip/sqrt(gamma*Rg*Tg)
    Tr = Tp/Tg
    Pr = mug*gamma*Rg/((gamma-1)*kg)
    Cd = drag(Re,Ma,gamma,Tr,dragSelect)
    Nu = heat(Re,Pr,Ma,heatSelect)
    Fdrag = piOver8*Cd*d*Re*mug*vdiff
    Qdot  = Nu*kg*pi*d*(Tg-Tp)
    !> the emissivity at Tp: the material's column, else its constant
    eps = self%material(mID)%emissivity
    if (self%material(mID)%epsVariable) eps = tableValue(self%material(mID)%epsTab, Tmin, Tmax, Tp)
    if (eps > 0._R8) Qdot = Qdot + radiativeHeat(eps, d, Tg, Tp)
    Qdot  = Qdot + Fdrag(1)*vel(1)+Fdrag(2)*vel(2)+Fdrag(3)*vel(3)
    FdragQdot = [Fdrag, Qdot]*np

  end function getSourceTerms


  !> Write the grid fields (root only): the source and eulerian fields and, with [IGLOO-Erosion], the wall file;
  !  merge this sweep's per-rank particle files and print the timing report (timers = on).
  subroutine writeout(self)
    use IGLOO_IO
    use IGLOO_Mod_MPI,     only: mpi_is_root, mpi_barrier_env
    use IGLOO_Mod_Timing,  only: tm_phase, tm_report, TM_WRITE
    use IGLOO_Lib_Erosion, only: erosionOn
    use IGLOO_variables,   only: timeAccurate
    implicit none
    class(obj_IGLOO), intent(inout) :: self
    character(len=:), allocatable :: ftag

    !> Time-accurate: the outputs at the parent's clock, under set_output's choice and tag
    if (timeAccurate) then
      call writeTimeAccurate(self)
      return
    endif
    !> A solve that wrote no particle file: no grid file, no merge, no report (set_output; the same on every rank)
    if (.not. self%wroteLast) then
      if (mpi_is_root) write(*,'(A)') ' [IGLOO] writeout: the last sweep wrote no file'
      return
    endif
    !> The last solve's tag (the sweep tag before any solve)
    ftag = self%sweepTag()
    if (allocated(self%tagLast)) ftag = self%tagLast

    !> Every rank has closed its shards before root merges them.
    call tm_phase(TM_WRITE)
    call mpi_barrier_env()

    if (mpi_is_root) then
      call write_outfield(self%material,self%geoblock,self%source,self%euler,self%srcSwitch, &
                          self%eulSwitch, tag=ftag)
      if (erosionOn) call write_wallfield(self%material, self%geoblock, self%wall, tag=ftag)

      !> Collapse the last solve's per-rank shards into the serial layout (no-op at one rank).
      if (allocated(self%pidx)) call merge_rank_particle_files(self%material, self%pidx, tag=ftag)
    endif

    !> Every rank: one gather to root when timing is on.
    call tm_report(self%sweep)

  end subroutine writeout


  !> A time-accurate run's outputs, never inside a step: after set_output(.false., ...) none; else the
  !  last stage's source, the wall window's rates ([IGLOO-Erosion]) and the parcels in flight, under the tag of the
  !  last set_output ('' before any call).
  subroutine writeTimeAccurate(self)
    use IGLOO_IO,          only: write_outfield
    use IGLOO_Mod_MPI,     only: mpi_is_root
    use IGLOO_records,     only: rec_setup
    use IGLOO_Lib_Erosion, only: erosionOn
    implicit none
    class(obj_IGLOO), intent(inout) :: self
    character(len=:), allocatable :: tag

    if (self%taStages /= 0) error stop 'IGLOO: writeout: inside a time-accurate step (Shared_Step_End first)'
    if (self%outSet .and. .not. self%outWrite) then
      if (mpi_is_root) write(*,'(A)') ' [IGLOO] writeout: set_output asks for no file'
      return
    endif
    if (self%outSet) then
      tag = self%outTag
    else
      tag = ''
    endif
    if (mpi_is_root .and. allocated(self%source(1)%sourceMom)) &
      call write_outfield(self%material, self%geoblock, self%source, self%euler, .true., .false., tag=tag)
    if (erosionOn) call closeWallWindow(self, tag)
    call rec_setup()
    call writeSnapshots(self, tag)
  end subroutine writeTimeAccurate


  !> The parcels in flight, one file per material: OUTPUT/<prefix>snapshot-<material><tag>.dat|.bin (particle-format),
  !  X Y Z U V W T d_p N ID time; a zone per group (text) or the group column (binary), in slot order (block mode: each
  !  rank's shard, merged by the root in (group, ID) order).
  subroutine writeSnapshots(self, tag)
    use IGLOO_variables, only: partBin, IGLOO_phase_prefix
    use IGLOO_records,   only: recList, rec_push, rec_emit, ps_open, ps_head, ps_text, ps_begin, ps_end, ps_close, &
                               STR_SNAP, L_POP, rec_id_layout
    use IGLOO_IO,        only: merge_sorted_stream
    use IGLOO_Mod_MPI,   only: block_mode, mpi_is_root, mpi_barrier_env
    implicit none
    class(obj_IGLOO), intent(inout) :: self
    character(len=*), intent(in)    :: tag
    type(recList)   :: rows
    type(partIndex) :: idx
    logical, allocatable :: skip(:)
    character(len=:), allocatable :: g3
    character, parameter :: LF = achar(10)
    integer :: m, g, ip, u

    do m = 1, size(self%material)
      associate(mat => self%material(m))
      !> a time-accurate run's IDs grow with every release: its ID columns are 20 characters wide
      call rec_id_layout(.true.)
      open(newunit=u, file=partFileName('snapshot-', mat%matName, tag, merge('.bin', '.dat', partBin)), &
           access='stream', form='unformatted', status='replace')
      call ps_open(STR_SNAP, u)
      call ps_head(STR_SNAP, ' variables="X","Y","Z","U","V","W","T","d<sub>p","N","ID","time"'//LF, mat%matName, &
                   mat%ngroups, L_POP, '')
      do g = 1, mat%ngroups
        associate(gr => mat%group(g))
        g3 = groupWord(g)
        call ps_text(STR_SNAP, 'Zone T="Mat '//trim(mat%matName)//' Group'//g3//'"'//LF, g, 0)
        if (gr%nactive == 0) cycle
        if (allocated(skip)) deallocate(skip)
        allocate(skip(gr%nactive))
        do ip = 1, gr%nactive
          skip(ip) = gr%particle(ip)%time < 0._R8
        enddo
        call ps_begin(1, gr%nactive, skip, g)
        do ip = 1, gr%nactive
          if (skip(ip)) cycle
          call rec_push(rows, [gr%particle(ip)%stateVar(1:6), gr%particle(ip)%tp, gr%particle(ip)%d, &
                               gr%particle(ip)%npdot, transfer(gr%particle(ip)%ID, 0._R8), gr%particle(ip)%time], L_POP)
          call rec_emit(rows, STR_SNAP, ip, gr%particle(ip)%ID)
        enddo
        call ps_end()
        end associate
      enddo
      call ps_close(STR_SNAP, idx)
      if (block_mode()) then
        if (mpi_is_root) call merge_sorted_stream('OUTPUT/'//trim(IGLOO_phase_prefix)//'snapshot-'//trim(mat%matName)// &
                                                  tag, idx, merge('.bin', '.dat', partBin), .false.)
        call mpi_barrier_env()
      endif
      end associate
    enddo
  end subroutine writeSnapshots


  !> The wall window closes: OUTPUT/<prefix>wall<tag>.tec holds its sums over its duration (window-averaged rates); a
  !  window without a step repeats the last closed one (zero before the first). The next window opens empty.
  subroutine closeWallWindow(self, tag)
    use IGLOO_IO,          only: write_wallfield
    use IGLOO_Lib_Erosion, only: zeroWall
    use IGLOO_Mod_MPI,     only: mpi_is_root, block_mode, mpi_sum_wall
    use IGLOO_variables,   only: timeAccurate
    implicit none
    class(obj_IGLOO), intent(inout) :: self
    character(len=*), intent(in)    :: tag
    type(obj_wallblock), allocatable :: rate(:)
    integer :: b, f

    if (.not. allocated(self%wallLast)) then
      self%wallLast = self%wall
      call zeroWall(self%wallLast)
    endif
    if (self%winSpan > 0._R8) then
      self%wallLast = self%wall
      !> block mode, time-accurate: each rank's impacts of the window (its parcels'), summed in rank order; the root
      !  writes them. (A steady sweep's wall sums are summed in solve already.)
      if (timeAccurate .and. block_mode()) call mpi_sum_wall(self%wallLast)
      self%lastSpan = self%winSpan
      call zeroWall(self%wall)
      self%winSpan = 0._R8
    elseif (mpi_is_root) then
      if (self%lastSpan > 0._R8) then
        write(*,'(A)') ' [IGLOO] wall window without a step: wall'//tag//' repeats the last window'
      else
        write(*,'(A)') ' [IGLOO] wall window without a step: wall'//tag//' holds zeros (no window has closed yet)'
      endif
    endif
    rate = self%wallLast
    do b = 1, size(rate)
      do f = 1, 6
        if (rate(b)%on(f) .and. self%lastSpan > 0._R8) rate(b)%face(f)%acc = rate(b)%face(f)%acc/self%lastSpan
      enddo
    enddo
    if (mpi_is_root) call write_wallfield(self%material, self%geoblock, rate, tag=tag)
  end subroutine closeWallWindow


  !> After a parcel loop: count the parcels whose LK fixed point was not bracketed, and clear their flags.
  subroutine countLKFail(parts, n)
    use IGLOO_particles, only: obj_particle
    implicit none
    type(obj_particle), intent(inout) :: parts(:)
    integer,            intent(inout) :: n
    n = n + count(parts(:)%lkFail)
    parts(:)%lkFail = .false.
  end subroutine countLKFail


  !> The sweep's block changes, summed over the ranks and printed by the root rank.
  subroutine reportBlockChanges()
    use IGLOO_variables, only: nConnHit, nSweepHit, nRimExit, nStencilRefresh
    use IGLOO_Mod_MPI,   only: mpi_allreduce_sum_i4_array, mpi_is_root
    implicit none
    integer :: cnt(4)
    cnt = [nConnHit, nSweepHit, nRimExit, nStencilRefresh]
    call mpi_allreduce_sum_i4_array(cnt, 4)
    if (mpi_is_root) write(*,'(A,4(I0,A))') ' [IGLOO] block changes: ', cnt(1), ' via the connected cell, ', cnt(2), &
      ' via the block sweep, ', cnt(3), ' rim exits; stencil refreshed on a block change at a boundary entry: ', cnt(4), ''
  end subroutine reportBlockChanges


  !> Print the IGLOO banner.
  subroutine print_header()
    write(*,*)
    write(*,*) ' ============================================================================= '
    write(*,*) '|                  ///    /////    //       /////    /////                    |'
    write(*,*) '|                  ///   //        //      //  //   //  //                    |'
    write(*,*) '|                  ///   //  ///   //      //  //   //  //                    |'
    write(*,*) '|                  ///   //   //   //      //  //   //  //                    |'
    write(*,*) '|                  ///   //////    //////  /////    /////                     |'
    write(*,*) '|-----------------------------------------------------------------------------|'
    write(*,*) '|            Integration of a General Lagrangian One-Way ODE set              |'
    write(*,*) ' ============================================================================= '
    write(*,*)
  end subroutine print_header


  !> The largest ID a steady sweep of material mat can write: its groups' pinned parcels (IDs 1 to nInjected), its
  !  residues (at most birthBase) and its nBirth births over every rank (birthBase + 1 to birthBase + nBirth, birthIDs);
  !  the same on every rank.
  pure integer(I8) function sweepIdTop(mat, nBirth) result(top)
    type(obj_material), intent(in) :: mat
    integer,            intent(in) :: nBirth
    integer :: g
    top = int(mat%birthBase, I8) + int(nBirth, I8)
    do g = 1, mat%ngroups
      top = max(top, int(mat%group(g)%nInjected, I8))
    enddo
  end function sweepIdTop


  !> The residue records of a burning group's parcels become parcels of its carried material's group pg
  !  (rank-local; hTab, rhoTab the carried material's tables): the particle array grows, the new range is set up and
  !  each takes its birth state; ID = resBase + the parent's ID. At gas order 2 each finds its gas dual cell.
  subroutine drainResidues(pg, gr, hTab, rhoTab, gasblock, cont, hand)
    use IGLOO_data_phases, only: obj_group, birthParcel
    use IGLOO_variables,   only: ord2
    implicit none
    type(obj_group),     intent(inout) :: pg
    type(obj_group),     intent(inout) :: gr
    real(R8),            intent(in)    :: hTab(:), rhoTab(:)
    type(obj_flowblock), intent(in)    :: gasblock(:)
    !> block mode: gr's continuations; hand, by pg's slot, the residues' start counts (their parents' hand-overs)
    type(integrateCont), intent(in), optional :: cont(:)
    integer, allocatable, intent(inout), optional :: hand(:)
    integer, allocatable :: tmp(:)
    integer :: ip, e, k, nNew, start, nEnd

    nNew = 0
    do ip = 1, gr%nparticles
      nNew = nNew + gr%resid(ip)%n
    enddo
    if (nNew == 0) return
    start = pg%nparticles + 1
    nEnd  = pg%nparticles + nNew
    if (nEnd > size(pg%particle)) call resizeParticleArray(pg%particle, max(2*size(pg%particle), nEnd))
    call pg%setup_particleODE(start, nEnd)
    call pg%assign_group2particle(start, nEnd)
    if (present(hand)) then
      allocate(tmp(nEnd)); tmp = 0
      if (allocated(hand)) tmp(1:min(size(hand), nEnd)) = hand(1:min(size(hand), nEnd))
      call move_alloc(tmp, hand)
    endif
    k = start - 1
    do ip = 1, gr%nparticles
      do e = 1, gr%resid(ip)%n
        k = k + 1
        if (present(hand) .and. present(cont)) hand(k) = cont(ip)%handed
        call birthParcel(pg%particle(k), gr%resid(ip)%item(e), gr%resBase + gr%resid(ip)%item(e)%parent, gr%dRes, &
                         hTab, rhoTab)
        if (ord2) then
          call pg%particle(k)%findDualCell(gasblock(gr%resid(ip)%item(e)%ipos(1)), seed=gr%resid(ip)%item(e)%igas)
          pg%particle(k)%igasOld = pg%particle(k)%igas
        endif
      enddo
    enddo
    pg%nparticles = nEnd
    pg%nactive    = nEnd

  end subroutine drainResidues


  !> Block mode, steady: the residues drained into group g of material m start from their parents' hand-over counts
  !  (slots before the arrivals: drainResidues appends them before the group's own loop).
  subroutine residueCounts(resHand, m, g, cont)
    type(handList), allocatable, intent(inout) :: resHand(:)
    integer,                     intent(in)    :: m, g
    type(integrateCont),         intent(inout) :: cont(:)
    integer :: n
    if (.not. allocated(resHand) .or. g /= 1) return
    if (.not. allocated(resHand(m)%v)) return
    n = min(size(resHand(m)%v), size(cont))
    cont(1:n)%handed = resHand(m)%v(1:n)
    deallocate(resHand(m)%v)
  end subroutine residueCounts


  !> Under MPI: an absorption or removal flag (absColumns, absorbs, removes) set on any rank set on every rank. Collective.
  subroutine agreeImportFlags()
    use IGLOO_variables, only: absColumns, absorbs, removes
    use IGLOO_Mod_MPI,   only: mpi_size_, mpi_allreduce_max_i4_array
    implicit none
    integer, allocatable :: f(:)
    integer :: n
    if (mpi_size_ <= 1) return
    n = size(absorbs)
    f = [merge(1, 0, absColumns), merge(1, 0, absorbs), merge(1, 0, removes)]
    call mpi_allreduce_max_i4_array(f, size(f))
    absColumns = f(1) > 0
    absorbs = f(2:n+1) > 0
    removes = f(n+2:2*n+1) > 0
  end subroutine agreeImportFlags


  !> Absorption and removal: last sweep's held mass becomes heldLast, the shares of the next sweep's; last sweep's
  !  absorbed and removed amounts are dropped (the coupler has read them).
  subroutine keepHeldMass(src)
    implicit none
    type(obj_sourceblock), intent(inout) :: src(:)
    integer :: b

    do b = 1, size(src)
      if (allocated(src(b)%held)) then
        if (allocated(src(b)%heldLast)) deallocate(src(b)%heldLast)
        call move_alloc(src(b)%held, src(b)%heldLast)
      endif
      if (allocated(src(b)%absorbed)) deallocate(src(b)%absorbed)
      if (allocated(src(b)%removed))  deallocate(src(b)%removed)
    enddo

  end subroutine keepHeldMass


  !> The births a coupler added to a born-only material become parcels of its group pg, birth e on the rank that
  !  owns e (striped MPI) or on the rank that added it (block mode): the particle array grows, the new range is set up
  !  and each takes its birth state; ID = birthBase + gid(e) (birthIDs). hTab, rhoTab: the material's tables. At gas
  !  order 2 each finds its gas dual cell.
  subroutine drainBirths(pg, births, birthBase, hTab, rhoTab, gasblock, gid)
    use IGLOO_data_phases, only: obj_group, shedList, birthParcel
    use IGLOO_Mod_MPI,     only: owns_particle, block_mode
    use IGLOO_variables,   only: ord2
    implicit none
    type(obj_group),     intent(inout) :: pg
    type(shedList),      intent(in)    :: births
    integer,             intent(in)    :: birthBase
    real(R8),            intent(in)    :: hTab(:), rhoTab(:)
    type(obj_flowblock), intent(in)    :: gasblock(:)
    integer(I8),         intent(in)    :: gid(:)
    integer :: e, k, nNew, start, nEnd

    nNew = 0
    do e = 1, births%n
      if (block_mode() .or. owns_particle(e)) nNew = nNew + 1
    enddo
    if (nNew == 0) return
    start = pg%nparticles + 1
    nEnd  = pg%nparticles + nNew
    if (nEnd > size(pg%particle)) call resizeParticleArray(pg%particle, max(2*size(pg%particle), nEnd))
    call pg%setup_particleODE(start, nEnd)
    call pg%assign_group2particle(start, nEnd)
    k = start - 1
    do e = 1, births%n
      if (.not. (block_mode() .or. owns_particle(e))) cycle
      k = k + 1
      associate(kid => pg%particle(k), rec => births%item(e))
      call birthParcel(kid, rec, int(birthBase, I8) + gid(e), rec%diam, hTab, rhoTab)
      if (ord2) then
        call kid%findDualCell(gasblock(rec%ipos(1)))
        kid%igasOld = kid%igas
      endif
      end associate
    enddo
    pg%nparticles = nEnd
    pg%nactive    = nEnd

  end subroutine drainBirths


  !> Resize a particle array to newCapacity, preserving the leading entries.
  !> Drop the pinned boundary parcels of family fam whose injection cell injects nothing for it: column 1 of the
  !  cell's 401-403/411/413 payload is zero (401/411: krho/(1 - krho_tot); 402/403/413: gp), so the parcel would carry
  !  zero mass. The parcels kept stay in their pinning order, renumbered 1..n (the IDs solve gives them each sweep,
  !  and from which it seeds their random streams); a parcel of an assigned stream (iInj all 0) is kept. ndrop: the
  !  parcels dropped.
  subroutine dropZeroFlow(gr, block, fam, ndrop)
    use IGLOO_data_phases, only: obj_group
    implicit none
    type(obj_group), intent(inout) :: gr
    type(obj_block), intent(in)    :: block(:)
    integer,         intent(in)    :: fam
    integer,         intent(out)   :: ndrop
    integer :: ip, n, am, an
    logical :: keep

    ndrop = 0
    if (.not. allocated(gr%particle)) return
    n = 0
    do ip = 1, gr%nparticles
      keep = .true.
      associate(p => gr%particle(ip))
      if (any(p%iInj /= 0)) then
        call block(p%iInj(1))%ijk2fmn(p%iInj(2), p%iInj(3), p%iInj(4), p%fInj, am, an)
        if (am > 0) then
          associate(cell => block(p%iInj(1))%face(p%fInj)%cell(am, an))
          select case (cell%bcdef)
          case (401:403, 411, 413)
            if (allocated(cell%properties)) keep = cell%properties(fam, 1) /= 0._R8
          end select
          end associate
        endif
      endif
      end associate
      if (.not. keep) then
        ndrop = ndrop + 1
        cycle
      endif
      n = n + 1
      if (n /= ip) gr%particle(n) = gr%particle(ip)
    enddo
    if (ndrop == 0) return
    call resizeParticleArray(gr%particle, n)
    gr%nparticles = n
    do ip = 1, n
      gr%particle(ip)%ID = ip
    enddo
  end subroutine dropZeroFlow


  subroutine resizeParticleArray(arr, newCapacity)
    use IGLOO_particles, only: obj_particle
    implicit none
    type(obj_particle), allocatable, intent(inout) :: arr(:)
    integer, intent(in) :: newCapacity
    type(obj_particle), allocatable :: tmp(:)
    integer :: n
    n = min(size(arr), newCapacity)
    allocate(tmp(newCapacity))
    tmp(1:n) = arr(1:n)
    call move_alloc(tmp, arr)
  end subroutine resizeParticleArray


  !> Resize a shed-list array to newCapacity, preserving the leading entries and their capacity.
  subroutine resizeShedArray(arr, newCapacity)
    use IGLOO_data_phases, only: shedList
    implicit none
    type(shedList), allocatable, intent(inout) :: arr(:)
    integer, intent(in) :: newCapacity
    type(shedList), allocatable :: tmp(:)
    integer :: n
    n = min(size(arr), newCapacity)
    allocate(tmp(newCapacity))
    tmp(1:n) = arr(1:n)
    call move_alloc(tmp, arr)
  end subroutine resizeShedArray


end module IGLOO_module
