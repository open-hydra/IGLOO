module Lib_Integration
  use, intrinsic :: iso_fortran_env, only : R8 => real64
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  implicit none
  private
  public :: integrate


contains

  !> Integrate one particle from its current state to domain exit (or burnout) through the
  !  steady gas field, one cell segment at a time, depositing source and Eulerian moments and, at the exit
  !  through a wall cell, its wall impact; in a deposit cell another block's boundary cuts, the part of each
  !  segment's deposits made inside that block also joins the cell's record.
  subroutine integrate(part,geoblock,gasblock,srcblock,eulblock,     &
                        hTab,cpTab,rhoTab,mupTab,sigTab,psatTab,LvTab,cpvTab, slot,shed,noShed,resid,wallblock,klTab, &
                        epsTab,cuts,cont)
    use, intrinsic :: iso_fortran_env, only : R8 => real64
    use IGLOO_data_phases, only: obj_shed, shedList, CHILD_RADIX
    use IGLOO_variables,  only: iprint,dtprint,dsprint,dcellSet,tEnd,timeOn,snapOn,frozenOn,nMaxRefl, &
                                nb,toll,ord2,mesh2D,                      &
                                eulerSwitch,sourceSwitch, phaseChange,     &
                                bodyAccel, srcBodyForce, axisym, bodyForce, dragSelect, &
                                nSectorFold, nMultiFold, nStencilRefresh,  &
                                nInjNoCell, nInjMoved, nInjNoRatio, shedCap, &
                                trajOn, scatOn, injOn, dNscat, npFloor, sixOverPi, pi, &
                                rowMech, rowThermo, rowAdim, adimBrk, nAdim, stokesLen, &
                                epsBurn, mBurnAbs,                         &
                                planeOn, planeX, failAfter, maxInnerIter, nm, nsm, &
                                carryColumns, procColumns, absColumns, rowCarry, rowProc, &
                                trackProc, absorbs, removes
    use IGLOO_particles,  only: obj_particle, eps
    use IGLOO_bcBox,      only: axisymFold, sectorDs, stallStep
    use IGLOO_data_block, only: obj_block, obj_flowblock, obj_eulerblock, obj_sourceblock, obj_wallblock
    use IGLOO_Lib_Erosion, only: isWallCode, erosionRatio
    use IGLOO_Lib_Properties
    use Lib_Equations
    use Lib_RHS, only: packAuxVars, nauxvar, packAuxState, unpackAuxState,     &
                       packEventVar, unpackEventVar,                           &
                       rhsStandard, rhsEvaporation, rhsBreakupOnly, rhsEvapBreakup, &
                       rhsBurn, rhsSolidification, rhsBurnCarry,                &
                       ind_d, ind_rho, ind_sig, ind_mup, ind_m, ind_rs, ind_mb,     &
                       ind_sb1, ind_sb2, ind_sph,                                   &
                       ind_evd, ind_evn, ind_ev1, ind_ev2,                          &
                       nauxstate, neventvar, nbrkst,                                &
                       mod_brkSelect, mod_propFlags, mod_model, mod_isSolid,        &
                       mod_bp, mod_bpMethod, mod_bpScale
    use oslo,              only: Run_ODESolver, no_jacobian
    use IGLOO_Lib_Breakup, only: nchild
    use IGLOO_Lib_Statistics, only: childPhase
    use IGLOO_Lib_Combustion, only: imRhoC, carryLawPath, directOnset
    use IGLOO_Lib_Evaporation, only: COMB_DIRECT
    use IGLOO_Lib_Solidification, only: solidPhaseAtInjection, eventFunction, eventValue, eventCrossed, &
                                        eventPassed, solidTransition, solidTransitionTab, solidDiameter, &
                                        phUndercooled, breakupStateAtSwitch
    use IGLOO_Mod_MPI,     only: mpi_size_, region_fail, region_failed, owns_block
    use IGLOO_Mod_Packet,  only: integrateCont
    use IGLOO_records,     only: rec_slot_segment
    use IGLOO_overlap,     only: overlapCuts, chordInside
    use IGLOO_records,     only: recList, rec_emit, rec_emit_traj, rec_push, rec_break, &
                                 STR_TRAJ, STR_EXIT, STR_PLANE, STR_SNAP, STR_SCAT, STR_INJ, L_INJ, &
                                 L_ROW, L_ROW_T, L_ROW_F, L_ROW_TF, L_ROW_S, L_ROW_TS, &
                                 L_EXIT, L_EXIT_T, L_EXIT_F, L_EXIT_TF, L_PLANE, L_SCAT, L_SCAT_F
    implicit none
    class(obj_particle),   intent(inout) :: part
    type(obj_block),       intent(in)    :: geoblock(nb)
    type(obj_flowblock),   intent(in)    :: gasblock(nb)
    type(obj_sourceblock), intent(inout) :: srcblock(nb)
    type(obj_eulerblock),  intent(inout) :: eulblock(nb)
    real(R8),              intent(in)    :: hTab(:),cpTab(:),rhoTab(:),     &
                                            mupTab(:),sigTab(:),psatTab(:),LvTab(:),cpvTab(:)
    !> The parcel's slot in its loop's ordered window of the particle files (its storage index)
    integer,               intent(in)    :: slot
    !> This parent's shed list (intent(inout) required).
    type(shedList),        intent(inout), optional :: shed
    !> True on the last generation pass: sheds are suppressed and the parent keeps the mass.
    logical,               intent(in),    optional :: noShed
    !> This parent's burnout-residue list (a carrying material with residue = on).
    type(shedList),        intent(inout), optional :: resid
    !> [IGLOO-Erosion]: the wall-impact sums of every block.
    type(obj_wallblock),   intent(inout), optional :: wallblock(nb)
    !> The material's liquid conductivity table (a Conductivity column); absent otherwise.
    real(R8),              intent(in),    optional :: klTab(:)
    !> The material's emissivity table (an Emissivity column); absent otherwise.
    real(R8),              intent(in),    optional :: epsTab(:)
    !> Chimera: the deposit cells cut by another block's boundary and their records; absent otherwise.
    type(overlapCuts),     intent(inout), optional :: cuts
    !> block mode, steady: in, a parcel another rank stopped (valid: its loop locals; located: its first cell found);
    !  out, this call's when it stops the parcel at a rank face
    type(integrateCont),   intent(inout), optional :: cont
    !> local variables
    type(obj_shed) :: shedRec   !> staged child record, pushed once complete
    type(obj_shed) :: resRec    !> the burnout residue's record
    logical  :: resBorn         !> the parcel ended consumed with carried material on it: a residue is born
    real(R8) :: mRes, hRes, vRes
    real(R8), allocatable :: gas(:,:), gasVert(:,:), gasState(:)
    real(R8) :: vert(3,8), t1, t2, tStart, deltat, tprint
    real(R8) :: Ein, Eout, Pin(3), Pout(3), massIn, massOut, vol
    real(R8) :: entryPos(3)   ! cell-entry position, for the closed-form body-force work (models 1,3)
    real(R8) :: pMid(3)       ! segment mid position: azimuth of the meridian-frame source deposit
    real(R8) :: dSrc(5), dEul(6)  ! the segment's source and eulerian deposits, for a cut cell's records
    real(R8) :: eulW0, eulZ0, eulV0(3)  ! the segment's start: euler weight, energy state, meridian velocity
    real(R8) :: eulW1, eulZ1, eulV1(3)  ! its end, before the jumps applied at the end
    !> The segment's optional rows of the mass source (variables.f90 lists them)
    real(R8) :: carIn             ! a carrying parcel: the carried flux at cell entry
    real(R8) :: dCar(2)           !   the carried material deposited on it, the carried material it gave the gas
    real(R8) :: dProc(5)          ! a tracked material: W, the mass the process took off, W u, W T
    real(R8) :: dAbs(5)           ! an absorbing material: the mass, momentum, energy the parcel absorbed
    real(R8) :: dHeld             !   the mass it held in the cell over the segment [kg]
    real(R8) :: dmAbs             !   the mass one of its droplets absorbed [kg]
    real(R8) :: dRem(5)           ! a material a coupler removes from: the mass, momentum, energy the parcel lost
    real(R8) :: procSum(5)        ! a tracked material, over the residence's latched steps: SUM w, w u, w T
    real(R8) :: procT             !   (w the mass a step processed, u and T its means over the step); T at the last latch
    real(R8) :: procF             !   the mass of the residence's last, unlatched piece (and of a consumed remnant)
    logical  :: procOn            !   this residence accumulates them
    logical  :: absOn             ! this residence absorbs its share of an offer
    logical  :: remOn             ! this residence loses its share of a removal
    logical  :: geoTrack          ! gas order 2: the geometry cell followed at every step (absorption, removal)
    logical  :: geoSilent         ! a stop at a geometry face that only geoTrack makes: no crossing, no residency, no row
    integer  :: ic, jc, kc        ! the deposit cell (the geo cell, or the gas dual cell at gas order 2)
    integer  :: s
    real(R8) :: wAcc          ! scatter-cloud accumulator: npRef*h per step, a marker per dNscat (host-associated)
    real(R8) :: wAccOld       ! wAcc at the last latched state, restored when a cut step is integrated again
    !> The parcel's rows per particle file, written at its end by emitParcel
    type(recList) :: lTraj, lExit, lPlane, lSnap, lScat, lInj
    !> Parcel-rule rows (print-dcell unset): the last row's t and x, the pre-transport row, the last pushed state
    logical  :: rowsNew, haveRow, wrp
    real(R8) :: tL, xL(3), preRow(20), svRow(6), svPre(6), tRow
    integer  :: nPre, layPre
    integer  :: nWrap         !> 201 wraps so far: the number of the trajectory image the next one starts
    integer  :: segment       !> block mode: this rank's piece of the trajectory (0 on the first rank, +1 per hand-over)
    integer  :: hand0         !> block mode: the parcel's hand-over count, kept across a reset of its continuation
    logical  :: contIn        !> block mode: the loop locals of another rank's stop are restored
    logical  :: located       !> block mode: a parcel handed at time 0, its first cell already found
    logical  :: initialised   !> block mode: a pinned parcel handed at time 0, its injection state already set
    logical  :: resumeTail    !> block mode: the first pass of the loop runs the rest of the stopped iteration only
    integer  :: neq, nsp, ng, b, i, j, k, ngVert, iu, iw, it, iter, nCross, nE, nStall
    integer  :: nRefl         ! gas order 1: segments of this cell that ended in a reflection
    real(R8) :: posPrev(3)    ! last outer-iter position, for the zero-progress guard
    integer  :: nReflW        ! reflections since the progress checkpoint
    real(R8) :: posReflW(3)   ! the progress checkpoint: the position nReflW reflections ago
    logical  :: reflSeg, refl ! this segment reflected off a boundary face; one updateCell's flag
    logical  :: doLoop, IamOut, newGas, eventType, eventFlag, exitLoop, startedOut, burnedOut
    logical  :: sectorOut  !> wedge: the segment ended on a k-plane
    logical  :: foldOnly   !> sector fold with no cell crossing
    logical  :: capEnd     !> the segment ended at a retry's end, short of its own: not residency
    logical  :: crossedSeg !> the segment ended crossing a cell: print-dcell counts it
    real(R8) :: t2Seg      !> the segment's own end
    integer  :: nSect
    logical  :: consumed   !> droplet ended INSIDE the domain with mass still on it
    logical  :: noRatio    !> injection: a 411/413 parcel at ratio 1, its reference gas speed 0 or not finite
    real(R8) :: shedM, shedV(3)   !> KH shed of this segment: the child's birth mass flow and velocity
    real(R8) :: mdotSeg           !> model 3: the stream flow over this segment, before a shed at its end
    real(R8) :: hShed, vShed
    logical  :: atGasBoundary, wasBoundary   ! ord2: geo consulted only at gas-boundary cells
    real(R8) :: geoHexNorms(3,2,6), geoHexCentroids(3,2,6)
    real(R8) :: gasHexNorms(3,2,6), gasHexCentroids(3,2,6)
    logical  :: geoHexDegen(2,6), gasHexDegen(2,6)
    real(R8) :: geoHexTol, gasHexTol   !> the cached cells' containment tolerances
    integer,  parameter :: maxIter=500000, nMaxCell=10, nMaxStall=100
    integer  :: nReflTot
    !> accessed by ODEsystem, rhs1-4, solout via host association
    real(R8) :: y(part%neq), oldLocal(part%neq)
    real(R8) :: auxLocal(nauxvar), childState(nchild)
    logical  :: addChildLocal   !> breakupEvent's shed flag
    logical  :: childDone       !> sheds suppressed for this whole call
    real(R8), allocatable :: stateLocal(:), oldStLocal(:)
    real(R8), allocatable :: eventLocal(:), oldEvLocal(:)
    !> ETAB product-velocity kick, carried out of the aborted step as a delta.
    real(R8) :: kickDV(3)
    logical  :: kickPend
    !> Solidification event of the aborted step: flag, crossing fraction, threshold.
    logical  :: solidEv
    real(R8) :: sEv
    integer  :: whichEv
    real(R8) :: timeLocal, din, dout, deltaS(3), dir(3), taup, tEvt, rhoEvt, tRest
    real(R8) :: xiEntry(3)    ! gas order 2, 3D: the local-coordinate seed of the entry sample (part%xi0 is left as it is)
    real(R8) :: zEnd          ! the law's carried mass at burnout over m_p0 (unused here)
    integer  :: err, nDL, innerIter, jSlot
    integer,  parameter :: nStep=10
    !> Hard cap on child parcels one parent may shed in one call: the child-ID rule's radix (a test hook's lower one)
    integer  :: maxShed
    real(R8), parameter :: safety=0.99, dtMin=1.e-14_R8, tauFactor=100._R8
    !> A segment ends at most segSteps steps of deltat (the solver's largest step) ahead
    real(R8), parameter :: segSteps=20._R8
    real(R8), parameter :: escapeDist=1.e-6_R8   ! min displacement per sliver-escape hop (startedOut)
    !> Burnout threshold on the droplet mass: the lower of a fraction of its reference mass m0 and an absolute bound [kg].

    !> MPI: a parcel of this loop failed; its rank aborts after the join (empty blocks keep the window whole)
    if (region_failed()) then
      call emitParcel()
      return
    endif
    neq = part%neq       !> save local copy of neq
    atGasBoundary = .true.   !> conservative default: geo consulted until proven interior
    nsp = 1              !> nsp = nspecies(part%Iinj(1)) !> for multi-species gas
    iu  = nsp + 1
    ng  = iu + 8 ! u (3), T, mu, gamma, R, k and the material's gas fraction (igf); +1 if eddy viscosity (mut) included

    !> ARRAYS ALLOCATION
    addChildLocal = .false.
    childDone     = .false.
    if (present(noShed)) childDone = noShed
    maxShed = CHILD_RADIX
    if (shedCap > 0) maxShed = min(shedCap, CHILD_RADIX)
    allocate(gasState(ng))
    if     (ord2.and.mesh2D) then; allocate(gas(ng,4)); allocate(gasVert(3,4)); ngVert=4
    elseif (     ord2      ) then; allocate(gas(ng,8)); allocate(gasVert(3,8)); ngVert=8
    else;                          allocate(gas(ng,1)); allocate(gasVert(3,1)); ngVert=1
    endif
    !> Allocate with at-least-size-1 `nauxstate`/`neventvar` 
    allocate(stateLocal(max(1,nauxstate))); allocate(oldStLocal(max(1,nauxstate)))
    allocate(eventLocal(max(1,neventvar))); allocate(oldEvLocal(max(1,neventvar)))

    !> block mode: what another rank's stop hands this call (nothing at one rank)
    contIn = .false.; located = .false.; initialised = .false.; resumeTail = .false.
    if (present(cont)) then
      contIn = cont%valid; located = cont%located; initialised = cont%initialised
      cont%located = .false.; cont%initialised = .false.
    endif
    segment = 0
    !> PARCEL INITIALIZATION (an injected parcel; a born one, at any time, holds its birth state)
    if (part%time==0._R8 .and. .not. part%newborn) then
      !> block mode: a parcel handed at time 0 was located by the rank that handed it (counted there)
      if (.not. located) then
        part%Ncell = 0
        part%gone  = .false.
        part%wasin = .false.
        part%angle = 0._R8
        part%i     = part%iInj
        part%stateVar(1:3) = part%pInj
        if (.not. injCellHolds()) then
          if (all(part%iInj > 0)) then
            !$OMP ATOMIC
            nInjMoved = nInjMoved + 1
          endif
          call part%updateCell(geoblock)
        endif

        if (part%gone) then
          write(*,'(A,I0,A)')                                                         &
                  '[WARNING] Particle ',part%ID,' has been initialized out of domain!'
          call writeStartRecord()
          call emitParcel()
          return
        endif
        !> No cell holds the injection point: the parcel is not integrated (counted per sweep).
        if (any(part%i < 1)) then
          part%lost = .true.
          part%gone = .true.
          !$OMP ATOMIC
          nInjNoCell = nInjNoCell + 1
          call writeStartRecord()
          call emitParcel()
          return
        endif
      endif

      b = part%i(1)
      !> block mode: a database stream whose first cell is in another rank's block goes there as located here, before
      !  any gas is read (that rank goes on from this line); no row on this rank
      if (all(part%iInj==[0,0,0,0]) .and. .not. owns_block(b)) then
        part%handTo = b
        if (present(cont)) then
          hand0 = cont%handed; cont = integrateCont(); cont%handed = hand0
          cont%located = .true.
        endif
        call emitParcel()
        return
      endif
      !> The injection velocity first: the face rule places a parcel on a dual face by it (initializePart reads the
      !  injection cell's gas, not the dual cell's)
      if (all(part%iInj==[0,0,0,0])) then
        part%stateVar(4:6) = part%vInj   ! DB hand-off (pin_particles can't write stateVar pre-allocation)
      elseif (.not. initialised) then
        call part%initializePart(geoblock,gasblock,rhoTab,noRatio)
        if (noRatio) then
          !$OMP ATOMIC
          nInjNoRatio = nInjNoRatio + 1
        endif
      endif
      !> block mode: a pinned parcel set up here on its injection cell's gas (this rank owns iInj(1), the pass-1
      !  skip), whose first cell is in another rank's block, goes there before that cell's gas is read; no row here
      if (.not. owns_block(b)) then
        part%handTo = b
        if (present(cont)) then
          hand0 = cont%handed; cont = integrateCont(); cont%handed = hand0
          cont%located = .true.; cont%initialised = .true.
        endif
        call emitParcel()
        return
      endif
      if (ord2) then; call part%findDualCell(gasblock(b))
      else;                part%igas = part%i(2:4); endif
      call gasblock(b)%gasProperties(gas,part%igas,part%mID)   ! NOT hoistable: consumed just below
      !> A database stream's gas requests: the gas at its point (gas order 2: interpolated in the dual cell found, the
      !  same in any dual cell holding the point); a velocity taken from the gas places it again by the face rule
      if (all(part%iInj==[0,0,0,0])) then
        if (ord2) then
          call gasblock(b)%getVertices(part%igas, gasVert, mesh2D)
          call part%dbInjectionFallback(gas, iu, gasVert)
          if (any(part%stateVar(4:6) /= part%vInj)) call part%findDualCell(gasblock(b))
        else
          call part%dbInjectionFallback(gas, iu)
        endif
      endif
      if (ord2) then; part%igasOld = part%igas; part%xi0 = 0.5_R8
                      call setAtGasBoundary(); endif
      !> a solidifying parcel integrates T whatever its table
      if (part%varCp .and. .not. mod_isSolid) then; part%stateVar(7) = lookupTab(hTab,part%tp)
      else;                                         part%stateVar(7) = part%tp; endif
      !> the injection mass: the carried material at injection (model 8), a frozen fraction at rho-solid, else the injected diameter
      call part%injectionMass(rhoTab); part%m0 = part%m; part%npdot = part%mdot/part%m; part%npold = part%npdot
      part%n0 = part%npdot

      select case(part%model)
      case(2,5); part%stateVar(8) = part%m
      case(8); if (part%carry0 > 0._R8) then
                 !> the whole particle at the injected diameter: its own and its carried material
                 part%stateVar(8) = (1._R8 - part%carry0)*part%m
                 part%stateVar(9) = part%carry0*part%m
               else
                 part%stateVar(8) = part%m
                 part%stateVar(9) = 0._R8
               endif
               !> Gallier's law: the parcel's own stretch, on the law's path from its injected size
               if (part%carryLaw > 0) &
                 call carryLawPath(part%d, part%nBurn, part%carryYield, part%carry0, part%rho, part%rhoCar, part%cStretch, zEnd)
      case(3); part%stateVar(8) = part%npdot
      case(4); part%stateVar(8) = part%m
               part%stateVar(9) = part%npdot
      case(6,7); call solidPhaseAtInjection(part%tp, part%Tmelt, part%Tnuc, part%solidPhase, part%stateVar(8))
                 part%fSolid = part%stateVar(8)
                 if (part%model == 7) part%stateVar(9) = part%npdot
      end select
      if (eulerSwitch)    part%stateVar(part%nOde+1:part%neq) = 0._R8
      if (part%bodyAccum) part%stateVar(part%neq-1 :part%neq) = 0._R8
      !> The injection record: the parcel's state as it enters the domain.
      if (injOn) call rec_push(lInj, [part%stateVar(1:6), part%tp, part%d, part%m, part%mdot, part%npdot, &
                                      transfer(part%ID, 0._R8)], L_INJ)
    endif
    !> Gas order 2 follows the geometry cell only in a boundary dual cell, unless the parcel's material absorbs or a
    !  coupler removes from it: then at every step, so that each segment lies in one geometry cell, the one its held
    !  mass is booked in and its share read from. A newborn then starts in the geometry cell that holds it, its record's
    !  when none does (a residue carries its parent's last cell, which a parent that did not follow it left behind).
    geoTrack = ord2 .and. absColumns
    if (geoTrack) geoTrack = absorbs(part%mID) .or. removes(part%mID)
    geoSilent = .false.
    if (geoTrack .and. part%newborn) then
      if (.not. part%findParticle(geoblock)) then
        !> no cell holds its point: the record's cell stays
      endif
    endif
    !> Block index and cell-entry state for every entry (children enter with time /= 0).
    b = part%i(1)
    !> block mode: a newborn in another rank's block goes there as it is (that rank writes its first row)
    if (part%newborn .and. .not. owns_block(b)) then
      part%handTo = b
      if (present(cont)) then
        hand0 = cont%handed; cont = integrateCont(); cont%handed = hand0
      endif
      call emitParcel()
      return
    endif
    !> block mode: no parcel starts in a block whose gas another rank holds
    if (.not. owns_block(b)) then
      call region_fail('IGLOO: block mode: a parcel would start in a block of another rank')
      call emitParcel()
      return
    endif
    !> a continued parcel: the rest of handleGeoEvent's new-block branch, which the stopping rank left (gas order 2)
    if (contIn .and. ord2) then
      part%gasExitFace = 0
      call part%findDualCell(gasblock(b))
      part%igasOld = part%igas
    endif
    call refreshCellEntry()
    !> Gas order 2: gasState is the right-hand side's sample, and the solver's first solout call (the start point of
    !  the first segment) precedes every right-hand side: the breakup event of that call takes the gas at the entry state.
    if (ord2) then
      if (mesh2D) then; call sampleGas2D(gasVert, gas, part%stateVar(1:3), ng, gasState)
      else; xiEntry = part%xi0; call interp2ndOrder(gasVert, gas, part%stateVar(1:3), ng, xiEntry, gasState); endif
    endif
    !> Pack auxiliary variables once (constant throughout integration)
    call packAuxVars(part, nauxvar, auxLocal)
    !> The injection row, then a breakup child's first row (its birth state, before its first step), on the
    !  parcel's own aux and cell gas.
    rowsNew = trajOn .and. .not.dcellSet
    haveRow = .false.
    nWrap = 0
    if (part%time==0._R8 .and. .not. part%newborn .and. trajOn) call writeTrajRow()
    if (part%newborn) then
      if (trajOn) call writeTrajRow()
      part%newborn = .false.
    endif
    tL = part%time; xL = part%stateVar(1:3)

    !> TRAJECTORY INTEGRATION LOOP
    iter = 0; nCross=0; tprint = part%time + dtprint
    nStall = 0; posPrev = part%stateVar(1:3) - 1._R8
    nRefl = 0
    nReflTot = 0
    nReflW = 0; posReflW = part%stateVar(1:3)
    !> Scatter cloud: the marker rate npRef/dNscat, fixed at entry (a breakup child's is its parent's); the accumulator
    !  seeded with the golden-ratio phase of the parcel's own ID, a breakup child's with the hash of its ID.
    if (part%time==0._R8 .or. part%npRef < 0._R8) then
      part%npRef = part%npdot
      !> the material's floor, applied only below 1e-6 of it (a rate that close keeps its own bits)
      if (part%npRef < (1._R8 - 1.e-6_R8)*npFloor) part%npRef = npFloor
    endif
    if (part%shedChild) then
      wAcc = dNscat * childPhase(part%ID)
    else
      wAcc = dNscat * mod(real(part%ID,R8)*0.6180339887498949_R8, 1._R8)
    endif
    !> block mode: a continued parcel ran the entry above as any re-entry does (geoTrack, rowsNew are the same on every
    !  rank); the loop locals are the stopping rank's, those of the stopped iteration too, and the auxiliary array (one
    !  rank keeps the one packed at the parcel's first entry, the parcel's own fields move since). gasState: the
    !  rest of the iteration (adimCols at gas order 2) and the next segment's first solout read the last right-hand
    !  side's sample, not the entry's sample at the crossing.
    if (contIn) then
      haveRow = cont%haveRow; nWrap = cont%nWrap; tL = cont%tL; xL = cont%xL; tRow = cont%tRow; svRow = cont%svRow
      iter = cont%iter; nCross = cont%nCross; tprint = cont%tprint; nStall = cont%nStall; posPrev = cont%posPrev
      nRefl = cont%nRefl; nReflTot = cont%nReflTot; nReflW = cont%nReflW; posReflW = cont%posReflW
      wAcc = cont%wAcc; taup = cont%taup; gasState = cont%gasState(1:ng); auxLocal = cont%aux(1:nauxvar)
      crossedSeg = cont%crossedSeg; reflSeg = cont%reflSeg; geoSilent = cont%geoSilent; resBorn = cont%resBorn
      !> the accumulator in this sweep's quantum (another while the gas changes): the same fraction of it
      if (cont%dNscat > 0._R8 .and. cont%dNscat /= dNscat) wAcc = wAcc*(dNscat/cont%dNscat)
      segment = cont%segment + 1
      !> the rows from here on continue image nWrap, as at one rank (a 201 wrap before the hand-over)
      if (trajOn .and. nWrap > 0) call rec_break(lTraj, nWrap)
      !> the shed cap counts the earlier segments' sheds (part%nShed): a parent capped there sheds no more
      childDone = childDone .or. part%nShed >= maxShed
      cont%valid = .false.
      resumeTail = .true.
    endif
    do while ((part%time<tEnd.and.iter<maxIter) .or. resumeTail)
      !> block mode: a continued parcel's first pass skips to the rest of the stopped iteration (the head below is not
      !  re-indented)
      if (.not. resumeTail) then
      iter = iter+1
      call part%initializeCell(eulerSwitch)
      !> Zero until the finalize or a revert sets them; every exit that deposits sets them first.
      part%deltaL = 0._R8; part%Tstay = 0._R8
      if (eulerSwitch) then; part%intE = 0._R8; eulW1 = 0._R8; eulZ1 = 0._R8; eulV1 = 0._R8; endif
      if (sourceSwitch) call part%computeSource(massIn,Pin,Ein,hTab)
      !> A tracked material: the state its processed mass leaves at, over this residence, from zero at cell entry
      procOn = sourceSwitch .and. procColumns .and. any(part%model == [2, 4, 5, 8])
      if (procOn) procOn = trackProc(part%mID)
      procSum = 0._R8; procT = 0._R8
      carIn = 0._R8
      if (part%model == 8) carIn = part%npdot*part%stateVar(9)
      entryPos = part%stateVar(1:3)   ! cell-entry position (for the closed-form body-force work)
      i = part%i(2); j = part%i(3); k = part%i(4);
      if (ord2) then; deltat = ord2Deltat()
      else;           deltat = part%computeDeltat(vert); endif
      !> Drag relaxation time taup; a non-finite deltat falls back to tauFactor*taup.
      if (part%d > 0._R8 .and. any(gas(6,:) > toll)) taup   = part%rho * part%d**2 / (18._R8 * maxval(gas(6,:)))
      if (.not. ieee_is_finite(deltat)) deltat = tauFactor * taup

      tStart = part%time
      t2     = min(tStart + segSteps * deltat, tEnd)
      !> A parcel the drag brings to rest ends the segment one relaxation time past the rest speed
      tRest  = restTime()
      if (tRest < huge(tRest)) t2 = min(t2, tStart + tRest)
      t2Seg  = t2
      capEnd = .false.
      crossedSeg = .false.
      wrp = .false.
      doLoop = .true.
      consumed = .false.
      shedM = 0._R8; shedV = 0._R8
      mdotSeg = part%mdot
      innerIter = 0
      do while (doLoop)
        innerIter = innerIter + 1
        !> Hard cap on the segment loop.
        if (innerIter > maxInnerIter) then
          write(*,'(a,i0,a,i0,a)')                          &
            '[WARNING] Inner loop > ',maxInnerIter,' iter, part=',part%ID,' ==> marking gone'
          call revertToLastAccepted()
          !> The reverted state crossed nothing: the cut step's crossing flags go with it.
          IamOut = .false.; newGas = .false.; sectorOut = .false.
          exit
        endif
        t1     = part%time
        call ODEsystem()
      enddo
      !> A carrying parcel consumed (burnout, solver failure, non-finite state) with carried material on it: its
      !  residue is born.
      resBorn = .false.
      if (present(resid) .and. consumed .and. part%model == 8) resBorn = part%stateVar(9) > 0._R8

      if (sourceSwitch) then
        call part%computeSource(massOut,Pout,Eout,hTab)
        !> The deposit cell
        ic = i; jc = j; kc = k
        if (ord2) then; ic = part%igas(1); jc = part%igas(2); kc = part%igas(3); endif
        !> An absorbing material: the parcel takes in its share of the offer in its cell, at the segment's end. The
        !  flux leaving the cell stays the one before (the gas never sees the absorbed mass); dAbs books the jump.
        !> A material a coupler removes from: then the parcel loses its share of the removal, as whole droplets.
        dAbs = 0._R8; dHeld = 0._R8; dmAbs = 0._R8; dRem = 0._R8
        absOn = absColumns .and. .not. consumed
        remOn = absOn
        if (absOn) absOn = absorbs(part%mID)
        if (remOn) remOn = removes(part%mID)
        if (absOn .or. remOn) dHeld = part%npdot*part%m*part%Tstay
        if (absOn) call absorbShare()
        if (remOn) call removeShare()
        !> A droplet consumed inside the cell has zero outgoing flux.
        if (consumed) then
          massOut = 0._R8
          Pout    = 0._R8
          Eout    = 0._R8
        endif
        !> A KH shed hands the child's birth flux to the child, not to the gas.
        if (shedM > 0._R8) then
          hShed   = part%stateVar(7)
          if (.not.part%varCp) then; hShed = part%cp*hShed + part%hOff
          elseif (mod_isSolid) then; hShed = lookupTab(hTab, hShed); endif
          vShed   = norm2(shedV)
          massOut = massOut + shedM
          Pout    = Pout    + shedM*shedV
          Eout    = Eout    + shedM*(hShed + 0.5_R8*vShed*vShed)
        endif
        !> A burnout residue takes its birth flux, the carried material at its own heat capacity and datum, from the
        !  books.
        if (resBorn) then
          mRes    = part%npdot*part%stateVar(9)
          hRes    = part%cpCar*part%tp + part%hOffCar
          vRes    = norm2(part%stateVar(4:6))
          massOut = massOut + mRes
          Pout    = Pout    + mRes*part%stateVar(4:6)
          Eout    = Eout    + mRes*(hRes + 0.5_R8*vRes*vRes)
        endif
        !> Body-force source-reaction correction.
        if (srcBodyForce) then
          select case(part%model)
          case(2,5,8)    ! J,W at neq-1,neq;
            Pin = Pin + (part%npdot * part%stateVar(part%neq-1)) * bodyAccel
            Ein = Ein + (part%npdot * part%stateVar(part%neq))
          case(4)        ! euler-on: J at neq-2 (neq-1 is F(16)=npdot)
            jSlot = part%neq - 1; if (eulerSwitch) jSlot = part%neq - 2
            Pin = Pin + part%stateVar(jSlot) * bodyAccel
            Ein = Ein + part%stateVar(part%neq)
          case default   ! models 1,3: closed form, no accumulator
            Pin = Pin + (part%mdot * part%Tstay) * bodyAccel
            Ein = Ein + (part%mdot * dot_product(bodyAccel, part%stateVar(1:3) - entryPos))
          end select
        endif
        !> Wedge: rotate the momentum exchange into the meridian frame at the segment's mid azimuth.
        if (axisym) then
          pMid = 0.5_R8 * (entryPos + part%stateVar(1:3))
          Pin  = toMeridian(Pin,  pMid)
          Pout = toMeridian(Pout, pMid)
          if (absOn) dAbs(2:4) = toMeridian(dAbs(2:4), pMid)
          if (remOn) dRem(2:4) = toMeridian(dRem(2:4), pMid)
        endif
        call computeSrcField(part, srcblock(b), ic, jc, kc, massIn, massOut, Pin, Pout, Ein, Eout, dSrc)
        !> A carrying parcel: the carried material deposited on it over the segment, and the carried material a
        !  consumed parcel gives the gas (residue = off)
        dCar = 0._R8
        if (part%model == 8 .and. carryColumns) then
          dCar(1) = part%npdot*part%stateVar(9) - carIn
          if (consumed .and. .not. resBorn) dCar(2) = part%npdot*part%stateVar(9)
          do s = 1, 2
            call addRow(rowCarry(part%mID, s), dCar(s))
          enddo
        endif
        !> A tracked material: W = net + carried deposited, the mass the segment processed (consumed in the cell: all
        !  its own mass and, with residue = off, its whole carried material, which leaves it here), and W times the
        !  parcel's velocity and temperature weighted by the mass processed over the residence: the latched steps'
        !  sums, then the last piece (a consumed remnant goes at once) at its mean state
        dProc = 0._R8
        if (procOn) then
          dProc(1) = max(0._R8, massIn - massOut + dCar(1))
          procF = max(0._R8, part%oldState(8) - part%stateVar(8) + dmAbs)
          if (consumed) procF = procF + max(0._R8, part%stateVar(8))
          procSum(1)   = procSum(1)   + procF
          procSum(2:4) = procSum(2:4) + procF*0.5_R8*(part%oldState(4:6) + part%stateVar(4:6))
          procSum(5)   = procSum(5)   + procF*0.5_R8*(procT + part%tp)
          if (procSum(1) > 0._R8) then
            dProc(2:4) = dProc(1)*procSum(2:4)/procSum(1)
            dProc(5)   = dProc(1)*procSum(5)/procSum(1)
          else
            dProc(2:4) = dProc(1)*part%stateVar(4:6)
            dProc(5)   = dProc(1)*part%tp
          endif
          if (axisym) dProc(2:4) = toMeridian(dProc(2:4), pMid)
          if (dProc(1) > 0._R8) then
            do s = 1, 5
              call addRow(rowProc(part%mID, s), dProc(s))
            enddo
          endif
        endif
        !> An absorbing material, one removed from: what the parcel absorbed and lost, and the mass it held here (the
        !  next sweep's share), in its geometry cell
        if (absOn) then
          do s = 1, 5
            !$OMP ATOMIC UPDATE
            srcblock(b)%absorbed(s,part%mID,i,j,k) = srcblock(b)%absorbed(s,part%mID,i,j,k) + dAbs(s)
          enddo
        endif
        if (remOn) then
          do s = 1, 5
            !$OMP ATOMIC UPDATE
            srcblock(b)%removed(s,part%mID,i,j,k) = srcblock(b)%removed(s,part%mID,i,j,k) + dRem(s)
          enddo
        endif
        if (absOn .or. remOn) then
          !$OMP ATOMIC UPDATE
          srcblock(b)%held(part%mID,i,j,k) = srcblock(b)%held(part%mID,i,j,k) + dHeld
        endif
      endif

      !> Eulerian moments, deposited on the gas dual cell (ord2) or the geo cell.
      if (eulerSwitch) then
        if (ord2) then
          call computeEulField(part, eulblock(b), part%igas(1), part%igas(2), part%igas(3), dEul)
        else
          call computeEulField(part, eulblock(b), i, j, k, dEul)
        endif
      endif

      !> Chimera: the part of the segment's deposits made inside each block whose boundary cuts the deposit cell.
      if (present(cuts)) call depositCuts()

      !> Wedge sector exit: fold the azimuth back into the band after the deposits, before the cell logic.
      foldOnly = sectorOut .and. .not.(newGas .or. IamOut)
      if (sectorOut) then
        if (rowsNew) call trajRow(preRow, nPre, layPre)
        call axisymFold(part%stateVar, nSect=nSect)
        if (nSect > 0) then
          !$OMP ATOMIC
          nSectorFold = nSectorFold + 1
          if (rowsNew) call transportRows(.false.)
        else
          part%Ncell = part%Ncell + 1   ! no fold: counted as residency
        endif
        if (nSect > 1) then
          !$OMP ATOMIC
          nMultiFold = nMultiFold + 1
        endif
      endif

      reflSeg = .false.
      !> A geometry face met inside an interior dual cell is a stop only geoTrack makes: the geometry cell follows the
      !  parcel there, and the crossing count, the residency count and the rows do not see it -- they are those of a
      !  parcel that is not followed.
      geoSilent = ord2 .and. geoTrack .and. IamOut .and. .not.(newGas .or. atGasBoundary)
      if (ord2) then
        !> Gas crossing: advance igas on the dual mesh (gas-primary tracking).
        if (newGas) then
          call part%advanceGasCell(gasblock(b))
          call gasblock(b)%getVertices(part%igas,gasVert,mesh2D, gasHexNorms, gasHexCentroids, gasHexDegen, gasHexTol)
          if (.not.mesh2D) then
            !> 3D: vert numbering from getVertices
            part%xi0(1) = (part%stateVar(1) - gasVert(1,1)) / (gasVert(1,5) - gasVert(1,1) + toll)
            part%xi0(2) = (part%stateVar(2) - gasVert(2,1)) / (gasVert(2,4) - gasVert(2,1) + toll)
            part%xi0(3) = (part%stateVar(3) - gasVert(3,1)) / (gasVert(3,2) - gasVert(3,1) + toll)
            part%xi0 = max(0._R8, min(1._R8, part%xi0))
          endif
          call gasblock(b)%gasProperties(gas,part%igas,part%mID)
        endif
        !> Refresh boundary flag
        wasBoundary = atGasBoundary
        call setAtGasBoundary()
        if (atGasBoundary .and. .not.wasBoundary) then
          if (part%findParticle(geoblock)) then
            if (part%i(1) /= b) then
              !> the block changed: the gas stencil and state are re-sought in the new block
              !$OMP ATOMIC
              nStencilRefresh = nStencilRefresh + 1
              call handleGeoEvent()
            else
              call geoblock(b)%getVertices(part%i(2:4),vert, norms=geoHexNorms, centroids=geoHexCentroids, degen=geoHexDegen, &
                  tol=geoHexTol)
            endif
          else
            call relocate(); call handleGeoEvent()
          endif
        endif
        !> Geo domain exit / BC handling. A silent stop only moves the geometry cell: block, wall and periodic faces lie in
        !  the outermost dual cells, so it changes no block, wraps or reflects nothing, and the dual cell stays.
        if (geoSilent) then
          call relocate()
          call geoblock(b)%getVertices(part%i(2:4),vert, norms=geoHexNorms, centroids=geoHexCentroids, degen=geoHexDegen, &
              tol=geoHexTol)
        elseif (IamOut) then
          call relocate(); call handleGeoEvent()
        endif
        !> Residency count on the gas cell; a pure sector fold and a silent stop are neither a crossing nor residency.
        if (newGas .or. (IamOut .and. .not.geoSilent)) then; nCross = nCross + 1; part%Ncell = 0; crossedSeg = .true.
        elseif (.not.(foldOnly .or. capEnd .or. geoSilent)) then;  part%Ncell = part%Ncell + 1; endif
      else
        !> ord1: geo-driven.
        if (IamOut) then
          call relocate(); b = part%i(1)
          !> block mode: another rank's block: the parcel stops below, its gas there not read
          if (.not. part%gone) then
            part%handTo = 0
            if (.not. owns_block(b)) part%handTo = b
          endif
          call geoblock(b)%getVertices(part%i(2:4),vert, norms=geoHexNorms, centroids=geoHexCentroids, degen=geoHexDegen, &
              tol=geoHexTol)
        endif
        if (newGas) then
          part%igas = part%i(2:4)
          if (part%handTo == 0) call gasblock(b)%gasProperties(gas,part%igas,part%mID)
        endif
        !> A periodic (201) wrap is one crossing, although the transport leaves the partner cell as both cell and old cell
        if (IamOut .and. wrp) then; nCross = nCross + 1; part%Ncell = 0; nRefl = 0; crossedSeg = .true.
        elseif (all(part%i==part%iold)) then; if (.not.(foldOnly .or. capEnd)) part%Ncell = part%Ncell+1
          if (IamOut .and. .not.part%gone) nRefl = nRefl + 1   ! a reflection is not residency
        elseif (IamOut) then;   nCross = nCross + 1;   part%Ncell = 0; nRefl = 0; crossedSeg = .true.; endif
      endif

      !> block mode: the parcel entered another rank's block: this rank's rows are its segment (no exit row); that rank
      !  restores the loop locals and runs the rest of this iteration with the block's gas
      if (part%handTo > 0 .and. .not.part%gone) then
        call saveCont()
        call emitParcel()
        return
      endif
      endif
      resumeTail = .false.

      !> Wedge safety net: fold a segment that ended past a k-plane together with an x-y crossing.
      if (axisym) then
        if (rowsNew) call trajRow(preRow, nPre, layPre)
        call axisymFold(part%stateVar, nSect=nSect)
        if (nSect > 0) then
          !$OMP ATOMIC
          nSectorFold = nSectorFold + 1
          if (rowsNew) call transportRows(.false.)
        endif
        if (nSect > 1) then
          !$OMP ATOMIC
          nMultiFold = nMultiFold + 1
        endif
      endif

      if (part%Ncell-nRefl>nMaxCell) then
        write(*,'(A,I0,A,4(1X,I0),A)') '       ==> Particle ',part%ID,' stuck in cell:',part%iold
        part%gone=.true.
      endif

      !> A bounce that makes no progress: nMaxStall reflections within nMaxStall*stallStep.
      if (reflSeg .and. .not.part%gone) then
        nReflTot = nReflTot + 1
        if (nReflTot > nMaxRefl) then
          write(*,'(A,I0,A,I0,A)') '       ==> Particle ',part%ID,' more than ',nMaxRefl,' reflections ==> marking gone'
          part%gone = .true.
        endif
      endif
      if (reflSeg .and. .not.part%gone) then
        nReflW = nReflW + 1
        if (nReflW == nMaxStall) then
          if (norm2(part%stateVar(1:3) - posReflW) < nMaxStall*stallStep) then
            write(*,'(A,I0,A,4(1X,I0),A)') '       ==> Particle ',part%ID,' stuck in cell:',part%iold
            part%gone = .true.
          endif
          nReflW = 0; posReflW = part%stateVar(1:3)
        endif
      endif

      !> Zero-progress guard on displacement.
      if (norm2(part%stateVar(1:3)-posPrev) > eps) then; nStall = 0
      else;                                              nStall = nStall + 1; endif
      posPrev = part%stateVar(1:3)
      if (nStall > nMaxStall) then
        write(*,'(A,I0,A)') '       ==> Particle ',part%ID,' no net progress ==> marking gone'
        part%gone = .true.
      endif

      !> MPI: end every parcel in flight after a failure, before the row decision writes its last row
      if (region_failed()) part%gone = .true.
      !> Rows: the parcel rule (print-ds, else print-dtime, from the last row; a last row at a stop) or print-dcell's cadence:
      !  a row at a segment end that crossed a cell (a capped segment ends inside one), every print-dcell-th crossing
      if (.not.dcellSet) then
        if (rowsNew) then
          if (part%gone .or. part%time>=tEnd) then
            call writeLastRow()
          elseif (geoSilent) then
            !> no row at a silent stop
          elseif (dsprint>0._R8) then
            if (norm2(part%stateVar(1:3) - xL) >= dsprint) call writeRuleRow()
          elseif (dtprint>0._R8) then
            if (part%time - tL >= dtprint) call writeRuleRow()
          endif
        endif
      elseif (geoSilent .and. .not.(part%gone .or. part%time>=tEnd)) then
        !> no row at a silent stop
      elseif ((dtprint>0._R8.and.part%time>=tprint).or.(mod(nCross,iprint)==0.and.crossedSeg) &
          .or.part%time>=tEnd) then
        if (trajOn) call writeTrajRow()
        tprint = tprint + dtprint
      !> A parcel that left through a boundary face ends its trajectory at the exit, whatever the cadence.
      elseif (trajOn .and. part%gone .and. part%exitCode /= 0) then
        call writeTrajRow()
      endif
      !> time-end reached inside the domain: the parcel's state at the stop.
      if (snapOn .and. part%time>=tEnd .and. .not.part%gone) then
        call snapRow()
      endif
      if (part%gone) then
        !> A parcel that left through a wall cell: its impact joins the cell's wall sums.
        if (present(wallblock) .and. part%exitCode /= 0) call depositErosion()
        !> The residue's record: the state its parent's exit record prints.
        if (resBorn) then
          resRec%pos    = part%stateVar(1:3)
          resRec%vel    = part%stateVar(4:6)
          resRec%temp   = part%tp
          resRec%time   = part%time
          resRec%ipos   = part%i
          resRec%igas   = part%igas
          resRec%mass   = part%stateVar(9)
          resRec%npdot  = part%npdot
          resRec%parent = part%ID
          call resid%push(resRec)
        endif
        call writeExitRow()
        part%time = 0._R8
        !> block mode: a parcel that entered another rank's block and left the domain in one iteration ends here
        part%handTo = 0
        call emitParcel()
        return
      endif

    enddo

    !> Outer-loop maxIter exit: flag the particle gone and write its exit record.
    if (iter >= maxIter .and. .not. part%gone) then
      write(*,'(A,I0,A,I0,A)') '       ==> Particle ',part%ID,' hit outer maxIter (',maxIter,'); flagging gone'
      part%gone = .true.
      if (rowsNew) call writeLastRow()
      call writeExitRow()
      part%time = 0._R8
    endif
    !> Time end reached inside the domain: the record of where integration stopped.
    if (.not. part%gone .and. part%time >= tEnd) then
      if (rowsNew) call writeLastRow()
      call writeExitRow()
    endif
    !> Every exit path writes the parcel's rows.
    call emitParcel()

  contains

    !> One trajectory row of the parcel's current state.
    subroutine writeTrajRow()
      real(R8) :: row(20)
      integer  :: n, lay
      call trajRow(row, n, lay)
      call pushTraj(row(1:n), lay)
    end subroutine writeTrajRow


    !> The columns every trajectory, snapshot and scatter row starts with: X Y Z, U V W (mech), T (thermo), d_p, m_p, ID.
    subroutine rowCols(pos, vel, tp, d, m, row, n)
      real(R8), intent(in)  :: pos(3), vel(3), tp, d, m
      real(R8), intent(out) :: row(:)
      integer,  intent(out) :: n
      row(1:3) = pos; n = 3
      if (rowMech) then; row(4:6) = vel; n = 6; endif
      if (rowThermo) then; n = n + 1; row(n) = tp; endif
      row(n+1) = d; row(n+2) = m; row(n+3) = transfer(part%ID, 0._R8); n = n + 3
    end subroutine rowCols


    !> The adim columns, appended: St = rho_p d^2 |u_g|/(18 mu_g L), Re_p and Ma_p on the slip, Nu of the heat law
    !  (thermo), We = rho_g slip^2 d/sigma and Oh = mu_p/sqrt(rho_p sigma d) (a material that breaks up), on the gas
    !  of the parcel's last sample.
    subroutine adimCols(pos, vel, tp, d, rho, row, n)
      use IGLOO_Lib_Properties, only: tableValue, Tmin, Tmax
      use Lib_Equations,        only: interphase
      real(R8), intent(in)    :: pos(3), vel(3), tp, d, rho
      real(R8), intent(inout) :: row(:)
      integer,  intent(inout) :: n
      real(R8) :: vd(3), slip, Re, fd(3), q, nu, len, sig, mul, ug(3), g(ng)
      if (.not. rowAdim) return
      !> gas order 1: the cell's state (the sample is not set before the first step)
      if (ord2) then; g = gasState; else; g = gas(:,1); endif
      ug   = meridianToAzimuth(g(2:4), pos)
      vd   = ug - vel
      slip = norm2(vd)
      Re   = g(1)*slip*d/g(6)
      call interphase(g, ng, vd, slip, tp, d, Re, 1._R8, fd, q, nu)
      len = stokesLen
      if (.not. len > 0._R8) len = geoblock(part%i(1))%dlmin(part%i(2), part%i(3), part%i(4))
      row(n+1) = rho*d*d*norm2(ug)/(18._R8*g(6)*len)
      row(n+2) = Re
      row(n+3) = slip/sqrt(g(7)*g(8)*g(5))
      n = n + 3
      if (rowThermo) then; n = n + 1; row(n) = nu; endif
      if (adimBrk) then
        sig = 0._R8; mul = 0._R8
        if (mod_brkSelect > 0) then
          if (mod_propFlags(3)) then; sig = tableValue(sigTab, Tmin, Tmax, tp); else; sig = auxLocal(ind_sig); endif
          if (mod_propFlags(4)) then; mul = tableValue(mupTab, Tmin, Tmax, tp); else; mul = auxLocal(ind_mup); endif
        endif
        row(n+1:n+2) = 0._R8
        if (sig > 0._R8) then
          row(n+1) = g(1)*slip*slip*d/sig
          row(n+2) = mul/sqrt(rho*sig*d)
        endif
        n = n + 2
      endif
    end subroutine adimCols


    !> The trajectory row of the parcel's current state, n values in layout lay; out-time appends the parcel time,
    !  a solidifying material the frozen fraction, a P2T material the surface temperature (thermo), then adim.
    subroutine trajRow(row, n, lay)
      real(R8), intent(out) :: row(20)
      integer,  intent(out) :: n, lay
      call rowCols(part%stateVar(1:3), part%stateVar(4:6), part%tp, part%d, part%m, row, n)
      lay = L_ROW
      if (part%liqSelect == 1 .and. rowThermo) then
        if (timeOn) then
          row(n+1) = part%time; row(n+2) = surfaceTemp(); n = n + 2; lay = L_ROW_TS
        else
          row(n+1) = surfaceTemp(); n = n + 1; lay = L_ROW_S
        endif
      elseif (timeOn .and. frozenOn) then
        row(n+1) = part%time; row(n+2) = part%fSolid; n = n + 2; lay = L_ROW_TF
      elseif (timeOn) then
        row(n+1) = part%time; n = n + 1; lay = L_ROW_T
      elseif (frozenOn) then
        row(n+1) = part%fSolid; n = n + 1; lay = L_ROW_F
      endif
      call adimCols(part%stateVar(1:3), part%stateVar(4:6), part%tp, part%d, part%rho, row, n)
      svPre = part%stateVar(1:6)
    end subroutine trajRow


    !> The snapshot row: the parcel's state at time-end, with its time.
    subroutine snapRow()
      real(R8) :: row(20)
      integer  :: n, lay
      call rowCols(part%stateVar(1:3), part%stateVar(4:6), part%tp, part%d, part%m, row, n)
      n = n + 1; row(n) = part%time; lay = L_ROW_T
      if (frozenOn) then; n = n + 1; row(n) = part%fSolid; lay = L_ROW_TF; endif
      call adimCols(part%stateVar(1:3), part%stateVar(4:6), part%tp, part%d, part%rho, row, n)
      call rec_push(lSnap, row(1:n), lay)
    end subroutine snapRow


    !> Push one trajectory row, of the state svPre; the parcel rule's last row compares the parcel's state with it.
    subroutine pushTraj(row, lay)
      real(R8), intent(in) :: row(:)
      integer,  intent(in) :: lay
      call rec_push(lTraj, row, lay)
      svRow = svPre; tRow = part%time; haveRow = .true.
    end subroutine pushTraj


    !> The parcel rule's row at a reached limit: it becomes the reference of the next one.
    subroutine writeRuleRow()
      call writeTrajRow()
      tL = part%time; xL = part%stateVar(1:3)
    end subroutine writeRuleRow


    !> The parcel rule's last row at a stop, unless the row just pushed holds this state.
    subroutine writeLastRow()
      if (haveRow) then
        if (tRow == part%time .and. all(svRow == part%stateVar(1:6))) return
      endif
      call writeTrajRow()
    end subroutine writeLastRow


    !> A wrap or fold under the parcel rule: preRow (taken before it), then the re-entry row, the next row's reference;
    !  a wrap's re-entry row starts the next image.
    subroutine transportRows(wrap)
      logical, intent(in) :: wrap
      call pushTraj(preRow(1:nPre), layPre)
      if (wrap) call rec_break(lTraj, nWrap)
      preRow(1:3) = part%stateVar(1:3)
      if (rowMech) preRow(4:6) = part%stateVar(4:6)
      svPre = part%stateVar(1:6)
      call pushTraj(preRow(1:nPre), layPre)
      tL = part%time; xL = part%stateVar(1:3)
    end subroutine transportRows


    !> updateCell from the outer loop; a 201 wrap starts the next trajectory image (in every mode) and writes its two rows
    !  under the parcel rule (the first: the segment end).
    subroutine relocate()
      if (rowsNew) call trajRow(preRow, nPre, layPre)
      call part%updateCell(geoblock, reflected=refl, wrapped=wrp)
      reflSeg = reflSeg .or. refl
      if (wrp) then
        nWrap = nWrap + 1
        if (rowsNew) then
          call transportRows(.true.)
        elseif (trajOn) then
          call rec_break(lTraj, nWrap)
        endif
      endif
    end subroutine relocate


    !> The surface temperature of a P2T parcel at its current state: its right-hand side on copies of the aux and gas
    !  states (the right-hand side writes both).
    function surfaceTemp() result(tsurf)
      real(R8) :: tsurf
      real(R8) :: Fs(part%neq), stS(max(1,nauxstate)), gasS(ng)
      call packAuxState(part, nauxstate, stS)
      gasS = gas(:,1)
      select case (part%model)
      case (2)
        call rhsEvaporation(neq, part%time, part%stateVar, Fs, auxLocal,nauxvar, stS,nauxstate, &
                            hTab,rhoTab,psatTab,LvTab,cpvTab, gas,gasVert,gasS, ng,ngVert, mupTabM=mupTab, TsOut=tsurf, &
                            kLiqTabM=klTab, epsTabM=epsTab, lkFail=part%lkFail)
      case (4)
        call rhsEvapBreakup(neq, part%time, part%stateVar, Fs, auxLocal,nauxvar, stS,nauxstate, &
                            hTab,rhoTab,mupTab,sigTab,psatTab,LvTab,cpvTab, gas,gasVert,gasS, ng,ngVert, TsOut=tsurf, &
                            kLiqTabM=klTab, epsTabM=epsTab, lkFail=part%lkFail)
      case default
        tsurf = part%tp
      end select
    end function surfaceTemp


    !> One exit record, written before the time reset; out-time appends the parcel time.
    subroutine writeExitRow(started)
      logical, intent(in), optional :: started   !> .false.: the parcel was never integrated
      real(R8) :: mdotOut
      !> Model 4: the stream's mass flow at exit; the other models: the injected or birth flow.
      mdotOut = part%mdot
      if (part%model == 4) mdotOut = part%npdot*part%m
      if (present(started)) then; if (.not.started) mdotOut = part%mdot; endif
      if (timeOn .and. frozenOn) then
        call rec_push(lExit, [part%stateVar(1:3), part%tp, norm2(part%stateVar(4:6)), part%angle, mdotOut, part%Af, &
                         transfer(part%ID, 0._R8), part%time, real(part%exitCode, R8), part%d, part%fSolid], L_EXIT_TF)
      elseif (timeOn) then
        call rec_push(lExit, [part%stateVar(1:3), part%tp, norm2(part%stateVar(4:6)), part%angle, mdotOut, part%Af, &
                         transfer(part%ID, 0._R8), part%time, real(part%exitCode, R8), part%d], L_EXIT_T)
      elseif (frozenOn) then
        call rec_push(lExit, [part%stateVar(1:3), part%tp, norm2(part%stateVar(4:6)), part%angle, mdotOut, part%Af, &
                         transfer(part%ID, 0._R8), real(part%exitCode, R8), part%d, part%fSolid], L_EXIT_F)
      else
        call rec_push(lExit, [part%stateVar(1:3), part%tp, norm2(part%stateVar(4:6)), part%angle, mdotOut, part%Af, &
                         transfer(part%ID, 0._R8), real(part%exitCode, R8), part%d], L_EXIT)
      endif
    end subroutine writeExitRow


    !> The record of a parcel never integrated: its injection point, at rest, at t = 0, code 0.
    subroutine writeStartRecord()
      part%stateVar(1:3) = part%pInj
      part%stateVar(4:6) = 0._R8
      part%angle = 0._R8; part%Af = 0._R8; part%exitCode = 0; part%exitCell = 0
      !> A boundary-face stream derives its temperature and flow at injection, which did not take place.
      if (.not. all(part%iInj == [0,0,0,0])) then; part%tp = 0._R8; part%mdot = 0._R8; endif
      call writeExitRow(started=.false.)
    end subroutine writeStartRecord


    !> One planes record per plane the step (ta,ya)-(tb,yb) crosses: forward x_a < X <= x_b, backward x_a >= X > x_b.
    subroutine emitPlanes(ta, ya, tb, yb)
      use IGLOO_variables, only: oneThird
      real(R8), intent(in) :: ta, tb, ya(:), yb(:)
      real(R8) :: s, pos(2), vel(3), z7, tp, rho, m, d, np, mdotR, f, tc, mAlP, mOxP
      integer  :: kp, idir
      do kp = 1, size(planeX)
        if (ya(1) < planeX(kp) .and. planeX(kp) <= yb(1)) then
          idir = 1
        elseif (ya(1) >= planeX(kp) .and. planeX(kp) > yb(1)) then
          idir = -1
        else
          cycle
        endif
        s   = (planeX(kp) - ya(1))/(yb(1) - ya(1))
        pos = ya(2:3) + s*(yb(2:3) - ya(2:3))
        vel = ya(4:6) + s*(yb(4:6) - ya(4:6))
        z7  = ya(7) + s*(yb(7) - ya(7))
        tc  = ta + s*(tb - ta)
        if (mod_propFlags(1) .and. .not. mod_isSolid) then; tp = comp_TfromTab(hTab, z7); else; tp = z7; endif
        if (mod_propFlags(2)) then; rho = tableValue(rhoTab, Tmin, Tmax, tp); else; rho = auxLocal(ind_rho); endif
        !> The stream's number rate, droplet mass and mass flow at the crossing.
        select case(mod_model)
        case(3)
          np = ya(8) + s*(yb(8) - ya(8)); m = mdotSeg/np; mdotR = mdotSeg
        case(7)
          np = ya(9) + s*(yb(9) - ya(9)); m = mdotSeg/np; mdotR = mdotSeg
        case(2,5)
          np = part%npdot; m = ya(8) + s*(yb(8) - ya(8)); mdotR = np*m
        case(8)
          np = part%npdot; mAlP = ya(8) + s*(yb(8) - ya(8)); mOxP = ya(9) + s*(yb(9) - ya(9))
          m = mAlP + mOxP; mdotR = np*m
        case(4)
          np = ya(9) + s*(yb(9) - ya(9)); m = ya(8) + s*(yb(8) - ya(8)); mdotR = np*m
        case default
          np = part%npdot; m = auxLocal(ind_m); mdotR = part%mdot
        end select
        f = 0._R8
        if (mod_isSolid) f = ya(8) + s*(yb(8) - ya(8))
        if (mod_model == 8) then
          d = (sixOverPi*(mAlP/rho + mOxP/auxLocal(ind_mb+imRhoC-1)))**oneThird
        elseif (ind_d > 0 .and. mod_model /= 3 .and. mod_model /= 7 .and. ind_rs == 0) then
          d = auxLocal(ind_d)
        else
          d = (sixOverPi*m/rho)**oneThird
        endif
        if (ind_rs > 0) d = solidDiameter(m, f, rho, auxLocal(ind_rs))
        call rec_push(lPlane, [real(kp, R8), planeX(kp), pos, vel, tp, d, m, mdotR, np, f, transfer(part%ID, 0._R8), &
                          transfer(part%parentID, 0._R8), tc, real(idir, R8)], L_PLANE)
      enddo
    end subroutine emitPlanes


    !> The scatter markers of the step (ta,ya)-(tb,yb): one at each multiple of dNscat the accumulator crosses on it,
    !  at its fraction s of the step: the position on the cubic Hermite interpolant of the end positions and
    !  velocities, the rest linear; each weighs the droplets np/r it stands for.
    subroutine emitScatter(ta, ya, tb, yb)
      use IGLOO_variables, only: oneThird
      real(R8), intent(in) :: ta, tb, ya(:), yb(:)
      real(R8) :: s, h, lev, pos(3), vel(3), z7, tp, rho, m, d, np, f, mAlS, mOxS, srow(20)
      integer  :: k, ns
      if (.not. (wAcc > wAccOld .and. wAcc < huge(wAcc))) return
      !> a full list takes no more rows (the run stops after the loop): no markers to place
      if (lScat%full) then
        wAcc = 0._R8
        return
      endif
      h = tb - ta
      k = 0
      lev = dNscat
      do while (wAcc >= lev)
        k = k + 1
        s   = (lev - wAccOld)/(wAcc - wAccOld)
        pos = (2._R8*s**3 - 3._R8*s**2 + 1._R8)*ya(1:3) + (s**3 - 2._R8*s**2 + s)*h*ya(4:6) &
            + (3._R8*s**2 - 2._R8*s**3)*yb(1:3) + (s**3 - s**2)*h*yb(4:6)
        vel = ya(4:6) + s*(yb(4:6) - ya(4:6))
        z7  = ya(7) + s*(yb(7) - ya(7))
        if (mod_propFlags(1) .and. .not. mod_isSolid) then; tp = comp_TfromTab(hTab, z7); else; tp = z7; endif
        if (mod_propFlags(2)) then; rho = tableValue(rhoTab, Tmin, Tmax, tp); else; rho = auxLocal(ind_rho); endif
        select case(mod_model)
        case(3)
          np = ya(8) + s*(yb(8) - ya(8)); m = auxLocal(ind_m)/np
        case(7)
          np = ya(9) + s*(yb(9) - ya(9)); m = auxLocal(ind_m)/np
        case(2,5)
          np = part%npdot; m = ya(8) + s*(yb(8) - ya(8))
        case(4)
          np = ya(9) + s*(yb(9) - ya(9)); m = ya(8) + s*(yb(8) - ya(8))
        case(8)
          np = part%npdot; mAlS = ya(8) + s*(yb(8) - ya(8)); mOxS = ya(9) + s*(yb(9) - ya(9)); m = mAlS + mOxS
        case default
          np = part%npdot; m = auxLocal(ind_m)
        end select
        f = 0._R8
        if (mod_isSolid) f = ya(8) + s*(yb(8) - ya(8))
        if (ind_d > 0 .and. mod_model /= 3 .and. mod_model /= 7) then; d = auxLocal(ind_d)
        else; d = (sixOverPi*m/rho)**oneThird; endif
        if (ind_rs > 0) d = solidDiameter(m, f, rho, auxLocal(ind_rs))
        if (mod_model == 8) d = (sixOverPi*(mAlS/rho + mOxS/auxLocal(ind_mb+imRhoC-1)))**oneThird
        call rowCols(pos, vel, tp, d, m, srow, ns)
        if (frozenOn) then; ns = ns + 1; srow(ns) = f; endif
        call adimCols(pos, vel, tp, d, rho, srow, ns)
        ns = ns + 1; srow(ns) = dNscat*(np/part%npRef)
        call rec_push(lScat, srow(1:ns), merge(L_SCAT_F, L_SCAT, frozenOn))
        lev = real(k + 1, R8)*dNscat
      enddo
      wAcc = wAcc - real(k, R8)*dNscat
    end subroutine emitScatter


    !> The parcel's rows, one block per particle file.
    !> Block mode: the loop locals of a parcel stopped at a rank face, for the rank that continues it.
    subroutine saveCont()
      if (.not. present(cont)) then
        call region_fail('IGLOO: block mode: a parcel stopped at a rank face in a call without a continuation')
        return
      endif
      if (ng > size(cont%gasState) .or. nauxvar > size(cont%aux)) then
        call region_fail('IGLOO: block mode: the gas sample or the auxiliary array is longer than a continuation holds')
        return
      endif
      cont%valid = .true.; cont%located = .false.; cont%segment = segment
      cont%haveRow = haveRow; cont%nWrap = nWrap; cont%tL = tL; cont%xL = xL; cont%tRow = tRow; cont%svRow = svRow
      cont%iter = iter; cont%nCross = nCross; cont%tprint = tprint; cont%nStall = nStall; cont%posPrev = posPrev
      cont%nRefl = nRefl; cont%nReflTot = nReflTot; cont%nReflW = nReflW; cont%posReflW = posReflW
      cont%wAcc = wAcc; cont%dNscat = dNscat; cont%taup = taup; cont%gasState = 0._R8; cont%gasState(1:ng) = gasState
      cont%aux = 0._R8; cont%aux(1:nauxvar) = auxLocal
      cont%crossedSeg = crossedSeg; cont%reflSeg = reflSeg; cont%geoSilent = geoSilent; cont%resBorn = resBorn
    end subroutine saveCont

    subroutine emitParcel()
      !> block mode: every stream's block of this slot carries the segment (the merge sorts by group, ID, segment); a
      !  trajectory zone is titled with it when the parcel has more than one (a no-op otherwise)
      call rec_slot_segment(slot, segment, segment > 0 .or. (part%handTo > 0 .and. .not.part%gone))
      if (trajOn) call rec_emit_traj(lTraj, slot, part%ID, part%parentID)
      call rec_emit(lExit, STR_EXIT, slot, part%ID)
      if (planeOn) call rec_emit(lPlane, STR_PLANE, slot, part%ID)
      if (snapOn) call rec_emit(lSnap, STR_SNAP, slot, part%ID)
      if (scatOn) call rec_emit(lScat, STR_SCAT, slot, part%ID)
      if (injOn) call rec_emit(lInj, STR_INJ, slot, part%ID)
    end subroutine emitParcel


    !> The mass [kg] at which a consuming parcel is handed whole to the gas: that of a drop of diameter d-burnout
    !  when its material gives one, else min(epsBurn m0, mBurnAbs)
    pure function burnoutMass() result(mb)
      real(R8) :: mb
      mb = min(epsBurn*part%m0, mBurnAbs)
      if (part%dBurn > 0._R8) mb = pi/6._R8*part%rho*part%dBurn**3
    end function burnoutMass


    !> Back to the last accepted step, marked gone; a consuming parcel hands its remnant to the gas.
    subroutine revertToLastAccepted()
      doLoop    = .false.
      part%gone = .true.
      if (mod_model==2 .or. mod_model==4 .or. mod_model==5 .or. mod_model==8) consumed = .true.
      part%stateVar = oldLocal
      part%time     = timeLocal
      part%oldState = oldLocal
      part%timeOld  = timeLocal
      call part%updatePart(rhoTab,hTab,eulerSwitch)
      part%Tstay = timeLocal - tStart
      if (eulerSwitch) call eulerEnd(oldLocal, eulW1, eulZ1, eulV1)
    end subroutine revertToLastAccepted

    !> Integrate one trajectory segment: run the ODE solver on [t1,t2] under solout interrupts,
    !  then finalize the segment (event/aux state, euler moments) or refine deltat and retry.
    subroutine ODEsystem()
      implicit none
      real(R8) :: dtNew, dtSafe
      integer  :: phaseEv, iNp

      deltat = safety*deltat
      newGas = .false.; IamOut = .false.; exitLoop = .false.; eventFlag = .false.; startedOut = .false.
      burnedOut = .false.; sectorOut = .false.
      kickPend = .false.; kickDV = 0._R8
      solidEv = .false.; sEv = 0._R8; whichEv = 0
      eventType = part%brkupEvent
      addChildLocal = .false.; childState = 0._R8
      !> childDone is reset at integrate entry only, never per segment.
      !> Models 6, 7: a threshold the segment-start state has strictly passed is applied here.
      if (mod_isSolid) call solidCatchUp()
      y = part%oldState
      if (eulerSwitch .and. innerIter == 1) call eulerEnd(y, eulW0, eulZ0, eulV0)
      timeLocal = part%time
      oldLocal  = y
      wAccOld   = wAcc
      if (allocated(stateLocal)) then
        call packAuxState(part, nauxstate, stateLocal)
        !> Segment-start snapshot of the aux state.
        oldStLocal = stateLocal
      endif
      if (allocated(eventLocal)) then
        call packEventVar(part, neventvar, eventLocal)
        !> Segment-start snapshot of the event state.
        oldEvLocal = eventLocal
      endif
      if (.not.ord2) gasState = gas(:,1)
      err = 0
      select case(part%model)
      case(1); nDL = 8;  call Run_ODESolver(neq, t1, t2, y, rhs1, no_jacobian, 0, err, deltat, solout)
      case(2); nDL = 9;  call Run_ODESolver(neq, t1, t2, y, rhs2, no_jacobian, 0, err, deltat, solout)
      case(3); nDL = 9;  call Run_ODESolver(neq, t1, t2, y, rhs3, no_jacobian, 0, err, deltat, solout)
      case(4); nDL = 10; call Run_ODESolver(neq, t1, t2, y, rhs4, no_jacobian, 0, err, deltat, solout)
      case(5); nDL = 9;  call Run_ODESolver(neq, t1, t2, y, rhs5, no_jacobian, 0, err, deltat, solout)
      case(6); nDL = 9;  call Run_ODESolver(neq, t1, t2, y, rhs6, no_jacobian, 0, err, deltat, solout)
      case(7); nDL = 10; call Run_ODESolver(neq, t1, t2, y, rhs6, no_jacobian, 0, err, deltat, solout)
      case(8); nDL = 10; call Run_ODESolver(neq, t1, t2, y, rhs8, no_jacobian, 0, err, deltat, solout)
      end select
      !> [IGLOO-Numerics] fail-after: model 8 fails once its last accepted time reaches it.
      if (failAfter > 0._R8 .and. mod_model == 8 .and. err >= 0 .and. timeLocal >= failAfter) err = -1
      if (err < 0) then
        write(*,'(a,i0,a,i0,a,es12.4,a)')                                   &
          '[IGLOO] Run_ODESolver err=',err,' part=',part%ID,                   &
          ' time=',part%time,' => marking gone'
        call revertToLastAccepted()
        return
      endif
      !> Burnout: the droplet was consumed on a still-good state; falls through to the normal finalize.
      if (burnedOut) then
        !> The step that crosses the threshold can end below zero: the burnout state holds no negative mass.
        y(8) = max(y(8), 0._R8)
        part%gone = .true.
        consumed  = .true.     !> remnant transfers to the gas; see the source block
      endif

      !> Non-finite state: revert to the last good accepted step and mark the particle gone.
      if (any(y/=y)) then
        write(*,'(A,I0,A)') '[WARNING] Particle ',part%ID,                                &
                            ' non-finite state ==> reverting to last good step, marking gone'
        !> Report the remaining mass fraction for mass-evolving models.
        if (mod_model==2 .or. mod_model==4 .or. mod_model==5 .or. mod_model==8)           &
          write(*,'(A,ES10.3,A,ES10.3,A)') '          last good m/m0 =',                   &
                oldLocal(8)/part%m0, '  (burnout fires at m =', burnoutMass(), ' kg)'
        call revertToLastAccepted()
        return
      endif
      part%stateVar = y
      part%time     = timeLocal
      part%oldState = oldLocal
      part%timeOld  = timeLocal
      !> Apply the ETAB velocity kick to both the segment result and the resume state.
      if (kickPend) then
        part%stateVar(4:6) = part%stateVar(4:6) + kickDV
        part%oldState(4:6) = part%oldState(4:6) + kickDV
      endif
      !> Segment consumed with no interrupt: finalize, never re-invoke on the null interval.
      if (.not.(IamOut .or. newGas .or. eventFlag .or. sectorOut)) exitLoop = .true.
      capEnd = exitLoop .and. t2 < t2Seg
      !> Sliver-escape hop: finalize at the moved position without refinement.
      if (startedOut) exitLoop = .true.
      if (exitLoop) then
        doLoop = .false.
        !> Solidification event alone on the step: interpolate to the crossing, then jump by absolute assignment.
        if (solidEv .and. .not.(IamOut .or. newGas .or. sectorOut)) then
          y  = oldLocal + sEv*(y - oldLocal)
          t1 = timeLocal + sEv*(t1 - timeLocal)
          wAcc = wAccOld + sEv*(wAcc - wAccOld)
        endif
        !> The segment's end for a deposit without a path: before the phase jump and the breakup event.
        if (eulerSwitch) call eulerEnd(y, eulW1, eulZ1, eulV1)
        !> Planes and scatter markers the finalized step crosses, before the phase jump and the breakup event.
        if (planeOn) call emitPlanes(timeLocal, oldLocal, t1, y)
        if (scatOn .and. dNscat>0._R8) call emitScatter(timeLocal, oldLocal, t1, y)
        if (solidEv .and. .not.(IamOut .or. newGas .or. sectorOut)) then
          phaseEv = nint(stateLocal(ind_sph))
          if (mod_propFlags(1)) then
            call solidTransitionTab(whichEv, hTab, part%cpSol, part%Tmelt, part%hFus, y(7), y(8), phaseEv)
          else
            call solidTransition(whichEv, part%cp, part%cpSol, part%Tmelt, part%hFus, y(7), y(8), phaseEv)
          endif
          stateLocal(ind_sph) = real(phaseEv, R8)
          !> Breakup state at the switch: the TAB/ETAB oscillator, the KH-RT timer.
          if ((mod_brkSelect == 4 .or. mod_brkSelect == 5) .and. allocated(eventLocal)) &
            eventLocal(ind_ev1:ind_ev2) = breakupStateAtSwitch(whichEv, mod_brkSelect, t1, eventLocal(ind_ev1:ind_ev2))
          if (ind_sb1 > 0) &
            stateLocal(ind_sb1:ind_sb2) = breakupStateAtSwitch(whichEv, mod_brkSelect, t1, stateLocal(ind_sb1:ind_sb2))
          part%stateVar = y
          part%oldState = y
          part%timeOld  = t1
        endif
        if (eventType) then
          if (allocated(eventLocal)) then
            part%npold = oldEvLocal(ind_evn)
            call unpackEventVar(eventLocal, part, neventvar)
            !> The density at the segment-end state, the one the event block derived d with.
            rhoEvt = part%rho
            if (mod_propFlags(2)) then
              if (mod_propFlags(1) .and. .not. mod_isSolid) then; tEvt = comp_TfromTab(hTab,y(7))
              else;                                               tEvt = y(7); endif
              rhoEvt = tableValue(rhoTab, Tmin, Tmax, tEvt)
            endif
            !> Resync the frozen per-droplet d and m in auxLocal after an event.
            if (ind_d > 0) auxLocal(ind_d) = part%d
            !> A solidifying drop whose density varies (rho-solid, a table) changes mass only at a breakup event.
            if (ind_m > 0 .and. mod_model /= 3 .and. mod_model /= 7 .and. &
                (eventFlag .or. .not. mod_isSolid .or. (ind_rs == 0 .and. .not. mod_propFlags(2)))) then
              part%m          = rhoEvt * part%d**3 / sixOverPi
              auxLocal(ind_m) = part%m
            endif
            !> Models 3, 7: push the event's npdot into the number slot and re-derive mdot from (d, npdot).
            if (eventFlag .and. (mod_model == 3 .or. mod_model == 7) .and. part%d > 0._R8 .and. ind_m > 0) then
              iNp = 8; if (mod_model == 7) iNp = 9
              part%stateVar(iNp) = part%npdot
              part%oldState(iNp) = part%npdot
              part%mdot        = part%npdot * rhoEvt * part%d**3 / sixOverPi
              auxLocal(ind_m)  = part%mdot
            endif
            !> Models 2 and 4: the event's droplet mass (and model-4 npdot) become the ODE state.
            if (eventFlag .and. (mod_model == 2 .or. mod_model == 4) .and. part%d > 0._R8) then
              part%m           = rhoEvt * part%d**3 / sixOverPi
              part%stateVar(8) = part%m
              part%oldState(8) = part%m
              if (mod_model == 4) then
                part%stateVar(9) = part%npdot
                part%oldState(9) = part%npdot
              endif
            endif
          endif
        endif
        if (allocated(stateLocal)) call unpackAuxState(stateLocal, part, nauxstate)
        if (eulerSwitch) then
          !> Euler moments end at nE (the body-force slot W trails them).
          nE = neq; if (part%bodyAccum) nE = neq - 1
          part%deltaL           = y(nDL)
          part%intE(1:(nE-nDL)) = y(nDL+1:nE)
        endif
        part%time  = t1
        part%Tstay = t1 - tStart
        call part%updatePart(rhoTab,hTab,eulerSwitch)
        !> Capture the child record at the shed point (after updatePart, before the crossing logic)
        !  and push it onto the parent's shed list.
        if (eventType .and. present(shed)) then
          if (addChildLocal .and. .not. childDone) then
            shedRec%vel   = childState(1:3)
            shedRec%diam  = childState(4)
            shedRec%npdot = childState(5)
            shedRec%ipos  = part%i
            shedRec%igas  = part%igas
            shedRec%pos   = part%stateVar(1:3)
            shedRec%temp  = part%tp
            shedRec%time  = t1
            shedRec%phase = part%solidPhase
            shedRec%parent = part%ID
            shedRec%npRef = part%npRef
            call shed%push(shedRec)
            !> the child's birth mass flow, in its computeMass/computeSource operation order
            shedM = shedRec%npdot * (pi/6._R8*part%rho*shedRec%diam**3._R8)
            shedV = shedRec%vel
            !> Shed cap: suppress further sheds, the parent keeps the mass.
            if (part%nShed + shed%n >= maxShed) then
              childDone = .true.
              write(*,'(A,I0,A,I0,A)') '[WARNING] Particle ',part%ID,                  &
                    ' hit the per-call shed cap (',maxShed,'); further sheds suppressed'
            endif
          endif
        endif
      else
        if (allocated(eventLocal)) call unpackEventVar(oldEvLocal, part, neventvar)
        if (allocated(stateLocal)) call unpackAuxState(oldStLocal, part, nauxstate)
        !> The cut step is integrated again: its scatter weight counts once.
        wAcc = wAccOld
        deltaS = part%stateVar(1:3) - part%oldState(1:3)
        dout = norm2(deltaS)
        if (dout>eps) then
          dir  = deltaS/dout
          if     (IamOut)    then; din = part%computeDs(vert,dir)
          elseif (newGas)    then; din = part%computeDs(gasVert,dir)
          elseif (sectorOut) then; din = sectorDs(part%oldState(1:3),dir)   ! exact: the k-plane is a plane
          else;                    din = dout/nStep; endif
          !> Refine the step toward the crossed face; on a failed face pin keep the interior rate.
          if (din > 0._R8) then; dtNew = max(deltat*min(1._R8/nStep,din/dout),dtMin)
          else;                  dtNew = deltat/nStep; endif
        else
          dtNew = deltat/nStep
        endif
        dtSafe = min(deltat,eps/nStep/(norm2(part%oldState(4:6))+toll))/nStep
        if (ord2) then;      deltat = ord2Deltat()
        else;                deltat = part%computeDeltat(vert); endif
        deltat = max(min(deltat,dtNew),dtMin,dtSafe)
        !> Trap a non-finite/zero deltat after the update
        if (.not. (deltat >= dtMin .and. deltat < huge(deltat))) then
          print*,'DBG[ODEsystem] bad deltat after update: part=',part%ID, &
                 ' time=',part%time,' deltat=',deltat,' dout=',dout,' din=',din,' dtNew=',dtNew
          print*,'  stateVar(1:nDL)=',part%stateVar(1:nDL)
          !> MPI: no stop inside the parallel loop; flag it, drop the parcel, abort after the join.
          if (mpi_size_ > 1) then
            call region_fail('[ERROR] deltat update produced bad value')
            doLoop = .false.; part%gone = .true.
            return
          endif
          error stop '[ERROR] deltat update produced bad value'
        endif
        !> The retry's end follows the segment's rule from its restart: a parcel the drag stops short of the face
        !  ends its segment inside the cell, never on as many steps of the refined deltat as the solver allows.
        t2 = min(t2, part%time + segSteps*deltat)
      endif

    end subroutine ODEsystem

    !> Models 6, 7: apply the phase change whose threshold the segment-start state has strictly passed.
    subroutine solidCatchUp()
      implicit none
      real(R8) :: g
      integer  :: which

      call eventFunction(part%solidPhase, part%oldState(7), part%oldState(8), part%Tnuc, part%Tmelt, g, which)
      if (which == 0 .or. .not.eventPassed(g)) return
      if (mod_propFlags(1)) then
        call solidTransitionTab(which, hTab, part%cpSol, part%Tmelt, part%hFus, &
                                part%oldState(7), part%oldState(8), part%solidPhase)
      else
        call solidTransition(which, part%cp, part%cpSol, part%Tmelt, part%hFus, &
                             part%oldState(7), part%oldState(8), part%solidPhase)
      endif
      part%stateVar(7:8) = part%oldState(7:8)
      !> Breakup state at the switch, as the segment finalize sets it.
      part%brkupVar(1:2) = breakupStateAtSwitch(which, mod_brkSelect, part%time, part%brkupVar(1:2))
    end subroutine solidCatchUp

    !> ODE right-hand sides for models 1-8, forwarding integrate's host-associated state.
    subroutine rhs1(neq, time, Z, F)
      integer, intent(in) :: neq; real(R8), intent(in) :: time, Z(neq); real(R8), intent(out) :: F(neq)
      call rhsStandard(neq,time,Z,F, auxLocal,nauxvar, stateLocal,nauxstate, hTab,rhoTab, gas,gasVert,gasState, ng,ngVert, &
                       epsTabM=epsTab)
    end subroutine rhs1
    subroutine rhs2(neq, time, Z, F)
      integer, intent(in) :: neq; real(R8), intent(in) :: time, Z(neq); real(R8), intent(out) :: F(neq)
      call rhsEvaporation(neq,time,Z,F, auxLocal,nauxvar, stateLocal,nauxstate, hTab,rhoTab,psatTab,LvTab,cpvTab, &
                          gas,gasVert,gasState, ng,ngVert, mupTabM=mupTab, kLiqTabM=klTab, epsTabM=epsTab, &
                          lkFail=part%lkFail)
    end subroutine rhs2
    subroutine rhs3(neq, time, Z, F)
      integer, intent(in) :: neq; real(R8), intent(in) :: time, Z(neq); real(R8), intent(out) :: F(neq)
      call rhsBreakupOnly(neq,time,Z,F, auxLocal,nauxvar, stateLocal,nauxstate, hTab,rhoTab,mupTab,sigTab, gas,gasVert,gasState, &
                          ng,ngVert, epsTabM=epsTab)
    end subroutine rhs3
    subroutine rhs4(neq, time, Z, F)
      integer, intent(in) :: neq; real(R8), intent(in) :: time, Z(neq); real(R8), intent(out) :: F(neq)
      call rhsEvapBreakup(neq,time,Z,F, auxLocal,nauxvar, stateLocal,nauxstate, hTab,rhoTab,mupTab,sigTab,psatTab, &
                          LvTab,cpvTab, gas,gasVert,gasState, ng,ngVert, kLiqTabM=klTab, epsTabM=epsTab, &
                          lkFail=part%lkFail)
    end subroutine rhs4
    subroutine rhs5(neq, time, Z, F)
      integer, intent(in) :: neq; real(R8), intent(in) :: time, Z(neq); real(R8), intent(out) :: F(neq)
      call rhsBurn(neq,time,Z,F, auxLocal,nauxvar, stateLocal,nauxstate, hTab,rhoTab, gas,gasVert,gasState, ng,ngVert, &
                           epsTabM=epsTab)
    end subroutine rhs5
    subroutine rhs6(neq, time, Z, F)
      integer, intent(in) :: neq; real(R8), intent(in) :: time, Z(neq); real(R8), intent(out) :: F(neq)
      call rhsSolidification(neq,time,Z,F, auxLocal,nauxvar, stateLocal,nauxstate, hTab,rhoTab,mupTab,sigTab, &
                             gas,gasVert,gasState, ng,ngVert, epsTabM=epsTab)
    end subroutine rhs6
    subroutine rhs8(neq, time, Z, F)
      integer, intent(in) :: neq; real(R8), intent(in) :: time, Z(neq); real(R8), intent(out) :: F(neq)
      call rhsBurnCarry(neq,time,Z,F, auxLocal,nauxvar, stateLocal,nauxstate, gas,gasVert,gasState, ng,ngVert, epsTabM=epsTab)
    end subroutine rhs8


    !> Solver output callback: after each accepted step it tests cell/sector crossings,
    !  burnout and breakup events, and emits scatter-cloud samples.
    subroutine solout(NR,XOLD,X,Y,N,IRTRN)
      use IGLOO_RayFaceIntersection3D, only: isPointInsideCell
      use IGLOO_Lib_Breakup,           only: breakupEvent
      use Lib_Equations,               only: interphase
      use IGLOO_Lib_Properties,        only: comp_TfromTab, lookupTab, tableValue, Tmin, Tmax
      implicit none
      integer  :: NR, N
      real(R8) :: X, XOLD, Y(N)
      integer  :: IRTRN
      real(R8) :: Vdif(3), vel, Re, Fdrag(3), Qdot, tp, acc(3), d, rho, sigma, mup, m
      real(R8) :: brkupState(max(nbrkst,1))
      real(R8) :: gOld, gEnd
      real(R8) :: vEvt(3)   !> the velocity breakupEvent works on (Y stays the solver's)
      real(R8) :: tProc     !> a tracked material: the parcel's temperature at this step's end
      logical  :: brkOn     !> the breakup event acts on this step
      real(R8), parameter :: oneThird=0.3333333333333333_R8, sixOverPi=1.90985931710274403_R8

      IRTRN = 1

      !> A tracked material: the temperature at this step's end (the first point is the latched start)
      if (procOn) then
        if (mod_propFlags(1) .and. .not. mod_isSolid) then; tProc = comp_TfromTab(hTab,y(7)); else; tProc = y(7); endif
        if (NR == 1) procT = tProc
      endif

      !> Scatter cloud: accumulate this step's marker weight at the parcel's constant rate.
      if (scatOn .and. dNscat>0._R8) wAcc = wAcc + part%npRef*(x - xold)

      !> Geo containment at gas order 2 only when the gas cell is on a boundary, or the geometry cell is followed
      if (.not.ord2 .or. atGasBoundary .or. geoTrack) then
            IamOut = .not. isPointInsideCell(y(1:3),vert,mesh2D,geoHexNorms,geoHexCentroids,geoHexDegen,part%exitFace,sectorOut, &
                                            geoHexTol)
      else; IamOut = .false.
      endif
      if     ( ord2 ) then; newGas = .not.isPointInsideCell(y(1:3),gasVert,mesh2D,gasHexNorms,gasHexCentroids,gasHexDegen,part%gasExitFace, &
                                                         sectorOut,gasHexTol)
      elseif (IamOut) then; newGas = .true.; endif
      if (ord2 .and. newGas) call outerFacesOnly(y(1:3))

      !> Locator-lost start: suppress containment interrupts until the particle has moved escapeDist.
      if (NR == 1) startedOut = (IamOut .or. newGas) .and. part%lost
      if (startedOut .and. norm2(y(1:3)-part%oldState(1:3)) <= escapeDist) then
        IamOut = .false.; newGas = .false.; sectorOut = .false.
      endif

      !> Burnout test on the droplet mass (model 8: the metal's), consumption models only. A burning model removes a
      !  parcel only while it burns (its burning test's temperature: T-ign, directOnset x T-burn): a cold one stays inert.
      if (mod_model==2 .or. mod_model==4 .or. mod_model==5 .or. mod_model==8) then
        if (y(8) <= burnoutMass()) then                 ! y(8) IS the droplet mass [kg]
          burnedOut = .true.
          if (mod_model==5 .or. mod_model==8) then
            if (mod_propFlags(1) .and. .not. mod_isSolid) then; tp = comp_TfromTab(hTab,y(7)); else; tp = y(7); endif
            burnedOut = tp >= merge(part%Tboil*directOnset, part%Tign, part%combSelect == COMB_DIRECT)
          endif
        endif
      endif

      !> Solidification: the step ends strictly past the phase's threshold from a start at or before it.
      if (mod_isSolid) then
        call eventFunction(nint(stateLocal(ind_sph)), y(7), y(8), part%Tnuc, part%Tmelt, gEnd, whichEv)
        if (whichEv > 0) then
          gOld = eventValue(whichEv, oldLocal(7), oldLocal(8), part%Tnuc, part%Tmelt)
          if (eventCrossed(gOld, gEnd)) then
            solidEv = .true.
            sEv     = gOld/(gOld - gEnd)
          endif
        endif
      endif

      exitLoop = (norm2(y(1:3)-oldLocal(1:3))<eps).or.(deltat<dtMin).or.any(y/=y).or.(deltat /= deltat)

      !> Breakup acts on the liquid only: the phase in force over the step gates the event.
      brkOn = eventType
      if (brkOn .and. mod_isSolid) brkOn = nint(stateLocal(ind_sph)) <= phUndercooled
      if (brkOn) then
        if (mod_propFlags(1) .and. .not. mod_isSolid) then; tp = comp_TfromTab(hTab,y(7)); else; tp = y(7); endif
        if (mod_propFlags(2)) then; rho   = tableValue(rhoTab, Tmin, Tmax, tp); else; rho   = auxLocal(ind_rho); endif
        if (mod_propFlags(3)) then; sigma = tableValue(sigTab, Tmin, Tmax, tp); else; sigma = auxLocal(ind_sig); endif
        if (mod_propFlags(4)) then; mup   = tableValue(mupTab, Tmin, Tmax, tp); else; mup   = auxLocal(ind_mup); endif
        select case(mod_model)
        case(3);      m = auxLocal(ind_m)/y(8)
        case(7);      m = auxLocal(ind_m)/y(9)
        case(2,4,5);  m = y(8)
        case(8);      m = y(8) + y(9)
        case default; m = auxLocal(ind_m)
        end select
        !> Models 3, 7 and a rho-solid material derive d from the current ODE state.
        if (ind_d > 0 .and. mod_model /= 3 .and. mod_model /= 7 .and. ind_rs == 0) then
          d = auxLocal(ind_d)
        else
          d = (sixOverPi*m/rho)**oneThird
        endif

        !> The gas at the parcel's azimuth (gas order 1 on a wedge carries the meridian frame's value).
        Vdif = meridianToAzimuth(gasState(2:4), y(1:3)) - y(4:6)
        vel  = norm2(Vdif)
        Re   = gasState(1)*vel*d/gasState(6)
        call interphase(gasState(:),ng,Vdif,vel,tp,d,Re,1._R8,Fdrag)
        acc  = Fdrag/m

        eventLocal(ind_evd) = d
        !> Refresh npdot from the ODE state alongside d.
        if (ind_evn > 0) then
          select case (mod_model)
          case(3);   eventLocal(ind_evn) = y(8)
          case(4,7); eventLocal(ind_evn) = y(9)
          end select
        endif
        if (ind_sb1 > 0) brkupState(1:nbrkst) = stateLocal(ind_sb1:ind_sb2)
        !> Breakup event over the accepted-step interval (x-xold).
        vEvt = Y(4:6)
        call breakupEvent(eventLocal, neventvar, brkupState, nbrkst,    &
                          sigma,mup,rho,gasState(1),vel,Re,t1,acc,vEvt,x-xold, &
                          mod_brkSelect, mod_bp,mod_bpMethod,mod_bpScale,        &
                          eventFlag,childState,addChildLocal,exitLoop,part%rngState,childDone)
        !> The ETAB kick as a delta, applied once by the segment finalize.
        kickDV = vEvt - Y(4:6)
        kickPend = (mod_brkSelect == 5) .and. (maxval(abs(kickDV)) > 0._R8)
        if (ind_sb1 > 0) stateLocal(ind_sb1:ind_sb2) = brkupState(1:nbrkst)
      endif

      if (IamOut .or. newGas .or. eventFlag .or. burnedOut .or. sectorOut .or. solidEv) then
        IRTRN = -2724
        return
      endif

      !> Never latch a non-finite state as the last good one.
      if (any(y/=y)) return

      !> A tracked material: the mass this latched step processed, at its mean velocity and temperature
      if (procOn .and. NR > 1) then
        if (oldLocal(8) > y(8)) then
          procSum(1)   = procSum(1)   + (oldLocal(8) - y(8))
          procSum(2:4) = procSum(2:4) + (oldLocal(8) - y(8))*0.5_R8*(oldLocal(4:6) + y(4:6))
          procSum(5)   = procSum(5)   + (oldLocal(8) - y(8))*0.5_R8*(procT + tProc)
        endif
        procT = tProc
      endif

      !> Planes and scatter markers the accepted step crosses, emitted once as it is latched.
      if (planeOn) call emitPlanes(timeLocal, oldLocal, x, y)
      if (scatOn .and. dNscat>0._R8) call emitScatter(timeLocal, oldLocal, x, y)

      timeLocal  = x
      oldLocal   = y
      if (allocated(stateLocal)) oldStLocal = stateLocal
      if (allocated(eventLocal)) oldEvLocal = eventLocal

      !> Latched with the state, after the emission: a refinement never writes a marker twice.
      wAccOld = wAcc

    end subroutine solout


    !> Cell-entry geometry and gas state of the current cell.
    subroutine refreshCellEntry()
      call geoblock(b)%getVertices(part%i(2:4),vert, norms=geoHexNorms, centroids=geoHexCentroids, degen=geoHexDegen, &
          tol=geoHexTol)   ! geo cell (NOT the gas dual index igas)
      if (ord2) then
        call gasblock(b)%getVertices(part%igas,gasVert,mesh2D, gasHexNorms, gasHexCentroids, gasHexDegen, gasHexTol)
        call setAtGasBoundary()
      endif
      call gasblock(b)%gasProperties(gas,part%igas,part%mID)
    end subroutine refreshCellEntry

    !> A pinned parcel whose point lies in its injection cell by the test that pinned it (the 12-plane
    !  test of the cell, also on a one-layer mesh) takes that cell, with no search.
    logical function injCellHolds()
      use IGLOO_RayFaceIntersection3D, only: isPointInsideHexahedron12
      real(R8) :: v(3,8)
      injCellHolds = .false.
      if (any(part%iInj < 1)) return
      call geoblock(part%iInj(1))%getVertices(part%iInj(2:4), v)
      if (.not. isPointInsideHexahedron12(part%pInj, v)) return
      part%i = part%iInj; part%wasin = .true.; part%lost = .false.
      injCellHolds = .true.
    end function injCellHolds

    !> A point outside the gas dual cell (newGas) through outer faces only -- faces with no dual cell beyond, the cell
    !  being an outermost one -- is no gas-cell change: there is no cell to go to. The geometry test, on in these
    !  cells, ends the block; until then the gas is the cell's interpolation continued past the face (in 2D its value
    !  at the cell's nearest point: interp2ndOrder2D clamps). Outside through a face that has a cell beyond: that face
    !  is the exit face. The two-triangle rule of isInsideHex12Fast; in 2D the edge rule of isPointInsideQuadrilateral.
    subroutine outerFacesOnly(p)
      use IGLOO_RayFaceIntersection3D, only: quadExitWithCell, quadTol
      real(R8), intent(in) :: p(3)
      integer  :: f, q, hi(3)
      real(R8) :: d1, d2

      hi = [gasblock(b)%Nx, gasblock(b)%Ny, gasblock(b)%Nz] + 1
      if (mesh2D) then
        part%gasExitFace = quadExitWithCell(p, gasVert, part%igas, hi, quadTol(gasVert))
        if (part%gasExitFace == 0) newGas = .false.
        return
      endif
      do f = 1, 6
        if (gasHexDegen(1,f)) then
          d1 = 1._R8
          if (gasHexDegen(2,f)) then; d2 = -1._R8
          else; d2 = dot_product(gasHexNorms(:,2,f), p - gasHexCentroids(:,2,f)); endif
        else
          d1 = dot_product(gasHexNorms(:,1,f), p - gasHexCentroids(:,1,f))
          if (gasHexDegen(2,f)) then; d2 = 1._R8
          else; d2 = dot_product(gasHexNorms(:,2,f), p - gasHexCentroids(:,2,f)); endif
        endif
        if (.not. (d1 > gasHexTol .and. d2 > gasHexTol)) cycle
        q = (f + 1)/2
        if (mod(f,2) == 1 .and. part%igas(q) <= 1) cycle
        if (mod(f,2) == 0 .and. part%igas(q) >= hi(q)) cycle
        part%gasExitFace = f
        return
      enddo
      newGas = .false.; part%gasExitFace = 0
    end subroutine outerFacesOnly

    !> The step estimate at the second gas order: the residence in the gas dual cell, and in the geometry cell when the
    !  dual cell is an outermost one or the geometry cell is followed (geoTrack). Outside an outermost dual cell -- past
    !  its outer faces (edges in 2D), where outerFacesOnly keeps the parcel -- the geometry cell's alone: a ray leaving
    !  the dual cell meets none of its faces, and the dual estimate is no residence (in 2D eps over the speed: steps of
    !  20 eps, "stuck in cell" after nMaxCell of them; in 3D the dual cell's span over the speed). Outside by solout's
    !  test of the cell. In 2D a point the dual cell holds within its band only, moving
    !  along the edge it lies beyond, meets no edge either: its residence is the dual cell's from the point moved inside
    !  by the band.
    real(R8) function ord2Deltat()
      use IGLOO_RayFaceIntersection3D, only: isPointInsideCell, isInsideQuadBand, quadTol, intoQuad
      logical :: inside, miss
      if (atGasBoundary) then
        if (mesh2D) then; inside = isInsideQuadBand(part%oldState(1:3), gasVert, quadTol(gasVert))
        else; inside = isPointInsideCell(part%oldState(1:3), gasVert, mesh2D, gasHexNorms, gasHexCentroids, gasHexDegen, &
                                         tol=gasHexTol); endif
        if (.not. inside) then
          ord2Deltat = part%computeDeltat(vert)
          return
        endif
      endif
      ord2Deltat = part%computeDeltat(gasVert, miss=miss)
      if (miss .and. mesh2D) &
        ord2Deltat = part%computeDeltat(gasVert, origin=intoQuad(part%oldState(1:3), gasVert, quadTol(gasVert)))
      if (atGasBoundary .or. geoTrack) ord2Deltat = min(ord2Deltat, part%computeDeltat(vert))
    end function ord2Deltat

    !> The current drag's time to the rest speed eps plus one relaxation time, in a gas at rest within eps; else huge
    real(R8) function restTime()
      use IGLOO_Lib_Drag, only: drag
      real(R8) :: vn, uMax, Re, Ma, cdRe, tauE
      integer  :: n
      restTime = huge(1._R8)
      if (bodyForce .or. .not. part%d > 0._R8) return
      vn = norm2(part%oldState(4:6))
      if (vn <= eps) return
      uMax = 0._R8
      do n = 1, size(gas, 2)
        uMax = max(uMax, norm2(gas(2:4,n)))
      enddo
      if (.not. uMax < eps) return
      tauE = 0._R8
      do n = 1, size(gas, 2)
        if (.not. (gas(6,n) > toll .and. gas(5,n) > 0._R8)) return
        Re   = gas(1,n)*vn*part%d/gas(6,n)
        Ma   = vn/sqrt(gas(7,n)*gas(8,n)*gas(5,n))
        cdRe = drag(Re, Ma, gas(7,n), part%Tp/gas(5,n), dragSelect)*Re
        if (.not. cdRe > 0._R8) return
        tauE = max(tauE, 4._R8*part%rho*part%d**2/(3._R8*gas(6,n)*cdRe))
      enddo
      restTime = tauE*(log((vn + uMax)/(eps - uMax)) + 1._R8)
    end function restTime

    !> True when the gas dual cell sits on a block boundary
    subroutine setAtGasBoundary()
      atGasBoundary =  part%igas(1)==1 .or. part%igas(1)==gasblock(b)%Nx+1 .or. &
                       part%igas(2)==1 .or. part%igas(2)==gasblock(b)%Ny+1
      if (.not.mesh2D) atGasBoundary = atGasBoundary .or.                      &
                       part%igas(3)==1 .or. part%igas(3)==gasblock(b)%Nz+1
    end subroutine setAtGasBoundary

    !> After a geo crossing: refresh the geo cell and, if the particle stayed in, re-resolve the gas cell.
    subroutine handleGeoEvent()
      integer :: bPrev
      bPrev = b
      b = part%i(1)
      call geoblock(b)%getVertices(part%i(2:4),vert, norms=geoHexNorms, centroids=geoHexCentroids, degen=geoHexDegen, tol=geoHexTol)
      !> block mode: another rank's block: the parcel stops at the end of the cell update, none of that block's gas is
      !  read (a later relocation in the iteration back into this rank's blocks goes on as at one rank)
      if (.not.part%gone) then
        part%handTo = 0
        if (.not. owns_block(b)) part%handTo = b
      endif
      if (part%handTo > 0) return
      if (.not.part%gone) then
        part%gasExitFace = 0
        if (b /= bPrev) then
          !> a new block: the dual indices of the old one mean nothing in it, the geometry cell's neighbourhood is searched
          call part%findDualCell(gasblock(b))
          part%igasOld = part%igas
        else
          call part%advanceGasCell(gasblock(b))
        endif
        call gasblock(b)%getVertices(part%igas,gasVert,mesh2D, gasHexNorms, gasHexCentroids, gasHexDegen, gasHexTol)
        call gasblock(b)%gasProperties(gas,part%igas,part%mID)
        call setAtGasBoundary()
      endif
    end subroutine handleGeoEvent


    !> The wall impact of a parcel that left through an eroding wall cell: its flow npdot*m and its eroded flow, the flow
    !  times its erosion ratio at its speed and angle from the surface at the crossing point, join the cell's sums.
    subroutine depositErosion()
      integer  :: wb, wf, wm, wn, wmat
      real(R8) :: mdotW, ermW, vmag, nmag, sinA, nn(3)

      wb = part%exitCell(1); wf = part%exitCell(2); wm = part%exitCell(3); wn = part%exitCell(4)
      if (wb < 1 .or. wf < 1) return
      if (.not. wallblock(wb)%on(wf)) return
      if (.not. isWallCode(geoblock(wb)%face(wf)%cell(wm,wn))) return
      wmat  = part%mID
      mdotW = part%npdot*part%m
      vmag  = norm2(part%vImp)
      nn    = geoblock(wb)%face(wf)%cell(wm,wn)%normal
      nmag  = norm2(nn)
      sinA  = 0._R8
      if (vmag > 0._R8 .and. nmag > 0._R8) sinA = min(1._R8, abs(dot_product(part%vImp, nn))/(vmag*nmag))
      ermW  = mdotW*erosionRatio(wmat, vmag, asin(sinA), part%d, part%rho)
      !$OMP ATOMIC UPDATE
      wallblock(wb)%face(wf)%acc(1,wmat,wm,wn) = wallblock(wb)%face(wf)%acc(1,wmat,wm,wn) + ermW
      !$OMP ATOMIC UPDATE
      wallblock(wb)%face(wf)%acc(2,wmat,wm,wn) = wallblock(wb)%face(wf)%acc(2,wmat,wm,wn) + mdotW
    end subroutine depositErosion



    !> Deposit the segment's net mass/momentum/energy exchange into source cell (ii,jj,kk); dOut: what it added
    !  (mass, momentum, energy; mass 0 for a material that keeps its mass).
    subroutine computeSrcField(particle,sblock,ii,jj,kk,masIn,masOut,momIn,momOut,enIn,enOut,dOut)
      use IGLOO_variables, only: depTally, nsm
      implicit none
      class(obj_particle),   intent(in)    :: particle
      type(obj_sourceblock), intent(inout) :: sblock
      real(R8),              intent(inout) :: masIn, momIn(3), enIn
      integer,               intent(in)    :: ii, jj, kk
      real(R8),              intent(in)    :: masOut, momOut(3), enOut
      real(R8),              intent(out)   :: dOut(5)
      integer :: nmat

      nmat = particle%mID
      dOut = [0._R8, momIn - momOut, enIn - enOut]
      !> Mass source only for materials that lose mass to the gas (evaporation or combustion).
      if (phaseChange .or. particle%model==5 .or. particle%model==8) then
        dOut(1) = masIn - masOut
        !$OMP ATOMIC UPDATE
        sblock%sourceMass(nmat,ii,jj,kk) = sblock%sourceMass(nmat,ii,jj,kk) + (masIn-masOut)
        if (depTally) call sblock%countDeposit(nmat, ii, jj, kk, masIn-masOut)
      else
        !> Every rank stores the same 0 (fields pre-zeroed); a non-zero constant would be summed over the ranks.
        sblock%sourceMass(nmat,ii,jj,kk) = 0.0
      endif
      !$OMP ATOMIC UPDATE
      sblock%sourceMom(1,ii,jj,kk) = sblock%sourceMom(1,ii,jj,kk) + (momIn(1)-momOut(1))
      if (depTally) call sblock%countDeposit(nsm() + 1, ii, jj, kk, momIn(1)-momOut(1))
      !$OMP ATOMIC UPDATE
      sblock%sourceMom(2,ii,jj,kk) = sblock%sourceMom(2,ii,jj,kk) + (momIn(2)-momOut(2))
      if (depTally) call sblock%countDeposit(nsm() + 2, ii, jj, kk, momIn(2)-momOut(2))
      !$OMP ATOMIC UPDATE
      sblock%sourceMom(3,ii,jj,kk) = sblock%sourceMom(3,ii,jj,kk) + (momIn(3)-momOut(3))
      if (depTally) call sblock%countDeposit(nsm() + 3, ii, jj, kk, momIn(3)-momOut(3))
      !$OMP ATOMIC UPDATE
      sblock%sourceEn(ii,jj,kk)    = sblock%sourceEn(ii,jj,kk) + (enIn-enOut)
      if (depTally) call sblock%countDeposit(nsm() + 4, ii, jj, kk, enIn-enOut)

    end subroutine computeSrcField

    !> Deposit the segment's Eulerian moments (density, number, momentum, energy) into cell (ii,jj,kk); dOut: what
    !  it added. A segment with no path: momentum and energy at the weighted mean of its start and end states (the
    !  end before the jumps at it), none without mass.
    subroutine computeEulField(particle,eblock,ii,jj,kk,dOut)
      use IGLOO_variables,  only: depTally
      use IGLOO_data_block, only: tallyEul
      implicit none
      class(obj_particle),  intent(in)    :: particle
      type(obj_eulerblock), intent(inout) :: eblock
      integer,              intent(in)    :: ii, jj, kk
      real(R8),             intent(out)   :: dOut(6)
      real(R8) :: rho, factor, np, moment(3), energy
      logical  :: pathless

      dOut = 0._R8
      pathless = particle%deltaL<toll
      !> Normalize by the deposition cell volume.
      if (ord2) then; vol = gasblock(b)%cellVol(ii, jj, kk)
      else;           vol = geoblock(b)%cellVol(ii, jj, kk); endif

      factor = 1._R8/vol
      select case(part%model)
      case(4)
        np  = particle%intE(6)*factor
        rho = particle%intE(5)*factor
        if (.not. pathless) factor = factor*particle%Tstay/particle%deltaL
      case(3,7)
        np  = particle%intE(5)            *factor
        rho = mdotSeg*particle%Tstay*factor
        if (.not. pathless) factor = rho/particle%deltaL
      case(2,5,8)
        np  = particle%npdot*particle%Tstay*factor
        rho = particle%npdot*particle%intE(5)*factor   !> intE(5) = int m dt per droplet; times the number rate
        if (.not. pathless) factor = np /particle%deltaL
      case default
        np  = particle%npold*particle%Tstay*factor
        rho = particle%mdot *particle%Tstay*factor
        if (.not. pathless) factor = rho/particle%deltaL
      end select
      if (pathless) then
        moment = 0._R8; energy = 0._R8
        if (rho > 0._R8 .and. eulW0 + eulW1 > 0._R8) then
          moment = rho*(eulW0*eulV0 + eulW1*eulV1)/(eulW0 + eulW1)
          energy = rho*(eulW0*eulZ0 + eulW1*eulZ1)/(eulW0 + eulW1)
        endif
      else
        moment = particle%intE(1:3)*factor
        energy = particle%intE( 4 )*factor !> T*rho_p (the T state) or h*rho_p (the h state: a varying cp, no solidification)
      endif

      !> += accumulators; velocity/temperature hold numerators until finalize.
      !$OMP ATOMIC UPDATE
      eblock%density(ii,jj,kk)     = eblock%density(ii,jj,kk)     + rho
      !$OMP ATOMIC UPDATE
      eblock%np(ii,jj,kk)          = eblock%np(ii,jj,kk)          + np
      !$OMP ATOMIC UPDATE
      eblock%velocity(1,ii,jj,kk)  = eblock%velocity(1,ii,jj,kk)  + moment(1)
      !$OMP ATOMIC UPDATE
      eblock%velocity(2,ii,jj,kk)  = eblock%velocity(2,ii,jj,kk)  + moment(2)
      !$OMP ATOMIC UPDATE
      eblock%velocity(3,ii,jj,kk)  = eblock%velocity(3,ii,jj,kk)  + moment(3)
      !$OMP ATOMIC UPDATE
      eblock%temperature(ii,jj,kk) = eblock%temperature(ii,jj,kk) + energy
      dOut = [rho, np, moment, energy]
      if (depTally) call tallyEul(particle%famID, b, ii, jj, kk, dOut)

    end subroutine computeEulField

    !> A state's euler weight (the RHS's: 1, the drop mass or the stream mass), energy state and meridian velocity.
    subroutine eulerEnd(z, w, ze, v)
      real(R8), intent(in)  :: z(:)
      real(R8), intent(out) :: w, ze, v(3)
      select case(part%model)
      case(2,5); w = z(8)
      case(8);   w = z(8) + z(9)
      case(4);   w = z(8)*z(9)
      case default; w = 1._R8
      end select
      ze = z(7)
      v  = toMeridian(z(4:6), z(1:3))
    end subroutine eulerEnd

    !> Add v to row `row` of the mass source in the deposit cell (ic, jc, kc).
    subroutine addRow(row, v)
      use IGLOO_variables, only: depTally
      integer,  intent(in) :: row
      real(R8), intent(in) :: v
      !$OMP ATOMIC UPDATE
      srcblock(b)%sourceMass(row,ic,jc,kc) = srcblock(b)%sourceMass(row,ic,jc,kc) + v
      if (depTally) call srcblock(b)%countDeposit(row, ic, jc, kc, v)
    end subroutine addRow

    !> Add v to row `row` of chimera record r.
    subroutine addCut(row, r, v)
      integer,  intent(in) :: row, r
      real(R8), intent(in) :: v
      !$OMP ATOMIC UPDATE
      cuts%acc(row, r) = cuts%acc(row, r) + v
    end subroutine addCut

    !> Absorption: the parcel's share of the offer to its material in its geometry cell (b, i, j, k), at the end of
    !  the segment. The share is the parcel's part of the mass the material held in the cell last sweep: each
    !  droplet takes dm = (offered mass / held mass) m Tstay. Its velocity and total energy mix with the offer's
    !  (u_in, e_in per kg): mass, momentum and energy are conserved exactly. dAbs: what the parcel's flux gained.
    subroutine absorbShare()
      real(R8) :: offer(5), held, uIn(3), eIn, mOld, mNew, uNew(3), eNew, h, m1, p1(3), e1
      if (.not. allocated(srcblock(b)%offered) .or. .not. allocated(srcblock(b)%heldLast)) return
      offer = srcblock(b)%offered(:, part%mID, i, j, k)
      held  = srcblock(b)%heldLast(part%mID, i, j, k)
      if (.not. (offer(1) > 0._R8 .and. held > 0._R8 .and. part%Tstay > 0._R8)) return
      uIn = offer(2:4)/offer(1)
      if (axisym) uIn = meridianToAzimuth(uIn, part%stateVar(1:3))
      eIn = offer(5)/offer(1)   !> a rotation keeps |u_in|: the total energy needs no turning
      mOld  = part%m
      dmAbs = offer(1)/held*mOld*part%Tstay
      mNew  = mOld + dmAbs
      !> the specific enthalpy computeSource values the parcel at
      h = part%stateVar(7)
      if (.not. part%varCp) h = part%cp*h + part%hOff
      uNew = (mOld*part%stateVar(4:6) + dmAbs*uIn)/mNew
      eNew = (mOld*(h + 0.5_R8*dot_product(part%stateVar(4:6), part%stateVar(4:6))) + dmAbs*eIn)/mNew
      h    = eNew - 0.5_R8*dot_product(uNew, uNew)
      part%stateVar(4:6) = uNew
      if (part%varCp) then; part%stateVar(7) = h
      else;                 part%stateVar(7) = (h - part%hOff)/part%cp; endif
      select case (part%model)
      case (2, 4, 5); part%stateVar(8) = mNew
      case default;   part%m = mNew; part%mdot = part%npdot*mNew
      end select
      call part%updatePart(rhoTab, hTab, eulerSwitch)
      if (part%model == 1) then
        part%d = (sixOverPi*part%m/part%rho)**(1._R8/3._R8)
        if (ind_m > 0) auxLocal(ind_m) = part%m
        if (ind_d > 0) auxLocal(ind_d) = part%d
      endif
      call part%computeSource(m1, p1, e1, hTab)
      dAbs = [m1 - massOut, p1 - Pout, e1 - Eout]
    end subroutine absorbShare

    !> Removal: the parcel's share of the mass the coupler takes off its material in its geometry cell (b, i, j, k),
    !  at the end of the segment, as for absorption: f = (asked mass / held mass) Tstay of its droplets leave, each
    !  with its own state, so the droplets left are unchanged and the parcel's number and mass flux drop by f. A
    !  parcel whose share is all of it leaves the run. The flux leaving the cell stays the one before (the gas never
    !  sees the removed mass); dRem: what the parcel's flux lost.
    subroutine removeShare()
      real(R8) :: ask, held, f, m0, p0(3), e0
      if (.not. allocated(srcblock(b)%asked) .or. .not. allocated(srcblock(b)%heldLast)) return
      ask  = srcblock(b)%asked(part%mID, i, j, k)
      held = srcblock(b)%heldLast(part%mID, i, j, k)
      if (.not. (ask > 0._R8 .and. held > 0._R8 .and. part%Tstay > 0._R8)) return
      f = min(1._R8, ask/held*part%Tstay)
      call part%computeSource(m0, p0, e0, hTab)
      dRem = f*[m0, p0, e0]
      if (f == 1._R8) then
        part%gone = .true.
        return
      endif
      part%npdot = (1._R8 - f)*part%npdot
      part%mdot  = (1._R8 - f)*part%mdot
      select case (part%model)
      case (3);    part%stateVar(8) = part%npdot
      case (4, 7); part%stateVar(9) = part%npdot
      end select
    end subroutine removeShare

    !> The segment's deposits times the fraction of its chord (cell entry to segment end) inside the other block,
    !  into each record of its deposit cell.
    subroutine depositCuts()
      integer  :: r, r0, ii, jj, kk, nmat, fam
      real(R8) :: lam
      if (ord2) then; ii = part%igas(1); jj = part%igas(2); kk = part%igas(3)
      else;           ii = i; jj = j; kk = k; endif
      r0 = cuts%idx(b)%first(ii, jj, kk)
      if (r0 == 0) return
      nmat = part%mID; fam = part%famID
      do r = r0, r0 + cuts%idx(b)%cnt(ii, jj, kk) - 1
        lam = chordInside(entryPos, part%stateVar(1:3), cuts%rec(r))
        if (lam <= 0._R8) cycle
        if (sourceSwitch) then
          !$OMP ATOMIC UPDATE
          cuts%acc(nmat, r)    = cuts%acc(nmat, r)    + lam*dSrc(1)
          !$OMP ATOMIC UPDATE
          cuts%acc(nsm() + 1, r) = cuts%acc(nsm() + 1, r) + lam*dSrc(2)
          !$OMP ATOMIC UPDATE
          cuts%acc(nsm() + 2, r) = cuts%acc(nsm() + 2, r) + lam*dSrc(3)
          !$OMP ATOMIC UPDATE
          cuts%acc(nsm() + 3, r) = cuts%acc(nsm() + 3, r) + lam*dSrc(4)
          !$OMP ATOMIC UPDATE
          cuts%acc(nsm() + 4, r) = cuts%acc(nsm() + 4, r) + lam*dSrc(5)
          if (part%model == 8 .and. carryColumns) then
            do s = 1, 2
              call addCut(rowCarry(nmat, s), r, lam*dCar(s))
            enddo
          endif
          if (dProc(1) > 0._R8) then
            do s = 1, 5
              call addCut(rowProc(nmat, s), r, lam*dProc(s))
            enddo
          endif

        endif
        if (eulerSwitch) then
          !$OMP ATOMIC UPDATE
          cuts%accE(1, fam, r) = cuts%accE(1, fam, r) + lam*dEul(1)
          !$OMP ATOMIC UPDATE
          cuts%accE(2, fam, r) = cuts%accE(2, fam, r) + lam*dEul(2)
          !$OMP ATOMIC UPDATE
          cuts%accE(3, fam, r) = cuts%accE(3, fam, r) + lam*dEul(3)
          !$OMP ATOMIC UPDATE
          cuts%accE(4, fam, r) = cuts%accE(4, fam, r) + lam*dEul(4)
          !$OMP ATOMIC UPDATE
          cuts%accE(5, fam, r) = cuts%accE(5, fam, r) + lam*dEul(5)
          !$OMP ATOMIC UPDATE
          cuts%accE(6, fam, r) = cuts%accE(6, fam, r) + lam*dEul(6)
        endif
      enddo
    end subroutine depositCuts

  end subroutine integrate

end module Lib_Integration
