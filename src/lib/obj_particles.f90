!> Particle type: ODE state, per-material properties, and the cell-search, injection and
!  state-update procedures.
module IGLOO_particles
  use, intrinsic :: iso_fortran_env, only : I8 => int64, R8 => real64
  use IGLOO_variables
  use IGLOO_Lib_Drag
  use IGLOO_Lib_Heat
  use IGLOO_Lib_Properties, only: tableValue, comp_TfromTab, Tmin, Tmax
  use IGLOO_Lib_Solidification, only: hSolid, hSolidTab, solidDiameter, solidPhaseAtInjection
  use IGLOO_bcBox
  use IGLOO_data_block, only: obj_block, obj_flowblock, obj_bc_cell
  use IGLOO_RayFaceIntersection3D
  implicit none

  real(R8), parameter :: eps=1.0e-8_R8
  real(R8), parameter :: dtMax=1.0e-3_R8

  type, public :: obj_particle
    real(R8), allocatable :: stateVar(:) !> ODE state vector (IC for solver), size neq
    real(R8), allocatable :: oldstate(:) !> checkpoint at each accepted step, size neq
    real(R8)     :: timeOld = 0._R8 !> time of oldstate [s]
    !> Time-accurate: the conserved state (x, M v, M (h + |v|^2/2)) and the step's start; npdot is then the number of
    !  particles of the parcel, mdot its mass M [kg], time its age (< 0: a free slot)
    real(R8)     :: taU(7) = 0._R8, taU0(7) = 0._R8
    real(R8), allocatable :: intE(:)     !> self velocity&temperature integral
    real(R8)     :: m         !> mass of the single self
    real(R8)     :: m0        !> initial mass (before mass sheddig due to breakup)
    real(R8)     :: n0 = 0._R8 !> number rate right after the last breakup event (KH-RT, model 4)
    real(R8)     :: d         !> diameter
    real(R8)     :: tp        !> temperature
    real(R8)     :: hp        !> entalpy
    real(R8)     :: mdot      !> mass flow rate of the self stream (stationary conditions)
    real(R8)     :: npdot     !> number of single particles flowing per unit time 
    real(R8)     :: npold
    real(R8)     :: npRef = -1._R8 !> the number rate of the scatter-marker rate npRef/dNscat; < 0: its own at entry
    real(R8)     :: time=0.   !> integration time (coordinate)
    real(R8)     :: Tstay     !> time spent within the cell
    real(R8)     :: deltaL    !> path length within the cell
    real(R8)     :: brkupVar(3) !> variables (breakup model dependent)
    real(R8)     :: angle = 0._R8 !> exit angle (bcDef out)
    real(R8)     :: Af    = 0._R8 !> exit face area (bcDef out)
    integer      :: exitCode = 0  !> boundary code of the exit face; 0 when the parcel ended inside the domain
    integer      :: exitCell(4) = 0 !> exit face cell [block,face,m,n] (bcDef exit branch); 0 with exitCode 0
    logical      :: lkFail = .false. !> an LK fixed point of this parcel's right-hand side was not bracketed
    real(R8)     :: vImp(3) = 0._R8 !> velocity at the exit crossing point (bcDef exit branch)
    real(R8)     :: xi0(3)      !> cartesian coordinates xi-eta-zeta
    integer      :: i(4)        !> index-based position (b,i,j,k)
    integer      :: iold(4)     !> old index-based position (b,i,j,k)
    integer      :: igas(3) = 0    !> index-based position in gas block (i,j,k); 0 = not located yet
    integer      :: igasOld(3) = 0 !> old index-based position in gas block (i,j,k)
    integer      :: exitFace = 0    !> geo cell exit face from solout; 0 if inside. Seeds findParticle tier-0
    integer      :: gasExitFace = 0 !> gas dual cell exit face from solout; 0 if inside. Seeds advanceGasCell tier-0
    logical      :: lost = .false.  !> locator lost (no cell owns p); cleared on findParticle success

    integer      :: iInj(4)   !> injection index-based position (b,i,j,k)
    real(R8)     :: pInj(3)   !> injection position
    real(R8)     :: vInj(3) = 1.0e30_R8 !> DB velocity request; >= threshold => gas velocity
    !> Pin-time capture restored by reset_state (tpInj/mdotInj stay 0 for BC streams).
    real(R8)     :: dInj    = 0._R8
    real(R8)     :: tpInj   = 0._R8
    real(R8)     :: mdotInj = 0._R8
    !> Own RNG stream state (seeded from rng_seed, famID, ID); samplers inside the OMP region draw from it.
    integer(I8)  :: rngState = 0_I8
    integer      :: fInj      !> injection face
    integer      :: Ninj      !> number of particle from the same cell
    integer      :: Ncell     !> number of integration loops in the same cell
    integer(I8)  :: ID        !> ID number (a breakup child's: childID of its parent's ID and its ordinal)
    integer(I8)  :: parentID = 0_I8   !> ID of the parcel that shed this one; 0 = injected
    integer      :: nShed = 0  !> block mode, steady: the children this parcel shed on the ranks it left (ordinal base)
    integer      :: handTo = 0 !> block mode, steady: the block whose rank continues it (stopped at its face); 0: none
    integer      :: mID       !> material ID number
    integer      :: gID       !> group ID number
    integer      :: famID     !> family ID number
    !> Logical switches
    logical      :: gone      !> in/out domain switch
    logical      :: wasin     !> t=0 in/out domain switch
    logical      :: varCp     !> ODE system switch for Cp=Cp(T)
    logical      :: varRho    !> ODE system switch for rho=rho(T)
    logical      :: varMup    !> ODE system switch for mup=mup(T)
    logical      :: varSig    !> ODE system switch for sigma=sigma(T)
    logical      :: varPsat   !> ODE system switch for pSat=pSat(T)
    logical      :: brkupEvent=.false. !> flag active when breakup model is of type "event"
    logical      :: newborn=.false.    !> a breakup child not yet integrated: its birth row is due
    logical      :: shedChild=.false.  !> a parcel shed by breakup (its scatter-marker phase from its ID's hash)
    !> ODE system configuration (set by assign_group2particle)
    integer      :: evapSelect  = 0    !> evaporation gas-side selector
    integer      :: brkupSelect = 0    !> breakup model selector
    !> Composable phase-change axes
    integer      :: liqSelect   = 0    !> liquid-side: 0 ITC, 1 P2T (parabolic profile)
    integer      :: intfSelect  = 0    !> interface:   0 VLE, 1 Langmuir-Knudsen
    integer      :: boilSelect  = 0    !> boiling:     0 clamp, 1 ZGR (Zuo-Gomes-Rutland above the boiling point)
    integer      :: combSelect  = 0    !> metal combustion: 0 off, 1 Beckstead, 2 direct
    integer      :: solidSelect = 0    !> solidification:   0 off, 1 supercool + recalescence
    integer      :: solidPhase  = 0    !> solidification phase: 0 liquid, 1 undercooled, 2 plateau, 3 solid
    real(R8)     :: fSolid      = 0._R8 !> frozen mass fraction, copy of stateVar(8) (models 6, 7)
    integer      :: model       = 1    !> RHS model (1-8)
    integer      :: neq         = 7    !> number of ODE equations
    integer      :: nOde        = 7    !> number of ODE state variables
    logical      :: bodyAccum = .false. !> body-force J/W accumulators present (only models 2,4,5,8 & srcBodyForce)
    !> Basic properties       (per-material, constant)
    real(R8)     :: cp        !> specific heat
    real(R8)     :: hOff = 0._R8 !> enthalpy datum of the table for cp=const: h(T) = cp*T + hOff
    real(R8)     :: rho       !> material density
    !> Breakup properties     (per-material, constant)
    real(R8)     :: sigma     !> particle surface tension (N/m)
    real(R8)     :: mup       !> particle dynamic viscosity
    !> Evaporation properties (per-material, constant)
    real(R8)     :: Mv         = 0._R8
    real(R8)     :: Lv         = 0._R8
    real(R8)     :: Tboil      = 0._R8
    real(R8)     :: cpv        = 0._R8
    real(R8)     :: Le         = 1._R8
    real(R8)     :: LvMvOverRu = 0._R8
    real(R8)     :: invTboil   = 0._R8
    !> Optional per-material properties; each is read only by the model that needs it.
    real(R8)     :: alphaE     = 1._R8  !> LK accommodation coefficient
    real(R8)     :: kLiq       = 0._R8  !> liquid thermal conductivity [W/m/K] (P2T)
    real(R8)     :: muLiq      = 0._R8  !> liquid viscosity [Pa s] (P2T, a material that does not break)
    real(R8)     :: Kburn      = 0._R8  !> Beckstead d^n rate constant
    real(R8)     :: nBurn      = 0._R8  !> Beckstead exponent
    real(R8)     :: betaPart   = 0._R8  !> heat-partition fraction of q-comb to the particle
    real(R8)     :: carryShare = 0._R8  !> share: the part of the carried material formed by the burning that stays on the drop
    real(R8)     :: carryYield = 0._R8  !> yield: the carried material formed per kg burnt
    real(R8)     :: carry0     = 0._R8  !> carried-0: the carried mass fraction of the injected particle (model 8)
    integer      :: carryLaw   = 0      !> the share kept: 0 the constant share, 1 Gallier et al. 2021's law
    real(R8)     :: Tign       = 0._R8  !> ignition temperature [K]
    real(R8)     :: Tmelt      = 2327._R8 !> melt temperature [K], default alumina (solidification)
    real(R8)     :: hFus       = 0._R8  !> heat of fusion [J/kg] (solidification)
    real(R8)     :: Tnuc       = 0._R8  !> nucleation temperature [K]; 0 => 0.8*Tmelt (solidification)
    real(R8)     :: cpSol      = 0._R8  !> solid specific heat [J/kg/K] (solidification)
    real(R8)     :: rhoSol     = 0._R8  !> solid density [kg/m3]; 0 => the liquid density (solidification)
    real(R8)     :: qComb      = 0._R8  !> heat of combustion [J/kg]
    real(R8)     :: dStop      = 0._R8  !> d-stop [m]: burning stops at this diameter; 0 = none
    real(R8)     :: dBurn      = 0._R8  !> d-burnout [m]: handed whole to the gas at this diameter; 0 = built-in
    real(R8)     :: emissivity = 0._R8  !> grey-body surface emissivity; 0 = no radiation
    !> The carried material (model 8): its density, heat capacity and enthalpy datum; the stretch c
    real(R8)     :: rhoCar     = 0._R8
    real(R8)     :: cpCar      = 0._R8
    real(R8)     :: hOffCar    = 0._R8
    real(R8)     :: cStretch   = 1._R8
  contains
    !> integration procedures
    procedure, pass(self) :: computeDs
    procedure, pass(self) :: computeDeltat
    procedure, pass(self) :: findParticle
    procedure, pass(self) :: connectedExit
    procedure, pass(self) :: findDualCell
    procedure, pass(self) :: advanceGasCell
    procedure, pass(self) :: updateCell
    procedure, pass(self) :: updatePart
    procedure, pass(self) :: initializeCell
    procedure, pass(self) :: initializePart
    procedure, pass(self) :: injectionDensity
    !> self properties computing
    procedure, pass(self) :: computeMass
    procedure, pass(self) :: injectionMass
    procedure, pass(self) :: carryInjMass
    procedure, pass(self) :: computeSource
    procedure, pass(self) :: resolveInjectionRate
    procedure, pass(self) :: dbInjectionFallback
    procedure, pass(self) :: injectionGasState
  end type obj_particle

contains

  !> Whether q lies past a wedge k-plane by more than sectorTol (false off a wedge).
  pure logical function outOfSector(q)
    real(R8), intent(in) :: q(3)
    outOfSector = axisym .and. (dot_product(q, sectorNorm(:,1)) > sectorTol .or. &
                                dot_product(q, sectorNorm(:,2)) > sectorTol)
  end function outOfSector

  !> Particle mass from density and diameter.
  subroutine computeMass(self,rhoTab)
    implicit none
    class(obj_particle), intent(inout) :: self
    real(R8),            intent(in)    :: rhoTab(:)

    if (self%varRho) self%rho = tableValue(rhoTab, Tmin, Tmax, self%Tp)
    self%m = pi/6._R8*self%rho*self%d**3._R8

  end subroutine computeMass


  !> The injection mass integrate takes: the injected diameter at the density (a table at the injection temperature),
  !  then the carried material at injection (model 8) or a frozen fraction at rho-solid (models 6, 7) in its place.
  subroutine injectionMass(self, rhoTab)
    implicit none
    class(obj_particle), intent(inout) :: self
    real(R8),            intent(in)    :: rhoTab(:)
    real(R8) :: f
    integer  :: phase

    call self%computeMass(rhoTab)
    f = 0._R8
    if ((self%model == 6 .or. self%model == 7) .and. self%rhoSol > 0._R8) &
      call solidPhaseAtInjection(self%tp, self%Tmelt, self%Tnuc, phase, f)
    if (self%model == 8 .and. self%carry0 > 0._R8) then
      self%m = self%carryInjMass()
    elseif (f > 0._R8) then
      self%m = pi/6._R8*self%d**3._R8/((1._R8 - f)/self%rho + f/self%rhoSol)
    endif

  end subroutine injectionMass


  !> The whole particle's mass at its diameter: its own and its carried material at the equal volume.
  pure function carryInjMass(self) result(m)
    implicit none
    class(obj_particle), intent(in) :: self
    real(R8) :: m

    m = pi/6._R8*self%d**3._R8/((1._R8 - self%carry0)/self%rho + self%carry0/self%rhoCar)

  end function carryInjMass


  !> The density at temperature T of the parcel's injection mass over its diameter, m/(pi/6 d^3) as injectionMass
  !  gives m: the material's (its table at T), or the mixture with the carried material at injection (model 8) or
  !  with a frozen fraction at rho-solid (models 6, 7).
  pure function injectionDensity(self, rhoTab, T) result(rho)
    implicit none
    class(obj_particle), intent(in) :: self
    real(R8),            intent(in) :: rhoTab(:), T
    real(R8) :: rho, f
    integer  :: phase

    rho = self%rho
    if (self%varRho) rho = tableValue(rhoTab, Tmin, Tmax, T)
    f = 0._R8
    if ((self%model == 6 .or. self%model == 7) .and. self%rhoSol > 0._R8) &
      call solidPhaseAtInjection(T, self%Tmelt, self%Tnuc, phase, f)
    if (self%model == 8 .and. self%carry0 > 0._R8) then
      rho = 1._R8/((1._R8 - self%carry0)/rho + self%carry0/self%rhoCar)
    elseif (f > 0._R8) then
      rho = 1._R8/((1._R8 - f)/rho + f/self%rhoSol)
    endif

  end function injectionDensity


  !> Number rate npdot = mdot/m of this stream without the geometric cell search (run on a
  !  throwaway copy); BC streams take mdot from their BC cell via initializePart.
  subroutine resolveInjectionRate(self, block, gasblock, rhoTab)
    implicit none
    class(obj_particle), intent(inout) :: self
    type(obj_block),     intent(in)    :: block(nb)
    type(obj_flowblock), intent(in)    :: gasblock(nb)
    real(R8),            intent(in)    :: rhoTab(:)
    real(R8) :: f
    integer  :: phase

    if (.not. all(self%iInj == [0,0,0,0])) then
      self%i = self%iInj
      call self%initializePart(block, gasblock, rhoTab)   ! mdot (and v,tp) from the BC cell; no search
    endif
    !> a frozen injection at rho-solid; a database stream without its temperature is valued liquid
    f = 0._R8
    if ((self%model == 6 .or. self%model == 7) .and. self%rhoSol > 0._R8 .and. self%tp > 0._R8) &
      call solidPhaseAtInjection(self%tp, self%Tmelt, self%Tnuc, phase, f)
    if (self%varRho) then
      !> a density table: integrate's mass at the injection temperature, unknown without one => skip
      self%npdot = 0._R8
      if (self%tp > 0._R8 .and. self%d > 0._R8) then
        call self%injectionMass(rhoTab)
        self%npdot = self%mdot / self%m
      endif
    elseif (self%rho > 0._R8 .and. self%d > 0._R8) then
      if ((self%model == 8 .and. self%carry0 > 0._R8) .or. f > 0._R8) then
        call self%injectionMass(rhoTab)
        self%npdot = self%mdot / self%m
      else
        self%npdot = self%mdot / (pi/6._R8 * self%rho * self%d**3)
      endif
    else
      self%npdot = 0._R8                            ! degenerate => skip
    endif
  end subroutine resolveInjectionRate


  !> A database stream's injection fallbacks: the gas velocity for a request >= threshold, the gas temperature for none
  !  -- the gas at the parcel's point: the cell's value at gas order 1; at gas order 2 (verts: the nodes of the dual
  !  cell holding the point, gas its node values) the interpolation the integration samples there, the same in every
  !  dual cell that holds a point on a face, an edge or a node.
  subroutine dbInjectionFallback(self, gas, iu, verts)
    use Lib_Equations, only: interp2ndOrder, sampleGas2D
    implicit none
    class(obj_particle), intent(inout) :: self
    real(R8),            intent(in)    :: gas(:,:)
    integer,             intent(in)    :: iu
    real(R8), optional,  intent(in)    :: verts(:,:)
    real(R8) :: g(size(gas,1)), xi(3)

    if (.not. (any(self%stateVar(4:6)>=threshold) .or. self%tp==0._R8)) return
    if (present(verts)) then
      if (size(verts,2) == 4) then
        call sampleGas2D(verts, gas, self%stateVar(1:3), size(gas,1), g)
      else
        xi = 0.5_R8
        call interp2ndOrder(verts, gas, self%stateVar(1:3), size(gas,1), xi, g)
      endif
    else
      g = gas(:,1)
    endif
    if (any(self%stateVar(4:6)>=threshold)) self%stateVar(4:6) = g(iu:iu+2)
    if (self%tp==0._R8) self%tp = g(iu+3)

  end subroutine dbInjectionFallback


  !> A database stream's injection gas state on a throwaway copy: integrate's cell search at pInj, then the fallbacks.
  subroutine injectionGasState(self, block, gasblock)
    implicit none
    class(obj_particle), intent(inout) :: self
    type(obj_block),     intent(in)    :: block(nb)
    type(obj_flowblock), intent(in)    :: gasblock(nb)
    integer, parameter :: iu = 2, ng = iu + 8       !> one species: integrate's gas layout
    real(R8), allocatable :: gas(:,:), verts(:,:)

    if (.not. (any(self%stateVar(4:6)>=threshold) .or. self%tp==0._R8)) return
    self%stateVar(1:3) = self%pInj
    self%i = 0
    if (.not. self%findParticle(block)) return
    if (ord2) then
      call self%findDualCell(gasblock(self%i(1)))
      if (mesh2D) then; allocate(gas(ng,4), verts(3,4)); else; allocate(gas(ng,8), verts(3,8)); endif
    else
      self%igas = self%i(2:4)
      allocate(gas(ng,1))
    endif
    call gasblock(self%i(1))%gasProperties(gas, self%igas, self%mID)
    if (ord2) then
      call gasblock(self%i(1))%getVertices(self%igas, verts, mesh2D)
      call self%dbInjectionFallback(gas, iu, verts)
    else
      call self%dbInjectionFallback(gas, iu)
    endif

  end subroutine injectionGasState

  !> Mass, momentum and energy flow rates of the stream at the current state.
  pure subroutine computeSource(self, M, P, E, hTab)
    implicit none
    class(obj_particle), intent(in)  :: self
    real(R8),            intent(out) :: M, P(3), E
    real(R8),            intent(in)  :: hTab(:)   !> the material's enthalpy table
    real(R8) :: v(3), normVel, enthalpy, mdot_inst

    v = self%stateVar(4:6); normVel = norm2(v)
    !> the mass handed to the gas is valued at the TABLE's enthalpy datum: the h state carries it,
    !  the T state (cp=const) needs cp*T + hOff (hOff = 0 for a relative table)
    enthalpy = self%stateVar(7)
    if (.not.self%varCp) enthalpy = self%cp*enthalpy + self%hOff
    !> solidification: the latent heat of fusion is part of the enthalpy
    if (self%solidSelect > 0 .and. self%varCp) then
      enthalpy = hSolidTab(self%stateVar(7), self%stateVar(8), self%solidPhase, hTab, self%cpSol, self%hFus, self%Tmelt)
    elseif (self%solidSelect > 0) then
      enthalpy = hSolid(self%stateVar(7), self%stateVar(8), self%solidPhase, self%cp, &
                        self%cpSol, self%hFus, self%Tmelt, self%hOff)
    endif
    !> model 8: the metal and its cap, each at its own heat capacity and datum
    if (self%model == 8) enthalpy = (self%stateVar(8)*(self%cp*self%stateVar(7) + self%hOff) +      &
                                     self%stateVar(9)*(self%cpCar*self%stateVar(7) + self%hOffCar)) / &
                                    (self%stateVar(8) + self%stateVar(9))
    select case (self%model)
    case (2,4,5,8); mdot_inst = self%npdot * self%m
    case default; mdot_inst = self%mdot
    end select
    M = mdot_inst
    P = mdot_inst*v
    E = mdot_inst*( enthalpy + 0.5_R8*normVel*normVel )

  end subroutine computeSource

  !> Injection velocity, temperature and mdot of a boundary-injected particle from its BC cell: the injection cell
  !  iInj on face fInj, whichever cell the search gave the injection point to (self%i is that cell when the point
  !  lies outside the injection cell by the containment test, and need not be on the face).
  !  The reference gas velocity, the one kV multiplies and whose direction the "normal" sentinel takes: on a 401/411
  !  inlet the gas velocity of the face, cell%uGasFace (coupled: the face state of the gas solver's inflow flux;
  !  standalone: the face value of the least-squares extrapolation that gives mdotGas); on a 402/403/413 inlet the
  !  gas velocity of the injection cell.
  !  A 411 (413) cell is a 401 (403) whose column 2 is the injection length delta: the parcel takes, in place of kV,
  !  the speed ratio a particle of its diameter released at rest reaches over delta by the drag law in the injection
  !  cell's gas (injectionSpeedRatio), U the reference gas speed. noRatio: that speed is not > 0 or not finite, the
  !  ratio is then 1 without a march (the limit U -> 0+). A ratio that is not finite at a finite gas speed > 0 is a
  !  defect: stop.
  subroutine initializePart(self,block,gasblock,rhoTab,noRatio)
    use IGLOO_data_block, only: obj_flowblock
    use IGLOO_Mod_MPI,    only: mpi_size_, region_fail, stop_text
    implicit none
    class(obj_particle), intent(inout) :: self
    type(obj_block),     intent(in)    :: block(nb)
    type(obj_flowblock), intent(in)    :: gasblock(nb)
    real(R8),            intent(in)    :: rhoTab(:)        !> the material's density table (a varying density)
    logical, optional,   intent(out)   :: noRatio
    real(R8) :: uRef(3), normVgas, dir(3)
    real(R8) :: krho, kV, alphap, betap, kT
    integer  :: b, i, j, k, f, m, n
    logical  :: dirIsNormal

    b = self%iInj(1); i = self%iInj(2); j = self%iInj(3); k = self%iInj(4); f = self%fInj
    call block(b)%ijk2fmn(i,j,k,f,m,n)
    if (present(noRatio)) noRatio = .false.
    if (m < 1 .or. n < 1) return

    associate(cell => block(b)%face(f)%cell(m,n), &
              prop => block(b)%face(f)%cell(m,n)%properties(self%famID,1:7))
    !> BC property columns: 1 krho (401/411) | gp (402/403/413); 2 kV (401/403) | |v| (402) | delta (411/413);
    !  3 alphap; 4 betap ("normal" sentinel > threshold); 5 kT (401/411) | Tp (402/403/413); 6 rp; 7 sigmap.
    krho   = prop(1)
    kV     = prop(2)
    alphap = prop(3)
    betap  = prop(4)
    kT     = prop(5)

    !> The reference gas velocity: of the face on a 401/411 inlet, of the injection cell otherwise.
    select case (cell%bcdef)
    case (401, 411); uRef = cell%uGasFace
    case default;    uRef = gasblock(b)%velocity(:,i,j,k)
    end select
    normVgas = norm2(uRef)

    !> Direction: the reference gas velocity for the "normal" sentinel, else explicit angles, else inward normal.
    dirIsNormal = (alphap > threshold) .or. (betap > threshold)
    if (dirIsNormal) then
      if (normVgas > toll) then
        dir = uRef/normVgas
      else
        dir = -cell%normal                            ! stagnant inlet fallback
      endif
    elseif (alphap /= 0._R8 .or. betap /= 0._R8) then
      dir = [cos(betap)*cos(alphap), cos(betap)*sin(alphap), sin(betap)]
    else
      dir = -cell%normal
    endif

    if (m+n /= 0) then
      select case (cell%bcdef)
      case (401, 411)
        self%tp            = kT * gasblock(b)%temperature(i,j,k)
        if (cell%bcdef == 411) call ratioOverDelta()
        self%stateVar(4:6) = kV * normVgas * dir
        ! mdot_p = krho'/Ninj * (mdotGas + G area): krho' = krho/(1 - krho_tot) (col 1) and G (col 10), krho_tot and
        ! G of the cell over every dispersed phase, as ATLAS writes them (the mixture rule)
        self%mdot = krho / self%Ninj * &
                    (abs(cell%mdotGas) + cell%properties(self%famID,10) * cell%area)
      case (402)
        ! Col 2 = absolute velocity_magnitude [m/s]; col 5 = absolute Tp [K]; col 1 = gp.
        self%stateVar(4:6) = kV * dir
        self%tp            = kT
        self%mdot          = krho * cell%area / self%Ninj
      case (403, 413)
        ! Col 2 = kV scaling (413: delta); col 5 = absolute Tp [K]; col 1 = gp.
        self%tp            = kT
        if (cell%bcdef == 413) call ratioOverDelta()
        self%stateVar(4:6) = kV * normVgas * dir
        self%mdot          = krho * cell%area / self%Ninj
      case default
        write(*,'(A)') ' [initializePart] Particle Initialization Failed'
        !> MPI: no stop inside the parallel loop; flag it and drop the parcel.
        if (mpi_size_ > 1) then
          call region_fail('[initializePart] Particle Initialization Failed')
          self%gone = .true.
          return
        endif
        error stop 1
      end select
    endif
    end associate

  contains

    !> kV becomes the speed ratio over delta (column 2) of a particle of the parcel's diameter, at the density its
    !  injection mass gives at the injection temperature, in the gas of the injection cell (i,j,k). A gas speed not
    !  > 0 or not finite: 1, no march, noRatio set. No finite ratio at a finite speed > 0: the inlet, the parcel and
    !  the gas state named, then the stop (MPI: flagged, the parcel dropped, every rank aborted after the loop).
    subroutine ratioOverDelta()
      character(len=400) :: msg
      real(R8) :: delta, rhoP
      delta = kV                                       !> column 2 of a 411/413 cell
      if (.not. (normVgas > 0._R8 .and. normVgas <= huge(normVgas))) then
        kV = 1._R8
        if (present(noRatio)) noRatio = .true.
        return
      endif
      rhoP = self%injectionDensity(rhoTab, self%tp)
      kV = injectionSpeedRatio(normVgas, delta, self%d, rhoP, sum(gasblock(b)%density(:,i,j,k)), &
                               gasblock(b)%mil(i,j,k), gasblock(b)%gam(i,j,k), gasblock(b)%R(i,j,k), &
                               gasblock(b)%temperature(i,j,k), self%tp, dragSelect)
      if (kV < 0._R8) then
        write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,ES12.5,A,ES12.5,A,ES12.5,A)') &
          'IGLOO: the speed ratio over delta is not finite: inlet ', block(b)%face(f)%cell(m,n)%bcdef, ' of block ', &
          b, ' face ', f, ' cell (', m, ',', n, '), family ', self%famID, ', parcel diameter ', self%d, &
          ' m, delta ', delta, ' m, gas speed ', normVgas, ' m/s'
        write(*,'(A)') ' [ERROR] '//trim(msg)
        write(*,'(A,4ES12.5,A,ES12.5)') '         gas density, viscosity, temperature, gamma ', &
          sum(gasblock(b)%density(:,i,j,k)), gasblock(b)%mil(i,j,k), gasblock(b)%temperature(i,j,k), &
          gasblock(b)%gam(i,j,k), '; particle density ', rhoP
        kV = 0._R8
        !> MPI: no stop inside the parallel loop; flag it and drop the parcel.
        if (mpi_size_ > 1) then
          call region_fail(trim(msg))
          self%gone = .true.
          return
        endif
        call stop_text(trim(msg))
      endif
    end subroutine ratioOverDelta

  end subroutine initializePart

  !> Resets the per-cell state (euler / body-force accumulators, checkpoint) at cell entry.
  pure subroutine initializeCell(self,eulerSwitch)
    implicit none
    class(obj_particle), intent(inout) :: self
    logical,             intent(in)    :: eulerSwitch

    self%iold  = self%i
    ! Eulerian field variables (zero at cell entry)
    if (eulerSwitch) then
      self%stateVar(self%nOde+1)          = 0._R8
      self%stateVar(self%nOde+2:self%neq) = 0._R8
    elseif (self%bodyAccum) then
      self%stateVar(self%neq-1:self%neq)  = 0._R8
    endif
    ! Save checkpoint for accepted-step tracking
    self%oldstate = self%stateVar
    self%timeOld  = self%time

  end subroutine initializeCell

  !> Refreshes the derived particle state (T, h when cp varies, mass, npdot, d, euler integrals) from stateVar.
  pure subroutine updatePart(self,rhoTab,hTab,eulerSwitch)
    use IGLOO_variables, only: sixOverPi, oneThird
    implicit none
    class(obj_particle), intent(inout) :: self
    real(R8),            intent(in)    :: rhoTab(:),hTab(:)
    logical,             intent(in)    :: eulerSwitch
    integer :: nE
    
    ! Temperature or enthalpy
    if (self%varCp .and. self%solidSelect == 0) then; self%hp = self%stateVar(7); self%Tp = comp_TfromTab(hTab,self%hp)
    else;                 self%tp = self%stateVar(7); endif
    ! Model-dependent physics state
    select case(self%model)
    case(2,5); self%m   = self%stateVar(8)
    case(3); self%npdot = self%stateVar(8)
             self%m     = self%mdot/self%npdot
    case(4); self%m     = self%stateVar(8)
             self%npdot = self%stateVar(9)
    case(6); self%fSolid = self%stateVar(8)
    case(7); self%fSolid = self%stateVar(8)
             self%npdot  = self%stateVar(9)
             self%m      = self%mdot/self%npdot
    case(8); self%m      = self%stateVar(8) + self%stateVar(9)
    end select
    if (self%model == 8) then
      !> the equal-volume sphere of its own and its carried material
      self%d = (sixOverPi*(self%stateVar(8)/self%rho + self%stateVar(9)/self%rhoCar))**oneThird
    elseif (self%model/=1 .or. self%varRho) then
      if (self%varRho) self%rho = tableValue(rhoTab, Tmin, Tmax, self%Tp)
      if (self%rhoSol > 0._R8) then
        self%d = solidDiameter(self%m, self%fSolid, self%rho, self%rhoSol)
      else
        self%d = (sixOverPi*self%m/self%rho)**oneThird
      endif
    endif

    if (eulerSwitch) then
      nE = self%neq; if (self%bodyAccum) nE = self%neq - 1   !> euler moments end at nE
      self%deltaL = self%stateVar(self%nOde+1)
      self%intE(1:(nE-self%nOde-1)) = self%stateVar(self%nOde+2:nE)
    endif

  end subroutine updatePart


  !> Locates the geometry cell containing the particle: seed block first, then every other block; only
  !  when no block holds it, the same search again with the bounding boxes widened by the cells'
  !  containment tolerance (a point on the domain's outer face, a few ulps outside).
  logical function findParticle (self,block)
    use IGLOO_data_block, only: obj_block
    implicit none
    class(obj_particle), intent(inout) :: self
    class(obj_block),    intent(in)    :: block(nb)
    integer  :: b, bseed, found(3), pass
    real(R8) :: p(3)

    findParticle = .false.
    p = self%stateVar(1:3)
    bseed = 0
    if (.not.all(self%i==[0,0,0,0])) bseed = self%i(1)

    do pass = 1, 2
      !> Seed block
      if (bseed > 0) then
        if (searchInBlock(block(bseed), p, self%i(2:4), self%exitFace, .false., &
                          self%oldstate(1:3), self%oldstate(4:6), found, pass == 2)) then
          self%i = [bseed,found]; self%wasin = .true.; self%lost = .false.; findParticle = .true.; return
        endif
      endif

      !> Fallback: every other block
      do b = 1, nb
        if (b == bseed) cycle
        if (searchInBlock(block(b), p, [0,0,0], 0, .false., &
                          self%oldstate(1:3), self%oldstate(4:6), found, pass == 2)) then
          self%i = [b,found]; self%wasin = .true.; self%lost = .false.; findParticle = .true.; return
        endif
      enddo
    enddo

  end function findParticle

  
  !> Advances self%igas to the gas dual cell containing the particle after a gas-cell crossing. When no dual cell
  !  of the block holds the point the indices stay, unless they are not indices of this block (never set, or those
  !  of another block): then the neighbourhood of the geometry cell is searched (findDualCell).
  subroutine advanceGasCell(self, gasblock)
    use IGLOO_data_block, only: obj_flowblock
    implicit none
    class(obj_particle), intent(inout) :: self
    type(obj_flowblock), intent(in)    :: gasblock
    integer  :: found(3)
    real(R8) :: p(3)

    self%igasOld = self%igas
    p = self%stateVar(1:3)
    if (searchInBlock(gasblock, p, self%igasOld, self%gasExitFace, .true., &
                      self%oldstate(1:3), self%oldstate(4:6), found, vel=self%stateVar(4:6))) then
      self%igas = found
    elseif (any(self%igas < 1) .or. self%igas(1) > gasblock%Nx + 1 .or. self%igas(2) > gasblock%Ny + 1 .or. &
            self%igas(3) > merge(1, gasblock%Nz + 1, mesh2D)) then
      call self%findDualCell(gasblock)
    else
      !> no dual cell holds p: it is past the outer faces of the outermost cells (outerWalk)
      if (outerWalk(gasblock, p, self%igasOld, found)) self%igas = found
    endif

  end subroutine advanceGasCell


  !> For a point p that no gas dual cell of the block holds: from cell seed, across the faces p lies outside of
  !  that have a cell beyond, to the cell p is outside of through outer faces only -- faces with no dual cell
  !  beyond, of an outermost cell. The outer dual faces can cut the block's own cells (a block interface oblique
  !  to a symmetry plane whose ghost nodes are mirror images; in 2D, the chord between the ghost nodes of a wall that
  !  turns toward the fluid): the parcel there is still the block's, and its gas is the outermost cell's sample past
  !  the face. False when five moves do not end.
  !  The two-triangle rule of isInsideHex12Fast; in 2D the edge rule of isPointInsideQuadrilateral (quadExitWithCell).
  logical function outerWalk(gasblock, p, seed, found)
    implicit none
    type(obj_flowblock), intent(in)  :: gasblock
    real(R8),            intent(in)  :: p(3)
    integer,             intent(in)  :: seed(3)
    integer,             intent(out) :: found(3)
    real(R8) :: verts(3,8), norms(3,2,6), cents(3,2,6), tol, d1, d2
    logical  :: degen(2,6)
    integer  :: c(3), hi(3), move, f, q, fin

    outerWalk = .false.; found = seed
    hi = [gasblock%Nx, gasblock%Ny, gasblock%Nz] + 1
    c = seed
    if (any(c < 1) .or. any(c > hi)) return
    do move = 1, 5
      if (mesh2D) then
        call gasblock%getVertices(c, verts(:,1:4), .true.)
        fin = quadExitWithCell(p, verts(:,1:4), c, hi, quadTol(verts(:,1:4)))
      else
        tol = 0._R8
        call gasblock%getVertices(c, verts, .false., norms, cents, degen, tol)
        fin = 0
        do f = 1, 6
          if (degen(1,f)) then
            d1 = 1._R8
            if (degen(2,f)) then; d2 = -1._R8
            else; d2 = dot_product(norms(:,2,f), p - cents(:,2,f)); endif
          else
            d1 = dot_product(norms(:,1,f), p - cents(:,1,f))
            if (degen(2,f)) then; d2 = 1._R8
            else; d2 = dot_product(norms(:,2,f), p - cents(:,2,f)); endif
          endif
          if (.not. (d1 > tol .and. d2 > tol)) cycle
          q = (f + 1)/2
          if (mod(f,2) == 1 .and. c(q) <= 1) cycle
          if (mod(f,2) == 0 .and. c(q) >= hi(q)) cycle
          fin = f
          exit
        enddo
      endif
      if (fin == 0) then
        found = c; outerWalk = .true.
        return
      endif
      q = (fin + 1)/2
      c(q) = c(q) + merge(-1, 1, mod(fin,2) == 1)
    enddo
  end function outerWalk


  !> Layered cell search on one block (geometry or gas dual): tier 0 the neighbour across `face`,
  !  tier 1 a +-1 box around `seed` plus a guided ray walk pold -> p, tier 2 a full sweep.
  logical function searchInBlock(blk, p, seed, face, gasMesh, pold, vold, found, widen, vel)
    use IGLOO_variables,  only: mesh2D
    use IGLOO_data_block, only: obj_block
    use IGLOO_bcBox,      only: checkBoundary
    implicit none
    class(obj_block), intent(in)  :: blk
    real(R8),         intent(in)  :: p(3)
    integer,          intent(in)  :: seed(3)
    integer,          intent(in)  :: face
    logical,          intent(in)  :: gasMesh
    real(R8),         intent(in)  :: pold(3), vold(3)   !> ray endpoints for the guided walk
    integer,          intent(out) :: found(3)
    logical, optional, intent(in) :: widen   !> bounding boxes widened by the containment tolerance
    real(R8), optional, intent(in) :: vel(3) !> gas mesh: the velocity of the face rule (ruleDualCell)
    real(R8) :: verts(3,8), bpad
    logical  :: wide
    real(R8) :: org(3), dir(3), ipoint(3)
    integer  :: hi(3), nv, ci, ii, cj, jj, ck, kk, imin, imax, jmin, jmax, kmin, kmax
    integer  :: fx, mm, nn, step, maxStep
    logical  :: planar, interior, lhit

    searchInBlock = .false.
    wide = .false.
    if (present(widen)) wide = widen
    !> Block bbox early-out (z ignored when mesh2D); widened, by a bound on every cell's hexTol.
    bpad = 0._R8
    if (wide .and. all(abs(blk%bbox) < 0.5_R8*huge(1._R8))) &
      bpad = reachTol(norm2(blk%bbox(:,2) - blk%bbox(:,1)), maxval(abs(blk%bbox)))
    if (p(1) < blk%bbox(1,1)-bpad .or. p(1) > blk%bbox(1,2)+bpad .or. &
        p(2) < blk%bbox(2,1)-bpad .or. p(2) > blk%bbox(2,2)+bpad) return
    if (.not.mesh2D) then
      if (p(3) < blk%bbox(3,1)-bpad .or. p(3) > blk%bbox(3,2)+bpad) return
    endif
    planar = gasMesh .and. mesh2D
    hi = [blk%Nx, blk%Ny, blk%Nz] + merge(1, 0, gasMesh)
    nv = merge(4, 8, planar)
    ii = 0; jj = 0; kk = 0

    !> Tier 0: the single neighbour across the crossed face (3D face convention 1..6).
    if (face > 0) then
      ci = seed(1); cj = seed(2); ck = seed(3)
      if (mesh2D) ck = 1
      select case(face)
      case(1); ci = ci-1; case(2); ci = ci+1; case(3); cj = cj-1
      case(4); cj = cj+1; case(5); ck = ck-1; case(6); ck = ck+1
      end select
      if (ci>=1 .and. ci<=hi(1) .and. cj>=1 .and. cj<=hi(2) .and. &
          (mesh2D .or. (ck>=1 .and. ck<=hi(3)))) then
        if (accept()) return
      endif
      ii = ci; jj = cj; kk = ck
    endif

    !> Tier 1: symmetric +-1 box around the seed cell.
    if (any(seed/=0)) then
      imin = max(1,seed(1)-1); imax = min(hi(1),seed(1)+1)
      jmin = max(1,seed(2)-1); jmax = min(hi(2),seed(2)+1)
      if (mesh2D) then; kmin = 1;                 kmax = 1
      else;             kmin = max(1,seed(3)-1);  kmax = min(hi(3),seed(3)+1); endif
      do ck = kmin, kmax
        do cj = jmin, jmax
          do ci = imin, imax
            if (ci==ii .and. cj==jj .and. ck==kk) cycle   ! tier-0 cell already tested
            if (accept()) return
          enddo
        enddo
      enddo

      !> Guided walk: ray-march pold -> p cell by cell, advancing the origin to each exit point.
        org = pold
        fx = 0   !> no face hint on the walk's first boundary check
        ci = seed(1); cj = seed(2); ck = seed(3); if (mesh2D) ck = 1
        maxStep = hi(1) + hi(2) + hi(3) + 2
        do step = 1, maxStep
          !> Stop the walk past the block bounds (the gas dual spans Nx+1).
          if (ci<1 .or. ci>hi(1) .or. cj<1 .or. cj>hi(2) .or. &
              (.not.mesh2D .and. (ck<1 .or. ck>hi(3)))) exit
          if (accept()) return
          call blk%getVertices([ci,cj,ck], verts(:,1:nv), planar)
          call checkBoundary(blk, verts, p, org, vold, ci,cj,ck, ipoint, fx, mm, nn, interior, lhit, planar)
          if (.not.interior) exit                 ! reached a block-boundary face
          dir = p - org
          if (norm2(dir) > eps) dir = dir/norm2(dir)
          org = ipoint + eps*dir                   ! step the origin into the neighbour cell
        enddo
    endif

    !> Tier 2: full sweep of this block (fallback).
    do ck = 1, merge(1, hi(3), mesh2D)
      do cj = 1, hi(2)
        do ci = 1, hi(1)
          if (accept()) return
        enddo
      enddo
    enddo

  contains

    !> Point-in-cell test for (ci,cj,ck) with a bbox pre-check (widened: by the cell's hexTol); records
    !  `found` on a hit.
    logical function accept()
      implicit none
      real(R8) :: pad
      logical  :: rule, held
      integer  :: c(3)
      accept = .false.
      call blk%getVertices([ci,cj,ck], verts(:,1:nv), planar)
      rule = gasMesh .and. present(vel)
      pad = 0._R8
      if (wide .and. nv == 8) pad = hexTol(verts)
      !> the face rule's band: a point on a face of the cell is the rule's
      if (rule) then
        if (planar) then; pad = quadTol(verts(:,1:4))
        else;             pad = hexTol(verts); endif
      endif
      if (p(1)<minval(verts(1,1:nv))-pad .or. p(1)>maxval(verts(1,1:nv))+pad .or. &
          p(2)<minval(verts(2,1:nv))-pad .or. p(2)>maxval(verts(2,1:nv))+pad) return
      if (.not.mesh2D) then
        if (p(3)<minval(verts(3,1:nv))-pad .or. p(3)>maxval(verts(3,1:nv))+pad) return
      endif
      if (rule) then
        call ruleDualCell(blk, p, vel, [ci,cj,ck], held, c, verts(:,1:nv))
        if (held) then
          found = c
          searchInBlock = .true.
          accept = .true.
        endif
        return
      endif
      if (isPointInsideCell(p, verts(:,1:nv), mesh2D)) then
        found = [ci,cj,ck]
        searchInBlock = .true.
        accept = .true.
      endif
    end function accept

  end function searchInBlock


  !> Relocates the particle after a cell crossing: the connected cell of a connected block face,
  !  the cell search, then boundary handling (periodic transport, BC definitions) with a flip-flop
  !  cycle breaker.
  subroutine updateCell(self,block,lookGas,reflected,wrapped,mirror,plane,shift,turned)
    use IGLOO_VectorModule, only: rotateVector
    implicit none
    class(obj_particle), intent(inout) :: self
    class(obj_block),    intent(in)    :: block(nb)
    logical, optional,   intent(in)    :: lookGas
    logical, optional,   intent(out)   :: reflected   !> a bcDef call of this relocation reflected the particle
    logical, optional,   intent(out)   :: wrapped     !> this relocation transported the particle through a 201 face
    logical, optional,   intent(in)    :: mirror      !> a reflection takes the mirror image of the end state (bcDef)
    real(R8), optional,  intent(out)   :: plane(6)    !> mirror: a point of the plane and its unit normal, else 0
    real(R8), optional,  intent(out)   :: shift(3)    !> the sum of this relocation's 201 transports, else 0
    real(R8), optional,  intent(out)   :: turned      !> wedge: the chord followed through the faces in order, turned with
                                                      !  its start at each wedge face; the sum of the turns, else 0
    real(R8), dimension(3) :: psave, p, v, pold, vold, intersectionPoint, vh, nm, tr
    real(R8)     :: vertices(3,8)
    real(R8)     :: told, s, d2   !> the chord's start time; a crossing's fraction of the chord; the chord's length squared
    integer      :: b, f, m, n, prevTry(4,2), ind(4), iold(4), loc(3), nWalk, walkCap
    logical      :: found, retry, noBC, gasGeo, refl, wrp, mirrorOn, adv
    real(R8)     :: p0(3), v0(3), az, rt
    integer      :: nTurn, iw(4), fIn
    logical      :: faceOrd, turnedNow, entered

    gasGeo = .false.   !> no declaration initializer: it would imply SAVE
    if (present(lookGas)) gasGeo = lookGas
    mirrorOn = .false.
    if (present(mirror)) mirrorOn = mirror
    if (present(reflected)) reflected = .false.
    if (present(wrapped)) wrapped = .false.
    if (present(plane)) plane = 0._R8
    if (present(shift)) shift = 0._R8
    faceOrd = present(turned) .and. axisym
    if (present(turned)) turned = 0._R8
    nTurn = 0; fIn = 0; turnedNow = .false.; entered = .false.

    if (.not. (gasGeo .or. (faceOrd .and. outOfSector(self%stateVar(1:3))))) then
      if (self%connectedExit(block, wrapped=wrp) == 1) then
        if (present(wrapped)) wrapped = wrp
        return
      endif
    endif
    if (.not. (faceOrd .and. outOfSector(self%stateVar(1:3)))) then
    if (self%findParticle(block)) then
      if (self%iold(1) > 0 .and. self%i(1) /= self%iold(1)) then
        !$OMP ATOMIC
        nSweepHit = nSweepHit + 1
      endif
      return
    endif
    endif

    !> Check over boundaries 
    if (gasGeo) then; iold = [self%iold(1), self%igasOld] 
                      ind  = [self%i   (1), self%igas   ]
    else;             iold = self%iold; ind = self%i; endif
    retry = .not.(all(iold==[0,0,0,0]))
    f = 0   !> no face hint on the first boundary check
    prevTry(:,1) = iold
    prevTry(:,2) = iold
    p    = self%stateVar(1:3); v    = self%stateVar(4:6)
    pold = self%oldstate(1:3); vold = self%oldstate(4:6)
    told = self%timeOld
    psave = p
    !> the faces a straight chord crosses, with a margin: the walk's cap
    nWalk = 0; walkCap = 8
    do b = 1, nb
      walkCap = walkCap + 2*(block(b)%Nx + block(b)%Ny + block(b)%Nz)
    enddo

    do while (retry)
      b = iold(1)
      associate(blk => block(b))
      call blk%getVertices(iold(2:4),vertices)
      call checkBoundary(blk,vertices,p,pold,vold,iold(2),iold(3),iold(4), &
                        intersectionPoint,f,m,n,noBC,found)
      !> a turned chord whose start lies outside the face it was turned onto (a sector plane of the mesh off the exact
      !  one) enters the cell through it: on from that crossing, velocity and time there
      entered = .false.
      if (fIn > 0) then
        if (.not. noBC .and. found .and. f == fIn) then
          tr = intersectionPoint
          if (norm2(p - tr) > minDist) tr = tr + minDist*(p - tr)/norm2(p - tr)
          d2 = dot_product(p - pold, p - pold)
          s = 0._R8
          if (d2 > 0._R8) s = max(0._R8, min(1._R8, dot_product(tr - pold, p - pold)/d2))
          vold = vold + s*(v - vold)
          told = told + s*(self%time - told)
          pold = tr
          entered = .true.; f = 0
        endif
        fIn = 0
      endif
      turnedNow = .false.
      if (.not.(gasGeo.or.noBC.or.entered)) then
        if (blk%face(f)%cell(m,n)%bcdef == 201) then
          !> Periodic: transport to the partner face and relocate; when no cell of the partner block holds p, the
          !  chord, transported, goes on from its crossing (below)
          tr = p
          call periodicTransport(block, blk%face(f)%cell(m,n), p, iold)
          tr = p - tr
          if (present(wrapped)) wrapped = .true.
          if (present(shift)) shift = shift + tr
          adv = .false.
          if (.not. (faceOrd .and. outOfSector(p))) adv = searchInBlock(block(iold(1)), p, iold(2:4), 0, .false., pold, &
                                                                        vold, loc)
          if (adv) then
            iold = [iold(1), loc]
            ind = iold; retry = .false.
          else
            pold = pold + tr; intersectionPoint = intersectionPoint + tr
          endif
        else
          p0 = p; v0 = v; iw = iold
          call bcDef(blk%face(f)%cell(m,n),vertices,pold,vold,  &
                      intersectionPoint,f,self%d,p,v,self%time,told,iold, &
                      self%angle,self%Af,found,self%gone,retry,refl,vHit=vh,mirror=mirror,mirrorNormal=nm)
          if (present(reflected)) reflected = reflected .or. refl
          if (present(plane) .and. refl .and. mirrorOn) plane = [blk%face(f)%cell(m,n)%center, nm]
          if (refl .and. cornerOn .and. .not. self%gone .and. .not. mirrorOn) &
            call cornerClear(blk, iold(2:4), f, vertices, p, self%d)
          !> face order on a wedge: past a wedge face the rest of the chord, its start the crossing set back inside
          !  (velocity and time there), turned with the end (bcDef) by the sector; the walk goes on in the same cell
          if (faceOrd .and. .not. (refl .or. self%gone) .and. blk%face(f)%cell(m,n)%bcdef == 200) then
            az = faceAzimuth(vertices, f, blk%face(f)%cell(m,n)%normal)
            if (.not. (abs(az) < huge(1._R8)) .or. (abs(az) > wedgeAzimTol .and. .not. found)) then
              self%lost = .true.; retry = .false.
            elseif (abs(az) > wedgeAzimTol) then
              rt = -sign(abs(delthe), az)
              nTurn = nTurn + 1
              turned = turned + rt
              tr = intersectionPoint
              if (norm2(p0 - tr) > minDist) tr = tr + minDist*(p0 - tr)/norm2(p0 - tr)
              d2 = dot_product(p0 - pold, p0 - pold)
              s = 0._R8
              if (d2 > 0._R8) s = max(0._R8, min(1._R8, dot_product(tr - pold, p0 - pold)/d2))
              vold = rotateVector(vold + s*(v0 - vold), axisDir, rt)
              told = told + s*(self%time - told)
              pold = rotateVector(tr, axisDir, rt)
              retry = .true.; turnedNow = .true.; fIn = 11 - f; f = 0; iold = iw
              !> past wedgeTurnCap turns (a straight chord sweeps less than pi) no cell holds p: lost
              if (nTurn > wedgeTurnCap) then
                self%lost = .true.; retry = .false.; turnedNow = .false.
              endif
            endif
          endif
          if (self%gone) then
            self%exitCode = blk%face(f)%cell(m,n)%bcdef
            self%exitCell = [b, f, m, n]
            self%vImp     = vh
          endif
          !> a rim: an unresolved connection (100) or a chimera face no donor holds the particle in
          if (self%gone .and. (blk%face(f)%cell(m,n)%bcdef == 100 .or. blk%face(f)%cell(m,n)%bcdef == 102)) then
            !$OMP ATOMIC
            nRimExit = nRimExit + 1
          endif
        endif
      endif
      !> past a face between two cells or a connection: the chord goes on from its crossing, set back into the next cell,
      !  its velocity and time interpolated there; the walk ends in a cell that holds p. A chord that went on cannot
      !  cycle (its start moves towards p): a cell met again (a periodic wrap) is no flip-flop, the cap ends it
      adv = turnedNow .or. entered
      if (turnedNow) then
        if (isPointInsideCell(p, vertices, mesh2D) .and. .not. outOfSector(p)) then
          ind = iold; retry = .false.
        endif
      elseif (retry .and. .not. (gasGeo .or. entered)) then
        d2 = dot_product(p - pold, p - pold)
        s = -1._R8
        if (found .and. d2 > minDist**2) s = dot_product(intersectionPoint - pold, p - pold)/d2
        if (s > 0._R8 .and. s < 1._R8) then
          if (faceOrd) s = min(1._R8, s + minDist/sqrt(d2))   !> the set-back start's velocity and time
          vold = vold + s*(v - vold)
          told = told + s*(self%time - told)
          pold = intersectionPoint + minDist*(p - pold)/sqrt(d2)
          adv = .true.
        endif
        call block(iold(1))%getVertices(iold(2:4), vertices)
        if (isPointInsideCell(p, vertices, mesh2D) .and. .not. (faceOrd .and. outOfSector(p))) then
          ind = iold; retry = .false.
        endif
      endif
      if (retry) then
        if (.not. (turnedNow .or. entered)) nWalk = nWalk + 1   !> a turn and its entry: the turn bound's
        if ((all(iold==prevTry(:,1)) .and. .not. adv) .or. nWalk > walkCap) then
          !> Flip-flop cycle, or a walk past its cap: no cell owns p; flag the particle lost.
          self%lost = .true.
          iold = prevTry(:,2)
          ind  = iold
          p = psave
          retry  = .false.
        else
          prevTry(:,1) = prevTry(:,2)
          prevTry(:,2) = iold
          psave = p
        endif
      endif
      end associate
    enddo
    self%stateVar(1:6) = [p,v]
    if (gasGeo) then; self%igasOld = iold(2:4); self%igas = ind(2:4)
    else;             self%iold    = iold;      self%i    = ind; endif

    if (.not.self%gone) then
      self%i = self%iold
      return
    endif

    if (.not.self%wasin) then
      self%gone = .true.
      return
    endif

  end subroutine updateCell


  !> After a step out of the current cell through a connected block face (101/103 with a partner
  !  cell, 201, 102), searches the connected cell first: the partner cell, the partner cell after the
  !  periodic transport, or the layer-1 donors by decreasing weight. 1 = found (self%i set), 0 = not
  !  such an exit, -1 = not found.
  integer function connectedExit(self, block, wrapped)
    implicit none
    class(obj_particle), intent(inout) :: self
    class(obj_block),    intent(in)    :: block(nb)
    logical, optional,   intent(out)   :: wrapped   !> the exit was a 201 transport
    real(R8) :: verts(3,8), p(3), pt(3), ipt(3)
    integer  :: b, m, n, f, ci, cj, ck, d, k, loc(3), partner(4)
    logical  :: noB, hit
    logical, allocatable :: tried(:)

    if (present(wrapped)) wrapped = .false.
    connectedExit = 0
    if (self%exitFace <= 0 .or. self%i(1) <= 0) return
    b = self%i(1)
    call block(b)%ijk2fmn(self%i(2), self%i(3), self%i(4), self%exitFace, m, n)
    if (m == 0) return
    if (.not. isConnected(block(b)%face(self%exitFace)%cell(m,n))) return
    p = self%stateVar(1:3)
    call block(b)%getVertices(self%i(2:4), verts)
    if (isPointInsideCell(p, verts, mesh2D)) return
    !> the crossing point of the step on the exit face
    ci = self%i(2); cj = self%i(3); ck = self%i(4)
    f = 0   !> no face hint
    call checkBoundary(block(b), verts, p, self%oldstate(1:3), self%oldstate(4:6), ci, cj, ck, ipt, f, m, n, noB, hit)
    if (noB) return
    associate(cell => block(b)%face(f)%cell(m,n))
    if (.not. isConnected(cell)) return
    connectedExit = -1
    select case (cell%bcdef)
    case (101, 103)
      if (searchInBlock(block(cell%connection(1)), p, cell%connection(2:4), 0, .false., &
                        ipt, self%oldstate(4:6), loc)) then
        self%i = [cell%connection(1), loc]
        self%wasin = .true.; self%lost = .false.
        connectedExit = 1
      endif
    case (201)
      !> the state the transport of the boundary pass leaves: cell and old cell the partner's
      pt = p
      call periodicTransport(block, cell, pt, partner)
      if (searchInBlock(block(partner(1)), pt, partner(2:4), 0, .false., &
                        self%oldstate(1:3), self%oldstate(4:6), loc)) then
        self%stateVar(1:3) = pt
        self%i = [partner(1), loc]
        self%iold = self%i
        connectedExit = 1
        if (present(wrapped)) wrapped = .true.
      endif
    case (102)
      allocate(tried(cell%chimN(1)))
      tried = .false.
      do k = 1, cell%chimN(1)
        d = maxloc(cell%chimW, dim=1, mask=.not.tried)
        tried(d) = .true.
        if (searchInBlock(block(cell%chimDonor(d,1)), p, cell%chimDonor(d,2:4), 0, .false., &
                          ipt, self%oldstate(4:6), loc)) then
          self%i = [cell%chimDonor(d,1), loc]
          self%wasin = .true.; self%lost = .false.
          connectedExit = 1
          exit
        endif
      enddo
    end select
    end associate
    if (connectedExit == 1) then
      !$OMP ATOMIC
      nConnHit = nConnHit + 1
    endif

  contains

    !> A connected facelet: 101/103 with a partner cell, 201, or 102.
    logical function isConnected(cell)
      type(obj_bc_cell), intent(in) :: cell
      select case (cell%bcdef)
      case (101, 103, 201); isConnected = cell%connection(1) > 0
      case (102);           isConnected = .true.
      case default;         isConnected = .false.
      end select
    end function isConnected

  end function connectedExit


  !> The face rule (docs: tracking/following.md) from dual cell c0 of blk for p moving with v. held: c0 holds p within
  !  its band. c: c0, or, when another cell may hold p (p near a face of c0 with a cell beyond), pickTie over every
  !  cell of the +-1 neighbourhood of c0 that holds p -- the same set from any of its cells, and so the same choice,
  !  unless two holders lie two indices apart (a degenerate cell) or c0 holds p farther than 1024 bands from its faces
  !  while another cell holds it too. Where v has no component across a face p lies on, the gas velocity at p decides next: the
  !  integration's interpolation in the lowest-index cell of the set (continuous across the faces).
  subroutine ruleDualCell(blk, p, v, c0, held, c, verts0)
    use IGLOO_variables,  only: mesh2D
    use IGLOO_data_block, only: obj_block, obj_flowblock
    use Lib_Equations,    only: interp2ndOrder, sampleGas2D
    implicit none
    class(obj_block), intent(in)  :: blk
    real(R8),         intent(in)  :: p(3), v(3)
    integer,          intent(in)  :: c0(3)
    logical,          intent(out) :: held
    integer,          intent(out) :: c(3)
    real(R8), optional, intent(in) :: verts0(:,:)   !> c0's nodes, when the caller has them
    integer, parameter :: NGV = 10   !> the rows gasProperties fills; the velocity is 2:4
    integer  :: hi(3), cand(3,27), n, nv, di, dj, dk, cc(3), m, m0, lo(3), up(3), e, mt, mt0, mtc(27)
    real(R8) :: verts(3,8), vc(3,8,27), dist(27), d, tolc, tolS, gn(NGV,8), gp(NGV), xi(3), vg(3)
    real(R8) :: d0, tolc0, tau, tau0, tauc(27), nt(3,6), nt0(3,6), ntc(3,6,27), v0(3,8)
    logical  :: near, nout, hc, notOut(27), tg, tang(27), notG(27), gasOn, nf(6), nout0, tg0

    c  = c0
    hi = [blk%Nx, blk%Ny, blk%Nz] + 1
    nv = merge(4, 8, mesh2D)
    if (present(verts0)) then; verts(:,1:nv) = verts0(:,1:nv)
    else; call blk%getVertices(c0, verts(:,1:nv), mesh2D); endif
    call dualTieState(p, v, c0, hi, verts(:,1:nv), mesh2D, held, near, nout0, d0, tolc0, tang=tg0, nearF=nf, &
                      tauOut=tau0, nTan=nt0, mTan=mt0)
    if (.not. (held .and. near)) return
    v0(:,1:nv) = verts(:,1:nv)
    !> only the neighbours across the faces p is near can hold it too
    lo = merge(-1, 0, nf(1:5:2)); up = merge(1, 0, nf(2:6:2))
    n = 0; tolS = 0._R8
    do dk = lo(3), up(3)
      do dj = lo(2), up(2)
        do di = lo(1), up(1)
          cc = c0 + [di, dj, dk]
          if (any(cc < 1) .or. any(cc > hi)) cycle
          if (all(cc == c0)) then
            !> c0's state from the call above
            hc = .true.; nout = nout0; d = d0; tolc = tolc0; tg = tg0; tau = tau0; mt = mt0; nt = nt0
            verts(:,1:nv) = v0(:,1:nv)
          else
            call blk%getVertices(cc, verts(:,1:nv), mesh2D)
            call dualTieState(p, v, cc, hi, verts(:,1:nv), mesh2D, hc, near, nout, d, tolc, tang=tg, &
                              tauOut=tau, nTan=nt, mTan=mt)
          endif
          if (.not. hc) cycle
          n = n + 1; cand(:,n) = cc; notOut(n) = nout; dist(n) = d; tolS = max(tolS, tolc); tang(n) = tg
          vc(:,1:nv,n) = verts(:,1:nv); tauc(n) = tau; mtc(n) = mt; ntc(:,1:mt,n) = nt(:,1:mt)
        end do
      end do
    end do
    gasOn = .false.
    if (n > 1) gasOn = any(tang(1:n))
    if (gasOn) then
      !> the lowest-index cell of the set (pickTie's level 3 over all of it)
      notG(1:n) = .true.
      c = pickTie(n, cand(:,1:n), notG(1:n), dist(1:n), huge(1._R8))
      m0 = findloc([(all(cand(:,m) == c), m = 1, n)], .true., dim=1)
      gasOn = .false.
      select type (blk)
      class is (obj_flowblock)
        call blk%gasProperties(gn(:,1:nv), cand(:,m0), 1)
        if (mesh2D) then
          call sampleGas2D(vc(:,1:4,m0), gn(:,1:4), p, NGV, gp)
        else
          xi = 0.5_R8
          call interp2ndOrder(vc(:,1:8,m0), gn(:,1:8), p, NGV, xi, gp)
        endif
        vg = gp(2:4); gasOn = .true.
      end select
    endif
    if (gasOn) then
      !> dualTieState's test of the gas velocity on the faces each cell found tangential
      do m = 1, n
        notG(m) = .true.
        do e = 1, mtc(m)
          if (dot_product(vg, ntc(:,e,m)) > tauc(m)*norm2(vg)*norm2(ntc(:,e,m))) notG(m) = .false.
        end do
      end do
      c = pickTie(n, cand(:,1:n), notOut(1:n), dist(1:n), tolS, notG(1:n))
    else
      c = pickTie(n, cand(:,1:n), notOut(1:n), dist(1:n), tolS)
    endif
  end subroutine ruleDualCell


  !> Locates the gas dual cell containing the particle in the one-cell neighbourhood of its geometry indices (of the
  !  dual cell seed, when given: a parcel born where its parent's geometry cell was not followed). When
  !  no candidate holds the point (next to an irregular edge of the block topology the dual cells of one block do not
  !  tile its cells), a second pass gives it to the candidate it lies least outside (cellOutDistance), so that igas
  !  always names a dual cell of this block; counted per sweep in nDualMiss. A point on a face of the cell found goes
  !  to the cell of the face rule (ruleDualCell).
  subroutine findDualCell(self, gasblock, found, vel, seed)
    use IGLOO_variables,  only: mesh2D
    use IGLOO_data_block, only: obj_block, obj_flowblock
    implicit none
    class(obj_particle), intent(inout) :: self
    type(obj_flowblock), intent(in)    :: gasblock
    logical, optional,   intent(out)   :: found   !> a candidate holds the point
    real(R8), optional,  intent(in)    :: vel(3)  !> the face rule's velocity (absent: the parcel's)
    integer,  optional,  intent(in)    :: seed(3) !> a dual cell whose neighbours are searched (absent: the geometry cell's)
    integer  :: b, i, j, k, imax, jmax, kmax, dk0, dkMax, di, dj, dk, ci, cj, ck, pass, best(3), c(3)
    real(R8) :: p(3), v(3), d, dBest
    logical  :: held
    real(R8), allocatable :: verts(:,:)

    b = self%i(1); i = self%i(2); j = self%i(3); k = self%i(4)
    dk0 = 0
    if (present(seed)) then
      i = seed(1); j = seed(2); k = seed(3); dk0 = -1
    endif
    p = self%stateVar(1:3)
    if (present(vel)) then; v = vel; else; v = self%stateVar(4:6); endif
    !> a stream still at the gas-velocity request (threshold) has no velocity yet: placed at rest
    if (any(v >= threshold)) v = 0._R8
    imax = gasblock%Nx + 1; jmax = gasblock%Ny + 1; kmax = gasblock%Nz + 1

    if (mesh2D) then; dkMax = 0; allocate(verts(3,4))
    else;             dkMax = 1; allocate(verts(3,8)); endif

    if (present(found)) found = .true.
    dBest = huge(1._R8); best = 0
    do pass = 1, 2
      do dk = merge(0, dk0, mesh2D), dkMax
        if (mesh2D) then; ck = 1
        else;             ck = k + dk
          if (ck < 1 .or. ck > kmax) cycle 
        endif

        do dj = -1, 1
          cj = j + dj
          if (cj < 1 .or. cj > jmax) cycle 

          do di = -1, 1
            ci = i + di
            if (ci < 1 .or. ci > imax) cycle 

            call gasblock%getVertices([ci, cj, ck], verts, mesh2D)
            if (pass == 1) then
              call ruleDualCell(gasblock, p, v, [ci, cj, ck], held, c, verts)
              if (held) then
                self%igas = c
                return
              endif
            else
              d = cellOutDistance(p, verts, mesh2D)
              if (d < dBest) then
                dBest = d; best = [ci, cj, ck]
              endif
            endif
          enddo
        enddo
      enddo
    enddo

    !> no candidate holds the point: the nearest one (the searched indices themselves for a point that is not finite)
    if (present(found)) found = .false.
    if (all(best > 0)) then
      self%igas = best
    else
      self%igas = [min(max(i, 1), imax), min(max(j, 1), jmax), merge(1, min(max(k, 1), kmax), mesh2D)]
    endif
    !$OMP ATOMIC
    nDualMiss = nDualMiss + 1

  end subroutine findDualCell


  !> Estimated residence time in the cell: distance to the exit face over the speed; a ray that meets no face of a
  !  hexahedron takes the cell's span (spanTime) instead.
    function computeDeltat (self, vertices, endPoint, miss, origin) result(dt)
    implicit none
    class(obj_particle), intent(in) :: self
    real(R8),            intent(in) :: vertices(:,:)
    real(R8), optional,  intent(in) :: endPoint(3)
    logical,  optional,  intent(out) :: miss   !> the ray met no face (edge in 2D) of the cell
    real(R8), optional,  intent(in) :: origin(3)   !> the ray's start (absent: the checkpoint position)
    real(R8)     :: dt, v(3), normVel
    logical      :: hit

    if (present(miss)) miss = .false.
    if (present(endPoint)) then
      v = endPoint - self%oldState(1:3)
    else
      v = self%oldState(4:6)
    endif
    normVel = norm2(v)
    if (normVel <= eps) then; dt = dtMax; return; endif

    v = v/normVel
    dt = max(abs(self%computeDs(vertices,v,hit,origin)), eps)/normVel
    if (.not. hit .and. size(vertices, 2) == 8) dt = spanTime(vertices, eps, normVel)
    if (present(miss)) miss = .not. hit

  end function computeDeltat

  !> Distance along `dir` from the checkpoint position to the cell's exit face (exit edge in 2D).
  function computeDs (self, vertices, dir, hit, origin) result(ds)
    implicit none
    class(obj_particle), intent(in) :: self
    real(R8),            intent(in) :: vertices(:,:), dir(3)
    logical, optional,   intent(out) :: hit   !> the ray met a face (edge in 2D)
    real(R8), optional,  intent(in)  :: origin(3)   !> the ray's start (absent: the checkpoint position)
    type(Ray_t)         :: ray
    type(Quadrilateral) :: face
    real(R8)     :: intersectionPoint(3)
    real(R8)     :: ds
    integer      :: f, f2, nv
    logical      :: intersect

    ds = 0d0
    ray%origin    = self%oldState(1:3)
    if (present(origin)) ray%origin = origin
    ray%direction = dir
    intersect = .false.
    f = 0
    nv = size(vertices, 2)
    if (nv == 4) then
      !> 2D: ray-edge intersection on 4 edges of quadrilateral
      do while (.not.intersect .and. f < 4)
        f = f + 1
        f2 = mod(f, 4) + 1
        intersect = intersectRaySegment2D(ray%origin, ray%direction, &
                                          vertices(:,f), vertices(:,f2), ds)
      enddo
    else
      !> 3D: ray-face intersection on 6 faces of hexahedron
      do while (.not.intersect .and. f < 6)
        f = f + 1
        face%vertices(:,1) = vertices(:,guide(f,1))
        face%vertices(:,2) = vertices(:,guide(f,2))
        face%vertices(:,3) = vertices(:,guide(f,3))
        face%vertices(:,4) = vertices(:,guide(f,4))
        intersect = intersectRayQuadrilateral(ray, face, intersectionPoint, ds)
      enddo
    endif
    if (present(hit)) hit = intersect

  end function computeDs

end module IGLOO_particles