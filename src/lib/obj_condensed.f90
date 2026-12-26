!> Material, group and shed-list types, the material -> group -> particle property hand-off, and the birth of a
!  parcel (a burnout residue, or a birth a coupler adds).
module IGLOO_data_phases
  use, intrinsic :: iso_fortran_env, only : R8 => real64, I8 => int64
  use IGLOO_particles
  implicit none
  private
  public :: birthParcel, childID, childGen, childGenCap

  !> The child-ID rule: a parent's children take the ordinals 1..CHILD_RADIX along its trajectory (the per-call shed
  !  cap, Lib_Integration's maxShed); a solve makes at most CHILD_GENS child generations (passes 1..CHILD_GENS+1).
  integer, parameter, public :: CHILD_RADIX = 1000, CHILD_GENS = 4
  !> The largest ID: an int64 (the particle files carry it whole, IGLOO_fmt's J)
  integer(I8), parameter :: ID_MAX = huge(1_I8)

  !> One shed child parcel (or born parcel: a burnout residue, a coupler's birth), held in a growable list (shedList).
  type, public:: obj_shed
    integer  :: ipos(4) = 0,      igas(3) = 0
    integer  :: pass = 0          !> a coupler's birth: its birth_pass (0: before the first)
    real(R8) :: pos(3)  = 0._R8,  vel(3)  = 0._R8
    real(R8) :: temp    = 0._R8,  diam    = 0._R8, npdot = 0._R8, time = 0._R8
    integer  :: phase   = 0       !> the parent's solidification phase at the shed
    integer(I8) :: parent = 0_I8  !> the shedding parcel's ID
    real(R8) :: mass    = 0._R8   !> a born parcel's mass per npdot: a residue's, what its parent carried; a birth's, its rate
    real(R8) :: npRef   = 0._R8   !> the parent's npRef: a breakup child keeps its parent's scatter-marker rate
  end type

  !> Growable shed list, one per parent index (reserve + double via move_alloc). Dummies take it
  !  intent(inout), never intent(out), which would deallocate the reserved capacity on entry.
  type, public:: shedList
    integer :: n = 0, capacity = 0
    type(obj_shed), allocatable :: item(:)
  contains
    procedure, pass(this), public :: reserve => shed_reserve
    procedure, pass(this), public :: push    => shed_push
  end type

  !> One injection site of a time-accurate run: a boundary face cell of an inlet, for one group
  type, public :: injSite
    integer  :: key(4)  = 0             !> the face cell (block, face, m, n)
    integer  :: cell(4) = 0             !> its injection cell (block, i, j, k)
    integer  :: code    = 0             !> its bc code (401-403, 411, 413)
    real(R8), allocatable :: pts(:,:)   !> its pinned points (3, P), in pinning order
    real(R8) :: pending = 0._R8         !> the mass not released yet [kg]
    real(R8) :: tLast   = 0._R8         !> the clock of its last release [s]
    integer  :: nReleased = 0           !> its releases so far
  end type injSite

  !> The site index of each face cell of one block face (0: none)
  type, public :: siteFace
    integer, allocatable :: s(:,:)
  end type siteFace

  type, public:: obj_group
    !> nInjected: pin-time census; nparticles: live count (children included).
    integer  :: nInjected = 0
    !> The group's ID counter: the largest parcel ID given (an ID is an identity, never a storage slot).
    integer(I8) :: lastID = 0
    !> Time-accurate sites: the k-th release (k from 0) of site s of the group's S is idBase + s + S k; idBase is
    !  lastID when the sites start (0, a population's largest ID, or a version-4 file's base)
    integer(I8) :: idBase = 0
    integer  :: mID, gID, famID, nparticles, childCounter=0
    integer  :: neq
    logical  :: cpVariable
    logical  :: rhoVariable
    real(R8) :: cp    !> specific heat (defined if cp=const)
    real(R8) :: hOff = 0._R8   !> enthalpy datum of the table for cp=const: h(T) = cp*T + hOff
    real(R8) :: rho   !> material density (defined if rho=const)
    !> Breakup properties (per-material, constant)
    character(len=50) :: brkupWord
    logical  :: brkupEvent=.false.
    logical  :: brkupEqOde=.false.
    logical  :: brkupHasChild=.false.
    integer  :: brkupSelect=0
    logical  :: sigVariable
    logical  :: mupVariable
    logical  :: klVariable  = .false.   !> k_l(T) from the Conductivity column (P2T)
    logical  :: epsVariable = .false.   !> eps(T) from the Emissivity column
    real(R8) :: mup   !> liquid material viscosity (defined if mup=const)
    real(R8) :: sigma !> liquid material surface tension (defined if sigma=const)
    real(R8), allocatable :: bp(:)        !> the breakup model's constants
    integer  :: bpMethod = 1              !> TAB product-size method
    real(R8) :: bpScale  = 1._R8          !> TAB product-size scale factor
    !> Evaporation properties (per-material, constant)
    character(len=50) :: evapWord
    integer  :: evapSelect=0
    !> Composable phase-change axes
    integer  :: liqSelect=0, intfSelect=0, boilSelect=0, combSelect=0, solidSelect=0
    logical  :: psatVariable=.false.
    real(R8) :: Mv         = 0._R8
    real(R8) :: Lv         = 0._R8
    real(R8) :: Tboil      = 0._R8
    real(R8) :: cpv        = 0._R8
    real(R8) :: Le         = 1._R8
    real(R8) :: LvMvOverRu = 0._R8
    real(R8) :: invTboil   = 0._R8
    logical  :: LvVariable = .false., cpvVariable = .false.  !> Lv(T), cpv(T) from the properties.dat columns
    !> Optional per-material properties; each is read only by the model that needs it.
    real(R8) :: alphaE = 1._R8, kLiq = 0._R8, muLiq = 0._R8
    real(R8) :: Kburn = 0._R8, nBurn = 0._R8, betaPart = 0._R8
    real(R8) :: carryShare = 0._R8, carryYield = 0._R8, carry0 = 0._R8   !> share, yield, carried-0
    integer  :: carryLaw = 0         !> the share kept: 0 the constant share, 1 Gallier et al. 2021's law
    real(R8) :: Tign = 0._R8, Tmelt = 2327._R8, hFus = 0._R8, Tnuc = 0._R8, cpSol = 0._R8
    real(R8) :: qComb = 0._R8
    real(R8) :: dStop = 0._R8        !> d-stop [m]: the residue, where a burning drop stops burning and stays; 0 = none
    real(R8) :: dBurn = 0._R8        !> d-burnout [m]: a burning drop this small is handed whole to the gas; 0 = built-in
    real(R8) :: rhoSol = 0._R8       !> solid density [kg/m3]; 0 = the liquid density
    real(R8) :: emissivity = 0._R8   !> grey-body surface emissivity; 0 = no radiation
    !> The carried material: its material line (0 = none), its density, heat capacity and enthalpy datum; the
    !  stretch c
    character(len=20) :: carriedName = ''
    integer  :: carriedID = 0
    real(R8) :: rhoCar = 0._R8, cpCar = 0._R8, hOffCar = 0._R8, cStretch = 1._R8
    !> The burnout residue: on, the residue diameter (0 = one per droplet), the ID offset of this group's residues
    !  in the carried material, one record list per parent index
    logical  :: resOn = .false.
    real(R8) :: dRes = 0._R8
    integer  :: resBase = 0
    type(shedList), allocatable :: resid(:)
    integer  :: nactive = 0
    type(obj_particle), allocatable :: particle(:)
    type(shedList),     allocatable :: shed(:)   !> one growable shed list per parent index
    !> Time-accurate: no free slot below freeHint; the sites in site order, their index per face; the release template
    integer :: freeHint = 1
    type(injSite),  allocatable :: site(:)
    type(siteFace), allocatable :: siteOf(:,:)
    type(obj_particle) :: injTmpl
  contains
    procedure, pass(self), public :: setup_particleODE
    procedure, pass(self), public :: assign_group2particle
  end type obj_group
  
  type, public :: obj_material
    character(len=20) :: matName
    integer           :: mID, ngroups
    logical           :: cpVariable=.false.
    logical           :: rhoVariable=.false.
    real(R8)          :: cp    !> specific heat                   (defined if cp=const)
    real(R8)          :: hOff = 0._R8       !> enthalpy datum of the table for cp=const: h(T) = cp*T + hOff
    character(len=8)  :: hDatum = 'relative' !> 'relative' (Enthalpy = cp*T) | 'absolute' (Enthalpy_abs)
    real(R8)          :: rho   !> material density                (defined if rho=const)
    !> Breakup properties (per-material, constant)
    character(len=50) :: brkupWord
    logical  :: brkupEvent=.false.
    logical  :: brkupEqOde=.false.
    logical  :: brkupHasChild=.false.
    integer  :: brkupSelect=0
    logical  :: sigVariable=.false.
    logical  :: mupVariable=.false.
    logical  :: klVariable=.false.    !> k_l(T) from the Conductivity column (P2T)
    logical  :: epsVariable=.false.   !> eps(T) from the Emissivity column
    real(R8) :: mup   = 0._R8 !> liquid material viscosity       (defined if mup=const)
    real(R8) :: sigma = 0._R8 !> liquid material surface tension (defined if sigma=const)
    real(R8), allocatable :: bp(:)        !> the breakup model's constants: the defaults, then those given
    integer  :: bpMethod = 1              !> TAB product-size method
    real(R8) :: bpScale  = 1._R8          !> TAB product-size scale factor
    !> Evaporation properties (per-material, constant)
    character(len=50) :: evapWord
    integer  :: evapSelect=0
    !> Composable phase-change axes
    integer  :: liqSelect=0, intfSelect=0, boilSelect=0, combSelect=0, solidSelect=0
    logical  :: psatVariable=.false.
    real(R8) :: Mv         = 0._R8
    real(R8) :: Lv         = 0._R8
    real(R8) :: Tboil      = 0._R8
    real(R8) :: pBoil      = 101325._R8  !> pressure at which Tboil is given [Pa]
    real(R8) :: cpv        = 0._R8
    real(R8) :: Le         = 1._R8
    real(R8) :: LvMvOverRu = 0._R8
    real(R8) :: invTboil   = 0._R8
    logical  :: LvVariable = .false., cpvVariable = .false.  !> Lv(T), cpv(T) from the properties.dat columns
    !> Optional per-material properties; each is read only by the model that needs it.
    real(R8) :: alphaE = 1._R8, kLiq = 0._R8, muLiq = 0._R8
    real(R8) :: Kburn = 0._R8, nBurn = 0._R8, betaPart = 0._R8
    real(R8) :: carryShare = 0._R8, carryYield = 0._R8, carry0 = 0._R8   !> share, yield, carried-0
    integer  :: carryLaw = 0         !> the share kept: 0 the constant share, 1 Gallier et al. 2021's law
    real(R8) :: Tign = 0._R8, Tmelt = 2327._R8, hFus = 0._R8, Tnuc = 0._R8, cpSol = 0._R8
    real(R8) :: qComb = 0._R8
    real(R8) :: dStop = 0._R8        !> d-stop [m]: the residue, where a burning drop stops burning and stays; 0 = none
    real(R8) :: dBurn = 0._R8        !> d-burnout [m]: a burning drop this small is handed whole to the gas; 0 = built-in
    real(R8) :: dGen = 0._R8         !> d-gen [m]: the diameter of the drops the mass this material generates is born
                                     !  with in a coupled phase (the coupler's; IGLOO only holds it); 0 = not given
    real(R8) :: Tburn = 0._R8        !> T-burn [K] (direct)
    logical  :: carryOn = .false.    !> [IGLOO-Physics] carry: its burning drops carry a material
    real(R8) :: rhoSol = 0._R8       !> rho-solid [kg/m3]; 0 = the liquid density
    real(R8) :: emissivity = 0._R8   !> emissivity; 0 = no radiation
    !> The carried material: its name and line (0 = none), its density, heat capacity and datum; the stretch c.
    !  bornOnly: a line with no injection groups, whose parcels are all born (burnout residues, the parent's births)
    character(len=20) :: carriedName = ''
    integer  :: carriedID = 0
    logical  :: bornOnly = .false.
    real(R8) :: rhoCar = 0._R8, cpCar = 0._R8, hOffCar = 0._R8, cStretch = 1._R8
    !> The burnout residue: the carried material becomes a parcel of its own (residue = on), at d-residue (0 = one per
    !  droplet)
    logical  :: resOn = .false.
    real(R8) :: dRes = 0._R8
    !> A born-only line: the births a coupler adds (add_birth_rate), one stream each, kept until it clears them; the
    !  ID of the first is birthBase + 1 (after every residue's)
    type(shedList) :: births
    integer        :: birthBase = 0
    !> Time-accurate: what its sites released, mass [kg], momentum [kg m/s], energy M (h + |v|^2/2) [J] at release
    real(R8) :: relMass = 0._R8, relMom(3) = 0._R8, relEn = 0._R8
    !> sub-objects
    type(obj_group), allocatable :: group(:)
    !> Thermodynamic tables (defined if variable properties)
    real(R8), dimension(:), allocatable :: hTab, cpTab, rhoTab, sigTab, mupTab, psatTab, LvTab, cpvTab, klTab, epsTab
  contains
    procedure, pass(self), public :: assign_material2group
  end type obj_material

contains

  !> The ID of the o-th child (1..CHILD_RADIX) of the parcel with ID `parent` in a group of n0 pinned parcels:
  !  generation g's parents P in (B(g), B(g+1)] give B(g+1) + (P - B(g) - 1) CHILD_RADIX + o, with B(0) = 0 and
  !  B(g+1) = B(g) + n0 CHILD_RADIX**g. Unique in the group, ascending in (generation, parent, o), local to the parent.
  !  A group without pinned parcels has no band: -1, never an ID.
  pure function childID(n0, parent, o) result(id)
    integer,     intent(in) :: n0, o
    integer(I8), intent(in) :: parent
    integer(I8) :: id, lo, hi, s
    id = -1_I8
    if (n0 < 1) return
    lo = 0_I8; s = int(n0, I8); hi = s
    do while (parent > hi)
      lo = hi; s = s*int(CHILD_RADIX, I8); hi = hi + s
    enddo
    id = hi + (parent - lo - 1_I8)*int(CHILD_RADIX, I8) + int(o, I8)
  end function childID


  !> The generation of ID id in a group of n0 pinned parcels (0: pinned), at most CHILD_GENS.
  pure integer function childGen(n0, id) result(g)
    integer,     intent(in) :: n0
    integer(I8), intent(in) :: id
    integer(I8) :: hi, s
    g = 0; s = int(n0, I8); hi = s
    do while (id > hi .and. g < CHILD_GENS)
      s = s*int(CHILD_RADIX, I8); hi = hi + s; g = g + 1
    enddo
  end function childGen


  !> The deepest child generation whose IDs all fit an int64 for a group of n0 pinned parcels (CHILD_GENS up to
  !  n0 = 9214148, 3 for any larger default integer).
  pure integer function childGenCap(n0) result(gcap)
    integer, intent(in) :: n0
    integer(I8) :: top, s
    integer :: g
    gcap = 0; top = int(n0, I8); s = int(n0, I8)
    do g = 1, CHILD_GENS
      if (s > (ID_MAX - top)/int(CHILD_RADIX, I8)) exit
      s = s*int(CHILD_RADIX, I8); top = top + s
      gcap = g
    enddo
  end function childGenCap


  !> A born parcel from its record: the record's position, velocity, temperature, time and cell locators; at the
  !  diameter dBirth with the record's mass flow npdot*mass kept, or (dBirth = 0) one parcel per record with its
  !  mass; a freezing material's parcel liquid at or above T-melt, else undercooled, f = 0; its birth row due. kid
  !  holds its group's properties (assign_group2particle) and state arrays (setup_particleODE).
  subroutine birthParcel(kid, rec, id, dBirth, hTab, rhoTab)
    use IGLOO_variables,          only: eulerSwitch, pi
    use IGLOO_Lib_Statistics,     only: rngSeedFor
    use IGLOO_Lib_Solidification, only: phLiquid, phUndercooled
    use IGLOO_Lib_Properties,     only: lookupTab, tableValue, Tmin, Tmax
    implicit none
    type(obj_particle), intent(inout) :: kid
    type(obj_shed),     intent(in)    :: rec
    integer(I8),        intent(in)    :: id
    real(R8),           intent(in)    :: dBirth
    real(R8),           intent(in)    :: hTab(:), rhoTab(:)

    kid%ID            = id
    kid%parentID      = rec%parent
    kid%rngState      = rngSeedFor(kid%famID, id)
    kid%stateVar(1:3) = rec%pos
    kid%stateVar(4:6) = rec%vel
    kid%tp            = rec%temp
    kid%time          = rec%time
    kid%i       = rec%ipos
    kid%igas    = rec%igas
    kid%igasOld = rec%igas
    kid%xi0     = 0.5_R8
    kid%Ncell = 0; kid%gone = .false.; kid%wasin = .false.; kid%lost = .false.
    kid%angle = 0._R8; kid%exitCode = 0; kid%exitCell = 0
    if (kid%varRho) kid%rho = tableValue(rhoTab, Tmin, Tmax, kid%tp)
    if (dBirth > 0._R8) then
      kid%d     = dBirth
      kid%m     = pi/6._R8*kid%rho*dBirth**3
      kid%npdot = rec%npdot*rec%mass/kid%m
    else
      kid%m     = rec%mass
      kid%d     = (6._R8*kid%m/(pi*kid%rho))**(1._R8/3._R8)
      kid%npdot = rec%npdot
    endif
    kid%mdot  = kid%npdot*kid%m
    kid%m0    = kid%m
    kid%npold = kid%npdot
    kid%n0    = kid%npdot
    kid%npRef = -1._R8   !> its own number rate at entry, against its material's quantum
    !> the temperature slot holds the enthalpy where cp varies (no solidification)
    if (kid%varCp .and. kid%solidSelect == 0) then
      kid%stateVar(7) = lookupTab(hTab, kid%tp)
    else
      kid%stateVar(7) = kid%tp
    endif
    select case (kid%model)
    case (2, 5);  kid%stateVar(8) = kid%m
    case (3);     kid%stateVar(8) = kid%npdot
    case (4);     kid%stateVar(8) = kid%m; kid%stateVar(9) = kid%npdot
    case (6, 7)
      kid%solidPhase  = merge(phLiquid, phUndercooled, kid%tp >= kid%Tmelt)
      kid%fSolid      = 0._R8
      kid%stateVar(8) = 0._R8
      if (kid%model == 7) kid%stateVar(9) = kid%npdot
    case (8);     kid%stateVar(8) = kid%m; kid%stateVar(9) = 0._R8
    end select
    if (eulerSwitch)   kid%stateVar(kid%nOde+1:kid%neq) = 0._R8
    if (kid%bodyAccum) kid%stateVar(kid%neq-1 :kid%neq) = 0._R8
    kid%oldState = kid%stateVar
    kid%newborn  = .true.
    kid%shedChild = .false.

  end subroutine birthParcel

  !> Grow the backing store to at least `newcap`, preserving the live entries. Never shrinks.
  subroutine shed_reserve(this,newcap)
    implicit none
    class(shedList), intent(inout) :: this
    integer,         intent(in)    :: newcap
    type(obj_shed), allocatable :: tmp(:)

    if (newcap <= this%capacity) return
    allocate(tmp(newcap))
    if (this%n > 0) tmp(1:this%n) = this%item(1:this%n)
    call move_alloc(tmp,this%item)
    this%capacity = newcap

  end subroutine shed_reserve

  !> Append one shed record, doubling the capacity when full.
  subroutine shed_push(this,rec)
    implicit none
    class(shedList), intent(inout) :: this
    type(obj_shed),  intent(in)    :: rec

    if (this%n == this%capacity) then
      if (this%capacity == 0) then; call this%reserve(4)
      else;                         call this%reserve(2*this%capacity); endif
    endif
    this%n = this%n + 1
    this%item(this%n) = rec

  end subroutine shed_push


  !> Copies the material-level properties and model selections into each group.
  pure subroutine assign_material2group(self)
    implicit none
    class(obj_material), intent(inout) :: self
    integer :: i

    do i = 1, self%ngroups
      associate(gr => self%group(i))
      gr%mID = self%mID
      gr%cpVariable  = self%cpVariable
      gr%rhoVariable = self%rhoVariable
      if (.not.self%cpVariable ) gr%cp    = self%cp
      gr%hOff = self%hOff
      if (.not.self%rhoVariable) gr%rho   = self%rho
      !> Breakup properties
      !> the liquid viscosity table of a breaking or P2T material
      if (self%brkupSelect > 0 .or. self%liqSelect > 0) gr%mupVariable = self%mupVariable
      if (self%brkupSelect > 0) then
        gr%brkupWord   = self%brkupWord
        gr%brkupSelect   = self%brkupSelect
        gr%brkupEvent    = self%brkupEvent
        gr%brkupEqOde    = self%brkupEqOde
        gr%brkupHasChild = self%brkupHasChild
        gr%sigVariable = self%sigVariable
        if (.not.self%mupVariable) gr%mup   = self%mup
        if (.not.self%sigVariable) gr%sigma = self%sigma
        if (allocated(self%bp)) gr%bp = self%bp
        gr%bpMethod = self%bpMethod
        gr%bpScale  = self%bpScale
      endif
      !> Evaporation properties
      if (self%evapSelect > 0) then
        gr%evapWord     = self%evapWord
        gr%evapSelect   = self%evapSelect
        gr%psatVariable = self%psatVariable
        gr%LvVariable   = self%LvVariable
        gr%cpvVariable  = self%cpvVariable
        gr%Mv           = self%Mv
        gr%Lv           = self%Lv
        gr%Tboil        = self%Tboil
        gr%cpv          = self%cpv
        gr%Le           = self%Le
        gr%LvMvOverRu   = self%LvMvOverRu
        gr%invTboil     = self%invTboil
        gr%alphaE = self%alphaE; gr%kLiq = self%kLiq; gr%muLiq = self%muLiq
      endif
      !> Composable axes + metal properties
      gr%liqSelect  = self%liqSelect;  gr%intfSelect  = self%intfSelect
      gr%boilSelect = self%boilSelect; gr%combSelect  = self%combSelect
      gr%solidSelect= self%solidSelect
      if (self%combSelect > 0 .or. self%solidSelect > 0) then
        gr%Kburn = self%Kburn; gr%nBurn = self%nBurn
        gr%betaPart = self%betaPart; gr%carryShare = self%carryShare; gr%carry0 = self%carry0; gr%Tign = self%Tign
        gr%carryLaw = self%carryLaw; gr%carryYield = self%carryYield
        gr%Tmelt = self%Tmelt; gr%hFus = self%hFus; gr%Tnuc = self%Tnuc; gr%cpSol = self%cpSol
        gr%qComb = self%qComb
        gr%dStop = self%dStop; gr%dBurn = self%dBurn
      endif
      if (self%combSelect == 2) then
        gr%Lv = self%Lv; gr%Tboil = self%Tboil
      endif
      if (self%solidSelect > 0) gr%rhoSol = self%rhoSol
      gr%emissivity = self%emissivity
      gr%klVariable = self%klVariable; gr%epsVariable = self%epsVariable
      gr%carriedName = self%carriedName; gr%carriedID = self%carriedID
      gr%rhoCar = self%rhoCar; gr%cpCar = self%cpCar; gr%hOffCar = self%hOffCar; gr%cStretch = self%cStretch
      gr%resOn = self%resOn; gr%dRes = self%dRes
      end associate
    enddo

  end subroutine assign_material2group

  !> Sets the group's ODE model and system size and sizes each particle's state arrays
  !  (over rangeStart:rangeEnd when given).
  subroutine setup_particleODE(self,rangeStart,rangeEnd)
    use IGLOO_variables,  only: eulerSwitch, srcBodyForce
    use Lib_RHS,          only: determineModel, computeNeq, computeNode, setupRHS
    implicit none
    class(obj_group),  intent(inout) :: self
    integer, optional, intent(in)    :: rangeStart, rangeEnd
    integer :: i, start, end, mdl, nBase, nBrk, nEvap, nAux, nAuxSt, nEvV, nOde
    logical :: propFlags(7), mdotSwitch
    real(R8) :: bp_empty(0)

    if (present(rangeStart).and.present(rangeEnd)) then
      start = rangeStart
      end   = rangeEnd
    else
      start = 1
      end   = self%nparticles
    endif

    mdotSwitch = (self%evapSelect > 0)
    mdl = determineModel(mdotSwitch, self%brkupEqOde, self%combSelect, self%solidSelect, &
                         carry=self%carryShare > 0._R8 .or. self%carryLaw > 0)
    self%neq  = computeNeq(mdl, eulerSwitch, srcBodyForce)
    !> Build fixed-size propFlags: [varCp, varRho, varSig, varMup, varPsat, varLv, varCpv]
    propFlags = [self%cpVariable, self%rhoVariable, .false., .false., .false., .false., .false.]
    if (self%evapSelect > 0) propFlags(6:7) = [self%LvVariable, self%cpvVariable]
    if (self%brkupSelect > 0) then
      propFlags(3) = self%sigVariable
      propFlags(4) = self%mupVariable
    elseif (self%liqSelect > 0) then
      propFlags(4) = self%mupVariable   !> P2T's liquid viscosity table; no aux slot moves
    endif
    if (self%evapSelect > 0) propFlags(5) = self%psatVariable
    if (self%brkupSelect > 0) then
      call setupRHS(mdl, self%brkupSelect, self%evapSelect, self%liqSelect, self%intfSelect, &
                    self%boilSelect, self%combSelect, propFlags, &
                    self%bp, self%bpMethod, self%bpScale, nAux, nAuxSt, nEvV, &
                    radiation=self%emissivity > 0._R8 .or. self%epsVariable, solidDensity=self%rhoSol > 0._R8)
    else
      call setupRHS(mdl, self%brkupSelect, self%evapSelect, self%liqSelect, self%intfSelect, &
                    self%boilSelect, self%combSelect, propFlags, &
                    bp_empty, 1, 1._R8, nAux, nAuxSt, nEvV, &
                    radiation=self%emissivity > 0._R8 .or. self%epsVariable, solidDensity=self%rhoSol > 0._R8)
    endif

    nOde = computeNode(mdl)
    do i = start, end
      associate(part => self%particle(i))
      !> State arrays are re-sized whenever neq changes between calls: the physical slots kept, the slots after them
      !  (moments and accumulators, zeroed at every cell entry) zeroed
      call resizeKeep(part%stateVar, self%neq, nOde)
      call resizeKeep(part%oldState, self%neq, nOde)
      if (eulerSwitch) then
        select case(mdl)
        case(2,5,8);  call sizeTo(part%intE, 5)
        case(3,4,7);  call sizeTo(part%intE, 6)
        case default; call sizeTo(part%intE, 4)
        end select
      endif
      part%model = mdl
      part%neq   = self%neq
      part%nOde  = nOde
      part%bodyAccum   = srcBodyForce .and. (mdl==2 .or. mdl==4 .or. mdl==5 .or. mdl==8)
      part%evapSelect  = self%evapSelect
      part%brkupSelect = self%brkupSelect
      end associate
    enddo

  contains

    !> Allocates `arr` with exactly `n` elements, reallocating on a size change (contents not kept, a new array zero).
    pure subroutine sizeTo(arr, n)
      implicit none
      real(R8), allocatable, intent(inout) :: arr(:)
      integer,               intent(in)    :: n

      if (allocated(arr)) then
        if (size(arr) == n) return
        deallocate(arr)
      endif
      allocate(arr(n), source=0._R8)

    end subroutine sizeTo

    !> Allocates `arr` with exactly `n` elements; on a size change its first min(size, nKeep, n) values kept, the rest
    !  zero.
    pure subroutine resizeKeep(arr, n, nKeep)
      implicit none
      real(R8), allocatable, intent(inout) :: arr(:)
      integer,               intent(in)    :: n, nKeep
      real(R8), allocatable :: tmp(:)
      integer :: k

      if (allocated(arr)) then
        if (size(arr) == n) return
        k = min(size(arr), nKeep, n)
        allocate(tmp(n), source=0._R8)
        tmp(1:k) = arr(1:k)
        call move_alloc(tmp, arr)
      else
        allocate(arr(n), source=0._R8)
      endif

    end subroutine resizeKeep

  end subroutine setup_particleODE

  !> Copies the group-level properties and model selections into each particle
  !  (over rangeStart:rangeEnd when given).
  pure subroutine assign_group2particle(self,rangeStart,rangeEnd)
    implicit none
    class(obj_group),  intent(inout) :: self
    integer, optional, intent(in)    :: rangeStart, rangeEnd
    integer :: i, start, end

    if (present(rangeStart).and.present(rangeEnd)) then
      start = rangeStart
      end   = rangeEnd
    else
      start = 1
      end   = self%nparticles
    endif

    do i = start, end
      associate(part => self%particle(i))
      part%mID    = self%mID
      part%gID    = self%gID
      part%famID  = self%famID
      part%varCp  = .true.
      if (.not.self%cpVariable) then
        part%cp    = self%cp
        part%varCp = .false.
      endif
      part%hOff = self%hOff
      part%varRho = .true.
      if (.not.self%rhoVariable) then
        part%rho    = self%rho
        part%varRho = .false.
      endif
      !> Breakup properties
      part%brkupSelect = self%brkupSelect
      part%brkupEvent  = self%brkupEvent
      if (self%brkupSelect > 0) then
        part%varSig = .true.
        if (.not.self%sigVariable) then
          part%sigma  = self%sigma
          part%varSig = .false.
        endif
        part%varMup = .true.
        if (.not.self%mupVariable) then
          part%mup    = self%mup
          part%varMup = .false.
        endif
        part%brkupVar = 0._R8
      endif
      !> Evaporation properties
      part%evapSelect = self%evapSelect
      if (self%evapSelect > 0) then
        part%varPsat = self%psatVariable
        part%Mv           = self%Mv
        part%Lv           = self%Lv
        part%Tboil        = self%Tboil
        part%cpv          = self%cpv
        part%Le           = self%Le
        part%LvMvOverRu   = self%LvMvOverRu
        part%invTboil     = self%invTboil
        part%alphaE = self%alphaE; part%kLiq = self%kLiq; part%muLiq = self%muLiq
      endif
      !> Composable axes + metal properties
      part%liqSelect  = self%liqSelect;  part%intfSelect = self%intfSelect
      part%boilSelect = self%boilSelect; part%combSelect = self%combSelect
      part%solidSelect= self%solidSelect
      if (self%combSelect > 0 .or. self%solidSelect > 0) then
        part%Kburn = self%Kburn; part%nBurn = self%nBurn
        part%betaPart = self%betaPart; part%carryShare = self%carryShare; part%carry0 = self%carry0; part%Tign = self%Tign
        part%carryLaw = self%carryLaw; part%carryYield = self%carryYield
        part%Tmelt = self%Tmelt; part%hFus = self%hFus; part%Tnuc = self%Tnuc; part%cpSol = self%cpSol
        part%qComb = self%qComb
        part%dStop = self%dStop; part%dBurn = self%dBurn
      endif
      if (self%combSelect == 2) then
        part%Lv = self%Lv; part%Tboil = self%Tboil
      endif
      if (self%solidSelect > 0) part%rhoSol = self%rhoSol
      part%emissivity = self%emissivity
      part%rhoCar = self%rhoCar; part%cpCar = self%cpCar; part%hOffCar = self%hOffCar; part%cStretch = self%cStretch
      end associate
    enddo

  end subroutine assign_group2particle

end module IGLOO_data_phases