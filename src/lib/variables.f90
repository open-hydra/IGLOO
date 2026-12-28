!> Shared runtime state, populated once by read_IGLOO_input.
module IGLOO_variables
  use, intrinsic :: iso_fortran_env, only : R8 => real64, int64
  implicit none

  character(len=32)  :: IGLOO_phase_prefix=''
  character(len=128) :: drag_word, heat_word
  !> [IGLOO-Physics]: the models of the materials, one word for all of them or one per material
  character(len=512) :: evaporation_word='none', interface_word='VLE', liquid_word='ITC', boiling_word='clamp'
  character(len=512) :: combustion_word='none', carry_word='none', solidification_word='off', breakup_word='none'
  character(len=128) :: blowing_word='none'
  integer  :: dragSelect=0
  integer  :: heatSelect=0
  integer  :: blowSelect=0            !> evaporative heat-transfer reduction f2: 0 none, 1 MHB98 eq.19
  logical  :: phaseChange=.false.
  logical  :: eulerSwitch=.false.
  logical  :: sourceSwitch=.false.
  logical  :: dsSwitch=.false.        !> any inflow cell carries a per-cell ds>0 (from bc.txt col 9)
  logical  :: ord2=.false.
  logical  :: mesh2D=.false.
  logical  :: axisym=.false.          !> axisymmetric wedge mesh (k-planes span an angle about axisDir)
  real(R8) :: delthe=0._R8            !> wedge angle [rad]; particles crossing a wedge face fold by -+delthe
  !> Symmetry-axis frame for axisymmetric wedges: axisDir is the axis, refDir the azimuth origin
  !  (unit, orthogonal to axisDir, both in the x-y plane); not user-settable.
  real(R8) :: axisDir(3) = [1._R8, 0._R8, 0._R8]   !> symmetry axis (unit)
  real(R8) :: refDir(3)  = [0._R8, 1._R8, 0._R8]   !> azimuth origin, theta=0 (unit, ⟂ axisDir)
  real(R8) :: sectorNorm(3,2) = 0._R8  !> outward unit normals of the wedge k-planes at -delthe/2 (1) and +delthe/2 (2)
  real(R8), parameter :: sectorTol = 1.e-12_R8  !> distance past a k-plane that counts as outside [m]
  integer  :: wedgeTurnCap = 0  !> wedge faces a straight chord crosses at most, ceiling(pi/|delthe|) + 1
  integer  :: nSectorFold = 0, nMultiFold = 0  !> per-sweep witnesses: sector folds done, folds that rotated by > 1 sector
  integer  :: nStencilRefresh = 0  !> per-sweep: gas stencils re-sought after a block change found at a gas-boundary entry
  !> per-sweep block changes: through the connected cell of a connected face, through the block sweep, rim exits
  integer  :: nConnHit = 0, nSweepHit = 0, nRimExit = 0
  integer  :: nInjNoCell = 0  !> per-sweep: parcels whose injection point no cell holds (not integrated)
  integer  :: nDualMiss = 0   !> per-sweep: gas dual-cell searches no candidate accepted (the nearest one taken)
  integer  :: nInjMoved = 0   !> per-sweep: pinned parcels whose injection point lies outside its injection cell
  integer  :: shedCap = 0     !> test hook IGLOO_TEST_MAX_SHED: a per-call shed cap below the child-ID radix (0: none)
  integer  :: nInjNoRatio = 0 !> per-sweep: parcels of a 411/413 inlet at ratio 1 (reference gas speed 0 or not finite)
  integer  :: nKHRTwarn = 0   !> per-sweep: KH-RT evaluations outside the model's hypotheses
  integer  :: fsample, nb, nm, nfam, iprint, trajSample
  !> The rows of the mass source, per cell [per second]. The nm net rows are always there; each block after them
  !  exists only when a channel needs it (rowCarry and rowProc give the row numbers):
  !    net        nm   the mass each material's parcels give the gas
  !    carried    2 nm the carried material the burning deposits on the parcels (1), the one they give the gas (2)
  !    processed  5 nm W, the mass the process (burning, evaporation) takes off, and W u (3), W T: the velocity and
  !                    temperature it leaves at, weighted by W (asked by a coupler: track_processed)
  !  What the parcels absorb, and what a coupler removes from them, is kept apart, per geometry cell
  !  (obj_sourceblock: offered, absorbed, asked, removed, held).
  logical  :: carryColumns = .false.   !> a material carries another
  logical  :: procColumns  = .false.   !> a coupler tracks the processed mass of a material
  logical  :: absColumns   = .false.   !> a coupler offers mass to absorb or asks mass to remove (their arrays exist)
  !> Per material: a coupler tracks its processed mass (track_processed); offers it mass (add_absorption_rate); takes
  !  mass off it (add_removal_rate)
  logical, allocatable :: trackProc(:), absorbs(:), removes(:)
  integer, allocatable :: nspecies(:)
  real(R8) :: ds, mdotMax, dtprint
  !> [IGLOO-IO] print-ds [m] (<= 0 = off); dcellSet: print-dcell is present (the diagnostic crossing cadence)
  real(R8) :: dsprint = -1._R8
  logical  :: dcellSet = .false.
  !> [IGLOO-Parameters] time-end [s]: every parcel stops there (huge = off); out-time appends the
  !  parcel time to every trajectory and exit row.
  real(R8) :: tEnd = huge(1._R8)
  !> [IGLOO-Numerics] max-reflections: a parcel is dropped after this many reflections (read again at every sweep).
  integer  :: nMaxRefl = 10000
  !> [IGLOO-Numerics] graze-standoff, > 0: how far inside the cell a parcel is set after a grazing impact, in parcel
  !  diameters (grazeSetback). Read again at every sweep.
  real(R8) :: setbackFrac = 1.e-2_R8
  !> [IGLOO-Numerics] corner-clear: after a reflection the parcel stands off every reflecting face of its cell
  !  (cornerClear), not only the one it was reflected on. Read again at every sweep.
  logical  :: cornerOn = .true.
  logical  :: timeOn = .false.
  real(R8) :: dsDegen=0._R8           !> [IGLOO-BC] ds-degen [m]: no injection in boundary cells thinner than this
  integer  :: rng_seed=42             !> seed for stochastic injection-diameter sampling

  !> [IGLOO-Numerics] mollification of the feedback fields: mollify on|off (default on),
  !  mollify-passes (default DEFAULT_MOLLIFY_PASSES; 0 = no-op).
  logical  :: mollifyOn=.true.
  logical  :: depTally=.false.   !> test drivers only (no INI key): count and |d|-sum the source deposits
  integer  :: mollifyPasses=0

  !> [IGLOO-Physics] body-accel = gx gy gz [m/s^2]: optional uniform body acceleration
  real(R8) :: bodyAccel(3) = 0._R8
  logical  :: bodyForce    = .false.
  logical  :: srcBodyForce = .false.

  !> [IGLOO-Parameters] probe-ids: debug subset of particle IDs to integrate (IDs and a-b ranges);
  !  absent => all particles.
  integer(int64), allocatable :: probeIDs(:)
  logical  :: probeOn = .false.

  !> [IGLOO-IO] plane-x: positions [m] of the planes normal to x whose crossings planes-<mat>.dat records.
  real(R8), allocatable :: planeX(:)
  logical  :: planeOn = .false.

  !> General ode parameters
  character(len=100) :: ode_word
  real(R8) :: rtol, atol
  integer  :: iopt(3)
  !> [IGLOO-Numerics] fail-after [s]: the carried-material model (ODE model 8) fails once a parcel's last accepted time
  !  reaches it (the residue's failure path); 0 = off
  real(R8) :: failAfter = 0._R8
  integer  :: maxInnerIter = 10   !> [IGLOO-Numerics] max-inner-iter: solver calls per cell segment
  !> [IGLOO-Numerics] mass-tol: the burnout slot's absolute tolerance tied to the group's burnout mass (burnout) or absolute-tol (off)
  logical  :: massTolBurnout = .true.
  !> The burnout mass min(epsBurn m0, mBurnAbs) [kg] of a consuming parcel; kMassTol of the group's: its mass slot's tolerance
  real(R8), parameter :: epsBurn = 1.e-6_R8, mBurnAbs = 1.e-20_R8, kMassTol = 1.e-3_R8

  !> Parameters
  real(R8), parameter :: pi = acos(-1.0_R8)
  real(R8), parameter :: toll = 1e-20
  integer,  parameter :: llen = 200
  !> [IGLOO-Numerics] time-accurate: the population persists and advances by the step interface (IGLOO_Mod_Step);
  !  step-tolerance: the epsilon of the step bound; [IGLOO-Parameters] population: the initial population file
  logical  :: timeAccurate = .false.
  real(R8) :: stepTol = 1.e-3_R8
  character(len=llen) :: populationFile = ''
  !> [IGLOO-BC] parcels-per-cell: the own-born parcels an injection cell holds before it releases one more; -1 absent
  integer  :: perCell = -1
  real(R8), parameter :: oneThird=0.3333333333333333_R8, sixOverPi=1.90985931710274403_R8
  !> Sentinel threshold for "normal" direction tokens parsed by IGLOO_IO::parse_dir_tok.
  real(R8), parameter :: threshold = 1.0e29_R8

  !> [IGLOO-IO] atomic-output in force: how each whole output file takes the place of the previous one, 'true' (a
  !  temporary file, synced and renamed over it), 'nosync' (the same without the sync) or 'false' (written in place), as
  !  ORION's Lib_AtomicFile takes it. IGLOO_atomic_default is its value when the key is absent: 'true', or the value a
  !  coupler sets before setup.
  character(len=8) :: atomic_output = 'true'
  character(len=8) :: IGLOO_atomic_default = 'true'

  !> [IGLOO-IO] out-traj / out-scatter output switches (default on); dNscat is the
  !  per-material scatter quantum (a parcel writes npRef/dNscat markers per second), auto-sized.
  logical  :: trajOn=.true., scatOn=.true.
  !> [IGLOO-IO] out-injection: injection-<mat>.dat, each injected parcel's state at injection (default on).
  logical  :: injOn=.true.
  !> [IGLOO-IO] particle-format = binary: the particle files are <kind>-<mat><tag>.bin, fixed-size binary rows
  logical  :: partBin=.false.
  !> [IGLOO-IO] field-format = szplt: the grid files are .szplt through ORION's TecIO writer
  logical  :: fieldSzplt=.false.
  !> snapshot-<mat>.dat: each parcel's state at time-end (on when time-end is set).
  logical  :: snapOn=.false.
  !> [IGLOO-IO] traj-variables: the column groups of the trajectory, scatter and snapshot rows (mech: U V W; thermo: T;
  !  adim: St, Re_p, Ma_p, Nu with thermo, We and Oh for a material that breaks up). Default mech thermo.
  logical  :: rowMech=.true., rowThermo=.true., rowAdim=.false.
  !> The current material breaks up (adim adds We and Oh); the adim columns of its rows.
  logical  :: adimBrk=.false.
  integer  :: nAdim=0
  !> [IGLOO-IO] stokes-length [m]: the length of St = tau_p |u_g|/L; <= 0: the parcel's cell's shortest edge.
  real(R8) :: stokesLen=0._R8
  !> The current material's particle files end with the frozen fraction f (a group of it solidifies).
  logical  :: frozenOn=.false.
  real(R8) :: dNscat=0._R8
  !> [IGLOO-IO] scatter-floor F; npFloor = F Ndot/nStreams, the material's floor on a parcel's marker rate npRef.
  real(R8) :: scatterFloor=0.1_R8, npFloor=0._R8

contains

  !> The number of rows of the mass source.
  pure integer function nsm()
    nsm = nm
    if (carryColumns) nsm = nsm + 2*nm
    if (procColumns)  nsm = nsm + 5*nm
  end function nsm

  !> Row s of material m's carried block: 1 deposited on the parcels, 2 given to the gas.
  pure integer function rowCarry(m, s)
    integer, intent(in) :: m, s
    rowCarry = nm + 2*(m-1) + s
  end function rowCarry

  !> Row s of material m's processed block: 1 W, 2-4 W u, 5 W T.
  pure integer function rowProc(m, s)
    integer, intent(in) :: m, s
    rowProc = nm + 5*(m-1) + s
    if (carryColumns) rowProc = rowProc + 2*nm
  end function rowProc

end module IGLOO_variables 
