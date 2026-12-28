!> Input registry: the documentation, and the keys check_sections (Lib_INI.f90) accepts. The values are read by
!  Lib_INI.f90: keep the two in sync.
module IGLOO_Register
  use iso_fortran_env, only: R8 => real64
  use IGLOO_Input_Registry, only: reg
  use IGLOO_Material_Constants, only: Register_Constants
  implicit none
  private
  public :: Register_IGLOO_Params

  !> Dummy pointer targets (values are never read back).
  integer,           target :: d_i(20)
  real(R8),          target :: d_r(64)
  real(R8),          target :: d_a(48,3)
  character(len=64), target :: d_s(33)
  logical,           target :: d_l(4)

contains

  !> Registers every IGLOO input key with its default, allowed values and description.
  subroutine Register_IGLOO_Params()

    ! --- [IGLOO-Parameters] ---
    call reg%add('IGLOO-Parameters','phase',d_s(22),'-', &
      'ATLAS phase name: reads INPUT/<phase>-{phase.txt,properties.dat,bc.txt}; absent = the unprefixed files','',.false.)
    call reg%add('IGLOO-Parameters','time-end',d_r(26),'-1', &
      'Parcel end time [s]: every parcel still in the domain stops there, with a last trajectory row at that time '// &
      'and its state in snapshot-<mat>.dat; <=0 = off (integrate until the parcel leaves the domain); when set '// &
      'at start-up, read again from input.ini at every sweep','',.false.)
    call reg%add('IGLOO-Parameters','seed',d_i(4),'42', &
      'RNG seed for stochastic injection-diameter sampling','',.false.)
    call reg%add('IGLOO-Parameters','population',d_s(19),'-', &
      'Time-accurate runs: the initial population, a text file (the header material x y z u v w T d N, or material '// &
      'group x y z u v w T d N with the material''s group, 1 to its count in the phase file; then one parcel per '// &
      'line, SI, N the number of particles; without the group every parcel joins group 1) or a binary population '// &
      'file; absent = an empty population','',.false.)
    call reg%add('IGLOO-Parameters','probe-ids',d_s(21),'-', &
      'DEBUG: integrate only the listed particle IDs, space-separated, a-b intervals allowed (e.g. 1 2 6 496-497); absent or empty = all','',.false.)

    ! --- [IGLOO-IO] ---
    call reg%add('IGLOO-IO','gas-file',d_s(1),'-', &
      'Tecplot gas solution file; unused when a parent solver injects the gas field','',.true.)
    call reg%add('IGLOO-IO','out-file',d_s(2),'E+S', &
      'Output field: E = equivalent eulerian, S = coupling source, E+S or ALL = both (also absent/blank); any other token is refused','E, S, E+S, ALL',.false.)
    call reg%add('IGLOO-IO','fsample-traj',d_i(2),'100', &
      'Scatter-cloud density: nominal markers per injection stream; sets the quantum dNscat = Ndot*tauRef/(fsample-traj*nStreams), a parcel writing npRef/dNscat markers per second (npRef its number rate at entry, raised to the scatter-floor; a breakup child keeps the rate of its parent). Not a trajectory sampling frequency (trajectory rows follow print-ds, print-dtime and print-dcell)','',.false.)
    call reg%add('IGLOO-IO','scatter-floor',d_r(40),'0.1', &
      'Scatter-cloud floor F >= 0: a parcel whose number rate at entry is below F times the material''s mean stream rate Ndot/nStreams writes markers at that floor (at least F*fsample-traj per domain transit time tauRef), its weights scaled down to stay unbiased; a breakup child keeps its parent''s rate; 0 = off','',.false.)
    call reg%add('IGLOO-IO','print-dcell',d_s(14),'-', &
      'Diagnostic trajectory cadence: when set, a row at every print-dcell-th cell crossing, at time-end and at a '// &
      'boundary exit, besides print-dtime''s rows; print-ds is then ignored; absent = off','',.false.)
    call reg%add('IGLOO-IO','print-dtime',d_r(1),'-1', &
      'Trajectory row interval [s]: a row at a segment end when the time since the parcel''s last row reaches it; '// &
      'ignored when print-ds is set; with print-dcell set, a row at the first segment end at or past a target time '// &
      'starting one print-dtime after the parcel''s start, moved on by print-dtime at every row written; <=0 = off','',.false.)
    call reg%add('IGLOO-IO','print-ds',d_r(28),'-1', &
      'Trajectory row distance [m]: a row at a segment end when the parcel is this far from its last row; ignored '// &
      'when print-dcell is set; <=0 = off','',.false.)
    call reg%add('IGLOO-IO','out-time',d_s(23),'off', &
      'Add the parcel time [s], after the column ID, to every trajectory and exit row','on, off',.false.)
    call reg%add('IGLOO-IO','out-traj',d_s(3),'on', &
      'Write per-material trajectories-*.dat','on, off',.false.)
    call reg%add('IGLOO-IO','out-scatter',d_s(4),'on', &
      'Write per-material scatter-*.dat number-density point cloud','on, off',.false.)
    call reg%add('IGLOO-IO','out-injection',d_s(31),'on', &
      'Write per-material injection-*.dat: one record per injected parcel, its state at injection (position, '// &
      'velocity, temperature, diameter, particle mass, mass flow, number rate, ID)','on, off',.false.)
    call reg%add('IGLOO-IO','traj-variables',d_s(32),'mech thermo', &
      'Column groups of the trajectory, scatter and snapshot rows, space-separated, after X Y Z (d_p, m_p and ID '// &
      'always follow): mech = U V W; thermo = T (and a P2T material''s surface temperature); adim, at the row''s '// &
      'end = the Stokes number, the Reynolds and Mach numbers of the slip, the Nusselt number with thermo, the '// &
      'Weber and Ohnesorge numbers for a material that breaks up; all = the three; none = no group', &
      'mech, thermo, adim, all, none',.false.)
    call reg%add('IGLOO-IO','stokes-length',d_r(41),'-1', &
      'Length L [m] of the Stokes number rho_p d^2 |u_g|/(18 mu_g L) of traj-variables = adim; <= 0 or absent = the '// &
      'shortest edge of the parcel''s cell','',.false.)
    call reg%add('IGLOO-IO','timers',d_s(24),'off', &
      'Print [IGLOO-timing] lines after each output write: wall time per phase, parcel count and '// &
      'integration time per thread and per rank, rank imbalance, allocated array sizes','on, off',.false.)
    call reg%add('IGLOO-IO','plane-x',d_s(25),'-', &
      'Planes normal to x at the listed positions [m], space-separated: planes-<mat>.dat holds one record per '// &
      'crossing, with the stream''s state, flow, number rate, ID, parent ID and direction; absent = no file','',.false.)
    call reg%add('IGLOO-IO','particle-format',d_s(17),'ascii', &
      'Format of the particle files (trajectories, outloc, planes, snapshot, scatter, injection): ascii = '// &
      '<kind>-<mat>.dat, Tecplot text; binary = <kind>-<mat>.bin, a header then rows of one fixed size, read by '// &
      'scripts/igloo_particles.py (--to-tec writes the text file)','ascii, binary',.false.)
    call reg%add('IGLOO-IO','field-format',d_s(18),'ascii', &
      'Format of the grid files (source, euler<fam>, wall): ascii = .tec, Tecplot text; szplt = .szplt through '// &
      'ORION''s TecIO writer, in a build with TecIO only (refused otherwise)','ascii, szplt',.false.)
    call reg%add('IGLOO-IO','atomic-output',d_s(33),'true', &
      'How each whole output file (grid, particle, snapshot files) takes the place of the previous one: true = '// &
      'written as <name>.part.<ext>, forced to the disk and renamed over it, so that the file is always a complete '// &
      'one, the previous or the new; nosync = the same without forcing it to the disk (a crash of the machine may '// &
      'leave a file whose data had not reached it); false = written in place (no room for a second copy; a write '// &
      'that stops leaves it cut). A failed write leaves the previous file and a warning, and the run goes on. '// &
      'Absent: true, or the value of the coupler that runs IGLOO','true, nosync, false',.false.)

    ! --- [IGLOO-Numerics] ---
    call reg%add('IGLOO-Numerics','gas-order',d_i(1),'2', &
      'Gas field reconstruction order','1, 2',.false.)
    call reg%add('IGLOO-Numerics','time-accurate',d_l(1),'false', &
      'The parcels persist and advance with a gas solver in physical time, one shared step at a time (the step '// &
      'interface of a coupler); false = one steady sweep per solve','true, false',.false.)
    call reg%add('IGLOO-Numerics','step-tolerance',d_r(4),'1e-3', &
      'Time-accurate runs: epsilon > 0 of the step bound, dt <= min(r_p, ((p+1)! epsilon)^(1/(p+1))) over the '// &
      'fastest slip or heat rate of a cell, p the gas solver''s stages, r_p = 0.1, 0.447, 0.463: one step keeps the '// &
      'parcel enthalpy within 1 % of the slip kinetic energy (a notice when the cap binds)','',.false.)
    call reg%add('IGLOO-Numerics','max-reflections',d_i(3),'10000', &
      'A parcel is dropped after this many reflections at boundary faces; read again from input.ini at every '// &
      'sweep, a value below 1 keeps the one in force','',.false.)
    call reg%add('IGLOO-Numerics','graze-standoff',d_r(3),'0.01', &
      'Distance from a symmetry face (300) at which a parcel is set after a grazing impact (normal speed below '// &
      '2 % of its speed), in parcel diameters, along the face normal: at least 1e-9 m, never more than 1 % of '// &
      'the cell''s extent along it; read again at every sweep, a value <= 0 is reported and ignored','',.false.)
    call reg%add('IGLOO-Numerics','corner-clear',d_s(16),'on', &
      'After a reflection the parcel stands off every symmetry face (300) of its cell by the set-back of a '// &
      'grazing impact, not only the one it hit; read again at every sweep','on, off',.false.)
    call reg%add('IGLOO-Numerics','mdot-max',d_r(2),'0', &
      'Maximum mass flow per trajectory [g/s]; 0 = off (spacing from ds)','',.false.)
    call reg%add('IGLOO-Numerics','mollify',d_s(5),'on', &
      'Mollify the eulerian/source feedback fields','on, off',.false.)
    call reg%add('IGLOO-Numerics','mollify-passes',d_i(5),'8', &
      'Binomial smoothing passes; 0 = off; default 8 when mollify is on','',.false.)
    call reg%add('IGLOO-Numerics','ode-solver',d_s(10),'H-sdirk4', &
      'ODE integrator (OSlo): H-sdirk4 implicit SDIRK4 (stiff-safe), H-dopri5 explicit Dormand-Prince 5(4)','H-dopri5, H-sdirk4',.false.)
    call reg%add('IGLOO-Numerics','max-steps-ode',d_i(8),'100000', &
      'Maximum ODE steps per integrator call','',.false.)
    call reg%add('IGLOO-Numerics','relative-tol',d_r(24),'1e-10', &
      'ODE relative tolerance','',.false.)
    call reg%add('IGLOO-Numerics','absolute-tol',d_r(25),'1e-10', &
      'ODE absolute tolerance','',.false.)
    call reg%add('IGLOO-Numerics','fail-after',d_r(27),'0', &
      'A forced solver failure of the carried-material model (ODE model 8) once a parcel''s last accepted time reaches '// &
      'this value [s]: the failure path of the burnout residue; 0 = off','',.false.)
    call reg%add('IGLOO-Numerics','max-inner-iter',d_i(9),'10', &
      'Maximum ODE solver calls on one cell segment (its first call and the refinements of its crossing); a parcel '// &
      'that needs more ends at its last accepted step','',.false.)
    call reg%add('IGLOO-Numerics','mass-tol',d_s(15),'burnout', &
      'The absolute tolerance of the mass slot of an evaporating or burning parcel (ODE models 2, 4, 5 and 8): '// &
      'burnout = the lower of absolute-tol and 1e-3 of the group''s burnout mass min(1e-6 m0, 1e-20 kg), m0 the mass '// &
      'of its smallest injected diameter at its lowest density; off = absolute-tol','burnout, off',.false.)

    ! --- [IGLOO-Physics] ---
    call reg%add('IGLOO-Physics','drag',d_s(6),'-', &
      'Drag coefficient law; NoDrag = Cd 0, no momentum exchange', &
      'Newton, Stokes, Schlichting, Schiller-Naumann, Chang, Wen-Yu, Putnam, '// &
      'Clift-Gauvin, Morsi-Alexander, Carlson-Hoglund, Henderson, Crowe, Hermsen, NoDrag',.true.)
    call reg%add('IGLOO-Physics','heat-transfer',d_s(7),'-', &
      'Nusselt number law; Stokes = Nu 2, conduction only; NoHeat = Nu 0, no convective heat exchange (while '// &
      'evaporating, ASM and TC replace it with their own gas-side heat rate)', &
      'JAXA1, JAXA2, JAXA3, JAXA4, Ranz-Marshall, Kavanau-Drake, Stokes, NoHeat',.true.)
    call reg%add('IGLOO-Physics','evaporation',d_s(8),'none', &
      'Evaporation model; one word for all the materials, or one per material','none, d2-law, CEM, CEM-B, ASM, TC',.false.)
    call reg%add('IGLOO-Physics','combustion',d_s(27),'none', &
      'Burning model; one word for all the materials (one with 0 groups does not take it), or one per material', &
      'none, Beckstead, direct',.false.)
    call reg%add('IGLOO-Physics','carry',d_s(28),'none', &
      'What a drop of combustion = Beckstead carries of the condensed product: nothing, a constant share of it, or '// &
      'that of Gallier et al. (2021); one word for all the materials (one with 0 groups does not take it), or one '// &
      'per material','none, constant, Gallier21',.false.)
    call reg%add('IGLOO-Physics','solidification',d_s(29),'off', &
      'Supercooling, nucleation and freezing of the drops; one word for all the materials, or one per material', &
      'on, off',.false.)
    call reg%add('IGLOO-Physics','liquid-conduction',d_s(11),'ITC', &
      'Conduction inside an evaporating drop: ITC uniform temperature, or P2T parabolic temperature profile; one '// &
      'word for all the materials, or one per material','ITC, P2T',.false.)
    call reg%add('IGLOO-Physics','evaporation-interface',d_s(12),'VLE', &
      'Interface of an evaporating drop: VLE equilibrium, or LK Langmuir-Knudsen non-equilibrium '// &
      '(Miller-Harstad-Bellan), with CEM, CEM-B, ASM or TC; one word for all the materials, or one per material', &
      'VLE, LK',.false.)
    call reg%add('IGLOO-Physics','evaporation-blowing',d_s(20),'none', &
      'Evaporative heat-transfer reduction f2 applied to the convective Qdot: none (f2=1) or LK '// &
      '= Miller-Harstad-Bellan 1998 eq.19, f2=b/(exp(b)-1) with b their eq.17 evaporation '// &
      'parameter. Off by default: it changes every evaporating case','none, LK',.false.)
    call reg%add('IGLOO-Physics','boiling',d_s(13),'clamp', &
      'Boiling of an evaporating drop: clamp limits the surface vapour fraction, ZGR is the Zuo-Gomes-Rutland model '// &
      'above the boiling point at the local pressure; one word for all the materials, or one per material', &
      'clamp, ZGR',.false.)
    call reg%add('IGLOO-Physics','breakup',d_s(9),'none', &
      'Breakup model; one word for all the materials, or one per material','none, Pilch-Erdman, Reitz-Diawakar, '// &
      'Reitz-KHRT, TAB, ETAB',.false.)
    call reg%add('IGLOO-Physics','body-accel',d_a(1,:),'0', &
      'Uniform body acceleration gx gy gz [m/s^2]; absent or all-zero = off','',.false.)

    ! --- [IGLOO-Phase], [IGLOO-Evaporation], [IGLOO-Combustion], [IGLOO-Solidification], [IGLOO-Breakup] ---
    call Register_Constants()

    ! --- [IGLOO-BC] ---
    call reg%add('IGLOO-BC','ds',d_r(22),'0', &
      'Injected particle spacing at the boundary [cm]; 0 = off','',.false.)
    call reg%add('IGLOO-BC','ds-degen',d_r(23),'0', &
      'Degeneracy floor [cm]: skip injection in boundary cells thinner than this','',.false.)
    call reg%add('IGLOO-BC','x',d_a(11,:),'0', &
      'Assigned-position injection x coordinates [m]; presence of x/y/z selects assigned-position mode','',.false.)
    call reg%add('IGLOO-BC','y',d_a(12,:),'0', &
      'Assigned-position injection y coordinates [m]; scalar broadcasts','',.false.)
    call reg%add('IGLOO-BC','z',d_a(13,:),'0', &
      'Assigned-position injection z coordinates [m]; scalar broadcasts','',.false.)
    call reg%add('IGLOO-BC','mdot',d_a(14,:),'0', &
      'Mass flow per trajectory [kg/s]; required with x/y/z; scalar broadcasts','',.false.)
    call reg%add('IGLOO-BC','diam',d_a(15,:),'0', &
      'Particle diameter [m]; required with x/y/z; scalar broadcasts','',.false.)
    call reg%add('IGLOO-BC','temp0',d_a(16,:),'0', &
      'Initial particle temperature [K]; scalar broadcasts','',.false.)
    call reg%add('IGLOO-BC','up',d_a(17,:),'0', &
      'Initial particle x velocity [m/s]; default ~0','',.false.)
    call reg%add('IGLOO-BC','vp',d_a(18,:),'0', &
      'Initial particle y velocity [m/s]; default ~0','',.false.)
    call reg%add('IGLOO-BC','wp',d_a(19,:),'0', &
      'Initial particle z velocity [m/s]; default ~0','',.false.)
    call reg%add('IGLOO-BC','fsample',d_i(7),'1', &
      'Face-based injection sampling frequency','',.false.)
    call reg%add('IGLOO-BC','parcels-per-cell',d_s(30),'-', &
      'Time-accurate runs: N, the own-born parcels an injection cell (codes 401-403, 411, 413) holds before it '// &
      'releases one more; a release every tau/(N+1) at most, tau the injection cell''s residence time, carrying '// &
      'the mass the face brought in since the last; an integer from 0 to 999999999 (- = not set), required with '// &
      'inlet faces, '// &
      '0 = no injection; a steady run ignores it','',.false.)

    ! --- [IGLOO-Erosion] ---
    call reg%add('IGLOO-Erosion','model',d_s(26),'-', &
      'Wall erosion model, one token per material of the phase file (any case): Oka (Oka et al. 2005), '// &
      'Neilson-Gilchrist (Neilson and Gilchrist 1968) or none; the section present writes OUTPUT/wall.tec '// &
      '(per wall face cell: g-<mat> of every material, g-ero, rdot), absent = no erosion', &
      'Oka, Neilson-Gilchrist, none',.false.)
    call reg%add('IGLOO-Erosion','wall-density',d_r(28),'0', &
      'Density of the wall material [kg/m^3], the same for every wall: rdot = g-ero/wall-density; '// &
      'required (> 0) with the section','',.false.)
    call reg%add('IGLOO-Erosion','Hv',d_r(29),'0', &
      'Oka: Vickers hardness of the wall [GPa], one value for every wall; required (> 0) with an Oka material','',.false.)
    call reg%add('IGLOO-Erosion','a',d_r(30),'0', &
      'Oka: load-relaxation constant a of the wall (Part 2 eq. 1), in E90 = K (a Hv)^(k1 b) (v/v-ref)^k2 '// &
      '(d/D-ref)^k3; a = b = 1 gives Part 1''s E90; required (> 0) with an Oka material','',.false.)
    call reg%add('IGLOO-Erosion','b',d_r(31),'0', &
      'Oka: load-relaxation exponent b of the wall (Part 2 eq. 1); required (>= 0) with an Oka material','',.false.)
    call reg%add('IGLOO-Erosion','K',d_a(21,:),'0', &
      'Oka, one value per material: the particle factor K of E90 [mm^3/kg] (> 0)','',.false.)
    call reg%add('IGLOO-Erosion','k1',d_a(22,:),'0', &
      'Oka, one value per material: exponent of (a Hv) in E90 (with b)','',.false.)
    call reg%add('IGLOO-Erosion','k2',d_a(23,:),'0', &
      'Oka, one value per material: velocity exponent of E90 (> 0); or k2-s and k2-q','',.false.)
    call reg%add('IGLOO-Erosion','k2-s',d_a(24,:),'0', &
      'Oka, one value per material: k2 = k2-s*Hv^k2-q, instead of k2 (Part 2 Table 1)','',.false.)
    call reg%add('IGLOO-Erosion','k2-q',d_a(25,:),'0', &
      'Oka, one value per material: exponent of Hv in k2 = k2-s*Hv^k2-q','',.false.)
    call reg%add('IGLOO-Erosion','k3',d_a(26,:),'0', &
      'Oka, one value per material: particle-diameter exponent of E90','',.false.)
    call reg%add('IGLOO-Erosion','n1',d_a(27,:),'0', &
      'Oka, one value per material: exponent of sin(alpha) in g(alpha) (> 0); or n1-s and n1-q','',.false.)
    call reg%add('IGLOO-Erosion','n1-s',d_a(28,:),'0', &
      'Oka, one value per material: n1 = n1-s*Hv^n1-q, instead of n1 (Part 1 Table 3)','',.false.)
    call reg%add('IGLOO-Erosion','n1-q',d_a(29,:),'0', &
      'Oka, one value per material: exponent of Hv in n1 = n1-s*Hv^n1-q','',.false.)
    call reg%add('IGLOO-Erosion','n2',d_a(30,:),'0', &
      'Oka, one value per material: exponent of (1 + Hv (1 - sin(alpha))) in g(alpha); or n2-s and n2-q','',.false.)
    call reg%add('IGLOO-Erosion','n2-s',d_a(31,:),'0', &
      'Oka, one value per material: n2 = n2-s*Hv^n2-q, instead of n2 (Part 1 Table 3)','',.false.)
    call reg%add('IGLOO-Erosion','n2-q',d_a(32,:),'0', &
      'Oka, one value per material: exponent of Hv in n2 = n2-s*Hv^n2-q','',.false.)
    call reg%add('IGLOO-Erosion','v-ref',d_a(33,:),'0', &
      'Oka, one value per material: reference impact speed v'' of E90 [m/s] (> 0)','',.false.)
    call reg%add('IGLOO-Erosion','D-ref',d_a(34,:),'0', &
      'Oka, one value per material: reference particle diameter D'' of E90 [m] (> 0)','',.false.)
    call reg%add('IGLOO-Erosion','phi',d_a(35,:),'0', &
      'Neilson-Gilchrist, one value per material: energy of cutting wear per unit eroded mass [J/kg] (> 0)','',.false.)
    call reg%add('IGLOO-Erosion','epsilon',d_a(36,:),'0', &
      'Neilson-Gilchrist, one value per material: energy of deformation wear per unit eroded mass [J/kg] (> 0)', &
      '',.false.)
    call reg%add('IGLOO-Erosion','n',d_a(37,:),'0', &
      'Neilson-Gilchrist, one value per material: angle constant n (> 0), alpha0 = pi/(2n)','',.false.)
    call reg%add('IGLOO-Erosion','k',d_a(38,:),'0', &
      'Neilson-Gilchrist, one value per material: the normal velocity below which no deformation erosion occurs, '// &
      'the paper''s K [m/s] (>= 0)','',.false.)

  end subroutine Register_IGLOO_Params

end module IGLOO_Register
