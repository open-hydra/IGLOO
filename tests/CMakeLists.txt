# IGLOO test suite (opt-in; gated by BUILD_VERIFICATION at the top level).
#
# MOSE-style layout: one tree, categorized by MODEL, each category holding
# unit-test families (compiled Fortran, LABELS "unit;<category>;...") and
# end-to-end solver cases (dir with check.py, LABELS "e2e;<category>;...").
#
#   support/            verif_* modules (norms/report/oracle/interp/dump/driver) + test_self + twosweep
#   standard/           drag/ temperature/ (unit) + drag-stokes/ drag-stokes-dopri5/ drag-morsi/ drag-chang/ temp-relax/ temp-relax-varcp/ temp-relax-varcp-euler/ temp-relax-varrho/ body-force/ body-force-z/ conv-nu/ conv-nu-{jaxa2,jaxa3,jaxa4,kd}/ rad-cool/ rad-cool-epscol/ emissivity-cap/ rad-foreign-key/ vie-plait/ vie-plait-dense/ swirl-wedge/ swirl-wedge-deposit/ swirl-wedge-spin/ swirl-wedge-ord1/ no-exchange/ scatter-weight/ scatter-placement/ out-dcell3/ out-dtime/ out-off/ out-exit-row/ vortex-cloud-st{0p01,0p1,1,10}/ psd-{table,normal,lognormal,rosinrammler}/ (e2e; + vortex-cloud-3way, optional)
#   evaporation/        unit families (root, interface-neq/, tc-analytic/, evap-breakup/, liquid-p2t/, boiling-zgr/) + d2law/ d2law-line/ burnout-threshold/ burnout-ord2-slab/ d2law-varcp/ lk-neq/ cemb-box/ asm-box/ tc-box/ tc-box-euler/ euler-at-rest/ tc-box-ord2-row/ datum-abs/ boiling-temperature-key/ atlas-line/ scatter-weight-evap/ tc-hexadecane/ mhb98-water/ mhb98-water-psat/ mhb98-water-blowing/ evap-breakup-box/ evap-breakup-box-varcp/ d2law-brk-dormant/ temp-relax-p2t/ temp-relax-p2t-kcol/ temp-relax-p2t-mucol/ boiling-zgr-flash/ boiling-zgr-hot/ boiling-zgr-switch/ (e2e) + mhb98-fig7a/ (the digitized figure test_mhb98_decane reads)
#   combustion/         unit family (root) + burn-box/ burn-box-euler/ burn-box-cap/ burn-box-residue/ burn-box-ox0/ burn-box-cap-gallier/ burn-box-residue-gallier/ beckstead-air/ burnout-direct/ (e2e)
#   solidification/     unit family (root) + solid-box/ solid-melt/ solid-melt-rhos/ solid-box-euler/ solid-box-2mat/ solid-box-rad/ scatter-weight-solid/ solid-brk-tab/ solid-brk-khrt/ solid-box-rhos/ solid-box-varrho/ solid-box-varcp/ solid-brk-khrt-varcp/ solid-brk-tab-rhos/ solid-remelt-khrt/ solid-box-dcell/ (e2e)
#   breakup/            tab/ pilch-erdman/ reitz-diwakar/ etab/ reitz-khrt/ (unit) + tab-e2e/ etab-e2e/ etab-e2e-dopri5/ tab-hf92/ etab-hf92/ pilch-erdman-e2e/ reitz-diwakar-e2e/ khrt-e2e/ khrt-e2e-euler/ khrt-stress/ rd-evap-frozen/ tab-evap-frozen/ etab-evap-frozen/ khrt-evap-frozen/ khrt-evap-frozen-euler/ khrt-evap-live/ khrt-shed-noexchange/ tab-varrho/ tab-evap-frozen-varrho/ khrt-varrho/ khrt-varcp/ breakup-per-material/ khrt-plane/ khrt-exit-children/ khrt-hf93/ pe-sigma-table/ tab-wedge-slip/
#   infrastructure/     gas_reconstruction/ ini_pipeline/ properties_reader/ rng_stream/ psd_table/ slot_order/ material_constants/ axis_dispatch/ graze_standoff/ hop_crossing/ geometry_rules/ cell_volume/ dual_clip/ source_reduction/ ghost_bc/ bc_families/ inlet_census/ mollify_blocks/ host_assoc/ containment/ dual_face_rule/ residence_miss/ pin_grid/ tec_read/ tec_write/ fmt/ rc-gate/ packet/ (unit) + db-injection/ db-code-404/ db-varrho/ db-varrho-ord2/ db-gas-interp/ dual-face-tie/ ord2-births/ coupled-body/ body-evap-m2/ body-evap-m4/ body-burn-m5/ db-2daxi/ axis-200/ wedge-fold/ planar-slab/ wedge-axis-row/ wedge-tiny/ plane-200-offaxis/ two-mat/ inlet-402-403/ periodic-y/ bc-center-2grp/ inj-pack/ inj-pack-polar/ inj-mdotmax/ inj-dscell/ inj-dsdegen/ inlet-401-g/ inlet-zero-load/ inlet-delta/ inlet-delta-u0/ inlet-face-velocity/ ini-comment-eq/ atomic-output/ foreign-keys/ foreign-keys-db/ zero-group-line/ zero-group-code-404/ timing-report/ solver-fail-consumed/ solver-fail-consumed-m4/ solver-fail-midway/ solver-fail-refine/ inner-loop-cap/ stuck-cell/ rest-stop/ plane-back/ sym-plane-skate/ sym-plane-skate-ord2/ sym-plane-bounce/ sym-plane-bounce-ord2/ sym-plane-creep/ sym-plane-creep-ord2/ sym-plane-hop/ exit-census/ wall-approach/ wall-kink-ord2/ periodic-2d/ periodic-2d-ord2/ periodic-2d-ord2-dual/ conn-103/ two-fam-bc/ two-fam-bc-2blk/ two-fam-bc-2blk-mollify/ rot-2blk/ chimera-2blk/ chimera-2blk-rim/ two-fam-bc-2blk-stretch-ord2/ two-fam-bc-2blk-ord2-dual/ two-fam-bc-2blk-ord2-dual-1l/ two-fam-bc-2blk-ord2-dual-default/ thin-block-ord2/ swirl-wedge-2blk-ord2-dual/ chimera-2blk-shift-ord2/ chimera-2blk-mollify/ chimera-2blk-shift-mollify/ chimera-2blk-shift3/ varcp-tmin/ psd-bare-token/ inj-edge/ inj-edge-payload/ refusals/{p2t,p2t-kliq,p2t-muliq,p2t-mu-two,p2t-mu-zero,kliq-column-both,muliq-column-both,zgr,lk-d2law,properties-{zones,range,two-enthalpy,psat,bad-row},vapour-{cc,ini-both},pure2d-{mesh,bc},bc-copies,bc-copy-order,chimera-{counts,donor-line,donor-cell,weights,copies},periodic-not-mutual,ord2-{orient,slab,periodic-orient,periodic-slab},drag-token,heat-token,breakup-token,breakup-token-material,breakup-section-key,breakup-line-token,evaporation-token,phase-missing,phase-token,phase-token-real,tab-method,gas-order,out-file,ode-solver,max-inner-iter,boiling-temperature-both,boiling-pressure,boiling-pressure-noevap,solid-{hfus,cpsolid,tnuc,evap,comb},rho-solid,wedge-offcentre,psd-{missing,line-long,token-long,law-typo,unsorted,negative,three-col,empty,radius-zero,mass-zero},comb-{brk,kburn,nburn,xeff},yinf-removed,carry-{no-carried,no-yield,varcp,relative,word-no-row},carry-law-{token,share,noburn},carried0-{range,nocarry},brk-{sigma,mu},sigma-{size,nm,both,column},emissivity-column,emissivity-column-both,bc-{legacy,empty-payload,code-404},body-accel,plane-x,plane-x-empty,bc-no-g,krho-negative,bc-delta-{negative,zero,nan,no-g,krho-negative},delta-nodrag,delta-march-nonfinite,gas-no-density,scatter-floor-{sign,count},atomic-output}
#   repeatability/      two-sweep gates (twosweep driver): 16 cases; out-sweep, out-sweep-wall, out-sweep-stop (outsweep driver)
#   coupling/           test_exchange driver: exchange-{track,absorb,remove,births,nan-offer,birth-ids},
#                       exchange-{absorb,remove}-ord2, exchange-absorb-ord2-off (e2e); stepdrive driver (time-accurate
#                       population and step interface): step-{pop,pop-nogroup,order-slip,order-heat,books,books-ord2,
#                       offer,offer-ord2,offer-tie,offer-drag,drag-mach,offer-mach,offer-cap,begin,sequence,stages,pop-cells,
#                       offer-gas,pop-binary,radiation,lost,stage-gas,clock,zero-time,events-e1,events-e2,events-e2s,
#                       restart,out-tag,out-midstep,exit-binary,record-cut,record-refuse,record-legacy,id-width,snapshot,atomic,wall,
#                       wall-restart}, step-inj-{sites,refuse,
#                       train,offer,ownborn,rotation,threads,codes,ids,restart,v3,wedge},
#                       step-wedge{,-spin,-offer,-pop,-wall}; ta-refuse-* (19 refusals)
#   mpi/                registered only under USE_MPI (`ctest -N -R '^mpi-'` counts them): rank-count cases, consistency
#                       and determinism gates, the time-accurate refusal, an output that cannot be written
#                       (atomic-output), two-sweep cases, block mode (block-*:
#                       the hand-over, the owner map, the pinning, the ghost ring; steady-rank-*: steady sweeps
#                       and the record word's limits); with coupling/'s ta-rank-* and ta-refuse-inside (time-accurate
#                       block mode)
#
# Run everything via ../test.sh (it builds this tree's IGLOO, which every e2e case runs, and publishes it to bin/).

# ---------- support library --------------------------------------------------
# verif_driver hooks production: it USEs Lib_RHS / IGLOO_variables / IGLOO_particles
# and calls OSlo's SDIRK4. Link IGLOOL PUBLIC so its module dir + transitive OSlo
# propagate to every consumer. IGLOOL is a CXX-linked archive, so consumers must
# link with the Fortran driver (LINKER_LANGUAGE Fortran on each exe).
add_library(verif_support STATIC
    support/verif_norms.f90
    support/verif_report.f90
    support/verif_dump.f90
    support/verif_oracle.f90
    support/verif_interp.f90
    support/verif_driver.f90
)
target_link_libraries(verif_support PUBLIC IGLOOL)

if(USE_OPENMP)
    set_target_properties(verif_support PROPERTIES
        COMPILE_FLAGS "${OpenMP_Fortran_FLAGS}"
        LINK_FLAGS    "${OpenMP_Fortran_FLAGS}")
endif()

# ---------- helpers -----------------------------------------------------------
# Intel compilers: every test executable keeps its arrays static (-auto-scalar, their storage model without OpenMP), so
# an internal procedure never addresses a static copy of a main-program array (infrastructure/host_assoc).
function(igloo_test_static_arrays)
    if(NOT CMAKE_Fortran_COMPILER_ID MATCHES "^Intel")
        return()
    endif()
    get_property(_targets DIRECTORY PROPERTY BUILDSYSTEM_TARGETS)
    foreach(_t IN LISTS _targets)
        get_target_property(_type ${_t} TYPE)
        if(_type STREQUAL "EXECUTABLE")
            target_compile_options(${_t} PRIVATE -auto-scalar)
        endif()
    endforeach()
endfunction()
cmake_language(DEFER CALL igloo_test_static_arrays)

# unit test: plain exe linked against verif_support, run from the build dir
function(igloo_unit_test name srcdir labels)
    add_executable(${name} ${srcdir}/${name}.f90)
    target_link_libraries(${name} PRIVATE verif_support)
    set_target_properties(${name} PROPERTIES LINKER_LANGUAGE Fortran)
    if(USE_OPENMP)
        set_target_properties(${name} PROPERTIES
            COMPILE_FLAGS "${OpenMP_Fortran_FLAGS}"
            LINK_FLAGS    "${OpenMP_Fortran_FLAGS}")
    endif()
    add_test(NAME ${name} COMMAND ${name})
    set_tests_properties(${name} PROPERTIES
        LABELS "${labels}"
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
endfunction()

# The run's exit code: a signal death (rc > 128) and any other non-zero exit (ifx's `error stop` 128, a runtime error
# number, gfortran's 2, an `error stop 1`) fail the case before its oracle can read a partial OUTPUT/.
function(igloo_rc_gate out what)
    set(${out} "rc=$?; if [ \"$rc\" -gt 128 ]; then echo \"[FAIL] ${what} died on signal (exit $rc)\"; exit 1; elif [ \"$rc\" -ne 0 ]; then echo \"[FAIL] ${what} exit $rc\"; exit 1; fi" PARENT_SCOPE)
endfunction()

# The e2e command around an executable: run it in the case dir, gate its exit code, check every output number is
# finite, then the case's oracle.
function(igloo_e2e_command out exe)
    igloo_rc_gate(_gate solver)
    set(${out} "ulimit -s unlimited; rm -rf OUTPUT; mkdir -p OUTPUT; ${exe} 1>run_out.txt 2>run_err.txt; ${_gate}; python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_finite.py || exit 1; python3 -B check.py" PARENT_SCOPE)
endfunction()

# e2e case: run this build tree's IGLOO in the case dir, check every output number is finite, then its oracle
# (IGLOO_EXE names the executable for sibling runs).
# PASS == the solver exits 0, then check_finite.py and check.py exit 0. Any non-zero exit fails the case before
# check.py runs: check.py could read the PARTIAL output a crashed run leaves and pass on it, and a runtime's crash
# codes cannot be listed by value (a severe run-time error exits with its error number, gfortran's runtime with 2,
# a caught signal with 1). IGLOO never exits non-zero benignly; stderr is not read (benign compiler warnings).
function(igloo_e2e_case name casedir labels)
    igloo_e2e_command(_cmd "$<TARGET_FILE:IGLOO>")
    add_test(NAME ${name}
        COMMAND bash -c "${_cmd}"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/${casedir}")
    set_tests_properties(${name} PROPERTIES
        LABELS "${labels}"
        ENVIRONMENT "OMP_NUM_THREADS=5;KMP_STACKSIZE=100M;IGLOO_EXE=$<TARGET_FILE:IGLOO>"
        TIMEOUT 300)
endfunction()

# MPI variant of igloo_e2e_case: same case, launched under mpiexec on <nranks> ranks, oracle
# unmodified. Registered ONLY when this build actually has MPI -- USE_MPI defaults OFF, so a plain
# ./test.sh run is unchanged and these tests simply do not exist. Run them with
#   USE_MPI=ON ./test.sh mpi -- -DUSE_TECIO=OFF   (built in build/mpi; see mpi/INFO.md)
#
# Its rc gate is igloo_e2e_case's rule (any non-zero exit fails) with mpiexec's code: measured on this host
# (Intel MPI 2021.9.0), mpiexec returns 255 when ANY rank dies on a signal and 0 on a clean run.
# Two deliberate departures from igloo_e2e_case:
#  * OMP_NUM_THREADS is per-case, because ranks x threads must stay bounded.
#  * each case gets its OWN directory rather than sharing the serial case's OUTPUT/ under a
#    RESOURCE_LOCK -- the repeatability/ pattern. A private dir cannot race the serial variant at
#    all and lets the two run concurrently under `ctest -j`.
function(igloo_e2e_case_mpi name casedir nranks nthreads labels)
    add_test(NAME ${name}
        COMMAND bash -c "ulimit -s unlimited; rm -rf OUTPUT; mkdir -p OUTPUT; ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${nranks} $<TARGET_FILE:IGLOO> 1>run_out.txt 2>run_err.txt; rc=$?; if [ \"$rc\" -ne 0 ]; then echo \"[FAIL] mpiexec exit $rc on ${nranks} ranks\"; tail -20 run_out.txt; exit 1; fi; grep -q \"MPI ranks = ${nranks}\" run_out.txt || { echo \"[FAIL] solver did not report ${nranks} ranks -- is this tree's IGLOO an MPI build?\"; exit 1; }; python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_finite.py || exit 1; python3 -B check.py"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/${casedir}")
    set_tests_properties(${name} PROPERTIES
        LABELS "${labels}"
        ENVIRONMENT "OMP_NUM_THREADS=${nthreads};KMP_STACKSIZE=100M;IGLOO_EXE=$<TARGET_FILE:IGLOO>"
        TIMEOUT 600)
endfunction()

# ---------- infrastructure ----------------------------------------------------
add_executable(test_verif_self support/test_self.f90)
target_link_libraries(test_verif_self PRIVATE verif_support)
set_target_properties(test_verif_self PROPERTIES LINKER_LANGUAGE Fortran)
add_test(NAME self_test COMMAND test_verif_self)
set_tests_properties(self_test PROPERTIES
    LABELS "unit;infrastructure;self"
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")

igloo_unit_test(test_gas_reconstruction infrastructure/gas_reconstruction "unit;infrastructure;interp")
igloo_unit_test(test_ini_pipeline       infrastructure/ini_pipeline       "unit;infrastructure;ini")
# The properties.dat reader (read_cdp_properties) on its own fixtures, one working directory per leg set
# (the reader loads input.ini from the working directory): hexadecane -- a table from 280 K against the
# same rows from 1 K, the Psat column looked up by name in any order, both enthalpy datums; two-material -- a
# tabulated zone next to an all-zero one; atlas-water -- the bytes ATLAS GPB writes for water with
# psat-vapour = H2O, so both repositories test the same file; sigma-mu -- the Sigma and Viscosity columns
# of a breaking material next to an all-zero zone that keeps the constants of input.ini; columns -- the
# Conductivity, Viscosity and Emissivity columns of a non-breaking P2T material next to an all-zero zone;
# boiling-pressure -- boiling points given away from one atmosphere: the Clausius-Clapeyron line through
# (boiling-temperature, boiling-pressure), and a Psat column checked against boiling-pressure. RED with the
# key read and not folded (psat(T_b) = 1 atm, -49 %) and with the column checked against one atmosphere.
add_executable(test_properties_reader infrastructure/properties_reader/test_properties_reader.f90)
target_link_libraries(test_properties_reader PRIVATE verif_support)
set_target_properties(test_properties_reader PROPERTIES LINKER_LANGUAGE Fortran)
if(USE_OPENMP)
    set_target_properties(test_properties_reader PROPERTIES
        COMPILE_FLAGS "${OpenMP_Fortran_FLAGS}"
        LINK_FLAGS    "${OpenMP_Fortran_FLAGS}")
endif()
foreach(_set hexadecane two-material atlas-water sigma-mu columns boiling-pressure)
    if(_set STREQUAL "hexadecane")
        set(_name test_properties_reader)
    else()
        set(_name test_properties_reader-${_set})
    endif()
    add_test(NAME ${_name} COMMAND test_properties_reader ${_set})
    set_tests_properties(${_name} PROPERTIES
        LABELS "unit;infrastructure;io"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/infrastructure/properties_reader/${_set}")
endforeach()
# the Clausius-Clapeyron notice is the saturation curve of a material without a Psat column: never material 2 (BP2).
# RED on a reader that prints it beside the column.
set_tests_properties(test_properties_reader-boiling-pressure PROPERTIES
    FAIL_REGULAR_EXPRESSION "\\[material 2\\] boiling-temperature")
igloo_unit_test(test_rng_stream         infrastructure/rng_stream         "unit;infrastructure;rng")
igloo_unit_test(test_packet             infrastructure/packet             "unit;infrastructure;mpi")
# test_packet's refusal modes: a packet whose magic word, or whose stated length, is off by one stops with its message
foreach(mode_msg "magic|not a parcel packet (magic)" "length|the packet is not its stated length")
    string(REPLACE "|" ";" mm "${mode_msg}")
    list(GET mm 0 mode)
    list(GET mm 1 msg)
    add_test(NAME test_packet-${mode}
        COMMAND bash -c "$<TARGET_FILE:test_packet> ${mode} > out-${mode}.txt 2>&1; rc=$?; cat out-${mode}.txt; test $rc -ne 0 && grep -qF '${msg}' out-${mode}.txt")
    set_tests_properties(test_packet-${mode} PROPERTIES
        LABELS "unit;infrastructure;mpi;refusal"
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
endforeach()
# a parcel ID through text and binary rows (J(w): an int64 carried as its bits), 2**60 + 1 exact
igloo_unit_test(test_id_rows            infrastructure/id_rows            "unit;infrastructure;output")
igloo_unit_test(test_child_ids          infrastructure/child_ids          "unit;infrastructure;breakup")
# a breakup child's scatter-marker phase from the hash of its ID: 25 generation-2 first children, 1000 generation-4 IDs
# above 2**53 and 1000 siblings, each set distinct and centred on 1/2 within four standard deviations
igloo_unit_test(test_scatter_phase      infrastructure/scatter_phase      "unit;infrastructure;breakup")
# Injection size distributions through the production sampleDiameter: the knots of a size-distribution
# file (radius, mass fraction; histogram reading), one load per token, the INPUT/ fallback, a one-row
# Dirac that draws nothing, and Kolmogorov-Smirnov + Anderson-Darling of 1e5 draws against the
# prescribed CDFs (table, truncated Normal, LogNormal, Rosin-Rammler) at alpha = 1e-3; the same of the
# stream twins (sampleDiameterS) on 1e5 parcel streams, and the stream each draw leaves.
igloo_unit_test(test_psd_table          infrastructure/psd_table          "unit;infrastructure;injection")
# The packed property slots: every per-material property packAuxVars writes is read back under its own
# name through the readers' indices (IGLOO_Lib_Evaporation iMv..imuLiq, IGLOO_Lib_Combustion imKb..imCs)
# for models 2, 4, 5 and 6. RED with two slots of either block exchanged in packAuxVars.
igloo_unit_test(test_slot_order         infrastructure/slot_order         "unit;infrastructure;rhs")
# The constants of the materials (IGLOO_Material_Constants) from input.ini and from the material line, and the models
# of [IGLOO-Physics], on texts and a material built in the test: each constant from either place, which of the two
# wins, the constants a material takes (those of its models alone), the breakup constants in their slots, the
# defaults, the words of the models (one for all the materials or one each).
igloo_unit_test(test_material_constants infrastructure/material_constants "unit;infrastructure;ini")
target_link_libraries(test_material_constants PRIVATE FiNeR::FiNeR)
# bcdef-200 dispatch must key off face GEOMETRY, not face index: the wedge is not pinned to faces 5/6 by anything.
# Covers all six indices for wedges built on i, j and k, and pins the dispatch's agreement with the face-index rule
# (`f==6` -> -delthe, `f==5` -> +delthe) on the conventional k-ordering. No e2e case reaches bcDef's fold branch
# (axisymFold re-sectors first), so this unit test is its only coverage.
igloo_unit_test(test_axis_dispatch      infrastructure/axis_dispatch      "unit;infrastructure;bc")
# the grazing set-back is a fraction of the parcel's diameter (at least 1e-9 m) that must stay
# "<< cell size". The axis face reflects, and the axis is where meshes go radially thin, so
# grazeSetback caps it at a fraction of the cell. Pins the invariant across 12 decades of cell
# thickness and 8 of diameter.
igloo_unit_test(test_graze_standoff     infrastructure/graze_standoff     "unit;infrastructure;bc")
# A reflection's crossing from the step's two end states: hopCrossing's first outward root of the cubic Hermite, exact
# on paths of degree <= 3 (a whole hop in one step, three crossings in one step, none, a straight step).
igloo_unit_test(test_hop_crossing       infrastructure/hop_crossing       "unit;infrastructure;bc")
# The boundary search's face: a ray along a triangle edge, in its plane or off it, is no hit (RT1; RED with the ratio
# form of the parallel test, 0/0: NaN and +Inf hits); intersectPolyhedron returns the exit face at its distance for
# every face hint from points on a face, an edge and a corner of a box (RT2; RED: a face the ray runs along at NaN).
# closestFace, the boundary search's fallback when both rays miss: the nearest face the containment test rejects the
# point through, at a warped wall and in the tolerance band (BF1, BF2; RED when a face qualifies by one non-negative
# triangle distance: the side face), controls and the fallback (BF3, BF4), 2e4 points on each of six cells (BF5);
# points inside every triangle plane get the face of the nearest plane, a NaN point 0 (BF6, BF6b; RED with that
# fallback taken out: BF6 on every kept point; with its initial face 1: BF6b).
igloo_unit_test(test_geometry_rules     infrastructure/geometry_rules     "unit;infrastructure;geometry")
# The cell and octant volumes are the trilinear volume (det J of the nodes' map, MOSE's and ICE's): a twisted cell and a
# block with jittered inner nodes against 2 x 2 x 2 Gauss of det J, the block summing to its box, the octants to their
# cell; plane-faced cells in closed form and a mirrored block positive (controls). RED with five tetrahedra per cell.
igloo_unit_test(test_cell_volume        infrastructure/cell_volume        "unit;infrastructure;geometry")
# the ord2 gas ghost ring: a ring filled only by blind linear extrapolation on every face gives a
# sampled normal velocity of (3v1 - v2)/2 instead of 0 at a gas-solid plane and drags a parcel in
# the boundary dual row through it. The ring is filled at every solve, the linear fill first, then
# the bc-aware mirror. Pins the mirror on 300/301 (faces, edges, corners), the
# positivity guard, and the ghost nodes of connected faces (101/201/102) interpolated from the
# connected block's gas: exact on a linear field across unequal and warped cells, the snap to a
# partner centre bit for bit, order-free between blocks, within q h^2/4 on a quadratic 102 field;
# and a face whose ring a parent provided (setGhostFace), kept through the fill.
igloo_unit_test(test_ghost_bc           infrastructure/ghost_bc           "unit;infrastructure;bc;gas")
# a bc.txt with one copy of every block's table per family (what ATLAS writes for a phase with several
# populations, block-outermost): copy c is family c. A reader that feeds copy 1 to every family fails
# F2-F5 (per-family krho/rp/gp/ds, one and two blocks) while the one-copy control F1 passes either way.
# F8: the mollifier's link table joins a 201 pair (0 links on a table of 101 records only).
igloo_unit_test(test_bc_families        infrastructure/bc_families        "unit;infrastructure;bc;io")
# inletCensus on hand-built one-cell faces: each code 400-421, 500-503 classified (inlet, refused, neither) and the
# first refused cell's block and face on a block and a face that differ
igloo_unit_test(test_inlet_census       infrastructure/inlet_census       "unit;infrastructure;bc;injection")
# the ord2 dual must TILE the domain: its boundary cells straddle the boundary face, so an
# unclipped one dilutes its deposited density by the outside fraction. Pins sum(dual cellVol)
# == domain volume plus the per-cell 1/2, 1/4, 1/8 factors. NO e2e case GATES the 3D branch: the
# 3D gas-order-2 cases that write the Eulerian field hold it to a run that clips alike (the box as
# one block, or on one rank) or do not read it, and vie-plait runs it at gas-order 2 with nothing
# reading the field -- so this is its only coverage; the 2D cases in it are the regression half.
igloo_unit_test(test_dual_clip          infrastructure/dual_clip          "unit;infrastructure;euler")
# the ord2 source reduction must CONSERVE: one that volume-AVERAGES extensive rates makes every
# boundary dual row leak most of its deposit (1/2 on a face row, 1/4 edge, 1/8 corner on a uniform
# Cartesian mesh; the octant inequality elsewhere). Asserts
# sum_geo == sum_dual on uniform 3D/2D, on single-cell deposits at interior/face/edge/corner,
# and on a CURVILINEAR mesh -- the last is what separates "conserves on a nice mesh" from
# "conserves by construction". Also pins the partition-of-unity invariant sum(dualW) ==
# sum(subVol) == sum(cellVol). RED on a volume-averaging reduction: 0.4000 / 0.2963 / 0.6000 / 0.4444 and 1, 1/2, 1/4, 1/8.
igloo_unit_test(test_source_reduction  infrastructure/source_reduction   "unit;infrastructure;euler")
# The field mollifier over blocks joined by 101 links (mollifyBlocks): a random grid cut into blocks
# smooths as the uncut grid (3D and 2D cuts, three blocks, 2 x 2 blocks, above the OpenMP threshold),
# Sum(q V) holds over the blocks, and without an aligned link each block is smoothed on its own; U1d a
# periodic (201) pair in one block smooths as the grid with j wrapped; U-X1..U-X8 the exact intersection of two
# hexahedra, its weights, guards and chord split; U-T' the map's weights, records and covered fractions on
# shifted blocks; U-M (i) the chimera overlap mirror, (ii) two blocks overlapping across
# chimera (102) links smooth as the grid, (iii) each block's total changes by exactly what its chimera cells
# took from the donor halo.
igloo_unit_test(test_mollify_blocks    infrastructure/mollify_blocks     "unit;infrastructure;mollify")
igloo_unit_test(test_host_assoc        infrastructure/host_assoc         "unit;infrastructure;build")
# The 12-plane point-in-hexahedron test and its tolerance relative to the cell: on a face shared by two cells
# 100 m from the origin every point lies in at least one of them (C1; RED at the absolute 1e-15 m: up to 60 % of
# the face in neither cell), and the two copies of the test decide alike (C2).
igloo_unit_test(test_containment       infrastructure/containment        "unit;infrastructure;geometry")
# The face rule of a gas dual cell: a point on a face shared by cells 50-150 m from the origin, rotated, belongs to
# the one its velocity points into, else the one the gas velocity points into, else the one with the closer centre,
# else the lowest index; a point that is not finite gets one of them; faces and nodes (a
# sheared node too), equal and unequal widths. W, T: the bits alone would decide (infrastructure/dual_face_rule).
igloo_unit_test(test_dual_face_rule    infrastructure/dual_face_rule     "unit;infrastructure;geometry")
# The residence estimate of a segment: a ray that meets no face of a hexahedron (on a face leaving through it,
# grazing out of one, past one) takes the cell's span over the speed; a hit keeps its distance, a quadrilateral's
# miss eps over the speed (infrastructure/residence_miss).
igloo_unit_test(test_residence_miss    infrastructure/residence_miss     "unit;infrastructure;geometry")
# The bucket grid of the 3D injection placement against a linear scan of the same points: whether a query lies at
# least R/2 from every point, on random clouds, near-ties at R/2, points on the bucket planes and outside the box,
# and a grid whose edge the bucket cap doubled (infrastructure/pin_grid).
igloo_unit_test(test_pin_grid          infrastructure/pin_grid           "unit;infrastructure;injection")
# ifx vectorises the scan's norm2, which then rounds an ulp off the grid's at the exact ties of P2
if(CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM")
    target_compile_options(test_pin_grid PRIVATE -no-vec)
endif()
# The gas file's one-pass reader against ORION's reader in the same executable (infrastructure/tec_read): every tracked
# .tec input (the list written here, without the directories runs and checks write .tec outputs into) and a synthetic
# set the test writes, every value bit for bit, at four buffer sizes.
file(GLOB_RECURSE _tec_inputs ${CMAKE_CURRENT_SOURCE_DIR}/*.tec)
list(FILTER _tec_inputs EXCLUDE REGEX "/(OUTPUT|__pycache__|ref-[^/]*|tec_n[^/]*|_run-[^/]*|threads-omp[^/]*)/")
set(_tec_real "")
foreach(_f IN LISTS _tec_inputs)
    file(REAL_PATH "${_f}" _r)
    list(APPEND _tec_real "${_r}")
endforeach()
list(REMOVE_DUPLICATES _tec_real)
list(SORT _tec_real)
string(REPLACE ";" "\n" _tec_text "${_tec_real}")
file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/tec_read_files.txt "${_tec_text}\n")
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/tec_read)
add_executable(test_tec_read infrastructure/tec_read/test_tec_read.f90)
target_link_libraries(test_tec_read PRIVATE verif_support)
set_target_properties(test_tec_read PROPERTIES LINKER_LANGUAGE Fortran)
if(USE_OPENMP)
    set_target_properties(test_tec_read PROPERTIES
        COMPILE_FLAGS "${OpenMP_Fortran_FLAGS}"
        LINK_FLAGS    "${OpenMP_Fortran_FLAGS}")
endif()
add_test(NAME test_tec_read COMMAND test_tec_read --list ${CMAKE_CURRENT_BINARY_DIR}/tec_read_files.txt)
set_tests_properties(test_tec_read PROPERTIES
    LABELS "unit;infrastructure;io"
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/tec_read"
    TIMEOUT 900)
# The grid files' stream writer against ORION's ASCII writer in the same executable (infrastructure/tec_write): three
# orion_data fixtures, byte for byte, at three chunk sizes, each write over a longer file; then write_outfield itself
# and the copies it gives ORION's writer, against ORION's writer on a test-local copy of the fields. The stream writer
# is required (a file write_outfield leaves to ORION's writer prints the FAIL line) and so is the PASS line (a STOP of
# ORION's writer exits 0 under gfortran).
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/tec_write)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/tec_write/OUTPUT)
add_executable(test_tec_write infrastructure/tec_write/test_tec_write.f90)
target_link_libraries(test_tec_write PRIVATE verif_support)
set_target_properties(test_tec_write PROPERTIES LINKER_LANGUAGE Fortran)
if(USE_OPENMP)
    set_target_properties(test_tec_write PROPERTIES
        COMPILE_FLAGS "${OpenMP_Fortran_FLAGS}"
        LINK_FLAGS    "${OpenMP_Fortran_FLAGS}")
endif()
add_test(NAME test_tec_write COMMAND test_tec_write)
set_tests_properties(test_tec_write PROPERTIES
    LABELS "unit;infrastructure;io"
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/tec_write"
    ENVIRONMENT "IGLOO_TEC_FAST=1"
    PASS_REGULAR_EXPRESSION "\\[PASS\\] the stream writer writes ORION's bytes"
    FAIL_REGULAR_EXPRESSION "written by ORION's writer"
    TIMEOUT 900)
# The particle files' edit descriptors without the runtime (IGLOO_fmt): every record layout the trajectories, outloc,
# planes, snapshot and scatter files write and the zone headers' I0, each on its descriptors' constructed values (fixed)
# and on 3e5 random records (the program's default; 3e6 by hand), and the trajectory layout on 3e6 plausible records,
# against the runtime's internal write of the same values with the same descriptors. RED without the near-tie window:
# 355828 of the 3e6 plausible records; with the compilers' -0.0 rules exchanged, the sign of a value that rounds to
# zero dropped or the integers' sign dropped: every descriptor the rule touches.
igloo_unit_test(test_fmt               infrastructure/fmt                "unit;infrastructure;io")
# The binary particle rows word for word (particle-format = binary): a header and two parcel blocks written through
# IGLOO_records into ka-outloc.bin, read back as bytes, then through scripts/igloo_particles.py (check_ka.py).
add_executable(test_particle_bin infrastructure/particle-binary/test_particle_bin.f90)
target_link_libraries(test_particle_bin PRIVATE IGLOOL FiNeR::FiNeR)
set_target_properties(test_particle_bin PROPERTIES
    LINKER_LANGUAGE Fortran
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
if(USE_TECIO)
    target_link_libraries(test_particle_bin PRIVATE -pthread)
endif()
if(USE_OPENMP)
    set_target_properties(test_particle_bin PROPERTIES
        COMPILE_FLAGS "${OpenMP_Fortran_FLAGS}"
        LINK_FLAGS    "${OpenMP_Fortran_FLAGS}")
endif()
add_test(NAME test_particle_bin
    COMMAND bash -c "rm -rf particle-binary && mkdir particle-binary && cd particle-binary && ${CMAKE_CURRENT_BINARY_DIR}/test_particle_bin && python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/infrastructure/particle-binary/check_ka.py ."
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
set_tests_properties(test_particle_bin PROPERTIES LABELS "unit;infrastructure;io")

# ---------- two-sweep repeatability harness -----------------------------------
# Drives one pinned population through solve() TWICE. Every other case in the suite is
# single-sweep, so it cannot see state leaking across a second solve(); these are the only
# gates that can. Sweeps do not overwrite each other -- obj_IGLOO's sweep tag suffixes
# sweep N>0. Exe only here; the ctest cases that consume it are registered further down.
add_executable(twosweep support/twosweep.f90)
target_link_libraries(twosweep PRIVATE IGLOOL FiNeR::FiNeR)
set_target_properties(twosweep PROPERTIES
    LINKER_LANGUAGE Fortran
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
if(USE_TECIO)
    target_link_libraries(twosweep PRIVATE -pthread)
endif()
if(USE_OPENMP)
    set_target_properties(twosweep PROPERTIES
        COMPILE_FLAGS "${OpenMP_Fortran_FLAGS}"
        LINK_FLAGS    "${OpenMP_Fortran_FLAGS}")
endif()
# stepdrive plays a gas solver's coupler against IGLOO's time-accurate population and step interface
# (src/lib/coupling/IGLOO_Mod_Step.f90) on a frozen gas; its cases are tests/coupling/step-*.
add_executable(stepdrive support/stepdrive.f90)
target_link_libraries(stepdrive PRIVATE IGLOOL FiNeR::FiNeR)
set_target_properties(stepdrive PROPERTIES
    LINKER_LANGUAGE Fortran
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
if(USE_TECIO)
    target_link_libraries(stepdrive PRIVATE -pthread)
endif()
if(USE_OPENMP)
    set_target_properties(stepdrive PROPERTIES
        COMPILE_FLAGS "${OpenMP_Fortran_FLAGS}"
        LINK_FLAGS    "${OpenMP_Fortran_FLAGS}")
endif()
# blocksweep plays a parent's role in block mode (an owner map, the ghost ring, steady sweeps) on a frozen gas;
# its cases are tests/mpi/block-*.
add_executable(blocksweep support/blocksweep.f90)
target_link_libraries(blocksweep PRIVATE IGLOOL FiNeR::FiNeR)
set_target_properties(blocksweep PROPERTIES
    LINKER_LANGUAGE Fortran
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
if(USE_TECIO)
    target_link_libraries(blocksweep PRIVATE -pthread)
endif()
if(USE_OPENMP)
    set_target_properties(blocksweep PROPERTIES
        COMPILE_FLAGS "${OpenMP_Fortran_FLAGS}"
        LINK_FLAGS    "${OpenMP_Fortran_FLAGS}")
endif()
# rank_compare.py, the comparison of IGLOO's particle files of the block-mode gates (and of hydra's), on fake OUTPUT
# directories: GREEN on a one-rank set against its block-mode form, then each planted RED.
add_test(NAME rank-compare COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/test_rank_compare.py)
set_tests_properties(rank-compare PROPERTIES LABELS "unit;infrastructure")
# steady_rank.py, the hand-over rule of the steady block-mode gates, on hand-made one-rank paths: one hand-over on a
# path along +x, rows by distance, a path back across the face and a start on the face refused.
add_test(NAME steady-rank-tool COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/steady_rank.py --selftest)
set_tests_properties(steady-rank-tool PROPERTIES LABELS "unit;infrastructure")
# A stepdrive case: the driver run(s) and the oracle are the case's check.py (it gets the driver's path).
function(igloo_step_case name casedir labels)
    add_test(NAME ${name}
        COMMAND bash -c "ulimit -s unlimited; rm -rf OUTPUT; mkdir -p OUTPUT; python3 -B check.py ${CMAKE_CURRENT_BINARY_DIR}/stepdrive"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/${casedir}")
    set_tests_properties(${name} PROPERTIES
        LABELS "${labels}"
        ENVIRONMENT "OMP_NUM_THREADS=4;KMP_STACKSIZE=100M;IGLOO_ERROR_STOP_RC=${IGLOO_ERROR_STOP_RC};IGLOO_EXE=$<TARGET_FILE:IGLOO>"
        TIMEOUT 600)
endfunction()

# Repeatability case: run the harness in an ISOLATED case dir, then the shared oracle.
# The dirs under repeatability/ symlink INPUT to their parent e2e case (as khrt-e2e-euler
# does) and carry their own input.ini, so these tests never share an OUTPUT/ with the
# single-sweep cases -- which they otherwise would clobber under `ctest -j`.
# A non-empty `gasfile` additionally runs the 3-sweep gas-refresh cycle.
# Its rc gate is igloo_e2e_case's: any non-zero exit of the harness fails the case.
# A case the solver must REFUSE at setup. The e2e helper cannot host one: its rc test fails any
# non-zero exit, and a refusal's exit is the runtime's `error stop` code. tools/check_refusal.py needs
# exit == IGLOO_ERROR_STOP_RC (below) AND the expected text in stderr (the error-stop payload that
# ended the run) AND nothing set up past the choke point (no "Placing particles"/"Compute particles
# dynamics", no OUTPUT/*.dat) -- a green solver fails it on every count (as drag-stokes's own output
# does, refusals/INFO.md).
#
# That exit code belongs to the compiler's runtime, not to IGLOO: measured 128 under ifx 2023.1,
# ifx 2026.1 and ifort, 1 under gfortran 12.2 -- so a gate that hard-codes 128 fails every refusal
# of a gfortran build on the code alone, with the right payload in stderr. The code is probed, not
# tabulated by compiler ID. A code outside 1..128 cannot be told apart from a clean run (0) or a
# signal death (128+N).
try_run(IGLOO_ERROR_STOP_RC _stop_code_probe_built
    "${CMAKE_CURRENT_BINARY_DIR}/stop_code_probe"
    "${CMAKE_CURRENT_SOURCE_DIR}/tools/stop_code_probe.f90"
    COMPILE_OUTPUT_VARIABLE _stop_code_probe_log)
if(NOT _stop_code_probe_built OR NOT IGLOO_ERROR_STOP_RC MATCHES "^[0-9]+$"
   OR IGLOO_ERROR_STOP_RC LESS 1 OR IGLOO_ERROR_STOP_RC GREATER 128)
    message(FATAL_ERROR "tools/stop_code_probe.f90 gave '${IGLOO_ERROR_STOP_RC}', not an exit code "
        "in 1..128: the refusal gate cannot separate this compiler's `error stop` from a clean run "
        "or a signal death.\n${_stop_code_probe_log}")
endif()
message(STATUS "error stop exit code (${CMAKE_Fortran_COMPILER_ID}): ${IGLOO_ERROR_STOP_RC}")

function(igloo_refusal_case name casedir expected labels)
    add_test(NAME ${name}
        COMMAND bash -c "ulimit -s unlimited; rm -rf OUTPUT; mkdir -p OUTPUT; $<TARGET_FILE:IGLOO> 1>run_out.txt 2>run_err.txt; echo $? > rc.txt; python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_refusal.py \"${expected}\""
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/${casedir}")
    set_tests_properties(${name} PROPERTIES
        LABELS "${labels}"
        ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M;IGLOO_ERROR_STOP_RC=${IGLOO_ERROR_STOP_RC};IGLOO_EXE=$<TARGET_FILE:IGLOO>"
        TIMEOUT 120)
endfunction()
# A case the solver must STOP at a parcel's injection, past setup: tools/check_refusal.py --at-injection needs the same
# exit and stop payload as a refusal, "Placing particles" in the log and no "Stop condition" line.
function(igloo_injection_stop_case name casedir expected labels)
    add_test(NAME ${name}
        COMMAND bash -c "ulimit -s unlimited; rm -rf OUTPUT; mkdir -p OUTPUT; $<TARGET_FILE:IGLOO> 1>run_out.txt 2>run_err.txt; echo $? > rc.txt; python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_refusal.py --at-injection \"${expected}\""
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/${casedir}")
    set_tests_properties(${name} PROPERTIES
        LABELS "${labels}"
        ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M;IGLOO_ERROR_STOP_RC=${IGLOO_ERROR_STOP_RC};IGLOO_EXE=$<TARGET_FILE:IGLOO>"
        TIMEOUT 120)
endfunction()
function(igloo_twosweep_case name casedir labels gasfile)
    set(_oracle "python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_twosweep.py")
    set(_run "${CMAKE_CURRENT_BINARY_DIR}/twosweep")
    igloo_rc_gate(_gate harness)
    set(_cmd "ulimit -s unlimited; rm -rf OUTPUT; mkdir -p OUTPUT; ${_run} 1>run_out.txt 2>run_err.txt; ${_gate}; ${_oracle} steady || exit 1")
    if(NOT "${gasfile}" STREQUAL "")
        igloo_rc_gate(_gate gas-cycle)
        string(APPEND _cmd "; rm -rf OUTPUT; mkdir -p OUTPUT; ${_run} ${gasfile} 1>run_out_gas.txt 2>run_err_gas.txt; ${_gate}; ${_oracle} gas-cycle || exit 1")
    endif()
    add_test(NAME ${name} COMMAND bash -c "${_cmd}"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/${casedir}")
    set_tests_properties(${name} PROPERTIES
        LABELS "${labels}"
        ENVIRONMENT "OMP_NUM_THREADS=5;KMP_STACKSIZE=100M"
        TIMEOUT 900)
endfunction()
# Thread-count invariance of a serial case (tools/check_threads_case.py): its input.ini run at 1, 2 and 5 threads in
# <case>/threads-omp<N>/ (never the case's own OUTPUT/), the thread witness, every .dat byte for byte the 1-thread
# run's, every .tec within 1e-12 of the field scale, the case's check.py on the 1-thread run.
function(igloo_threads_case name casedir labels)
    add_test(NAME ${name}
        COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_threads_case.py
                ${CMAKE_CURRENT_SOURCE_DIR}/${casedir} $<TARGET_FILE:IGLOO>
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/${casedir}")
    set_tests_properties(${name} PROPERTIES
        LABELS "${labels}"
        ENVIRONMENT "KMP_STACKSIZE=100M;IGLOO_EXE=$<TARGET_FILE:IGLOO>"
        TIMEOUT 900)
endfunction()

# Seven of the two-sweep cases and what each exercises:
#   drag-stokes   simplest ord1 path, on none of the leak paths -- a REGRESSION gate
#   db-injection  assigned stream => the *Inj capture path
#   d2law         evaporation destroys d
#   khrt          children => counts + brkupVar
#   vie-plait     a gas-order=2 case => accumulator shape
#   etab          ETAB event breakup, a second event model on the shed/resize path
#   tab           TAB event breakup -- its child-size sampler draws from the RNG stream (see below)
# TAB's child-size sampler draws inside the OMP region from the parcel's own RNG stream
# (Lib_Statistics::rngSeedFor/rngNext), so `tab-e2e` is reproducible run to run and gateable (the
# intrinsic random_number there is neither), and `repeat-tab` is the gate that proves it.
# `test_rng_stream` covers the stream contract itself -- distinctness, reproducibility,
# uniformity -- which no e2e case can see, because one shared seed would reproduce perfectly
# and pass every e2e gate.
igloo_twosweep_case(repeat-drag-stokes  repeatability/drag-stokes
                    "e2e;repeatability;standard"       "INPUT/solfile.tec")
# repeat-drag-stokes-time-end: drag-stokes's parcels stopped by time-end at 12 ms, inside the box in the original gas
# and at the outlet in the gas cycle's middle sweep: sweeps that end inside, at the outlet (code 400), inside. RED on a
# reset_state that keeps the exit code: sweep 2's time-end records print code 400 (outloc 25 of 25 records differ).
igloo_twosweep_case(repeat-drag-stokes-time-end repeatability/drag-stokes-time-end
                    "e2e;repeatability;standard"       "INPUT/solfile.tec")
# repeat-drag-stokes-dopri5: two sweeps at OMP 5 with the explicit solver. Gates the scatter
# cloud's determinism on the DOPRI5 path: solout's scatter accumulator reads x - xold, and
# dopri5.f keeps XOLD in COMMON /CONDO5/ (THREADPRIVATE), SOLOUT receiving the thread-private
# copy XOLDS. RED on a DOPRI5 whose /CONDO5/ XOLD is shared by every thread: scatter-A.dat
# differs run to run at OMP 5 (372/366/348 rows), identical at OMP 1.
igloo_twosweep_case(repeat-drag-stokes-dopri5 repeatability/drag-stokes-dopri5
                    "e2e;repeatability;standard"       "")
igloo_twosweep_case(repeat-db-injection repeatability/db-injection
                    "e2e;repeatability;infrastructure" "")
igloo_twosweep_case(repeat-two-mat      repeatability/two-mat
                    "e2e;repeatability;infrastructure" "")
igloo_twosweep_case(repeat-d2law        repeatability/d2law
                    "e2e;repeatability;evaporation"    "")
igloo_twosweep_case(repeat-khrt         repeatability/khrt
                    "e2e;repeatability;breakup"        "")
igloo_twosweep_case(repeat-vie-plait    repeatability/vie-plait
                    "e2e;repeatability;standard"       "INPUT/solfile.tec")
igloo_twosweep_case(repeat-etab         repeatability/etab
                    "e2e;repeatability;breakup"        "")
igloo_twosweep_case(repeat-tab          repeatability/tab
                    "e2e;repeatability;breakup"        "")
# repeat-tab-dopri5: TAB breakup on the explicit solver at OMP 5 -- the physically consequential
# half of a shared XOLD: solout advances the TAB oscillator by x - xold, so with DOPRI5's XOLD in a
# COMMON block shared by every thread the breakup timing depends on the other threads' steps.
# Sweep 1 must reproduce sweep 0 (trajectories, exits, scatter, source); RED on that shared XOLD.
igloo_twosweep_case(repeat-tab-dopri5   repeatability/tab-dopri5
                    "e2e;repeatability;breakup"        "")
# repeat-solid-box: model 6's phase and frozen fraction are re-derived at injection every sweep.
igloo_twosweep_case(repeat-solid-box    repeatability/solid-box
                    "e2e;repeatability;solidification" "")
# repeat-evap-breakup: ODE model 4's droplet mass and number rate are re-seeded at injection every sweep.
igloo_twosweep_case(repeat-evap-breakup repeatability/evap-breakup
                    "e2e;repeatability;evaporation;breakup" "")
# repeat-swirl-wedge: the twin on a wedge (Nk = 1, the sector fold): the setup-time wedge state survives a
# solve, every DB parcel's azimuthal velocity is restored at injection; plus the gas-refresh cycle.
igloo_twosweep_case(repeat-swirl-wedge  repeatability/swirl-wedge
                    "e2e;repeatability;axisym" "INPUT/solfile.tec")
# repeat-burn-box-residue: the combustion product's group is emptied every sweep (its residues are born by the solve).
igloo_twosweep_case(repeat-burn-box-residue repeatability/burn-box-residue
                    "e2e;repeatability;combustion" "")
# repeat-chimera-shift: the chimera cut cells' records are zeroed every sweep. RED with them zeroed on the first sweep
# only: sweep 1's euler1 2.6e-2, source 9.4e-5 of the scale from sweep 0's.
igloo_twosweep_case(repeat-chimera-shift repeatability/chimera-shift
                    "e2e;repeatability;chimera" "")
# out-sweep, out-sweep-wall: the non-writing sweep of set_output (support/outsweep.f90): sweeps written, not written,
# written, then a reference run in ref-all/ with every sweep written; the non-writing sweep's arrays and printed lines
# and the written sweeps' files are the reference's same sweep, byte for byte. One thread: the grid sums are ATOMIC
# updates. RED with the outloc open ungated (the run aborts), a planted one-ulp source change (S2: 1 value), the
# sizing pass skipped (S6) and partFileName without its tag (S5: no -s2 or -n particle file).
add_executable(outsweep support/outsweep.f90)
target_link_libraries(outsweep PRIVATE IGLOOL FiNeR::FiNeR)
set_target_properties(outsweep PROPERTIES
    LINKER_LANGUAGE Fortran
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
if(USE_TECIO)
    target_link_libraries(outsweep PRIVATE -pthread)
endif()
if(USE_OPENMP)
    set_target_properties(outsweep PROPERTIES
        COMPILE_FLAGS "${OpenMP_Fortran_FLAGS}"
        LINK_FLAGS    "${OpenMP_Fortran_FLAGS}")
endif()
igloo_rc_gate(_outsweep_gate outsweep)
function(igloo_outsweep_case name casedir kinds grids)
    add_test(NAME ${name}
        COMMAND bash -c "ulimit -s unlimited; rm -rf OUTPUT ref-all; mkdir -p OUTPUT ref-all/OUTPUT; ln -s ../INPUT ref-all/INPUT; ln -s ../input.ini ref-all/input.ini; ${CMAKE_CURRENT_BINARY_DIR}/outsweep 1>run_out.txt 2>run_err.txt; ${_outsweep_gate}; cd ref-all; ${CMAKE_CURRENT_BINARY_DIR}/outsweep all 1>run_out.txt 2>run_err.txt; ${_outsweep_gate}; cd ..; python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_outsweep.py A ${kinds} ${grids}"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/${casedir}")
    set_tests_properties(${name} PROPERTIES
        LABELS "e2e;repeatability;io"
        ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
        TIMEOUT 900)
endfunction()
igloo_outsweep_case(out-sweep repeatability/out-sweep trajectories,outloc,planes,snapshot,scatter,injection source,euler1)
igloo_outsweep_case(out-sweep-wall repeatability/out-sweep-wall trajectories,outloc,scatter,injection source,wall)
# out-sweep-stop: a parcel that never leaves stops the run in a sweep without files as in a written one (its rows
# counted, not stored); the stop is the oracle, so the exit codes go to OUTPUT/rc.txt instead of the rc gate.
# RED: rec_push and rec_emit returning at once in a sweep without files (the parcel runs on, sweep 1 stops).
add_test(NAME out-sweep-stop
    COMMAND bash -c "ulimit -s unlimited; rm -rf OUTPUT ref-all; mkdir -p OUTPUT ref-all/OUTPUT; ln -s ../INPUT ref-all/INPUT; ln -s ../input.ini ref-all/input.ini; ${CMAKE_CURRENT_BINARY_DIR}/outsweep first 1>run_out.txt 2>run_err.txt; echo $? > OUTPUT/rc.txt; cd ref-all; ${CMAKE_CURRENT_BINARY_DIR}/outsweep all 1>run_out.txt 2>run_err.txt; echo $? > OUTPUT/rc.txt; cd ..; python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_outsweep_stop.py"
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/repeatability/out-sweep-stop")
set_tests_properties(out-sweep-stop PROPERTIES
    LABELS "e2e;repeatability;io"
    ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
    TIMEOUT 300)
# docs/user/reference/registry.md is DocGen OUTPUT that is also TRACKED, so it can silently
# disagree with the registry it documents. Regenerate
# into the build tree and diff. Kind 8 (contract meta-test): no physics, no figure.
add_test(NAME registry-docs COMMAND ${CMAKE_COMMAND}
    -DDOCGEN=$<TARGET_FILE:DocGen>
    -DTRACKED=${CMAKE_SOURCE_DIR}/docs/user/reference/registry.md
    -DGENERATED=${CMAKE_CURRENT_BINARY_DIR}/registry_generated.md
    -P ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_registry.cmake)
set_tests_properties(registry-docs PROPERTIES
    LABELS "unit;infrastructure;docs"
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
# exe-per-tree: every test runs this tree's executables (<source>/bin/ holds a published copy another tree's
# build can replace mid-run); helper registrations carry IGLOO_EXE; no test script builds the shared path.
add_test(NAME exe-per-tree COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_exe_per_tree.py
    ${CMAKE_CURRENT_BINARY_DIR}/CTestTestfile.cmake ${CMAKE_SOURCE_DIR})
set_tests_properties(exe-per-tree PROPERTIES
    LABELS "unit;infrastructure;build"
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
# e2e-rc-gate: the e2e command around a probe that ends on a run-time error (an exit code below 128) and writes no
# OUTPUT/; passes only when the exit-code gate stops the command and the oracle never runs.
add_executable(crash_code_probe tools/crash_code_probe.f90)
igloo_e2e_command(_rc "$<TARGET_FILE:crash_code_probe>")
add_test(NAME e2e-rc-gate COMMAND bash -c "${_rc}"
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/infrastructure/rc-gate")
set_tests_properties(e2e-rc-gate PROPERTIES
    LABELS "unit;infrastructure;harness"
    PASS_REGULAR_EXPRESSION "\\[FAIL\\] solver exit [0-9]+"
    FAIL_REGULAR_EXPRESSION "\\[PASS\\] rc-gate"
    TIMEOUT 60)
# lint-test-inputs: every test INI separates list values by one blank (FiNeR counts blanks + 1) and is ASCII.
add_test(NAME lint-test-inputs COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/lint_inputs.py
    ${CMAKE_CURRENT_SOURCE_DIR})
set_tests_properties(lint-test-inputs PROPERTIES
    LABELS "unit;infrastructure;lint"
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
# psd-plane-tool: scripts/psd_plane.py on a synthetic planes file whose flows, mean diameters and quantiles are
# known in closed form (forward and net crossings, a disc and an annulus, a second plane it must not read).
add_test(NAME psd-plane-tool COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/test_psd_plane.py)
set_tests_properties(psd-plane-tool PROPERTIES LABELS "unit;infrastructure;output")
# thin-block-ord2: at gas order 2 a block one cell thick along x or y (3D, 2D) fills its ghost ring, faces, edges and
# corners, from its own cells: every ring entry and node against its known value; two solves at different heap fills
add_test(NAME thin-block-ord2 COMMAND python3 -B check.py $<TARGET_FILE:IGLOO> $<TARGET_FILE:blocksweep>
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/infrastructure/thin-block-ord2")
set_tests_properties(thin-block-ord2 PROPERTIES LABELS "e2e;infrastructure;interp" TIMEOUT 600)
# every component of obj_particle in pack_parcel, unpack_parcel and test_packet's setter
add_test(NAME packet-fields COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_packet_fields.py
                                    ${CMAKE_SOURCE_DIR}/src/lib)
set_tests_properties(packet-fields PROPERTIES LABELS "unit;infrastructure;mpi")
# history-census: the test pages and sources carry no ledger id, plan tag, date, hash or chronology; the plants
# refute the census. It lists the files with git and is skipped outside a git checkout.
add_test(NAME history-census COMMAND bash -c "python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/history_census.py --plants ${CMAKE_CURRENT_SOURCE_DIR}/tools/history_census_plants.txt && python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/history_census.py")
set_tests_properties(history-census PROPERTIES
    LABELS "unit;infrastructure;docs"
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    SKIP_RETURN_CODE 77)
# db-injection: DB ("assigned position") injection; RED on a DB pinning that writes unallocated stateVar(4:6): SIGSEGV
igloo_e2e_case(db-injection infrastructure/db-injection "e2e;infrastructure;injection")
# db-code-404: assigned positions on a boundary file with 404 on the outlet face run: three parcels out through it
igloo_e2e_case(db-code-404 infrastructure/db-code-404 "e2e;infrastructure;injection")
# db-varrho: database streams without temp0 or a velocity on a density table; RED on a scatter pre-pass that skips
# their injection cell's gas: dNscat 0
igloo_e2e_case(db-varrho infrastructure/db-varrho "e2e;infrastructure;injection")
# db-varrho-ord2: db-varrho at gas-order 2, the stream injected at the gas interpolated at its point (a node: its own
# cell's centre); RED on a scatter pre-pass that skips the injection gas (dNscat 0) or takes the dual cell's first node
igloo_e2e_case(db-varrho-ord2 infrastructure/db-varrho-ord2 "e2e;infrastructure;injection")
# db-gas-interp: database streams without a velocity or temp0 take, at gas order 2, the gas interpolated at
# their point (linear fields; inside a dual cell, on its faces, edges and nodes; both placements on a face)
igloo_e2e_case(db-gas-interp infrastructure/db-gas-interp "e2e;infrastructure;injection")
# dual-face-tie: streams starting on a face, an edge or a node of the gas dual mesh take the dual cell of the face
# rule (velocity, gas velocity, closer centre, lowest index) at the injection and every crossing, 4 ulp either side alike, on a
# uniform and a graded deck; RED on the bits deciding (a deposit on the wrong side, a crossing row at the injection)
igloo_e2e_case(dual-face-tie infrastructure/dual-face-tie "e2e;infrastructure;gas")
# ord2-births: residues and breakup children born at gas order 2 far from their parents' last geometry cell take a
# gas dual cell that holds them: the search starts at the parent's dual cell
igloo_e2e_case(ord2-births infrastructure/ord2-births "e2e;infrastructure;gas")
configure_file(infrastructure/ini_pipeline/input.ini ${CMAKE_CURRENT_BINARY_DIR}/input.ini COPYONLY)

# ---------- standard (drag + heat, always-integrated physics) -----------------
igloo_unit_test(test_drag        standard/drag        "unit;standard;drag")
igloo_unit_test(test_drag_lit    standard/drag        "unit;standard;drag")
igloo_unit_test(test_temperature standard/temperature "unit;standard;heat")
igloo_unit_test(test_heat_nu     standard/temperature "unit;standard;heat")
igloo_unit_test(test_radiation   standard/temperature "unit;standard;heat;radiation")

igloo_e2e_case(drag-stokes standard/drag-stokes "e2e;standard;drag")
# drag-morsi, drag-chang: drag-stokes's box with 100 um particles (Re 60 -> 22 across the box), drag = Morsi-Alexander
# or Chang: every printed row against an RK4 quadrature of the slip ODE with the law typed in check.py (Chang =
# Clift-Gauvin, [Shim06] eq. 18; Morsi-Alexander, [MA72]'s appendix). RED: Morsi-Alexander's band-4
# a2 46.5 -> 45.6 (3.9e-2 m/s), the law swapped to Schiller-Naumann (5.3e-2 and 1.3e-3 m/s against about 5e-7).
igloo_e2e_case(drag-morsi  standard/drag-morsi  "e2e;standard;drag")
igloo_e2e_case(drag-chang  standard/drag-chang  "e2e;standard;drag")
igloo_e2e_case(temp-relax  standard/temp-relax  "e2e;standard;heat")
# temp-relax-varcp: the enthalpy state on a varying-cp table from 250 K; heating and cooling below, inside and above it.
igloo_e2e_case(temp-relax-varcp standard/temp-relax-varcp "e2e;standard;heat")
# temp-relax-varcp-euler: the same run with out-file = ALL: the Eulerian temperature of every cell against the
# table's T of the time-mean enthalpy over the residence (the moment ratio of model 1 under a varying cp).
igloo_e2e_case(temp-relax-varcp-euler standard/temp-relax-varcp-euler "e2e;standard;heat;euler")
# temp-relax-varrho: the same with a varying density; the diameter follows d(T) at constant mass.
igloo_e2e_case(temp-relax-varrho standard/temp-relax-varrho "e2e;standard;heat")
igloo_e2e_case(body-force  standard/body-force  "e2e;standard;drag")
# body-force-z: body-force with g along -z and T rising along z: the drift crosses k-faces, the parcel's T relaxes
# toward the temperature of the k-layer that holds it (a parcel placed in the wrong cell after a crossing is seen).
igloo_e2e_case(body-force-z standard/body-force-z "e2e;standard;drag")
igloo_e2e_case(conv-nu     standard/conv-nu     "e2e;standard;heat")
# conv-nu-<law>: conv-nu's constant-slip state under JAXA2, JAXA3, JAXA4 and Kavanau-Drake (Ma = 5.2e-4 > 0): T on
# the printed time against the exact exponential with the law as NASA-SP-8039 Table II prints it.
igloo_e2e_case(conv-nu-jaxa2 standard/conv-nu-jaxa2 "e2e;standard;heat")
igloo_e2e_case(conv-nu-jaxa3 standard/conv-nu-jaxa3 "e2e;standard;heat")
igloo_e2e_case(conv-nu-jaxa4 standard/conv-nu-jaxa4 "e2e;standard;heat")
igloo_e2e_case(conv-nu-kd    standard/conv-nu-kd    "e2e;standard;heat")
# rad-cool: radiation the only heat exchange (NoHeat, zero slip): every row against the closed form of
# dT/dt = -a (T^4 - T_g^4) in x, the exit temperature and the energy deposit.
igloo_e2e_case(rad-cool standard/rad-cool "e2e;standard;heat;radiation")
# emissivity-cap: rad-cool with emissivity 1.5, cut to 1.0 with one warning; rad-cool's oracle at 1.0.
igloo_e2e_case(emissivity-cap standard/emissivity-cap "e2e;standard;heat;radiation")
# rad-cool-epscol: rad-cool with the emissivity a properties.dat column, eps(T) = T/3000 at the particle's temperature
# (rows above 1 cut with one warning): the closed form of dT/dt = -A T (T^4 - T_g^4), the exit and the deposit.
igloo_e2e_case(rad-cool-epscol standard/rad-cool-epscol "e2e;standard;heat;radiation")
# rad-foreign-key: drag-stokes plus an [ICE-Physics] emissivity: every artefact equal to drag-stokes's.
igloo_e2e_case(rad-foreign-key standard/rad-foreign-key "e2e;standard;radiation;io")
igloo_e2e_case(vie-plait   standard/vie-plait   "e2e;standard;drag;gas")
# vie-plait-dense: vie-plait's field with 250 strands from the inlet face (gas-order 2, 3D): vie-plait's closed
# form on every row of every strand, the side-face exits it predicts, and the source totals (momentum, kinetic
# energy) against the strands' telescoped flows.
igloo_e2e_case(vie-plait-dense standard/vie-plait-dense "e2e;standard;drag;gas;source")
# swirl-wedge: solid-body swirl on an annular axisymmetric wedge (mesh2D + axisym), three DB
# parcels with prescribed wp -- the quantitative gate on the 2.5D fold: r, w_p,
# v_r and the unwrapped azimuth against the exact cylindrical ODE, tolerances = the derived
# 2.5D frame-error budget. RED with the fold rotating position only; omega = 0 fails G2. G7: a print-ds sibling
# (ref-ds/) writes two rows at one t at every fold, as many pairs as the log's fold count (RED without them: 0).
igloo_e2e_case(swirl-wedge standard/swirl-wedge "e2e;standard;drag;gas;axisym")
# swirl-wedge-deposit: the same run with out-file ALL and mollify off -- the source and euler
# fields under swirl. Radial bands isolate P3 from P1+P2:
# F_r/F_theta per band against the force integral mdot*int (v - g)/tau dt along the exact
# trajectory, E against the kinetic drop, per-cell v_p/w_p against the path average, band mass.
# RED on the Cartesian deposit (325/382 cells, v_p misses -w sin theta) and on a meridian-
# COMPONENT difference (F_r sign flips: the frame terms w^2/r are not force on the gas).
igloo_e2e_case(swirl-wedge-deposit standard/swirl-wedge-deposit "e2e;standard;drag;gas;axisym;euler")
# swirl-wedge-spin: one over-spun parcel (wp = 2 at r = 0.2, up = 0.05) -- the fold's many-sector case. The
# containment test carries the azimuth band (isPointInsideCell sectorOut), so every segment ends at the sector edge
# and folds by ONE sector. Gates the run's fold witness against the oracle sweep (79 sectors, no multi-sector fold),
# the trajectory (u is a state, not the clock) and the eulerian mass per geo cell against the oracle residence
# projected with the solver's dual-to-geo rule. RED on an azimuth-blind point-in-cell test: no witness, first cells
# +33 % / -37 %.
igloo_e2e_case(swirl-wedge-spin standard/swirl-wedge-spin "e2e;standard;drag;gas;axisym;euler")
# swirl-wedge-ord1: swirl-wedge at gas-order 1, the cell's meridian-frame velocity rotated to the parcel's azimuth;
# oracle: swirl-wedge's ODE with the cell-wise swirl W_c(j), switched at the radial face planes.
igloo_e2e_case(swirl-wedge-ord1 standard/swirl-wedge-ord1 "e2e;standard;drag;gas;axisym")
# no-exchange: drag = NoDrag and heat-transfer = NoHeat on the shared box, the inlet carrying both slips
# (1 against 10 m/s, 300 against 600 K). Every trajectory row and every exit keeps the injection
# u and T to the last printed digit, and the momentum/energy source is exactly 0.0 in every cell.
# RED on a binary without the two tokens: refused at setup (exit 128, nothing integrated).
igloo_e2e_case(no-exchange standard/no-exchange "e2e;standard;drag;heat")
# scatter-weight: drag-stokes's case (INPUT symlinked) with out-time. Each parcel's scatter markers N against
# its residence time: N = floor(X), X = frac(ID*phi) + npdot*t_exit/dNscat, every printed input taken with its
# half-ULP. RED when a step cut at a cell face adds its weight twice: every parcel 2 to 3 markers above the
# bound (X about 10, about sixty cut steps per parcel).
igloo_e2e_case(scatter-weight standard/scatter-weight "e2e;standard;scatter")
# scatter-placement: khrt-stress's case (khrt-e2e's INPUT files linked) with out-file ALL and out-time. The markers
# against the x-faces (at most 3x the faces' share within 1e-6 m), each other (none alike) and U(0,1) in the cell
# (KS p >= 1e-3); each parcel's count floor(frac(ID*phi) + r*tau), r its injected ancestor's rate; each parcel's
# sum of w inside its printed states' bracket of the integral of np dt widened by (TV + M)/r, the brackets' sum
# holding the Euler moment, the sum of w within the parcels' bounds of it. RED on markers at step ends (the three
# placement clauses), on a child taking its own rate or its parent's np at the shed (the count: 675 and 81 of 726
# parcels) and on weights frozen at entry (312 of 726 parcels, the sum).
igloo_e2e_case(scatter-placement standard/scatter-placement "e2e;standard;scatter")
# The output keys on drag-stokes's case: print-dcell = 3 (rows a subset of the plain run's), print-dtime without
# print-dcell (the parcel rule's time limit, replayed on a sibling that writes every segment end, ref-ends/),
# out-traj/out-scatter off (no file, the exits and source unchanged); each plain run in ref-plain/.
igloo_e2e_case(out-dcell3 standard/out-dcell3 "e2e;standard;io")
igloo_e2e_case(out-dtime  standard/out-dtime  "e2e;standard;io")
igloo_e2e_case(out-off    standard/out-off    "e2e;standard;io")
# out-exit-row: drag-stokes's case at gas order 1, print-dcell 1, and eleven siblings run by check.py (gas order 2;
# print-dcell 3; print-dtime with print-dcell; without it a row at every segment end, print-ds 0.9 cell and
# print-dtime 3e-3, each at both orders): every exited parcel's last trajectory row is its exit record's position
# and time, written once; the print-ds and print-dtime rows are the parcel rule's on the every-end run (replay).
# RED with the exit row left to the cadence: 4 of the 6 print-dcell runs; with the rule's reference moved at every
# segment end: the replay under print-dtime (every parcel) and print-ds at gas order 2 (10 parcels).
igloo_e2e_case(out-exit-row standard/out-exit-row "e2e;standard;io")
# psd-*: the injected diameters follow bc.txt column 8 -- a size-distribution file (psd-table) or a
# parametric law -- on a 200 x 100 inlet in the cell-centre mode (one parcel per cell, 20 000 parcels of
# equal mass flow). Kolmogorov-Smirnov and Anderson-Darling at alpha = 1e-3 on each parcel's first
# trajectory row. RED: the table's slash ends a list-directed read (unsupported law "INPUT"); Normal
# clipped instead of truncated, LogNormal spread taken as the log-space sigma, Rosin-Rammler x0 and n
# swapped. One check.py, shared through symlinks; psd-table holds the box.
igloo_e2e_case(psd-table        standard/psd-table        "e2e;standard;injection")
igloo_e2e_case(psd-normal       standard/psd-normal       "e2e;standard;injection")
igloo_e2e_case(psd-lognormal    standard/psd-lognormal    "e2e;standard;injection")
igloo_e2e_case(psd-rosinrammler standard/psd-rosinrammler "e2e;standard;injection")
# psd-bare-token: column 8 names the size-distribution file `psd` -- no '.', no '/' -- in the case
# directory; a one-row table, so every parcel enters at 2*r1 = 24 um exactly. RED on a reader that takes
# only a token holding '.' or '/' as a file: refused at setup (unsupported distribution law: psd).
igloo_e2e_case(psd-bare-token   infrastructure/psd-bare-token "e2e;infrastructure;injection")
# vortex-cloud: ICE's verification case I -- a cloud of 1672 parcels released at the gas velocity into a
# frozen solid-body vortex, stopped at a quarter turn (time-end, out-time). Exact per parcel, z = C(t) z0:
# every time-stamped row within 3e-6 of the closed form (floor 7e-7). One dir per Stokes number, INPUT and
# check.py shared. RED: no drag, tau doubled, seeded at rest, gas-order 1 (1.4e-3 to 1.6 m). At St 1 the check
# replays the parcel rule on two siblings (every segment end; print-ds 0.1 m): RED with the rule's reference moved
# at every segment end, every parcel off.
igloo_e2e_case(vortex-cloud-st0p01 standard/vortex-cloud-st0p01 "e2e;standard;drag;gas")
igloo_e2e_case(vortex-cloud-st0p1  standard/vortex-cloud-st0p1  "e2e;standard;drag;gas")
igloo_e2e_case(vortex-cloud-st1    standard/vortex-cloud-st1    "e2e;standard;drag;gas")
igloo_e2e_case(vortex-cloud-st10   standard/vortex-cloud-st10   "e2e;standard;drag;gas")
# vortex-cloud-3way: the same case solved by ICE and by this tree's IGLOO against the exact solution, through
# hydra's test/vortex-cloud/compare.py --check. Optional: skipped (exit 77) without HYDRADIR, the driver, ICE's
# verification scripts or an ICE binary, so neither suite depends on the other's binary.
add_test(NAME vortex-cloud-3way
    COMMAND bash -c "d=\"$HYDRADIR/test/vortex-cloud/compare.py\"; if [ -z \"$HYDRADIR\" ] || [ ! -f \"$d\" ]; then echo \"[SKIP] HYDRADIR unset or no $d\"; exit 77; fi; IGLOO_DIR=${CMAKE_SOURCE_DIR} IGLOO_BIN=$<TARGET_FILE:IGLOO> python3 -B \"$d\" --check --work ${CMAKE_CURRENT_BINARY_DIR}/vortex-cloud-3way"
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
set_tests_properties(vortex-cloud-3way PROPERTIES
    LABELS "3way;external"
    SKIP_RETURN_CODE 77
    TIMEOUT 3600)

# ---------- evaporation --------------------------------------------------------
igloo_unit_test(test_evaporation evaporation "unit;evaporation")
# test_mhb98_decane: MHB98 Fig.4 decane — the case where their 8 models separate (f2 = eq.19).
# A unit test, not e2e: the paper's drop is at FIXED slip (see the file header).
igloo_unit_test(test_mhb98_decane evaporation "unit;evaporation;val;mhb98;f2")
# test_evap_probes: XE1 the d2-law rate (a halved rate fails), XE2 rhsEvaporation's F(8) < 0, XE3 the ASM Q_G sign.
igloo_unit_test(test_evap_probes evaporation "unit;evaporation")
# The Lv and Cpv columns at the droplet temperature: a table read at T_p acts as the scalar of that value.
igloo_unit_test(test_vapour_tables evaporation "unit;evaporation")
# liquid-conduction = P2T (the parabolic temperature profile inside the drop): test_liquid_p2t calls the right-hand
# sides of ODE models 2 and 4 against the closed form at Re = 0, the infinite-conductivity limit, chi(Pe_L), the
# surface balance with the sensible carry of the evaporated mass, the breakup viscosity as the liquid viscosity,
# radiation inside the balance and the refusal of a liquid viscosity that is not positive. It fails on a right-hand
# side that ignores liquid-conduction: F(7) is 6/5 of the closed form.
igloo_unit_test(test_liquid_p2t evaporation/liquid-p2t "unit;evaporation;p2t")
# boiling = ZGR (Zuo-Gomes-Rutland above the boiling temperature at the local pressure): test_boiling_zgr calls the
# boiling branch, the boiling heat-transfer coefficient and the boiling temperature at the pressure, and the right-hand
# sides of models 2 and 4 at A = 0, against the heat-fed rate of the defining equation, the adiabatic flash
# dm/dT = m c/(L_v - c dT) and the regime switch at T_B.
igloo_unit_test(test_boiling_zgr evaporation/boiling-zgr "unit;evaporation;zgr")
# temp-relax-p2t: temp-relax's drop (Re 0) on the evaporating right-hand side with no mass transfer (a vapour of saturation pressure 0) and
# liquid-conduction = P2T, k_l = k_g: T(x) relaxes with 1.2 times the uniform drop's time constant, and the trajectory's
# surface-temperature column holds (5 T + T_g)/6 on every row. It fails on a solver that refuses P2T at setup (no
# output) and on a right-hand side that ignores it.
igloo_e2e_case(temp-relax-p2t evaporation/temp-relax-p2t "e2e;evaporation;p2t")
# temp-relax-p2t-kcol: temp-relax-p2t with its liquid conductivity a properties.dat column, k_l = B T, taken at the mean
# temperature: T(x) against the closed form of tau_ITC (1 + k_g/(5 B T)), the surface column against
# (5 T + zeta T_g)/(5 + zeta) on every row. It fails on a solver that ignores the column (refused at setup: no k-liq).
igloo_e2e_case(temp-relax-p2t-kcol evaporation/temp-relax-p2t-kcol "e2e;evaporation;p2t")
# temp-relax-p2t-mucol: a P2T drop under slip (Re 18 down to 1.25) with its liquid viscosity a properties.dat column:
# the surface column on every row against the root of the surface balance with mu_l at the surface temperature
# (Abramzon-Sirignano eqs. 30, 32, 39 typed in check.py). RED with the column's flag not wired to the group (mu_l = 0:
# no root, every parcel ends at injection; without that refusal chi = 2.72, T_s -23.49 K) and with mu_l at the mean
# temperature (+19.65 K).
igloo_e2e_case(temp-relax-p2t-mucol evaporation/temp-relax-p2t-mucol "e2e;evaporation;p2t")
# boiling-zgr-flash, -hot, -switch: a superheated water drop at Re 0 under boiling = ZGR in the box gas (600 K, 2.07 bar)
# against the boiling branch integrated with scipy (tools/zgr_oracle.py): the adiabatic flash (T_B = T_g: the identity
# m (L_v - c (T - T_B)) constant and T(x)), the boiling in a gas 150 K above T_B (T(x), m(x)), and the switch at T_B into
# the classical model to the burnout (u_g 1 m/s, d0 20 um). They fail on a solver that refuses boiling = ZGR at setup.
igloo_e2e_case(boiling-zgr-flash evaporation/boiling-zgr-flash "e2e;evaporation;zgr")
igloo_e2e_case(boiling-zgr-hot evaporation/boiling-zgr-hot "e2e;evaporation;zgr")
igloo_e2e_case(boiling-zgr-switch evaporation/boiling-zgr-switch "e2e;evaporation;zgr")
igloo_e2e_case(d2law evaporation/d2law "e2e;evaporation")
# threads-d2law: d2law at 1, 2 and 5 threads (evaporating parcels, the mass source).
igloo_threads_case(threads-d2law evaporation/d2law "e2e;evaporation;omp")
# d2law-line: Tier-V analytic line — cp_p x100 freezes B_T so K is a pure
# closed form of the inputs (Godsave/Spalding); companion to the run-conditioned d2law.
igloo_e2e_case(d2law-line evaporation/d2law-line "e2e;evaporation;val;d2line")
# burnout-threshold: 25 drops of 0.1-10 um under the d2-law, the burnout mass min(1e-6 m0, 1e-20 kg) on both sides
# of m0 = 1e-14 kg: the remnant d_p <= d(m_b) and the full life against the closed form.
igloo_e2e_case(burnout-threshold evaporation/burnout-threshold "e2e;evaporation;burnout")
# burnout-ord2-slab: four water drops evaporate to burnout at gas order 2 on a planar slab with the default ODE
# tolerances, whose Newton trial states leave the domain: the run ends clean, every drop on a burnout record with its
# mass handed to the gas.
igloo_e2e_case(burnout-ord2-slab evaporation/burnout-ord2-slab "e2e;evaporation;burnout;gas")
# d2law-varcp: d2law with a varying cp (the enthalpy state under evaporation): d2law's mass-rate oracle, the enthalpy
# history along the measured diameter, and the energy deposit at the table's enthalpy.
igloo_e2e_case(d2law-varcp evaporation/d2law-varcp "e2e;evaporation;heat")
# test_interface_lk, lk-neq: Langmuir-Knudsen non-equilibrium interface (Miller-Harstad-Bellan 1998)
igloo_unit_test(test_interface_lk evaporation/interface-neq "unit;evaporation;lk")
igloo_e2e_case(lk-neq evaporation/lk-neq "e2e;evaporation")
# cemb-box, asm-box: lk-neq's droplet at half the gas speed under CEM-B (the 1/3-rule film) and the
# Abramzon-Sirignano model: d^2 (and, for ASM, T) against the models' rate laws along the measured state.
igloo_e2e_case(cemb-box evaporation/cemb-box "e2e;evaporation")
igloo_e2e_case(asm-box evaporation/asm-box "e2e;evaporation")
# test_tc_analytic, tc-box: Tonini-Cossali analytical evaporation (TC2012 Stefan-Fuchs; Antonov 2024 eq.9)
igloo_unit_test(test_tc_analytic evaporation/tc-analytic "unit;evaporation;tc")
igloo_e2e_case(tc-box evaporation/tc-box "e2e;evaporation")
# datum-abs: tc-box with an ABSOLUTE (Enthalpy_abs) table -- the table datum hOff must reach the gas
# energy source and nothing else (E_abs - E_rel == hOff*wdot; the gate runs the relative sibling
# itself into ref-rel/). RED on a solver whose energy source leaves hOff out (residual = 100 % of scale).
igloo_e2e_case(datum-abs evaporation/datum-abs "e2e;evaporation")
# boiling-temperature-key: tc-box under the canonical key name; check.py runs tc-box (the alias Tboil)
# as a sibling and requires identical source.tec and exit records. RED on a Tboil-only reader: setup stops.
igloo_e2e_case(boiling-temperature-key evaporation/boiling-temperature-key "e2e;evaporation")
# atlas-line: tc-box with its constants on the material line as ATLAS GPB writes it, with those of every model the
# case does not run; check.py runs tc-box (its constants in input.ini) as a sibling and requires identical outputs.
igloo_e2e_case(atlas-line evaporation/atlas-line "e2e;evaporation")
# scatter-weight-evap: scatter-weight's oracle on tc-box's evaporating drops (ODE model 2, the mass an ODE
# state, the number rate constant). RED when a cut step adds its weight twice: 22 to 23 markers above the
# bound on every parcel (X about 91).
igloo_e2e_case(scatter-weight-evap evaporation/scatter-weight-evap "e2e;evaporation;scatter")
# mhb98-water: VALIDATION vs a paper's own case — single water droplet vs
# Miller-Harstad-Bellan 1998 Fig.2 (exp. Ranz-Marshall 1952b). Gate = IGLOO-vs-LK-kernel
# (tight); the digitized experiment is a NON-gating overlay in verify.py. L1: a sibling without row keys (ref-last/)
# ends every droplet's trajectory once at its burnout record (RED before the parcel rule: the last crossing before).
igloo_e2e_case(mhb98-water evaporation/mhb98-water "e2e;evaporation;val;mhb98")
# mhb98-water-psat: the same droplet with p_sat from the Psat column ATLAS GPB writes for water (its
# CP-psat-water table, byte for byte) -- the tabulated p_sat on the CEM + LK path. RED with the column
# zeroed: no tabulation reported, wet-bulb 282.33 K (the Clausius-Clapeyron case's) instead of 281.31 K.
igloo_e2e_case(mhb98-water-psat evaporation/mhb98-water-psat "e2e;evaporation;mhb98")
# mhb98-water-blowing: mhb98-water with evaporation-blowing = LK: the wet-bulb identity with MHB98's f2, the f2-free form off,
# and the shifts of K and T_wb against a no-blowing sibling (ref-noblow/) and a coupled droplet kernel.
igloo_e2e_case(mhb98-water-blowing evaporation/mhb98-water-blowing "e2e;evaporation;mhb98")
# tc-hexadecane: Tonini-Cossali n-hexadecane, TC2012 Fig.11 — a VARIABLE-density case (thermal swelling) on the
# T-dependent-property path end to end. RED on the density table left unallocated (a segfault).
# Gate = TC mass rate + swelling; digitized curves non-gating.
igloo_e2e_case(tc-hexadecane evaporation/tc-hexadecane "e2e;evaporation;val;tc")
# tc-box-euler: the equivalent-Eulerian field of a MASS-LOSING material (ODE model 2). tc-box's case
# with out-file = ALL and mollify = off: the model-2/5/8 branch of computeEulField (burn-box-euler gates
# model 5, burn-box-cap model 8; body-evap-m2 and body-burn-m5 write the field unread).
# Oracle is the per-cell ratio rho_p/n_p (the time-mean droplet mass, an
# INTENSIVE quantity) against the two trajectory rows bounding the cell. RED without the npdot
# factor: E3 reads 1.0 (ratio is 1/npdot ~ 2e-8 of the truth), u_p = 5.0e8 m/s, T_p = 1.5e10 K.
# Every oracle quantity is bit-stable at OMP 1/2/5 -- each parcel rides its own (j,k) column.
igloo_e2e_case(tc-box-euler evaporation/tc-box-euler "e2e;evaporation;euler")
# euler-at-rest: a drop at rest (no path) in a gas at rest, the d2 law with blowing (T constant): the field holds
# npdot t_life and npdot (2/5) m0 t_life, T_p = T0 and u_p = 0, at both gas orders; through the speeds 1e-25 ..
# 1e-6 m/s the count and mass stay, the energy steps across the path threshold by the path mean less the time mean;
# a heating drop's energy on the time integral within the trapezoid's bound; a drop that heats while it evaporates
# keeps its start temperature; a drop that nucleates at rest is weighed at its state before the jump (T_p = T-melt by
# its start temperature); a burning drop that carries its oxide by its whole mass, at its burnout and at a failed
# step's last accepted state. RED on the deposit that drops a pathless segment: no field at either gas order
# (sum n_p V 0 against npdot t_life 1.2546e4), no deposit of the heating, nucleating or burning drop; 51 FAIL lines.
# RED on a deposit that reads the end after the jump: the nucleating drop 11.55 K off T-melt; 2 FAIL lines.
igloo_e2e_case(euler-at-rest evaporation/euler-at-rest "e2e;evaporation;euler")
# tc-box-ord2-row: the ord2 source reduction must CONSERVE, end to end. tc-box's case at gas-order = 2 with
# mollify = off and four DB parcels placed INSIDE the j = 1 boundary dual row -- the row a volume-averaging
# reduction hands on at 1/2. Telescoping oracle: sum(wdot) over source.tec vs sum npdot*(m_inject - m_exit) from
# the trajectory rows, which never reads the field it checks. RED on a volume-averaging reduction: resid 5.015e-01.
# GREEN: 3.779e-06, OMP-invariant. test_source_reduction calls precomputeDualWeights itself, so it cannot see a
# missing call in allocate_blocks; this case can, as can the other gates on a gas-order-2 source field
# (finalizeSRC reads dualW).
igloo_e2e_case(tc-box-ord2-row evaporation/tc-box-ord2-row "e2e;evaporation;gas")
# ODE model 4 (evaporation + ODE breakup). test_evap_breakup: one production rhsEvapBreakup call per
# state against the d2-law and Reitz-Diwakar rates typed from the papers (breakup dormant, evaporation
# frozen, both: n F(8) + m F(9) = n mdot_evap). RED while F(8) carries the number rate or lacks the
# breakup share.
igloo_unit_test(test_evap_breakup evaporation/evap-breakup "unit;evaporation;breakup;m4")
# evap-breakup-box: Reitz-Diwakar stripping then d2-law evaporation to burnout in a closed box. The
# composed rate (d_s - d)/tau + 2 mdot_d2/(rho pi d^2) along the measured u, T_p in the breakup window,
# the d2-law integral after it, the source closure (every drop consumed in the box), no cell taking mass
# from the gas, and 25 burnouts with no solver-failure exit. RED: every drop lost at injection.
igloo_e2e_case(evap-breakup-box evaporation/evap-breakup-box "e2e;evaporation;breakup;val;m4")
# evap-breakup-box-varcp: evap-breakup-box with a varying cp (model 4's own copy of the enthalpy-state lines): the
# energy deposit telescopes, the mass audit closes, T follows an RK4 of dh/dt = (Q + mdot L_v)/m along the measured path.
igloo_e2e_case(evap-breakup-box-varcp evaporation/evap-breakup-box-varcp "e2e;evaporation;breakup;m4")
# d2law-brk-dormant: the d2law case under model 4 with the breakup rate exactly zero (zero slip); the
# d2law oracle must hold unchanged. RED while F(8) carries the number rate.
igloo_e2e_case(d2law-brk-dormant evaporation/d2law-brk-dormant "e2e;evaporation;breakup;m4")

# ---------- combustion (the Beckstead d^n burn law) -----------------------------
igloo_unit_test(test_combustion combustion "unit;combustion")
igloo_e2e_case(burn-box combustion/burn-box "e2e;combustion")
# burn-box-euler: burn-box with out-file = ALL and mollify = off -- the equivalent-Eulerian field of
# ODE model 5 (a burning material), which no other fixture gates. Per cell rho_p/n_p against the mean
# droplet mass of the two bounding trajectory rows, u_p = u_g, T_p inside the rows' band. RED with model
# 5's deposit missing the number rate (E3 1.000, T_p off by 1e10 K) while tc-box-euler stays green.
igloo_e2e_case(burn-box-euler combustion/burn-box-euler "e2e;combustion;euler")
# burn-box-cap: the oxide cap on the burning droplet (ODE model 8: xi-cap 0.2, product OX on an absolute table).
# Every trajectory row against an oracle built on Gallier's exact lobe (m, d 4e-6, T 0.1 K), the eulerian
# rho_p/n_p identity with the cap's mass, the mass telescoping (1 - xi nu) of the metal burned. RED on a cap that
# does not grow, on the burn law without the exposed-surface factor and the stretch, on the metal's heat capacity
# for the whole parcel and on an eulerian tail weighted by the metal alone.
igloo_e2e_case(burn-box-cap combustion/burn-box-cap "e2e;combustion;euler")
# burn-box-residue: the burnout residue (residue=on, product OX freezing): one residue per parcel burned out inside the
# box, born at its parent's exit record with the cap's mass; the mass and energy books with the birth flux withdrawn;
# its nucleation and relaxation; siblings ref-dres/ (d-residue, two groups: the residue IDs' offset) and ref-fail/
# ([IGLOO-Numerics] fail-after: the residue born after a solver failure); in every run each parcel's scatter-marker
# count at its rate, a residue's its own at birth against the product's quantum (RED in ref-dres/ on a residue at
# its parent's rate and on the product's markers at the burning material's quantum).
igloo_e2e_case(burn-box-residue combustion/burn-box-residue "e2e;combustion;solidification")
# burn-box-ox0: an oxide fraction at injection (xi-ox0 0.1 on burn-box-residue's capped line, an inert product): the
# whole particle's mass and number rate at injection; every trajectory row against an oracle on Gallier's exact lobe
# with the cap grown from its initial oxide and the stretch re-evaluated from it; the burnout inside Beckstead's time
# of the injected diameter; the residue's mass and flow, the mass and energy books, the scatter quanta.
igloo_e2e_case(burn-box-ox0 combustion/burn-box-ox0 "e2e;combustion")
# burn-box-cap-gallier: burn-box-cap with Gallier et al. 2021's deposition law (cap=Gallier21) for the retained
# fraction: every trajectory row against an oracle carrying the cap (the law built from the committed tables, the
# stretch on the law's path), the mass books. RED on the stretch left at 1, on g read at the injected diameter and
# on the law read at the drop's diameter.
igloo_e2e_case(burn-box-cap-gallier combustion/burn-box-cap-gallier "e2e;combustion")
# burn-box-residue-gallier: five inlet sizes (20-400 um) burned out under the law: each residue's mass inside the law's
# path between the burnout threshold and zero metal, each burnout time on Beckstead's, the books, Gallier's residue
# sizes within 0.03. RED on the constant law at h(0), on g read at the injected diameter and on the stretch left at 1.
igloo_e2e_case(burn-box-residue-gallier combustion/burn-box-residue-gallier "e2e;combustion")
# beckstead-air: burnout times of 25 aluminium particles, 10-1000 um, in air at 1 atm and 300 K against Beckstead's
# Eq. 7 (K_eff coded from the paper); the 183 markers of his Fig. 1 drawn beside them, not gated. RED on K-burn x 1.01,
# on the X_eff exponent 1.1, on T-ign above the injection temperature, on a heat release and on a slip.
igloo_e2e_case(beckstead-air combustion/beckstead-air "e2e;combustion;val")
# burnout-cold: burn-box's stream, T-ign 2000 K, d-burnout 60 um (twice the injected diameter): the parcels never
# ignite in the 600 K gas, so none is removed and the stream hands the gas no mass (the removal tests burning first).
igloo_e2e_case(burnout-cold combustion/burnout-cold "e2e;combustion;burnout")
# burnout-direct: 25 drops of combustion=direct, 10-29.2 um, injected 2 K below T-burn into burn-box's gas: each burns on
# the d2-law at a constant temperature and is removed at d-burnout inside the box, its remnant handed to the gas (the
# removal tests the burning branch's temperature); the sibling ref-varcp/ does the same with the enthalpy as the state
# (temp-relax-varcp's table). RED on a removal at T-burn itself: 18 and 24 of the 25 drops burn on past d-burnout to a
# solver failure.
igloo_e2e_case(burnout-direct combustion/burnout-direct "e2e;combustion;burnout")

# ---------- coupling (src/lib/coupling/IGLOO_Mod_Exchange.f90: what a coupler sends and receives) --------------
# test_exchange drives obj_IGLOO as a coupler does (setup_static, then reset_state + solve per sweep, the exchange calls
# in between) in a case dir whose INPUT is a sibling's: track (the state the processed mass leaves at, burn-box's
# deck), absorb (an offer the parcels absorb, drag-stokes's deck), births (parcels of a 0-group line, zero-group-line's
# deck), nan-offer (an offer with a velocity that is not a number to a drop at rest, euler-at-rest's deck: the Eulerian
# field stays finite; RED with the end of a pathless segment read after the exchange, or with a segment holding no mass
# weighed). Its gates are in the source; it exits 1 when one fails.
add_executable(test_exchange coupling/test_exchange.f90)
target_link_libraries(test_exchange PRIVATE IGLOOL FiNeR::FiNeR)
set_target_properties(test_exchange PROPERTIES
    LINKER_LANGUAGE Fortran
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
if(USE_TECIO)
    target_link_libraries(test_exchange PRIVATE -pthread)
endif()
if(USE_OPENMP)
    set_target_properties(test_exchange PROPERTIES
        COMPILE_FLAGS "${OpenMP_Fortran_FLAGS}"
        LINK_FLAGS    "${OpenMP_Fortran_FLAGS}")
endif()
foreach(_mode track absorb remove births nan-offer)
    igloo_rc_gate(_gate test_exchange)
    add_test(NAME exchange-${_mode}
        COMMAND bash -c "ulimit -s unlimited; rm -rf OUTPUT; mkdir -p OUTPUT; ${CMAKE_CURRENT_BINARY_DIR}/test_exchange ${_mode} 1>run_out.txt 2>run_err.txt; ${_gate}; grep -E 'PASS|FAIL' run_out.txt"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/coupling/exchange-${_mode}")
    set_tests_properties(exchange-${_mode} PROPERTIES
        LABELS "e2e;coupling"
        ENVIRONMENT "OMP_NUM_THREADS=4;KMP_STACKSIZE=100M"
        TIMEOUT 600)
endforeach()
# birth-ids: a steady sweep's ID columns on both sides of 9 999 999 (two births of B above an ID base); the driver's
# runs and the files' oracle are the case's check.py
add_test(NAME exchange-birth-ids
    COMMAND bash -c "ulimit -s unlimited; rm -rf OUTPUT; mkdir -p OUTPUT; python3 -B check.py ${CMAKE_CURRENT_BINARY_DIR}/test_exchange"
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/coupling/exchange-birth-ids")
set_tests_properties(exchange-birth-ids PROPERTIES
    LABELS "e2e;coupling;output"
    ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
    TIMEOUT 600)
# The absorb and remove modes at gas-order 2: the parcels start on faces of the dual cells (the inlet cells' centres,
# exchange-absorb-ord2, exchange-remove-ord2) or 0.3 of a cell off them (given points, exchange-absorb-ord2-off).
# Every (j, k) row's parcel crosses the band, so each row is held to its own share of the offer: each parcel books
# its held mass and reads its share in the geometry cell it is in.
foreach(_case absorb-ord2 absorb-ord2-off remove-ord2)
    string(REGEX MATCH "^[a-z]+" _mode "${_case}")
    igloo_rc_gate(_gate test_exchange)
    add_test(NAME exchange-${_case}
        COMMAND bash -c "ulimit -s unlimited; rm -rf OUTPUT; mkdir -p OUTPUT; ${CMAKE_CURRENT_BINARY_DIR}/test_exchange ${_mode} 1>run_out.txt 2>run_err.txt; ${_gate}; grep -E 'PASS|FAIL' run_out.txt"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/coupling/exchange-${_case}")
    set_tests_properties(exchange-${_case} PROPERTIES
        LABELS "e2e;coupling"
        ENVIRONMENT "OMP_NUM_THREADS=4;KMP_STACKSIZE=100M"
        TIMEOUT 600)
endforeach()
# Time-accurate refusals (src/lib/Lib_INI.f90 check_time_accurate, read_time_accurate; obj_IGLOO setup_static, solve)
igloo_refusal_case(ta-refuse-word      coupling/ta-refuse-word      "IGLOO: [IGLOO-Numerics] time-accurate must be true or false" "unit;coupling;refusal")
igloo_refusal_case(ta-refuse-tol       coupling/ta-refuse-tol       "IGLOO: [IGLOO-Numerics] step-tolerance must be a number > 0" "unit;coupling;refusal")
igloo_refusal_case(ta-refuse-euler     coupling/ta-refuse-euler     "IGLOO: [IGLOO-Numerics] time-accurate = true writes the coupling source only" "unit;coupling;refusal")
igloo_refusal_case(ta-refuse-body      coupling/ta-refuse-body      "IGLOO: [IGLOO-Numerics] time-accurate = true takes no [IGLOO-Physics] body-accel" "unit;coupling;refusal")
igloo_refusal_case(ta-refuse-probe     coupling/ta-refuse-probe     "IGLOO: [IGLOO-Numerics] time-accurate = true takes no [IGLOO-Parameters] probe-ids" "unit;coupling;refusal")
igloo_refusal_case(ta-refuse-steadypop coupling/ta-refuse-steadypop "IGLOO: [IGLOO-Parameters] population is read by a time-accurate run only" "unit;coupling;refusal")
igloo_refusal_case(ta-refuse-chimera   coupling/ta-refuse-chimera   "IGLOO: [IGLOO-Numerics] time-accurate = true takes no chimera face (102)" "unit;coupling;refusal")
igloo_refusal_case(ta-refuse-time-end  coupling/ta-refuse-time-end  "IGLOO: [IGLOO-Numerics] time-accurate = true takes no [IGLOO-Parameters] time-end" "unit;coupling;refusal")
# A birth handed to a time-accurate run (src/lib/coupling/IGLOO_Mod_Exchange.f90 add_birth_rate; driver stepdrive)
igloo_step_case(ta-refuse-birth coupling/ta-refuse-birth "unit;coupling;refusal")
# The time-accurate population (src/lib/IGLOO_Mod_Population.f90; driver support/stepdrive.f90)
igloo_step_case(step-pop coupling/step-pop "e2e;coupling;time-accurate")
igloo_refusal_case(ta-refuse-outside coupling/ta-refuse-outside "the parcel lies outside the domain" "unit;coupling;refusal")
igloo_refusal_case(ta-refuse-model   coupling/ta-refuse-model   "IGLOO: [IGLOO-Numerics] time-accurate = true takes drag and heat only (ODE model 1)" "unit;coupling;refusal")
igloo_refusal_case(ta-refuse-solve   coupling/ta-refuse-solve   "IGLOO: [IGLOO-Numerics] time-accurate = true: solve is the steady sweep" "unit;coupling;refusal")
igloo_refusal_case(ta-refuse-group   coupling/ta-refuse-group   "is not a group of material A" "unit;coupling;refusal")
igloo_refusal_case(ta-refuse-group-word coupling/ta-refuse-group-word "is not a group of material A" "unit;coupling;refusal")
igloo_step_case(step-pop-nogroup coupling/step-pop-nogroup "e2e;coupling;time-accurate")
igloo_refusal_case(ta-refuse-header  coupling/ta-refuse-header  "the header line must be 'material x y z u v w T d N' or 'material group x y z u v w T d N'" "unit;coupling;refusal")
igloo_refusal_case(ta-refuse-tokens  coupling/ta-refuse-tokens  "10 tokens (material x y z u v w T d N), found 11" "unit;coupling;refusal")
igloo_refusal_case(ta-refuse-comma   coupling/ta-refuse-comma   "blank-separated tokens only" "unit;coupling;refusal")
# time-accurate injection: parcels-per-cell an integer from 0 to 999999999 (1.5 refused), and required by a deck with
# inlet faces
igloo_refusal_case(ta-refuse-ppc-word coupling/ta-refuse-ppc-word "IGLOO: [IGLOO-BC] parcels-per-cell must be an integer from 0 to 999999999" "unit;coupling;refusal")
igloo_refusal_case(ta-refuse-ppc-absent coupling/ta-refuse-ppc-absent "IGLOO: [IGLOO-Numerics] time-accurate = true with inlet faces needs [IGLOO-BC] parcels-per-cell (0 = no injection)" "unit;coupling;refusal")
# The step interface (src/lib/coupling/IGLOO_Mod_Step.f90): order, books, offer, a step not given, time zero
igloo_step_case(step-order-slip  coupling/step-order-slip  "e2e;coupling;time-accurate")
igloo_step_case(step-order-heat  coupling/step-order-heat  "e2e;coupling;time-accurate")
igloo_step_case(step-books       coupling/step-books       "e2e;coupling;time-accurate")
igloo_step_case(step-books-ord2  coupling/step-books-ord2  "e2e;coupling;time-accurate")
igloo_step_case(step-offer       coupling/step-offer       "e2e;coupling;time-accurate")
# The gas-order-2 offer against the coupled system's spectral radius: dual cells, a block interface, the ghost ring
igloo_step_case(step-offer-ord2  coupling/step-offer-ord2  "e2e;coupling;time-accurate")
# The offer of parcels on dual nodes: each in the dual cell of the face rule, the closed form to 1e-12, the same bytes
# 4 ulp either side of the node
igloo_step_case(step-offer-tie   coupling/step-offer-tie   "e2e;coupling;time-accurate")
# The drag factor of the offer under laws other than Stokes: one step's error within the tolerance
igloo_step_case(step-offer-drag  coupling/step-offer-drag  "e2e;coupling;time-accurate")
# The Mach-dependent laws' factor, a table in Re and Ma, against the laws' slope along the slip (tools/mach_drag.py)
igloo_step_case(step-drag-mach   coupling/step-drag-mach   "unit;coupling;time-accurate")
# The offer under the Mach-dependent laws where their slope exceeds the Mach-0 factor: one step within the tolerance
igloo_step_case(step-offer-mach  coupling/step-offer-mach  "e2e;coupling;time-accurate")
# r1 capped per stage count (the parcel enthalpy within 1 % of the slip kinetic energy per step), with a notice
igloo_step_case(step-offer-cap   coupling/step-offer-cap   "e2e;coupling;time-accurate")
igloo_step_case(step-begin       coupling/step-begin       "unit;coupling;refusal")
# The call sequence: Stage, Events and End each stop when no step has begun (after a completed one)
igloo_step_case(step-sequence    coupling/step-sequence    "unit;coupling;refusal")
# The offer and the step share the stage count: a step offered for 3 stages and begun with 1 stops
igloo_step_case(step-stages      coupling/step-stages      "unit;coupling;refusal")
# A binary population of another mesh (a cell out of range, a parcel outside its cell) is refused when read
igloo_step_case(step-pop-cells   coupling/step-pop-cells   "unit;coupling;refusal")
# The offer stops on a gas it cannot rate (a NaN or non-positive temperature, a NaN conductivity) in a parcel's cell
igloo_step_case(step-offer-gas   coupling/step-offer-gas   "unit;coupling;refusal")
# A binary population named by [IGLOO-Parameters] population starts a new run: its exit records replaced
igloo_step_case(step-pop-binary  coupling/step-pop-binary  "e2e;coupling;time-accurate")
# A radiating material: the linearised radiation in the offer, the exact one in the stage, the books
igloo_step_case(step-radiation   coupling/step-radiation   "e2e;coupling;time-accurate")
# A parcel no cell holds at the end of a step: bc 0 in the exit records and one warning for the step
igloo_step_case(step-lost        coupling/step-lost        "e2e;coupling;time-accurate")
# Which gas a stage reads: past a 101 and a 201 face (a replica at gas order 1), the order at gas order 2
igloo_step_case(step-stage-gas   coupling/step-stage-gas   "e2e;coupling;time-accurate")
# The run's clock: set_time, run_time, the parcels' simulation time across a restart and the population key
igloo_step_case(step-clock       coupling/step-clock       "e2e;coupling;time-accurate")
igloo_step_case(step-zero-time   coupling/step-zero-time   "e2e;coupling;time-accurate")
igloo_step_case(step-inj-sites   coupling/step-inj-sites   "e2e;coupling;time-accurate;injection")
igloo_step_case(step-inj-refuse  coupling/step-inj-refuse  "unit;coupling;refusal;injection")
igloo_step_case(step-inj-train   coupling/step-inj-train   "e2e;coupling;time-accurate;injection")
igloo_step_case(step-inj-offer   coupling/step-inj-offer   "e2e;coupling;time-accurate;injection")
igloo_step_case(step-inj-ownborn coupling/step-inj-ownborn "e2e;coupling;time-accurate;injection")
igloo_step_case(step-inj-rotation coupling/step-inj-rotation "e2e;coupling;time-accurate;injection")
igloo_step_case(step-inj-threads coupling/step-inj-threads "e2e;coupling;time-accurate;injection")
igloo_step_case(step-inj-restart coupling/step-inj-restart "e2e;coupling;time-accurate;injection")
igloo_step_case(step-inj-v3      coupling/step-inj-v3      "e2e;coupling;time-accurate;injection")
igloo_step_case(step-inj-codes   coupling/step-inj-codes   "e2e;coupling;time-accurate;injection")
igloo_step_case(step-inj-ids     coupling/step-inj-ids     "e2e;coupling;time-accurate;injection")
igloo_step_case(step-inj-wedge   coupling/step-inj-wedge   "e2e;coupling;time-accurate;injection;axisym")
# chordAhead, the chord of the release rule's residence time, against closed forms (box, sheared cell, one layer)
igloo_unit_test(test_chord_ahead coupling/chord-ahead "unit;coupling;injection")
# End-of-step events (connection, periodic transport, mirror, exit) and the stage lookup outside the domain
igloo_step_case(step-events-e1   coupling/step-events-e1   "e2e;coupling;time-accurate")
igloo_step_case(step-events-e2   coupling/step-events-e2   "e2e;coupling;time-accurate")
igloo_step_case(step-events-e2s  coupling/step-events-e2s  "e2e;coupling;time-accurate")
# Restart identity: 10 + 10 steps through a binary population file = 20 steps in one go (one thread)
igloo_step_case(step-restart     coupling/step-restart     "e2e;coupling;time-accurate")
# The outputs of a time-accurate run: set_output's choice and tag (stepdrive out); a writeout inside a step stops
igloo_step_case(step-out-tag     coupling/step-out-tag     "e2e;coupling;time-accurate")
igloo_step_case(step-out-midstep coupling/step-out-midstep "unit;coupling;refusal")
# Binary exit records: one header, rows appended on a continuation, the text file through igloo_particles.py
igloo_step_case(step-exit-binary coupling/step-exit-binary "e2e;coupling;time-accurate")
# A continued run's exit and release records cut to the population file's save before it appends: written once
# (text, binary, two groups at printed-time ties), untouched with nothing to cut, begun anew without a record at the save
igloo_step_case(step-record-cut    coupling/step-record-cut    "e2e;coupling;time-accurate;output")
# Records that do not match the population file stop the continuation before any change, as does a cut not made; a
# broken record section is refused when read; a record the save cannot measure is saved unknown and appended to
igloo_step_case(step-record-refuse coupling/step-record-refuse "unit;coupling;refusal;output")
# A population file without the record section (IGLOO 2.5.0's, fixtures/): its records appended to, one warning each
igloo_step_case(step-record-legacy coupling/step-record-legacy "e2e;coupling;time-accurate;output")
# The ID column of the time-accurate files at 20 characters (IDs on both sides of 10 000 000 and 100 000 000, text and
# binary), IGLOO 2.3.0's 8-character files continued (fixtures/), the refusals that stay
igloo_step_case(step-id-width    coupling/step-id-width    "e2e;coupling;time-accurate;output")
# The parcels in flight at every output (snapshot files), text and binary, against the population and a closed form
igloo_step_case(step-snapshot    coupling/step-snapshot    "e2e;coupling;time-accurate")
# A time-accurate run's snapshots, grid files and population when a file cannot be opened or the disk is full: a
# warning, the previous file, exit 0; false in place; write_population's status for a coupler, also of a version-4
# population file (a deck with injection sites that check.py builds); an exit or release record whose first step
# could not open it begun again at the next step
igloo_step_case(step-atomic      coupling/step-atomic      "e2e;coupling;time-accurate;io")
# The wall file of a time-accurate run: window-averaged rates of [IGLOO-Erosion], conserved, thread-independent, over
# windows of unequal steps
igloo_step_case(step-wall        coupling/step-wall        "e2e;coupling;time-accurate")
# The wall window through a binary population file: a restart inside a window and at a window's end, a version-1 file
igloo_step_case(step-wall-restart coupling/step-wall-restart "e2e;coupling;time-accurate")
# Wall impacts on two faces of two blocks (a side face, a rotated block) and on a planar 2-D deck; a window naming a
# face twice
igloo_step_case(step-wall-faces  coupling/step-wall-faces  "e2e;coupling;time-accurate")
# The wall impact after a mirror on one or two symmetry planes in the same step: the folded trajectory's crossing
igloo_step_case(step-wall-mirror coupling/step-wall-mirror "e2e;coupling;time-accurate")
# The stage lookup past a symmetry plane and then an outlet or a wall: the ray goes on from the plane's crossing
igloo_step_case(step-lookup-mirror coupling/step-lookup-mirror "e2e;coupling;time-accurate")
# The end-of-step chord past faces between cells, connections, periodic faces and planes before the face it leaves
# through; the stage lookup past a plane beyond a face between cells
igloo_step_case(step-chord-walk coupling/step-chord-walk "e2e;coupling;time-accurate")
# The end of a step past a periodic face and a symmetry plane whose image lies past a second plane or an outlet: the
# second round after the wrap takes the chord on the partner's side; at 1 and 4 threads
igloo_step_case(step-wrap-corner coupling/step-wrap-corner "e2e;coupling;time-accurate")
# An offer inside a step: each parcel rated on the gas of the cell its stage state lies in (a viscosity by column)
igloo_step_case(step-reoffer-cell coupling/step-reoffer-cell "e2e;coupling;time-accurate")
# The shared step on an axisymmetric wedge (swirl-wedge's gas): stage states and step ends turned into the sector,
# meridian deposits and totals, the books, the order; steps sweeping tens of sectors; the offer's gas turned to the
# parcel's azimuth; the population files (a text parcel turned in, a binary slot outside refused, a restart); a step
# ending past a wall off the axis plane (wedge-axis-row's deck): the mirror image turned into the sector, a restart,
# a corner past two walls and a k-face, a stage lookup that mirrors at a wall and turns at a k-face
igloo_step_case(step-wedge       coupling/step-wedge       "e2e;coupling;time-accurate;axisym")
igloo_step_case(step-wedge-spin  coupling/step-wedge-spin  "e2e;coupling;time-accurate;axisym")
igloo_step_case(step-wedge-offer coupling/step-wedge-offer "e2e;coupling;time-accurate;axisym")
igloo_step_case(step-wedge-pop   coupling/step-wedge-pop   "e2e;coupling;time-accurate;axisym")
igloo_step_case(step-wedge-wall  coupling/step-wedge-wall  "e2e;coupling;time-accurate;axisym")

# ---------- solidification (ODE models 6 and 7: supercooling, recalescence, plateau, melting; breakup on the liquid) --------
igloo_unit_test(test_solidification solidification "unit;solidification")
# solid-box: supercooling, recalescence, plateau and solid cooling against the closed forms, and the
# energy deposit (global telescoping + per-cell plateau heat) on the unsmoothed source field.
igloo_e2e_case(solid-box solidification/solid-box "e2e;solidification")
# solid-melt: solid particles in a gas hotter than T-melt heat to T-melt, melt on the plateau at the
# latent-heat rate and heat as liquids, against the closed forms; no parcel lost at the phase boundaries.
igloo_e2e_case(solid-melt solidification/solid-melt "e2e;solidification")
# solid-melt-rhos: solid-melt with rho-solid; the particles enter frozen at the injected diameter, so their constant
# mass is rho-solid's: the solid, the melting plateau with its growing diameter and the liquid against the closed forms.
igloo_e2e_case(solid-melt-rhos solidification/solid-melt-rhos "e2e;solidification")
# solid-box-euler: the equivalent-Eulerian field of model 6 (out-file ALL) -- the only gate on the euler
# tail after the frozen fraction; solid-box writes the source field only.
igloo_e2e_case(solid-box-euler solidification/solid-box-euler "e2e;solidification;euler")
# solid-box-2mat: a model-6 material followed by a plain model-1 one, set up and integrated after it.
igloo_e2e_case(solid-box-2mat solidification/solid-box-2mat "e2e;solidification;infrastructure")
# solid-box-rad: solid-box's three regimes driven by radiation alone (10 um drops, NoHeat), against the closed
# forms, and the energy deposit.
igloo_e2e_case(solid-box-rad solidification/solid-box-rad "e2e;solidification;radiation")
# scatter-weight-solid: scatter-weight's oracle on solid-box's drops (ODE model 6). A phase event keeps the part
# of the step before the event, and the parcel keeps that part of the step's scatter weight. RED when the event
# keeps the whole step's weight: 6 parcels one marker above the bound (2268 markers against 2262).
igloo_e2e_case(scatter-weight-solid solidification/scatter-weight-solid "e2e;solidification;scatter")
# solid-brk-tab: TAB on a solidifying material (model 6, the breakup event gated by the phase): the molten family
# breaks up while liquid, the family injected 1 K above T-nuc never does; flows and energy balance.
igloo_e2e_case(solid-brk-tab solidification/solid-brk-tab "e2e;solidification;breakup;tab")
# solid-brk-khrt: KH-RT on a solidifying material (ODE model 7): stripping and RT act on the liquid only, a KH
# child is born in its parent's phase and reaches the outlet; flows, energy, the Eulerian mass and the scatter rows.
igloo_e2e_case(solid-brk-khrt solidification/solid-brk-khrt "e2e;solidification;breakup;khrt;euler")
# solid-remelt-khrt: a KH-RT drop that nucleates, re-melts in a hotter gas and breaks up: the re-melt restarts the
# KH-RT clock, so the first RT follows it by tau_RT. RED when the segment finalize keeps the clock at the re-melt.
igloo_e2e_case(solid-remelt-khrt solidification/solid-remelt-khrt "e2e;solidification;breakup;khrt")
# solid-box-rhos: solid-box with rho-solid: the drop keeps its mass and takes the diameter of its liquid part at the
# liquid density and its frozen fraction at rho-solid; plateau, solid cooling, energy and scatter rows against the
# closed forms.
igloo_e2e_case(solid-box-rhos solidification/solid-box-rhos "e2e;solidification")
# solid-box-varrho: solid-box on a varying density table: the drop takes the table's density at its own temperature
# in every phase, at constant mass; the liquid and solid cooling against an independent integration.
igloo_e2e_case(solid-box-varrho solidification/solid-box-varrho "e2e;solidification")
# solid-box-varcp: solid-box on a linear Cp table: the liquid cools on the table's chords (the cell-by-cell oracle),
# f0 from the table's enthalpy difference, the energy deposit on the table; planes and scatter markers read T.
igloo_e2e_case(solid-box-varcp solidification/solid-box-varcp "e2e;solidification")
# solid-brk-khrt-varcp: solid-brk-khrt on the linear Cp table and a varying density: the KH shed, the children, the
# event density and the Eulerian field read the temperature state; the books on the table's h and rho.
igloo_e2e_case(solid-brk-khrt-varcp solidification/solid-brk-khrt-varcp "e2e;solidification;breakup;khrt;euler")
# solid-brk-tab-rhos: solid-brk-tab with rho-solid: a frozen drop keeps the mass of its last breakup. RED when the
# event finalize re-derives the mass from the diameter at the liquid density on every segment: a solid drop loses
# 19.4 % of its mass per segment.
igloo_e2e_case(solid-brk-tab-rhos solidification/solid-brk-tab-rhos "e2e;solidification;breakup;tab")
# solid-box-dcell: print-dcell = 1 writes a row at every cell crossing and nowhere else when the nucleation, 10 um
# before a face, ends a refined retry's segment inside the cell; at gas orders 1 and 2 (check.py runs order 2 into
# ref-ord2/). RED when a segment that crossed no cell writes a row: one row at the nucleation point on 25 of 25
# parcels at order 1, 24 of 25 at order 2.
igloo_e2e_case(solid-box-dcell solidification/solid-box-dcell "e2e;solidification;io")

# ---------- breakup: KHRT ------------------------------------------------------
igloo_unit_test(test_breakup_khrt breakup/reitz-khrt "unit;breakup;khrt")
# test_khrt_interaction: KHRT is the only model live on BOTH paths at once; both take the KH/RT wave scales from one
# routine and each carries its own copy of the tc/told accumulator. Gates that ReitzKHRT (ODE) and ReitzKHRTevent
# (event) agree on the RT predicate and on the accumulator, so the two paths cannot drift. Also pins that RT preempts an otherwise-firing KH shed,
# the parcel mass conserved across the shed.
igloo_unit_test(test_khrt_interaction breakup/reitz-khrt "unit;breakup;khrt")
# test_kh_rayleigh_limit: the only KH reference that does NOT re-type the Reitz-87 fit — recovers
# lambda_KH/omega_KH from breakupOde by two-point inversion in B0, then checks the
# We_g->0, Z->0 corner against Rayleigh's 1878 dispersion relation solved in-test.
igloo_unit_test(test_kh_rayleigh_limit breakup/reitz-khrt "unit;breakup;khrt;val")

# ---------- breakup -------------------------------------------------------------
igloo_unit_test(test_breakup_tab  breakup/tab           "unit;breakup;tab")
igloo_unit_test(test_tab_moments  breakup/tab           "unit;breakup;tab")
igloo_unit_test(test_breakup_rd   breakup/reitz-diwakar "unit;breakup;rd")
igloo_unit_test(test_breakup_etab breakup/etab          "unit;breakup;etab")
igloo_unit_test(test_breakup_pe   breakup/pilch-erdman  "unit;breakup;pe")
# pilch-erdman-e2e: VALIDATION vs PE87's own correlation T*(We) (Fig. 7), a 25-drop Weber sweep: the initial
# breakup rate of the 22 drops with We >= 45 within 1 % (18-45: test_breakup_pe's), the d_stable plateau (We0 <= 60)
# vs PE87's closed form within 12 %. RED: the 45 < We <= 351 branch +0.25 for -0.25; d_stable: bp zeroed at runtime.
igloo_e2e_case(pilch-erdman-e2e breakup/pilch-erdman-e2e "e2e;breakup;val;pe")
# The same sweep with sigma and mu from the Sigma and Viscosity columns of properties.dat (no
# constant of input.ini): pilch-erdman-e2e's PE87 kernel at the columns' values at 300 K.
igloo_e2e_case(pe-sigma-table breakup/pe-sigma-table "e2e;breakup;pe;io")
# tab-e2e: TAB vs the ORA87 damped-oscillator closed form (onset We_r=6 +
# first-breakup time to sub-percent): TAB breaks on time and the resized drops persist (RED on
# a dead event-breakup path).
igloo_e2e_case(tab-e2e breakup/tab-e2e "e2e;breakup;val;tab")
# threads-tab-e2e: tab-e2e at 1, 2 and 5 threads -- the child sizes of the TAB resize are drawn inside the parallel
# region, from each parcel's own stream. RED with the intrinsic random_number in GammaS's acceptance test.
igloo_threads_case(threads-tab-e2e breakup/tab-e2e "e2e;breakup;omp")
# tab-hf92: TAB on Hsiang & Faeth's water series (d0 = 1 mm, We 15-600, 25 classes): every drop breaks, the
# cascade ends in the first half of the box, every parcel is in it at t_b = 5 t*; verify.py draws [HF92] eq. [14] and
# [HF93] (not gated). RED with the slip at 6 m/s (no drop breaks), a 5 cm box (still breaking), a 0.3 m box (out
# before t_b).
igloo_e2e_case(tab-hf92 breakup/tab-hf92 "e2e;breakup;val;tab")
# tab-wedge-slip: three rotated copies of one TAB drop on a gas-order-1 wedge with swirl (azimuths -0.45, 0, +0.45 deg)
# break up at one time: E1 |t_ev(+) - t_ev(-)| <= 5e-8 s, E2 the same on a gas-order-2 sibling (ref-ord2/, the
# control). RED with the event slip in the meridian frame at gas order 1: 5.17e-7 s.
igloo_e2e_case(tab-wedge-slip breakup/tab-wedge-slip "e2e;breakup;axisym")
# etab-e2e: ETAB vs Tanner 97/98 — shared TAB oscillator (onset + t_bu) plus
# the deterministic exponential-cascade product size across the bag/stripping branches.
igloo_e2e_case(etab-e2e breakup/etab-e2e "e2e;breakup;val;etab")
# etab-e2e-dopri5: etab-e2e under the explicit solver (H-dopri5, INPUT symlinked): etab-e2e's oracles, and against
# the same input under H-sdirk4 (run by check.py into ref-sdirk4/) the same kicked drops with the same largest
# lateral speed within 1e-4: the product kick reaches the parcel once. RED with the kick also written into the
# solver's state: ratio 1.9992-2.0010 on all 15 kicked drops.
igloo_e2e_case(etab-e2e-dopri5 breakup/etab-e2e-dopri5 "e2e;breakup;etab")
# etab-hf92: tab-hf92 under ETAB (tab-hf92's INPUT files linked, its oracle and figure). RED as tab-hf92, and with the
# lateral faces coded 400: 46 of 714 parcels leave through them.
igloo_e2e_case(etab-hf92 breakup/etab-hf92 "e2e;breakup;val;etab")
# khrt-hf93: Reitz KH-RT on tab-hf92's series (INPUT files linked, no KH shed): every class has a parcel, every parcel a
# first RT on its own trajectory row; verify.py draws the parent before it against [HF93]'s core drop (not gated).
# RED with CRT = 100 (no RT): every parcel.
igloo_e2e_case(khrt-hf93 breakup/khrt-hf93 "e2e;breakup;val;khrt")
# reitz-diwakar-e2e: Reitz-Diwakar vs [RD87] (SAE 870598) — the bag + stripping breakup
# rate across the We_r=0.5*sqrt(Re) handoff. Model 3 (ODE-path, no event). The RD model is
# source-faithful to [RD87] (Cs=20 curve-fit, Cb=pi).
igloo_e2e_case(reitz-diwakar-e2e breakup/reitz-diwakar-e2e "e2e;breakup;val;rd")
# khrt-e2e: KHRT vs Reitz-87 — continuous KH-stripping rate (check.py) plus
# the RT-shatter persistence gate (check_rt.py: RT fires, applies, and
# persists as a mass-consistent discontinuous shatter). RED on an RT/shed
# event whose npdot never reaches the model-3 ODE state y(8), so the event
# reverts.
igloo_e2e_case(khrt-e2e breakup/khrt-e2e "e2e;breakup;val;khrt")
# The rc guard is igloo_e2e_case's rule (any non-zero exit fails), kept for its own oracle: without it a solver that
# dies reaches check_rt.py, which then judges whatever partial OUTPUT survives.
add_test(NAME khrt-e2e-rt
    COMMAND bash -c "ulimit -s unlimited; rm -rf OUTPUT; mkdir -p OUTPUT; $<TARGET_FILE:IGLOO> 1>run_out.txt 2>run_err.txt; rc=$?; if [ \"$rc\" -ne 0 ]; then echo \"[FAIL] solver exit $rc\"; exit 1; fi; python3 -B check_rt.py"
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/breakup/khrt-e2e")
set_tests_properties(khrt-e2e-rt PROPERTIES
    LABELS "e2e;breakup;val;khrt;rt"
    ENVIRONMENT "OMP_NUM_THREADS=5;KMP_STACKSIZE=100M"
    TIMEOUT 300)
# khrt-stress: robustness stress (NOT a validation case, no oracle): the khrt-e2e fixture with
# mShedLim at 0.01 instead of 0.03, so parents shed ~66 deep instead of ~22 and the growable
# per-parent shed lists go through ~7 doublings. Gates mass exactness under heavy shedding
# plus "the runaway guard did not fire". INPUT/ is a symlink to ../khrt-e2e/INPUT.
igloo_e2e_case(khrt-stress breakup/khrt-stress "e2e;breakup;khrt;stress")
# threads-khrt-stress: khrt-stress at 1, 2 and 5 threads -- 25 parents and their 701 children, two parcel loops with
# an ordered window each, and a 5 MB scatter file.
igloo_threads_case(threads-khrt-stress breakup/khrt-stress "e2e;breakup;khrt;omp")
# khrt-deep: breakup children that shed children, to the fourth generation (which sheds nothing); a box deck built
# at test time, 25 pinned parcels (18 radii that break up, 7 that do not); every child's ID by the rule, an ID above
# 99999999 in full in every particle file; probe-ids of 64-bit IDs; the depth cap on a second deck (B1 = 1) whose
# fourth generation would shed. mpi-khrt-deep: the deck on one rank and on 4, the particle files byte for byte.
add_test(NAME khrt-deep
    COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/breakup/khrt-deep/check.py $<TARGET_FILE:IGLOO>
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/breakup/khrt-deep")
set_tests_properties(khrt-deep PROPERTIES
    LABELS "e2e;breakup;khrt"
    ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
    TIMEOUT 900)
# khrt-e2e-euler: the khrt-e2e case (model 3) with the Eulerian output on (out-file ALL, mollify off, out-time):
# its oracles, no parcel lost to a solver failure or a non-finite state, and the Eulerian mass = sum over
# exits of flow x time. RED while a breakup child enters without its state count (241 children lost at
# their first step, none flies) and while a shed segment deposits the parent's lowered flow (2.4e-3 short).
igloo_e2e_case(khrt-e2e-euler breakup/khrt-e2e-euler "e2e;breakup;khrt;euler")
# rd-evap-frozen: the reitz-diwakar-e2e case under model 4 with the evaporation rate frozen at zero; the
# RD87 rate oracle must hold unchanged. RED while breakup gives the droplet mass no share (d stays d0).
igloo_e2e_case(rd-evap-frozen breakup/rd-evap-frozen "e2e;breakup;evaporation;m4")
# tab-evap-frozen: the tab-e2e case under model 2 (TAB events, evaporation frozen at zero): the tab-e2e
# oracle plus a mass-free source field. RED while the event's size is not written to the model-2 state.
igloo_e2e_case(tab-evap-frozen breakup/tab-evap-frozen "e2e;breakup;evaporation;tab")
# etab-evap-frozen: the etab-e2e case under model 2 (ETAB events, evaporation frozen at zero): the etab-e2e
# oracle, the product velocity kick included, plus a mass-free source field. RED while the event's size is
# not written to the model-2 state: no drop seen broken, kicked drops seen unbroken, the gas 1e4x the flow.
igloo_e2e_case(etab-evap-frozen breakup/etab-evap-frozen "e2e;breakup;evaporation;etab")
# khrt-evap-frozen: the khrt-e2e case under model 4 (evaporation frozen at zero): the KH rate, the RT
# persistence, the children, no mass to the gas, the momentum/energy budgets, and the exit flows of parents
# and children adding up to the injected flow. RED while events do not reach the model-4 state, and while
# the exit record prints the injected or birth flow (exit flows 1.25x the injected).
igloo_e2e_case(khrt-evap-frozen breakup/khrt-evap-frozen "e2e;breakup;evaporation;khrt;m4")
# khrt-evap-frozen-euler: khrt-evap-frozen with the Eulerian output on (out-file ALL, mollify off, out-time):
# its oracles plus the Eulerian mass, sum rho_p V = sum over exits of flow x time. RED while a breakup child
# enters without its model's ODE state count: every child burns out at birth, the Eulerian mass 13 % off
# the exit-record sum.
igloo_e2e_case(khrt-evap-frozen-euler breakup/khrt-evap-frozen-euler "e2e;breakup;evaporation;khrt;m4;euler")
# khrt-evap-live: the khrt-e2e case under model 4 with live evaporation and negligible KH stripping (B1 1e8,
# no RT, mShedLim 1e-5): a KH shed counts the stripped mass only, so no child appears, and the evaporated
# flow closes the mass budget. RED while the shed counts the per-drop deficit m0 - m (17 children).
igloo_e2e_case(khrt-evap-live breakup/khrt-evap-live "e2e;breakup;evaporation;khrt;m4")
# khrt-shed-noexchange: the khrt-e2e case with NoDrag and NoHeat, so a KH shed is the only exchange left:
# every cell of the source field must be zero. RED while the shed cell receives the child's birth flux.
igloo_e2e_case(khrt-shed-noexchange breakup/khrt-shed-noexchange "e2e;breakup;khrt;source")
# tab-varrho, tab-evap-frozen-varrho, khrt-varrho: tab-e2e, tab-evap-frozen and khrt-e2e with a density that
# varies with temperature and heating drops: the mass is kept between events and conserved across them.
igloo_e2e_case(tab-varrho breakup/tab-varrho "e2e;breakup;tab")
igloo_e2e_case(tab-evap-frozen-varrho breakup/tab-evap-frozen-varrho "e2e;breakup;evaporation;tab")
igloo_e2e_case(khrt-varrho breakup/khrt-varrho "e2e;breakup;khrt")
# khrt-varcp: khrt-e2e with a varying cp (the enthalpy state of model 3): the energy deposit at the table's enthalpy
# telescopes, a KH child carries its parent's enthalpy, T follows an RK4 of the enthalpy history along every run of rows
# at one d and stays inside the bracket of every interval in which d changes.
igloo_e2e_case(khrt-varcp breakup/khrt-varcp "e2e;breakup;khrt")
# breakup-per-material: four materials in tab-e2e's box, each with its own breakup model, its word of
# [IGLOO-Physics], and its constant on its phase-file line (A: TAB, Comega 10; B: KH-RT, B1 40; C: none;
# D: KH-RT, B1 30); check.py reruns the case once per material with that material's model and its constant, in input.ini, for
# all four, and requires the same trajectories, exits and children counts; the setup log lists each line's constant
# and the KH children of B differ from those of D.
igloo_e2e_case(breakup-per-material breakup/breakup-per-material "e2e;breakup;infrastructure")
# khrt-plane: khrt-e2e with four planes normal to x (mid-cell, a cell face, mid-cell, the outlet face): the net
# flow through every plane is the injected flow, every record lies on its parcel's path and names its parent, and
# every child's first trajectory row is its birth on its parent's path. RED while plane-x is not read.
igloo_e2e_case(khrt-plane breakup/khrt-plane "e2e;breakup;khrt;output")
# khrt-exit-children: five water drops 5e-11 m before the outlet with B1 = 0.1 and mShedLim = 1e-4: each first step
# crosses the outlet and is final, and its KH shed makes a child born past the outlet. X0 one exit-step child per parent,
# X1 the outlet plane's records against the exit flows of each parent and its exit-step children, X2 the exit flows
# against the injected. RED with the exit-step child dropped (the shed still lowers the parent's flow).
igloo_e2e_case(khrt-exit-children breakup/khrt-exit-children "e2e;breakup;khrt")

# khrt-e2e-threads: thread-invariance of the KH-shed path: the drain runs after an OMP region
# and unitTraj/unitExit are written from inside it. Green on a solver capped at one shed per
# parent too, so a red indicts the multiple sheds, not the single-shed drain.
add_test(NAME khrt-e2e-threads
    COMMAND python3 -B check_threads.py "$<TARGET_FILE:IGLOO>"
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/breakup/khrt-e2e")
set_tests_properties(khrt-e2e-threads PROPERTIES
    LABELS "e2e;breakup;val;khrt;omp"
    TIMEOUT 600)
# All three rm -rf the same OUTPUT/ in the same working directory.
set_tests_properties(khrt-e2e khrt-e2e-rt khrt-e2e-threads PROPERTIES RESOURCE_LOCK khrt_output)
# window-khrt-e2e: the particle files' ordered window (tools/check_window_case.py): khrt-e2e at 1 thread, and at 5
# threads with the default budget and with a 64 KiB one (IGLOO_IOBUF_BYTES), in khrt-e2e/window-*/: the spill
# exercised, the bytes held within the budget, every .dat byte for byte the 1-thread run's.
add_test(NAME window-khrt-e2e
    COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_window_case.py
            ${CMAKE_CURRENT_SOURCE_DIR}/breakup/khrt-e2e $<TARGET_FILE:IGLOO>
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/breakup/khrt-e2e")
set_tests_properties(window-khrt-e2e PROPERTIES
    LABELS "e2e;breakup;khrt;omp;output"
    ENVIRONMENT "KMP_STACKSIZE=100M;IGLOO_EXE=$<TARGET_FILE:IGLOO>"
    TIMEOUT 600)

# ---------- infrastructure: combined output paths --------------------------------
# coupled-body: the euler, source and body-force accumulators combined in one run
igloo_e2e_case(coupled-body infrastructure/coupled-body "e2e;infrastructure")
# threads-coupled-body: coupled-body at 1, 2 and 5 threads (the Euler, source and body-force accumulators).
igloo_threads_case(threads-coupled-body infrastructure/coupled-body "e2e;infrastructure;omp")
# body-evap-m2, body-evap-m4, body-burn-m5: the body-force accumulators J = int m dt and W = int m g.v dt of models
# 2, 4 and 5 (out-file ALL and, through a ref-S/ sibling, S): source.tec momentum and energy telescoped against the
# trajectory rows to time-end.
igloo_e2e_case(body-evap-m2 infrastructure/body-evap-m2 "e2e;infrastructure;evaporation;source")
igloo_e2e_case(body-evap-m4 infrastructure/body-evap-m4 "e2e;infrastructure;evaporation;m4;source")
igloo_e2e_case(body-burn-m5 infrastructure/body-burn-m5 "e2e;infrastructure;combustion;source")
# db-2daxi: 2Daxi wedge + real MOSE solfile (its header carries particle vars, rho_p) + DB injection
# + euler-only output (out-file = e); behavioral gate, md5 A/B stays manual
igloo_e2e_case(db-2daxi infrastructure/db-2daxi "e2e;infrastructure")
# axis-200: axis face tagged `axisymmetric` (bcdef 200) rather than `sym` (300) -- what ATLAS
# emits and what the JPL nozzle cases use (db-2daxi tags face3 `sym` and injects both
# particles far off-axis). The axis face reflects.
# RED on a 200 branch that rotates about x there: a rotation cannot change a particle's
# radius, so a particle that reaches the axis is trapped in a period-2 rotation cycle and
# discarded.
igloo_e2e_case(axis-200 infrastructure/axis-200 "e2e;infrastructure")
# threads-axis-200: axis-200 at 1, 2 and 5 threads (the gas-order-2 wedge and its deposits).
igloo_threads_case(threads-axis-200 infrastructure/axis-200 "e2e;infrastructure;omp")
# wedge-fold: axis-200 + wp on the near-axis parcel, so the 200-face fold ROTATES it (as on the swirl-wedge cases).
# RED on a rotateVector that returns R(-theta) (the Rodrigues matrix transposed): the parcel folds out of the sector.
igloo_e2e_case(wedge-fold infrastructure/wedge-fold "e2e;infrastructure")
# planar-slab: a single-layer box of finite thickness is a planar 2D case, not a wedge -- the
# detector must compare the k-plane span at two radii (a slab's decays as 1/r). RED on a
# detector that reads the span at the outermost node only (the slab refused as an off-centre wedge).
igloo_e2e_case(planar-slab infrastructure/planar-slab "e2e;infrastructure;axisym")
# wall-approach: with the ord2 gas ghost ring filled only by blind linear extrapolation on every face,
# the gas sampled in the boundary dual row keeps a normal velocity INTO a solid wall and pushes
# parcels through it. Three parcels drift onto a 301 wall; RED on that fill they all hit it, at
# exactly the predicted x = 0.37/0.42/0.47 m, GREEN they decay away from it at the tracer rate.
igloo_e2e_case(wall-approach infrastructure/wall-approach "e2e;infrastructure;bc;gas")
# wall-kink-ord2: a single-layer block whose 301 wall has a kink toward the fluid; across it the ghost chord that ends
# the gas dual lies 245 um above the wall, the strip under it in no dual cell. Four NoDrag parcels reach the wall inside
# the strip, two (the controls) outside it. RED on a tracker that takes leaving the dual of a 2D block through such an
# edge for a gas-cell change: the four are given up with "no net progress" at the chord; RED on one that keeps the
# cell but times the step on the dual cell: "stuck in cell" 8-41 um into the strip; GREEN all six exit at the wall.
igloo_e2e_case(wall-kink-ord2 infrastructure/wall-kink-ord2 "e2e;infrastructure;bc;gas")
# wedge-axis-row: the converse -- a wedge whose axis row sits at r = 1e-8 with roundoff z (the JPL nozzle layout)
# must stay a wedge: the classifier's inner node must be clearly off the axis (r > 1e-3 r_max). RED on a classifier
# that takes the smallest r > 0 as its inner node (JPL 3-solver centreline Mach 2.10 -> 2.45).
igloo_e2e_case(wedge-axis-row infrastructure/wedge-axis-row "e2e;infrastructure;axisym")
# wedge-tiny: a single-layer sector of 5e-7 rad (at or below 1e-6 rad) takes the planar path with one
# notice, not the wedge fold; three parcels at the gas velocity leave at the outlet.
igloo_e2e_case(wedge-tiny infrastructure/wedge-tiny "e2e;infrastructure;axisym")
# plane-200-offaxis: a 200 face of a 3-D box reflects, though its normal points along the azimuth about the x axis
# (the face test of a wedge would take it for a sector plane); two straight paths mirrored to the outlet.
igloo_e2e_case(plane-200-offaxis infrastructure/plane-200-offaxis "e2e;infrastructure")
# two-mat: nm = 2 -- every per-material loop (solve, sourceMass slots, nfam, per-material files,
# krho fan-out) executes at arity 2.
igloo_e2e_case(two-mat infrastructure/two-mat "e2e;infrastructure")
# inlet-402-403: drag-stokes's box with inlet rows coded 402 (absolute speed and temperature) and 403 (speed as a
# factor on the gas): the first row of each parcel, the exit mass flow gp A and the Stokes relaxation from it.
igloo_e2e_case(inlet-402-403 infrastructure/inlet-402-403 "e2e;infrastructure;injection")
# two-fam-bc: two-mat's box with a bc.txt carrying one copy of the inlet table per family (ATLAS's
# order, copy c = family c), the families differing in krho and radius. Fed copy 1 for both, B
# injects A's diameter and both carry 0.34/(1 - 0.68) of the gas flow instead of their own share.
igloo_e2e_case(two-fam-bc infrastructure/two-fam-bc "e2e;infrastructure;bc;io")
# two-fam-bc-2blk: two-fam-bc on the same box split into two blocks joined by a 101 connection, the
# bc.txt holding each block's table once per family in ATLAS's order; check.py holds the run to the
# one-block sibling. Read as one copy per block, block 2 takes block 1's second copy -- an inlet at
# the interface and a connection on the outlet face -- and the run does not end.
igloo_e2e_case(two-fam-bc-2blk infrastructure/two-fam-bc-2blk "e2e;infrastructure;bc;io")
# two-fam-bc-2blk-mollify: the same two blocks with the field mollifier at its default (8 passes); check.py
# holds the smoothed source and eulerian fields cell by cell to the box run as one block. RED while each
# block is smoothed with zero flux at the 101 face: 400 of 1500 cells, E 9.1e-4 of the field scale.
igloo_e2e_case(two-fam-bc-2blk-mollify infrastructure/two-fam-bc-2blk-mollify "e2e;infrastructure;bc;mollify")
# rot-2blk: the box as two blocks, block 2 rotated 180 degrees about y, its boundary file written by ATLAS BCB
# (orientation 1 0 0 -1 at the interface); check.py holds it to the box run as one block (rotated cell map). RED
# with the smoothing halo taken at the own in-plane indices: euler T_p 2.0e-2 of the field scale.
igloo_e2e_case(rot-2blk infrastructure/rot-2blk "e2e;infrastructure;bc;io")
# chimera-2blk: drag-stokes's box as two overlapping blocks joined by chimera (102) faces (make_box_case.py
# --overlap 4 --families 2), each family copy repeating the chimera payload: the file is read (the routing
# line counts 50 facelets) and every parcel leaves at x = 0.15. RED on a reader without 102: pass 0 stops on
# the first payload ("bad BC cell line ... Legacy-schema"). G-M1/G-M2: the overlap's deposits mirrored into
# both blocks (each equal to the one-block run on its cells; the mirrored totals). RED without the mirror:
# block 2's overlap cells 0 (E 2.2e-2 of the scale), no mirrored-total line.
igloo_e2e_case(chimera-2blk infrastructure/chimera-2blk "e2e;infrastructure;bc;io;chimera")
# chimera-2blk-rim: block 2 one row shorter in y, block 1's face-2 facelets of the uncovered row written 100 (no
# donor): the block-change line counts 40 crossings through the connected cell and 10 rim exits, which leave at
# x = 0.085 with the facelet's area. RED without the connected-cell step and the rim count: no block-change line.
igloo_e2e_case(chimera-2blk-rim infrastructure/chimera-2blk-rim "e2e;infrastructure;bc;chimera")
# two-fam-bc-2blk-stretch-ord2: the box as two blocks of 1.667 mm | 3.333 mm cells joined by a 101 face, gas-order
# 2, T linear in x: the face plane's ghost nodes at the partner centres, the edge and corner nodes interpolated from
# the other block's gas; check.py holds trajectory T, source E and euler T_p to the same cells as one block, cell by
# cell outside the two face columns, by E's totals and T_p's mass-weighted means in them. RED without the interface
# pass: the face columns' E totals +1.7e-3 / -8.6e-4 and T_p means up to 5.2e-4 (10-13x the tolerances); with the gas
# sampler's Newton stopped at an absolute 1e-5 m: 3.67e-4 K, 2.0e-5 and 2.7e-7 outside them (4.6-18x).
igloo_e2e_case(two-fam-bc-2blk-stretch-ord2 infrastructure/two-fam-bc-2blk-stretch-ord2 "e2e;infrastructure;bc;gas")
# two-fam-bc-2blk-ord2-dual: the box as two blocks of 2 mm | 3 mm cells joined by a 101 face, gas-order 2, mollify
# off, two families injected at alpha 0.5 and beta 0.3 rad (off the dual-node lines at the face): the dual cell of a
# face vertex held as one across the face (routing line: 36 vertex classes, 50 ghost nodes at partner centres);
# check.py holds the source and both eulerian fields, every cell, to the same cells as one block. RED with each
# block reducing its own dual cells at the face: Fx/Fy/Fz 9.7e-5, E 6.8e-4, euler 3.0e-5 to 1.3e-3 of the scale.
igloo_e2e_case(two-fam-bc-2blk-ord2-dual infrastructure/two-fam-bc-2blk-ord2-dual "e2e;infrastructure;bc;gas;euler")
# two-fam-bc-2blk-ord2-dual-1l: the same on a one-layer box (--nz 1, alpha 0.5): 6 vertex classes, 10 ghost nodes.
# RED with each block's own dual: Fx/Fy 9.8e-5, E 6.8e-4, euler 3.1e-5 to 1.3e-3 of the scale.
igloo_e2e_case(two-fam-bc-2blk-ord2-dual-1l infrastructure/two-fam-bc-2blk-ord2-dual-1l "e2e;infrastructure;bc;gas;euler")
# two-fam-bc-2blk-ord2-dual-default: two-fam-bc-2blk-ord2-dual with the mollifier at its default (8 passes across
# the face through the halo). RED with each block's own dual: Fx/Fy/Fz 1.1e-5, E 4.5e-5, euler 2.9e-6 to 9.4e-5.
igloo_e2e_case(two-fam-bc-2blk-ord2-dual-default infrastructure/two-fam-bc-2blk-ord2-dual-default "e2e;infrastructure;bc;gas;euler")
# swirl-wedge-2blk-ord2-dual: swirl-wedge's wedge as two blocks of 8 mm | 12 mm cells joined by a 101 face,
# gas-order 2, mollify off, parcel 2 at y 0.505: swirl-wedge's oracle across the face, one block change per parcel,
# the routing line (41 vertex classes, 80 ghost nodes); Fy, Fz, v_p, w_p cell by cell against the same cells as one
# block. RED with each block's own dual: Fy 6.2e-4, Fz 4.4e-4, v_p 9.3e-4, w_p 3.3e-4 of the scale.
igloo_e2e_case(swirl-wedge-2blk-ord2-dual infrastructure/swirl-wedge-2blk-ord2-dual "e2e;infrastructure;bc;gas;axisym;euler")
# chimera-2blk-shift-ord2:chimera-2blk with block 2 shifted by half a cell, gas-order 2, T linear in x: each 102
# ghost node interpolated between two centres of the other block (a control: on a linear field the own linear
# fill is exact too; test_ghost_bc's G6u separates them on a quadratic field). G-X4: block 2's x-columns against the
# shifted one-block run, the mirror on the dual cells; RED with the centroid map: column 8 at 1.4e4 of the tolerance.
igloo_e2e_case(chimera-2blk-shift-ord2 infrastructure/chimera-2blk-shift-ord2 "e2e;infrastructure;bc;chimera;gas")
# chimera-2blk-mollify: chimera-2blk with the field mollifier at its default (8 passes), each chimera face smoothed
# through the halo of its layer-1 donors: check.py holds each block's smoothed source and eulerian fields cell by
# cell to the box run as one block (G-C6) and the once-counted total with the halo's exchange in the mirrored
# totals (G-M2s). RED with zero flux at the chimera faces: block 2 E 2.8e-3 of the scale (3.1e-2 without the
# mirror too); with the exchange left out of the mirrored totals, G-M2s 3.6e-4 of Sum |S|.
igloo_e2e_case(chimera-2blk-mollify infrastructure/chimera-2blk-mollify "e2e;infrastructure;bc;chimera;mollify")
# chimera-2blk-shift-mollify: chimera-2blk-shift-ord2's blocks (block 2 shifted by half a cell, two donors of
# weight 1/2) on a uniform gas with the mollifier on. Unsmoothed: block 2's cells 1-8 against the shifted one-block
# run within the split's bound (G-X1), block 1's mirrored totals 0 (G-X2), block 2's = block 1's cells 28-34 plus half
# of the cut cell 27 (G-X3); smoothed: each block within the seam bound of its one-block run (G-C6s), the once-counted
# total (G-M2s). RED with the centroid map: G-X1 cell 8 at 1.4e4 of the tolerance (rho1), G-X3 1.3e-3 of Sum |S|.
igloo_e2e_case(chimera-2blk-shift-mollify infrastructure/chimera-2blk-shift-mollify "e2e;infrastructure;bc;chimera;mollify")
# chimera-2blk-shift3: block 2 shifted by 0.3 of a cell (shares 0.3 and 0.7), gas-order 1, mollify off: block 2's
# cells 1-8 against the shifted one-block run (S3-1), block 1's mirrored totals 0 (S3-2), block 2's = block 1's cells
# 28-34 plus 0.7 of the cut cell 27 (S3-3). RED with the centroid map: S3-1 cell 8 at 7.9e3 of the tolerance (rho1);
# with the weights swapped: 1.1e4; with a cut cell's chord share flipped: S3-2 4.6e-4 of Sum |S|. At gas order 2
# (its ref-ord2 sibling): block 2's x-columns (S3-4), block 1's mirrored totals 0 (S3-5), block 2's = block 1's
# dual cells 28-35 plus 0.2 of the cut dual cell 27 (S3-6); RED with the centroid map: S3-4 column 8 at 1.05e4,
# S3-5 6.0e-4 of Sum |S|; with the cut dual cells dropped: S3-4 column 1 at 1.3e3, S3-6 18 of the tolerance; with
# the records looked up by the geometry cell: 724, 6.1.
igloo_e2e_case(chimera-2blk-shift3 infrastructure/chimera-2blk-shift3 "e2e;infrastructure;bc;chimera")
# varcp-tmin: a varying-cp table from 280 K, the parcels at 600 K on its extended last segment.
igloo_e2e_case(varcp-tmin infrastructure/varcp-tmin "e2e;infrastructure;heat")

# ---------- erosion (wall erosion by particle impact: [IGLOO-Erosion], OUTPUT/wall.tec) ------------------------
# test_erosion_laws: Oka et al. (2005) and Neilson-Gilchrist (1968) as production computes them, against their
# closed forms and the anchors of the papers (the maxima of g(alpha), eq. 7, the 35 deg threshold of Fig. 11).
igloo_unit_test(test_erosion_laws erosion/laws "unit;erosion")
# wall-flux: a box whose outlet face is a dispersed-phase wall (301), five assigned NoDrag streams on straight lines,
# material A in two groups and B in one, model none: wall.tec's zone and nodes, g-<mat> per wall cell from the
# streams' lines and from the bc-301 exit records, g-ero and rdot zero, no wall file without the section.
igloo_e2e_case(wall-flux erosion/wall-flux "e2e;erosion;io")
# wall-laws: the same box, eight straight NoDrag streams hitting the wall at 10-90 deg; material A Oka (silica's
# constants, n1 n2 k2 from their correlations), B Neilson-Gilchrist (Table I, k = 20 m/s): g, g-ero, rdot per
# cell against an independent oracle of the two laws; ref-direct/ gives n1, n2, k2 as values: the same wall.tec.
igloo_e2e_case(wall-laws erosion/wall-laws "e2e;erosion;io")
# [IGLOO-Erosion] refusals on wall-flux's case (INPUT symlinked, materials A and B), each RED on the reader without
# its check: the missing and the empty model stop at the next check (another payload), one token for two materials
# reads past its list and stops at the unknown-token check, an unknown token and the missing or negative
# wall-density run to the end with exit 0 (the missing density writes rdot = NaN; see erosion/refusals/INFO.md).
igloo_refusal_case(refuse-erosion-model-missing    erosion/refusals/model-missing
                   "IGLOO: [IGLOO-Erosion] model is missing"                   "e2e;refusal;erosion")
igloo_refusal_case(refuse-erosion-model-empty      erosion/refusals/model-empty
                   "IGLOO: [IGLOO-Erosion] model is empty"                     "e2e;refusal;erosion")
igloo_refusal_case(refuse-erosion-model-count      erosion/refusals/model-count
                   "IGLOO: [IGLOO-Erosion] model needs one token per material" "e2e;refusal;erosion")
igloo_refusal_case(refuse-erosion-model-token      erosion/refusals/model-token
                   "IGLOO: unknown [IGLOO-Erosion] model"                      "e2e;refusal;erosion")
igloo_refusal_case(refuse-erosion-density-missing  erosion/refusals/density-missing
                   "IGLOO: [IGLOO-Erosion] wall-density [kg/m^3] is missing or not positive" "e2e;refusal;erosion")
igloo_refusal_case(refuse-erosion-density-negative erosion/refusals/density-negative
                   "IGLOO: [IGLOO-Erosion] wall-density [kg/m^3] is missing or not positive" "e2e;refusal;erosion")
# The constants of the laws, on wall-laws's deck: a wall constant, an Oka constant, a Neilson-Gilchrist constant
# missing; n1 as a value and as s, q; k2-s without k2-q; one k for two materials; phi = 0; a token that is not a
# number; two values of Hv (RED without each check: erosion/refusals/INFO.md).
igloo_refusal_case(refuse-erosion-oka-wall-missing erosion/refusals/oka-wall-missing
                   "IGLOO: [IGLOO-Erosion] a constant of the models in use is missing" "e2e;refusal;erosion")
igloo_refusal_case(refuse-erosion-oka-missing      erosion/refusals/oka-missing
                   "IGLOO: [IGLOO-Erosion] a constant of the models in use is missing" "e2e;refusal;erosion")
igloo_refusal_case(refuse-erosion-ng-missing       erosion/refusals/ng-missing
                   "IGLOO: [IGLOO-Erosion] a constant of the models in use is missing" "e2e;refusal;erosion")
igloo_refusal_case(refuse-erosion-form-both        erosion/refusals/form-both
                   "IGLOO: [IGLOO-Erosion] give k2, n1 and n2 each as a value or as its s and q, once" "e2e;refusal;erosion")
igloo_refusal_case(refuse-erosion-form-partial     erosion/refusals/form-partial
                   "IGLOO: [IGLOO-Erosion] give k2, n1 and n2 each as a value or as its s and q, once" "e2e;refusal;erosion")
igloo_refusal_case(refuse-erosion-count            erosion/refusals/count
                   "IGLOO: [IGLOO-Erosion] a constant needs one value per material" "e2e;refusal;erosion")
igloo_refusal_case(refuse-erosion-range            erosion/refusals/range
                   "IGLOO: [IGLOO-Erosion] a constant out of its range" "e2e;refusal;erosion")
igloo_refusal_case(refuse-erosion-not-number       erosion/refusals/not-number
                   "IGLOO: [IGLOO-Erosion] a constant that is not a number" "e2e;refusal;erosion")
igloo_refusal_case(refuse-erosion-wall-count       erosion/refusals/wall-count
                   "IGLOO: [IGLOO-Erosion] a wall constant takes one value" "e2e;refusal;erosion")

# ---------- refusals (setup-time error stops) ------------------------------------------------
# Each is drag-stokes (or two-mat's phase.txt) plus ONE offending key/file. The expected text is the solver's own
# message; check_refusal.py also requires exit == IGLOO_ERROR_STOP_RC and that nothing integrated.
igloo_refusal_case(refuse-p2t              infrastructure/refusals/p2t
                   "liquid-conduction=P2T requires an evaporating material" "e2e;refusal;infrastructure")
# liquid-conduction = P2T's inputs: the liquid conductivity, and one liquid viscosity (mu-liq, or the breakup
# viscosity of a breaking material, which mu-liq must not duplicate).
igloo_refusal_case(refuse-p2t-kliq         infrastructure/refusals/p2t-kliq
                   "IGLOO: liquid-conduction = P2T requires k-liq"           "e2e;refusal;evaporation")
igloo_refusal_case(refuse-p2t-muliq        infrastructure/refusals/p2t-muliq
                   "IGLOO: liquid-conduction = P2T requires mu-liq"          "e2e;refusal;evaporation")
igloo_refusal_case(refuse-p2t-mu-zero      infrastructure/refusals/p2t-mu-zero
                   "IGLOO: breakup = Reitz-KHRT requires mu-liq"                                    "e2e;refusal;evaporation;breakup")
# a P2T liquid property given twice: the material-line token and its properties.dat column.
igloo_refusal_case(refuse-kliq-column-both  infrastructure/refusals/kliq-column-both
                   "IGLOO: k-liq given both on the material line and as a properties.dat column" "e2e;refusal;evaporation;io")
igloo_refusal_case(refuse-muliq-column-both infrastructure/refusals/muliq-column-both
                   "IGLOO: mu-liq given both on the material line and as a properties.dat column" "e2e;refusal;evaporation;io")
igloo_refusal_case(refuse-zgr              infrastructure/refusals/zgr
                   "boiling=ZGR requires an evaporating material"       "e2e;refusal;infrastructure")
igloo_refusal_case(refuse-lk-d2law         infrastructure/refusals/lk-d2law
                   "evaporation-interface=LK needs evaporation in"                  "e2e;refusal;evaporation")
igloo_refusal_case(refuse-properties-zones infrastructure/refusals/properties-zones
                   "zone count /= number of materials"                  "e2e;refusal;infrastructure")
igloo_refusal_case(refuse-properties-range infrastructure/refusals/properties-range
                   "zones do not share one temperature range"           "e2e;refusal;infrastructure")
# properties.dat contract: one enthalpy column (its datum unambiguous), every data row holding a number for
# every named column, a Psat column that does not decrease.
igloo_refusal_case(refuse-properties-two-enthalpy infrastructure/refusals/properties-two-enthalpy
                   "the enthalpy datum is ambiguous"                    "e2e;refusal;infrastructure")
igloo_refusal_case(refuse-properties-bad-row infrastructure/refusals/properties-bad-row
                   "unreadable rows: line 7 does not hold 4 numbers"    "e2e;refusal;infrastructure")
igloo_refusal_case(refuse-properties-psat  infrastructure/refusals/properties-psat
                   "Psat column: a pressure that decreases with T"      "e2e;refusal;evaporation")
# Pure-2D ATLAS files (refusals/make_pure2d.py, from planar-slab's inputs): a gas file of one node plane
# and a boundary file with 5-integer headers (b i j f code) stop at setup, saying what to give instead.
igloo_refusal_case(refuse-pure2d-mesh      infrastructure/refusals/pure2d-mesh
                   "IGLOO: a pure 2D mesh (one node plane) is not supported: give IGLOO the mesh of one cell layer"
                   "e2e;refusal;infrastructure")
igloo_refusal_case(refuse-pure2d-bc        infrastructure/refusals/pure2d-bc
                   "IGLOO: bc.txt has 5 header integers (a pure 2D ATLAS file): give IGLOO the boundary file of the one-cell-layer mesh"
                   "e2e;refusal;infrastructure;bc")
# The vapour columns: an Lv column off the Psat slope (kJ/kg written as J/kg), and Lv given both as a key
# and as a column.
igloo_refusal_case(refuse-vapour-cc        infrastructure/refusals/vapour-cc
                   "Lv column: not the slope of the Psat column"        "e2e;refusal;evaporation")
igloo_refusal_case(refuse-vapour-ini-both  infrastructure/refusals/vapour-ini-both
                   "IGLOO: latent-heat given both in input.ini and as a properties.dat column" "e2e;refusal;evaporation")
# bc.txt layouts: one copy of every block's table, or one copy per family in ATLAS's order; any
# other record count (two copies for A 3) and a copy that does not repeat copy 1's faces (two
# swapped headers) stop at setup. A reader that consumes copy 1 only runs both to completion.
igloo_refusal_case(refuse-bc-copies        infrastructure/refusals/bc-copies
                   "IGLOO: bc.txt record count is neither one copy nor one copy per family" "e2e;refusal;infrastructure;bc")
igloo_refusal_case(refuse-bc-copy-order    infrastructure/refusals/bc-copy-order
                   "IGLOO: bc.txt family copies do not repeat the faces of copy 1" "e2e;refusal;infrastructure;bc")
# Chimera (102) payloads (refusals/make_chimera.py: one record of a small overlap box spoiled): a counts line
# that is not two integers, a donor line that is not four integers and a weight, a donor outside its block, a
# layer whose weights do not sum to 1, a family copy whose counts differ from copy 1's.
igloo_refusal_case(refuse-chimera-counts   infrastructure/refusals/chimera-counts
                   "IGLOO: chimera donor counts line is not two non-negative integers" "e2e;refusal;infrastructure;bc;chimera")
igloo_refusal_case(refuse-chimera-donor-line infrastructure/refusals/chimera-donor-line
                   "IGLOO: chimera donor line is not four integers and a weight" "e2e;refusal;infrastructure;bc;chimera")
igloo_refusal_case(refuse-chimera-donor-cell infrastructure/refusals/chimera-donor-cell
                   "IGLOO: chimera donor list names a cell outside the donor block" "e2e;refusal;infrastructure;bc;chimera")
igloo_refusal_case(refuse-chimera-weights  infrastructure/refusals/chimera-weights
                   "IGLOO: chimera donor list is not normalised" "e2e;refusal;infrastructure;bc;chimera")
igloo_refusal_case(refuse-chimera-copies   infrastructure/refusals/chimera-copies
                   "IGLOO: bc.txt family copies do not repeat the chimera donor counts of copy 1" "e2e;refusal;infrastructure;bc;chimera")
# A one-sided periodic (201) face (refusals/make_periodic.py: face 3 names face-4 partners whose records are 400):
# the field mollifier's link table refuses it. RED on a link table without 201 records: the run integrates, exit 0.
igloo_refusal_case(refuse-periodic-not-mutual infrastructure/refusals/periodic-not-mutual
                   "IGLOO: a 101/201 connection is not mutual: the partner cell does not name this cell" "e2e;refusal;infrastructure;bc")
# The gas-order-2 dual across 101 faces (refusals/make_ord2.py): one record's orientation reversed in m, and
# d12 = 1 on a one-layer box.
igloo_refusal_case(refuse-ord2-orient infrastructure/refusals/ord2-orient
                   "IGLOO: 101 orientation disagrees with the partner cells" "e2e;refusal;infrastructure;bc")
igloo_refusal_case(refuse-ord2-slab   infrastructure/refusals/ord2-slab
                   "IGLOO: 101 orientation mixes the slab direction on a one-layer mesh" "e2e;refusal;infrastructure;bc")
# The same across a periodic (201) pair (refusals/make_ord2.py, one block): its first 201 record reversed in m, and
# d12 = 1 on a one-layer box. RED on the interface pass of 101 faces alone: both run, exit 0.
igloo_refusal_case(refuse-ord2-periodic-orient infrastructure/refusals/ord2-periodic-orient
                   "IGLOO: 201 orientation disagrees with the partner cells" "e2e;refusal;infrastructure;bc")
igloo_refusal_case(refuse-ord2-periodic-slab   infrastructure/refusals/ord2-periodic-slab
                   "IGLOO: 201 orientation mixes the slab direction on a one-layer mesh" "e2e;refusal;infrastructure;bc")
# Unknown model tokens are error stops: a selector that prints the menu and executes a plain
# `stop` exits 0, invisible to any harness or embedding parent.
igloo_refusal_case(refuse-drag-token        infrastructure/refusals/drag-token
                   "IGLOO: unknown drag model"                          "e2e;refusal;standard")
igloo_refusal_case(refuse-heat-token        infrastructure/refusals/heat-token
                   "IGLOO: unknown heat model"                          "e2e;refusal;standard")
igloo_refusal_case(refuse-breakup-token     infrastructure/refusals/breakup-token
                   "IGLOO: unknown breakup model"                       "e2e;refusal;breakup")
igloo_refusal_case(refuse-evaporation-token infrastructure/refusals/evaporation-token
                   "IGLOO: unknown evaporation model"                   "e2e;refusal;evaporation")
# Material-line tokens of the phase file (key=value after "<name> <groups>", written by ATLAS GPB):
# an unknown key and a non-numeric real must both stop the run at setup.
igloo_refusal_case(refuse-phase-missing     infrastructure/refusals/phase-missing
                   "IGLOO: cannot open the phase file"  "e2e;refusal;standard")
igloo_refusal_case(refuse-phase-token       infrastructure/refusals/phase-token
                   "IGLOO: unknown per-material key in the phase file"  "e2e;refusal;standard")
igloo_refusal_case(refuse-phase-token-real  infrastructure/refusals/phase-token-real
                   "IGLOO: a constant of a material is not one finite real number" "e2e;refusal;standard")
# A constant of a breakup model in [IGLOO-Physics], and a model on a material line, each stop the run by name.
igloo_refusal_case(refuse-breakup-section-key infrastructure/refusals/breakup-section-key
                   "IGLOO: unknown key in a section of input.ini" "e2e;refusal;breakup")
igloo_refusal_case(refuse-phase-model infrastructure/refusals/phase-model
                   "IGLOO: a model on the material line of the phase file" "e2e;refusal;breakup")
# INI-contract refusals, each RED on the reader without its check: method=3 runs to non-finite
# states, gas-order=3 silently becomes 2, out-file=nonsense means both with a warning,
# ode-solver=H-radau5 ends in a plain `stop`.
igloo_refusal_case(refuse-tab-method       infrastructure/refusals/tab-method
                   "IGLOO: TAB method must be 1 or 2"                   "e2e;refusal;breakup")
igloo_refusal_case(refuse-gas-order        infrastructure/refusals/gas-order
                   "IGLOO: gas-order must be 1 or 2"                    "e2e;refusal;infrastructure")
igloo_refusal_case(refuse-out-file         infrastructure/refusals/out-file
                   "IGLOO: unknown out-file token"                      "e2e;refusal;infrastructure")
igloo_refusal_case(refuse-ode-solver       infrastructure/refusals/ode-solver
                   "IGLOO: unknown ode-solver"                          "e2e;refusal;infrastructure")
# max-inner-iter = 0 would cap every segment before its first solver call: RED on a reader without the check (exit 0).
igloo_refusal_case(refuse-max-inner-iter   infrastructure/refusals/max-inner-iter
                   "IGLOO: max-inner-iter must be at least 1"           "e2e;refusal;infrastructure")
# boiling-temperature and its alias Tboil are one key: both given is ambiguous. RED on a reader that
# ignores the second name: the run goes through (exit 0).
igloo_refusal_case(refuse-boiling-temperature-both infrastructure/refusals/boiling-temperature-both
                   "give boiling-temperature or its alias Tboil, not both" "e2e;refusal;evaporation")
# boiling-pressure is a pressure: 0 Pa is refused. RED on a reader that ignores the key: the run goes through (exit 0).
igloo_refusal_case(refuse-boiling-pressure infrastructure/refusals/boiling-pressure
                   "IGLOO: boiling-pressure must be > 0" "e2e;refusal;evaporation")
# the same key on a material that does not evaporate (-1 Pa), refused as ICE refuses it. RED on a reader that
# checks it only for evaporation: the run goes through (exit 0).
igloo_refusal_case(refuse-boiling-pressure-noevap infrastructure/refusals/boiling-pressure-noevap
                   "IGLOO: boiling-pressure must be > 0" "e2e;refusal;infrastructure")
# Solidification (ODE models 6 and 7): the latent heat and the solid heat capacity have no default, T-nuc must
# lie below T-melt, no other phase model on the material, rho-solid not negative.
igloo_refusal_case(refuse-solid-hfus       infrastructure/refusals/solid-hfus
                   "IGLOO: solidification = on requires h-fus"               "e2e;refusal;solidification")
igloo_refusal_case(refuse-solid-tmelt       infrastructure/refusals/solid-tmelt
                   "IGLOO: solidification = on requires T-melt"               "e2e;refusal;solidification")
igloo_refusal_case(refuse-solid-cpsolid    infrastructure/refusals/solid-cpsolid
                   "IGLOO: solidification = on requires cp-solid"            "e2e;refusal;solidification")
igloo_refusal_case(refuse-solid-tnuc       infrastructure/refusals/solid-tnuc
                   "solidification=on requires T-nuc < T-melt"          "e2e;refusal;solidification")
igloo_refusal_case(refuse-solid-evap       infrastructure/refusals/solid-evap
                   "solidification=on is exclusive with evaporation"    "e2e;refusal;solidification")
igloo_refusal_case(refuse-solid-comb       infrastructure/refusals/solid-comb
                   "solidification=on with combustion is not supported" "e2e;refusal;solidification")
igloo_refusal_case(refuse-rho-solid        infrastructure/refusals/rho-solid
                   "IGLOO: rho-solid must be >= 0"                  "e2e;refusal;solidification")
# Wedge-layout contract: the fold band, the 2.5D gas sample and the meridian-frame deposits take
# refDir as the sector CENTRE (k-planes at -+delthe/2, what MOSE/ATLAS write); a sector [0, delthe]
# would run with everything rotated by delthe/2. Tiny generated wedge (make_wedge_case.py --theta0-deg 0.5).
igloo_refusal_case(refuse-wedge-offcentre  infrastructure/refusals/wedge-offcentre
                   "IGLOO: wedge sector must be centred"                "e2e;refusal;infrastructure;axisym")
# bc.txt column 8 and size-distribution files: drag-stokes with one offending inlet payload or table. RED
# on a list-directed reader: it ends a path at its slash (unsupported law "tables", exit 1), cuts a
# 600-character line to 512 silently and runs it as Dirac (exit 0), and lawCode stops with code 1.
igloo_refusal_case(refuse-psd-missing      infrastructure/refusals/psd-missing
                   "IGLOO: size-distribution file not found"            "e2e;refusal;injection")
igloo_refusal_case(refuse-psd-line-long    infrastructure/refusals/psd-line-long
                   "IGLOO: bc.txt inlet payload line too long"          "e2e;refusal;injection")
igloo_refusal_case(refuse-psd-token-long   infrastructure/refusals/psd-token-long
                   "IGLOO: bc.txt inlet payload token too long"         "e2e;refusal;injection")
igloo_refusal_case(refuse-psd-law-typo     infrastructure/refusals/psd-law-typo
                   "IGLOO: unsupported distribution law"                "e2e;refusal;injection")
igloo_refusal_case(refuse-psd-unsorted     infrastructure/refusals/psd-unsorted
                   "IGLOO: size-distribution file: the radii must increase" "e2e;refusal;injection")
igloo_refusal_case(refuse-psd-negative     infrastructure/refusals/psd-negative
                   "IGLOO: size-distribution file: a mass fraction is negative" "e2e;refusal;injection")
igloo_refusal_case(refuse-psd-three-col    infrastructure/refusals/psd-three-col
                   "IGLOO: size-distribution file: a data line must hold exactly two finite numbers" "e2e;refusal;injection")
igloo_refusal_case(refuse-psd-empty        infrastructure/refusals/psd-empty
                   "IGLOO: size-distribution file holds no data rows"   "e2e;refusal;injection")
igloo_refusal_case(refuse-psd-radius-zero  infrastructure/refusals/psd-radius-zero
                   "IGLOO: size-distribution file: a radius is not positive" "e2e;refusal;injection")
igloo_refusal_case(refuse-psd-mass-zero    infrastructure/refusals/psd-mass-zero
                   "IGLOO: size-distribution file: the mass fractions sum to zero" "e2e;refusal;injection")
# The burn law's constants and its exclusions: each its own error stop.
igloo_refusal_case(refuse-comb-brk         infrastructure/refusals/comb-brk
                   "combustion=Beckstead with breakup is not supported" "e2e;refusal;combustion")
igloo_refusal_case(refuse-comb-kburn       infrastructure/refusals/comb-kburn
                   "IGLOO: combustion = Beckstead requires K-burn" "e2e;refusal;combustion")
igloo_refusal_case(refuse-comb-nburn       infrastructure/refusals/comb-nburn
                   "IGLOO: n-burn must be in (0, 3)" "e2e;refusal;combustion")
# The constants that fixed the gas around the parcels were removed: on the line or in input.ini they stop the run.
igloo_refusal_case(refuse-comb-xeff        infrastructure/refusals/comb-xeff
                   "IGLOO: a removed constant" "e2e;refusal;combustion")
igloo_refusal_case(refuse-yinf-removed     infrastructure/refusals/yinf-removed
                   "IGLOO: a removed constant" "e2e;refusal;evaporation")
# A carrying material ([IGLOO-Physics] carry) without what it carries, without its yield.
igloo_refusal_case(refuse-carry-no-carried infrastructure/refusals/carry-no-carried
                   "IGLOO: carry requires carried" "e2e;refusal;combustion")
igloo_refusal_case(refuse-carry-no-yield   infrastructure/refusals/carry-no-yield
                   "IGLOO: carry requires yield" "e2e;refusal;combustion")
# An unknown word for the law of the share kept.
igloo_refusal_case(refuse-carry-law-token  infrastructure/refusals/carry-law-token
                   "IGLOO: unknown carry law" "e2e;refusal;combustion")
# A law for a material that does not burn.
igloo_refusal_case(refuse-carry-law-noburn infrastructure/refusals/carry-law-noburn
                   "IGLOO: carry requires combustion=Beckstead" "e2e;refusal;combustion")
# The rules of the constants and of the models: a key that is no constant of its section, too few words, the
# accommodation coefficient LK needs, a constant given twice, and the inputs of earlier versions.
igloo_refusal_case(refuse-constant-key      infrastructure/refusals/constant-key
                   "IGLOO: unknown key in a section of constants" "e2e;refusal;combustion")
igloo_refusal_case(refuse-models-words     infrastructure/refusals/models-words
                   "IGLOO: too few words in a key of [IGLOO-Physics]" "e2e;refusal;combustion")
igloo_refusal_case(refuse-lk-alpha-e  infrastructure/refusals/lk-alpha-e
                   "IGLOO: evaporation-interface = LK requires alpha-e" "e2e;refusal;combustion")
igloo_refusal_case(refuse-constant-twice     infrastructure/refusals/constant-twice
                   "IGLOO: a constant given twice on a material line" "e2e;refusal;combustion")
igloo_refusal_case(refuse-properties-section    infrastructure/refusals/properties-section
                   "IGLOO: a section of input.ini is not read" "e2e;refusal;combustion")
igloo_refusal_case(refuse-models-file     infrastructure/refusals/models-file
                   "IGLOO: the models file is not read" "e2e;refusal;combustion")
# What input.ini would lose: a constant in [IGLOO-Physics], a key in another section than its own, a misspelt key
# of [IGLOO-BC], a section given twice, the sections of earlier versions.
igloo_refusal_case(refuse-section-q-comb   infrastructure/refusals/section-q-comb
                   "IGLOO: unknown key in a section of input.ini" "e2e;refusal;infrastructure")
igloo_refusal_case(refuse-section-key      infrastructure/refusals/section-key
                   "IGLOO: unknown key in a section of input.ini" "e2e;refusal;infrastructure")
igloo_refusal_case(refuse-section-bc-key   infrastructure/refusals/section-bc-key
                   "IGLOO: unknown key in a section of input.ini" "e2e;refusal;infrastructure")
igloo_refusal_case(refuse-section-twice    infrastructure/refusals/section-twice
                   "IGLOO: a section of input.ini is given twice" "e2e;refusal;infrastructure")
igloo_refusal_case(refuse-section-old      infrastructure/refusals/section-old
                   "IGLOO: a section of input.ini is not read" "e2e;refusal;infrastructure")
# A value that is not one finite real (on the line and in input.ini), a burning material without q-comb, a carried
# material that does not exist, direct without T-burn.
igloo_refusal_case(refuse-constant-nan       infrastructure/refusals/constant-nan
                   "IGLOO: a constant of a material is not one finite real number" "e2e;refusal;combustion")
igloo_refusal_case(refuse-constant-inf       infrastructure/refusals/constant-inf
                   "IGLOO: a constant of a material is not one finite real number" "e2e;refusal;combustion")
igloo_refusal_case(refuse-constant-comma     infrastructure/refusals/constant-comma
                   "IGLOO: a constant of a material is not one finite real number" "e2e;refusal;combustion")
igloo_refusal_case(refuse-comb-qcomb  infrastructure/refusals/comb-qcomb
                   "IGLOO: combustion = Beckstead requires q-comb" "e2e;refusal;combustion")
igloo_refusal_case(refuse-carried-unknown infrastructure/refusals/carried-unknown
                   "IGLOO: the carried material is no material of the phase file" "e2e;refusal;combustion")
igloo_refusal_case(refuse-direct-no-tburn  infrastructure/refusals/direct-no-tburn
                   "IGLOO: combustion = direct requires T-burn" "e2e;refusal;combustion")
igloo_refusal_case(refuse-carry-varcp      infrastructure/refusals/carry-varcp
                   "a carrying material requires a constant cp and density" "e2e;refusal;combustion")
igloo_refusal_case(refuse-carry-relative   infrastructure/refusals/carry-relative
                   "a carrying material requires the absolute enthalpy datum (an Enthalpy_abs column)" "e2e;refusal;combustion")
# The carried fraction at injection (carried-0) outside [0, 1), and without a burning, carrying material.
igloo_refusal_case(refuse-carried0-range   infrastructure/refusals/carried0-range
                   "IGLOO: carried-0 must be in [0, 1)" "e2e;refusal;combustion")
igloo_refusal_case(refuse-carry-no-share infrastructure/refusals/carry-no-share
                   "IGLOO: carry = constant requires share" "e2e;refusal;combustion")
igloo_refusal_case(refuse-brk-sigma        infrastructure/refusals/brk-sigma
                   "IGLOO: breakup = TAB requires sigma" "e2e;refusal;breakup")
igloo_refusal_case(refuse-brk-mu           infrastructure/refusals/brk-mu
                   "IGLOO: breakup = TAB requires mu-liq" "e2e;refusal;breakup")
igloo_refusal_case(refuse-sigma-both       infrastructure/refusals/sigma-both
                   "IGLOO: sigma given both on the material line and as a properties.dat column" "e2e;refusal;breakup;io")
igloo_refusal_case(refuse-sigma-column     infrastructure/refusals/sigma-column
                   "Sigma column: a value that is not positive" "e2e;refusal;breakup;io")
# the Emissivity column: beside emissivity on the line, and zero on one row.
igloo_refusal_case(refuse-emissivity-column-both infrastructure/refusals/emissivity-column-both
                   "IGLOO: emissivity given both on the material line and as a properties.dat column" "e2e;refusal;radiation;io")
igloo_refusal_case(refuse-emissivity-column infrastructure/refusals/emissivity-column
                   "Emissivity column: zero on some rows and not on others" "e2e;refusal;radiation;io")
igloo_refusal_case(refuse-sigma-nm         infrastructure/refusals/sigma-nm
                   "IGLOO: a constant needs one value per material" "e2e;refusal;breakup")
igloo_refusal_case(refuse-bc-legacy        infrastructure/refusals/bc-legacy
                   "IGLOO: bc.txt line is not six integers with a 3-digit code" "e2e;refusal;infrastructure;bc")
igloo_refusal_case(refuse-bc-empty-payload infrastructure/refusals/bc-empty-payload
                   "IGLOO: bc.txt inlet payload line is empty" "e2e;refusal;infrastructure;bc")
# A steady face pinning on a code without an inlet payload (404, block 2 face 3), a 0-group line beside: refused
igloo_refusal_case(refuse-bc-code-404      infrastructure/refusals/bc-code-404
                   "IGLOO: a steady run injects through codes 401-403, 411 and 413 only: the bc file holds code 404 on block 2 face 3 (no inlet payload)"
                   "e2e;refusal;infrastructure;bc")
igloo_refusal_case(refuse-body-accel       infrastructure/refusals/body-accel
                   "body-accel: expected 3 values (gx gy gz)" "e2e;refusal;standard")
igloo_refusal_case(refuse-plane-x          infrastructure/refusals/plane-x
                   "IGLOO: [IGLOO-IO] plane-x must be a list of x positions [m]" "e2e;refusal;infrastructure")
# A 401 inlet line without its 10th field G (a bc.txt of an ATLAS before the mixture rule over the dispersed
# phases, its field 1 krho), and a negative field 1, krho/(1 - krho_tot) (the krho sum over the phases of a cell
# is ATLAS's to refuse).
igloo_refusal_case(refuse-bc-no-g          infrastructure/refusals/bc-no-g
                   "IGLOO: bc.txt 401 line without G (an ATLAS before the mixture rule): regenerate it" "e2e;refusal;infrastructure;bc")
igloo_refusal_case(refuse-krho-negative    infrastructure/refusals/krho-negative
                   "IGLOO: bc.txt 401 inlet: krho/(1 - krho_tot) and G must be finite and >= 0" "e2e;refusal;infrastructure")
# A 411/413 inlet (a 401/403 whose field 2 is the injection length delta): a field 2 that is negative, zero or not
# finite; and a run without a drag law (NoDrag), which has no speed over delta to give.
igloo_refusal_case(refuse-bc-delta-negative infrastructure/refusals/bc-delta-negative
                   "IGLOO: bc.txt 411/413 inlet: field 2 (delta) must be a finite number > 0" "e2e;refusal;infrastructure;bc")
igloo_refusal_case(refuse-bc-delta-zero    infrastructure/refusals/bc-delta-zero
                   "IGLOO: bc.txt 411/413 inlet: field 2 (delta) must be a finite number > 0" "e2e;refusal;infrastructure;bc")
igloo_refusal_case(refuse-bc-delta-nan     infrastructure/refusals/bc-delta-nan
                   "IGLOO: bc.txt 411/413 inlet: field 2 (delta) must be a finite number > 0" "e2e;refusal;infrastructure;bc")
igloo_refusal_case(refuse-delta-nodrag     infrastructure/refusals/delta-nodrag
                   "IGLOO: bc.txt 411/413 inlet: the speed over delta needs a drag law (drag = NoDrag)" "e2e;refusal;infrastructure;bc")
# The 401 checks on a 411 line (a 401 whose field 2 is delta), the record's own code in the stop: no G (field 10), and
# field 1 krho/(1 - krho_tot) negative.
igloo_refusal_case(refuse-bc-delta-no-g    infrastructure/refusals/bc-delta-no-g
                   "IGLOO: bc.txt 411 line without G (an ATLAS before the mixture rule): regenerate it" "e2e;refusal;infrastructure;bc")
igloo_refusal_case(refuse-bc-delta-krho-negative infrastructure/refusals/bc-delta-krho-negative
                   "IGLOO: bc.txt 411 inlet: krho/(1 - krho_tot) and G must be finite and >= 0" "e2e;refusal;infrastructure;bc")
# A 411 inlet whose speed ratio over delta is not finite at a finite gas speed > 0 (gas viscosity 0): the run stops at the
# first parcel's injection, naming the inlet, the family and the parcel diameter.
igloo_injection_stop_case(stop-delta-march-nonfinite infrastructure/refusals/delta-march-nonfinite
                   "IGLOO: the speed ratio over delta is not finite: inlet 411 of block 1 face 1 cell (1,1), family 1, parcel diameter  1.18900E-05 m, delta  1.00000E-03 m, gas speed  1.00000E+01 m/s" "e2e;refusal;infrastructure;bc")
# A gas file without a density variable (a box whose Roi( 1 ) is renamed, make_gas_refusals.py).
igloo_refusal_case(refuse-gas-no-density   infrastructure/refusals/gas-no-density
                   "IGLOO: the gas file has no density variable" "e2e;refusal;infrastructure")
igloo_refusal_case(refuse-plane-x-empty    infrastructure/refusals/plane-x-empty
                   "IGLOO: [IGLOO-IO] plane-x is empty" "e2e;refusal;infrastructure")
# A scatter floor that is negative, and one of two values (FiNeR reads a list's first value with no error).
igloo_refusal_case(refuse-scatter-floor-sign  infrastructure/refusals/scatter-floor-sign
                   "IGLOO: [IGLOO-IO] scatter-floor must be a number >= 0" "e2e;refusal;standard")
igloo_refusal_case(refuse-scatter-floor-count infrastructure/refusals/scatter-floor-count
                   "IGLOO: [IGLOO-IO] scatter-floor must be a number >= 0" "e2e;refusal;standard")
# drag-stokes-dopri5: the explicit solver (ode-solver = H-dopri5) on drag-stokes's own oracle.
# RED on a DOPRI5 whose per-step SOLOUT call has the eleven-argument form: IGLOO's interrupt
# never reaches DOPRI5 and every parcel is lost at injection with exit 0. Needs BOTH OSlo
# checkouts (IGLOO's lib/OSLO, hydra's lib/OSLO) on a DOPRI5 with the six-argument call and a
# silent label 79.
igloo_e2e_case(drag-stokes-dopri5 standard/drag-stokes-dopri5 "e2e;standard")
# translational periodic pair (bcdef 201): closed-form v(x) across wraps + modular-y; the source smoothed across the
# pair (S-P: unsmoothed siblings smoothed by check.py, periodic in y). S-P RED with zero flux at the 201 faces:
# 2.5e-8 of the field scale on the case itself (its deposits are uniform in y), 0.36 with only face 1's first row injecting.
igloo_e2e_case(periodic-y infrastructure/periodic-y "e2e;infrastructure")
# periodic-2d: periodic-y on a one-layer box, the 201 lines in ATLAS's nine-integer single-layer form (the partner
# face is the fifth integer). RED on a reader taking four index integers there: the partner's k read as its face,
# 18 of 25 parcels cycling to the outer iteration cap, the run not ending in 300 s. S-P as periodic-y's: RED 6.1e-8
# (the case), 0.29 (first row).
igloo_e2e_case(periodic-2d infrastructure/periodic-2d "e2e;infrastructure;bc")
# periodic-2d-ord2: periodic-2d at gas-order 2 with a temperature wave across the 201 pair: T follows the periodic
# extension of the cell-centre field (the 201 ghosts carry the partner side's gas). RED on the ring's linear fill.
igloo_e2e_case(periodic-2d-ord2 infrastructure/periodic-2d-ord2 "e2e;infrastructure;bc;gas")
# periodic-2d-ord2-dual: periodic-2d-ord2's box over two periods (make_box_case.py --periods 2), mollify off: the
# source and eulerian fields next to the 201 seam equal the cells one period away (the seam's dual cells held as one
# across the period), the twins' exits agree. RED on each side reducing its own half dual cell: no routing line,
# every additive field 10 times its tolerance at the seam (rho_p, n_p, E 1/3 of the scale, Fy 8.0e-2).
igloo_e2e_case(periodic-2d-ord2-dual infrastructure/periodic-2d-ord2-dual "e2e;infrastructure;bc;gas;euler")
# conn-103: drag-stokes's box with the outlet face coded 103, header only (no partner cell): the parcels leave as
# through a 400 face (check.py runs the 400 case beside it into ref-400/) and the run reports its block changes.
igloo_e2e_case(conn-103 infrastructure/conn-103 "e2e;infrastructure;bc")
# bc-center-2grp: pin_particles_bc_center, the one serial case that runs it with two groups
# (psd-* run it with one group; mpi-bc-center-2grp shares this INPUT/). Needs BOTH `A 2` (>=2
# groups, for the particle-index carry) and `fsample = 2` (for the cell-counter phase shift);
# neither trigger alone exposes both halves. INPUT/ symlinks standard/drag-stokes' bc.txt and
# solfile.tec.
# RED on particle-index and cell counters carried between calls (implicit SAVE):
# group 2: 13 particles, 12 of them ID 0.
igloo_e2e_case(bc-center-2grp infrastructure/bc-center-2grp "e2e;infrastructure;pinning")
# Injection placement on drag-stokes's box: several parcels per cell at ds = 0.25 cm with a 402 row, points on the
# face-cell edges each with its own cell's payload (inj-pack), the spacing from mdot-max at N_pmin = 3 (inj-mdotmax),
# a cell's own spacing in bc.txt column 9 (inj-dscell), the degeneracy floor ds-degen on graded rows (inj-dsdegen):
# the inlet plane, the spacing, the mass flow per cell, the populations.
igloo_e2e_case(inj-pack    infrastructure/inj-pack    "e2e;infrastructure;injection")
igloo_e2e_case(inj-mdotmax infrastructure/inj-mdotmax "e2e;infrastructure;injection")
igloo_e2e_case(inj-dscell  infrastructure/inj-dscell  "e2e;infrastructure;injection")
igloo_e2e_case(inj-dsdegen infrastructure/inj-dsdegen "e2e;infrastructure;injection")
# inj-pack-polar: the packing on an annular-sector inlet whose cells' first edges turn by 5 degrees from one column to
# the next: one hexagonal lattice over the whole face (spacing, lattice, every lattice node pinned) and the mass flow
# per cell. RED with the tangent taken per cell: 308 first rows closer than R, 277 of 304 lattice nodes unpinned.
igloo_e2e_case(inj-pack-polar infrastructure/inj-pack-polar "e2e;infrastructure;injection")
# inlet-401-g: drag-stokes's 401 inlet with the 10th field G (the cell's fixed mass flux, ATLAS's mixture rule over the
# dispersed phases) = rho_g U: the exit mass flow field 1 (mdot_gas + G A) per cell, and mdot-max's N_pmin with G (5).
igloo_e2e_case(inlet-401-g infrastructure/inlet-401-g "e2e;infrastructure;injection")
# inlet-delta: drag-stokes's box with rows coded 411 and 413 (a 401 and a 403 whose field 2 is the injection length
# delta) beside a 401 and a 403 row: a 411/413 parcel starts at the speed ratio a particle released at rest reaches over
# delta by Stokes drag (closed form), in place of kV
igloo_e2e_case(inlet-delta infrastructure/inlet-delta "e2e;infrastructure;injection")
# inlet-delta-u0: a 2x2x2 box with the gas at rest and four 411 cells: each parcel takes the speed ratio 1 without a
# march over delta, counted once per sweep on the [IGLOO] line check.py pins
igloo_e2e_case(inlet-delta-u0 infrastructure/inlet-delta-u0 "e2e;infrastructure;injection")
# inlet-face-velocity: drag-stokes's box with the gas u = 8 + 100 x, v = 3 m/s, whose face value on the inlet (8, 3, 0)
# differs from the injection cell's (8.125, 3, 0): a 401/411 parcel starts from the face's gas velocity (kV times it,
# along it for the normal token; its speed along explicit angles; the speed ratio over delta of its size), a 403 parcel
# from the cell's; the 401 mass flow is the face's
igloo_e2e_case(inlet-face-velocity infrastructure/inlet-face-velocity "e2e;infrastructure;injection")
# inlet-zero-load: two-fam-bc's inlet with field 1 zero on family A's rows 1-2 and on every record of family B
# (ATLAS's 401 of krho 0): no parcel pinned there, none carrying zero mass (dropZeroFlow).
igloo_e2e_case(inlet-zero-load infrastructure/inlet-zero-load "e2e;infrastructure;injection")
# inj-edge: drag-stokes's box injected with ds = 0.25 cm, whose advancing front pins lattice points on the inlet
# cells' edges, the domain's outer edge y = 0 among them (a few 1e-18 m outside the face): every parcel takes its
# own inlet cell and leaves at x = 0.15. RED on a search that rejects the point the pinning test accepts:
# no cell, block index 0, SIGSEGV after 5 of 472 exits.
igloo_e2e_case(inj-edge infrastructure/inj-edge "e2e;infrastructure;pinning")
# inj-edge-payload: drag-stokes's box with the inlet rows 1 and 3 at krho 0.68, kV 0.2 and a 2.5 mm lattice in row
# 2 only, whose points reach the edges it shares with rows 1 and 3: every parcel carries its own cell's payload
# (first-row velocity, total mass flow). RED on a search that moves edge points into the neighbouring row: 9
# parcels at 2 m/s instead of 1, the exit mass flow 2.8 % above the inlet's.
igloo_e2e_case(inj-edge-payload infrastructure/inj-edge-payload "e2e;infrastructure;pinning")
# ini-comment-eq: an `=` inside an in-section `;` comment line must be inert. A FiNeR that parses
# such a line as an option DROPS every option after it in the same section, at exit 0 -- so the
# gate is drag-stokes's INI plus one such line in [IGLOO-IO] and one in [IGLOO-Numerics], and the oracle
# is keys that follow them (print-dcell and out-file, gas-order). c1 is a POSITIVE witness
# (` >> Output field: gas coupling source`): an absence-only check would pass on a run that
# never reads the file. RED on that FiNeR (stderr `ERROR: parse "..." failed!`,
# `Defaulting to 2nd order`, the E+S default, euler1.tec written; a/b/c1/c2 FAIL, d PASS);
# GREEN on a FiNeR whose strip_inline_comment blanks the line before the `=` test.
igloo_e2e_case(ini-comment-eq infrastructure/ini-comment-eq "e2e;infrastructure;ini")
# foreign-keys, foreign-keys-db: every key IGLOO tests for presence (the boundary-injection path; the optional keys
# of the assigned-position path), set only in a [decoys] section, leaves the run equal to the deck cut at [decoys].
# RED on presence tests that search every section: setup stops at the first decoy (body-accel; temp0).
igloo_e2e_case(foreign-keys infrastructure/foreign-keys "e2e;infrastructure;io")
igloo_e2e_case(foreign-keys-db infrastructure/foreign-keys-db "e2e;infrastructure;io;injection")
# zero-group-line: a 0-group material line that no product= names (A 1, B 0 on drag-stokes's deck) is inert -- A's
# records and the source equal drag-stokes's, B's files hold no data row -- and the setup log names it once.
# RED on a reader without the notice (the inert half holds there too).
igloo_e2e_case(zero-group-line infrastructure/zero-group-line "e2e;infrastructure;io")
# zero-group-code-404: every line with 0 groups on refuse-bc-code-404's boundary file runs: no pinning, nothing injected
igloo_e2e_case(zero-group-code-404 infrastructure/zero-group-code-404 "e2e;infrastructure;io")
# [IGLOO-IO] timers = on: the [IGLOO-timing] report's phases, thread/rank lines, parcel counts
# (strided ownership) and allocated sizes (closed form of the mesh). INPUT/ symlinks vie-plait's.
igloo_e2e_case(timing-report infrastructure/timing-report "e2e;infrastructure;timing")
# solver-fail-consumed: a parcel deleted because the ODE solver gives up (`err < 0`, Lib_Integration) must still
# hand its remaining mass to the gas for the consumption models (2, 4, 5, 8), as the non-finite exit beside it does.
# tc-hexadecane itself burns out cleanly (the rhsEvaporation scrub), so the case forces the branch;
# solver-fail-consumed-m4 and solver-fail-midway force the same exit under models 4 and 1.
# tc-hexadecane's case with the ODE tolerances at 1e-30, unreachable in double precision:
# SDIRK4 fails on the first step of every parcel, so all 25 die at injection carrying their
# FULL mass and the source total is all-or-nothing. RED on a failure exit that hands the gas
# nothing: sum(wdot) = 0, resid 1.0; GREEN: the whole injected stream, resid 2.9e-7.
igloo_e2e_case(solver-fail-consumed infrastructure/solver-fail-consumed "e2e;infrastructure;evaporation")
# solver-fail-consumed-m4: the same failure exit under model 4 (breakup on, rate zero): the remnant must
# reach the gas as for model 2. RED while model 4 is not a consumption model on that exit.
igloo_e2e_case(solver-fail-consumed-m4 infrastructure/solver-fail-consumed-m4 "e2e;infrastructure;m4")
# solver-fail-midway: the ODE solver gives up mid-trajectory (max-steps-ode = 60 at a gas velocity jump, model 1,
# Eulerian output on): the parcel reverts to the last step the failing call accepted, past its entry into the cell
# (F1'), and the segment is deposited up to it, so the field's mass equals the exit records' sum of mdot*t within 1e-5.
# RED with the revert taken out: every exit record at its cell-entry time (F1', 25 parcels). L1: a sibling without row
# keys (ref-last/) ends every trajectory once at its exit record (RED before the parcel rule: at the cell entry).
igloo_e2e_case(solver-fail-midway infrastructure/solver-fail-midway "e2e;infrastructure;euler")
# solver-fail-refine: the solver gives up on a refinement call (max-steps-ode = 10, in the first cell): the exit
# record lies inside the cell, the field holds the exit records' mdot*t, and a body-force sibling closes Fx on the drag
# reaction plus the impulse. RED with the revert taken out: X past the face, the field -1.000, Fx -9.840e-1 of it.
igloo_e2e_case(solver-fail-refine infrastructure/solver-fail-refine "e2e;infrastructure;euler")
# inner-loop-cap: a mesh stretch (left cells 5e-6 m, right cells 1000 times longer) and [IGLOO-Numerics] max-inner-iter = 5:
# every parcel finalizes its 30 left crossings (4 solver calls each) and is capped on the first right cell (7 calls).
# C0 the cap once per parcel there; C1 each parcel ends at its last accepted step, one state in that cell, its
# trajectory ending at the cell entry; C2 the Eulerian mass equals the exit records' mdot*t within 1e-5; C4 a sibling of
# evaporating drops (ref-consumed/) hands the gas the whole injected flow within 1e-10. RED with the cap without the
# revert: C1 32 rows, C2 -9.709e-1, C4 -9.984e-1; without the consumed hand-off: C4 -9.455e-1.
igloo_e2e_case(inner-loop-cap infrastructure/inner-loop-cap "e2e;infrastructure;exits")
# stuck-cell: parcels at rest in a gas at rest (402 inlet, |v| = 0): the residency guard ends each one once, at its
# injection point, before the zero-progress guard or the outer cap. L1: a sibling without row keys (ref-last/) ends
# every trajectory once at its exit record (RED before the parcel rule: the injection row alone).
igloo_e2e_case(stuck-cell infrastructure/stuck-cell "e2e;infrastructure;guard")
# rest-stop: 251 streams the Stokes drag stops in a gas at rest, at both gas orders in a 3-D and a planar box: each at
# y0 + v0 tau, its exit time within tau + 0.2 s of tau ln(v0 / 1e-8 m/s); RED without the bound: up to 142 s past it
igloo_e2e_case(rest-stop infrastructure/rest-stop "e2e;infrastructure;exits")
# plane-back: parcels thrown at 10 m/s into a gas at rest under a body acceleration toward the inlet turn back: each plane
# is crossed forward and then backward, the trajectory on the closed form, the flows through each plane cancelling.
igloo_e2e_case(plane-back infrastructure/plane-back "e2e;infrastructure;output")
# sym-plane-skate: twelve streams launched toward a symmetry plane (300), 0.1 and 50 m/s at 1 and 10 degrees: no
# give-up guard or solver failure, every parcel at the outlet; the grazing fast streams slide on the plane, the
# steep ones reflect. RED: the plane made an exit (6 of 12 leave at z = 0); the residency guard at one segment
# (12 'stuck in cell' at gas order 1). The -ord2 twin runs the same streams at gas order 2.
igloo_e2e_case(sym-plane-skate infrastructure/sym-plane-skate "e2e;infrastructure;bc;guard")
igloo_e2e_case(sym-plane-skate-ord2 infrastructure/sym-plane-skate-ord2 "e2e;infrastructure;bc;guard;gas")
# sym-plane-bounce: six slow streams pressed onto a symmetry plane by gravity in a 0.1 m/s gas bounce up to 158 times
# in one cell: at gas order 1 a reflection is not residency, so no 'stuck in cell' and every exit at the outlet.
# RED with reflections counted: 6 'stuck in cell' in cell 3. The -ord2 twin (a reflection restarts the count there)
# is the control. Both write a row at nearly every segment end (print-ds 1e-5 m) and witness more than 11 rows of one
# parcel in one cell (158 at either order; RED with print-ds at the cell: 2); their rows are the parcel rule's replayed on a
# sibling that writes every segment end (ref-ends/).
igloo_e2e_case(sym-plane-bounce infrastructure/sym-plane-bounce "e2e;infrastructure;bc;guard")
igloo_e2e_case(sym-plane-bounce-ord2 infrastructure/sym-plane-bounce-ord2 "e2e;infrastructure;bc;guard;gas")
# sym-plane-creep: sym-plane-bounce's six streams in a 3 mm/s gas creep along the plane by less than 1e-7 m per
# reflection: the progress guard (100 reflections within 1e-4 m) ends each one as 'stuck in cell' in
# the cell where it landed, code 0. RED with the bound at 0: 6 'hit outer maxIter'. The -ord2 twin (a trajectory
# row at every reflection) also bounds the rows per parcel: RED with the window at 10 reflections, 21 rows each.
igloo_e2e_case(sym-plane-creep infrastructure/sym-plane-creep "e2e;infrastructure;bc;guard")
igloo_e2e_case(sym-plane-creep-ord2 infrastructure/sym-plane-creep-ord2 "e2e;infrastructure;bc;guard;gas")
# sym-plane-hop: three parcels bouncing in place on the plane in a gas at rest (Stokes drag, gravity), the hops shorter
# than the solver's steps: the 100th reflection at the closed form's time within 5e-3, a row per reflection with its
# time increasing, every rebound leaving the plane. RED with the chord's crossing: -8.8e-2, 82 rows, 14 rows w < 0.
igloo_e2e_case(sym-plane-hop infrastructure/sym-plane-hop "e2e;infrastructure;bc")
# exit-census: seven assigned streams in drag-stokes's box, each stopped one way: three leave through the outlet,
# three are inside at time-end, one starts outside the box (no cell holds it) and is not integrated. Every parcel
# leaves one exit record, code 0 where the integration stopped inside. RED with no record for the time-end and
# never-integrated stops: records for IDs 1-3 only. L1: a sibling without row keys (ref-last/) ends each integrated
# parcel's trajectory once at its exit record, ID 7 without one (RED with the last row left out: 6 parcels).
igloo_e2e_case(exit-census infrastructure/exit-census "e2e;infrastructure;io")
# traj-variables: tab-e2e's case with [IGLOO-IO] traj-variables = all: the headers of the trajectory, snapshot and
# scatter files; St, Re_p, Ma_p, Nu, We, Oh of every row from the row's own state and the uniform gas; ref-default/
# (the key absent: the same bytes without the adim columns), ref-none/ (X Y Z d_p m_p ID alone), ref-cell/ (adim
# alone, the Stokes number on the cell's edge).
igloo_e2e_case(traj-variables infrastructure/traj-variables "e2e;infrastructure;io")
# A traj-variables token that names no group stops the run.
igloo_refusal_case(refuse-traj-variables-token infrastructure/traj-variables-token
                   "IGLOO: unknown traj-variables token" "e2e;refusal;infrastructure;io")
# A particle-format value that names no format stops the run.
igloo_refusal_case(refuse-particle-format-token infrastructure/refusals/particle-format-token
                   "IGLOO: [IGLOO-IO] particle-format must be ascii or binary" "e2e;refusal;infrastructure;io")
# A field-format value that names no format stops the run; field-format = szplt stops a build without TecIO at the
# input read, and in a build with TecIO writes source.szplt (field-format-szplt).
igloo_refusal_case(refuse-field-format-token infrastructure/refusals/field-format-token
                   "IGLOO: [IGLOO-IO] field-format must be ascii or szplt" "e2e;refusal;infrastructure;io")
if(USE_TECIO)
    igloo_e2e_case(field-format-szplt infrastructure/refusals/field-format-szplt "e2e;infrastructure;io")
else()
    igloo_refusal_case(refuse-field-format-szplt infrastructure/refusals/field-format-szplt
                       "IGLOO: [IGLOO-IO] field-format = szplt needs a build with TecIO (USE_TECIO=ON)"
                       "e2e;refusal;infrastructure;io")
endif()
# An atomic-output value other than true, nosync and false stops the run.
igloo_refusal_case(refuse-atomic-output infrastructure/refusals/atomic-output
                   "IGLOO: [IGLOO-IO] atomic-output must be true, nosync or false" "e2e;refusal;infrastructure;io")
# atomic-output: drag-stokes's sweep (two grid files, four particle files) in nine legs of its own (check.py runs
# IGLOO): the key absent and nosync byte for byte; a temporary name that cannot be opened, a disk full past 100 KiB and
# past limits placed in each file (half of it, 600 bytes and one byte before its end): a warning per file, the previous
# file kept, exit 0; false writes in place (cut past 100 KiB, a warning per file); a killed run's temporary files
# removed at set-up and at the end.
add_test(NAME atomic-output
    COMMAND python3 -B check.py $<TARGET_FILE:IGLOO>
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/infrastructure/atomic-output")
set_tests_properties(atomic-output PROPERTIES
    LABELS "e2e;infrastructure;io"
    ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M;IGLOO_EXE=$<TARGET_FILE:IGLOO>"
    TIMEOUT 300)
# injection-records: wall-flux's box and streams: injection-<mat>.dat, one zone per group, every record its stream's
# [IGLOO-BC] state, m_p, npdot and ID; ref-off/ (out-injection = off): no injection file, the same exit records.
igloo_e2e_case(injection-records infrastructure/injection-records "e2e;infrastructure;io")
# particle-format: tab-e2e's box, every particle stream; its text files against particle-format = binary run into
# ref-binary/ and, at one thread, ref-binary-omp1/: rows at the text's print precision, zones, --to-tec, size, bytes.
igloo_e2e_case(particle-format infrastructure/particle-format "e2e;infrastructure;io")
# three runs (the text deck at 5 threads, the binary siblings at 5 and at 1): threads-tab-e2e's limit
set_tests_properties(particle-format PROPERTIES TIMEOUT 900)

# vv-order, check-order: the V&V figures (verify.py) and the printouts of the gates that pick parcels (check.py) are
# the same whatever the order of the records of each zone of the .dat files and of a trajectory file's zones
# (vv_order_check.py). Both read the cases' fresh OUTPUT/, which each case starts by removing: each case is a fixture,
# its output a lock.
foreach(_c tab-e2e burn-box solid-box conv-nu temp-relax drag-stokes body-force coupled-body periodic-y
        tab-hf92 etab-hf92 khrt-hf93 mhb98-water beckstead-air d2law-varcp body-evap-m2 body-evap-m4 body-burn-m5
        boiling-zgr-flash boiling-zgr-hot boiling-zgr-switch sym-plane-bounce sym-plane-bounce-ord2)
    set_tests_properties(${_c} PROPERTIES FIXTURES_SETUP order_${_c} RESOURCE_LOCK ${_c}_output)
endforeach()
add_test(NAME vv-order COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/vv_order_check.py
    ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR}/vv-order breakup/tab-e2e combustion/burn-box
    solidification/solid-box standard/conv-nu standard/temp-relax standard/drag-stokes standard/body-force
    infrastructure/coupled-body infrastructure/periodic-y breakup/tab-hf92 breakup/etab-hf92 breakup/khrt-hf93
    evaporation/mhb98-water combustion/beckstead-air)
set_tests_properties(vv-order PROPERTIES
    LABELS "e2e;infrastructure;vv"
    FIXTURES_REQUIRED "order_tab-e2e;order_burn-box;order_solid-box;order_conv-nu;order_temp-relax;order_drag-stokes;order_body-force;order_coupled-body;order_periodic-y;order_tab-hf92;order_etab-hf92;order_khrt-hf93;order_mhb98-water;order_beckstead-air"
    RESOURCE_LOCK "tab-e2e_output;burn-box_output;solid-box_output;conv-nu_output;temp-relax_output;drag-stokes_output;body-force_output;coupled-body_output;periodic-y_output;tab-hf92_output;etab-hf92_output;khrt-hf93_output;mhb98-water_output;beckstead-air_output"
    SKIP_RETURN_CODE 77
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    TIMEOUT 900)
add_test(NAME check-order COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/vv_order_check.py --printout
    ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR}/check-order evaporation/d2law-varcp
    infrastructure/body-evap-m2 infrastructure/body-evap-m4 infrastructure/body-burn-m5
    evaporation/boiling-zgr-flash evaporation/boiling-zgr-hot evaporation/boiling-zgr-switch
    infrastructure/sym-plane-bounce infrastructure/sym-plane-bounce-ord2)
set_tests_properties(check-order PROPERTIES
    LABELS "e2e;infrastructure"
    FIXTURES_REQUIRED "order_d2law-varcp;order_body-evap-m2;order_body-evap-m4;order_body-burn-m5;order_boiling-zgr-flash;order_boiling-zgr-hot;order_boiling-zgr-switch;order_sym-plane-bounce;order_sym-plane-bounce-ord2"
    RESOURCE_LOCK "d2law-varcp_output;body-evap-m2_output;body-evap-m4_output;body-burn-m5_output;boiling-zgr-flash_output;boiling-zgr-hot_output;boiling-zgr-switch_output;sym-plane-bounce_output;sym-plane-bounce-ord2_output"
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    TIMEOUT 900)

# ---------- mpi (registered only in a USE_MPI build) ----------------------------
# See mpi/INFO.md. Each dir symlinks its parent case's INPUT/, input.ini and check.py, so the fixture
# and the oracle are literally the same files -- "check.py passes unmodified" is not a claim here,
# it is the same inode. Rank counts x threads stay <= 8.
if(USE_MPI AND MPIEXEC_EXECUTABLE)
    igloo_e2e_case_mpi(mpi-drag-stokes    mpi/drag-stokes    2 2 "e2e;mpi;standard")
    igloo_e2e_case_mpi(mpi-conv-nu        mpi/conv-nu        4 2 "e2e;mpi;standard")
    # children: 241 of them, which the oracle counts out of the solver log
    igloo_e2e_case_mpi(mpi-khrt           mpi/khrt           4 2 "e2e;mpi;breakup")
    # the planes file merged from four shards, and the birth rows of children born on their parent's rank
    igloo_e2e_case_mpi(mpi-khrt-plane     mpi/khrt-plane     4 2 "e2e;mpi;breakup;output")
    # two groups (ngroups=2): the merge's per-zone loop, which mpi-two-fam-bc-2blk-ord2-dual-np3 runs too
    igloo_e2e_case_mpi(mpi-bc-center-2grp mpi/bc-center-2grp 4 2 "e2e;mpi;infrastructure")
    # nm=2, as the other mpi-*-two-mat cases: six shards merged per sweep, two sourceMass slots, two euler families
    igloo_e2e_case_mpi(mpi-two-mat        mpi/two-mat        4 2 "e2e;mpi;infrastructure")
    # the [IGLOO-timing] report at four ranks: the per-rank gather, one line and the strided parcel count per rank
    igloo_e2e_case_mpi(mpi-timing-report  mpi/timing-report  4 2 "e2e;mpi;infrastructure;timing")
    # a tabulated injection law at four ranks: psd-table's Kolmogorov-Smirnov and Anderson-Darling oracle on the
    # merged output (the size-distribution file loaded on every rank)
    igloo_e2e_case_mpi(mpi-psd-table      mpi/psd-table      4 2 "e2e;mpi;injection")
    # gas-order 2 across a 101 face on 3 ranks against the same binary on one (its own check.py, ref-serial/)
    igloo_e2e_case_mpi(mpi-two-fam-bc-2blk-ord2-dual-np3 mpi/two-fam-bc-2blk-ord2-dual-np3 3 2 "e2e;mpi")
    # n=1 vs n=4 of the same binary: witness, file layout, .dat multisets, .tec fields. Launches
    # mpiexec itself (as khrt-e2e-threads launches its own runs), so it is not an igloo_e2e_case_mpi.
    add_test(NAME mpi-consistency
        COMMAND python3 -B check.py "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
                                   "$<TARGET_FILE:IGLOO>"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/consistency")
    set_tests_properties(mpi-consistency PROPERTIES
        LABELS "e2e;mpi;infrastructure;consistency"
        ENVIRONMENT "OMP_NUM_THREADS=2;KMP_STACKSIZE=100M"
        TIMEOUT 900)
    # the same n=1 vs n=4 gate on the nm=2 fixture (same check.py, symlinked): six .dat multisets and
    # three .tec fields must agree across the rank count
    add_test(NAME mpi-consistency-two-mat
        COMMAND python3 -B check.py "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
                                   "$<TARGET_FILE:IGLOO>"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/consistency-two-mat")
    set_tests_properties(mpi-consistency-two-mat PROPERTIES
        LABELS "e2e;mpi;infrastructure;consistency"
        ENVIRONMENT "OMP_NUM_THREADS=2;KMP_STACKSIZE=100M"
        TIMEOUT 900)
    # khrt-deep on one rank and on 4 (its own check.py, OUTPUT/mpi/): the 4-rank run's particle files the one-rank run's
    add_test(NAME mpi-khrt-deep
        COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/breakup/khrt-deep/check.py $<TARGET_FILE:IGLOO> 4
                           "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/breakup/khrt-deep")
    set_tests_properties(mpi-khrt-deep PROPERTIES
        LABELS "e2e;mpi;breakup"
        ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
        TIMEOUT 900)
    # the same gate on psd-table's 20 000 parcels, whose diameters every rank draws at pin time from the tabulated
    # law: a per-rank stream would pass the statistical oracle at every rank count and differ from the 1-rank run here
    add_test(NAME mpi-consistency-psd
        COMMAND python3 -B check.py "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
                                   "$<TARGET_FILE:IGLOO>"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/consistency-psd")
    set_tests_properties(mpi-consistency-psd PROPERTIES
        LABELS "e2e;mpi;injection;consistency"
        ENVIRONMENT "OMP_NUM_THREADS=2;KMP_STACKSIZE=100M"
        TIMEOUT 900)
    # the same gate on burn-box-residue: the residues live on the rank of their parent, so their IDs, rows and exit
    # records and the product's banner count (25) must not depend on the decomposition (its check.py adds the banner)
    add_test(NAME mpi-consistency-residue
        COMMAND python3 -B check.py "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
                                   "$<TARGET_FILE:IGLOO>"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/consistency-residue")
    set_tests_properties(mpi-consistency-residue PROPERTIES
        LABELS "e2e;mpi;combustion;consistency"
        ENVIRONMENT "OMP_NUM_THREADS=2;KMP_STACKSIZE=100M"
        TIMEOUT 900)
    # the binary particle files (particle-format = binary) on mpi/consistency's deck: 1 vs 4 ranks, the same bytes
    add_test(NAME mpi-particle-binary
        COMMAND python3 -B check.py "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
                                   "$<TARGET_FILE:IGLOO>"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/particle-binary")
    set_tests_properties(mpi-particle-binary PROPERTIES
        LABELS "e2e;mpi;infrastructure;consistency"
        ENVIRONMENT "OMP_NUM_THREADS=2;KMP_STACKSIZE=100M"
        TIMEOUT 900)
    # a shard or a merged particle file that cannot be written at two ranks (a directory at its name, a full device):
    # the root warns once and the run goes on; a failed shard keeps the previous file and leaves no shard, a failed merge
    # keeps both shards; the same for the merged snapshot and the exit record of a time-accurate run in block mode
    # (stepdrive; the record replaced whole at its first step or begun again at the next, appended to in place after),
    # and the population file's status on every rank
    add_test(NAME mpi-atomic-output
        COMMAND python3 -B check.py "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
                                   "$<TARGET_FILE:IGLOO>" "${CMAKE_CURRENT_BINARY_DIR}/stepdrive"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/atomic-output")
    set_tests_properties(mpi-atomic-output PROPERTIES
        LABELS "e2e;mpi;infrastructure"
        ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
        TIMEOUT 900)
    # the same gate on the chimera overlap mirror (chimera-2blk-mollify, and its half-shifted sibling): the fields and
    # the mirrored-total lines the root prints must not depend on the decomposition (the mirror acts on rank-summed fields)
    foreach(_c chimera chimera-shift)
        add_test(NAME mpi-consistency-${_c}
            COMMAND python3 -B check.py "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
                                       "$<TARGET_FILE:IGLOO>"
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/consistency-${_c}")
        set_tests_properties(mpi-consistency-${_c} PROPERTIES
            LABELS "e2e;mpi;infrastructure;consistency;chimera"
            ENVIRONMENT "OMP_NUM_THREADS=2;KMP_STACKSIZE=100M"
            TIMEOUT 900)
    endforeach()
    # the cross-rank sum in rank order: at n = 3 and 4 the grid fields are the same bytes with the library's
    # default collectives and with its ring allreduce (I_MPI_ADJUST_ALLREDUCE=8; Open MPI's coll_tuned algorithm 4
    # under use_dynamic_rules), and within 1e-12 of n = 1. Fixture: the 1672-parcel vortex cloud (every cell fed by
    # every rank); check.py sets one thread per rank itself.
    # A time-accurate run on two ranks: refused at set-up (the step interface runs on one rank); the rank witness first
    add_test(NAME mpi-ta-refuse-ranks
        COMMAND bash -c "ulimit -s unlimited; rm -rf OUTPUT; mkdir -p OUTPUT; ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:IGLOO> 1>run_out.txt 2>run_err.txt; echo $? > rc.txt; python3 -B check.py"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/ta-refuse-ranks")
    set_tests_properties(mpi-ta-refuse-ranks PROPERTIES
        LABELS "unit;mpi;refusal"
        ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
        TIMEOUT 120)
    add_test(NAME mpi-determinism
        COMMAND python3 -B check.py "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
                                   "$<TARGET_FILE:IGLOO>"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/determinism")
    set_tests_properties(mpi-determinism PROPERTIES
        LABELS "e2e;mpi;infrastructure;consistency"
        ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
        TIMEOUT 900)

    # The two-sweep harness under mpiexec (setup_static, then reset_state + solve + writeout per sweep:
    # the embedding mode) in a private dir that symlinks the repeatability case's INPUT/ and input.ini.
    # rc gate != 0 as igloo_e2e_case_mpi, the rank witness on every log, check_twosweep.py unchanged.
    function(igloo_twosweep_case_mpi name casedir nranks nthreads labels gasfile)
        set(_oracle "python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_twosweep.py")
        set(_run "${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${nranks} ${CMAKE_CURRENT_BINARY_DIR}/twosweep")
        set(_wit "MPI ranks = ${nranks}")
        set(_cmd "ulimit -s unlimited; rm -rf OUTPUT; mkdir -p OUTPUT; ${_run} 1>run_out.txt 2>run_err.txt; rc=$?; if [ \"$rc\" -ne 0 ]; then echo \"[FAIL] mpiexec exit $rc on ${nranks} ranks\"; tail -20 run_out.txt; exit 1; fi; grep -q \"${_wit}\" run_out.txt || { echo \"[FAIL] harness did not report ${nranks} ranks -- is twosweep an MPI build?\"; exit 1; }; ${_oracle} steady || exit 1")
        if(NOT "${gasfile}" STREQUAL "")
            string(APPEND _cmd "; rm -rf OUTPUT; mkdir -p OUTPUT; ${_run} ${gasfile} 1>run_out_gas.txt 2>run_err_gas.txt; rc=$?; if [ \"$rc\" -ne 0 ]; then echo \"[FAIL] gas-cycle mpiexec exit $rc on ${nranks} ranks\"; tail -20 run_out_gas.txt; exit 1; fi; grep -q \"${_wit}\" run_out_gas.txt || { echo \"[FAIL] gas-cycle did not report ${nranks} ranks\"; exit 1; }; ${_oracle} gas-cycle || exit 1")
        endif()
        add_test(NAME ${name} COMMAND bash -c "${_cmd}"
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/${casedir}")
        set_tests_properties(${name} PROPERTIES
            LABELS "${labels}"
            ENVIRONMENT "OMP_NUM_THREADS=${nthreads};KMP_STACKSIZE=100M"
            TIMEOUT 900)
    endfunction()
    # every repeatability case but burn-box-residue and chimera-shift (their rank side is mpi-consistency-residue's and
    # mpi-consistency-chimera-shift's) at 2 ranks x 2 threads
    # (children, RNG, evaporation, ord2 accumulator shape, two materials, the explicit solver, the wedge, the exit code's
    # reset, the gas-refresh cycle on drag-stokes, drag-stokes-time-end, vie-plait and swirl-wedge)
    igloo_twosweep_case_mpi(mpi-repeat-drag-stokes        mpi/repeat-drag-stokes        2 2 "e2e;mpi;repeatability" "INPUT/solfile.tec")
    igloo_twosweep_case_mpi(mpi-repeat-drag-stokes-time-end mpi/repeat-drag-stokes-time-end 2 2 "e2e;mpi;repeatability" "INPUT/solfile.tec")
    igloo_twosweep_case_mpi(mpi-repeat-drag-stokes-dopri5 mpi/repeat-drag-stokes-dopri5 2 2 "e2e;mpi;repeatability" "")
    igloo_twosweep_case_mpi(mpi-repeat-db-injection       mpi/repeat-db-injection       2 2 "e2e;mpi;repeatability" "")
    igloo_twosweep_case_mpi(mpi-repeat-two-mat            mpi/repeat-two-mat            2 2 "e2e;mpi;repeatability" "")
    igloo_twosweep_case_mpi(mpi-repeat-d2law              mpi/repeat-d2law              2 2 "e2e;mpi;repeatability" "")
    igloo_twosweep_case_mpi(mpi-repeat-khrt               mpi/repeat-khrt               2 2 "e2e;mpi;repeatability" "")
    igloo_twosweep_case_mpi(mpi-repeat-vie-plait          mpi/repeat-vie-plait          2 2 "e2e;mpi;repeatability" "INPUT/solfile.tec")
    igloo_twosweep_case_mpi(mpi-repeat-etab               mpi/repeat-etab               2 2 "e2e;mpi;repeatability" "")
    igloo_twosweep_case_mpi(mpi-repeat-tab                mpi/repeat-tab                2 2 "e2e;mpi;repeatability" "")
    igloo_twosweep_case_mpi(mpi-repeat-tab-dopri5         mpi/repeat-tab-dopri5         2 2 "e2e;mpi;repeatability" "")
    igloo_twosweep_case_mpi(mpi-repeat-solid-box          mpi/repeat-solid-box          2 2 "e2e;mpi;repeatability" "")
    igloo_twosweep_case_mpi(mpi-repeat-evap-breakup       mpi/repeat-evap-breakup       2 2 "e2e;mpi;repeatability" "")
    igloo_twosweep_case_mpi(mpi-repeat-swirl-wedge        mpi/repeat-swirl-wedge        2 2 "e2e;mpi;repeatability" "INPUT/solfile.tec")
    # block mode (an owner map): the cases run blocksweep under mpiexec themselves, 1 thread per rank
    # mpi-handover: packets of every layout bit for bit in source-rank order (3 and 4 ranks, no deck)
    # mpi-block-refuse-chimera, -map: a chimera face across ranks; a map of the wrong length or rank, differing between
    # ranks or given after set-up: refused; mpi-ghost-junction: the ghost ring at gas order 2 where one face meets the
    # blocks of several ranks, the 1-rank ring; mpi-block-pin: the pinning replicated, every rank's pin the 1-rank pin;
    # mpi-partner-gas: the ghost ring at gas order 2 across a 101 and a 201 face, the 1-rank ring
    # time-accurate block mode (tools/ta_rank.py): each deck at 1 and 2 ranks, its 4-block twin at 1 and 4, stepdrive
    # ta-rank-tee-ord2: a face met by two blocks of other ranks, the gas changed at every stage, 1 vs 3 and 2 ranks
    # ta-rank-record-cut: a continued run's records cut by the root at 2 ranks, the one-go files; a refusal on every rank
    foreach(c ta-rank-101 ta-rank-101-ord2 ta-rank-201 ta-rank-201-ord2 ta-rank-two-faces ta-rank-two-faces-ord2
              ta-rank-wall ta-rank-wedge ta-refuse-inside ta-rank-offer ta-rank-offer-ord2 ta-rank-tee-ord2
              ta-rank-record-cut)
        add_test(NAME mpi-${c}
            COMMAND bash -c "ulimit -s unlimited; python3 -B check.py ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${CMAKE_CURRENT_BINARY_DIR}/stepdrive"
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/coupling/${c}")
        set_tests_properties(mpi-${c} PROPERTIES
            LABELS "e2e;mpi;coupling;block"
            ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
            TIMEOUT 900)
    endforeach()
    # time-accurate injection in block mode (coupling/ta-rank-inj): the train, the restart and refusals, the ID limit
    foreach(leg train restart stop face)
        if(leg STREQUAL "train")
            set(t mpi-ta-rank-inj)
        else()
            set(t mpi-ta-rank-inj-${leg})
        endif()
        add_test(NAME ${t}
            COMMAND bash -c "ulimit -s unlimited; python3 -B check.py ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${CMAKE_CURRENT_BINARY_DIR}/stepdrive ${leg}"
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/coupling/ta-rank-inj")
        set_tests_properties(${t} PROPERTIES
            LABELS "e2e;mpi;coupling;block"
            ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
            TIMEOUT 900)
    endforeach()
    # mpi-birth-ids: exchange-birth-ids, and its legs above the limit at 2 ranks (one birth on each): the merged files
    # the 1-rank ones byte for byte, the ID width chosen alike on every rank
    add_test(NAME mpi-birth-ids
        COMMAND bash -c "ulimit -s unlimited; rm -rf OUTPUT; mkdir -p OUTPUT; python3 -B check.py ${CMAKE_CURRENT_BINARY_DIR}/test_exchange ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG}"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/birth-ids")
    set_tests_properties(mpi-birth-ids PROPERTIES
        LABELS "e2e;mpi;coupling;output"
        ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
        TIMEOUT 900)
    add_test(NAME mpi-handover
        COMMAND python3 -B check.py "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "$<TARGET_FILE:blocksweep>"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/block-handover")
    set_tests_properties(mpi-handover PROPERTIES
        LABELS "unit;mpi;infrastructure;block"
        ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
        TIMEOUT 900)
    add_test(NAME mpi-block-refuse-chimera
        COMMAND python3 -B check.py "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "$<TARGET_FILE:blocksweep>"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/block-refuse-chimera")
    set_tests_properties(mpi-block-refuse-chimera PROPERTIES
        LABELS "unit;mpi;refusal;block"
        ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
        TIMEOUT 900)
    add_test(NAME mpi-block-refuse-map
        COMMAND python3 -B check.py "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "$<TARGET_FILE:blocksweep>"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/block-refuse-map")
    set_tests_properties(mpi-block-refuse-map PROPERTIES
        LABELS "unit;mpi;refusal;block"
        ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
        TIMEOUT 900)
    add_test(NAME mpi-ghost-junction
        COMMAND python3 -B check.py "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "$<TARGET_FILE:blocksweep>"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/block-ghost-junction")
    set_tests_properties(mpi-ghost-junction PROPERTIES
        LABELS "e2e;mpi;infrastructure;block"
        ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
        TIMEOUT 900)
    add_test(NAME mpi-block-pin
        COMMAND python3 -B check.py "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "$<TARGET_FILE:blocksweep>"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/block-pin")
    set_tests_properties(mpi-block-pin PROPERTIES
        LABELS "e2e;mpi;injection;block"
        ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
        TIMEOUT 900)
    add_test(NAME mpi-partner-gas
        COMMAND python3 -B check.py "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "$<TARGET_FILE:blocksweep>"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/block-partner-gas")
    set_tests_properties(mpi-partner-gas PROPERTIES
        LABELS "e2e;mpi;infrastructure;block"
        ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
        TIMEOUT 900)
    # steady block mode (tools/steady_rank.py): each deck at 1 and 2 ranks, its 4-block twin at 1 and 4, blocksweep
    # --sweeps with a frozen gas; from sweep K + 1 on every particle file and source field the 1-rank sweep's
    foreach(c steady-rank-101 steady-rank-101-ord2 steady-rank-injmove steady-rank-zigzag steady-rank-zigzag-ord2
              steady-rank-db steady-rank-db-ord2 steady-rank-wrap
              steady-rank-evap steady-rank-evap-ord2 steady-rank-births steady-rank-wedge steady-rank-wrapx
              steady-rank-wrapx-ord2 steady-rank-rest steady-rank-tee
              steady-rank-khrt:b2 steady-rank-khrt:b4 steady-rank-khrt:cap steady-rank-khrt:ramp
              steady-rank-khrt:euler steady-rank-khrt:cut steady-rank-khrt:shed steady-rank-khrt-ord2:b2
              steady-rank-khrt-ord2:b4
              steady-rank-khrt-ord2:bin steady-rank-residue:r1 steady-rank-residue:after
              steady-rank-residue:before steady-rank-residue:inside)
        # <case>:<part> runs one part of the case's check (its own ctest entry, mpi-<case>-<part>)
        set(n ${c})
        set(p "")
        if(c MATCHES ":")
            string(REGEX REPLACE "^(.*):(.*)$" "\\1" c ${n})
            string(REGEX REPLACE "^(.*):(.*)$" "\\2" p ${n})
            set(n ${c}-${p})
            set(p "--part ${p}")
        endif()
        string(REGEX REPLACE "-ord2$" "" d ${c})
        set(o "")
        if(c MATCHES "-ord2$")
            set(o "--ord2")
        endif()
        add_test(NAME mpi-${n}
            COMMAND bash -c "ulimit -s unlimited; python3 -B check.py ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} $<TARGET_FILE:blocksweep> ${o} ${p}"
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/${d}")
        set_tests_properties(mpi-${n} PROPERTIES
            LABELS "e2e;mpi;infrastructure;block"
            ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
            TIMEOUT 1800)
    endforeach()
    # the record word's two bounds: 1023 groups and 1023 rank faces run, 1024 of either stops (mpi/steady-rank-limits;
    # the rank faces from a hand-over count the driver presets)
    foreach(w groups faces)
        add_test(NAME mpi-steady-rank-limits-${w}
            COMMAND bash -c "ulimit -s unlimited; python3 -B check.py ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} $<TARGET_FILE:blocksweep> ${w}"
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/mpi/steady-rank-limits")
        set_tests_properties(mpi-steady-rank-limits-${w} PROPERTIES
            LABELS "e2e;mpi;infrastructure;block"
            ENVIRONMENT "OMP_NUM_THREADS=1;KMP_STACKSIZE=100M"
            TIMEOUT 600)
    endforeach()
endif()

# test_heat_probes: XH1, a positive transcription pin: JAXA1 is source-faithful to Shimada2006 eq.45
# (quoting NASA-SP-8039), Nu = 2.5 Re^0.15 + 0.04 Re with no +2 floor (Nu -> 0 as Re -> 0).
igloo_unit_test(test_heat_probes standard/temperature "unit;standard;heat")
# test_drag_probes: XD1/XD2 Crowe/Hermsen Cd finite, XD3/XD5 Putnam/Wen-Yu plateaus, XD4 Henderson continuous at Ma 1.75
igloo_unit_test(test_drag_probes standard/drag "unit;standard;drag")
# test_injection_ratio: IR1-IR7, the speed ratio a particle released at rest reaches over an injection length delta
# (Lib_Drag::injectionSpeedRatio): Stokes closed form, the laws' creeping limits, monotone in d, delta -> 0, no ratio
igloo_unit_test(test_injection_ratio standard/drag "unit;standard;drag;injection")
