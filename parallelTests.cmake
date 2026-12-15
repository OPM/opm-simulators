opm_set_test_driver(${PROJECT_SOURCE_DIR}/tests/run-parallel-regressionTest.sh "")

# Different tolerances for these tests
set(abs_tol_parallel 0.02)
set(rel_tol_parallel 8e-5)
set(coarse_rel_tol_parallel 1e-2)

add_test_compare_parallel_simulation(
  CASENAME
    equil_1d_compvd_water_gascap
  FILENAME
    EQUIL_1D_COMPVD_WATER_GASCAP
  SIMULATOR
    flow_comp
  # Exercise COMPVD phase flags and water-only output across gas, oil and water
  # zones. Use tight tolerances for serial/MPI agreement while allowing small
  # differences from partitioning.
  ABS_TOL
    1e-6
  REL_TOL
    1e-6
  DIR
    compositional/equilibration
  MPI_PROCS
    2
)

add_test_compare_parallel_simulation(
  CASENAME
    equil_1d_compvd_water_gascap_row_gap
  FILENAME
    EQUIL_1D_COMPVD_WATER_GASCAP_ROW_GAP
  SIMULATOR
    flow_comp
  # The cells in the COMPVD row gap start two-phase. The two-rank run must
  # complete, which runSimulator/comp_equil_two_phase_warning_parallel does not
  # check, and match the serial run within the compositional tolerances.
  ABS_TOL
    1e-3
  REL_TOL
    1e-5
  DIR
    compositional/equilibration
  MPI_PROCS
    2
)

add_test_compare_parallel_simulation(
  CASENAME
    sshift_compositional
  FILENAME
    SIMPLE_COMP_SSHIFT
  SIMULATOR
    flow_comp
  DEV_SIMULATOR
    flow_comp3_2p
  # Check explicit ZMF distribution and wells owned by different ranks.
  # The linear reduction is tight enough for the parallel run to take the
  # same Newton iterations as the sequential one. The smoother works per
  # rank, so CPR pre-smoothing moves the gas-oil ratio by about 2e-5.
  ABS_TOL
    1e-3
  REL_TOL
    1e-4
  DIR
    compositional
  MPI_PROCS
    2
  TEST_ARGS
    --linear-solver-reduction=1e-3
)

# The first aquifer cell and the reservoir are on rank 0 and the second
# aquifer cell on rank 1, so the aquifer itself crosses the rank boundary.
add_test_compare_parallel_simulation(
  CASENAME
    comp_numerical_aquifer
  FILENAME
    COMP_NUMERICAL_AQUIFER
  SIMULATOR
    flow_comp
  ABS_TOL
    1e-3
  REL_TOL
    1e-4
  DIR
    compositional/aquifers
  MPI_PROCS
    2
  TEST_ARGS
    --external-partition=${OPM_TESTS_ROOT}/compositional/aquifers/COMP_NUMERICAL_AQUIFER.partition
)

# The whole aquifer is on rank 1, so its connection to the reservoir
# crosses the rank boundary.
add_test_compare_parallel_simulation(
  CASENAME
    comp_numerical_aquifer_aqucon
  FILENAME
    COMP_NUMERICAL_AQUIFER
  POSTFIX
    aqucon
  SIMULATOR
    flow_comp
  ABS_TOL
    1e-3
  REL_TOL
    1e-4
  DIR
    compositional/aquifers
  MPI_PROCS
    2
  TEST_ARGS
    --external-partition=${OPM_TESTS_ROOT}/compositional/aquifers/COMP_NUMERICAL_AQUIFER_AQUCON.partition
)

add_test_compare_parallel_simulation(
  CASENAME
    oil_into_water_zone_compositional
  FILENAME
    OIL_INTO_WATER_ZONE
  SIMULATOR
    flow_comp
  # Hydrocarbon flowing into cells that hold water alone, with the column cut into
  # four parts so that the linear solve is inexact. With the TUNING minimum time step,
  # a stalled Newton iteration aborts the run. The linear reduction is tight enough
  # for the parallel run to take the same Newton iterations as the sequential one.
  ABS_TOL
    1e-3
  REL_TOL
    1e-4
  DIR
    compositional
  MPI_PROCS
    4
  TEST_ARGS
    --enable-tuning=true
    --linear-solver-reduction=1e-3
)

add_test_compare_parallel_simulation(
  CASENAME
    thpres_default_compositional
  FILENAME
    THPRES_DEFAULT
  SIMULATOR
    flow_comp
  # The two equilibration regions end up on different ranks, so the defaulted
  # threshold pressure is reduced over the ranks and applied at a face between
  # them. Nothing crosses the boundary, so the runs agree exactly.
  ABS_TOL
    1e-6
  REL_TOL
    1e-6
  DIR
    compositional/thpres
  MPI_PROCS
    2
)

if(MPIEXEC_MAX_NUMPROCS GREATER_EQUAL 2)
  if(USE_DEV_SIMULATOR_IN_TESTS)
    set(_split_well_simulator flow_comp3_2p)
  else()
    set(_split_well_simulator flow_comp)
  endif()

  add_test(
    NAME
      runSimulator/flow_comp_split_well_rejected
    COMMAND
      ${PROJECT_SOURCE_DIR}/tests/run-parallel-compositional-split-well.sh
      ${MPIEXEC_EXECUTABLE}
      ${MPIEXEC_NUMPROC_FLAG}
      $<TARGET_FILE:${_split_well_simulator}>
      ${OPM_TESTS_ROOT}/compositional/SIMPLE_COMP_SSHIFT.DATA
      ${BASE_RESULT_PATH}/parallel/flow_comp+split_well_rejected
  )
  set_tests_properties(
    runSimulator/flow_comp_split_well_rejected
    PROPERTIES
      PROCESSORS 2
      TIMEOUT 30
  )
  unset(_split_well_simulator)
endif()

add_test_compare_parallel_simulation(
  CASENAME
    spe1
  FILENAME
    SPE1CASE2
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${rel_tol_parallel}
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-8
)

add_test_compare_parallel_simulation(
  CASENAME
    spe1_gaswater
  FILENAME
    SPE1CASE2_GASWATER
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_gaswater
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${rel_tol_parallel}
  DIR
    spe1
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-8
)

add_test_compare_parallel_simulation(
  CASENAME
    spe9
  FILENAME
    SPE9_CP_SHORT
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${rel_tol_parallel}
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-8
)

# WECON 'CON' on a well whose lumped completion is split across two ranks.
add_test_compare_parallel_simulation(
  CASENAME
    wecon_con_complump_distributed
  FILENAME
    WECON_CON_COMPLUMP_DISTRIBUTED
  DIR
    wecon_wtest
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${rel_tol_parallel}
  MPI_PROCS
    2
  TEST_ARGS
    --allow-distributed-wells=true
    --partition-method=simple
)

# A test for distributed standard wells. We load distribute only along the z-axis
add_test_compare_parallel_simulation(
  CASENAME
    spe9_dist_z
  FILENAME
    SPE9_CP_SHORT
  DIR
    spe9
  SIMULATOR
    flow_distribute_z
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${rel_tol_parallel}
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-8
)

# A test for distributed standard wells with 8 processes. We load distribute only along the z-axis
add_test_compare_parallel_simulation(
  CASENAME
    spe9_dist_z_8
  FILENAME
    SPE9_CP_SHORT
  POSTFIX
    8
  DIR
    spe9
  SIMULATOR
    flow_distribute_z
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${rel_tol_parallel}
  MPI_PROCS
    8
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-8
)

# Check WPWE events from a +CON workover on a standard well split across ranks.
add_test_compare_parallel_simulation(
  CASENAME
    spe9_wpwe_cecon
  FILENAME
    SPE9_WPWE_CECON
  DIR
    wpwe
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    1e-3
  MPI_PROCS
    4
  TEST_ARGS
    --allow-distributed-wells=true
    --partition-method=simple
)

# A test for distributed multisegment wells.
# We load distribute only along the z-axis
# This file contains one Multisegment well
# without branches that is distributed across several processes.
# The absolute tolerance is pretty high here,
# we are only interested in the relative tolerance.
add_test_compare_parallel_simulation(
  CASENAME
    msw-simple
  FILENAME
    MSW-SIMPLE
  DIR
    msw
  SIMULATOR
    flow_distribute_z
  ABS_TOL
    1e4
  REL_TOL
    1e-5
  MPI_PROCS
    4
  # Require two Newton iterations to reduce the risk of serial and parallel
  # runs using different iteration counts, which changes the next time step
  # size stored in OPMEXTRA.
  TEST_ARGS
    --solver-max-time-step-in-days=15
    --allow-distributed-wells=true
    --newton-min-iterations=2
)

# A test for distributed multisegment wells.
# We load distribute only along the z-axis,
# this file contains one Multisegment well without
# branches where 9 perforations belong to the same segment
# The absolute tolerance is pretty high here,
# we are only interested in the relative tolerance.
add_test_compare_parallel_simulation(
  CASENAME
    msw-simple-9-perfs-1-seg
  FILENAME
    MSW-SIMPLE-9-PERFS-1-SEG
  DIR
    msw
  SIMULATOR
    flow_distribute_z
  ABS_TOL
    1e4
  REL_TOL
    1e-5
  MPI_PROCS
    4
  TEST_ARGS
    --solver-max-time-step-in-days=10
    --allow-distributed-wells=true
)

# A test for distributed multisegment wells with one shut perforation
# at the process border. We load distribute only along the z-axis.
# This file contains one Multisegment well without branches that
# is distributed across several processes.
# The absolute tolerance is pretty high here,
# we are only interested in the relative tolerance.
add_test_compare_parallel_simulation(
  CASENAME
    msw-simple-1-shut-perforation-border
  FILENAME
    MSW-SIMPLE-1-SHUT-PERFORATION-BORDER
  DIR
    msw
  SIMULATOR
    flow_distribute_z
  ABS_TOL
    1e4
  REL_TOL
    1e-5
  MPI_PROCS
    4
  TEST_ARGS
    --solver-max-time-step-in-days=15
    --allow-distributed-wells=true
)

# A test for distributed multisegment wells with only one open perforation
# . We load distribute only along the z-axis
# This file contains one Multisegment well without branches that is
# distributed across several processes.
# The absolute tolerance is pretty high here,
# we are only interested in the relative tolerance.
add_test_compare_parallel_simulation(
  CASENAME
    msw-simple-shut-perforations
  FILENAME
    MSW-SIMPLE-SHUT-PERFORATIONS
  DIR
    msw
  SIMULATOR
    flow_distribute_z
  ABS_TOL
    1e4
  REL_TOL
    1e-5
  MPI_PROCS
    4
  TEST_ARGS
    --solver-max-time-step-in-days=15
    --allow-distributed-wells=true
)

# A test for distributed multisegment wells with only shut perforations on rank 0,
# where the well is distributed across ranks 0 and 1.
# We load distribute only along the z-axis.
# This file contains one Multisegment well without branches that
# is distributed across several processes.
# The absolute tolerance is pretty high here,
# we are only interested in the relative tolerance.
add_test_compare_parallel_simulation(
  CASENAME
    msw-simple-5-shut-perforations
  FILENAME
    MSW-SIMPLE-5-SHUT-PERFORATIONS
  DIR
    msw
  SIMULATOR
    flow_distribute_z
  ABS_TOL
    1e4
  REL_TOL
    1e-5
  MPI_PROCS
    4
  TEST_ARGS
    --solver-max-time-step-in-days=10
    --allow-distributed-wells=true
)

# A test for distributed multisegment wells with only shut perforations on rank 1,
# where the well is distributed across ranks 0 and 1.
# We load distribute only along the z-axis.
# This file contains one Multisegment well without branches
# that is distributed across several processes.
# The absolute tolerance is pretty high here,
# we are only interested in the relative tolerance.
add_test_compare_parallel_simulation(
  CASENAME
    msw-simple-7-shut-perforations
  FILENAME
    MSW-SIMPLE-7-SHUT-PERFORATIONS
  DIR
    msw
  SIMULATOR
    flow_distribute_z
  ABS_TOL
    1e4
  REL_TOL
    1e-5
  MPI_PROCS
    4
  TEST_ARGS
    --solver-max-time-step-in-days=15
    --allow-distributed-wells=true
)

# This file contains one Multisegment well with branches that
# is distributed across several processes.
# The absolute tolerance is pretty high here,
# we are only interested in the relative tolerance.
add_test_compare_parallel_simulation(
  CASENAME
    msw-3d
  FILENAME
    MSW-3D
  DIR
    msw
  SIMULATOR
    flow_distribute_z
  ABS_TOL
    1e4
  REL_TOL
    1e-4
  MPI_PROCS
    4
  TEST_ARGS
    --allow-distributed-wells=true
)

# this file contains two Multisegment wells with branches that
# are distributed across several processes.
# The absolute tolerance is pretty high here,
# we are only interested in the relative tolerance.
add_test_compare_parallel_simulation(
  CASENAME
    msw-3d-two-producers
  FILENAME
    MSW-3D-TWO-PRODUCERS
  DIR
    msw
  SIMULATOR
    flow_distribute_z
  ABS_TOL
    1e4
  REL_TOL
    1e-4
  MPI_PROCS
    4
  TEST_ARGS
    --allow-distributed-wells=true
)

# The absolute tolerance is pretty high here,
# we are only interested in the relative tolerance.
add_test_compare_parallel_simulation(
  CASENAME
    msw-model-1-short
  FILENAME
    MSW_MODEL_1_SHORT
  DIR
    model1
  SIMULATOR
    flow_distribute_z
  ABS_TOL
    1e4
  REL_TOL
    1e-4
  MPI_PROCS
    4
  TEST_ARGS
    --allow-distributed-wells=true
)

# Gas lift optimization of distributed wells. The external partition puts
# each layer and each half of the model in the I direction on its own
# process, so every well is split over two processes, and stage 1 and
# stage 2 of the optimization (group limits) both handle distributed wells.
# The tight solver tolerances keep the oil in place of nearly water-filled
# cells close in the serial and parallel runs.
add_test_compare_parallel_simulation(
  CASENAME
    gaslift-03-distributed-wells
  FILENAME
    GASLIFT-03
  POSTFIX
    distributed_wells
  DIR
    gaslift
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${coarse_rel_tol_parallel}
  MPI_PROCS
    4
  TEST_ARGS
    --allow-distributed-wells=true
    --external-partition=${OPM_TESTS_ROOT}/gaslift/GASLIFT-03_SPLIT_WELLS.partition
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-8
)

# Distributed wells whose perforations on one process are all closed at run time
# (CECON workovers), while the well still flows on the other process. The external
# partition puts the three top layers on process 0 and the rest on process 1. The
# coarse well unknown of CPRW on process 1 is then decoupled, and must not get a
# zero row. Run for standard wells and, converted, for multisegment wells. The
# report steps are not chopped, so that the economic limits are checked at the same
# times in the serial and the parallel run.
foreach(well_type standard multisegment)
  if(well_type STREQUAL "multisegment")
    set(msw_arg --convert-to-multisegment-well=per-connection)
  else()
    set(msw_arg)
  endif()
  add_test_compare_parallel_simulation(
    CASENAME
      cecon-02-closed-distributed-${well_type}-wells
    FILENAME
      CECON-02
    POSTFIX
      closed_distributed_${well_type}_wells
    DIR
      cecon
    SIMULATOR
      flow
    DEV_SIMULATOR
      flow_blackoil
    ABS_TOL
      ${abs_tol_parallel}
    REL_TOL
      ${coarse_rel_tol_parallel}
    MPI_PROCS
      2
    TEST_ARGS
      --allow-distributed-wells=true
      --external-partition=${OPM_TESTS_ROOT}/cecon/CECON-02_SPLIT_LAYERS.partition
      --enable-adaptive-time-stepping=false
      --linear-solver-reduction=1e-7
      --tolerance-cnv=5e-6
      --tolerance-mb=1e-8
      ${msw_arg}
  )
endforeach()

add_test_compare_parallel_simulation(
  CASENAME
    spe9group
  FILENAME
    SPE9_CP_GROUP
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${coarse_rel_tol_parallel}
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-8
)

add_test_compare_parallel_simulation(
  CASENAME
    spe3_partition_method_zoltan
  FILENAME
    SPE3CASE1
  POSTFIX
    partition_method_zoltan
  DIR
    spe3
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${coarse_rel_tol_parallel}
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-8
    --tolerance-wells=1e-7
    --partition-method=zoltan
)

add_test_compare_parallel_simulation(
  CASENAME
    spe3_partition_method_zoltanwell
  FILENAME
    SPE3CASE1
  POSTFIX
    partition_method_zoltanwell
  DIR
    spe3
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${coarse_rel_tol_parallel}
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-8
    --tolerance-wells=1e-7
)

add_test_compare_parallel_simulation(
  CASENAME
    spe1_solvent
  FILENAME
    SPE1CASE2_SOLVENT
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_solvent
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${coarse_rel_tol_parallel}
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-8
)

add_test_compare_parallel_simulation(
  CASENAME
    polymer_simple2D
  FILENAME
    2D_THREEPHASE_POLY_HETER
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_polymer
  ABS_TOL
    ${abs_tol}
  REL_TOL
    ${coarse_rel_tol}
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-8
)

add_test_compare_parallel_simulation(
  CASENAME
    spe1_foam
  FILENAME
    SPE1FOAM
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_foam
  ABS_TOL
    ${abs_tol}
  REL_TOL
    ${coarse_rel_tol_parallel}
)

add_test_compare_parallel_simulation(
  CASENAME
    spe1_thermal
  FILENAME
    SPE1CASE2_THERMAL
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_energy
  ABS_TOL
    ${abs_tol}
  REL_TOL
    ${coarse_rel_tol_parallel}
  DIR
    spe1
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-8
)

add_test_compare_parallel_simulation(
  CASENAME
    spe1_temp
  FILENAME
    SPE1CASE2_TEMP
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil_temp
  ABS_TOL
    ${abs_tol}
  REL_TOL
    ${coarse_rel_tol_parallel}
  DIR
    spe1
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-8
)

add_test_compare_parallel_simulation(
  CASENAME
    spe1_thermal_onephase
  FILENAME
    SPE1CASE2_THERMAL_ONEPHASE
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_onephase_energy
  ABS_TOL
    ${abs_tol}
  REL_TOL
    ${rel_tol}
  DIR
    spe1
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-8
)

add_test_compare_parallel_simulation(
  CASENAME
    spe1_water
  FILENAME
    SPE1CASE1_WATER
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_onephase
  ABS_TOL
    ${abs_tol}
  REL_TOL
    ${rel_tol}
  DIR
    spe1
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-8
    --tolerance-wells=1e-7
)

add_test_compare_parallel_simulation(
  CASENAME
    spe1_brine
  FILENAME
    SPE1CASE1_BRINE
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_brine
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${coarse_rel_tol_parallel}
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-6
)

add_test_compare_parallel_simulation(
  CASENAME
    fetkovich_2d
  FILENAME
    2D_FETKOVICHAQUIFER
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_oilwater
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${rel_tol_parallel}
  DIR
    aquifer-fetkovich
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-6
)

add_test_compare_parallel_simulation(
  CASENAME
    ctaquifer_2d_oilwater
  FILENAME
    2D_OW_CTAQUIFER
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_oilwater
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${rel_tol_parallel}
  DIR
    aquifer-oilwater
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-6
)

add_test_compare_parallel_simulation(
  CASENAME
    3d_tran_operator
  FILENAME
    3D_TRAN_OPERATOR
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    0.0003
  DIR
    parallel_fieldprops
  TEST_ARGS
    --enable-tuning=true
    --relaxed-max-pv-fraction=0
)

add_test_compare_parallel_simulation(
  CASENAME
    numerical_aquifer_3d_2aqu
  FILENAME
    3D_2AQU_NUM
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    0.17
  REL_TOL
    ${coarse_rel_tol_parallel}
  DIR
    aquifer-num
  TEST_ARGS
    --tolerance-cnv=0.000003
    --time-step-control=pid
    --linear-solver=cpr_trueimpes
    --relaxed-max-pv-fraction=0.0
)

add_test_compare_parallel_simulation(
  CASENAME
    aquflux_01
  FILENAME
    AQUFLUX-01
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol}
  REL_TOL
    0.06
  DIR
    aquifers
  TEST_ARGS
    --enable-tuning=true
    --relaxed-max-pv-fraction=0
)

add_test_compare_parallel_simulation(
  CASENAME
    aquflux_02
  FILENAME
    AQUFLUX-02
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_oilwater
  ABS_TOL
    ${abs_tol}
  REL_TOL
    ${coarse_rel_tol_parallel}
  DIR
    aquifers
  TEST_ARGS
    --enable-tuning=true
)

add_test_compare_parallel_simulation(
  CASENAME
    network_balance_01
  FILENAME
    NETWORK-01
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol}
  REL_TOL
    ${coarse_rel_tol_parallel}
  DIR
    network
  TEST_ARGS
    --enable-tuning=true
)

add_test_compare_parallel_simulation(
  CASENAME
    numerical_aquifer_3d_1aqu
  FILENAME
    3D_1AQU_3CELLS
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    0.05
  DIR
    aquifer-num
  TEST_ARGS
    --enable-tuning=true
    --tolerance-cnv=0.00003
    --time-step-control=pid
    --linear-solver=cpr_trueimpes
    --relaxed-max-pv-fraction=0.0
)

# The first aquifer cell is on rank 0 and the other two on rank 1.
add_test_compare_parallel_simulation(
  CASENAME
    numerical_aquifer_3d_1aqu_split
  FILENAME
    3D_1AQU_3CELLS
  POSTFIX
    split
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    0.05
  DIR
    aquifer-num
  MPI_PROCS
    2
  TEST_ARGS
    --enable-tuning=true
    --tolerance-cnv=0.00003
    --time-step-control=pid
    --linear-solver=cpr_trueimpes
    --relaxed-max-pv-fraction=0.0
    --external-partition=${OPM_TESTS_ROOT}/aquifer-num/3D_1AQU_3CELLS_SPLIT.partition
)

add_test_compare_parallel_simulation(
  CASENAME
    6_uda_model5_stdw
  FILENAME
    6_UDA_MODEL5_STDW
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${rel_tol_parallel}
  DIR
    model5
  TEST_ARGS
    --enable-tuning=true
)

add_test_compare_parallel_simulation(
  CASENAME
    GSATPROD6
  FILENAME
    GSATPROD6
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${rel_tol_parallel}
  DIR
    satellite
  TEST_ARGS
    --enable-tuning=true
    --linear-solver-reduction=1e-7
)

foreach(templ_case RANGE 1 6)
  add_test_compare_parallel_simulation(
    CASENAME
      actionx_well_templ_0${templ_case}
    FILENAME
      ACTIONX_WELL_TEMPL-0${templ_case}
    SIMULATOR
      flow
    DEV_SIMULATOR
      flow_blackoil
    ABS_TOL
      ${abs_tol_parallel}
    REL_TOL
      ${rel_tol_parallel}
    DIR
      actionx
    # Tighter mass balance tolerance so that serial and parallel runs do not
    # end up on different sides of the convergence criterion.
    TEST_ARGS
      --tolerance-mb=1e-8
  )
endforeach()

add_test_compare_parallel_simulation(
  CASENAME
    WCYCLE-0
  FILENAME
    WCYCLE-0
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${rel_tol_parallel}
  DIR
    wcycle
  TEST_ARGS
    --enable-tuning=true
)

add_test_compare_parallel_simulation(
  CASENAME
    actionx_m1
  FILENAME
    ACTIONX_M1
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${coarse_rel_tol_parallel}
  DIR
    udq_actionx
  TEST_ARGS
    --solver-max-time-step-in-days=0.2
    --linear-solver-reduction=1e-7
    --tolerance-cnv=5e-6
    --tolerance-mb=1e-6
)

add_test_compare_parallel_simulation(
  CASENAME
    reg_smry_in_fld_udq
  FILENAME
    UDQ_REG-01
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${coarse_rel_tol_parallel}
  DIR
    udq_actionx
  TEST_ARGS
    --enable-tuning=true
    --time-step-control=pid
)

add_test_compare_parallel_simulation(
  CASENAME
    winjmult_msw
  FILENAME
    WINJMULT_MSW
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${rel_tol_parallel}
  DIR
    winjmult
  TEST_ARGS
    --enable-tuning=true
    --linear-solver-reduction=1e-7
)

add_test_compare_parallel_simulation(
  CASENAME
    winjdam_msw
  FILENAME
    WINJDAM_MSW
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${rel_tol_parallel}
  DIR
    winjdam
  TEST_ARGS
    --enable-tuning=true
    --linear-solver-reduction=1e-7
)

add_test_compare_parallel_simulation(
  CASENAME
    winjdam_gas_msw
  FILENAME
    WINJDAM_GAS_MSW
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${rel_tol_parallel}
  DIR
    winjdam
  TEST_ARGS
    --enable-tuning=true
    --linear-solver-reduction=1e-7
)

add_test_compare_parallel_simulation(
  CASENAME
    3_a_mpi_multflt_mod2
  FILENAME
    3_A_MPI_MULTFLT_SCHED_MODEL2
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    1.0e-3
  DIR
    model2
  TEST_ARGS
    --linear-solver-reduction=1e-7
    --tolerance-cnv=1.0e-3
    --tolerance-cnv-relaxed=1.0e-3
    --tolerance-mb=1e-8
    --tolerance-mb-relaxed=1.0e-8
    --newton-max-iterations=30
)

add_test_compare_parallel_simulation(
  CASENAME
    rxft
  FILENAME
    TEST_RXFT
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    1.0e-3
  DIR
    rxft_smry
  TEST_ARGS
    --enable-tuning=true
    --linear-solver-reduction=1e-7
)

add_test_compare_parallel_simulation(
  CASENAME
    gconinje_resv_gas_01
  FILENAME
    GCONINJE_RESV_GAS-01
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol_parallel}
  REL_TOL
    ${rel_tol_parallel}
  DIR
    resv_ctrl
  TEST_ARGS
    --enable-tuning=true
    --linear-solver-reduction=1e-7
)

# Parallel LGR INIT/EGRID regression: reuses the existing SPE1CASE1_CARFIN deck (opm-tests/lgr,
# already registered for spe1case1_carfin/spe1case1_carfin_parallel in compareECLFiles.cmake) and
# the existing run-parallel-regressionTest.sh driver (COMPARE_MODE init: dry-run, compares
# EGRID+INIT instead of SMRY+UNRST). Guards the parallel LGR INIT transmissibility output
# (gatherLgrOutputTrans + the EclGenericWriter gathered-record lookups) -- pre-fix, the
# parallel run deadlocks here.
add_test_compare_parallel_simulation(
  CASENAME
    spe1case1_carfin
  FILENAME
    SPE1CASE1_CARFIN
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  DIR
    lgr
  ABS_TOL
    1e-3
  REL_TOL
    1e-5
  COMPARE_MODE
    init
  TEST_ARGS
    --parsing-strictness=low
)

opm_set_test_driver(${PROJECT_SOURCE_DIR}/tests/run-comparison.sh "")

add_test_compareSeparateECLFiles(
  CASENAME
    actionx_compdat_1_proc
  DIR1
    actionx
  FILENAME1
    COMPDAT_SHORT
  DIR2
    actionx
  FILENAME2
    ACTIONX_COMPDAT_SHORT
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol}
  REL_TOL
    ${rel_tol}
  IGNORE_EXTRA_KW
    BOTH
  MPI_PROCS
    1
)

add_test_compareSeparateECLFiles(
  CASENAME
    actionx_compdat_2_procs
  DIR1
    actionx
  FILENAME1
    COMPDAT_SHORT
  DIR2
    actionx
  FILENAME2
    ACTIONX_COMPDAT_SHORT
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol}
  REL_TOL
    ${rel_tol}
  IGNORE_EXTRA_KW
    BOTH
  MPI_PROCS
    2
)

add_test_compareSeparateECLFiles(
  CASENAME
    actionx_compdat_nldd_1_proc
  DIR1
    actionx
  FILENAME1
    COMPDAT_SHORT
  DIR2
    actionx
  FILENAME2
    ACTIONX_COMPDAT_SHORT
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol}
  REL_TOL
    ${rel_tol}
  IGNORE_EXTRA_KW
    BOTH
  MPI_PROCS
    1
  TEST_ARGS
    --nonlinear-solver=nldd
    --matrix-add-well-contributions=true
    --linear-solver=ilu0
)

add_test_compareSeparateECLFiles(
  CASENAME
    actionx_compdat_nldd_2_procs
  DIR1
    actionx
  FILENAME1
    COMPDAT_SHORT
  DIR2
    actionx
  FILENAME2
    ACTIONX_COMPDAT_SHORT
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol}
  REL_TOL
    ${rel_tol}
  IGNORE_EXTRA_KW
    BOTH
  MPI_PROCS
    2
  TEST_ARGS
    --nonlinear-solver=nldd
    --matrix-add-well-contributions=true
    --linear-solver=ilu0
)

# Dual-continuum runs: a matrix cell and its fracture twin are on the same process.
# The tolerances of the nonlinear and linear solvers are tight, so that the runs agree
# whatever the partitioning, and the tolerances of the comparison are tight as well.
opm_set_test_driver(${PROJECT_SOURCE_DIR}/tests/run-parallel-regressionTest.sh "")
set(dualporo_parallel_args
  --tolerance-cnv=1e-9
  --tolerance-cnv-relaxed=1e-9
  --tolerance-mb=1e-12
  --linear-solver-reduction=1e-12)
foreach(model DP DK)
  add_test_compare_parallel_simulation(
    CASENAME
      dualporo_basic_${model}
    FILENAME
      ${model}_BASIC
    DIR
      dualporo
    SIMULATOR
      flow
    DEV_SIMULATOR
      flow_oilwater
    ABS_TOL
      1e-4
    REL_TOL
      1e-6
    MPI_PROCS
      2
    TEST_ARGS
      ${dualporo_parallel_args}
      --solver-max-time-step-in-days=10
  )
endforeach()

# Inactive cells, MINPV and PINCH on a corner-point grid, with and without the coupling.
foreach(case M1_DP M1_DKM_ALL M1_DP_SIG M1_DK_ALL_SIG)
  add_test_compare_parallel_simulation(
    CASENAME
      dualporo_model1_${case}
    FILENAME
      ${case}
    DIR
      dualporo
    SIMULATOR
      flow
    DEV_SIMULATOR
      flow_blackoil
    ABS_TOL
      1e-4
    REL_TOL
      1e-6
    MPI_PROCS
      4
    TEST_ARGS
      ${dualporo_parallel_args}
      --solver-max-time-step-in-days=1
  )
endforeach()
