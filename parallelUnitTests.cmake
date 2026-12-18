opm_set_test_driver(${CMAKE_CURRENT_SOURCE_DIR}/tests/run-parallel-unitTest.sh "")

if(NOT TARGET Boost::unit_test_framework)
  return()
endif()

opm_add_test(test_ParallelFieldProps_np2
  EXE_TARGET
    test_ParallelFieldProps
  DRIVER_ARGS
    -n 2
  PROCESSORS
    2
)

opm_add_test(test_compequil_invalid_eqlnum_np2
  EXE_TARGET
    test_compequil
  DRIVER_ARGS
    -n 2
  TEST_ARGS
    --run_test=InvalidEqlnumFailsOnAllRanks,MismatchedEqlnumSizeFailsOnAllRanks
  PROCESSORS
    2
)

opm_add_test(test_compequil_solvd_np2
  EXE_TARGET
    test_compequil_solvd
  DRIVER_ARGS
    -n 2
  PROCESSORS
    2
)

opm_add_test(test_gatherconvergencereport
  DEPENDS
    opmsimulators
  LIBRARIES
    opmsimulators
    Boost::unit_test_framework
  SOURCES
    tests/test_gatherconvergencereport.cpp
  DRIVER_ARGS
    -n 4
  PROCESSORS
    4
)

opm_add_test(test_gatherdeferredlogger
  DEPENDS
    opmsimulators
  LIBRARIES
    opmsimulators
    Boost::unit_test_framework
  SOURCES
    tests/test_gatherdeferredlogger.cpp
  DRIVER_ARGS
    -n 4
  PROCESSORS
    4
)

opm_add_test(test_wellsolverecovery
  DEPENDS
    opmsimulators
  LIBRARIES
    opmsimulators
    Boost::unit_test_framework
  SOURCES
    tests/test_wellsolverecovery.cpp
  DRIVER_ARGS
    -n 2
  PROCESSORS
    2
)

opm_add_test(test_parallelwellinfo_mpi
  EXE_TARGET
    test_parallelwellinfo
  DRIVER_ARGS
    -n 4
  PROCESSORS
    4
)

opm_add_test(test_blackoil_amg_np2
  EXE_TARGET
    test_blackoil_amg
  DRIVER_ARGS
    -n 2
  TEST_ARGS
    --run_test=IsolatedRowsHaveConsistentInitialSolution,UmfpackRequiresSequentialSolve
  PROCESSORS
    2
)

opm_add_test(test_blackoil_amg_transposed_cpr_np2
  EXE_TARGET
    test_blackoil_amg
  DRIVER_ARGS
    -n 2
  TEST_ARGS
    --run_test=TransposedCprKeepsCopiesConsistent
  PROCESSORS
    2
)

foreach(NPROC 2 4)
  opm_add_test(test_lgr_zero_cells_np${NPROC}
    EXE_TARGET
      test_lgr_zero_cells
    DRIVER_ARGS
      -n ${NPROC}
    PROCESSORS
      ${NPROC}
  )
endforeach()

foreach(NPROC 2 4)
  opm_add_test(test_lgr_sealed_fault_ranks_np${NPROC}
    EXE_TARGET
      test_lgr_sealed_fault_ranks
    DRIVER_ARGS
      -n ${NPROC}
    PROCESSORS
      ${NPROC}
  )
endforeach()

foreach(NPROC 2 4)
  opm_add_test(test_lgr_well_ranks_np${NPROC}
    EXE_TARGET
      test_lgr_well_ranks
    DRIVER_ARGS
      -n ${NPROC}
    PROCESSORS
      ${NPROC}
  )
endforeach()

foreach(NPROC 2 3 4)
  opm_add_test(test_blackoil_amg_redblack_np${NPROC}
    EXE_TARGET
      test_blackoil_amg
    DRIVER_ARGS
      -n ${NPROC}
    TEST_ARGS
      --run_test=RedBlackIlu0MatchesIlu0OfReorderedMatrix
    PROCESSORS
      ${NPROC}
  )
endforeach()

foreach(NPROC 2 3 4)
  opm_add_test(test_parallel_wbp_sourcevalues_np${NPROC}
    EXE_TARGET
      test_parallel_wbp_sourcevalues
    DRIVER_ARGS
      -n ${NPROC}
    PROCESSORS
      ${NPROC}
  )
endforeach()

opm_add_executable(
  TARGET
    test_parallel_wbp_calculation
  SOURCES
    tests/test_parallel_wbp_calculation.cpp
  LIBRARIES
    opmcommon
    opmsimulators
    Boost::unit_test_framework
)

opm_add_test(test_parallel_wbp_calculation_create
  EXE_TARGET
    test_parallel_wbp_calculation
  DRIVER_ARGS
    -n 2
  TEST_ARGS
    --run_test=Create
  PROCESSORS
    2
)

opm_add_test(test_parallel_wbp_calculation_well_openconns
  EXE_TARGET
    test_parallel_wbp_calculation
  DRIVER_ARGS
    -n 2
  TEST_ARGS
    --run_test=TopOfFormation_Well_OpenConns
  PROCESSORS
    2
)

opm_add_executable(
  TARGET
    test_parallel_regionsetvariabledescriptor
  SOURCES
    tests/test_parallel_regionsetvariabledescriptor.cpp
  LIBRARIES
    opmcommon
    opmsimulators
    Boost::unit_test_framework
)

foreach(NPROC 2 3 4)
  opm_add_test(test_parallel_regionsetvariabledescriptor_np${NPROC}
    EXE_TARGET
      test_parallel_regionsetvariabledescriptor
    DRIVER_ARGS
      -n ${NPROC}
    PROCESSORS
      ${NPROC}
  )
endforeach()

opm_add_executable(
  TARGET
    test_parallel_regionvariablevalues
  SOURCES
    tests/test_parallel_regionvariablevalues.cpp
  LIBRARIES
    opmcommon
    opmsimulators
    Boost::unit_test_framework
)

foreach(NPROC 2 3 4)
  opm_add_test(test_parallel_regionvariablevalues_np${NPROC}
    EXE_TARGET
      test_parallel_regionvariablevalues
    DRIVER_ARGS
      -n ${NPROC}
    PROCESSORS
      ${NPROC}
  )
endforeach()

foreach(NPROC 2 3 4)
  opm_add_test(test_rftcontainer_np${NPROC}
    EXE_TARGET
      test_rftcontainer
    DRIVER_ARGS
      -n ${NPROC}
    PROCESSORS
      ${NPROC}
  )
endforeach()

opm_add_test(test_preposttimings_np3
  EXE_TARGET
    test_preposttimings
  DRIVER_ARGS
    -n 3
  PROCESSORS
    3
)

foreach(NPROC 2 3 4)
  opm_add_test(test_parallel_region_phase_pvaverage_np${NPROC}
    EXE_TARGET
      test_region_phase_pvaverage
    DRIVER_ARGS
      -n ${NPROC}
    TEST_ARGS
      --run_test=Parallel/*
    PROCESSORS
      ${NPROC}
  )
endforeach()

foreach(NPROC 2 3 4)
  opm_add_test(test_parallel_numaquifer_equilibration_check_np${NPROC}
    EXE_TARGET
      test_NumericalAquiferEquilibrationCheck
    DRIVER_ARGS
      -n ${NPROC}
    PROCESSORS
      ${NPROC}
  )
  opm_add_test(test_parallel_numaquifer_aqucon_rates_np${NPROC}
    EXE_TARGET
      test_numaquifer_equilibration
    DRIVER_ARGS
      -n ${NPROC}
    TEST_ARGS
      --run_test=NumericalAquiferReportsOnlyAquconRates
    WORKING_DIRECTORY
      ${PROJECT_BINARY_DIR}/tests
    PROCESSORS
      ${NPROC}
  )
endforeach()

foreach(NPROC 2 3 4)
  opm_add_test(test_parallel_satfunc_consistency_checks_np${NPROC}
    EXE_TARGET
      test_SatfuncConsistencyChecks_parallel
    DRIVER_ARGS
      -n ${NPROC}
    PROCESSORS
      ${NPROC}
  )
endforeach()

foreach(NPROC 2 4)
  opm_add_test(test_lgr_flat_leaf_trans_np${NPROC}
    EXE_TARGET
      test_lgr_flat_leaf_trans
    DRIVER_ARGS
      -n ${NPROC}
    PROCESSORS
      ${NPROC}
  )
endforeach()

opm_add_test(test_lgr_restart_section_np2
  EXE_TARGET
    test_lgr_restart_section
  DRIVER_ARGS
    -n 2
  PROCESSORS
    2
)
# A process that is not told of the error waits for the solution: fail, not hang.
set_tests_properties(lgr_restart_section_np2 PROPERTIES TIMEOUT 300)

opm_add_test(test_broadcast
  DEPENDS
    opmsimulators
  LIBRARIES
    opmsimulators
    Boost::unit_test_framework
  SOURCES
    tests/test_broadcast.cpp
  DRIVER_ARGS
    -n 4
  PROCESSORS
    4
)

opm_add_test(test_HDF5File_Parallel
  DEPENDS
    opmsimulators
  LIBRARIES
    opmsimulators
    Boost::unit_test_framework
  SOURCES
    tests/test_HDF5File_Parallel.cpp
  CONDITION
    HDF5_FOUND
  DRIVER_ARGS
    -n 4
  PROCESSORS
    4
)

opm_add_test(test_HDF5Serializer_Parallel
  DEPENDS
    opmsimulators
  LIBRARIES
    opmcommon
    opmsimulators
    Boost::unit_test_framework
  SOURCES
    tests/test_HDF5Serializer_Parallel.cpp
  CONDITION
    HDF5_FOUND
  DRIVER_ARGS
    -n 4
  PROCESSORS
    4
)

opm_add_test(test_rstconv_parallel
  EXE_TARGET
    test_rstconv
  DRIVER_ARGS
    -n 4
  PROCESSORS
    4
)
