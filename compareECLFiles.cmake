# This script manages the addition of tests.
# The tests are orchestrated by a shell script,
# configured using opm_set_test_driver()
# and then the appropriate helper macro is called to
# register the ctest entry through the opm_add_test macro.
# Information such as the binary to call and test tolerances
# are passed from the build system to the driver script through
# command line parameters. See the opm_add_test() documentation for
# details on the parameters passed to the macro.

# Define some paths
set(BASE_RESULT_PATH ${PROJECT_BINARY_DIR}/tests/results)

###########################################################################
# TEST: runSim
###########################################################################

# Input:
#   - casename: basename (no extension)
#
# Details:
#   - This test class simply runs a simulation.
function(add_test_runSimulator)
  set(oneValueArgs
    CASENAME
    FILENAME
    DEV_SIMULATOR
    SIMULATOR
    DIR
    DIR_PREFIX
    PROCS
    CONFIGURATION
    POST_COMMAND
  )
  set(multiValueArgs TEST_ARGS)
  cmake_parse_arguments(PARAM "$" "${oneValueArgs}" "${multiValueArgs}" ${ARGN} )
  if(NOT PARAM_DIR)
    set(PARAM_DIR ${PARAM_CASENAME})
  endif()
  set(RESULT_PATH ${BASE_RESULT_PATH}${PARAM_DIR_PREFIX}/${PARAM_SIMULATOR}+${PARAM_CASENAME})
  set(TEST_ARGS ${PARAM_TEST_ARGS})
  set(DRIVER_ARGS -i ${OPM_TESTS_ROOT}/${PARAM_DIR}
                  -r ${RESULT_PATH}
                  -f ${PARAM_FILENAME})
  if(PARAM_PROCS)
    list(APPEND DRIVER_ARGS -n ${PARAM_PROCS})
  endif()
  if(PARAM_POST_COMMAND)
    list(APPEND DRIVER_ARGS -p "${PARAM_POST_COMMAND}")
  endif()
  if(USE_DEV_SIMULATOR_IN_TESTS AND PARAM_DEV_SIMULATOR)
    set(PARAM_SIMULATOR ${PARAM_DEV_SIMULATOR})
  endif()
  opm_add_test(runSimulator/${PARAM_CASENAME}
    EXE_TARGET
      ${PARAM_SIMULATOR}
    DRIVER_ARGS
      ${DRIVER_ARGS}
    TEST_ARGS
      ${TEST_ARGS}
    CONFIGURATION
      ${PARAM_CONFIGURATION}
  )
 if(PARAM_PROCS)
    set_tests_properties(runSimulator/${PARAM_CASENAME} PROPERTIES PROCESSORS ${PARAM_PROCS})
  endif()
endfunction()

###########################################################################
# TEST: compareECLFiles
###########################################################################

# Input:
#   - casename: basename (no extension)
#
# Details:
#   - This test class compares output from a simulation to reference files.
function(add_test_compareECLFiles)
  set(oneValueArgs
    CASENAME
    FILENAME
    DEV_SIMULATOR
    SIMULATOR
    REFERENCE_SIMULATOR
    ABS_TOL
    REL_TOL
    DIR
    DIR_PREFIX
    PREFIX
    RESTART_STEP
    RESTART_SCHED
  )
  set(multiValueArgs TEST_ARGS TEST_ARGS_REPLAY)
  cmake_parse_arguments(PARAM "$" "${oneValueArgs}" "${multiValueArgs}" ${ARGN} )
  if(NOT PARAM_DIR)
    set(PARAM_DIR ${PARAM_CASENAME})
  endif()
  if(NOT PARAM_PREFIX)
    set(PARAM_PREFIX compareECLFiles)
  endif()
  set(RESULT_PATH ${BASE_RESULT_PATH}${PARAM_DIR_PREFIX}/${PARAM_SIMULATOR}+${PARAM_CASENAME})
  set(TEST_ARGS ${PARAM_TEST_ARGS})
  set(DRIVER_ARGS -i ${OPM_TESTS_ROOT}/${PARAM_DIR}
                  -r ${RESULT_PATH}
                  -f ${PARAM_FILENAME}
                  -a ${PARAM_ABS_TOL}
                  -t ${PARAM_REL_TOL}
                  -c $<TARGET_FILE:compareECL>
                  -d $<TARGET_FILE:rst_deck>)
  if(PARAM_RESTART_STEP)
    list(APPEND DRIVER_ARGS -s ${PARAM_RESTART_STEP})
  endif()
  if(PARAM_RESTART_SCHED STREQUAL "false" OR PARAM_RESTART_SCHED STREQUAL "true")
    list(APPEND DRIVER_ARGS -h ${PARAM_RESTART_SCHED})
  endif()
  set(reference_simulator ${PARAM_SIMULATOR})
  if(PARAM_REFERENCE_SIMULATOR)
    set(reference_simulator ${PARAM_REFERENCE_SIMULATOR})
  endif()
  list(APPEND DRIVER_ARGS -u ${reference_simulator})
  if(USE_DEV_SIMULATOR_IN_TESTS AND PARAM_DEV_SIMULATOR)
    set(PARAM_SIMULATOR ${PARAM_DEV_SIMULATOR})
  endif()
  foreach(arg IN LISTS PARAM_TEST_ARGS_REPLAY)
    list(APPEND DRIVER_ARGS -y ${arg})
  endforeach()
  opm_add_test(${PARAM_PREFIX}_${PARAM_SIMULATOR}+${PARAM_FILENAME}
    EXE_TARGET
      ${PARAM_SIMULATOR}
    DRIVER_ARGS
      ${DRIVER_ARGS}
    TEST_ARGS
      ${TEST_ARGS}
  )
  set_tests_properties(${PARAM_PREFIX}_${PARAM_SIMULATOR}+${PARAM_FILENAME} PROPERTIES
                        DIRNAME ${PARAM_DIR}
                        FILENAME ${PARAM_FILENAME}
                        SIMULATOR ${PARAM_SIMULATOR}
                        REFERENCE_SIMULATOR ${reference_simulator}
                        TESTNAME ${PARAM_CASENAME})
endfunction()

###########################################################################
# TEST: compareSeparateECLFiles
###########################################################################

# Input:
#   - casename: basename (no extension)
#   - filename1 (no extension)
#   - filename2 (no extension)
#
# Details:
#   - This test class compares two separate simulations
function(add_test_compareSeparateECLFiles)
  set(oneValueArgs
    CASENAME
    FILENAME1
    FILENAME2
    DIR1
    DIR2
    DEV_SIMULATOR
    SIMULATOR
    REFERENCE_SIMULATOR
    ABS_TOL
    REL_TOL
    IGNORE_EXTRA_KW
    DIR_PREFIX
    MPI_PROCS
  )
  set(multiValueArgs TEST_ARGS)
  cmake_parse_arguments(PARAM "$" "${oneValueArgs}" "${multiValueArgs}" ${ARGN} )
  if(NOT PARAM_PREFIX)
    set(PARAM_PREFIX compareSeparateECLFiles)
  endif()
  if(PARAM_MPI_PROCS)
    set(MPI_PROCS ${PARAM_MPI_PROCS})
  else()
    set(MPI_PROCS 1)
  endif()
  if(NOT PARAM_DIR)
    set(PARAM_DIR ${PARAM_CASENAME})
  endif()
  if(USE_DEV_SIMULATOR_IN_TESTS AND PARAM_DEV_SIMULATOR)
    set(PARAM_SIMULATOR ${PARAM_DEV_SIMULATOR})
  endif()
  set(RESULT_PATH ${BASE_RESULT_PATH}${PARAM_DIR_PREFIX}/${PARAM_SIMULATOR}+${PARAM_CASENAME})
  set(TEST_ARGS ${PARAM_TEST_ARGS})
  set(DRIVER_ARGS -i ${OPM_TESTS_ROOT}/${PARAM_DIR1}
                  -j ${OPM_TESTS_ROOT}/${PARAM_DIR2}
                  -f ${PARAM_FILENAME1}
                  -g ${PARAM_FILENAME2}
                  -r ${RESULT_PATH}
                  -a ${PARAM_ABS_TOL}
                  -t ${PARAM_REL_TOL}
                  -c $<TARGET_FILE:compareECL>
                  -n ${MPI_PROCS})
  if(PARAM_IGNORE_EXTRA_KW)
    list(APPEND DRIVER_ARGS -y ${PARAM_IGNORE_EXTRA_KW})
  endif()
  opm_add_test(${PARAM_PREFIX}_${PARAM_SIMULATOR}+${PARAM_CASENAME}
    EXE_TARGET
      ${PARAM_SIMULATOR}
    DRIVER_ARGS
      ${DRIVER_ARGS}
    TEST_ARGS
      ${TEST_ARGS}
  )
  set_tests_properties(${PARAM_PREFIX}_${PARAM_SIMULATOR}+${PARAM_CASENAME} PROPERTIES
                        DIRNAME ${PARAM_DIR}
                        FILENAME1 ${PARAM_FILENAME1}
                        FILENAME2 ${PARAM_FILENAME2}
                        SIMULATOR ${PARAM_SIMULATOR}
                        TESTNAME ${PARAM_CASENAME}
                        PROCESSORS ${MPI_PROCS})
  if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.22)
    set_tests_properties(${PARAM_PREFIX}_${PARAM_SIMULATOR}+${PARAM_CASENAME} PROPERTIES
                         ENVIRONMENT_MODIFICATION PYTHONPATH=path_list_append:${opm-common_DIR}/python)
  endif()
endfunction()

###########################################################################
# TEST: add_test_compare_restarted_simulation
###########################################################################

# Input:
#   - casename: basename (no extension)
#
# Details:
#   - This test class compares the output from a restarted simulation
#     to that of a non-restarted simulation.
function(add_test_compare_restarted_simulation)
  set(oneValueArgs
    CASENAME
    FILENAME
    DEV_SIMULATOR
    SIMULATOR
    TEST_NAME
    ABS_TOL
    REL_TOL
    DIR
    RESTART_STEP
  )
  set(multiValueArgs TEST_ARGS)
  cmake_parse_arguments(PARAM "$" "${oneValueArgs}" "${multiValueArgs}" ${ARGN} )
  if(NOT PARAM_DIR)
    set(PARAM_DIR ${PARAM_CASENAME})
  endif()
  if(USE_DEV_SIMULATOR_IN_TESTS AND PARAM_DEV_SIMULATOR)
    set(PARAM_SIMULATOR ${PARAM_DEV_SIMULATOR})
  endif()
  if (PARAM_TEST_NAME)
    set(TEST_NAME ${PARAM_TEST_NAME})
  else()
    set(TEST_NAME compareRestartedSim_${PARAM_SIMULATOR}+${PARAM_FILENAME})
  endif()

  set(RESULT_PATH ${BASE_RESULT_PATH}/restart/${PARAM_SIMULATOR}+${PARAM_CASENAME})
  opm_add_test(${TEST_NAME}
    EXE_TARGET
      ${PARAM_SIMULATOR}
    DRIVER_ARGS
      -i ${OPM_TESTS_ROOT}/${PARAM_DIR}
      -r ${RESULT_PATH}
      -f ${PARAM_FILENAME}
      -a ${PARAM_ABS_TOL}
      -t ${PARAM_REL_TOL}
      -c $<TARGET_FILE:compareECL>
      -d $<TARGET_FILE:rst_deck>
      -s ${PARAM_RESTART_STEP}
    TEST_ARGS
      ${PARAM_TEST_ARGS}
  )
endfunction()

###########################################################################
# TEST: add_test_compare_parallel_simulation
###########################################################################

# Input:
#   - casename: basename (no extension)
#
# Details:
#   - This test class compares the output from a parallel simulation
#     to the output from the serial instance of the same model.
function(add_test_compare_parallel_simulation)
  set(oneValueArgs
    CASENAME
    FILENAME
    DEV_SIMULATOR
    SIMULATOR
    ABS_TOL
    REL_TOL
    DIR
    POSTFIX
    MPI_PROCS
    COMPARE_MODE
  )
  set(multiValueArgs TEST_ARGS)
  cmake_parse_arguments(PARAM "$" "${oneValueArgs}" "${multiValueArgs}" ${ARGN} )

  if(NOT PARAM_DIR)
    set(PARAM_DIR ${PARAM_CASENAME})
  endif()

  if(NOT PARAM_POSTFIX)
    set(PARAM_POSTFIX "")
  else()
    set(PARAM_POSTFIX +${PARAM_POSTFIX})
  endif()

  if(PARAM_MPI_PROCS)
    set(MPI_PROCS ${PARAM_MPI_PROCS})
  else()
    set(MPI_PROCS 4)
  endif()

  if(USE_DEV_SIMULATOR_IN_TESTS AND PARAM_DEV_SIMULATOR)
    set(PARAM_SIMULATOR ${PARAM_DEV_SIMULATOR})
  endif()

  # COMPARE_MODE "init": dry-run, compares EGRID+INIT only (parallel INIT-file regressions,
  # e.g. parallel LGR transmissibility). Default (unset): full run, compares SMRY+UNRST as
  # well as EGRID+INIT.
  if(PARAM_COMPARE_MODE STREQUAL "init")
    set(TEST_NAME_PREFIX compareParallelInitSim_)
  elseif(PARAM_COMPARE_MODE)
    message(FATAL_ERROR "add_test_compare_parallel_simulation(${PARAM_CASENAME}): "
                        "unknown COMPARE_MODE '${PARAM_COMPARE_MODE}' (expected 'init' or unset)")
  else()
    set(TEST_NAME_PREFIX compareParallelSim_)
  endif()

  if(MPIEXEC_MAX_NUMPROCS GREATER_EQUAL MPI_PROCS)
    # Local computer system has at least ${MPI_PROCS} CPUs. Register test.
    set(RESULT_PATH ${BASE_RESULT_PATH}/parallel/${PARAM_SIMULATOR}+${PARAM_CASENAME})
    set(TEST_ARGS ${OPM_TESTS_ROOT}/${PARAM_DIR}/${PARAM_FILENAME} ${PARAM_TEST_ARGS})

    set(DRIVER_ARGS -i ${OPM_TESTS_ROOT}/${PARAM_DIR}
                    -r ${RESULT_PATH}
                    -f ${PARAM_FILENAME}
                    -a ${PARAM_ABS_TOL}
                    -t ${PARAM_REL_TOL}
                    -c $<TARGET_FILE:compareECL>
                    -n ${MPI_PROCS})
    if(PARAM_COMPARE_MODE STREQUAL "init")
      list(APPEND DRIVER_ARGS -m init)
    endif()

    # Add test that runs flow_mpi and outputs the results to file
    opm_add_test(${TEST_NAME_PREFIX}${PARAM_SIMULATOR}+${PARAM_FILENAME}${PARAM_POSTFIX}
      EXE_TARGET
        ${PARAM_SIMULATOR}
      DRIVER_ARGS
        ${DRIVER_ARGS}
      TEST_ARGS
        ${TEST_ARGS}
    )
    set_tests_properties(${TEST_NAME_PREFIX}${PARAM_SIMULATOR}+${PARAM_FILENAME}${PARAM_POSTFIX}
                         PROPERTIES PROCESSORS ${MPI_PROCS}
                                    FILENAME ${PARAM_FILENAME}
                                    SIMULATOR ${PARAM_SIMULATOR}
                                    TESTNAME ${PARAM_CASENAME})
  endif()
endfunction()

###########################################################################
# TEST: add_test_compare_gpu_properties_simulation
###########################################################################

# Input:
#   - casename: basename (no extension)
#
# Details:
#   - This test class runs a deck twice with the same simulator, with the
#     intensive quantities computed on the CPU and on the GPU
#     (--experimental-compute-properties-on-gpu), and compares the summary
#     and restart files of the two runs. No reference files are needed.
function(add_test_compare_gpu_properties_simulation)
  set(oneValueArgs
    CASENAME
    FILENAME
    DEV_SIMULATOR
    SIMULATOR
    ABS_TOL
    REL_TOL
    DIR
  )
  set(multiValueArgs TEST_ARGS)
  cmake_parse_arguments(PARAM "$" "${oneValueArgs}" "${multiValueArgs}" ${ARGN} )
  if(NOT PARAM_DIR)
    set(PARAM_DIR ${PARAM_CASENAME})
  endif()
  if(USE_DEV_SIMULATOR_IN_TESTS AND PARAM_DEV_SIMULATOR)
    set(PARAM_SIMULATOR ${PARAM_DEV_SIMULATOR})
  endif()
  # The name contains "gpu", so that "ctest -R gpu" runs it together with
  # the gpuistl unit tests.
  set(TEST_NAME compare_gpu_properties_${PARAM_SIMULATOR}+${PARAM_FILENAME})
  set(RESULT_PATH ${BASE_RESULT_PATH}/gpu_properties/${PARAM_SIMULATOR}+${PARAM_CASENAME})
  set(DRIVER_ARGS -i ${OPM_TESTS_ROOT}/${PARAM_DIR}
                  -r ${RESULT_PATH}
                  -f ${PARAM_FILENAME}
                  -a ${PARAM_ABS_TOL}
                  -t ${PARAM_REL_TOL}
                  -c $<TARGET_FILE:compareECL>)
  opm_add_test(${TEST_NAME}
    EXE_TARGET
      ${PARAM_SIMULATOR}
    DRIVER_ARGS
      ${DRIVER_ARGS}
    TEST_ARGS
      ${PARAM_TEST_ARGS}
  )
  set(gpu_label "gpu_cuda")
  if(CONVERT_CUDA_TO_HIP)
    set(gpu_label "gpu_hip")
  endif()
  set_tests_properties(${TEST_NAME} PROPERTIES
                       LABELS ${gpu_label}
                       DIRNAME ${PARAM_DIR}
                       FILENAME ${PARAM_FILENAME}
                       SIMULATOR ${PARAM_SIMULATOR}
                       TESTNAME ${PARAM_CASENAME})
endfunction()

###########################################################################
# TEST: add_test_compare_rescoup_simulation
###########################################################################

# Input:
#   - casename: name of the coupled case
#   - dir: case directory in opm-tests, holding the master's and the
#          slaves' deck directories
#   - master_dir: the master deck's sub-directory of dir
#   - filename: the master deck (no extension)
#   - slave_filenames: the slave decks (no extension), as named by SLAVES
#   - slave_procs: number of ranks of each slave (SLAVES item 5), in the
#                  order of slave_filenames
#   - master_procs: number of processes of the master (optional, default 1)
#   - mpiexec: MPI launcher (optional, default MPIEXEC_EXECUTABLE)
#   - reference_subdir: sub-directory of the reference directory that holds
#                       this test's reference files (optional). Needed when
#                       several masters in one case directory spawn the same
#                       slave decks, whose results then differ per master.
#
# Details:
#   - This test class runs a reservoir coupling simulation, where the
#     master spawns its slaves, and compares the master's and every slave's
#     output to reference files. The reference files of all decks live in
#     one directory, ${dir}/opm-simulation-reference/<simulator>, since a
#     slave's results from a coupled run differ from those of its deck run
#     on its own. When reference_subdir is given, they live in the
#     sub-directory ${dir}/opm-simulation-reference/<simulator>/<reference_subdir>
#     instead.
function(add_test_compare_rescoup_simulation)
  set(oneValueArgs
    CASENAME
    FILENAME
    DEV_SIMULATOR
    SIMULATOR
    REFERENCE_SIMULATOR
    ABS_TOL
    REL_TOL
    DIR
    MASTER_DIR
    MASTER_PROCS
    MPIEXEC
    REFERENCE_SUBDIR
  )
  # SHARED_DIRS: directories, relative to OPM_TESTS_ROOT, with data files that the case shares
  # with other cases.  They are copied next to the copy of the case directory.
  set(multiValueArgs SLAVE_FILENAMES SLAVE_PROCS SHARED_DIRS TEST_ARGS)
  cmake_parse_arguments(PARAM "$" "${oneValueArgs}" "${multiValueArgs}" ${ARGN} )
  if(NOT PARAM_DIR)
    set(PARAM_DIR ${PARAM_CASENAME})
  endif()
  set(shared_dir_args)
  foreach(shared_dir IN LISTS PARAM_SHARED_DIRS)
    list(APPEND shared_dir_args -d ${OPM_TESTS_ROOT}/${shared_dir})
  endforeach()
  if(NOT PARAM_MASTER_PROCS)
    set(PARAM_MASTER_PROCS 1)
  endif()
  list(LENGTH PARAM_SLAVE_FILENAMES num_slaves)
  list(LENGTH PARAM_SLAVE_PROCS num_slave_procs)
  if(NOT num_slaves EQUAL num_slave_procs)
    message(FATAL_ERROR "add_test_compare_rescoup_simulation(${PARAM_CASENAME}): "
                        "SLAVE_PROCS needs one value per SLAVE_FILENAMES entry "
                        "(got ${num_slave_procs}, expected ${num_slaves})")
  endif()
  # Total number of processes: the master's plus the ranks of all slaves
  set(mpi_procs ${PARAM_MASTER_PROCS})
  foreach(procs IN LISTS PARAM_SLAVE_PROCS)
    math(EXPR mpi_procs "${mpi_procs} + ${procs}")
  endforeach()
  if(NOT PARAM_MPIEXEC)
    set(PARAM_MPIEXEC ${MPIEXEC_EXECUTABLE})
  endif()
  set(reference_simulator ${PARAM_SIMULATOR})
  if(PARAM_REFERENCE_SIMULATOR)
    set(reference_simulator ${PARAM_REFERENCE_SIMULATOR})
  endif()
  if(USE_DEV_SIMULATOR_IN_TESTS AND PARAM_DEV_SIMULATOR)
    set(PARAM_SIMULATOR ${PARAM_DEV_SIMULATOR})
  endif()

  set(reference_subdir_arg)
  set(reference_subdir_prop)
  if(PARAM_REFERENCE_SUBDIR)
    set(reference_subdir_arg -g ${PARAM_REFERENCE_SUBDIR})
    set(reference_subdir_prop REFERENCE_SUBDIR ${PARAM_REFERENCE_SUBDIR})
  endif()

  if(MPIEXEC_MAX_NUMPROCS GREATER_EQUAL mpi_procs)
    # Local computer system can run the master and all slave ranks at once.
    set(TEST_NAME compareRescoupFiles_${PARAM_SIMULATOR}+${PARAM_FILENAME})
    set(RESULT_PATH ${BASE_RESULT_PATH}/${PARAM_SIMULATOR}+${PARAM_CASENAME})
    set(filenames ${PARAM_FILENAME} ${PARAM_SLAVE_FILENAMES})
    string(REPLACE ";" "," filenames_arg "${filenames}")
    opm_add_test(${TEST_NAME}
      EXE_TARGET
        ${PARAM_SIMULATOR}
      DRIVER
        ${PROJECT_SOURCE_DIR}/tests/run-rescoup-regressionTest.sh
      DRIVER_ARGS
        -i ${OPM_TESTS_ROOT}/${PARAM_DIR}
        -o ${OPM_TESTS_ROOT}
        -m ${PARAM_MASTER_DIR}
        -r ${RESULT_PATH}
        -f ${PARAM_FILENAME}
        -s ${filenames_arg}
        -a ${PARAM_ABS_TOL}
        -t ${PARAM_REL_TOL}
        -c $<TARGET_FILE:compareECL>
        -x ${PARAM_MPIEXEC}
        -n ${PARAM_MASTER_PROCS}
        -u ${reference_simulator}
        ${reference_subdir_arg}
        ${shared_dir_args}
      TEST_ARGS
        ${PARAM_TEST_ARGS}
    )
    # FILENAMES lists the master's and the slaves' result files, which
    # tests/update_test_reference.sh copies into the reference directory.
    set_tests_properties(${TEST_NAME} PROPERTIES
                         DIRNAME ${PARAM_DIR}
                         FILENAME ${PARAM_FILENAME}
                         FILENAMES "${filenames}"
                         SIMULATOR ${PARAM_SIMULATOR}
                         REFERENCE_SIMULATOR ${reference_simulator}
                         TESTNAME ${PARAM_CASENAME}
                         PROCESSORS ${mpi_procs}
                         ${reference_subdir_prop})
  endif()
endfunction()


###########################################################################
# TEST: add_test_compare_parallel_restarted_simulation
###########################################################################

# Input:
#   - casename: basename (no extension)
#
# Details:
#   - This test class compares the output from a restarted parallel simulation
#     to that of a non-restarted parallel simulation.
function(add_test_compare_parallel_restarted_simulation)
  set(oneValueArgs
    CASENAME
    FILENAME
    DEV_SIMULATOR
    SIMULATOR
    ABS_TOL
    REL_TOL
    DIR
    MPI_PROCS
    RESTART_STEP
    TEST_NAME
  )
  set(multiValueArgs TEST_ARGS)
  cmake_parse_arguments(PARAM "$" "${oneValueArgs}" "${multiValueArgs}" ${ARGN} )

  if(NOT PARAM_DIR)
    set(PARAM_DIR ${PARAM_CASENAME})
  endif()

  if(USE_DEV_SIMULATOR_IN_TESTS AND PARAM_DEV_SIMULATOR)
    set(PARAM_SIMULATOR ${PARAM_DEV_SIMULATOR})
  endif()

  if (PARAM_TEST_NAME)
    set(TEST_NAME ${PARAM_TEST_NAME})
  else()
    set(TEST_NAME compareParallelRestartedSim_${PARAM_SIMULATOR}+${PARAM_FILENAME})
  endif()

  if(PARAM_MPI_PROCS)
    set(MPI_PROCS ${PARAM_MPI_PROCS})
  else()
    set(MPI_PROCS 4)
  endif()

  if(MPIEXEC_MAX_NUMPROCS GREATER_EQUAL MPI_PROCS)
    # Local computer system has at least ${MPI_PROCS} CPUs. Register test.
    set(RESULT_PATH ${BASE_RESULT_PATH}/parallelRestart/${PARAM_SIMULATOR}+${PARAM_CASENAME})
    set(DRIVER_ARGS -i ${OPM_TESTS_ROOT}/${PARAM_DIR}
                    -r ${RESULT_PATH}
                    -f ${PARAM_FILENAME}
                    -a ${PARAM_ABS_TOL}
                    -t ${PARAM_REL_TOL}
                    -c $<TARGET_FILE:compareECL>
                    -s ${PARAM_RESTART_STEP}
                    -d $<TARGET_FILE:rst_deck>
                    -n ${MPI_PROCS})

    opm_add_test(${TEST_NAME}
      EXE_TARGET
        ${PARAM_SIMULATOR}
      DRIVER_ARGS
        ${DRIVER_ARGS}
      TEST_ARGS
        ${PARAM_TEST_ARGS}
    )
    set_tests_properties(${TEST_NAME} PROPERTIES PROCESSORS ${MPI_PROCS})
  endif()
endfunction()


###########################################################################
# TEST: add_test_split_comm
###########################################################################

# Input:
#   - casename: basename (no extension)
#
# Details:
#   - This test class compares the output from a parallel simulation
#     to that of a parallel simulation running with a custom communicator.
function(add_test_split_comm)
  set(oneValueArgs
    CASENAME
    FILENAME
    DEV_SIMULATOR
    SIMULATOR
    ABS_TOL
    REL_TOL
    DIR
    MPI_PROCS
  )
  set(multiValueArgs TEST_ARGS)
  cmake_parse_arguments(PARAM "$" "${oneValueArgs}" "${multiValueArgs}" ${ARGN} )

  if(NOT PARAM_DIR)
    set(PARAM_DIR ${PARAM_CASENAME})
  endif()

  if(PARAM_MPI_PROCS)
    set(MPI_PROCS ${PARAM_MPI_PROCS})
  else()
    set(MPI_PROCS 4)
  endif()

  if(USE_DEV_SIMULATOR_IN_TESTS AND PARAM_DEV_SIMULATOR)
    set(PARAM_SIMULATOR ${PARAM_DEV_SIMULATOR})
  endif()

  set(RESULT_PATH ${BASE_RESULT_PATH}/parallelSplitComm/${PARAM_SIMULATOR}+${PARAM_CASENAME})
  set(DRIVER_ARGS -i ${OPM_TESTS_ROOT}/${PARAM_DIR}
                  -r ${RESULT_PATH}
                  -f ${PARAM_FILENAME}
                  -a ${PARAM_ABS_TOL}
                  -t ${PARAM_REL_TOL}
                  -c $<TARGET_FILE:compareECL>)

  opm_add_test(compareParallelSplitComm_${PARAM_SIMULATOR}+${PARAM_FILENAME}
    EXE_TARGET
      ${PARAM_SIMULATOR}
    DRIVER_ARGS
      ${DRIVER_ARGS}
    TEST_ARGS
      ${PARAM_TEST_ARGS}
  )
  set_tests_properties(compareParallelSplitComm_${PARAM_SIMULATOR}+${PARAM_FILENAME}
                       PROPERTIES PROCESSORS ${MPI_PROCS})
endfunction()


###########################################################################

###########################################################################
# TEST: compareDamarisFiles
###########################################################################

# Input:
#   - casename: basename (no extension)
#
# Details:
#   - This test class compares output from a simulation to reference files.
function(add_test_compareDamarisFiles)
  set(oneValueArgs
    CASENAME
    FILENAME
    DEV_SIMULATOR
    SIMULATOR
    ABS_TOL
    REL_TOL
    DIR
    DIR_PREFIX
    PREFIX
    MPI_PROCS
  )
  set(multiValueArgs TEST_ARGS)
  cmake_parse_arguments(PARAM "$" "${oneValueArgs}" "${multiValueArgs}" ${ARGN} )
  if(NOT PARAM_DIR)
    set(PARAM_DIR ${PARAM_CASENAME})
  endif()
  if(NOT PARAM_PREFIX)
    set(PARAM_PREFIX compareDamarisFiles)
  endif()
  if(PARAM_MPI_PROCS)
    set(MPI_PROCS ${PARAM_MPI_PROCS})
  else()
    set(MPI_PROCS 4)
  endif()
  if(USE_DEV_SIMULATOR_IN_TESTS AND PARAM_DEV_SIMULATOR)
    set(PARAM_SIMULATOR ${PARAM_DEV_SIMULATOR})
  endif()
  set(RESULT_PATH ${BASE_RESULT_PATH}${PARAM_DIR_PREFIX}/${PARAM_SIMULATOR}+${PARAM_CASENAME})
  set(TEST_ARGS ${PARAM_TEST_ARGS})
  set(DRIVER_ARGS -i ${OPM_TESTS_ROOT}/${PARAM_DIR}
                  -r ${RESULT_PATH}
                  -f ${PARAM_FILENAME}
                  -a ${PARAM_ABS_TOL}
                  -t ${PARAM_REL_TOL}
                  -c ${HDF5_DIFF_EXECUTABLE}
                  -n ${MPI_PROCS})
  set(TEST_NAME ${PARAM_PREFIX}_${PARAM_SIMULATOR}+${PARAM_FILENAME})
  opm_add_test(${TEST_NAME}
    EXE_TARGET
      ${PARAM_SIMULATOR}
    DRIVER_ARGS
      ${DRIVER_ARGS}
    TEST_ARGS
      ${TEST_ARGS}
  )
  set_tests_properties(${TEST_NAME} PROPERTIES PROCESSORS ${MPI_PROCS}
                                    DIRNAME ${PARAM_DIR}
                                    FILENAME ${PARAM_FILENAME}
                                    SIMULATOR ${PARAM_SIMULATOR}
                                    TESTNAME ${PARAM_CASENAME})
endfunction()

###########################################################################

# Adds several tests cases with similar parameters
# cases Variable name of list with test cases
# prefix Prefix to use
# argn Parameters for cases
macro(add_multiple_tests cases prefix)
  foreach(case ${${cases}})
    string(TOLOWER ${case} test)
    add_test_compareECLFiles(
        CASENAME ${prefix}${test}
        FILENAME ${case}
        ${ARGN}
    )
  endforeach()
endmacro()

###########################################################################

# Adds several tests cases in a numerical range with similar parameters
# start Start of range
# end End fof range
# ftemplate File name template to use
# prefix Prefix to use
# argn Parameters for cases
macro(add_multiple_test_range start end ftemplate prefix)
    foreach(case RANGE ${start} ${end})
      add_test_compareECLFiles(
          CASENAME ${prefix}_${case}
          FILENAME ${ftemplate}${case}
          ${ARGN}
      )
    endforeach()
endmacro()

###########################################################################

if(NOT TARGET test-suite)
  add_custom_target(test-suite)
endif()

# Simple execution tests
opm_set_test_driver(${PROJECT_SOURCE_DIR}/tests/run-test.sh "")
add_test_runSimulator(
  CASENAME
    norne
  FILENAME
    NORNE_ATW2013
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  CONFIGURATION
    extra
)

add_test_runSimulator(
  CASENAME
    norne_parallel
  FILENAME
    NORNE_ATW2013
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  DIR
    norne
  PROCS
    4
  CONFIGURATION
    extra
)

add_test_runSimulator(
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
  TEST_ARGS
    --parsing-strictness=low
    --enable-ecl-output=true
    --enable-vtk-output=true
)

# Analytic true-IMPES weights in two-phase models (oil-water and gas-water).
add_test_runSimulator(
  CASENAME
    spe1case2_2p_cpr_trueimpesanalytic
  FILENAME
    SPE1CASE2_2P
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_oilwater
  DIR
    spe1
  TEST_ARGS
    --linear-solver=cpr_trueimpesanalytic
)

add_test_runSimulator(
  CASENAME
    spe1case2_gaswater_cpr_trueimpesanalytic
  FILENAME
    SPE1CASE2_GASWATER
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_gaswater
  DIR
    spe1
  TEST_ARGS
    --linear-solver=cpr_trueimpesanalytic
)

add_test_runSimulator(
  CASENAME
    spe1case1_carfin_gr
  FILENAME
    SPE1CASE1_CARFIN_GR
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  DIR
    lgr
  TEST_ARGS
    --parsing-strictness=low
    --enable-ecl-output=true
    --enable-vtk-output=true
)

if(MPI_FOUND)
  add_test_runSimulator(
    CASENAME
      spe1case1_carfin_parallel
    FILENAME
      SPE1CASE1_CARFIN
    SIMULATOR
      flow
    DEV_SIMULATOR
      flow_blackoil
    DIR
      lgr
    PROCS
      4
    TEST_ARGS
      --parsing-strictness=low
      --enable-ecl-output=false
      --enable-vtk-output=true
  )
endif()

add_test_runSimulator(
  CASENAME
    dryrun
  FILENAME
    CO2STORE_PRECSALT
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_brine_precsalt_vapwat
  DIR
    co2store
  TEST_ARGS
    --enable-dry-run=true
    --enable-ecl-output=false
    --enable-vtk-output=true
)

add_test_runSimulator(CASENAME 1dcompositional_flow_comp3_2p
                      FILENAME 1D_COMP
                      SIMULATOR flow_comp3_2p
                      DIR compositional)

# Tests that are run based on simulator results, but not necessarily direct comparison to reference results
# Check explicit SWAT initialization in both modes without reference files.
add_test_runSimulator(
  CASENAME
    comp_explicit_swat_default
  FILENAME
    1D_COMP_NO_WELLS_DUMMY_WATER
  SIMULATOR
    flow_comp
  DIR
    compositional
  POST_COMMAND
    "$<TARGET_FILE:test_comp_explicit_swat_init> default"
)

add_test_runSimulator(
  CASENAME
    comp_explicit_swat_normalized
  FILENAME
    1D_COMP_NO_WELLS_DUMMY_WATER
  SIMULATOR
    flow_comp
  DIR
    compositional
  TEST_ARGS
    --normalize-explicit-swat=true
  POST_COMMAND
    "$<TARGET_FILE:test_comp_explicit_swat_init> normalized"
)

# Check the normalized initial SWAT of the probe decks cell by cell.
foreach(case SGAS SOIL SSHIFT XMF_YMF)
  string(TOLOWER ${case} test)
  add_test_runSimulator(
    CASENAME
      comp_explicit_swat_probes_${test}
    FILENAME
      EXPLICIT_SWAT_PROBES_${case}
    SIMULATOR
      flow_comp
    DIR
      compositional/explicit_swat
    TEST_ARGS
      --normalize-explicit-swat=true
    POST_COMMAND
      "$<TARGET_FILE:test_comp_explicit_swat_init> EXPLICIT_SWAT_PROBES_${case}"
  )
endforeach()

# Cell 1 lies just inside its dew point, where successive substitution alone
# converges slowly, so the normalization has to flash as the model does.
add_test_runSimulator(
  CASENAME
    comp_explicit_swat_near_dew_point
  FILENAME
    EXPLICIT_SWAT_NEAR_DEW_POINT
  SIMULATOR
    flow_comp
  DIR
    compositional/explicit_swat
  TEST_ARGS
    --normalize-explicit-swat=true
  POST_COMMAND
    "$<TARGET_FILE:test_comp_explicit_swat_init> EXPLICIT_SWAT_NEAR_DEW_POINT"
)

# Components left out of ZMF must not break the normalization's flash.
add_test_runSimulator(
  CASENAME
    comp_explicit_swat_zero_component
  FILENAME
    EXPLICIT_SWAT_ZERO_COMPONENT
  SIMULATOR
    flow_comp
  DIR
    compositional/explicit_swat
  TEST_ARGS
    --normalize-explicit-swat=true
  POST_COMMAND
    "$<TARGET_FILE:test_comp_explicit_swat_init> EXPLICIT_SWAT_ZERO_COMPONENT"
)

if(MPI_FOUND)
  add_test_runSimulator(
    CASENAME
      comp_explicit_swat_near_dew_point_parallel
    FILENAME
      EXPLICIT_SWAT_NEAR_DEW_POINT
    SIMULATOR
      flow_comp
    DIR
      compositional/explicit_swat
    PROCS
      2
    TEST_ARGS
      --normalize-explicit-swat=true
    POST_COMMAND
      "$<TARGET_FILE:test_comp_explicit_swat_init> EXPLICIT_SWAT_NEAR_DEW_POINT"
  )

  # With successive substitution forced, the flash fails only on the rank that
  # owns cell 1. Both ranks must then stop with the normalization error instead
  # of hanging.
  add_test_runSimulator(
    CASENAME
      comp_explicit_swat_flash_failure_parallel
    FILENAME
      EXPLICIT_SWAT_NEAR_DEW_POINT
    SIMULATOR
      flow_comp
    DIR
      compositional/explicit_swat
    PROCS
      2
    TEST_ARGS
      --normalize-explicit-swat=true
      --flash-two-phase-method=ssi
  )
  set_tests_properties(
    runSimulator/comp_explicit_swat_flash_failure_parallel
    PROPERTIES
      PASS_REGULAR_EXPRESSION "FlowProblemComp::normalizeExplicitSwat_\\(\\) failed"
      TIMEOUT 60
  )
endif()

# Type-1 equilibration leaves the four cells in the COMPVD row gap two-phase,
# and the check of the initial flash must report them, also when two ranks
# split the column. The shares are left out, since they follow the flash
# numerics more closely than the depths do.
set(comp_equil_two_phase_warning_regex
    "cells between 2576\\.50 m and 2591\\.50 m split into gas and liquid")
add_test_runSimulator(
  CASENAME
    comp_equil_two_phase_warning
  FILENAME
    EQUIL_1D_COMPVD_WATER_GASCAP_ROW_GAP
  SIMULATOR
    flow_comp
  DIR
    compositional/equilibration
)
set_tests_properties(
  runSimulator/comp_equil_two_phase_warning
  PROPERTIES
    PASS_REGULAR_EXPRESSION "${comp_equil_two_phase_warning_regex}"
)

if(MPI_FOUND)
  add_test_runSimulator(
    CASENAME
      comp_equil_two_phase_warning_parallel
    FILENAME
      EQUIL_1D_COMPVD_WATER_GASCAP_ROW_GAP
    SIMULATOR
      flow_comp
    DIR
      compositional/equilibration
    PROCS
      2
  )
  set_tests_properties(
    runSimulator/comp_equil_two_phase_warning_parallel
    PROPERTIES
      PASS_REGULAR_EXPRESSION "${comp_equil_two_phase_warning_regex}"
      TIMEOUT 60
  )
endif()

add_test_runSimulator(
  CASENAME
    tuning_trgmbe
  FILENAME
    01_TUNING_TRGMBE
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  DIR
    tuning
  TEST_ARGS
    --output-extra-convergence-info=iterations
    --enable-tuning=true
  POST_COMMAND
    $<TARGET_FILE:test_tuning_trgmbe>
)

add_test_runSimulator(
  CASENAME
    notuning_trgmbe
  FILENAME
    01_TUNING_TRGMBE
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  DIR
    tuning
  TEST_ARGS
    --output-extra-convergence-info=iterations
    --enable-tuning=false
  POST_COMMAND
    $<TARGET_FILE:test_tuning_trgmbe>
)

set_tests_properties(runSimulator/notuning_trgmbe PROPERTIES WILL_FAIL TRUE)

add_test_runSimulator(
  CASENAME
    tuning_tsinit_nextstep
  FILENAME
    02_TUNING_TSINIT_NEXTSTEP
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  DIR
    tuning
  TEST_ARGS
    --enable-tuning=true
  POST_COMMAND
    $<TARGET_FILE:test_tuning_tsinit_nextstep>
)

get_property(opm-common_EMBEDDED_PYTHON TARGET opmcommon PROPERTY EMBEDDED_PYTHON)
if (opm-common_EMBEDDED_PYTHON)
  include (${CMAKE_CURRENT_SOURCE_DIR}/pyactionActionXComparisons.cmake)
endif ()
include (${CMAKE_CURRENT_SOURCE_DIR}/regressionTests.cmake)
include (${CMAKE_CURRENT_SOURCE_DIR}/comparisonTests.cmake)
include (${CMAKE_CURRENT_SOURCE_DIR}/restartTests.cmake)
include (${CMAKE_CURRENT_SOURCE_DIR}/rollbackTests.cmake)

# PORV test
opm_set_test_driver(${PROJECT_SOURCE_DIR}/tests/run-porv-acceptanceTest.sh "")
add_test_compareECLFiles(
  CASENAME
    norne
  FILENAME
    NORNE_ATW2013
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    1e-5
  REL_TOL
    1e-8
  PREFIX
    comparePORV
  DIR_PREFIX
    /porv
)

# Init tests
opm_set_test_driver(${PROJECT_SOURCE_DIR}/tests/run-init-regressionTest.sh "")
add_test_compareECLFiles(
  CASENAME
    norne_init
  FILENAME
    NORNE_ATW2013
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol}
  REL_TOL
    ${rel_tol}
  PREFIX
    compareECLInitFiles
  DIR
    norne
  DIR_PREFIX
    /init
)

set(_operate_work_tests
  OPERATE_ENDPOINTS-01
  OPERATER_ENDPOINTS-01
)

add_multiple_tests(
  _operate_work_tests
  "operate_work_"
  SIMULATOR
    flow
  DEV_SIMULATOR
    flow_blackoil
  ABS_TOL
    ${abs_tol}
  REL_TOL
    ${rel_tol}
  PREFIX
    compareECLInitFiles
  DIR
    operate
  DIR_PREFIX
    /init
)

if(MPI_FOUND)
  include (${CMAKE_CURRENT_SOURCE_DIR}/parallelRestartTests.cmake)

  # Single test to verify that we treat custom communicators correctly.
  opm_set_test_driver(${PROJECT_SOURCE_DIR}/tests/run-split-comm-test.sh "")
  add_test_split_comm(
    CASENAME
      spe1
    FILENAME
      SPE1CASE2
    SIMULATOR
      flow
    DEV_SIMULATOR
      flow_blackoil
    ABS_TOL
      0.0
    REL_TOL
      0.0
  )

  # Single test for damaris
  if(Damaris_FOUND AND USE_DAMARIS_LIB)
      opm_set_test_driver(${PROJECT_SOURCE_DIR}/tests/run-damaris-regressionTest.sh "")
      add_test_compareDamarisFiles(
        CASENAME
          spe1_damaris
        FILENAME
          SPE1CASE1
        SIMULATOR
          flow
        DEV_SIMULATOR
          flow_blackoil
        ABS_TOL
          ${abs_tol}
        REL_TOL
          0.01
        DIR
          spe1
      )
    endif()

  include (${CMAKE_CURRENT_SOURCE_DIR}/parallelTests.cmake)
endif()

# Intensive quantities on the GPU against the CPU, with two runs of the
# current build. Jenkins does not run GPU tests; this is the test that GPU
# developers run locally before submitting changes to the GPU path.
if(CUDA_FOUND OR hip_FOUND)
  opm_set_test_driver(${PROJECT_SOURCE_DIR}/tests/run-gpu-properties-regressionTest.sh "")
  add_test_compare_gpu_properties_simulation(
    CASENAME
      spe1
    FILENAME
      SPE1CASE1
    SIMULATOR
      flow
    DEV_SIMULATOR
      flow_blackoil_nohyst
    # The two runs differ by round-off in the intensive quantities, which can
    # change the Newton iteration count (SPE1CASE1: 305 vs 309), as in the
    # serial-vs-parallel comparisons. Same tolerances as parallelTests.cmake.
    ABS_TOL
      0.02
    REL_TOL
      8e-5
  )
  # Wet gas with vaporized oil (Norne PVT tables) and a gas cap: the live oil
  # and wet gas configuration.
  add_test_compare_gpu_properties_simulation(
    CASENAME
      gecon_01
    FILENAME
      GECON-01
    SIMULATOR
      flow
    DEV_SIMULATOR
      flow_blackoil_nohyst
    ABS_TOL
      0.02
    REL_TOL
      8e-5
    DIR
      gecon
  )
  # Wet gas with vaporized oil, endpoint scaling (ENDSCALE with per-cell
  # endpoints) and SWATINIT. Longer decks with these features, such as
  # model2/6C_ENDSCALE_SCALECRS-YES_MODEL2, take different time steps in the
  # two runs because of FMA contraction on the GPU, which compareECL cannot
  # tolerate. Three-point scaling (SCALECRS) is covered by the GPU unit test.
  add_test_compare_gpu_properties_simulation(
    CASENAME
      swatinit_01
    FILENAME
      SWATINIT-01
    SIMULATOR
      flow
    DEV_SIMULATOR
      flow_blackoil_nohyst
    ABS_TOL
      0.02
    REL_TOL
      8e-5
    DIR
      swatinit
  )
endif()


if(OPM_TESTS_ROOT)
  add_custom_target(update_data
                    COMMAND ${CMAKE_COMMAND} --build ${PROJECT_BINARY_DIR} --target check --parallel || exit 0
                    COMMAND ${CMAKE_COMMAND} -E env "REASON=Local\ data\ update" ${PROJECT_SOURCE_DIR}/tests/update_reference_data.sh ${OPM_TESTS_ROOT} ${PROJECT_BINARY_DIR}
                    COMMENT "Updating reference data")
endif()
