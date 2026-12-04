# The sole public driver for supported chemistry engines. Response remains an
# app-layer dependency so MADchem does not depend on src/apps.
add_mad_executable(madqc "madqc.cpp;../molresponse/GroundState.cpp" "MADchem")
add_dependencies(applications-madness madqc)

# Shared restart is native; optional response analysis/import tools still use
# the existing HDF5 implementation.
if(MADNESS_ENABLE_HDF5)
  find_package(HDF5 REQUIRED COMPONENTS C)
  target_include_directories(madqc PRIVATE ${HDF5_INCLUDE_DIRS})
  target_link_libraries(madqc PRIVATE ${HDF5_LIBRARIES})
  target_compile_definitions(madqc PRIVATE MADNESS_HAS_HDF5)
endif()

install(TARGETS madqc DESTINATION "${MADNESS_INSTALL_BINDIR}")

if(BUILD_TESTING)
  add_mad_executable(test_shared_reference "test_shared_reference.cc;../molresponse/GroundState.cpp" "MADchem")
  add_mad_executable(test_workflow_completion test_workflow_completion.cc "MADchem")
  add_mad_executable(test_workflow_builders test_workflow_builders.cpp "MADchem")
  add_mad_executable(test_madqc_input test_madqc_input.cc "MADchem")
  foreach(test test_shared_reference test_workflow_completion test_workflow_builders test_madqc_input)
    add_test(NAME madness/test/madqc/${test}/run COMMAND $<TARGET_FILE:${test}>)
    set_tests_properties(madness/test/madqc/${test}/run PROPERTIES
      LABELS "madqc;applications;long" TIMEOUT 300)
  endforeach()
  set_tests_properties(madness/test/madqc/test_workflow_completion/run
    madness/test/madqc/test_workflow_builders/run madness/test/madqc/test_madqc_input/run
    PROPERTIES LABELS "unit;madqc;short")
  add_test(NAME madness/test/madqc/test_workflow_nemo_repeat/run
    COMMAND test_workflow_completion --nemo-repeat)
  set_tests_properties(madness/test/madqc/test_workflow_nemo_repeat/run
    PROPERTIES LABELS "madqc;applications;medium" TIMEOUT 180)
  if(ENABLE_MPI AND MPIEXEC_EXECUTABLE)
    foreach(test test_shared_reference test_workflow_completion)
      add_test(NAME madness/test/madqc/${test}/mpi2
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:${test}> ${MPIEXEC_POSTFLAGS})
      set_tests_properties(madness/test/madqc/${test}/mpi2 PROPERTIES
        LABELS "madqc;applications;long" TIMEOUT 300
        ENVIRONMENT "MAD_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1;OMPI_MCA_hwloc_base_binding_policy=none")
    endforeach()
  endif()

  # Scientific numbers live in src/examples/qc. These tests cover what one run
  # cannot: chained runs over one run folder, reuse of saved states, and seeds.
  if(Python3_EXECUTABLE)
    foreach(test test_driver_contract)
      set(test_name ${test})
      foreach(mode run mpi2)
        if(mode STREQUAL "mpi2" AND NOT (ENABLE_MPI AND MPIEXEC_EXECUTABLE))
          continue()
        endif()
        set(mpi_args)
        if(mode STREQUAL "mpi2")
          set(mpi_args --ranks 2 --mpiexec ${MPIEXEC_EXECUTABLE})
        endif()
        add_test(NAME madness/test/madqc/${test_name}/${mode}
          COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/${test}.py
            --binary $<TARGET_FILE:madqc> ${mpi_args})
        set_tests_properties(madness/test/madqc/${test_name}/${mode} PROPERTIES
          LABELS "madqc;applications;verylong" TIMEOUT 1200
          ENVIRONMENT "MAD_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1;OMPI_MCA_hwloc_base_binding_policy=none")
      endforeach()
    endforeach()
    # An excited-state set over five launches: reuse, tighten, add a root, reuse.
    # Measured 53 s (TDA) and 70 s (RPA) at 4 ranks x 10 threads on dd.
    foreach(model tda full)
      set(model_args)
      if(model STREQUAL "full")
        set(model_args --full)
      endif()
      add_test(NAME madness/test/madqc/test_shared_excited_response/${model}
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_shared_excited_response.py
          --binary $<TARGET_FILE:madqc> ${model_args})
      set_tests_properties(madness/test/madqc/test_shared_excited_response/${model} PROPERTIES
        LABELS "madqc;applications;verylong" TIMEOUT 1800
        ENVIRONMENT "MAD_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1;OMPI_MCA_hwloc_base_binding_policy=none")
    endforeach()
    # DALTON seeds for the ground state and for excited states, over chained runs.
    # Measured 114 s at 4 ranks x 10 threads on dd.
    if(TARGET seed_from_dalton)
      add_test(NAME madness/test/madqc/test_workflow_seed/run
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_workflow_seed.py
          --binary $<TARGET_FILE:madqc> --tool $<TARGET_FILE:seed_from_dalton>
          --source ${PROJECT_SOURCE_DIR})
      set_tests_properties(madness/test/madqc/test_workflow_seed/run PROPERTIES
        LABELS "madqc;applications;verylong" TIMEOUT 1800
        ENVIRONMENT "MAD_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1;OMPI_MCA_hwloc_base_binding_policy=none")
    endif()
  endif()

  # Upstream's pseudopotential suite (PR 793): restarts, model-mismatch stops and
  # nuclear forces, AE and GTH, ported to results.json. NWChem comparisons that
  # run NWChem take it from the environment variable NWCHEM and are skipped
  # without it.
  if(Python3_EXECUTABLE)
    add_test(NAME madness/test/madqc/test_e2e_restart_and_forces/run
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_e2e_restart_and_forces.py
        --binary $<TARGET_FILE:madqc>)
    set_tests_properties(madness/test/madqc/test_e2e_restart_and_forces/run PROPERTIES
      LABELS "madqc;applications;verylong" TIMEOUT 7200
      ENVIRONMENT "MAD_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1;OMPI_MCA_hwloc_base_binding_policy=none")
  endif()

  # These larger scientific comparisons retain their original references.
  add_scripted_tests(test_cis_symmetry_h2o.py madqc "verylong;applications")
endif()
