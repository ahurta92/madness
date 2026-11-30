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

  # Scientific numbers live in src/examples/qc. These tests cover chained
  # runs, checkpoint integrity and relationships between reported quantities.
  # Unregistered (files kept) until they are ported to results.json (stage 5e):
  #   test_workflow_completion.py           expects the retired checkpoints/ layout
  #   test_shared_response_review.py        expects the retired checkpoints/ layout
  #   test_workflow_response.py             reads calc_info tasks[1] 2PA rows and metadata.excited_states
  #   test_shared_response.py               reads response_metadata.json counters and calc_info tasks[*].metadata
  #   test_shared_response_ladder.py        reads/edits response_metadata.json and calc_info response_properties
  #   test_shared_response_ladder_review.py reads/edits response_metadata.json and calc_info response_properties
  #   test_shared_quadratic_response.py     reads calc_info response_properties beta/raman/tpa
  #   test_shared_derived_response.py       reads calc_info response_properties beta/raman/tpa
  #   test_shared_response_numerics.py      translates calc_info check keys and references into results.json
  #   test_molresponse_h2o_alpha_beta_z.py  compares calc_info response_properties with a calc_info reference
  #   test_molresponse_lih_alpha_raman_beta_xyz.py  compares calc_info response_properties with a calc_info reference
  # and (stage 5f, scf runs write no moldft.calc_info.json):
  #   test_workflow_requalification.py      reads moldft.calc_info.json outcomes; also the retired checkpoints/ layout
  # and (step 6.2, their decks write `print_level`, which a madqc input now
  # rejects in favour of the io block's `verbosity`):
  #   test_shared_scf.py, test_scf_recovery.py, test_workflow_seed.py (both
  #   registrations), test_shared_response_refinement.py,
  #   test_shared_response_defaults.py (both registrations),
  #   test_shared_excited_response.py, test_shared_response_variants.py,
  #   test_scf_final_evidence.py, test_response_seed_source.py
  # Step 6.4 also retired the response block's `maxiter`, `kain`,
  # `kain.min_residual` and `maxrotn` (now `freq.*` / `excited.*`); the decks of
  # several tests above still write them and need that edit when ported.
  # and (step 6.2, it expects `seed.start_rung` and
  # `diagnostic.iterations_per_rung` to be rejected as retired, and both keys
  # are now removed):
  #   test_stdio_review.py (both registrations)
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
    add_test(NAME madness/test/madqc/test_shared_response_seed/run
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_shared_response_seed.py
        --binary $<TARGET_FILE:madqc> --source ${PROJECT_SOURCE_DIR})
    set_tests_properties(madness/test/madqc/test_shared_response_seed/run PROPERTIES
      LABELS "madqc;applications;verylong" TIMEOUT 1800
      ENVIRONMENT "MAD_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1;OMPI_MCA_hwloc_base_binding_policy=none")
  endif()

  # These larger scientific comparisons retain their original references.
  add_scripted_tests(test_cis_symmetry_h2o.py madqc "verylong;applications")
endif()
