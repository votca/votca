if(NOT BUILD_TESTING)
  return()
endif()
# Please place additional tests in alphabetical order
list(APPEND test_cases test_activedensitymatrix)
list(APPEND test_cases test_activedftengine)
list(APPEND test_cases test_activeregion)
list(APPEND test_cases test_adiis)
list(APPEND test_cases test_anderson)
# finite-difference checks of the libint2 derivative integrals; skipped if
# libint2 lacks derivative support
list(APPEND test_cases test_aoderivatives)
list(APPEND test_cases test_aobasis)
list(APPEND test_cases test_aomatrix)
list(APPEND test_cases test_aomatrix3d)
list(APPEND test_cases test_aoshell)
list(APPEND test_cases test_aoshell_hessian)
list(APPEND test_cases test_aotransform)
list(APPEND test_cases test_aogaussiansites)
list(APPEND test_cases test_aopotential)
list(APPEND test_cases test_atom)
list(APPEND test_cases test_basisset)
list(APPEND test_cases test_bfgs_trm)
list(APPEND test_cases test_bse)
list(APPEND test_cases test_bsecoupling)
list(APPEND test_cases test_bse_operator)
list(APPEND test_cases test_bse_fullsolver)
list(APPEND test_cases test_screening_kernels)
list(APPEND test_cases test_bseoperator_btda)
list(APPEND test_cases test_dfttimings)
list(APPEND test_cases test_chargeresponse)
list(APPEND test_cases test_chargeresponsefit)
list(APPEND test_cases test_gridboxaccumulator)
list(APPEND test_cases test_citations)
list(APPEND test_cases test_staticresponse)
list(APPEND test_cases test_tddft)
list(APPEND test_cases test_chargeresponsesolver)
list(APPEND test_cases test_convergenceacc)
list(APPEND test_cases test_gaussiankernel)
list(APPEND test_cases test_trah)
list(APPEND test_cases test_uks_convergenceacc)
list(APPEND test_cases test_podcoupling)
list(APPEND test_cases test_cubefile_writer)
list(APPEND test_cases test_davidson)
list(APPEND test_cases test_DeltaQ_filter)
list(APPEND test_cases test_density_filter)
list(APPEND test_cases test_densityintegration)
list(APPEND test_cases test_dftcoupling)
list(APPEND test_cases test_dftengine)
# slow: a constrained-DFT bisection search, and three full CDFT runs for a
# finite-difference check of the total force
list(APPEND test_cases test_dftengine_cdft)
list(APPEND test_cases test_dftengine_private)
# slow: three full SCF runs
list(APPEND test_cases test_dftengine_forces)
list(APPEND test_cases test_dftgradient)
# slow: 19 SCF + BSE runs per case
list(APPEND test_cases test_bsegradient)
list(APPEND test_cases test_bsegradient_uks)
list(APPEND test_cases test_diabatization)
list(APPEND test_cases test_diis)
list(APPEND test_cases test_dipoledipoleinteraction)
list(APPEND test_cases test_corelevels)
list(APPEND test_cases test_ecpaobasis)
list(APPEND test_cases test_eeinteractor)
list(APPEND test_cases test_eigen)
list(APPEND test_cases test_memorybudget)
list(APPEND test_cases test_eris)
list(APPEND test_cases test_espfit)
list(APPEND test_cases test_ewald_potential)
list(APPEND test_cases test_ewaldperiodicdipoleoperator)
list(APPEND test_cases test_ewaldperiodicdipoleoperatormultisite)
list(APPEND test_cases test_ewaldperiodicdipolesymmetry)
list(APPEND test_cases test_ewaldrealspaceinteractor)
list(APPEND test_cases test_ewaldrealspacesum)
list(APPEND test_cases test_ewaldreciprocalspacesum)
list(APPEND test_cases test_ewaldregion)
list(APPEND test_cases test_ewaldsolvers)
list(APPEND test_cases test_ewaldshapecorrection)
list(APPEND test_cases test_environmentscreening)
list(APPEND test_cases test_environmentscreening_cr)
list(APPEND test_cases test_extended_hueckel)
list(APPEND test_cases test_fragmentsaturator)
list(APPEND test_cases test_gaussian_quadratures)
list(APPEND test_cases test_gaussianwriter)
list(APPEND test_cases test_diabatwriter)
list(APPEND test_cases test_graphrandomwalk)
list(APPEND test_cases test_grid)
list(APPEND test_cases test_gw)
list(APPEND test_cases test_hdf5)
list(APPEND test_cases test_hirshfeldpartition)
list(APPEND test_cases test_hist)
list(APPEND test_cases test_inactivescreening)
list(APPEND test_cases test_incrementalfockbuilder)
list(APPEND test_cases test_indexparser)
list(APPEND test_cases test_jobtopology)
list(APPEND test_cases test_kmcengine)
list(APPEND test_cases test_bulksimulation)
list(APPEND test_cases test_lifetimesimulation)
list(APPEND test_cases test_kmcwaitingtime)
list(APPEND test_cases test_latticemodel)
list(APPEND test_cases test_stochasticnetwork)
list(APPEND test_cases test_trapfinder)
list(APPEND test_cases test_localisation_filter)
list(APPEND test_cases test_md2qmengine)
list(APPEND test_cases test_molden)
list(APPEND test_cases test_nto)
list(APPEND test_cases test_mosymmetry)
list(APPEND test_cases test_newton_rapson)
list(APPEND test_cases test_orbitals)
list(APPEND test_cases test_orca)
list(APPEND test_cases test_orbreorder)
list(APPEND test_cases test_oscillatorstrength_filter)
list(APPEND test_cases test_overlap_filter)
list(APPEND test_cases test_parallelism)
list(APPEND test_cases test_pmlocalization)
list(APPEND test_cases test_polarregion)
list(APPEND test_cases test_polarsite)
list(APPEND test_cases test_populationanalysis)
list(APPEND test_cases test_polarsegment)
list(APPEND test_cases test_ppm)
list(APPEND test_cases test_qmatom)
list(APPEND test_cases test_qmfragment)
list(APPEND test_cases test_qmnblist)
list(APPEND test_cases test_qmpair)
list(APPEND test_cases test_qmmolecule)
list(APPEND test_cases test_qmstate)
list(APPEND test_cases test_qp_solver_utils)
list(APPEND test_cases test_qsgw_convergence)
list(APPEND test_cases test_radial_euler_maclaurin_rule)
list(APPEND test_cases test_rate_engine)
list(APPEND test_cases test_regular_grid)
list(APPEND test_cases test_rpa)
list(APPEND test_cases test_rpa_h2p)
list(APPEND test_cases test_segment)
list(APPEND test_cases test_segmentmapper)
list(APPEND test_cases test_sigma_exact)
list(APPEND test_cases test_sigma_prpa)
list(APPEND test_cases test_sigma_ppmk)
list(APPEND test_cases test_sigma_dump)
list(APPEND test_cases test_sigma_ppm)
list(APPEND test_cases test_sigma_cda)
list(APPEND test_cases test_sphere_lebedev_rule)
list(APPEND test_cases test_statetracker)
list(APPEND test_cases test_staticsite)
list(APPEND test_cases test_symmetric_matrix)
list(APPEND test_cases test_threecenter_dft)
list(APPEND test_cases test_threecenter_gwbse)
list(APPEND test_cases test_tofgraph)
list(APPEND test_cases test_topology)
list(APPEND test_cases test_transition_densities)	
list(APPEND test_cases test_truncdftengine)
list(APPEND test_cases test_trustregion)
list(APPEND test_cases test_vc2index)
list(APPEND test_cases test_vxc_potential)
list(APPEND test_cases test_vxc_grid)
list(APPEND test_cases test_xcgradient)

# build and run unit tests
foreach(PROG ${test_cases} )
  set(VOTCASHARE_DIR ${XTP_SOURCE_DIR}/share)
  add_executable(unit_${PROG} ${PROG}.cc)
  target_compile_definitions(unit_${PROG} PRIVATE XTP_TEST_DATA_FOLDER="${CMAKE_CURRENT_SOURCE_DIR}/DataFiles")
  target_link_libraries(unit_${PROG} votca_xtp Boost::unit_test_framework Libint2::int2 ECPINT::ecpint openbabel)
  # Libxc is a PRIVATE dependency of votca_xtp; a test that calls libxc
  # itself (xc_func_init in test_vxc_potential) must link it directly, or
  # linkers without implicit DSO resolution (ld.bfd) reject it.
  if(PROG STREQUAL "test_vxc_potential")
    target_link_libraries(unit_${PROG} Libxc::xc)
  endif()
  # openbabel is a PRIVATE dependency of votca_xtp and, unlike the imported
  # Libint2/ECPINT targets, does not propagate its include directories
  # (needed by test_fragmentsaturator). SYSTEM suppresses -Werror warnings
  # from the OpenBabel3 headers; harmless for tests that do not include them.
  target_include_directories(unit_${PROG} SYSTEM PRIVATE ${OpenBabel3_INCLUDE_DIRS})
  target_compile_definitions(unit_${PROG} PRIVATE BOOST_TEST_DYN_LINK)
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/Run_unit_${PROG})
  add_test(NAME unit_${PROG} COMMAND $<TARGET_FILE:unit_${PROG}> WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/Run_unit_${PROG})
  set_tests_properties(unit_${PROG} PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
endforeach(PROG)

# libecpint before 1.1 evaluates off-centre ECP integrals of high angular
# momentum inaccurately (closed-form radial integrals, removed in 1.1): the
# large_l_test reference (g functions) of these versions is kept separately.
if(ecpint_VERSION VERSION_LESS 1.1)
  target_compile_definitions(unit_test_aopotential PRIVATE VOTCA_LIBECPINT_BEFORE_1_1)
endif()

# includes libint2.hpp: same job pool as the libint2 sources of the library
# (defined in src/libxtp/CMakeLists.txt)
if(TARGET unit_test_aoderivatives)
  set_target_properties(unit_test_aoderivatives PROPERTIES JOB_POOL_COMPILE votca_libint2)
endif()

# cdft_total_force_finite_difference runs three full CDFT calculations and
# exceeded CTest's default 1500 sec where libint2 supports derivative
# integrals; without that support the case is skipped immediately.
set_tests_properties(unit_test_dftengine_cdft PROPERTIES TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})

# unit_test_podcoupling runs a B3LYP/def2-svp SCF on an ethene dimer (96
# basis functions) that alone takes ~1100 sec in the CI Debug build, so the
# test exceeds the 1500 sec default (DART_TESTING_TIMEOUT is raised only for
# coverage builds).
set_tests_properties(unit_test_podcoupling PROPERTIES TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})

# unit_test_chargeresponsefit runs 16 hybrid SCFs for water (finite-
# difference fit, field SCFs) and three analytic fits; with the fine grid
# the CI clang Debug job exceeded the 1500 sec default. The test now uses
# the coarse grid (about 4.5 min at -O0 on two cores, > 10 min before);
# the longer limit is headroom for loaded runners.
set_tests_properties(unit_test_chargeresponsefit PROPERTIES TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})

# unit_test_bsegradient(_uks) compare analytic BSE gradients with finite
# differences (three SCF + BSE runs per case), closed shell and UKS in two
# executables so that each stays within the limit in Debug builds. Debug
# builds run a reduced set of cases (kAllCases in bsegradient_test_common.h);
# the margin is for slow CI runners.
set_tests_properties(unit_test_bsegradient unit_test_bsegradient_uks PROPERTIES TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})

# unit_test_tddft checks relaxed TDDFT densities against finite fields
# (five SCF + TDDFT runs per case; Debug builds run two cases)
set_tests_properties(unit_test_tddft PROPERTIES TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})

# External-bond/H-saturation fields written by QMAtom::WriteToCpt and
# Atom::WriteToCpt that older reference .orb/.hdf5 files lack. --ignore-field
# drops only these fields; the rest of each dataset is still compared.
set(EXTERNAL_BOND_IGNORE_FIELDS
  --ignore-field has_external_bond
  --ignore-field ext_bond_dir.x --ignore-field ext_bond_dir.y --ignore-field ext_bond_dir.z
  --ignore-field ext_bond_partner_segment_id
  --ignore-field bonded_partner_id.0 --ignore-field bonded_partner_id.1
  --ignore-field bonded_partner_id.2 --ignore-field bonded_partner_id.3)

# QM/MM tests that compute forces (compute_forces true). Without libint2
# derivative integrals (VOTCA_LIBINT_FORCES OFF) they run the same job with
# compute_forces false and compare against the same reference, ignoring
# the elements written only with forces (forces, geometry). One run per
# build either way: a forces run includes the energy.
if(VOTCA_LIBINT_FORCES)
  set(XTP_QMMM_NOFORCE_IGNORE "")
else()
  set(XTP_QMMM_NOFORCE_IGNORE --ignore-tag forces --ignore-tag geometry)
endif()
# Puts the options file NAME of REFPATH into RUNPATH: a symlink with
# derivative support, otherwise a copy with compute_forces false. The old
# entry is removed first so that file(WRITE) never writes through a
# symlink into the source tree.
function(xtp_qmmm_force_options REFPATH RUNPATH NAME)
  file(REMOVE ${RUNPATH}/${NAME})
  if(VOTCA_LIBINT_FORCES)
    execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/${NAME} ${RUNPATH}/${NAME})
  else()
    file(READ ${REFPATH}/${NAME} _opts)
    string(REPLACE "<compute_forces>true</compute_forces>"
                   "<compute_forces>false</compute_forces>" _opts "${_opts}")
    file(WRITE ${RUNPATH}/${NAME} "${_opts}")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${REFPATH}/${NAME})
  endif()
endfunction()

# build and run xtp integration tests
if(RUN_XTP_INTEGRATIONTESTS)
  # xtp_map test
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_map)
  set(REFPATH ${CMAKE_CURRENT_SOURCE_DIR}/DataFiles/xtp_integration_tests)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  add_test(NAME integration_Run_xtp_map COMMAND xtp_map -t MD_FILES/topol.tpr -c MD_FILES/conf.gro -s system.xml -f state_map.hdf5 WORKING_DIRECTORY ${RUNPATH})
  if(HAS_HDF5_COMPARE)
    add_test(NAME integration_Compare_xtp_map_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_hdf5> --ignore-attr XTPVersion ${EXTERNAL_BOND_IGNORE_FIELDS} --atol 1e-12 --rtol 1e-8 ${REFPATH}/state_map.hdf5 ${RUNPATH}/state_map.hdf5 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_map_output PROPERTIES DEPENDS integration_Run_xtp_map)
  else()
    message(STATUS "Skipping HDF5 comparison test for integration_Run_xtp_map (votca_compare_hdf5 not found)")
  endif()

  # xtp_run -e mapchecker
  set(VOTCASHARE_DIR ${XTP_SOURCE_DIR}/share)
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_run_mapchecker)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/mapchecker.xml ${RUNPATH}/mapchecker.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/state_map.hdf5 ${RUNPATH}/state.hdf5)
  add_test(NAME integration_Run_xtp_run_mapchecker COMMAND xtp_run -e mapchecker -o mapchecker.xml -f state.hdf5 -s 0 WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_run_mapchecker PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  add_test(NAME integration_Compare_xtp_run_mapchecker COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_pdb> ${REFPATH}/qm_segments_n_step_0.pdb ${RUNPATH}/qm_segments_n_step_0.pdb  --ignore-serial --ignore-occupancy --ignore-bfactor  WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Compare_xtp_run_mapchecker PROPERTIES DEPENDS integration_Run_xtp_run_mapchecker)

  # xtp_run -e neighborlist
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_run_neighborlist)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/neighborlist.xml ${RUNPATH}/neighborlist.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_map.hdf5 ${RUNPATH}/state.hdf5)
  add_test(NAME integration_Run_xtp_run_neighborlist COMMAND xtp_run -e neighborlist -o neighborlist.xml -f state.hdf5  WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_run_neighborlist PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  if(HAS_HDF5_COMPARE)
    add_test(NAME integration_Compare_xtp_run_neighborlist_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_hdf5> --ignore-attr XTPVersion ${EXTERNAL_BOND_IGNORE_FIELDS} --atol 1e-8 --rtol 1e-6 ${REFPATH}/state_neighborlist.hdf5 ${RUNPATH}/state.hdf5 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_run_neighborlist_output PROPERTIES DEPENDS integration_Run_xtp_run_neighborlist)
  else()
    message(STATUS "Skipping HDF5 comparison test for integration_Run_xtp_run_neighborlist (votca_compare_hdf5 not found)")
  endif()

  # xtp_run -e einternal
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_run_einternal)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_neighborlist.hdf5 ${RUNPATH}/state.hdf5)
  add_test(NAME integration_Run_xtp_run_einternal COMMAND xtp_run -e einternal -c energies_file=system.xml -f state.hdf5 WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_run_einternal PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  if(HAS_HDF5_COMPARE)
    add_test(NAME integration_Compare_xtp_run_einternal_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_hdf5> --ignore-attr XTPVersion ${EXTERNAL_BOND_IGNORE_FIELDS} --atol 1e-12 --rtol 1e-8 ${REFPATH}/state_einternal.hdf5 ${RUNPATH}/state.hdf5 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_run_einternal_output PROPERTIES DEPENDS integration_Run_xtp_run_einternal)
  else()
    message(STATUS "Skipping HDF5 comparison test for integration_Run_xtp_run_einternal (votca_compare_hdf5 not found)")
  endif()

  # xtp_parallel -e qmmm (MM only) -j write
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_qmmm_write)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_einternal.hdf5 ${RUNPATH}/state.hdf5)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/qmmm_mm.xml ${RUNPATH}/qmmm_mm.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  add_test(NAME integration_Run_xtp_parallel_qmmm_write COMMAND xtp_parallel -e qmmm -o qmmm_mm.xml -f state.hdf5 -x 1 -t 1 -j write WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_qmmm_write PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_qmmm_write_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/qmmm_mm_write.jobs ${RUNPATH}/qmmm_mm.jobs --atol 1e-12 --rtol 1e-8 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_qmmm_write_output PROPERTIES DEPENDS integration_Run_xtp_parallel_qmmm_write)
  else()
    message(STATUS "Skipping XML comparison test for integration_Run_xtp_parallel_qmmm_write (votca_compare_xml not found)")
  endif()

  # xtp_parallel -e qmmm (MM only) -j run
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_qmmm_run)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_einternal.hdf5 ${RUNPATH}/state.hdf5)
  # -j run marks the jobs COMPLETE in place: restore the job file before
  # every run, not once at configure time, so the test can be rerun.
  add_test(NAME integration_Setup_xtp_parallel_qmmm_run_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/qmmm_mm.jobs ${RUNPATH}/qmmm_mm.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_qmmm_run_jobs PROPERTIES FIXTURES_SETUP qmmm_run_jobs)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/qmmm_mm.xml ${RUNPATH}/qmmm_mm.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  add_test(NAME integration_Run_xtp_parallel_qmmm_run COMMAND xtp_parallel -e qmmm -o qmmm_mm.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_qmmm_run PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED qmmm_run_jobs)
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_qmmm_run_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/qmmm_mm_run.jobs ${RUNPATH}/qmmm_mm.jobs --ignore-tag Compute_Time --ignore-tag host --ignore-tag time --atol 1e-12 --rtol 1e-8 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_qmmm_run_output PROPERTIES DEPENDS integration_Run_xtp_parallel_qmmm_run)
  else()
    message(STATUS "Skipping XML comparison test for integration_Run_xtp_parallel_qmmm_run (votca_compare_xml not found)")
  endif()

  # xtp_parallel -e qmmm with TDDFT excitations (excitations tddft): S1 of
  # the QM region in the iterative loop, the polar regions polarized by its
  # unrelaxed density
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_qmmm_tddft)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_einternal.hdf5 ${RUNPATH}/state.hdf5)
  add_test(NAME integration_Setup_xtp_parallel_qmmm_tddft_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/qmmm_tddft.jobs ${RUNPATH}/qmmm_tddft.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_qmmm_tddft_jobs PROPERTIES FIXTURES_SETUP qmmm_tddft_jobs)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/qmmm_tddft.xml ${RUNPATH}/qmmm_tddft.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  add_test(NAME integration_Run_xtp_parallel_qmmm_tddft COMMAND xtp_parallel -e qmmm -o qmmm_tddft.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_qmmm_tddft PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED qmmm_tddft_jobs TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_qmmm_tddft_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/qmmm_tddft_run.jobs ${RUNPATH}/qmmm_tddft.jobs --ignore-tag Compute_Time --ignore-tag host --ignore-tag time --ignore-tag Iterations --atol 1e-5 --rtol 1e-6 --tag-tol E_total:1e-6:2e-3 --tag-tol E_tot:1e-6:2e-3 --tag-tol E_static:1e-6:1e-4 --tag-tol E_polar:1e-6:1e-4 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_qmmm_tddft_output PROPERTIES DEPENDS integration_Run_xtp_parallel_qmmm_tddft)
  else()
    message(STATUS "Skipping XML comparison test for integration_Run_xtp_parallel_qmmm_tddft (votca_compare_xml not found)")
  endif()

  # xtp_parallel -e qmmm, embedded GW-BSE: ground-state QM/MM loop, then one
  # GW-BSE run screened by an explicit Thole region and an alpha/epsilon
  # shell (environment_screening). The tolerance on E_total/E_tot covers
  # the BSE eigenvalue scatter across platforms (as in the dftgwbse tests)
  # and is still 20x below the environment's K_reac contribution to S1.
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_qmmm_screened)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_einternal.hdf5 ${RUNPATH}/state.hdf5)
  # -j run marks the jobs COMPLETE in place: restore the job file before
  # every run, not once at configure time, so the test can be rerun.
  add_test(NAME integration_Setup_xtp_parallel_qmmm_screened_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/qmmm_screened.jobs ${RUNPATH}/qmmm_screened.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_qmmm_screened_jobs PROPERTIES FIXTURES_SETUP qmmm_screened_jobs)
  xtp_qmmm_force_options(${REFPATH} ${RUNPATH} qmmm_screened.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  add_test(NAME integration_Run_xtp_parallel_qmmm_screened COMMAND xtp_parallel -e qmmm -o qmmm_screened.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
  # Same budget problem as unit_test_podcoupling above: on the Debug CI
  # build the four ground-state QM/MM iterations alone (each a full SCF
  # from the atomic guess, ~4-6 min at -O0) take ~25 min, before the
  # screened GW-BSE run, so CTest's default 1500 sec is not enough. The
  # iterations converge normally; nothing hangs.
  set_tests_properties(integration_Run_xtp_parallel_qmmm_screened PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED qmmm_screened_jobs TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_qmmm_screened_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/qmmm_screened_run.jobs ${RUNPATH}/qmmm_screened.jobs ${XTP_QMMM_NOFORCE_IGNORE} --ignore-tag Compute_Time --ignore-tag host --ignore-tag time --atol 1e-5 --rtol 1e-6 --tag-tol atom:1e-3:1e-5 --tag-tol E_total:1e-6:2e-3 --tag-tol E_tot:1e-6:2e-3 --tag-tol E_ground:1e-6:2e-3 --tag-tol h:1e-6:2e-3 --tag-tol e:1e-6:2e-3 --tag-tol s:1e-6:2e-3 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_qmmm_screened_output PROPERTIES DEPENDS integration_Run_xtp_parallel_qmmm_screened)
  else()
    message(STATUS "Skipping XML comparison test for integration_Run_xtp_parallel_qmmm_screened (votca_compare_xml not found)")
  endif()

  # xtp_parallel -e qmmm, embedded UKS GW-BSE: the methane cation
  # (dftpackage charge 1, spin 2) as the open-shell reference of an xu1
  # state, otherwise as qmmm_screened. The QM/MM loop converges the ion's
  # ground state; one screened UKS GW-BSE run on top.
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_qmmm_screened_xu)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_einternal.hdf5 ${RUNPATH}/state.hdf5)
  add_test(NAME integration_Setup_xtp_parallel_qmmm_screened_xu_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/qmmm_screened_xu.jobs ${RUNPATH}/qmmm_screened_xu.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_qmmm_screened_xu_jobs PROPERTIES FIXTURES_SETUP qmmm_screened_xu_jobs)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/qmmm_screened_xu.xml ${RUNPATH}/qmmm_screened_xu.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  add_test(NAME integration_Run_xtp_parallel_qmmm_screened_xu COMMAND xtp_parallel -e qmmm -o qmmm_screened_xu.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_qmmm_screened_xu PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED qmmm_screened_xu_jobs TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_qmmm_screened_xu_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/qmmm_screened_xu_run.jobs ${RUNPATH}/qmmm_screened_xu.jobs --ignore-tag Compute_Time --ignore-tag host --ignore-tag time --atol 1e-5 --rtol 1e-6 --tag-tol E_total:1e-6:2e-3 --tag-tol E_tot:1e-6:2e-3 --tag-tol E_ground:1e-6:2e-3 --tag-tol xu:1e-6:2e-3 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_qmmm_screened_xu_output PROPERTIES DEPENDS integration_Run_xtp_parallel_qmmm_screened_xu)
  endif()

  # qmmm_screened_xu with the pole form of Sigma_c and QSGW (from G0W0):
  # the environment's reaction field through the dressed integrals into the
  # full RPA (exact) and into the projected one (prpa). The projection uses
  # the full transition space here (5 poles, tol 1e-7), so both tests have
  # the same reference energy (xu 8.684074 eV); with the default tol 1e-3
  # prpa differs by 15 meV on this 112-transition system.
  foreach(_v qsgw prpa)
    set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_qmmm_screened_xu_${_v})
    file(MAKE_DIRECTORY ${RUNPATH})
    execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
    execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_einternal.hdf5 ${RUNPATH}/state.hdf5)
    add_test(NAME integration_Setup_xtp_parallel_qmmm_screened_xu_${_v}_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/qmmm_screened_xu_${_v}.jobs ${RUNPATH}/qmmm_screened_xu_${_v}.jobs)
    set_tests_properties(integration_Setup_xtp_parallel_qmmm_screened_xu_${_v}_jobs PROPERTIES FIXTURES_SETUP qmmm_screened_xu_${_v}_jobs)
    execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/qmmm_screened_xu_${_v}.xml ${RUNPATH}/qmmm_screened_xu_${_v}.xml)
    execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
    execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
    execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
    add_test(NAME integration_Run_xtp_parallel_qmmm_screened_xu_${_v} COMMAND xtp_parallel -e qmmm -o qmmm_screened_xu_${_v}.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Run_xtp_parallel_qmmm_screened_xu_${_v} PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED qmmm_screened_xu_${_v}_jobs TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})
    if(HAS_XML_COMPARE)
      add_test(NAME integration_Compare_xtp_parallel_qmmm_screened_xu_${_v}_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/qmmm_screened_xu_${_v}_run.jobs ${RUNPATH}/qmmm_screened_xu_${_v}.jobs --ignore-tag Compute_Time --ignore-tag host --ignore-tag time --atol 1e-5 --rtol 1e-6 --tag-tol E_total:1e-6:2e-3 --tag-tol E_tot:1e-6:2e-3 --tag-tol E_ground:1e-6:2e-3 --tag-tol xu:1e-6:2e-3 WORKING_DIRECTORY ${RUNPATH})
      set_tests_properties(integration_Compare_xtp_parallel_qmmm_screened_xu_${_v}_output PROPERTIES DEPENDS integration_Run_xtp_parallel_qmmm_screened_xu_${_v})
    endif()
  endforeach()

  # The same environment for QP levels of one spin of the methane cation:
  # pqpa4 (alpha HOMO: ionization energy of the ion) and pqpb4 (beta LUMO:
  # minus its electron affinity), reported as screened site energy qp.
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_qmmm_screened_ionqp)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_einternal.hdf5 ${RUNPATH}/state.hdf5)
  add_test(NAME integration_Setup_xtp_parallel_qmmm_screened_ionqp_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/qmmm_screened_ionqp.jobs ${RUNPATH}/qmmm_screened_ionqp.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_qmmm_screened_ionqp_jobs PROPERTIES FIXTURES_SETUP qmmm_screened_ionqp_jobs)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/qmmm_screened_ionqp.xml ${RUNPATH}/qmmm_screened_ionqp.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  add_test(NAME integration_Run_xtp_parallel_qmmm_screened_ionqp COMMAND xtp_parallel -e qmmm -o qmmm_screened_ionqp.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_qmmm_screened_ionqp PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED qmmm_screened_ionqp_jobs TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_qmmm_screened_ionqp_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/qmmm_screened_ionqp_run.jobs ${RUNPATH}/qmmm_screened_ionqp.jobs --ignore-tag Compute_Time --ignore-tag host --ignore-tag time --atol 1e-5 --rtol 1e-6 --tag-tol E_total:1e-6:2e-3 --tag-tol E_tot:1e-6:2e-3 --tag-tol E_ground:1e-6:2e-3 --tag-tol qp:1e-6:2e-3 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_qmmm_screened_ionqp_output PROPERTIES DEPENDS integration_Run_xtp_parallel_qmmm_screened_ionqp)
  endif()

  # xtp_parallel -e qmmm, iterative embedded GW-BSE (S1 of methane against
  # two Thole regions) with qmregion.relaxed_density: the polar regions see
  # the relaxed S1 density (orbital and G0W0-correction response) instead
  # of the unrelaxed one, and the S1 forces on the QM atoms at the converged
  # environment (compute_forces). Same tolerances as the screened test.
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_qmmm_relaxed)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_einternal.hdf5 ${RUNPATH}/state.hdf5)
  add_test(NAME integration_Setup_xtp_parallel_qmmm_relaxed_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/qmmm_relaxed.jobs ${RUNPATH}/qmmm_relaxed.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_qmmm_relaxed_jobs PROPERTIES FIXTURES_SETUP qmmm_relaxed_jobs)
  xtp_qmmm_force_options(${REFPATH} ${RUNPATH} qmmm_relaxed.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  add_test(NAME integration_Run_xtp_parallel_qmmm_relaxed COMMAND xtp_parallel -e qmmm -o qmmm_relaxed.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_qmmm_relaxed PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED qmmm_relaxed_jobs TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_qmmm_relaxed_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/qmmm_relaxed_run.jobs ${RUNPATH}/qmmm_relaxed.jobs ${XTP_QMMM_NOFORCE_IGNORE} --ignore-tag Compute_Time --ignore-tag host --ignore-tag time --atol 1e-5 --rtol 1e-6 --tag-tol E_total:1e-6:2e-3 --tag-tol E_tot:1e-6:2e-3 --tag-tol E_polar:1e-6:2e-3 --tag-tol E_static:1e-6:2e-3 --tag-tol atom:1e-3:1e-5 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_qmmm_relaxed_output PROPERTIES DEPENDS integration_Run_xtp_parallel_qmmm_relaxed)
  else()
    message(STATUS "Skipping XML comparison test for integration_Run_xtp_parallel_qmmm_relaxed (votca_compare_xml not found)")
  endif()

  # xtp_parallel -e qmmm -j run: S1 with the polar regions converged against
  # the ground state (qmregion.environment_polarization ground) and its
  # forces, which include the response of the environment through the
  # ground state (checked against finite differences, see the docs)
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_qmmm_ground)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_einternal.hdf5 ${RUNPATH}/state.hdf5)
  add_test(NAME integration_Setup_xtp_parallel_qmmm_ground_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/qmmm_ground.jobs ${RUNPATH}/qmmm_ground.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_qmmm_ground_jobs PROPERTIES FIXTURES_SETUP qmmm_ground_jobs)
  xtp_qmmm_force_options(${REFPATH} ${RUNPATH} qmmm_ground.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  add_test(NAME integration_Run_xtp_parallel_qmmm_ground COMMAND xtp_parallel -e qmmm -o qmmm_ground.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_qmmm_ground PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED qmmm_ground_jobs TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_qmmm_ground_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/qmmm_ground_run.jobs ${RUNPATH}/qmmm_ground.jobs ${XTP_QMMM_NOFORCE_IGNORE} --ignore-tag Compute_Time --ignore-tag host --ignore-tag time --atol 1e-5 --rtol 1e-6 --tag-tol E_total:1e-6:2e-3 --tag-tol E_tot:1e-6:2e-3 --tag-tol E_polar:1e-6:2e-3 --tag-tol E_static:1e-6:2e-3 --tag-tol atom:1e-3:1e-5 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_qmmm_ground_output PROPERTIES DEPENDS integration_Run_xtp_parallel_qmmm_ground)
  else()
    message(STATUS "Skipping XML comparison test for integration_Run_xtp_parallel_qmmm_ground (votca_compare_xml not found)")
  endif()

  # the same with charge-response segments (methane model fitted with crfit,
  # PBE/3-21G: MP_FILES/Methane_n.crm, system_cr.xml)
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_qmmm_ground_cr)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system_cr.xml ${RUNPATH}/system_cr.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_einternal.hdf5 ${RUNPATH}/state.hdf5)
  add_test(NAME integration_Setup_xtp_parallel_qmmm_ground_cr_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/qmmm_ground_cr.jobs ${RUNPATH}/qmmm_ground_cr.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_qmmm_ground_cr_jobs PROPERTIES FIXTURES_SETUP qmmm_ground_cr_jobs)
  xtp_qmmm_force_options(${REFPATH} ${RUNPATH} qmmm_ground_cr.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  add_test(NAME integration_Run_xtp_parallel_qmmm_ground_cr COMMAND xtp_parallel -e qmmm -o qmmm_ground_cr.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_qmmm_ground_cr PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED qmmm_ground_cr_jobs TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_qmmm_ground_cr_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/qmmm_ground_cr_run.jobs ${RUNPATH}/qmmm_ground_cr.jobs ${XTP_QMMM_NOFORCE_IGNORE} --ignore-tag Compute_Time --ignore-tag host --ignore-tag time --atol 1e-5 --rtol 1e-6 --tag-tol E_total:1e-6:2e-3 --tag-tol E_tot:1e-6:2e-3 --tag-tol E_polar:1e-6:2e-3 --tag-tol E_static:1e-6:2e-3 --tag-tol atom:1e-3:1e-5 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_qmmm_ground_cr_output PROPERTIES DEPENDS integration_Run_xtp_parallel_qmmm_ground_cr)
  else()
    message(STATUS "Skipping XML comparison test for integration_Run_xtp_parallel_qmmm_ground_cr (votca_compare_xml not found)")
  endif()

  # xtp_parallel -e qmmm -j run, one step of a geometry optimization: the
  # QM atoms at the geometry the qmmm_relaxed run wrote (qmregion geometry,
  # job frame, instead of the segment mapping) and its final orbitals as the
  # first guess (qmregion guess). Same geometry, so the energies and forces
  # of the qmmm_relaxed reference must come out again.
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_qmmm_geometry)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_einternal.hdf5 ${RUNPATH}/state.hdf5)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/qmmm_geometry.xml ${RUNPATH}/qmmm_geometry.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  add_test(NAME integration_Setup_xtp_parallel_qmmm_geometry_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/qmmm_relaxed.jobs ${RUNPATH}/qmmm_geometry.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_qmmm_geometry_jobs PROPERTIES FIXTURES_SETUP qmmm_geometry_jobs)
  add_test(NAME integration_Setup_xtp_parallel_qmmm_geometry_input COMMAND ${Python_EXECUTABLE} ${REFPATH}/qmmm_geometry_setup.py ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_qmmm_relaxed ${RUNPATH})
  set_tests_properties(integration_Setup_xtp_parallel_qmmm_geometry_input PROPERTIES DEPENDS integration_Run_xtp_parallel_qmmm_relaxed FIXTURES_SETUP qmmm_geometry_input)
  add_test(NAME integration_Run_xtp_parallel_qmmm_geometry COMMAND xtp_parallel -e qmmm -o qmmm_geometry.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_qmmm_geometry PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED "qmmm_geometry_jobs;qmmm_geometry_input" TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_qmmm_geometry_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/qmmm_relaxed_run.jobs ${RUNPATH}/qmmm_geometry.jobs --ignore-tag Compute_Time --ignore-tag host --ignore-tag time --atol 1e-5 --rtol 1e-6 --tag-tol E_total:1e-6:2e-3 --tag-tol E_tot:1e-6:2e-3 --tag-tol E_polar:1e-6:2e-3 --tag-tol E_static:1e-6:2e-3 --tag-tol atom:1e-3:1e-5 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_qmmm_geometry_output PROPERTIES DEPENDS integration_Run_xtp_parallel_qmmm_geometry)
  else()
    message(STATUS "Skipping XML comparison test for integration_Run_xtp_parallel_qmmm_geometry (votca_compare_xml not found)")
  endif()

  # Ewald background (ewaldbackground on the periodic test system) and the S1
  # forces of the QM region in it (qmmm with an ewaldregion,
  # compute_forces): the Ewald terms of the forces through QMRegion, the
  # potential at the nuclei and on the grid, for the DFT and the BSE
  # gradient. Checked once against finite differences of the total energy
  # (ground state 2e-5, Ewald part alone 5e-5).
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_qmmm_ewald)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_einternal.hdf5 ${RUNPATH}/state.hdf5)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/ewaldbackground.xml ${RUNPATH}/ewaldbackground.xml)
  xtp_qmmm_force_options(${REFPATH} ${RUNPATH} qmmm_ewald.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  add_test(NAME integration_Setup_xtp_parallel_qmmm_ewald_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/qmmm_ewald.jobs ${RUNPATH}/qmmm_ewald.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_qmmm_ewald_jobs PROPERTIES FIXTURES_SETUP qmmm_ewald_jobs)
  add_test(NAME integration_Run_xtp_run_ewaldbackground COMMAND xtp_run -e ewaldbackground -o ewaldbackground.xml -f state.hdf5 -t 0 WORKING_DIRECTORY ${RUNPATH})
  # Single-threaded in a Debug build (CI) this takes ~1.5 h (permanent field
  # ~15 min, 16 PCG iterations of ~4 min), hence three times the long timeout.
  math(EXPR VOTCA_EWALD_BACKGROUND_TIMEOUT "3 * ${VOTCA_LONG_TEST_TIMEOUT}")
  set_tests_properties(integration_Run_xtp_run_ewaldbackground PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_SETUP qmmm_ewald_background TIMEOUT ${VOTCA_EWALD_BACKGROUND_TIMEOUT})
  add_test(NAME integration_Run_xtp_parallel_qmmm_ewald COMMAND xtp_parallel -e qmmm -o qmmm_ewald.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_qmmm_ewald PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED "qmmm_ewald_jobs;qmmm_ewald_background" TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_qmmm_ewald_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/qmmm_ewald_run.jobs ${RUNPATH}/qmmm_ewald.jobs ${XTP_QMMM_NOFORCE_IGNORE} --ignore-tag Compute_Time --ignore-tag host --ignore-tag time --atol 1e-5 --rtol 1e-6 --tag-tol E_total:1e-6:2e-3 --tag-tol E_tot:1e-6:2e-3 --tag-tol atom:1e-3:1e-5 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_qmmm_ewald_output PROPERTIES DEPENDS integration_Run_xtp_parallel_qmmm_ewald)
  else()
    message(STATUS "Skipping XML comparison test for integration_Run_xtp_parallel_qmmm_ewald (votca_compare_xml not found)")
  endif()

  # The same for the methane cation (charge 1, spin 2) in state xu1: the
  # polar regions see the relaxed UKS exciton density (UKS Z-vector and
  # response of the evGW corrections).
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_qmmm_relaxed_xu)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_einternal.hdf5 ${RUNPATH}/state.hdf5)
  add_test(NAME integration_Setup_xtp_parallel_qmmm_relaxed_xu_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/qmmm_relaxed_xu.jobs ${RUNPATH}/qmmm_relaxed_xu.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_qmmm_relaxed_xu_jobs PROPERTIES FIXTURES_SETUP qmmm_relaxed_xu_jobs)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/qmmm_relaxed_xu.xml ${RUNPATH}/qmmm_relaxed_xu.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  add_test(NAME integration_Run_xtp_parallel_qmmm_relaxed_xu COMMAND xtp_parallel -e qmmm -o qmmm_relaxed_xu.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_qmmm_relaxed_xu PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED qmmm_relaxed_xu_jobs TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_qmmm_relaxed_xu_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/qmmm_relaxed_xu_run.jobs ${RUNPATH}/qmmm_relaxed_xu.jobs --ignore-tag Compute_Time --ignore-tag host --ignore-tag time --atol 1e-5 --rtol 1e-6 --tag-tol E_total:1e-6:2e-3 --tag-tol E_tot:1e-6:2e-3 --tag-tol E_polar:1e-6:2e-3 --tag-tol E_static:1e-6:2e-3 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_qmmm_relaxed_xu_output PROPERTIES DEPENDS integration_Run_xtp_parallel_qmmm_relaxed_xu)
  else()
    message(STATUS "Skipping XML comparison test for integration_Run_xtp_parallel_qmmm_relaxed_xu (votca_compare_xml not found)")
  endif()

  # The methane cation in the QP state pqpa4 (alpha HOMO removed: the
  # dication): the polar regions see the relaxed density of the ion state
  # (UKS Z-vector and response of the G0W0 corrections). One job only, the
  # beta levels go through the same code (qmmm_screened_ionqp has both).
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_qmmm_relaxed_ionqp)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_einternal.hdf5 ${RUNPATH}/state.hdf5)
  add_test(NAME integration_Setup_xtp_parallel_qmmm_relaxed_ionqp_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/qmmm_relaxed_ionqp.jobs ${RUNPATH}/qmmm_relaxed_ionqp.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_qmmm_relaxed_ionqp_jobs PROPERTIES FIXTURES_SETUP qmmm_relaxed_ionqp_jobs)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/qmmm_relaxed_ionqp.xml ${RUNPATH}/qmmm_relaxed_ionqp.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  add_test(NAME integration_Run_xtp_parallel_qmmm_relaxed_ionqp COMMAND xtp_parallel -e qmmm -o qmmm_relaxed_ionqp.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_qmmm_relaxed_ionqp PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED qmmm_relaxed_ionqp_jobs TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_qmmm_relaxed_ionqp_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/qmmm_relaxed_ionqp_run.jobs ${RUNPATH}/qmmm_relaxed_ionqp.jobs --ignore-tag Compute_Time --ignore-tag host --ignore-tag time --atol 1e-5 --rtol 1e-6 --tag-tol E_total:1e-6:2e-3 --tag-tol E_tot:1e-6:2e-3 --tag-tol E_polar:1e-6:2e-3 --tag-tol E_static:1e-6:2e-3 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_qmmm_relaxed_ionqp_output PROPERTIES DEPENDS integration_Run_xtp_parallel_qmmm_relaxed_ionqp)
  else()
    message(STATUS "Skipping XML comparison test for integration_Run_xtp_parallel_qmmm_relaxed_ionqp (votca_compare_xml not found)")
  endif()

  # xtp_parallel -e qmmm (MM only) -j read
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_qmmm_read)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_einternal.hdf5 ${RUNPATH}/state.hdf5)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/qmmm_mm.xml ${RUNPATH}/qmmm_mm.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/qmmm_mm_run.jobs ${RUNPATH}/qmmm_mm.jobs)
  add_test(NAME integration_Run_xtp_parallel_qmmm_read COMMAND xtp_parallel -e qmmm -o qmmm_mm.xml -f state.hdf5 -x 1 -t 1 -j read WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_qmmm_read PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  if(HAS_HDF5_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_qmmm_read_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_hdf5> --ignore-attr XTPVersion ${EXTERNAL_BOND_IGNORE_FIELDS} --atol 1e-12 --rtol 1e-8 ${REFPATH}/state_qmmm.hdf5 ${RUNPATH}/state.hdf5 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_qmmm_read_output PROPERTIES DEPENDS integration_Run_xtp_parallel_qmmm_read)
  else()
    message(STATUS "Skipping HDF5 comparison test for integration_Run_xtp_parallel_qmmm_read (votca_compare_hdf5 not found)")
  endif()

  # xtp_parallel -e eqm -j write
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_eqm_write)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_qmmm.hdf5 ${RUNPATH}/state.hdf5)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/eqm.xml ${RUNPATH}/eqm.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  add_test(NAME integration_Run_xtp_parallel_eqm_write COMMAND xtp_parallel -e eqm -o eqm.xml -f state.hdf5 -x 1 -t 1 -j write WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_eqm_write PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_eqm_write_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/eqm_write.jobs ${RUNPATH}/eqm.jobs --atol 1e-12 --rtol 1e-8 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_eqm_write_output PROPERTIES DEPENDS integration_Run_xtp_parallel_eqm_write)
  else()
    message(STATUS "Skipping XML comparison test for integration_Run_xtp_parallel_eqm_write (votca_compare_xml not found)")
  endif()

  # xtp_parallel -e eqm -j run
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_eqm_run)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_qmmm.hdf5 ${RUNPATH}/state.hdf5)
  # -j run marks the jobs COMPLETE in place: restore the job file before
  # every run, not once at configure time, so the test can be rerun.
  add_test(NAME integration_Setup_xtp_parallel_eqm_run_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/eqm_run.in ${RUNPATH}/eqm.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_eqm_run_jobs PROPERTIES FIXTURES_SETUP eqm_run_jobs)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/eqm.xml ${RUNPATH}/eqm.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy_directory ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  add_test(NAME integration_Run_xtp_parallel_eqm_run COMMAND xtp_parallel -e eqm -o eqm.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_eqm_run PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED eqm_run_jobs)
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_eqm_run_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/eqm_run.jobs ${RUNPATH}/eqm.jobs   --ignore-tag Compute_Time --ignore-tag host --ignore-tag time --rtol 1e-8 --atol 1e-12 --tag-tol qp_energy:1e-06:1.5e-04 --tag-tol gw_energy:1e-06:1e-03 --tag-tol dft_energy:2e-7:5e-6 --tag-tol omega:2e-7:5e-6 --signflip-tag Trdipole WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_eqm_run_output PROPERTIES DEPENDS integration_Run_xtp_parallel_eqm_run)
  else()
    message(STATUS "Skipping XML comparison test for integration_Run_xtp_parallel_eqm_run (votca_compare_xml not found)")
  endif()
  if(HAS_HDF5_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_eqm_run_output2 COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_hdf5> --ignore-attr XTPVersion --ignore-attr version --ignore-attr is_qsgw --ignore-attr useTDA --ignore-path /QMdata/forces ${EXTERNAL_BOND_IGNORE_FIELDS} --atol 1e-6 --rtol 1e-7 --path-tol /QMdata/QPdiag/eigenvalues:1e-06:1e-04 --path-tol /QMdata/QPpert_energies:1e-06:1e-04 --td-atol 1e-3 ${REFPATH}/OR_FILES/molecules/frame_0/molecule_0.orb ${RUNPATH}/OR_FILES/molecules/frame_0/molecule_0.orb WORKING_DIRECTORY ${RUNPATH})
    add_test(NAME integration_Compare_xtp_parallel_eqm_run_output3 COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_hdf5> --ignore-attr XTPVersion --ignore-attr version --ignore-attr is_qsgw --ignore-attr useTDA --ignore-path /QMdata/forces ${EXTERNAL_BOND_IGNORE_FIELDS} --atol 1e-6 --rtol 1e-7 --path-tol /QMdata/QPdiag/eigenvalues:1e-06:1e-04 --path-tol /QMdata/QPpert_energies:1e-06:1e-04 --td-atol 1e-3 ${REFPATH}/OR_FILES/molecules/frame_0/molecule_1.orb ${RUNPATH}/OR_FILES/molecules/frame_0/molecule_1.orb WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_eqm_run_output2 PROPERTIES DEPENDS integration_Run_xtp_parallel_eqm_run)
    set_tests_properties(integration_Compare_xtp_parallel_eqm_run_output3 PROPERTIES DEPENDS integration_Run_xtp_parallel_eqm_run)
  else()
    message(STATUS "Skipping HDF5 comparison test for integration_Run_xtp_parallel_eqm_run (votca_compare_hdf5 not found)")
  endif()

  # xtp_parallel -e iqm -j write
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_iqm_write)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_qmmm.hdf5 ${RUNPATH}/state.hdf5)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/iqm.xml ${RUNPATH}/iqm.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MP_FILES ${RUNPATH}/MP_FILES)
  add_test(NAME integration_Run_xtp_parallel_iqm_write COMMAND xtp_parallel -e iqm -o iqm.xml -f state.hdf5 -x 1 -t 1 -j write WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_iqm_write PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_iqm_write_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/iqm_write.jobs ${RUNPATH}/iqm.jobs --atol 1e-12 --rtol 1e-8 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_iqm_write_output PROPERTIES DEPENDS integration_Run_xtp_parallel_iqm_write)
  else()
    message(STATUS "Skipping XML comparison test for integration_Run_xtp_parallel_iqm_write (votca_compare_xml not found)")
  endif()


  # xtp_parallel -e iqm -j run
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_iqm_run)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_qmmm.hdf5 ${RUNPATH}/state.hdf5)
  # -j run marks the jobs COMPLETE in place: restore the job file before
  # every run, not once at configure time, so the test can be rerun.
  add_test(NAME integration_Setup_xtp_parallel_iqm_run_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/iqm_run.in ${RUNPATH}/iqm.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_iqm_run_jobs PROPERTIES FIXTURES_SETUP iqm_run_jobs)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/iqm.xml ${RUNPATH}/iqm.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy_directory ${REFPATH}/OR_FILES ${RUNPATH}/OR_FILES)
  add_test(NAME integration_Run_xtp_parallel_iqm_run COMMAND xtp_parallel -e iqm -o iqm.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_iqm_run PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED iqm_run_jobs)
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_iqm_run_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/iqm_run.jobs ${RUNPATH}/iqm.jobs  --ignore-tag Compute_Time --ignore-tag host --ignore-tag time --rtol 1e-5 --atol 1e-6 --signflip-tag Trdipole --tag-tol coupling:1e-5:1e-3 --signflip-attr j --signflip-attr j_diag --signflip-attr j_pert WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_iqm_run_output PROPERTIES DEPENDS integration_Run_xtp_parallel_iqm_run)
  else()
    message(STATUS "Skipping XML comparison test for integration_Run_xtp_parallel_iqm_run (votca_compare_xml not found)")
  endif()

  # xtp_parallel -e iqm -j read
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_iqm_read)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_qmmm.hdf5 ${RUNPATH}/state.hdf5)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/iqm_run.jobs ${RUNPATH}/iqm.jobs)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/iqm.xml ${RUNPATH}/iqm.xml)
  add_test(NAME integration_Run_xtp_parallel_iqm_read COMMAND xtp_parallel -e iqm -o iqm.xml -f state.hdf5 -x 1 -t 1 -j read WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_iqm_read PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  if(HAS_HDF5_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_iqm_read_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_hdf5> --ignore-attr XTPVersion ${EXTERNAL_BOND_IGNORE_FIELDS} --atol 1e-6 --rtol 1e-7  --td-atol 3e-6 ${REFPATH}/state_iqm.hdf5 ${RUNPATH}/state.hdf5 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_iqm_read_output PROPERTIES DEPENDS integration_Run_xtp_parallel_iqm_read)
  else()
    message(STATUS "Skipping HDF5 comparison test for integration_Run_xtp_parallel_iqm_read (votca_compare_hdf5 not found)")
  endif()

  # xtp_tools -e dftgwbse neutral water
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_neutral_tda)
  file(MAKE_DIRECTORY ${RUNPATH})
  set(REFPATH ${CMAKE_CURRENT_SOURCE_DIR}/DataFiles/xtp_tools_integration_tests)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/molecule.xyz ${RUNPATH}/molecule_neutral_tda.xyz)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/dftgwbse_neutral_tda.xml ${RUNPATH}/dftgwbse_neutral_tda.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/3-21G.xml ${RUNPATH}/3-21G.xml)
  add_test(NAME integration_Run_xtp_tools_dftgwbse_neutral_tda COMMAND xtp_tools -e dftgwbse -o dftgwbse_neutral_tda.xml WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_tools_dftgwbse_neutral_tda PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  if(HAS_HDF5_COMPARE)
    add_test(NAME integration_Compare_xtp_tools_dftgwbse_neutral_tda_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_hdf5> --ignore-attr XTPVersion --ignore-attr version --ignore-attr is_qsgw --ignore-path /QMdata/forces --ignore-path /QMdata/BSE_singlet_dynamic_change --ignore-path /QMdata/BSE_singlet_dynamic_iterations ${EXTERNAL_BOND_IGNORE_FIELDS} --atol 1e-6 --rtol 1e-7 --path-tol /QMdata/QPdiag/eigenvalues:1e-06:1e-05 --path-tol /QMdata/BSE_singlet_dynamic:1e-06:1e-04 --path-tol /QMdata/BSE_singlet/eigenvalues:1e-06:1e-04 --path-tol /QMdata/QPpert_energies:1e-06:1e-05 --td-atol 1e-4 ${REFPATH}/molecule_neutral_tda.orb ${RUNPATH}/molecule_neutral_tda.orb WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_tools_dftgwbse_neutral_tda_output PROPERTIES DEPENDS integration_Run_xtp_tools_dftgwbse_neutral_tda)
  else()
    message(STATUS "Skipping HDF5 comparison test for integration_Run_xtp_tools_dftgwbse_neutral_tda (votca_compare_hdf5 not found)")
  endif()
 
  # xtp_tools -e dftgwbse neutral water
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_neutral)
  file(MAKE_DIRECTORY ${RUNPATH})
  set(REFPATH ${CMAKE_CURRENT_SOURCE_DIR}/DataFiles/xtp_tools_integration_tests)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/molecule.xyz ${RUNPATH}/molecule_neutral.xyz)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/dftgwbse_neutral.xml ${RUNPATH}/dftgwbse_neutral.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/3-21G.xml ${RUNPATH}/3-21G.xml)
  add_test(NAME integration_Run_xtp_tools_dftgwbse_neutral COMMAND xtp_tools -e dftgwbse -o dftgwbse_neutral.xml WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_tools_dftgwbse_neutral PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  if(HAS_HDF5_COMPARE)
    add_test(NAME integration_Compare_xtp_tools_dftgwbse_neutral_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_hdf5> --ignore-attr XTPVersion --ignore-attr version --ignore-attr is_qsgw --ignore-path /QMdata/forces --ignore-path /QMdata/BSE_singlet_dynamic_change --ignore-path /QMdata/BSE_singlet_dynamic_iterations ${EXTERNAL_BOND_IGNORE_FIELDS} --atol 1e-6 --rtol 1e-7 --path-tol /QMdata/QPdiag/eigenvalues:1e-06:1e-05 --path-tol /QMdata/BSE_singlet_dynamic:1e-06:1e-04 --path-tol /QMdata/BSE_singlet/eigenvalues:1e-06:1e-04 --path-tol /QMdata/QPpert_energies:1e-06:1e-05 --td-atol 1e-4 ${REFPATH}/molecule_neutral.orb ${RUNPATH}/molecule_neutral.orb WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_tools_dftgwbse_neutral_output PROPERTIES DEPENDS integration_Run_xtp_tools_dftgwbse_neutral)
  else()
    message(STATUS "Skipping HDF5 comparison test for integration_Run_xtp_tools_dftgwbse_neutral (votca_compare_hdf5 not found)")
  endif()

  # xtp_tools -e dftgwbse, projection-based embedding with inactive-region
  # screening (formaldehyde + 2 waters, formaldehyde active): with exact
  # screening and complete G the virtual QP energies must equal those of
  # the full calculation; block mode (exact Sigma, spatial cutoff) is
  # checked for sane results.
  set(REFPATH ${CMAKE_CURRENT_SOURCE_DIR}/DataFiles/xtp_tools_integration_tests)
  foreach(pbe_case full exact block)
    set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_pbe_${pbe_case})
    file(MAKE_DIRECTORY ${RUNPATH})
    execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/formaldehyde_water.xyz ${RUNPATH}/molecule_pbe_${pbe_case}.xyz)
    execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/dftgwbse_pbe_${pbe_case}.xml ${RUNPATH}/dftgwbse_pbe_${pbe_case}.xml)
    add_test(NAME integration_Run_xtp_tools_dftgwbse_pbe_${pbe_case} COMMAND xtp_tools -e dftgwbse -o dftgwbse_pbe_${pbe_case}.xml WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Run_xtp_tools_dftgwbse_pbe_${pbe_case} PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  endforeach()
  if(HAS_HDF5_COMPARE)
    add_test(NAME integration_Check_xtp_tools_dftgwbse_pbe_exact COMMAND ${Python_EXECUTABLE} ${REFPATH}/check_pbe_inactive.py
      ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_pbe_exact/molecule_pbe_exact.orb
      --full ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_pbe_full/molecule_pbe_full.orb)
    set_tests_properties(integration_Check_xtp_tools_dftgwbse_pbe_exact PROPERTIES DEPENDS "integration_Run_xtp_tools_dftgwbse_pbe_exact;integration_Run_xtp_tools_dftgwbse_pbe_full")
    add_test(NAME integration_Check_xtp_tools_dftgwbse_pbe_block COMMAND ${Python_EXECUTABLE} ${REFPATH}/check_pbe_inactive.py
      ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_pbe_block/molecule_pbe_block.orb)
    set_tests_properties(integration_Check_xtp_tools_dftgwbse_pbe_block PROPERTIES DEPENDS integration_Run_xtp_tools_dftgwbse_pbe_block)
  else()
    message(STATUS "Skipping the checks of integration_Run_xtp_tools_dftgwbse_pbe_* (h5py not found)")
  endif()

  # xtp_tools -e dftgwbse with stream_rpa (G0W0, evGW and UKS evGW of the
  # cation): same QP and singlet (UKS: exciton) energies as with all
  # integrals stored (formaldehyde + 2 waters, windows of +-4 eV).
  # Both GW-BSE runs of a case start from one DFT run (tasks gwbse on a
  # copy of its .orb), so the comparison sees only the streamed vs. the
  # stored RPA. Two separate SCFs converged to 1e-6 can stop 1e-7 Ha apart
  # where the BLAS is not run-to-run reproducible (oneAPI MKL), which is
  # more than the 1e-8 Ha the check allows.
  set(REFPATH ${CMAKE_CURRENT_SOURCE_DIR}/DataFiles/xtp_tools_integration_tests)
  foreach(stream_base stream stream_evgw stream_uks)
    set(DFTPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_${stream_base}_dft)
    file(MAKE_DIRECTORY ${DFTPATH})
    execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/formaldehyde_water.xyz ${DFTPATH}/molecule_${stream_base}.xyz)
    execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/dftgwbse_${stream_base}.xml ${DFTPATH}/dftgwbse_${stream_base}.xml)
    add_test(NAME integration_Run_xtp_tools_dftgwbse_${stream_base}_dft COMMAND xtp_tools -e dftgwbse -o dftgwbse_${stream_base}.xml -c tasks=input,dft,parse WORKING_DIRECTORY ${DFTPATH})
    set_tests_properties(integration_Run_xtp_tools_dftgwbse_${stream_base}_dft PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_SETUP ${stream_base}_dft)
    foreach(stream_case ${stream_base} ${stream_base}_ref)
      set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_${stream_case})
      file(MAKE_DIRECTORY ${RUNPATH})
      execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/formaldehyde_water.xyz ${RUNPATH}/molecule_${stream_case}.xyz)
      execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/dftgwbse_${stream_case}.xml ${RUNPATH}/dftgwbse_${stream_case}.xml)
      add_test(NAME integration_Setup_xtp_tools_dftgwbse_${stream_case} COMMAND ${CMAKE_COMMAND} -E copy ${DFTPATH}/molecule_${stream_base}.orb ${RUNPATH}/molecule_${stream_case}.orb)
      set_tests_properties(integration_Setup_xtp_tools_dftgwbse_${stream_case} PROPERTIES FIXTURES_REQUIRED ${stream_base}_dft FIXTURES_SETUP ${stream_case}_orb)
      add_test(NAME integration_Run_xtp_tools_dftgwbse_${stream_case} COMMAND xtp_tools -e dftgwbse -o dftgwbse_${stream_case}.xml -c tasks=gwbse WORKING_DIRECTORY ${RUNPATH})
      set_tests_properties(integration_Run_xtp_tools_dftgwbse_${stream_case} PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED ${stream_case}_orb)
    endforeach()
  endforeach()
  if(HAS_HDF5_COMPARE)
    add_test(NAME integration_Check_xtp_tools_dftgwbse_stream COMMAND ${Python_EXECUTABLE} ${REFPATH}/check_pbe_inactive.py
      ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_stream/molecule_stream.orb
      --same ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_stream_ref/molecule_stream_ref.orb --atol 1e-8)
    set_tests_properties(integration_Check_xtp_tools_dftgwbse_stream PROPERTIES DEPENDS "integration_Run_xtp_tools_dftgwbse_stream;integration_Run_xtp_tools_dftgwbse_stream_ref")
    add_test(NAME integration_Check_xtp_tools_dftgwbse_stream_evgw COMMAND ${Python_EXECUTABLE} ${REFPATH}/check_pbe_inactive.py
      ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_stream_evgw/molecule_stream_evgw.orb
      --same ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_stream_evgw_ref/molecule_stream_evgw_ref.orb --atol 1e-8)
    set_tests_properties(integration_Check_xtp_tools_dftgwbse_stream_evgw PROPERTIES DEPENDS "integration_Run_xtp_tools_dftgwbse_stream_evgw;integration_Run_xtp_tools_dftgwbse_stream_evgw_ref")
    add_test(NAME integration_Check_xtp_tools_dftgwbse_stream_uks COMMAND ${Python_EXECUTABLE} ${REFPATH}/check_pbe_inactive.py
      ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_stream_uks/molecule_stream_uks.orb
      --same ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_stream_uks_ref/molecule_stream_uks_ref.orb --atol 1e-8)
    set_tests_properties(integration_Check_xtp_tools_dftgwbse_stream_uks PROPERTIES DEPENDS "integration_Run_xtp_tools_dftgwbse_stream_uks;integration_Run_xtp_tools_dftgwbse_stream_uks_ref")
  endif()

  # xtp_tools -e dftgwbse cation water TDA
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_cation_tda)
  file(MAKE_DIRECTORY ${RUNPATH})
  set(REFPATH ${CMAKE_CURRENT_SOURCE_DIR}/DataFiles/xtp_tools_integration_tests)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/molecule.xyz ${RUNPATH}/molecule_cation_tda.xyz)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/dftgwbse_cation_tda.xml ${RUNPATH}/dftgwbse_cation_tda.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/3-21G.xml ${RUNPATH}/3-21G.xml)
  add_test(NAME integration_Run_xtp_tools_dftgwbse_cation_tda COMMAND xtp_tools -e dftgwbse -o dftgwbse_cation_tda.xml WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_tools_dftgwbse_cation_tda PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  if(HAS_HDF5_COMPARE)
    add_test(NAME integration_Compare_xtp_tools_dftgwbse_cation_tda_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_hdf5> --ignore-attr XTPVersion --ignore-attr version --ignore-attr is_qsgw --ignore-path /QMdata/forces ${EXTERNAL_BOND_IGNORE_FIELDS} --atol 1e-6 --rtol 1e-7 --path-tol /QMdata/QPdiag_beta/eigenvalues:1e-06:1e-04 --path-tol /QMdata/QPdiag_alpha/eigenvalues:1e-06:1e-03 --path-tol /QMdata/BSE_uks_dynamic:1e-06:1e-04 --path-tol /QMdata/QPpert_energies_beta:1e-06:1e-04 --path-tol /QMdata/BSE_uks/eigenvalues:1e-06:1e-04 --path-tol /QMdata/QPdiag_alpha/eigenvalues:1e-06:1e-04 --path-tol /QMdata/QPpert_energies_alpha:1e-06:1e-04 --td-atol 1e-3 ${REFPATH}/molecule_cation_tda.orb ${RUNPATH}/molecule_cation_tda.orb WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_tools_dftgwbse_cation_tda_output PROPERTIES DEPENDS integration_Run_xtp_tools_dftgwbse_cation_tda)
  else()
    message(STATUS "Skipping HDF5 comparison test for integration_Run_xtp_tools_dftgwbse_cation_tda (votca_compare_hdf5 not found)")
  endif()


  # xtp_tools -e dftgwbse cation water with UKS QSGW (ppm, G0W0 seed) and
  # full BSE, then a BSE-only rerun from a copy of its orb file: stored QSGW
  # orbitals (unitary), QP and exciton energies against reference values,
  # and identical excitons from the rerun
  set(REFPATH ${CMAKE_CURRENT_SOURCE_DIR}/DataFiles/xtp_tools_integration_tests)
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_cation_qsgw)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/molecule.xyz ${RUNPATH}/molecule_cation_qsgw.xyz)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/molecule.xyz ${RUNPATH}/molecule_cation_qsgw_bse.xyz)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/dftgwbse_cation_qsgw.xml ${RUNPATH}/dftgwbse_cation_qsgw.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/dftgwbse_cation_qsgw_bse.xml ${RUNPATH}/dftgwbse_cation_qsgw_bse.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/3-21G.xml ${RUNPATH}/3-21G.xml)
  add_test(NAME integration_Run_xtp_tools_dftgwbse_cation_qsgw COMMAND xtp_tools -e dftgwbse -o dftgwbse_cation_qsgw.xml WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_tools_dftgwbse_cation_qsgw PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  add_test(NAME integration_Copy_xtp_tools_dftgwbse_cation_qsgw_orb COMMAND ${CMAKE_COMMAND} -E copy molecule_cation_qsgw.orb molecule_cation_qsgw_bse.orb WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Copy_xtp_tools_dftgwbse_cation_qsgw_orb PROPERTIES DEPENDS integration_Run_xtp_tools_dftgwbse_cation_qsgw)
  add_test(NAME integration_Run_xtp_tools_dftgwbse_cation_qsgw_bse COMMAND xtp_tools -e dftgwbse -o dftgwbse_cation_qsgw_bse.xml WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_tools_dftgwbse_cation_qsgw_bse PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" DEPENDS integration_Copy_xtp_tools_dftgwbse_cation_qsgw_orb)
  if(HAS_HDF5_COMPARE)
    add_test(NAME integration_Check_xtp_tools_dftgwbse_cation_qsgw COMMAND ${Python_EXECUTABLE} ${REFPATH}/check_qsgw_uks.py
      ${RUNPATH}/molecule_cation_qsgw.orb ${RUNPATH}/molecule_cation_qsgw_bse.orb)
    set_tests_properties(integration_Check_xtp_tools_dftgwbse_cation_qsgw PROPERTIES DEPENDS "integration_Run_xtp_tools_dftgwbse_cation_qsgw;integration_Run_xtp_tools_dftgwbse_cation_qsgw_bse")
  endif()

  # xtp_tools -e dftgwbse cation water
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_cation)
  file(MAKE_DIRECTORY ${RUNPATH})
  set(REFPATH ${CMAKE_CURRENT_SOURCE_DIR}/DataFiles/xtp_tools_integration_tests)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/molecule.xyz ${RUNPATH}/molecule_cation.xyz)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/dftgwbse_cation.xml ${RUNPATH}/dftgwbse_cation.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/3-21G.xml ${RUNPATH}/3-21G.xml)
  add_test(NAME integration_Run_xtp_tools_dftgwbse_cation COMMAND xtp_tools -e dftgwbse -o dftgwbse_cation.xml WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_tools_dftgwbse_cation PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  if(HAS_HDF5_COMPARE)
    add_test(NAME integration_Compare_xtp_tools_dftgwbse_cation_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_hdf5> --ignore-attr XTPVersion --ignore-attr version --ignore-attr is_qsgw --ignore-path /QMdata/forces ${EXTERNAL_BOND_IGNORE_FIELDS} --atol 1e-6 --rtol 1e-7 --path-tol /QMdata/QPdiag_beta/eigenvalues:1e-06:1e-04 --path-tol /QMdata/QPdiag_alpha/eigenvalues:1e-06:1e-03 --path-tol /QMdata/BSE_uks_dynamic:1e-06:3e-06 --path-tol /QMdata/QPpert_energies_beta:1e-06:1e-04 --path-tol /QMdata/BSE_uks/eigenvalues:1e-06:1e-05 --path-tol /QMdata/QPpert_energies_alpha:1e-06:1e-04 --td-atol 1e-3 ${REFPATH}/molecule_cation.orb ${RUNPATH}/molecule_cation.orb WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_tools_dftgwbse_cation_output PROPERTIES DEPENDS integration_Run_xtp_tools_dftgwbse_cation)
  else()
    message(STATUS "Skipping HDF5 comparison test for integration_Run_xtp_tools_dftgwbse_cation (votca_compare_hdf5 not found)")
  endif()

  
  # xtp_tools -e dftgwbse neutal, gw only, CH4, Brent
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_dftgwbse_ch4_gw_brent)
  file(MAKE_DIRECTORY ${RUNPATH})
  set(REFPATH ${CMAKE_CURRENT_SOURCE_DIR}/DataFiles/xtp_tools_integration_tests)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/molecule_ch4.xyz ${RUNPATH}/molecule_ch4.xyz)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/dftgwbse_ch4_cation.xml ${RUNPATH}/dftgwbse_ch4_cation.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/3-21G.xml ${RUNPATH}/3-21G.xml)
  add_test(NAME integration_Run_xtp_tools_dftgwbse_ch4_gw_brent COMMAND xtp_tools -e dftgwbse -o dftgwbse_ch4_cation.xml WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_tools_dftgwbse_ch4_gw_brent PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  if(HAS_HDF5_COMPARE)
    add_test(NAME integration_Compare_xtp_tools_dftgwbse_ch4_gw_brent_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_hdf5> --ignore-attr XTPVersion --ignore-attr version --ignore-attr is_qsgw --ignore-path /QMdata/forces ${EXTERNAL_BOND_IGNORE_FIELDS} --atol 1e-6 --rtol 1e-7 --path-tol /QMdata/QPdiag_beta/eigenvalues:1e-06:1e-04 --path-tol /QMdata/QPdiag_alpha/eigenvalues:1e-06:1e-03 --path-tol /QMdata/BSE_uks_dynamic:1e-06:3e-06 --path-tol /QMdata/QPpert_energies_beta:1e-06:1e-04 --path-tol /QMdata/BSE_uks/eigenvalues:1e-06:1e-05 --path-tol /QMdata/QPpert_energies_alpha:1e-06:1e-04 --td-atol 1e-3 ${REFPATH}/molecule_ch4.orb ${RUNPATH}/molecule_ch4.orb WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_tools_dftgwbse_ch4_gw_brent_output PROPERTIES DEPENDS integration_Run_xtp_tools_dftgwbse_ch4_gw_brent)
  else()
    message(STATUS "Skipping HDF5 comparison test for integration_Run_xtp_tools_dftgwbse_ch4_gw_brent (votca_compare_hdf5 not found)")
  endif()

  set(REFPATH ${CMAKE_CURRENT_SOURCE_DIR}/DataFiles/xtp_ipodcoupling_integration_tests)

  # xtp_parallel -e ipodcopuling -j write
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_ipodcoupling_write)
  # Setup tests of a fixture cannot require that fixture (CMake error), so
  # DEPENDS orders them: the directory is created before anything is
  # linked or copied into it.
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_write_dir COMMAND ${CMAKE_COMMAND} -E make_directory ${RUNPATH})
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_write_dir PROPERTIES FIXTURES_SETUP ipodcoupling_write)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_write_system_xml COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_write_system_xml PROPERTIES FIXTURES_SETUP ipodcoupling_write DEPENDS integration_Setup_xtp_parallel_ipodcoupling_write_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_write_ipodcoupling_xml COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/ipodcoupling.xml ${RUNPATH}/ipodcoupling.xml)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_write_ipodcoupling_xml PROPERTIES FIXTURES_SETUP ipodcoupling_write DEPENDS integration_Setup_xtp_parallel_ipodcoupling_write_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_write_md_files COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_write_md_files PROPERTIES FIXTURES_SETUP ipodcoupling_write DEPENDS integration_Setup_xtp_parallel_ipodcoupling_write_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_write_qc_files COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_write_qc_files PROPERTIES FIXTURES_SETUP ipodcoupling_write DEPENDS integration_Setup_xtp_parallel_ipodcoupling_write_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_write_state COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_nbl.hdf5 ${RUNPATH}/state.hdf5)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_write_state PROPERTIES FIXTURES_SETUP ipodcoupling_write DEPENDS integration_Setup_xtp_parallel_ipodcoupling_write_dir)
  add_test(NAME integration_Run_xtp_parallel_ipodcoupling_write COMMAND xtp_parallel -e ipodcoupling -o ipodcoupling.xml -f state.hdf5 -x 1 -t 1 -j write WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_ipodcoupling_write PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED ipodcoupling_write)
  if(HAS_XML_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_ipodcoupling_write_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_xml> ${REFPATH}/ipodcoupling.jobs.write ${RUNPATH}/ipodcoupling.jobs --atol 1e-12 --rtol 1e-8 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_ipodcoupling_write_output PROPERTIES DEPENDS integration_Run_xtp_parallel_ipodcoupling_write)
  else()
    message(STATUS "Skipping XML comparison test for integration_Run_xtp_parallel_ipodcoupling_write (votca_compare_xml not found)")
  endif()

  # xtp_parallel -e ipodcoupling -j run with tasks="input" and
  # dftpackage.name="orca" (ipodcoupling_orca_input.xml): writes the ORCA
  # input temp.inp with the H-saturated, OpenBabel-relaxed geometry without
  # running a DFT calculation; ORCA itself is not needed. The geometry is
  # checked by check_ipodcoupling_input_geometry.cc.
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_ipodcoupling_orca_input)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_orca_input_dir COMMAND ${CMAKE_COMMAND} -E make_directory ${RUNPATH})
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_orca_input_dir PROPERTIES FIXTURES_SETUP ipodcoupling_orca_input)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_orca_input_system_xml COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_orca_input_system_xml PROPERTIES FIXTURES_SETUP ipodcoupling_orca_input DEPENDS integration_Setup_xtp_parallel_ipodcoupling_orca_input_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_orca_input_ipodcoupling_xml COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/ipodcoupling_orca_input.xml ${RUNPATH}/ipodcoupling.xml)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_orca_input_ipodcoupling_xml PROPERTIES FIXTURES_SETUP ipodcoupling_orca_input DEPENDS integration_Setup_xtp_parallel_ipodcoupling_orca_input_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_orca_input_md_files COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_orca_input_md_files PROPERTIES FIXTURES_SETUP ipodcoupling_orca_input DEPENDS integration_Setup_xtp_parallel_ipodcoupling_orca_input_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_orca_input_qc_files COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_orca_input_qc_files PROPERTIES FIXTURES_SETUP ipodcoupling_orca_input DEPENDS integration_Setup_xtp_parallel_ipodcoupling_orca_input_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_orca_input_state COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_nbl.hdf5 ${RUNPATH}/state.hdf5)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_orca_input_state PROPERTIES FIXTURES_SETUP ipodcoupling_orca_input DEPENDS integration_Setup_xtp_parallel_ipodcoupling_orca_input_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_orca_input_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/ipodcoupling.jobs.write ${RUNPATH}/ipodcoupling.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_orca_input_jobs PROPERTIES FIXTURES_SETUP ipodcoupling_orca_input DEPENDS integration_Setup_xtp_parallel_ipodcoupling_orca_input_dir)
  add_test(NAME integration_Run_xtp_parallel_ipodcoupling_orca_input COMMAND xtp_parallel -e ipodcoupling -o ipodcoupling.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_ipodcoupling_orca_input PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED ipodcoupling_orca_input FIXTURES_SETUP ipodcoupling_orca_input_done)
  add_executable(check_ipodcoupling_input_geometry check_ipodcoupling_input_geometry.cc)
  target_link_libraries(check_ipodcoupling_input_geometry Boost::unit_test_framework)
  # This target links neither votca_tools nor votca_xtp, so it does not
  # inherit their PUBLIC cxx_std_17; the macOS compiler default is too old
  # for the Boost.Test headers.
  target_compile_features(check_ipodcoupling_input_geometry PRIVATE cxx_std_17)
  target_compile_definitions(check_ipodcoupling_input_geometry PRIVATE
    BOOST_TEST_DYN_LINK
    IPODCOUPLING_INPUT_TEMP_INP_FILE="${RUNPATH}/OR_FILES/workdir_ipodcoupling/frame_0/pair_0_2/temp.inp"
    IPODCOUPLING_INPUT_TEMP_INP_REFERENCE_FILE="${REFPATH}/OR_FILES/workdir_ipodcoupling/frame_0/pair_0_2/temp.inp")
  add_test(NAME integration_Compare_xtp_parallel_ipodcoupling_orca_input_output COMMAND check_ipodcoupling_input_geometry)
  set_tests_properties(integration_Compare_xtp_parallel_ipodcoupling_orca_input_output PROPERTIES DEPENDS integration_Run_xtp_parallel_ipodcoupling_orca_input FIXTURES_REQUIRED ipodcoupling_orca_input_done)

  # xtp_parallel -e ipodcoupling -j run
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_ipodcoupling_run)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_run_dir COMMAND ${CMAKE_COMMAND} -E make_directory ${RUNPATH})
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_run_dir PROPERTIES FIXTURES_SETUP ipodcoupling_run)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_run_system_xml COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_run_system_xml PROPERTIES FIXTURES_SETUP ipodcoupling_run DEPENDS integration_Setup_xtp_parallel_ipodcoupling_run_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_run_ipodcoupling_xml COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/ipodcoupling.xml ${RUNPATH}/ipodcoupling.xml)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_run_ipodcoupling_xml PROPERTIES FIXTURES_SETUP ipodcoupling_run DEPENDS integration_Setup_xtp_parallel_ipodcoupling_run_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_run_md_files COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/MD_FILES ${RUNPATH}/MD_FILES)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_run_md_files PROPERTIES FIXTURES_SETUP ipodcoupling_run DEPENDS integration_Setup_xtp_parallel_ipodcoupling_run_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_run_qc_files COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/QC_FILES ${RUNPATH}/QC_FILES)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_run_qc_files PROPERTIES FIXTURES_SETUP ipodcoupling_run DEPENDS integration_Setup_xtp_parallel_ipodcoupling_run_dir)
  # state.hdf5 and ipodcoupling.jobs are modified by the run (job status
  # AVAILABLE -> COMPLETE), so they are copied fresh before every run.
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_run_state COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_nbl.hdf5 ${RUNPATH}/state.hdf5)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_run_state PROPERTIES FIXTURES_SETUP ipodcoupling_run DEPENDS integration_Setup_xtp_parallel_ipodcoupling_run_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_run_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/ipodcoupling.jobs.write ${RUNPATH}/ipodcoupling.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_run_jobs PROPERTIES FIXTURES_SETUP ipodcoupling_run DEPENDS integration_Setup_xtp_parallel_ipodcoupling_run_dir)
  # Pre-seeded dimer orbitals: with tasks="podcoupling" IPodCoupling reads
  # orbFileAB instead of running DFT, so every platform computes the
  # coupling from identical input, independent of the OpenBabel version.
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_run_orb COMMAND ${CMAKE_COMMAND} -E make_directory ${RUNPATH}/OR_FILES/pairs_ipodcoupling/frame_0)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_run_orb PROPERTIES FIXTURES_SETUP ipodcoupling_run DEPENDS integration_Setup_xtp_parallel_ipodcoupling_run_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_run_orb_copy COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/OR_FILES/pairs_ipodcoupling/frame_0/pair_0_2.orb ${RUNPATH}/OR_FILES/pairs_ipodcoupling/frame_0/pair_0_2.orb)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_run_orb_copy PROPERTIES FIXTURES_SETUP ipodcoupling_run DEPENDS integration_Setup_xtp_parallel_ipodcoupling_run_orb)
  add_test(NAME integration_Run_xtp_parallel_ipodcoupling_run COMMAND xtp_parallel -e ipodcoupling -o ipodcoupling.xml -f state.hdf5 -x 1 -t 1 -j run WORKING_DIRECTORY ${RUNPATH})
  # The Run test also sets up the fixture ipodcoupling_run_done, so the
  # Compare test is skipped if it fails or times out (DEPENDS alone only
  # orders tests). TIMEOUT: the Debug build exceeded the 1500 sec default.
  set_tests_properties(integration_Run_xtp_parallel_ipodcoupling_run PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED ipodcoupling_run FIXTURES_SETUP ipodcoupling_run_done TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})
  # Dedicated checker instead of votca_compare_xml: the coupling values
  # differ slightly between OpenBabel versions (3.1.1 vs 3.2.0), see
  # check_ipodcoupling_coupling_output.cc. The file paths are compiled in
  # because command-line arguments would clash with Boost.Test's parsing.
  add_executable(check_ipodcoupling_coupling_output check_ipodcoupling_coupling_output.cc)
  target_link_libraries(check_ipodcoupling_coupling_output votca_tools Boost::unit_test_framework)
  target_compile_definitions(check_ipodcoupling_coupling_output PRIVATE
    BOOST_TEST_DYN_LINK
    IPODCOUPLING_RUN_JOBS_FILE="${RUNPATH}/ipodcoupling.jobs"
    IPODCOUPLING_RUN_JOBS_REFERENCE_FILE="${REFPATH}/ipodcoupling.jobs.run")
  add_test(NAME integration_Compare_xtp_parallel_ipodcoupling_run_output COMMAND check_ipodcoupling_coupling_output)
  set_tests_properties(integration_Compare_xtp_parallel_ipodcoupling_run_output PROPERTIES DEPENDS integration_Run_xtp_parallel_ipodcoupling_run FIXTURES_REQUIRED ipodcoupling_run_done)

  # xtp_parallel -e ipodcoupling -j read
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_parallel_ipodcoupling_read)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_read_dir COMMAND ${CMAKE_COMMAND} -E make_directory ${RUNPATH})
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_read_dir PROPERTIES FIXTURES_SETUP ipodcoupling_read)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_read_system_xml COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/system.xml ${RUNPATH}/system.xml)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_read_system_xml PROPERTIES FIXTURES_SETUP ipodcoupling_read DEPENDS integration_Setup_xtp_parallel_ipodcoupling_read_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_read_ipodcoupling_xml COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/ipodcoupling.xml ${RUNPATH}/ipodcoupling.xml)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_read_ipodcoupling_xml PROPERTIES FIXTURES_SETUP ipodcoupling_read DEPENDS integration_Setup_xtp_parallel_ipodcoupling_read_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_read_state COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/state_nbl.hdf5 ${RUNPATH}/state.hdf5)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_read_state PROPERTIES FIXTURES_SETUP ipodcoupling_read DEPENDS integration_Setup_xtp_parallel_ipodcoupling_read_dir)
  add_test(NAME integration_Setup_xtp_parallel_ipodcoupling_read_jobs COMMAND ${CMAKE_COMMAND} -E copy ${REFPATH}/ipodcoupling.jobs.run ${RUNPATH}/ipodcoupling.jobs)
  set_tests_properties(integration_Setup_xtp_parallel_ipodcoupling_read_jobs PROPERTIES FIXTURES_SETUP ipodcoupling_read DEPENDS integration_Setup_xtp_parallel_ipodcoupling_read_dir)
  add_test(NAME integration_Run_xtp_parallel_ipodcoupling_read COMMAND xtp_parallel -e ipodcoupling -o ipodcoupling.xml -f state.hdf5 -x 1 -t 1 -j read WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_parallel_ipodcoupling_read PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}" FIXTURES_REQUIRED ipodcoupling_read)
  if(HAS_HDF5_COMPARE)
    add_test(NAME integration_Compare_xtp_parallel_ipodcoupling_read_output COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_hdf5> --ignore-attr XTPVersion  --atol 1e-6 --rtol 1e-7  --td-atol 3e-6 ${REFPATH}/state_ipod.hdf5 ${RUNPATH}/state.hdf5 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_parallel_ipodcoupling_read_output PROPERTIES DEPENDS integration_Run_xtp_parallel_ipodcoupling_read)
  else()
    message(STATUS "Skipping HDF5 comparison test for integration_Run_xtp_parallel_ipodcoupling_read (votca_compare_hdf5 not found)")
  endif()


  # charge-response parametrization
  set(CR_REFPATH ${CMAKE_CURRENT_SOURCE_DIR}/DataFiles/chargeresponse)
  # native charge-response fit (xtp_tools -e crfit), water PBE0/def2-SVPD
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_crfit)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${CR_REFPATH}/water.xyz ${RUNPATH}/water.xyz)
  add_test(NAME integration_Run_xtp_tools_crfit COMMAND xtp_tools -e crfit -c job_name=water output=water_n mpsfile=${CR_REFPATH}/water_thole_n.mps dftpackage.basisset=def2-svpd dftpackage.auxbasisset=aux-def2-svpd dftpackage.functional=XC_HYB_GGA_XC_PBEH WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_tools_crfit PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  if(PYnumpy_FOUND)
    add_test(NAME integration_Compare_xtp_tools_crfit_crm COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_crm> --rtol 1e-5 --atol 1e-8 ${CR_REFPATH}/water_crfit_svpd_n.crm ${RUNPATH}/water_n.crm WORKING_DIRECTORY ${RUNPATH})
    add_test(NAME integration_Compare_xtp_tools_crfit_mps COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_mps> --rtol 1e-5 --atol 1e-7 ${CR_REFPATH}/water_crfit_svpd_n.mps ${RUNPATH}/water_n.mps WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_tools_crfit_crm integration_Compare_xtp_tools_crfit_mps PROPERTIES DEPENDS integration_Run_xtp_tools_crfit)
  endif()
  # molpol with the analytic xtpdft polarizability as target
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tools_molpol_xtp)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${CR_REFPATH}/water.xyz ${RUNPATH}/water.xyz)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${CR_REFPATH}/water_thole_n.mps ${RUNPATH}/water.mps)
  add_test(NAME integration_Run_xtp_tools_molpol_xtp_dft COMMAND xtp_tools -e dftgwbse -c job_name=water tasks=input,dft,parse dftpackage.basisset=def2-svpd dftpackage.auxbasisset=aux-def2-svpd dftpackage.functional=XC_HYB_GGA_XC_PBEH dftpackage.xtpdft.polarizability=true WORKING_DIRECTORY ${RUNPATH})
  add_test(NAME integration_Run_xtp_tools_molpol_xtp COMMAND xtp_tools -e molpol -c job_name=water qmpackage=xtp logfile=water.orb WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_tools_molpol_xtp_dft integration_Run_xtp_tools_molpol_xtp PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  set_tests_properties(integration_Run_xtp_tools_molpol_xtp PROPERTIES DEPENDS integration_Run_xtp_tools_molpol_xtp_dft)
  if(PYnumpy_FOUND)
    add_test(NAME integration_Compare_xtp_tools_molpol_xtp COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare_mps> --rtol 1e-5 --atol 1e-7 ${CR_REFPATH}/water_molpol_xtp_polar.mps ${RUNPATH}/water_polar.mps WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_tools_molpol_xtp PROPERTIES DEPENDS integration_Run_xtp_tools_molpol_xtp)
  endif()


  # charge and exciton transport on a surrogate lattice: latticegen, grw,
  # kmctof, kmcmultiple, kmclifetime. Deterministic outputs (site energies,
  # graph random walk, exact single-carrier values) are compared with stored
  # references; the kinetic Monte Carlo results, which depend on the last
  # digits of the math library over many events, are checked against the
  # exact values within 4.5 standard errors.
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_transport)
  set(TRANSPORT_REFPATH ${CMAKE_CURRENT_SOURCE_DIR}/DataFiles/xtp_integration_tests/transport)
  set(TRANSPORT_CHECK ${Python_EXECUTABLE} ${TRANSPORT_REFPATH}/check_results.py)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${TRANSPORT_REFPATH}/lifetimes.xml ${RUNPATH}/lifetimes.xml)
  set(TRANSPORT_FIELD "field=1e7 0 0")
  # latticegen does not overwrite a state file
  add_test(NAME integration_Run_xtp_transport_clean COMMAND ${CMAKE_COMMAND} -E remove -f lattice.hdf5 network.hdf5 WORKING_DIRECTORY ${RUNPATH})
  add_test(NAME integration_Run_xtp_transport_latticegen COMMAND xtp_tools -e latticegen -c job_name=lattice "dims=6 6 6" "states=e h s" energy.sigma=0.1 energyfile=lattice_E.txt WORKING_DIRECTORY ${RUNPATH})
  add_test(NAME integration_Run_xtp_transport_grw1 COMMAND xtp_run -e grw -c carriertype=hole ${TRANSPORT_FIELD} resultfile=grw1_results.dat -f lattice.hdf5 WORKING_DIRECTORY ${RUNPATH})
  add_test(NAME integration_Run_xtp_transport_grw2 COMMAND xtp_run -e grw -c carriertype=hole ${TRANSPORT_FIELD} numberofcarriers=2 resultfile=grw2_results.dat sourcefile=grw2_sources.dat occupationfile=grw2_occupation.dat -f lattice.hdf5 WORKING_DIRECTORY ${RUNPATH})
  add_test(NAME integration_Run_xtp_transport_grw2t COMMAND xtp_run -e grw -c carriertype=hole ${TRANSPORT_FIELD} numberofcarriers=2 observable=transit resultfile=grw2t_results.dat sourcefile=grw2t_sources.dat occupationfile=grw2t_occupation.dat -f lattice.hdf5 WORKING_DIRECTORY ${RUNPATH})
  add_test(NAME integration_Run_xtp_transport_kmctof1 COMMAND xtp_run -e kmctof -c carriertype=hole ${TRANSPORT_FIELD} runs=4000 resultfile=kmctof1_results.dat runfile=kmctof1_runs.dat current.file=kmctof1_current.dat -f lattice.hdf5 WORKING_DIRECTORY ${RUNPATH})
  add_test(NAME integration_Run_xtp_transport_kmctof2 COMMAND xtp_run -e kmctof -c carriertype=hole ${TRANSPORT_FIELD} runs=4000 injection.carriers=2 resultfile=kmctof2_results.dat runfile=kmctof2_runs.dat current.file=kmctof2_current.dat -f lattice.hdf5 WORKING_DIRECTORY ${RUNPATH})
  add_test(NAME integration_Run_xtp_transport_kmcmultiple COMMAND xtp_run -e kmcmultiple -c carriertype=hole ${TRANSPORT_FIELD} runtime=2000000 runs=4 outputtime=0 ratefile=kmcmultiple_rates.dat occfile=kmcmultiple_occupation.dat -f lattice.hdf5 WORKING_DIRECTORY ${RUNPATH})
  add_test(NAME integration_Run_xtp_transport_vaverage COMMAND xtp_run -e vaverage -c ratefile=kmcmultiple_rates.dat occfile=kmcmultiple_occupation.dat output=velocities.dat -f lattice.hdf5 WORKING_DIRECTORY ${RUNPATH})
  add_test(NAME integration_Run_xtp_transport_kmclifetime COMMAND xtp_run -e kmclifetime -c numberofinsertions=20000 runs=4 decayprobfile=decayprob.dat ratefile=kmclifetime_rates.dat occfile=kmclifetime_occupation.dat -f lattice.hdf5 WORKING_DIRECTORY ${RUNPATH})
  # stochastic network model fitted to the lattice, a larger network from it
  add_test(NAME integration_Run_xtp_transport_networkfit COMMAND xtp_tools -e networkfit -c job_name=lattice "carriers=e h" parameterfile=lattice_network.xml statsfile=lattice_network_stats.dat points.realizations=1 points.evaluations=30 "l_b=2 10 2" "l_c=20 100 20" validate=1 WORKING_DIRECTORY ${RUNPATH})
  add_test(NAME integration_Run_xtp_transport_networkgen COMMAND xtp_tools -e networkgen -c job_name=network parameters=lattice_network.xml sites=600 energyfile=network_E.txt WORKING_DIRECTORY ${RUNPATH})
  add_test(NAME integration_Run_xtp_transport_network_kmcmultiple COMMAND xtp_run -e kmcmultiple -c carriertype=hole ${TRANSPORT_FIELD} runtime=20000 outputtime=0 resultfile=network_results.dat ratefile=network_rates.dat occfile=network_occupation.dat -f network.hdf5 WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_transport_latticegen PROPERTIES DEPENDS integration_Run_xtp_transport_clean)
  set_tests_properties(integration_Run_xtp_transport_networkgen PROPERTIES DEPENDS integration_Run_xtp_transport_networkfit)
  set_tests_properties(integration_Run_xtp_transport_network_kmcmultiple PROPERTIES DEPENDS integration_Run_xtp_transport_networkgen)
  set_tests_properties(integration_Run_xtp_transport_networkgen integration_Run_xtp_transport_network_kmcmultiple PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  set(TRANSPORT_RUNS grw1 grw2 grw2t kmctof1 kmctof2 kmcmultiple vaverage kmclifetime networkfit)
  foreach(_run ${TRANSPORT_RUNS})
    set_tests_properties(integration_Run_xtp_transport_${_run} PROPERTIES DEPENDS integration_Run_xtp_transport_latticegen)
  endforeach()
  foreach(_run latticegen ${TRANSPORT_RUNS})
    set_tests_properties(integration_Run_xtp_transport_${_run} PROPERTIES ENVIRONMENT "VOTCASHARE=${VOTCASHARE_DIR}")
  endforeach()

  add_test(NAME integration_Compare_xtp_transport_lattice COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_compare> --etol 1e-8 -f1 lattice_E.txt -f2 ${TRANSPORT_REFPATH}/lattice_E.txt WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Compare_xtp_transport_lattice PROPERTIES DEPENDS integration_Run_xtp_transport_latticegen)
  foreach(_ref grw1 grw2 grw2t)
    add_test(NAME integration_Compare_xtp_transport_${_ref} COMMAND ${TRANSPORT_CHECK} reference ${_ref}_results.dat ${TRANSPORT_REFPATH}/${_ref}_results.ref --rtol 1e-6 WORKING_DIRECTORY ${RUNPATH})
    set_tests_properties(integration_Compare_xtp_transport_${_ref} PROPERTIES DEPENDS integration_Run_xtp_transport_${_ref})
  endforeach()
  add_test(NAME integration_Compare_xtp_transport_kmcmultiple_exact COMMAND ${TRANSPORT_CHECK} reference kmcmultiple_results.dat ${TRANSPORT_REFPATH}/kmcmultiple_exact.ref --rtol 1e-6 WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Compare_xtp_transport_kmcmultiple_exact PROPERTIES DEPENDS integration_Run_xtp_transport_kmcmultiple)
  add_test(NAME integration_Compare_xtp_transport_kmclifetime_exact COMMAND ${TRANSPORT_CHECK} reference kmclifetime_results.dat ${TRANSPORT_REFPATH}/kmclifetime_exact.ref --rtol 1e-6 WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Compare_xtp_transport_kmclifetime_exact PROPERTIES DEPENDS integration_Run_xtp_transport_kmclifetime)

  # kinetic Monte Carlo against the exact values
  add_test(NAME integration_Check_xtp_transport_kmctof1 COMMAND ${TRANSPORT_CHECK} agree kmctof1_results.dat transit_mean transit_error grw1_results.dat tau_mean WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Check_xtp_transport_kmctof1 PROPERTIES DEPENDS "integration_Run_xtp_transport_kmctof1;integration_Run_xtp_transport_grw1")
  add_test(NAME integration_Check_xtp_transport_kmctof2_first COMMAND ${TRANSPORT_CHECK} agree kmctof2_results.dat first_mean first_error grw2_results.dat tau_mean WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Check_xtp_transport_kmctof2_first PROPERTIES DEPENDS "integration_Run_xtp_transport_kmctof2;integration_Run_xtp_transport_grw2")
  add_test(NAME integration_Check_xtp_transport_kmctof2_transit COMMAND ${TRANSPORT_CHECK} agree kmctof2_results.dat transit_mean transit_error grw2t_results.dat tau_mean WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Check_xtp_transport_kmctof2_transit PROPERTIES DEPENDS "integration_Run_xtp_transport_kmctof2;integration_Run_xtp_transport_grw2t")
  add_test(NAME integration_Check_xtp_transport_kmcmultiple COMMAND ${TRANSPORT_CHECK} agree kmcmultiple_results.dat mobility mobility_error kmcmultiple_results.dat exact_mobility WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Check_xtp_transport_kmcmultiple PROPERTIES DEPENDS integration_Run_xtp_transport_kmcmultiple)
  set_tests_properties(integration_Run_xtp_transport_vaverage PROPERTIES DEPENDS integration_Run_xtp_transport_kmcmultiple)
  add_test(NAME integration_Check_xtp_transport_vaverage COMMAND ${TRANSPORT_CHECK} velocity velocities.dat kmcmultiple_results.dat WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Check_xtp_transport_vaverage PROPERTIES DEPENDS integration_Run_xtp_transport_vaverage)
  add_test(NAME integration_Check_xtp_transport_kmclifetime COMMAND ${TRANSPORT_CHECK} agree kmclifetime_results.dat lifetime lifetime_error kmclifetime_results.dat exact_lifetime WORKING_DIRECTORY ${RUNPATH})
  add_test(NAME integration_Check_xtp_transport_kmclifetime_msd COMMAND ${TRANSPORT_CHECK} agree kmclifetime_results.dat msd msd_error kmclifetime_results.dat exact_msd WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Check_xtp_transport_kmclifetime integration_Check_xtp_transport_kmclifetime_msd PROPERTIES DEPENDS integration_Run_xtp_transport_kmclifetime)
endif()

# pytest
if(NOT PYpytest_FOUND)
  execute_process(COMMAND ${Python_EXECUTABLE} -c "import pytest" RESULT_VARIABLE IMPORT_pypytest)
  if(IMPORT_pypytest EQUAL 0)
    set(PYpytest_FOUND TRUE CACHE INTERNAL "")
    message(STATUS "Found python module pytest")
  endif()
endif()
if (PYpytest_FOUND)
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_xtp_tightbinding)
  file(MAKE_DIRECTORY ${RUNPATH})
  set(REFPATH ${CMAKE_CURRENT_SOURCE_DIR}/DataFiles/xtp_tightbinding_tests)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/iqm_out.xml ${RUNPATH}/iqm_out.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/iqm_out_sf.xml ${RUNPATH}/iqm_out_sf.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/iqm_out_tetracene_cof.xml ${RUNPATH}/iqm_out_tetracene_cof.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/iqm_out_tetracene_slip.xml ${RUNPATH}/iqm_out_tetracene_slip.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${REFPATH}/iqm_out_tetracene_chain.xml ${RUNPATH}/iqm_out_tetracene_chain.xml)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${PROJECT_SOURCE_DIR}/xtp/scripts/xtp_tightbinding ${RUNPATH}/xtp_tightbinding.py)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${CMAKE_CURRENT_SOURCE_DIR}/test_xtp_tightbinding.py ${RUNPATH}/test_xtp_tightbinding.py)
  add_test(NAME integration_xtp_tightbinding COMMAND ${Python_EXECUTABLE} -m pytest ${RUNPATH}/test_xtp_tightbinding.py -v WORKING_DIRECTORY ${RUNPATH} )
  set_property(TEST integration_xtp_tightbinding PROPERTY ENVIRONMENT "PYTHONPATH=${XTP_PYPATH}:$ENV{PYTHONPATH};VOTCASHARE==${VOTCASHARE_DIR}")
endif()

# Label "heavy": tests that take more than ~200 s single-threaded in the CI
# Debug build, plus the short tests that read their output (DEPENDS only
# orders tests, so those must run in the same ctest call). CI runs all other
# tests in parallel with one OpenMP thread each (ctest -LE heavy), then the
# heavy ones (ctest -L heavy): in Release one after another with all cores, so
# the threaded code is tested; in Debug and coverage builds side by side with
# one thread each (6 h job limit). Locally nothing changes unless -L/-LE is used.
set(XTP_HEAVY_TESTS
  unit_test_podcoupling
  unit_test_dftengine_private
  unit_test_staticresponse
  unit_test_chargeresponsefit
  unit_test_environmentscreening
  unit_test_dftengine
  unit_test_ewaldsolvers
  unit_test_ewaldrealspacesum
  unit_test_diabatization
  unit_test_vxc_potential
  unit_test_bsegradient
  unit_test_bsegradient_uks
  unit_test_tddft
  integration_Run_xtp_parallel_qmmm_screened
  integration_Compare_xtp_parallel_qmmm_screened_output
  integration_Run_xtp_parallel_qmmm_screened_xu
  integration_Compare_xtp_parallel_qmmm_screened_xu_output
  integration_Run_xtp_parallel_qmmm_screened_xu_qsgw
  integration_Compare_xtp_parallel_qmmm_screened_xu_qsgw_output
  integration_Run_xtp_parallel_qmmm_screened_xu_prpa
  integration_Compare_xtp_parallel_qmmm_screened_xu_prpa_output
  integration_Run_xtp_parallel_qmmm_screened_ionqp
  integration_Compare_xtp_parallel_qmmm_screened_ionqp_output
  integration_Run_xtp_parallel_qmmm_relaxed
  integration_Compare_xtp_parallel_qmmm_relaxed_output
  integration_Run_xtp_parallel_qmmm_ground
  integration_Compare_xtp_parallel_qmmm_ground_output
  integration_Run_xtp_parallel_qmmm_ground_cr
  integration_Compare_xtp_parallel_qmmm_ground_cr_output
  integration_Setup_xtp_parallel_qmmm_geometry_input
  integration_Run_xtp_parallel_qmmm_geometry
  integration_Compare_xtp_parallel_qmmm_geometry_output
  integration_Run_xtp_run_ewaldbackground
  integration_Run_xtp_parallel_qmmm_ewald
  integration_Compare_xtp_parallel_qmmm_ewald_output
  integration_Run_xtp_parallel_qmmm_relaxed_xu
  integration_Compare_xtp_parallel_qmmm_relaxed_xu_output
  integration_Run_xtp_parallel_qmmm_relaxed_ionqp
  integration_Compare_xtp_parallel_qmmm_relaxed_ionqp_output
  integration_Run_xtp_parallel_eqm_run
  integration_Compare_xtp_parallel_eqm_run_output
  integration_Compare_xtp_parallel_eqm_run_output2
  integration_Compare_xtp_parallel_eqm_run_output3
  integration_Run_xtp_parallel_iqm_run
  integration_Compare_xtp_parallel_iqm_run_output
  integration_Run_xtp_tools_crfit
  integration_Compare_xtp_tools_crfit_crm
  integration_Compare_xtp_tools_crfit_mps
  integration_Run_xtp_tools_molpol_xtp_dft
  integration_Run_xtp_tools_molpol_xtp
  integration_Compare_xtp_tools_molpol_xtp
)
foreach(_t ${XTP_HEAVY_TESTS})
  if(TEST ${_t})
    set_property(TEST ${_t} APPEND PROPERTY LABELS heavy)
  endif()
endforeach()

# qmmm_geometry starts from the geometry block of the qmmm_relaxed output,
# which is written only with forces: without libint2 derivative integrals
# it stays disabled. The other force tests then run without forces, see
# xtp_qmmm_force_options above.
if(NOT VOTCA_LIBINT_FORCES)
  foreach(_t integration_Setup_xtp_parallel_qmmm_geometry_input
             integration_Run_xtp_parallel_qmmm_geometry
             integration_Compare_xtp_parallel_qmmm_geometry_output)
    if(TEST ${_t})
      set_tests_properties(${_t} PROPERTIES DISABLED TRUE)
    endif()
  endforeach()
  message(STATUS "libint2 without derivative integrals: QM/MM tests run "
                 "without compute_forces, qmmm_geometry disabled")
endif()
