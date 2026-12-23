find_package(Python 3.5 COMPONENTS Development Interpreter)
set_package_properties(Python PROPERTIES TYPE RECOMMENDED PURPOSE "Used to build xtp python bindings")
find_package(pybind11)
set_package_properties(pybind11 PROPERTIES TYPE RECOMMENDED PURPOSE "Used to build xtp python bindings")

if(NOT pybind11_FOUND OR NOT Python_Development_FOUND OR NOT Python_Interpreter_FOUND)
  message(STATUS "Skipping xtp python bindings")
  return()
endif()

file(GLOB_RECURSE BIND_SOURCES binds/*.cc)

pybind11_add_module(xtp_binds ${BIND_SOURCES})
target_include_directories(xtp_binds PRIVATE $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/binds/include>)
set(XTP_PYPATH "${CMAKE_CURRENT_BINARY_DIR}/../")
set_target_properties(xtp_binds PROPERTIES XTP_PYPATH "${XTP_PYPATH}")

target_link_libraries(xtp_binds PUBLIC VOTCA::votca_xtp)

#find the user site-packages directory
execute_process(
  COMMAND ${Python_EXECUTABLE} -c "import site; print(site.getusersitepackages())"
  OUTPUT_VARIABLE PYTHON_USER_SITE
  OUTPUT_STRIP_TRAILING_WHITESPACE
)
message(STATUS "Python user site: ${PYTHON_USER_SITE}")

#installation directory is the user's site-packages directory or set from outside
if(NOT CMAKE_INSTALL_PYTHON_LIBDIR)
  set(CMAKE_INSTALL_PYTHON_LIBDIR "${PYTHON_USER_SITE}"
      CACHE PATH "Install directory for Python packages (default: Python user site-packages)")
endif()
message(STATUS "Python install libriary to: ${CMAKE_INSTALL_PYTHON_LIBDIR}")

install(TARGETS xtp_binds LIBRARY DESTINATION ${CMAKE_INSTALL_PYTHON_LIBDIR}/pyxtp_binds)
add_library(VOTCA::xtp_binds ALIAS xtp_binds)

# pip-install pyxtp only if all its runtime dependencies (pyproject.toml)
# are importable; a partial install would fail later at import time (e.g.
# rdkit is not available on Fedora rawhide). Uses the PY<pkg>_FOUND cache
# variables shared with xtp/scripts/CMakeLists.txt.
set(PYXTP_ALL_DEPS_FOUND TRUE)
foreach(_pkg ase xmltodict h5py lxml rdkit)
  if(NOT PY${_pkg}_FOUND)
    execute_process(COMMAND ${Python_EXECUTABLE} -c "import ${_pkg}" RESULT_VARIABLE IMPORT_py${_pkg})
    if(IMPORT_py${_pkg} EQUAL 0)
      set(PY${_pkg}_FOUND TRUE CACHE INTERNAL "")
      message(STATUS "Found python module ${_pkg}")
    endif()
  endif()
  if(NOT PY${_pkg}_FOUND)
    set(PYXTP_ALL_DEPS_FOUND FALSE)
  endif()
endforeach()

if(PYXTP_ALL_DEPS_FOUND)
  install (CODE "
      message(STATUS \"Installing Python package with pip from ${CMAKE_CURRENT_SOURCE_DIR} to ${CMAKE_INSTALL_PYTHON_LIBDIR}...\")
      execute_process(
      COMMAND ${Python_EXECUTABLE} -m pip install --upgrade --target ${CMAKE_INSTALL_PYTHON_LIBDIR} ${CMAKE_CURRENT_SOURCE_DIR}
      RESULT_VARIABLE _pip_result
    )
    if(NOT _pip_result EQUAL 0)
      message(FATAL_ERROR \"pip install failed with code \${_pip_result}\")
    endif()"
  )
else()
  message(STATUS "Skipping pyxtp pip install (needs the python modules ase, xmltodict, h5py, lxml and rdkit)")
endif()

# copy pyxtp to build dir as well.
add_custom_target(pyxtp_bindir_copy COMMAND ${CMAKE_COMMAND} -E copy_directory ${CMAKE_CURRENT_SOURCE_DIR}/pyxtp ${CMAKE_CURRENT_BINARY_DIR})
add_dependencies(xtp_binds pyxtp_bindir_copy)
set_target_properties(xtp_binds PROPERTIES LIBRARY_OUTPUT_DIRECTORY ${XTP_PYPATH}/pyxtp_binds)


if(BUILD_TESTING AND PYpytest_FOUND)
  set(RUNPATH ${CMAKE_CURRENT_BINARY_DIR}/Run_integration_test_xtp_binds)
  file(MAKE_DIRECTORY ${RUNPATH})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${CMAKE_CURRENT_SOURCE_DIR}/test/test_options.py ${RUNPATH}/test_options.py)
  add_test(NAME integration_test_xtp_binds_options COMMAND ${Python_EXECUTABLE} -m pytest ${RUNPATH}/test_options.py -v WORKING_DIRECTORY ${RUNPATH}  )
  set_property(TEST integration_test_xtp_binds_options PROPERTY ENVIRONMENT "PYTHONPATH=${XTP_PYPATH}:$ENV{PYTHONPATH};VOTCASHARE=${CMAKE_CURRENT_SOURCE_DIR}/../../share")
  # reading and comparing orb files, input files of xtp_gui (no display)
  foreach(_file test_results.py test_inputs.py water_cation.orb water_cation_summary.xml)
    execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${CMAKE_CURRENT_SOURCE_DIR}/test/${_file} ${RUNPATH}/${_file})
  endforeach()
  add_test(NAME integration_test_xtp_binds_results COMMAND ${Python_EXECUTABLE} -m pytest ${RUNPATH}/test_results.py ${RUNPATH}/test_inputs.py -v WORKING_DIRECTORY ${RUNPATH}  )
  set_property(TEST integration_test_xtp_binds_results PROPERTY ENVIRONMENT "PYTHONPATH=${XTP_PYPATH}:$ENV{PYTHONPATH};VOTCASHARE=${CMAKE_CURRENT_SOURCE_DIR}/../../share")
  # the script xtp_gui without its window: tables of an orb file (first
  # QSGW-BSE and TDDFT state with energy, f, <S^2> and symmetry), and an
  # error for a file that is none
  set(XTP_GUI_SCRIPT ${CMAKE_CURRENT_SOURCE_DIR}/../../scripts/xtp_gui)
  add_test(NAME integration_Run_xtp_gui_text COMMAND ${Python_EXECUTABLE} ${XTP_GUI_SCRIPT} --text water_cation.orb WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_gui_text PROPERTIES PASS_REGULAR_EXPRESSION "QSGW-BSE.* 2[.]2697 +0[.]0013 +0[.]765 +A1 .*TDDFT.* 2[.]4175 +0[.]0015 +0[.]754 +A1 ")
  add_test(NAME integration_Run_xtp_gui_text_no_orb COMMAND ${Python_EXECUTABLE} ${XTP_GUI_SCRIPT} --text water_cation_summary.xml WORKING_DIRECTORY ${RUNPATH})
  set_tests_properties(integration_Run_xtp_gui_text_no_orb PROPERTIES PASS_REGULAR_EXPRESSION "water_cation_summary.xml: .*file signature not found")
  set_tests_properties(integration_Run_xtp_gui_text integration_Run_xtp_gui_text_no_orb PROPERTIES ENVIRONMENT "PYTHONPATH=${XTP_PYPATH}:$ENV{PYTHONPATH}")
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink  ${CMAKE_CURRENT_SOURCE_DIR}/test/test_xtp_calc.py ${RUNPATH}/test_xtp_calc.py)
  add_test(NAME integration_test_xtp_binds_calc COMMAND ${Python_EXECUTABLE} -m pytest ${RUNPATH}/test_xtp_calc.py -v WORKING_DIRECTORY ${RUNPATH}  )
  set_property(TEST integration_test_xtp_binds_calc PROPERTY ENVIRONMENT "PYTHONPATH=${XTP_PYPATH}:$ENV{PYTHONPATH};VOTCASHARE=${CMAKE_CURRENT_SOURCE_DIR}/../../share")
  # ~300 s in the CI Debug build: runs in the "heavy" batch (see xtp/src/tests/CMakeLists.txt)
  set_property(TEST integration_test_xtp_binds_calc APPEND PROPERTY LABELS heavy)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${CMAKE_CURRENT_SOURCE_DIR}/test/test_finite_field.py ${RUNPATH}/test_finite_field.py)
  # helper functions only (state matching, finite differences)
  add_test(NAME integration_test_xtp_binds_finite_field COMMAND ${Python_EXECUTABLE} -m pytest ${RUNPATH}/test_finite_field.py -v WORKING_DIRECTORY ${RUNPATH}  )
  set_property(TEST integration_test_xtp_binds_finite_field PROPERTY ENVIRONMENT "PYTHONPATH=${XTP_PYPATH}:$ENV{PYTHONPATH};VOTCASHARE=${CMAKE_CURRENT_SOURCE_DIR}/../../share")
  # including three dftgwbse runs of CO
  add_test(NAME integration_test_xtp_binds_finite_field_run COMMAND ${Python_EXECUTABLE} -m pytest ${RUNPATH}/test_finite_field.py -v WORKING_DIRECTORY ${RUNPATH}  )
  set_property(TEST integration_test_xtp_binds_finite_field_run PROPERTY ENVIRONMENT "PYTHONPATH=${XTP_PYPATH}:$ENV{PYTHONPATH};VOTCASHARE=${CMAKE_CURRENT_SOURCE_DIR}/../../share;PYXTP_RUN_DFTGWBSE=1")
  set_property(TEST integration_test_xtp_binds_finite_field_run APPEND PROPERTY LABELS heavy)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${CMAKE_CURRENT_SOURCE_DIR}/test/test_excited_forces.py ${RUNPATH}/test_excited_forces.py)
  # three dftgwbse runs of water with analytic S1 forces
  add_test(NAME integration_test_xtp_binds_excited_forces COMMAND ${Python_EXECUTABLE} -m pytest ${RUNPATH}/test_excited_forces.py -v WORKING_DIRECTORY ${RUNPATH}  )
  set_property(TEST integration_test_xtp_binds_excited_forces PROPERTY ENVIRONMENT "PYTHONPATH=${XTP_PYPATH}:$ENV{PYTHONPATH};VOTCASHARE=${CMAKE_CURRENT_SOURCE_DIR}/../../share;PYXTP_RUN_DFTGWBSE=1")
  set_property(TEST integration_test_xtp_binds_excited_forces APPEND PROPERTY LABELS heavy)
  # about 30 s in Release, more than 1500 s (CTest's default) in the CI
  # Debug build before the numerical-force check was reduced
  set_tests_properties(integration_test_xtp_binds_excited_forces PROPERTIES TIMEOUT ${VOTCA_LONG_TEST_TIMEOUT})
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${CMAKE_CURRENT_SOURCE_DIR}/test/test_qmmm_optimize.py ${RUNPATH}/test_qmmm_optimize.py)
  # QM/MM geometry optimizer against a fake xtp_parallel (a few seconds)
  add_test(NAME integration_test_xtp_binds_qmmm_optimize COMMAND ${Python_EXECUTABLE} -m pytest ${RUNPATH}/test_qmmm_optimize.py -v WORKING_DIRECTORY ${RUNPATH}  )
  set_property(TEST integration_test_xtp_binds_qmmm_optimize PROPERTY ENVIRONMENT "PYTHONPATH=${XTP_PYPATH}:$ENV{PYTHONPATH};VOTCASHARE=${CMAKE_CURRENT_SOURCE_DIR}/../../share")
endif()
