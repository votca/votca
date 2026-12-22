set(XTP_RST_FILES)
set(XTP_SCRIPTS)
foreach(_pkg lxml h5py rdkit scipy numpy ase xmltodict)
  if(NOT PY${_pkg}_FOUND)
    execute_process(COMMAND ${Python_EXECUTABLE} -c "import ${_pkg}" RESULT_VARIABLE IMPORT_py${_pkg})
    if(IMPORT_py${_pkg} EQUAL 0)
      set(PY${_pkg}_FOUND TRUE CACHE INTERNAL "")
      message(STATUS "Found python module ${_pkg}")
    endif()
  endif()
endforeach()
if(PYlxml_FOUND)
  list(APPEND XTP_SCRIPTS xtp_basisset xtp_update_mapfile xtp_modify_jobfile)
endif()
if(PYrdkit_FOUND)
  list(APPEND XTP_SCRIPTS xtp_autogen_mapping)
endif()
if(PYh5py_FOUND)
  list(APPEND XTP_SCRIPTS xtp_qmmm2qm)
endif()
if(PYscipy_FOUND AND PYlxml_FOUND AND PYh5py_FOUND)
  list(APPEND XTP_SCRIPTS xtp_tightbinding)
endif()
# xtp_excited_dipoles runs on pyxtp, so it is installed only when pyxtp is:
# the same conditions as in xtp/src/pyxtp (bindings: pybind11 and the Python
# development files; pip install: the python modules below)
find_package(Python 3.5 COMPONENTS Interpreter Development QUIET)
find_package(pybind11 QUIET)
if(pybind11_FOUND AND Python_Development_FOUND AND PYase_FOUND AND PYxmltodict_FOUND
   AND PYh5py_FOUND AND PYlxml_FOUND AND PYrdkit_FOUND)
  list(APPEND XTP_SCRIPTS xtp_excited_dipoles xtp_vibronic xtp_qmmm_optimize xtp_gui)
  # Only the window of xtp_gui needs these modules (not xtp_gui --text), so
  # the script is installed in any case. find_spec: they are looked up, not
  # imported (Qt and VTK are slow to load and may want a display).
  set(XTP_GUI_MISSING)
  foreach(_pkg PySide6 pyvista pyvistaqt matplotlib scipy)
    execute_process(COMMAND ${Python_EXECUTABLE} -c "import sys, importlib.util; sys.exit(importlib.util.find_spec('${_pkg}') is None)"
      RESULT_VARIABLE _missing OUTPUT_QUIET ERROR_QUIET)
    if(NOT _missing EQUAL 0)
      list(APPEND XTP_GUI_MISSING ${_pkg})
    endif()
  endforeach()
  if(XTP_GUI_MISSING)
    string(REPLACE ";" " " XTP_GUI_MISSING "${XTP_GUI_MISSING}")
    string(REPLACE "PySide6" "PySide6-Essentials" _pip_names "${XTP_GUI_MISSING}")
    message(STATUS "The window of xtp_gui needs more python modules (xtp_gui --text works without): ${XTP_GUI_MISSING}. "
                   "Install them with: pip install ${_pip_names}")
  else()
    message(STATUS "Found the python modules for the window of xtp_gui")
  endif()
else()
  message(STATUS "Skipping xtp_excited_dipoles, xtp_vibronic, xtp_qmmm_optimize and xtp_gui (needs pyxtp: pybind11, the Python "
                 "development files and the python modules ase, xmltodict, h5py, lxml, rdkit)")
endif()

if(SPHINX_FOUND)
  set(XTP_REFERENCE "${VOTCA_SPHINX_DIR}/xtp/reference.rst")
  file(WRITE ${XTP_REFERENCE} "Reference\n=========\n\nPrograms\n--------\n\n")
endif()

if(PYh5py_FOUND)
  add_executable(VOTCA::votca_compare_hdf5 IMPORTED GLOBAL)
  set_property(TARGET VOTCA::votca_compare_hdf5 PROPERTY IMPORTED_LOCATION "${CMAKE_CURRENT_SOURCE_DIR}/votca_compare_hdf5")
  set(HAS_HDF5_COMPARE ON CACHE BOOL "votca_compare_hdf5 found")
endif()

if(PYlxml_FOUND)
  add_executable(VOTCA::votca_compare_xml IMPORTED GLOBAL)
  set_property(TARGET VOTCA::votca_compare_xml PROPERTY IMPORTED_LOCATION "${CMAKE_CURRENT_SOURCE_DIR}/votca_compare_xml")
  set(HAS_XML_COMPARE ON CACHE BOOL "votca_compare_xml found")
endif()

add_executable(VOTCA::votca_compare_pdb IMPORTED GLOBAL)
set_property(TARGET VOTCA::votca_compare_pdb PROPERTY IMPORTED_LOCATION "${CMAKE_CURRENT_SOURCE_DIR}/votca_compare_pdb")

add_executable(VOTCA::votca_compare_mps IMPORTED GLOBAL)
set_property(TARGET VOTCA::votca_compare_mps PROPERTY IMPORTED_LOCATION "${CMAKE_CURRENT_SOURCE_DIR}/votca_compare_mps")

add_executable(VOTCA::votca_compare_crm IMPORTED GLOBAL)
set_property(TARGET VOTCA::votca_compare_crm PROPERTY IMPORTED_LOCATION "${CMAKE_CURRENT_SOURCE_DIR}/votca_compare_crm")

foreach(SCRIPT ${XTP_SCRIPTS}) 
  configure_file(${SCRIPT} ${CMAKE_CURRENT_BINARY_DIR}/${SCRIPT}.in2 @ONLY)
  add_custom_target(${SCRIPT}_build ALL DEPENDS ${CMAKE_CURRENT_BINARY_DIR}/${SCRIPT}.install)
  add_custom_command(OUTPUT ${SCRIPT}.install COMMAND ${CMAKE_COMMAND}
    -DINPUT="${SCRIPT}.in2" -DOUTPUT="${SCRIPT}.install"
    -DGIT_EXECUTABLE="${GIT_EXECUTABLE}"
    -DTOP_SOURCE_DIR="${PROJECT_SOURCE_DIR}" -P ${PROJECT_SOURCE_DIR}/CMakeModules/gitscript.cmake
    DEPENDS ${CMAKE_CURRENT_BINARY_DIR}/${SCRIPT}.in2 ${PROJECT_SOURCE_DIR}/CMakeModules/gitscript.cmake
    COMMENT "Generating ${SCRIPT}")
  set_property(DIRECTORY APPEND PROPERTY ADDITIONAL_MAKE_CLEAN_FILES ${SCRIPT}.install)
  install(PROGRAMS ${CMAKE_CURRENT_BINARY_DIR}/${SCRIPT}.install RENAME ${SCRIPT} DESTINATION ${CMAKE_INSTALL_BINDIR})
  # use the source script for man and rst as the version string gets removed
  if (BUILD_MANPAGES)
    add_custom_command(OUTPUT ${SCRIPT}.man
      COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_help2doc> --name ${CMAKE_CURRENT_SOURCE_DIR}/${SCRIPT} --format groff --out ${SCRIPT}.man --ispython
      COMMENT "Building ${SCRIPT} manpage"
      DEPENDS VOTCA::votca_help2doc)
    add_custom_target(${SCRIPT}_manpage DEPENDS ${SCRIPT}.man ${CMAKE_CURRENT_SOURCE_DIR}/${SCRIPT})
    add_dependencies(manpages ${SCRIPT}_manpage)
    install(FILES ${CMAKE_CURRENT_BINARY_DIR}/${SCRIPT}.man DESTINATION ${CMAKE_INSTALL_MANDIR}/man1 RENAME ${SCRIPT}.1)
  endif()
  if(SPHINX_FOUND)
    add_custom_command(OUTPUT ${VOTCA_SPHINX_DIR}/xtp/${SCRIPT}.rst
      COMMAND ${Python_EXECUTABLE} $<TARGET_FILE:VOTCA::votca_help2doc> --name ${CMAKE_CURRENT_SOURCE_DIR}/${SCRIPT} --format rst --out ${VOTCA_SPHINX_DIR}/xtp/${SCRIPT}.rst
      COMMENT "Building ${SCRIPT} rst doc"
      DEPENDS VOTCA::votca_help2doc ${CMAKE_CURRENT_SOURCE_DIR}/${SCRIPT})
    list(APPEND TOOLS_RST_FILES ${VOTCA_SPHINX_DIR}/xtp/${SCRIPT}.rst)
    string(REGEX REPLACE "." "^" _SCRIPT_UNDERLINE "${SCRIPT}")
    file(APPEND ${XTP_REFERENCE} "${SCRIPT}\n${_SCRIPT_UNDERLINE}\n\n.. include:: ${SCRIPT}.rst\n\n")
  endif()
endforeach(SCRIPT)

if(SPHINX_FOUND)
  add_custom_target(xtp-scripts-rst DEPENDS ${TOOLS_RST_FILES})
  add_dependencies(sphinx-deps xtp-scripts-rst)
endif()
