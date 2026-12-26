# Reading LHAPDF grid files without LHAPDF. A library of its own: it depends
# on neither LHAPDF nor the main hoppet library.
set(LHAGRID_SOURCES hoppet_lhagrid.f90 hoppet_lhagrid_c.f90)

add_library(hoppet_lhagrid SHARED ${LHAGRID_SOURCES})
add_library(hoppet_lhagrid_static STATIC ${LHAGRID_SOURCES})
set_target_properties(hoppet_lhagrid PROPERTIES SOVERSION 0.0.0
  Fortran_MODULE_DIRECTORY ${PROJECT_BINARY_DIR}/${CMAKE_INSTALL_INCLUDEDIR}/hoppet_lhagrid_shared)
set_target_properties(hoppet_lhagrid_static PROPERTIES OUTPUT_NAME hoppet_lhagrid POSITION_INDEPENDENT_CODE ON
  # this directory is installed with the .mod files of hoppet
  Fortran_MODULE_DIRECTORY ${PROJECT_BINARY_DIR}/${CMAKE_INSTALL_INCLUDEDIR}/hoppet)
foreach(lib hoppet_lhagrid hoppet_lhagrid_static)
  set_target_properties(${lib} PROPERTIES EXPORT_NAME hoppet::${lib}
    ARCHIVE_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/${CMAKE_INSTALL_LIBDIR}/$<0:>
    LIBRARY_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/${CMAKE_INSTALL_LIBDIR}/$<0:>)
  target_include_directories(${lib} PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/${CMAKE_INSTALL_INCLUDEDIR}/hoppet>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}> $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/hoppet>)
  add_library(hoppet::${lib} ALIAS ${lib})
endforeach()

install(TARGETS hoppet_lhagrid hoppet_lhagrid_static EXPORT hoppetTargets DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(FILES hoppet_lhagrid.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

if (HOPPET_ENABLE_TESTING)
  # keep the .mod files of the tests out of the installed directory
  set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/test_modules)

  add_executable(test_lhagrid tests/test_lhagrid.f90)
  target_link_libraries(test_lhagrid hoppet_lhagrid_static)
  find_package(OpenMP COMPONENTS Fortran)      # only for the thread-safety check
  if (OpenMP_Fortran_FOUND)
    target_link_libraries(test_lhagrid OpenMP::OpenMP_Fortran)
  endif()
  add_test(NAME lhagrid COMMAND test_lhagrid)

  add_executable(test_lhagrid_c tests/test_lhagrid_c.c)
  target_link_libraries(test_lhagrid_c hoppet_lhagrid)
  add_test(NAME lhagrid_c COMMAND test_lhagrid_c)
  set_tests_properties(lhagrid   PROPERTIES FIXTURES_SETUP lhagrid_sets)
  set_tests_properties(lhagrid_c PROPERTIES FIXTURES_REQUIRED lhagrid_sets
    ENVIRONMENT "LHAPDF_DATA_PATH=lhagrid_test_sets")

  # comparisons with LHAPDF itself, where it is available
  find_package(LHAPDF)
  if (LHAPDF_FOUND)
    add_executable(compare_lhapdf tests/compare_lhapdf.f90)
    target_link_libraries(compare_lhapdf hoppet_lhagrid_static LHAPDF::LHAPDF)
    add_executable(bench_lhagrid tests/bench_lhagrid.f90)
    target_link_libraries(bench_lhagrid hoppet_lhagrid_static hoppet::hoppet_static LHAPDF::LHAPDF)
    set_target_properties(compare_lhapdf bench_lhagrid PROPERTIES LINKER_LANGUAGE Fortran)
    add_test(NAME lhagrid_vs_lhapdf COMMAND compare_lhapdf)
    set_tests_properties(lhagrid_vs_lhapdf PROPERTIES SKIP_RETURN_CODE 77)

    # the same sets read by hoppet alone, in a program without LHAPDF
    add_library(hoppet_table_test OBJECT tests/hoppet_table.f90)
    add_executable(read_hoppet_only tests/read_hoppet_only.f90 $<TARGET_OBJECTS:hoppet_table_test>)
    target_link_libraries(read_hoppet_only hoppet_lhagrid_static hoppet::hoppet_static)
    add_executable(compare_hoppet_only tests/compare_hoppet_only.f90 $<TARGET_OBJECTS:hoppet_table_test>)
    target_link_libraries(compare_hoppet_only hoppet::hoppet_static LHAPDF::LHAPDF)
    set_target_properties(read_hoppet_only compare_hoppet_only PROPERTIES LINKER_LANGUAGE Fortran)
    add_dependencies(read_hoppet_only hoppet_table_test)
    add_dependencies(compare_hoppet_only hoppet_table_test read_hoppet_only)
    add_test(NAME hoppet_only_vs_lhapdf COMMAND compare_hoppet_only $<TARGET_FILE:read_hoppet_only>)
    set_tests_properties(hoppet_only_vs_lhapdf PROPERTIES SKIP_RETURN_CODE 77)
  endif()
endif()
