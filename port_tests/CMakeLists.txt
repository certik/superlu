# Port verification helpers (see FORTRAN_PORT.md, "Verification").
# Included from the top-level CMakeLists.txt when enable_tests is ON.
# The coverage drivers are plain C and are built in both the C reference
# build (enable_fortran_impl=OFF) and the Fortran build; port_tests/compare.sh
# runs them on both and diffs the outputs.

include_directories(${SuperLU_SOURCE_DIR}/SRC)

foreach(drv cov_readers cov_perm cov_gssvx cov_util cov_ilu)
  add_executable(${drv} ${drv}.c)
  target_link_libraries(${drv} superlu)
  if (NOT WIN32)
    target_link_libraries(${drv} m)
  endif()
endforeach()

# Struct layout check: C offsetof/sizeof vs. Fortran bind(C) types.
if(enable_fortran_impl)
  add_executable(layout_c layout_check/layout_c.c)
  target_link_libraries(layout_c superlu)
  add_executable(layout_f layout_check/layout_f.f90)
  target_link_libraries(layout_f superlu)
  target_include_directories(layout_f PRIVATE ${SuperLU_BINARY_DIR}/SRC/fortran_modules)
  add_dependencies(layout_f superlu)
  add_test(NAME port_layout_check
    COMMAND ${CMAKE_COMMAND} -DC_EXE=$<TARGET_FILE:layout_c>
            -DF_EXE=$<TARGET_FILE:layout_f>
            -P ${CMAKE_CURRENT_SOURCE_DIR}/layout_check/compare.cmake)

  # printf compatibility of module superlu_fmt
  add_executable(fmt_c fmt_check/fmt_c.c)
  add_executable(fmt_f fmt_check/fmt_f.f90)
  target_link_libraries(fmt_f superlu)
  target_include_directories(fmt_f PRIVATE ${SuperLU_BINARY_DIR}/SRC/fortran_modules)
  add_dependencies(fmt_f superlu)
  add_test(NAME port_fmt_check
    COMMAND ${CMAKE_COMMAND} -DC_EXE=$<TARGET_FILE:fmt_c>
            -DF_EXE=$<TARGET_FILE:fmt_f>
            -P ${CMAKE_CURRENT_SOURCE_DIR}/layout_check/compare.cmake)
endif()
