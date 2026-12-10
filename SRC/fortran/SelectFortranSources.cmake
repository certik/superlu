# Included from SRC/CMakeLists.txt when enable_fortran_impl is ON.
#
# Input:  sources_shared, sources_s, sources_d, sources_c, sources_z
#         (the C source lists of SRC/CMakeLists.txt)
# Output: sources (the list passed to add_library(superlu))
#
# For every C file <name>.c of the lists the implementation is chosen
# automatically, by file existence (translators only ADD files, they never
# edit CMake):
#   1. SRC/fortran/<name>.f90, if it exists;
#   2. for an entry of a precision list (s/d/c/z) whose precision is listed
#      in SUPERLU_FORTRAN_PRECISIONS: SRC/fortran/templates/x<rest>.fypp,
#      where <name> = <p><rest> or ilu_<p><rest> (-> ilu_x<rest>.fypp); it is
#      run through fypp at build time into <build>/SRC/fortran/<name>.f90;
#   3. otherwise SRC/<name>.c.
# The infrastructure modules (superlu_config/kinds/types/api/libc/fmt/blas)
# are always compiled in.

set(SUPERLU_FORTRAN_PRECISIONS "d" CACHE STRING
  "Precisions (subset of s;d;c;z) whose fypp templates are instantiated")

find_program(FYPP_EXECUTABLE fypp)

set(_fdir ${CMAKE_CURRENT_SOURCE_DIR}/fortran)
set(_fbin ${CMAKE_CURRENT_BINARY_DIR}/fortran)
file(MAKE_DIRECTORY ${_fbin})

# ---- configured module ----------------------------------------------------
if(XSDK_INDEX_SIZE EQUAL 64)
  set(SUPERLU_F_INDEX_BITS 64)
  set(SUPERLU_F_COLAMD_PREFIX "colamd_l")
  set(SUPERLU_F_SYMAMD_PREFIX "symamd_l")
else()
  set(SUPERLU_F_INDEX_BITS 32)
  set(SUPERLU_F_COLAMD_PREFIX "colamd")
  set(SUPERLU_F_SYMAMD_PREFIX "symamd")
endif()
if((DEFINED use_ilp64 AND use_ilp64) OR CMAKE_C_FLAGS MATCHES "-Duse_ilp64=true")
  set(SUPERLU_F_BLASINT_BITS 64)
else()
  set(SUPERLU_F_BLASINT_BITS 32)
endif()
if(HAVE_METIS)
  set(SUPERLU_F_HAVE_METIS ".true.")
else()
  set(SUPERLU_F_HAVE_METIS ".false.")
endif()
if(BLAS_FOUND)
  set(SUPERLU_F_USE_VENDOR_BLAS ".true.")
else()
  set(SUPERLU_F_USE_VENDOR_BLAS ".false.")
endif()
if(HAVE_COLAMD)
  set(SUPERLU_F_HAVE_COLAMD ".true.")
else()
  set(SUPERLU_F_HAVE_COLAMD ".false.")
endif()
configure_file(${_fdir}/superlu_config.f90.in ${_fbin}/superlu_config.f90 @ONLY)
configure_file(${_fdir}/superlu_api.f90.in ${_fbin}/superlu_api.f90 @ONLY)

set(_infra
  ${_fbin}/superlu_config.f90
  ${_fdir}/superlu_kinds.f90
  ${_fdir}/superlu_types.f90
  ${_fdir}/superlu_libc.f90
  ${_fdir}/superlu_fmt.f90
  ${_fdir}/superlu_blas.f90
  ${_fbin}/superlu_api.f90
)

# ---- per-file selection ---------------------------------------------------
set(SUPERLU_FORTRAN_FILES "")   # for the configure summary
set(_new_sources "")
foreach(_p shared s d c z)
  foreach(_src IN LISTS sources_${_p})
    get_filename_component(_base ${_src} NAME_WE)
    set(_tmpl "")
    if(NOT _p STREQUAL "shared" AND _p IN_LIST SUPERLU_FORTRAN_PRECISIONS)
      if(_base MATCHES "^ilu_${_p}(.+)$")
        set(_tmpl "ilu_x${CMAKE_MATCH_1}")
      elseif(_base MATCHES "^${_p}(.+)$")
        set(_tmpl "x${CMAKE_MATCH_1}")
      endif()
    endif()
    if(EXISTS ${_fdir}/${_base}.f90)
      list(APPEND _new_sources ${_fdir}/${_base}.f90)
      list(APPEND SUPERLU_FORTRAN_FILES ${_base})
    elseif(_tmpl AND EXISTS ${_fdir}/templates/${_tmpl}.fypp)
      if(NOT FYPP_EXECUTABLE)
        message(FATAL_ERROR "fypp is required to build ${_tmpl}.fypp (pixi provides it)")
      endif()
      if(_p STREQUAL "s")
        set(_defs "-DP='s'" "-DT='real(sp)'" "-DK='sp'" "-DCMPLX=False")
      elseif(_p STREQUAL "d")
        set(_defs "-DP='d'" "-DT='real(dp)'" "-DK='dp'" "-DCMPLX=False")
      elseif(_p STREQUAL "c")
        set(_defs "-DP='c'" "-DT='complex(sp)'" "-DK='sp'" "-DCMPLX=True")
      else()
        set(_defs "-DP='z'" "-DT='complex(dp)'" "-DK='dp'" "-DCMPLX=True")
      endif()
      add_custom_command(
        OUTPUT ${_fbin}/${_base}.f90
        COMMAND ${FYPP_EXECUTABLE} -n ${_defs}
                ${_fdir}/templates/${_tmpl}.fypp ${_fbin}/${_base}.f90
        DEPENDS ${_fdir}/templates/${_tmpl}.fypp
        COMMENT "fypp ${_tmpl}.fypp -> ${_base}.f90"
        VERBATIM)
      list(APPEND _new_sources ${_fbin}/${_base}.f90)
      list(APPEND SUPERLU_FORTRAN_FILES ${_base})
    else()
      list(APPEND _new_sources ${_src})
    endif()
  endforeach()
endforeach()

set(sources ${_infra} ${_new_sources})
list(LENGTH SUPERLU_FORTRAN_FILES _nf)
message(STATUS "SuperLU Fortran implementation: ${_nf} file(s) in Fortran: ${SUPERLU_FORTRAN_FILES}")

# Fortran compilation settings for the superlu target (directory scope, so
# they apply to targets created after this point in SRC/).
set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/fortran_modules)
# -frecursive: keep the C code's reentrancy (no static local arrays).
# -ffp-contract=off: same as C in ISO mode (-std=c99), no FMA contraction.
add_compile_options(
  "$<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<Fortran_COMPILER_ID:GNU>>:-frecursive;-ffp-contract=off>")
