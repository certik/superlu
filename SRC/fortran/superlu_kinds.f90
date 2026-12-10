! Kind parameters used throughout the Fortran implementation of SuperLU.
!
!   dp      : C double              (real(dp))
!   sp      : C float               (real(sp))
!   int_t   : SuperLU int_t         (int, or int64_t if XSDK_INDEX_SIZE == 64)
!   blasint : slu_blasint           (int, or int64_t if use_ilp64 == true)
!
! C `int` is always integer(c_int) (from iso_c_binding), never int_t.
module superlu_kinds
    use iso_c_binding, only: c_int, c_int64_t, c_double, c_float
    use superlu_config, only: SUPERLU_INDEX_BITS, SUPERLU_BLASINT_BITS
    implicit none
    private

    integer, parameter, public :: dp = c_double
    integer, parameter, public :: sp = c_float

    integer, parameter, public :: int_t = merge(c_int64_t, c_int, &
                                                SUPERLU_INDEX_BITS == 64)
    integer, parameter, public :: blasint = merge(c_int64_t, c_int, &
                                                  SUPERLU_BLASINT_BITS == 64)
end module superlu_kinds
