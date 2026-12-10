! module superlu_blas: interfaces to the (Fortran-77 style) BLAS routines
! that SuperLU calls.  They are bound to exactly the same symbols the C code
! calls (dgemm_, dtrsv_, ... -- slu_Cnames.h with the default ADD_ naming),
! with the same argument passing (everything by reference, character
! arguments as plain char* without hidden length arguments), so a Fortran
! call is the identical BLAS call that the C code makes:
!
!   C:        dtrsv_("L", "N", "U", &nsupc, &lusup[luptr], &nsupr, tempv, &incx);
!   Fortran:  call dtrsv("L", "N", "U", nsupc, lusup(luptr), nsupr, tempv, incx)
!
! All integer arguments are integer(blasint) (slu_blasint).  Pass array
! elements (lusup(luptr)) for the C idiom &lusup[luptr].
module superlu_blas
    use iso_c_binding, only: c_char
    use superlu_kinds, only: dp, blasint
    implicit none
    private

    public :: dasum, daxpy, dcopy, dgemm, dgemv, dnrm2, dscal, dswap, dtrsm, &
              dtrsv, idamax

    interface
        real(dp) function dasum(n, x, incx) bind(C, name="dasum_")
            import :: dp, blasint
            integer(blasint) :: n, incx
            real(dp) :: x(*)
        end function dasum

        subroutine daxpy(n, alpha, x, incx, y, incy) bind(C, name="daxpy_")
            import :: dp, blasint
            integer(blasint) :: n, incx, incy
            real(dp) :: alpha, x(*), y(*)
        end subroutine daxpy

        subroutine dcopy(n, x, incx, y, incy) bind(C, name="dcopy_")
            import :: dp, blasint
            integer(blasint) :: n, incx, incy
            real(dp) :: x(*), y(*)
        end subroutine dcopy

        subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, &
                         beta, c, ldc) bind(C, name="dgemm_")
            import :: dp, blasint, c_char
            character(kind=c_char) :: transa, transb
            integer(blasint) :: m, n, k, lda, ldb, ldc
            real(dp) :: alpha, beta, a(*), b(*), c(*)
        end subroutine dgemm

        subroutine dgemv(trans, m, n, alpha, a, lda, x, incx, beta, y, incy) &
                bind(C, name="dgemv_")
            import :: dp, blasint, c_char
            character(kind=c_char) :: trans
            integer(blasint) :: m, n, lda, incx, incy
            real(dp) :: alpha, beta, a(*), x(*), y(*)
        end subroutine dgemv

        real(dp) function dnrm2(n, x, incx) bind(C, name="dnrm2_")
            import :: dp, blasint
            integer(blasint) :: n, incx
            real(dp) :: x(*)
        end function dnrm2

        subroutine dscal(n, alpha, x, incx) bind(C, name="dscal_")
            import :: dp, blasint
            integer(blasint) :: n, incx
            real(dp) :: alpha, x(*)
        end subroutine dscal

        subroutine dswap(n, x, incx, y, incy) bind(C, name="dswap_")
            import :: dp, blasint
            integer(blasint) :: n, incx, incy
            real(dp) :: x(*), y(*)
        end subroutine dswap

        subroutine dtrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, &
                         ldb) bind(C, name="dtrsm_")
            import :: dp, blasint, c_char
            character(kind=c_char) :: side, uplo, transa, diag
            integer(blasint) :: m, n, lda, ldb
            real(dp) :: alpha, a(*), b(*)
        end subroutine dtrsm

        subroutine dtrsv(uplo, trans, diag, n, a, lda, x, incx) &
                bind(C, name="dtrsv_")
            import :: dp, blasint, c_char
            character(kind=c_char) :: uplo, trans, diag
            integer(blasint) :: n, lda, incx
            real(dp) :: a(*), x(*)
        end subroutine dtrsv

        integer(blasint) function idamax(n, x, incx) bind(C, name="idamax_")
            import :: blasint, dp
            integer(blasint) :: n, incx
            real(dp) :: x(*)
        end function idamax
    end interface

end module superlu_blas
