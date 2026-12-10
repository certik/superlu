! module superlu_fmt: printf-compatible number formatting.
!
! The comparison harness diffs the output of the Fortran build against the C
! build, so library output must be formatted exactly like C's printf.  These
! functions return the same text as the corresponding printf conversion:
!
!   fmt_d(i [, w])        %d / %wd / %-wd (w < 0)    integer(c_int) or int64
!   fmt_e(x [, p, w])     %.pe  / %w.pe              (default p = 6)
!   fmt_f(x [, p, w])     %.pf  / %w.pf
!   fmt_g(x [, p, w])     %.pg  / %w.pg
!   fmt_s(s, w)           %ws  / %-ws (w < 0)
!
! A negative width means left-justified (the '-' flag).  Example:
!   printf("%s: nnz %8d, rcond %e\n", name, nnz, rcond)
!   call slu_print(name // ": nnz " // fmt_d(nnz, 8) // ", rcond " // &
!                  fmt_e(rcond) // NL)
! float arguments of printf are promoted to double; pass real(x, dp).
module superlu_fmt
    use iso_c_binding, only: c_int, c_int64_t, c_double
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
    implicit none
    private

    public :: fmt_d, fmt_e, fmt_f, fmt_g, fmt_s

    interface fmt_d
        module procedure fmt_d_int32, fmt_d_int64
    end interface fmt_d

contains

    !> Pad s to |w| characters: right-justify for w > 0, left for w < 0.
    function pad(s, w) result(r)
        character(len=*), intent(in) :: s
        integer, intent(in) :: w
        character(len=:), allocatable :: r
        integer :: n
        n = abs(w)
        if (len(s) >= n) then
            r = s
        else if (w > 0) then
            r = repeat(" ", n - len(s)) // s
        else
            r = s // repeat(" ", n - len(s))
        end if
    end function pad

    function fmt_s(s, w) result(r)
        character(len=*), intent(in) :: s
        integer, intent(in) :: w
        character(len=:), allocatable :: r
        r = pad(s, w)
    end function fmt_s

    function fmt_d_int64(i, w) result(r)
        integer(c_int64_t), intent(in) :: i
        integer, intent(in), optional :: w
        character(len=:), allocatable :: r
        character(len=40) :: buf
        write(buf, "(i0)") i
        r = trim(buf)
        if (present(w)) r = pad(r, w)
    end function fmt_d_int64

    function fmt_d_int32(i, w) result(r)
        integer(c_int), intent(in) :: i
        integer, intent(in), optional :: w
        character(len=:), allocatable :: r
        r = fmt_d_int64(int(i, c_int64_t), w)
    end function fmt_d_int32

    !> sign bit of x (also for -0.0 and -nan)
    logical function signbit(x)
        real(c_double), intent(in) :: x
        signbit = transfer(x, 0_c_int64_t) < 0
    end function signbit

    !> "nan", "-nan", "inf", "-inf" like glibc
    function nonfinite(x) result(r)
        real(c_double), intent(in) :: x
        character(len=:), allocatable :: r
        if (ieee_is_nan(x)) then
            r = "nan"
        else
            r = "inf"
        end if
        if (signbit(x)) r = "-" // r
    end function nonfinite

    !> %.pe without width; also returns the decimal exponent
    function e_core(x, p, expo) result(r)
        real(c_double), intent(in) :: x
        integer, intent(in) :: p
        integer, intent(out) :: expo
        character(len=:), allocatable :: r
        character(len=64) :: fm
        character(len=400) :: buf
        character(len=:), allocatable :: mant
        integer :: ie
        write(fm, "(a,i0,a,i0,a)") "(es", p + 12, ".", p, "e4)"
        write(buf, fm) x
        buf = adjustl(buf)
        ie = index(buf, "E")
        mant = buf(1:ie-1)
        read(buf(ie+1:), *) expo
        if (p == 0) then
            ! Fortran writes "1.", C writes "1"
            if (mant(len(mant):len(mant)) == ".") mant = mant(1:len(mant)-1)
        end if
        if (abs(expo) < 10) then
            write(buf, "(i2.2)") abs(expo)
        else
            write(buf, "(i0)") abs(expo)
        end if
        if (expo < 0) then
            r = mant // "e-" // trim(buf)
        else
            r = mant // "e+" // trim(buf)
        end if
    end function e_core

    function fmt_e(x, p, w) result(r)
        real(c_double), intent(in) :: x
        integer, intent(in), optional :: p, w
        character(len=:), allocatable :: r
        integer :: prec, expo
        prec = 6
        if (present(p)) prec = p
        if (.not. ieee_is_finite(x)) then
            r = nonfinite(x)
        else
            r = e_core(x, prec, expo)
        end if
        if (present(w)) r = pad(r, w)
    end function fmt_e

    !> %.pf without width
    function f_core(x, p) result(r)
        real(c_double), intent(in) :: x
        integer, intent(in) :: p
        character(len=:), allocatable :: r
        character(len=64) :: fm
        character(len=800) :: buf
        write(fm, "(a,i0,a,i0,a)") "(f", 330 + p, ".", p, ")"
        write(buf, fm) x
        r = trim(adjustl(buf))
        ! Fortran may omit the leading zero ("-.5", ".5"); C never does.
        if (r(1:1) == ".") then
            r = "0" // r
        else if (len(r) >= 2) then
            if (r(1:2) == "-.") r = "-0" // r(2:)
        end if
        if (p == 0) then
            if (r(len(r):len(r)) == ".") r = r(1:len(r)-1)
        end if
        ! C keeps the sign of negative values that round to zero ("-0.00"),
        ! and of -0.0; gfortran does the same.
    end function f_core

    function fmt_f(x, p, w) result(r)
        real(c_double), intent(in) :: x
        integer, intent(in), optional :: p, w
        character(len=:), allocatable :: r
        integer :: prec
        prec = 6
        if (present(p)) prec = p
        if (.not. ieee_is_finite(x)) then
            r = nonfinite(x)
        else
            r = f_core(x, prec)
        end if
        if (present(w)) r = pad(r, w)
    end function fmt_f

    !> remove trailing zeros of the fraction (and a trailing '.')
    function strip_zeros(s) result(r)
        character(len=*), intent(in) :: s
        character(len=:), allocatable :: r
        integer :: n
        r = s
        if (index(r, ".") == 0) return
        n = len(r)
        do while (r(n:n) == "0")
            n = n - 1
        end do
        if (r(n:n) == ".") n = n - 1
        r = r(1:n)
    end function strip_zeros

    function fmt_g(x, p, w) result(r)
        real(c_double), intent(in) :: x
        integer, intent(in), optional :: p, w
        character(len=:), allocatable :: r, e
        integer :: prec, expo, ie
        prec = 6
        if (present(p)) prec = p
        if (prec == 0) prec = 1
        if (.not. ieee_is_finite(x)) then
            r = nonfinite(x)
        else
            e = e_core(x, prec - 1, expo)
            if (expo < prec .and. expo >= -4) then
                r = strip_zeros(f_core(x, prec - 1 - expo))
            else
                ie = index(e, "e")
                r = strip_zeros(e(1:ie-1)) // e(ie:)
            end if
        end if
        if (present(w)) r = pad(r, w)
    end function fmt_g

end module superlu_fmt
