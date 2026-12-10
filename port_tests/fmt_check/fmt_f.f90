! Prints the same as fmt_c.c using module superlu_fmt; outputs must match.
program fmt_check_f
    use iso_c_binding, only: c_int, c_int64_t, c_double
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, &
        ieee_positive_inf, ieee_negative_inf
    use superlu_fmt, only: fmt_d, fmt_e, fmt_f, fmt_g, fmt_s
    implicit none
    real(c_double) :: v(31), x, nan
    integer(c_int) :: iv(6)
    integer :: i
    nan = ieee_value(1.0_c_double, ieee_quiet_nan)
    v = [0.0_c_double, -0.0_c_double, 1.0_c_double, -1.0_c_double, 0.5_c_double, &
         0.125_c_double, 2.5_c_double, 1.5_c_double, 0.1_c_double, 1.0_c_double/3.0_c_double, &
         123456.789_c_double, -9.87654321e-5_c_double, 9.9999995e-5_c_double, &
         0.000123456_c_double, 1e15_c_double, 1e16_c_double, 123456789012.0_c_double, &
         1e100_c_double, -1e-300_c_double, transfer(1_c_int64_t, 1.0_c_double), huge(1.0_c_double), &
         tiny(1.0_c_double), 999999.5_c_double, 9.5_c_double, 0.95_c_double, &
         99.995_c_double, 1e-5_c_double, nan, -nan, &
         ieee_value(1.0_c_double, ieee_positive_inf), &
         ieee_value(1.0_c_double, ieee_negative_inf)]
    iv = [0, -5, 7, 123, -2147483647, 2147483647]
    do i = 1, size(v)
        x = v(i)
        print "(a)", "[" // fmt_e(x) // "][" // fmt_e(x, 3) // "][" // fmt_e(x, 0) // "][" // &
            fmt_e(x, 4, 12) // "][" // fmt_e(x, 2, -12) // "]"
        print "(a)", "[" // fmt_f(x) // "][" // fmt_f(x, 2) // "][" // fmt_f(x, 0) // "][" // &
            fmt_f(x, 2, 8) // "][" // fmt_f(x, 3, -10) // "]"
        print "(a)", "[" // fmt_g(x) // "][" // fmt_g(x, 3) // "][" // fmt_g(x, 10) // "][" // &
            fmt_g(x, 17) // "][" // fmt_g(x, 6, 12) // "][" // fmt_g(x, 6, -12) // "][" // &
            fmt_g(x, 0) // "][" // fmt_g(x, 1) // "]"
    end do
    do i = 1, 6
        print "(a)", "[" // fmt_d(iv(i)) // "][" // fmt_d(iv(i), 2) // "][" // fmt_d(iv(i), 6) // &
            "][" // fmt_d(iv(i), -6) // "][" // fmt_d(int(iv(i), c_int64_t) * 3) // "]"
    end do
    print "(a)", "[" // fmt_s("dmach", 6) // "][" // fmt_s("ab", -6) // "][" // &
        fmt_s("toolong", 2) // "][" // fmt_s("", 0) // "]"
end program fmt_check_f
