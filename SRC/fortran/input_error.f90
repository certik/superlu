!> Translation of SRC/input_error.c.
!>
!> input_error: error handler for input parameters.
!>   printf("** On entry to %6s, parameter number %2d had an illegal value\n",
!>          srname, *info);
subroutine input_error(srname, info) bind(C, name="input_error")
    use iso_c_binding, only: c_char, c_int
    use superlu_libc, only: slu_print, f_string, NL
    use superlu_fmt, only: fmt_s, fmt_d
    implicit none
    character(kind=c_char), intent(in) :: srname(*)
    integer(c_int), intent(in) :: info

    call slu_print("** On entry to " // fmt_s(f_string(srname), 6) // &
                   ", parameter number " // fmt_d(info, 2) // &
                   " had an illegal value" // NL)
end subroutine input_error
