!> Translation of SRC/superlu_timer.c (the default, gettimeofday branch).
!>
!> SuperLU_timer_: returns the wall-clock time in seconds.
function SuperLU_timer_() bind(C, name="SuperLU_timer_") result(tmp)
    use iso_c_binding, only: c_double, c_int, c_null_ptr
    use superlu_libc, only: libc_timeval, libc_gettimeofday
    implicit none
    real(c_double) :: tmp
    type(libc_timeval) :: tp
    integer(c_int) :: ierr

    ierr = libc_gettimeofday(tp, c_null_ptr)
    tmp = real(tp%tv_sec, c_double) + real(tp%tv_usec, c_double)/1000000.0_c_double
end function SuperLU_timer_
