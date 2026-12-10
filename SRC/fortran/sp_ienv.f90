!> Translation of SRC/sp_ienv.c.
!>
!> sp_ienv() chooses machine-dependent parameters for the local environment:
!>   1: panel size w
!>   2: relaxation parameter relax
!>   3: maximum size for a supernode in complete LU
!>   4: minimum row dimension for 2-D blocking
!>   5: minimum column dimension for 2-D blocking
!>   6: estimated fills factor for L and U, compared with A
!>   7: maximum size for a supernode in ILU
integer(c_int) function sp_ienv(ispec) bind(C, name="sp_ienv")
    use iso_c_binding, only: c_int, c_null_char
    use superlu_api, only: input_error
    implicit none
    integer(c_int), value :: ispec
    integer(c_int) :: i

    select case (ispec)
    case (1)
        sp_ienv = 20
        return
    case (2)
        sp_ienv = 10
        return
    case (3)
        sp_ienv = 200
        return
    case (4)
        sp_ienv = 200
        return
    case (5)
        sp_ienv = 100
        return
    case (6)
        sp_ienv = 30
        return
    case (7)
        sp_ienv = 10
        return
    end select

    ! Invalid value for ISPEC
    i = 1
    call input_error("sp_ienv" // c_null_char, i)
    sp_ienv = 0
end function sp_ienv
