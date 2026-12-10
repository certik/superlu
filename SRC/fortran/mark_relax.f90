!> Translation of SRC/mark_relax.c.
!>
!> mark_relax() - record the rows used by the relaxed supernodes.

function mark_relax(n, relax_end, relax_fsupc, xa_begin, xa_end, asub, &
                    marker) bind(C, name="mark_relax") result(res)
    use iso_c_binding, only: c_int
    use superlu_kinds, only: int_t
    use superlu_types, only: SLU_EMPTY
    implicit none
    integer(c_int), value :: n
    integer(c_int), intent(in) :: relax_end(0:*)
    integer(c_int), intent(in) :: relax_fsupc(0:*)
    integer(int_t), intent(in) :: xa_begin(0:*)
    integer(int_t), intent(in) :: xa_end(0:*)
    integer(int_t), intent(in) :: asub(0:*)
    integer(c_int), intent(inout) :: marker(0:*)
    integer(c_int) :: res

    integer(c_int) :: jcol, kcol
    integer(int_t) :: i, j, k

    i = 0
    do while (i < int(n, int_t))
        if (relax_fsupc(i) == SLU_EMPTY) exit
        jcol = relax_fsupc(i)  ! first column
        kcol = relax_end(jcol) ! last column
        do j = int(jcol, int_t), int(kcol, int_t)
            do k = xa_begin(j), xa_end(j) - 1
                marker(asub(k)) = jcol
            end do
        end do
        i = i + 1
    end do
    res = int(i, c_int)
end function mark_relax
