!> Translation of SRC/ilu_relax_snode.c.
!>
!> ilu_relax_snode: identify the initial relaxed supernodes, assuming that
!> the matrix has been reordered according to the postorder of the etree.

subroutine ilu_relax_snode(n, et, relax_columns, descendants, relax_end, &
                           relax_fsupc) bind(C, name="ilu_relax_snode")
    use iso_c_binding, only: c_int
    use superlu_types, only: SLU_EMPTY
    use superlu_api, only: ifill
    implicit none

    integer(c_int), value :: n
    integer(c_int) :: et(0:*)
    integer(c_int), value :: relax_columns
    integer(c_int) :: descendants(0:*)
    integer(c_int) :: relax_end(0:*)
    integer(c_int) :: relax_fsupc(0:*)

    integer(c_int) :: j, f, parent, snode_start

    call ifill(relax_end, n, SLU_EMPTY)
    call ifill(relax_fsupc, n, SLU_EMPTY)
    do j = 0, n - 1
        descendants(j) = 0
    end do

    ! Compute the number of descendants of each node in the etree
    do j = 0, n - 1
        parent = et(j)
        if (parent /= n) then  ! not the dummy root
            descendants(parent) = descendants(parent) + descendants(j) + 1
        end if
    end do

    ! Identify the relaxed supernodes by postorder traversal of the etree.
    j = 0
    f = 0
    do while (j < n)
        parent = et(j)
        snode_start = j
        do while (parent /= n)
            if (.not. (descendants(parent) < relax_columns)) exit
            j = parent
            parent = et(j)
        end do
        ! Found a supernode with j being the last column.
        relax_end(snode_start) = j  ! Last column is recorded
        j = j + 1
        relax_fsupc(f) = snode_start
        f = f + 1
        ! Search for a new leaf
        do while (j < n)
            if (descendants(j) == 0) exit
            j = j + 1
        end do
    end do
end subroutine ilu_relax_snode
