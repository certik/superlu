!> Translation of SRC/ilu_heap_relax_snode.c.
!>
!> ilu_heap_relax_snode: identify the initial relaxed supernodes for an
!> etree that may not be postordered (only heap-ordered).

subroutine ilu_heap_relax_snode(n, et, relax_columns, descendants, relax_end, &
                                relax_fsupc) bind(C, name="ilu_heap_relax_snode")
    use iso_c_binding, only: c_int, c_ptr, c_f_pointer
    use superlu_types, only: SLU_EMPTY
    use superlu_api, only: TreePostorder, ifill, superlu_free
    implicit none

    integer(c_int), value :: n
    integer(c_int) :: et(0:*)
    integer(c_int), value :: relax_columns
    integer(c_int) :: descendants(0:*)
    integer(c_int) :: relax_end(0:*)
    integer(c_int) :: relax_fsupc(0:*)

    integer(c_int) :: i, j, k, l, f, parent, snode_start
    integer(c_int), allocatable :: iwork(:), inv_post(:), et_save(:)
    type(c_ptr) :: post_ptr
    integer(c_int), pointer :: post(:)

    allocate(iwork(0:n), inv_post(0:n), et_save(0:n-1))

    ! Post order etree
    post_ptr = TreePostorder(n, et)
    call c_f_pointer(post_ptr, post, [n + 1])
    post(0:n) => post
    do i = 0, n
        inv_post(post(i)) = i
    end do

    ! Renumber etree in postorder
    do i = 0, n - 1
        iwork(post(i)) = post(et(i))
        et_save(i) = et(i)  ! Save the original etree
    end do
    do i = 0, n - 1
        et(i) = iwork(i)
    end do

    ! Compute the number of descendants of each node in the etree
    call ifill(relax_end, n, SLU_EMPTY)
    call ifill(relax_fsupc, n, SLU_EMPTY)
    do j = 0, n - 1
        descendants(j) = 0
    end do
    do j = 0, n - 1
        parent = et(j)
        if (parent /= n) then  ! not the dummy root
            descendants(parent) = descendants(parent) + descendants(j) + 1
        end if
    end do

    ! Identify the relaxed supernodes by postorder traversal of the etree.
    f = 0
    j = 0
    do while (j < n)
        parent = et(j)
        snode_start = j
        do while (parent /= n)
            if (.not. (descendants(parent) < relax_columns)) exit
            j = parent
            parent = et(j)
        end do
        ! Found a supernode in postordered etree; j is the last column.
        k = n
        do i = snode_start, j
            k = min(k, inv_post(i))
        end do
        l = inv_post(j)
        if ((l - k) == (j - snode_start)) then
            ! It's also a supernode in the original etree
            relax_end(k) = l  ! Last column is recorded
            relax_fsupc(f) = k
            f = f + 1
        else
            do i = snode_start, j
                l = inv_post(i)
                if (descendants(i) == 0) then
                    relax_end(l) = l
                    relax_fsupc(f) = l
                    f = f + 1
                end if
            end do
        end if
        j = j + 1
        ! Search for a new leaf
        do while (j < n)
            if (descendants(j) == 0) exit
            j = j + 1
        end do
    end do

    ! Recover the original etree
    do i = 0, n - 1
        et(i) = et_save(i)
    end do

    call superlu_free(post_ptr)
    deallocate(iwork, inv_post, et_save)
end subroutine ilu_heap_relax_snode
