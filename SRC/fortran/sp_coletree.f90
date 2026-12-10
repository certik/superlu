!> Translation of SRC/sp_coletree.c.
!>
!> Elimination tree computation and layout routines:
!>   - sp_coletree: nonsymmetric column elimination tree (A'*A)
!>   - TreePostorder: postorder a tree (non-recursive DFS)
!>   - sp_symetree: symmetric elimination tree

module sp_coletree_mod
    use iso_c_binding, only: c_int
    implicit none
    private
    public :: dsu_make_set, dsu_link, dsu_find, nr_etdfs

contains

    integer(c_int) function dsu_make_set(i, pp)
        integer(c_int), intent(in) :: i
        integer(c_int), intent(inout) :: pp(0:)
        pp(i) = i
        dsu_make_set = i
    end function dsu_make_set

    integer(c_int) function dsu_link(s, t, pp)
        integer(c_int), intent(in) :: s, t
        integer(c_int), intent(inout) :: pp(0:)
        pp(s) = t
        dsu_link = t
    end function dsu_link

    !> Path halving find
    integer(c_int) function dsu_find(i_in, pp)
        integer(c_int), intent(in) :: i_in
        integer(c_int), intent(inout) :: pp(0:)
        integer(c_int) :: i, p, gp

        i = i_in
        p = pp(i)
        gp = pp(p)
        do while (gp /= p)
            pp(i) = gp
            i = gp
            p = pp(i)
            gp = pp(p)
        end do
        dsu_find = p
    end function dsu_find

    !> Depth-first search from vertex n (no recursion).
    subroutine nr_etdfs(n, parent, first_kid, next_kid, post, postnum_in)
        integer(c_int), intent(in) :: n
        integer(c_int), intent(in) :: parent(0:*)
        integer(c_int), intent(in) :: first_kid(0:)
        integer(c_int), intent(in) :: next_kid(0:)
        integer(c_int), intent(inout) :: post(0:)
        integer(c_int), intent(in) :: postnum_in

        integer(c_int) :: current, first, next, postnum

        current = n
        postnum = postnum_in

        do while (postnum /= n)
            first = first_kid(current)
            if (first == -1) then
                ! No kid for the current node: number it
                post(current) = postnum
                postnum = postnum + 1

                ! Look for the next sibling
                next = next_kid(current)
                do while (next == -1)
                    ! No more kids: back to the parent node
                    current = parent(current)
                    post(current) = postnum
                    postnum = postnum + 1
                    next = next_kid(current)
                end do

                ! Stopping criterion
                if (postnum == n + 1) return

                ! Update current node
                current = next
            else
                current = first
            end if
        end do
    end subroutine nr_etdfs

end module sp_coletree_mod


!> Nonsymmetric column elimination tree of A'*A.
function sp_coletree(acolst, acolend, arow, nr, nc, parent) &
    bind(C, name="sp_coletree") result(res)
    use iso_c_binding, only: c_int
    use superlu_kinds, only: int_t
    use sp_coletree_mod, only: dsu_make_set, dsu_link, dsu_find
    implicit none
    integer(int_t), intent(in) :: acolst(0:*)
    integer(int_t), intent(in) :: acolend(0:*)
    integer(int_t), intent(in) :: arow(0:*)
    integer(c_int), value :: nr, nc
    integer(c_int), intent(inout) :: parent(0:*)
    integer(c_int) :: res

    integer(c_int), allocatable :: root(:), firstcol(:), pp(:)
    integer(c_int) :: rset, cset, row, col, rroot
    integer(int_t) :: p

    allocate(root(0:max(nc - 1, 0)))
    allocate(pp(0:max(nc - 1, 0)))
    allocate(firstcol(0:max(nr - 1, 0)))
    root = 0
    pp = 0

    ! Compute firstcol[row] = first nonzero column in row
    do row = 0, nr - 1
        firstcol(row) = nc
    end do
    do col = 0, nc - 1
        do p = acolst(col), acolend(col) - 1
            row = int(arow(p), c_int)
            firstcol(row) = min(firstcol(row), col)
        end do
    end do

    ! Compute etree by Liu's algorithm using (firstcol[r], c)
    do col = 0, nc - 1
        cset = dsu_make_set(col, pp)
        root(cset) = col
        parent(col) = nc
        do p = acolst(col), acolend(col) - 1
            row = firstcol(arow(p))
            if (row >= col) cycle
            rset = dsu_find(row, pp)
            rroot = root(rset)
            if (rroot /= col) then
                parent(rroot) = col
                cset = dsu_link(cset, rset, pp)
                root(cset) = col
            end if
        end do
    end do

    deallocate(root, firstcol, pp)
    res = 0
end function sp_coletree


!> Post order a tree. Returns a superlu_malloc'd int array of length n+1.
function TreePostorder(n, parent) bind(C, name="TreePostorder") result(post_ptr)
    use iso_c_binding, only: c_int, c_ptr, c_size_t, c_associated, c_f_pointer, c_sizeof
    use superlu_libc, only: c_string
    use superlu_api, only: superlu_malloc, superlu_abort_and_exit
    use sp_coletree_mod, only: nr_etdfs
    implicit none
    integer(c_int), value :: n
    integer(c_int), intent(in) :: parent(0:*)
    type(c_ptr) :: post_ptr

    integer(c_int), allocatable :: first_kid(:), next_kid(:)
    integer(c_int), pointer :: post(:)
    integer(c_int) :: v, dad, postnum
    integer(c_int) :: dummy_int

    allocate(first_kid(0:n), next_kid(0:n))
    next_kid = 0

    post_ptr = superlu_malloc(int(n + 1, c_size_t) * c_sizeof(dummy_int))
    if (.not. c_associated(post_ptr)) then
        call superlu_abort_and_exit(c_string("SUPERLU_MALLOC fails for buf in mxCallocInt()"))
    end if
    call c_f_pointer(post_ptr, post, [n + 1])
    post(0:n) => post
    post = 0

    ! Set up structure describing children
    do v = 0, n
        first_kid(v) = -1
    end do
    do v = n - 1, 0, -1
        dad = parent(v)
        next_kid(v) = first_kid(dad)
        first_kid(dad) = v
    end do

    ! Depth-first search from dummy root vertex #n
    postnum = 0
    call nr_etdfs(n, parent, first_kid, next_kid, post, postnum)

    deallocate(first_kid, next_kid)
end function TreePostorder


!> Symmetric elimination tree.
function sp_symetree(acolst, acolend, arow, n, parent) &
    bind(C, name="sp_symetree") result(res)
    use iso_c_binding, only: c_int
    use sp_coletree_mod, only: dsu_make_set, dsu_link, dsu_find
    implicit none
    integer(c_int), intent(in) :: acolst(0:*)
    integer(c_int), intent(in) :: acolend(0:*)
    integer(c_int), intent(in) :: arow(0:*)
    integer(c_int), value :: n
    integer(c_int), intent(inout) :: parent(0:*)
    integer(c_int) :: res

    integer(c_int), allocatable :: root(:), pp(:)
    integer(c_int) :: rset, cset, row, col, rroot, p

    allocate(root(0:max(n - 1, 0)), pp(0:max(n - 1, 0)))
    root = 0
    pp = 0

    do col = 0, n - 1
        cset = dsu_make_set(col, pp)
        root(cset) = col
        parent(col) = n
        do p = acolst(col), acolend(col) - 1
            row = arow(p)
            if (row >= col) cycle
            rset = dsu_find(row, pp)
            rroot = root(rset)
            if (rroot /= col) then
                parent(rroot) = col
                cset = dsu_link(cset, rset, pp)
                root(cset) = col
            end if
        end do
    end do

    deallocate(root, pp)
    res = 0
end function sp_symetree
