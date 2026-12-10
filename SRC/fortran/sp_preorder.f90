!> Translation of SRC/sp_preorder.c.
!>
!> sp_preorder() permutes the columns of the original matrix:
!>   1. Apply column permutation perm_c[] to A's column pointers to form AC.
!>   2. If options%Fact == DOFACT, compute column etree, postorder etree
!>      (unless SymmetricMode == YES), apply postorder to AC and perm_c.

subroutine sp_preorder(options, A, perm_c, etree, AC) bind(C, name="sp_preorder")
    use iso_c_binding, only: c_int, c_ptr, c_associated, c_f_pointer, c_sizeof
    use superlu_kinds, only: int_t
    use superlu_types, only: superlu_options_t, SuperMatrix, NCformat, NCPformat, &
                             SLU_NCP, DOFACT, NO
    use superlu_libc, only: c_string
    use superlu_api, only: superlu_malloc, superlu_free, intMalloc, &
                           superlu_abort_and_exit, sp_coletree, TreePostorder
    implicit none
    type(superlu_options_t), intent(in) :: options
    type(SuperMatrix), intent(in) :: A
    integer(c_int), intent(inout) :: perm_c(0:*)
    integer(c_int), intent(inout) :: etree(0:*)
    type(SuperMatrix), intent(inout) :: AC

    type(NCformat), pointer :: Astore
    type(NCPformat), pointer :: ACstore
    type(NCPformat) :: ncp_dummy
    integer(int_t), pointer :: a_colptr(:), ac_colbeg(:), ac_colend(:), ac_rowind(:)
    integer(int_t), target :: dummy_rowind(0:0)
    integer(c_int), pointer :: post(:)
    type(c_ptr) :: post_ptr
    integer(int_t), allocatable :: iwork(:)
    integer(c_int) :: n, i, ierr

    n = int(A%ncol, c_int)

    ! Apply column permutation perm_c to A's column pointers to obtain
    ! NCP format in AC = A*Pc.
    AC%Stype = SLU_NCP
    AC%Dtype = A%Dtype
    AC%Mtype = A%Mtype
    AC%nrow  = A%nrow
    AC%ncol  = A%ncol

    call c_f_pointer(A%Store, Astore)
    AC%Store = superlu_malloc(c_sizeof(ncp_dummy))
    if (.not. c_associated(AC%Store)) then
        call superlu_abort_and_exit(c_string("SUPERLU_MALLOC fails for ACstore"))
    end if
    call c_f_pointer(AC%Store, ACstore)

    ACstore%nnz    = Astore%nnz
    ACstore%nzval  = Astore%nzval
    ACstore%rowind = Astore%rowind
    ACstore%colbeg = intMalloc(int(n, int_t))
    if (.not. c_associated(ACstore%colbeg)) then
        call superlu_abort_and_exit(c_string("SUPERLU_MALLOC fails for ACstore->colbeg"))
    end if
    ACstore%colend = intMalloc(int(n, int_t))
    if (.not. c_associated(ACstore%colend)) then
        call superlu_abort_and_exit(c_string("SUPERLU_MALLOC fails for ACstore->colend"))
    end if

    call c_f_pointer(Astore%colptr, a_colptr, [n + 1])
    a_colptr(0:n) => a_colptr
    call c_f_pointer(ACstore%colbeg, ac_colbeg, [max(n, 1)])
    ac_colbeg(0:) => ac_colbeg
    call c_f_pointer(ACstore%colend, ac_colend, [max(n, 1)])
    ac_colend(0:) => ac_colend

    if (c_associated(ACstore%rowind) .and. ACstore%nnz > 0) then
        call c_f_pointer(ACstore%rowind, ac_rowind, [ACstore%nnz])
        ac_rowind(0:) => ac_rowind
    else
        dummy_rowind(0) = 0
        ac_rowind => dummy_rowind
    end if

    do i = 0, n - 1
        ac_colbeg(perm_c(i)) = a_colptr(i)
        ac_colend(perm_c(i)) = a_colptr(i + 1)
    end do

    if (options%Fact == DOFACT) then
        ! Compute the column elimination tree.
        ierr = sp_coletree(ac_colbeg, ac_colend, ac_rowind, &
                           int(A%nrow, c_int), int(A%ncol, c_int), etree)

        ! In symmetric mode, do not do postorder here.
        if (options%SymmetricMode == NO) then
            ! Post order etree
            post_ptr = TreePostorder(n, etree)
            call c_f_pointer(post_ptr, post, [n + 1])
            post(0:n) => post

            allocate(iwork(0:n))

            ! Renumber etree in postorder
            do i = 0, n - 1
                iwork(post(i)) = int(post(etree(i)), int_t)
            end do
            do i = 0, n - 1
                etree(i) = int(iwork(i), c_int)
            end do

            ! Postmultiply A*Pc by post[]
            do i = 0, n - 1
                iwork(post(i)) = ac_colbeg(i)
            end do
            do i = 0, n - 1
                ac_colbeg(i) = iwork(i)
            end do
            do i = 0, n - 1
                iwork(post(i)) = ac_colend(i)
            end do
            do i = 0, n - 1
                ac_colend(i) = iwork(i)
            end do

            do i = 0, n - 1
                iwork(i) = int(post(perm_c(i)), int_t)  ! product of perm_c and post
            end do
            do i = 0, n - 1
                perm_c(i) = int(iwork(i), c_int)
            end do

            call superlu_free(post_ptr)
            deallocate(iwork)
        end if
    end if
end subroutine sp_preorder
