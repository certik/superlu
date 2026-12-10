!> Translation of SRC/get_perm_c.c.
!>
!> Matrix permutation operations:
!>   - get_colamd: COLAMD column ordering
!>   - get_metis:  METIS ordering (stub when HAVE_METIS is off)
!>   - getata:     form structure of A'*A
!>   - at_plus_a:  form structure of A'+A
!>   - get_perm_c: driver for column ordering (NATURAL, MMD_ATA, MMD_AT_PLUS_A, COLAMD)

!> Get COLAMD's permutation for matrix A.
subroutine get_colamd(m, n, nnz, colptr, rowind, perm_c) &
    bind(C, name="get_colamd")
    use iso_c_binding, only: c_int, c_size_t, c_double
    use superlu_kinds, only: int_t
    use superlu_types, only: COLAMD_KNOBS, COLAMD_STATS, FALSE
    use superlu_libc, only: c_string
    use superlu_api, only: colamd_recommended, colamd_set_defaults, colamd, &
                           superlu_abort_and_exit
    implicit none
    integer(c_int), value :: m, n
    integer(int_t), value :: nnz
    integer(int_t), intent(in) :: colptr(0:*)
    integer(int_t), intent(in) :: rowind(0:*)
    integer(c_int), intent(out) :: perm_c(0:*)

    integer(c_size_t) :: Alen
    integer(int_t), allocatable :: A(:), p(:)
    integer(int_t) :: i
    integer(c_int) :: info
    real(c_double) :: knobs(0:COLAMD_KNOBS - 1)
    integer(int_t) :: stats(0:COLAMD_STATS - 1)

    Alen = colamd_recommended(nnz, int(m, int_t), int(n, int_t))

    call colamd_set_defaults(knobs)

    allocate(A(0:max(int(Alen, int_t) - 1_int_t, 0_int_t)))
    allocate(p(0:n))

    do i = 0, int(n, int_t)
        p(i) = colptr(i)
    end do
    do i = 0, nnz - 1_int_t
        A(i) = rowind(i)
    end do

    info = int(colamd(int(m, int_t), int(n, int_t), int(Alen, int_t), &
                      A, p, knobs, stats), c_int)

    if (info == FALSE) then
        call superlu_abort_and_exit(c_string("COLAMD failed"))
    end if

    do i = 0, int(n, int_t) - 1_int_t
        perm_c(p(i)) = int(i, c_int)
    end do

    deallocate(A, p)
end subroutine get_colamd


!> Get METIS' permutation for matrix B (no-op when HAVE_METIS is false).
subroutine get_metis(n, bnz, b_colptr, b_rowind, perm_c) &
    bind(C, name="get_metis")
    use iso_c_binding, only: c_int
    use superlu_kinds, only: int_t
    use superlu_config, only: SUPERLU_HAVE_METIS
    use superlu_libc, only: c_string
    use superlu_api, only: superlu_abort_and_exit
    implicit none
    integer(c_int), value :: n
    integer(int_t), value :: bnz
    integer(int_t), intent(inout) :: b_colptr(0:*)
    integer(int_t), intent(inout) :: b_rowind(0:*)
    integer(c_int), intent(out) :: perm_c(0:*)

    if (SUPERLU_HAVE_METIS) then
        call superlu_abort_and_exit(c_string("get_metis: HAVE_METIS not supported in Fortran build"))
    end if
end subroutine get_metis


!> Form the structure of A'*A (excluding diagonal entries).
subroutine getata(m, n, nz, colptr, rowind, atanz, ata_colptr, ata_rowind) &
    bind(C, name="getata")
    use iso_c_binding, only: c_int, c_ptr, c_size_t, c_associated, &
                             c_f_pointer, c_sizeof
    use superlu_kinds, only: int_t
    use superlu_libc, only: c_string
    use superlu_api, only: superlu_malloc, superlu_abort_and_exit
    implicit none
    integer(c_int), value :: m, n
    integer(int_t), value :: nz
    integer(int_t), intent(in) :: colptr(0:*)
    integer(int_t), intent(in) :: rowind(0:*)
    integer(int_t), intent(out) :: atanz
    type(c_ptr), intent(out) :: ata_colptr
    type(c_ptr), intent(out) :: ata_rowind

    integer(int_t) :: i, j, k, col, num_nz, ti, trow
    integer(int_t), allocatable :: marker(:), t_colptr(:), t_rowind(:)
    integer(int_t), pointer :: b_colptr(:), b_rowind(:)
    integer(int_t) :: dummy_it

    allocate(marker(0:max(m, n)))
    allocate(t_colptr(0:m))
    allocate(t_rowind(0:max(nz - 1_int_t, 0_int_t)))

    ! Get counts of each column of T = A', and set up column pointers
    do i = 0, int(m, int_t) - 1_int_t
        marker(i) = 0
    end do
    do j = 0, int(n, int_t) - 1_int_t
        do i = colptr(j), colptr(j + 1) - 1_int_t
            marker(rowind(i)) = marker(rowind(i)) + 1
        end do
    end do
    t_colptr(0) = 0
    do i = 0, int(m, int_t) - 1_int_t
        t_colptr(i + 1) = t_colptr(i) + marker(i)
        marker(i) = t_colptr(i)
    end do

    ! Transpose the matrix from A to T
    do j = 0, int(n, int_t) - 1_int_t
        do i = colptr(j), colptr(j + 1) - 1_int_t
            col = rowind(i)
            t_rowind(marker(col)) = j
            marker(col) = marker(col) + 1
        end do
    end do

    ! Zero the diagonal flag
    do i = 0, int(n, int_t) - 1_int_t
        marker(i) = -1
    end do

    ! First pass determines number of nonzeros in B = T * A (no diagonal)
    num_nz = 0
    do j = 0, int(n, int_t) - 1_int_t
        marker(j) = j
        do i = colptr(j), colptr(j + 1) - 1_int_t
            k = rowind(i)
            do ti = t_colptr(k), t_colptr(k + 1) - 1_int_t
                trow = t_rowind(ti)
                if (marker(trow) /= j) then
                    marker(trow) = j
                    num_nz = num_nz + 1
                end if
            end do
        end do
    end do
    atanz = num_nz

    ! Allocate storage for A'*A
    ata_colptr = superlu_malloc(int(n + 1, c_size_t) * c_sizeof(dummy_it))
    if (.not. c_associated(ata_colptr)) then
        call superlu_abort_and_exit(c_string("SUPERLU_MALLOC fails for ata_colptr[]"))
    end if
    call c_f_pointer(ata_colptr, b_colptr, [n + 1])
    b_colptr(0:n) => b_colptr

    if (atanz /= 0) then
        ata_rowind = superlu_malloc(int(atanz, c_size_t) * c_sizeof(dummy_it))
        if (.not. c_associated(ata_rowind)) then
            call superlu_abort_and_exit(c_string("SUPERLU_MALLOC fails for ata_rowind[]"))
        end if
        call c_f_pointer(ata_rowind, b_rowind, [atanz])
        b_rowind(0:) => b_rowind
    end if

    ! Zero the diagonal flag
    do i = 0, int(n, int_t) - 1_int_t
        marker(i) = -1
    end do

    ! Compute each column of B, one at a time
    num_nz = 0
    do j = 0, int(n, int_t) - 1_int_t
        b_colptr(j) = num_nz
        marker(j) = j
        do i = colptr(j), colptr(j + 1) - 1_int_t
            k = rowind(i)
            do ti = t_colptr(k), t_colptr(k + 1) - 1_int_t
                trow = t_rowind(ti)
                if (marker(trow) /= j) then
                    marker(trow) = j
                    b_rowind(num_nz) = trow
                    num_nz = num_nz + 1
                end if
            end do
        end do
    end do
    b_colptr(n) = num_nz

    deallocate(marker, t_colptr, t_rowind)
end subroutine getata


!> Form the structure of A'+A (excluding diagonal entries).
subroutine at_plus_a(n, nz, colptr, rowind, bnz, b_colptr, b_rowind) &
    bind(C, name="at_plus_a")
    use iso_c_binding, only: c_int, c_ptr, c_size_t, c_associated, &
                             c_f_pointer, c_sizeof
    use superlu_kinds, only: int_t
    use superlu_libc, only: c_string
    use superlu_api, only: superlu_malloc, superlu_abort_and_exit
    implicit none
    integer(c_int), value :: n
    integer(int_t), value :: nz
    integer(int_t), intent(in) :: colptr(0:*)
    integer(int_t), intent(in) :: rowind(0:*)
    integer(int_t), intent(out) :: bnz
    type(c_ptr), intent(out) :: b_colptr
    type(c_ptr), intent(out) :: b_rowind

    integer(int_t) :: i, j, k, col, num_nz
    integer(int_t), allocatable :: marker(:), t_colptr(:), t_rowind(:)
    integer(int_t), pointer :: bp_colptr(:), bp_rowind(:)
    integer(int_t) :: dummy_it

    allocate(marker(0:max(n - 1, 0)))
    allocate(t_colptr(0:n))
    allocate(t_rowind(0:max(nz - 1_int_t, 0_int_t)))

    ! Get counts of each column of T = A', and set up column pointers
    do i = 0, int(n, int_t) - 1_int_t
        marker(i) = 0
    end do
    do j = 0, int(n, int_t) - 1_int_t
        do i = colptr(j), colptr(j + 1) - 1_int_t
            marker(rowind(i)) = marker(rowind(i)) + 1
        end do
    end do
    t_colptr(0) = 0
    do i = 0, int(n, int_t) - 1_int_t
        t_colptr(i + 1) = t_colptr(i) + marker(i)
        marker(i) = t_colptr(i)
    end do

    ! Transpose the matrix from A to T
    do j = 0, int(n, int_t) - 1_int_t
        do i = colptr(j), colptr(j + 1) - 1_int_t
            col = rowind(i)
            t_rowind(marker(col)) = j
            marker(col) = marker(col) + 1
        end do
    end do

    ! Zero the diagonal flag
    do i = 0, int(n, int_t) - 1_int_t
        marker(i) = -1
    end do

    ! First pass determines number of nonzeros in B = A + T (no diagonal)
    num_nz = 0
    do j = 0, int(n, int_t) - 1_int_t
        marker(j) = j
        ! Add pattern of column A_*j to B_*j
        do i = colptr(j), colptr(j + 1) - 1_int_t
            k = rowind(i)
            if (marker(k) /= j) then
                marker(k) = j
                num_nz = num_nz + 1
            end if
        end do
        ! Add pattern of column T_*j to B_*j
        do i = t_colptr(j), t_colptr(j + 1) - 1_int_t
            k = t_rowind(i)
            if (marker(k) /= j) then
                marker(k) = j
                num_nz = num_nz + 1
            end if
        end do
    end do
    bnz = num_nz

    ! Allocate storage for A+A'
    b_colptr = superlu_malloc(int(n + 1, c_size_t) * c_sizeof(dummy_it))
    if (.not. c_associated(b_colptr)) then
        call superlu_abort_and_exit(c_string("SUPERLU_MALLOC fails for b_colptr[]"))
    end if
    call c_f_pointer(b_colptr, bp_colptr, [n + 1])
    bp_colptr(0:n) => bp_colptr

    if (bnz /= 0) then
        b_rowind = superlu_malloc(int(bnz, c_size_t) * c_sizeof(dummy_it))
        if (.not. c_associated(b_rowind)) then
            call superlu_abort_and_exit(c_string("SUPERLU_MALLOC fails for b_rowind[]"))
        end if
        call c_f_pointer(b_rowind, bp_rowind, [bnz])
        bp_rowind(0:) => bp_rowind
    end if

    ! Zero the diagonal flag
    do i = 0, int(n, int_t) - 1_int_t
        marker(i) = -1
    end do

    ! Compute each column of B, one at a time
    num_nz = 0
    do j = 0, int(n, int_t) - 1_int_t
        bp_colptr(j) = num_nz
        marker(j) = j
        ! Add pattern of column A_*j to B_*j
        do i = colptr(j), colptr(j + 1) - 1_int_t
            k = rowind(i)
            if (marker(k) /= j) then
                marker(k) = j
                bp_rowind(num_nz) = k
                num_nz = num_nz + 1
            end if
        end do
        ! Add pattern of column T_*j to B_*j
        do i = t_colptr(j), t_colptr(j + 1) - 1_int_t
            k = t_rowind(i)
            if (marker(k) /= j) then
                marker(k) = j
                bp_rowind(num_nz) = k
                num_nz = num_nz + 1
            end if
        end do
    end do
    bp_colptr(n) = num_nz

    deallocate(marker, t_colptr, t_rowind)
end subroutine at_plus_a


!> Obtain column permutation Pc for matrix A according to ispec.
subroutine get_perm_c(ispec, A, perm_c) bind(C, name="get_perm_c")
    use iso_c_binding, only: c_int, c_ptr, c_double, c_associated, c_f_pointer
    use superlu_kinds, only: int_t
    use superlu_types, only: SuperMatrix, NCformat, NATURAL, MMD_ATA, &
                             MMD_AT_PLUS_A, COLAMD
    use superlu_libc, only: c_string
    use superlu_api, only: getata, at_plus_a, get_colamd, genmmd_, &
                           superlu_free, superlu_abort_and_exit, SuperLU_timer_
    implicit none
    integer(c_int), value :: ispec
    type(SuperMatrix), intent(in) :: A
    integer(c_int), intent(out) :: perm_c(0:*)

    type(NCformat), pointer :: Astore
    integer(int_t), pointer :: a_colptr(:), a_rowind(:)
    integer(int_t), target :: dummy_rowind(0:0)
    integer(c_int) :: m, n, ierr
    integer(int_t) :: i, bnz, delta, maxint, nofsub
    type(c_ptr) :: b_colptr_ptr, b_rowind_ptr
    integer(int_t), pointer :: b_colptr(:), b_rowind(:)
    integer(c_int), allocatable :: invp(:)
    integer(int_t), allocatable :: dhead(:), qsize(:), llist(:), marker(:)
    real(c_double) :: t

    call c_f_pointer(A%Store, Astore)
    m = int(A%nrow, c_int)
    n = int(A%ncol, c_int)
    bnz = 0

    call c_f_pointer(Astore%colptr, a_colptr, [n + 1])
    a_colptr(0:n) => a_colptr
    if (c_associated(Astore%rowind) .and. Astore%nnz > 0) then
        call c_f_pointer(Astore%rowind, a_rowind, [Astore%nnz])
        a_rowind(0:) => a_rowind
    else
        dummy_rowind(0) = 0
        a_rowind => dummy_rowind
    end if

    t = SuperLU_timer_()
    select case (ispec)
    case (NATURAL)
        do i = 0, int(n, int_t) - 1_int_t
            perm_c(i) = int(i, c_int)
        end do
        return
    case (MMD_ATA)
        call getata(m, n, Astore%nnz, a_colptr, a_rowind, &
                    bnz, b_colptr_ptr, b_rowind_ptr)
        t = SuperLU_timer_() - t
    case (MMD_AT_PLUS_A)
        if (m /= n) call superlu_abort_and_exit(c_string("Matrix is not square"))
        call at_plus_a(n, Astore%nnz, a_colptr, a_rowind, &
                       bnz, b_colptr_ptr, b_rowind_ptr)
        t = SuperLU_timer_() - t
    case (COLAMD)
        call get_colamd(m, n, Astore%nnz, a_colptr, a_rowind, perm_c)
        return
    case default
        call superlu_abort_and_exit(c_string("Invalid ISPEC"))
    end select

    if (bnz /= 0) then
        t = SuperLU_timer_()

        ! Initialize and allocate storage for GENMMD.
        delta = 0
        maxint = 2147483647_int_t  ! 2**31 - 1
        allocate(invp(0:n + int(delta, c_int) - 1))
        allocate(dhead(0:n + int(delta, c_int) - 1))
        allocate(qsize(0:n + int(delta, c_int) - 1))
        allocate(llist(0:n - 1))
        allocate(marker(0:n - 1))

        call c_f_pointer(b_colptr_ptr, b_colptr, [n + 1])
        b_colptr(0:n) => b_colptr
        call c_f_pointer(b_rowind_ptr, b_rowind, [bnz])
        b_rowind(0:) => b_rowind

        ! Transform adjacency list into 1-based indexing required by GENMMD.
        do i = 0, int(n, int_t)
            b_colptr(i) = b_colptr(i) + 1
        end do
        do i = 0, bnz - 1_int_t
            b_rowind(i) = b_rowind(i) + 1
        end do

        ierr = genmmd_(n, b_colptr, b_rowind, perm_c, invp, delta, dhead, &
                       qsize, llist, marker, maxint, nofsub)

        ! Transform perm_c into 0-based indexing.
        do i = 0, int(n, int_t) - 1_int_t
            perm_c(i) = perm_c(i) - 1
        end do

        deallocate(invp, dhead, qsize, llist, marker)
        call superlu_free(b_rowind_ptr)

        t = SuperLU_timer_() - t
    else
        ! Empty adjacency structure
        do i = 0, int(n, int_t) - 1_int_t
            perm_c(i) = int(i, c_int)
        end do
    end if

    call superlu_free(b_colptr_ptr)
end subroutine get_perm_c
