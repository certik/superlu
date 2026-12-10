!> Translation of SRC/colamd.c (COLAMD / SYMAMD v2.9.1).
!>
!> Exports (32-bit int_t / 64-bit int_t):
!>   - colamd_recommended / colamd_l_recommended
!>   - colamd_set_defaults / colamd_l_set_defaults
!>   - symamd / symamd_l
!>   - colamd / colamd_l
!>   - colamd_report / colamd_l_report
!>   - symamd_report / symamd_l_report

module colamd_mod
    use iso_c_binding, only: c_int, c_int64_t, c_size_t, c_double, c_ptr, &
                             c_funptr, c_associated, c_f_pointer, &
                             c_f_procpointer, c_loc, c_sizeof
    use superlu_config, only: SUPERLU_INDEX_BITS
    use superlu_kinds, only: int_t, dp
    use superlu_types, only: COLAMD_KNOBS, COLAMD_STATS, COLAMD_DENSE_ROW, &
                             COLAMD_DENSE_COL, COLAMD_AGGRESSIVE, &
                             COLAMD_DEFRAG_COUNT, COLAMD_STATUS, &
                             COLAMD_INFO1, COLAMD_INFO2, COLAMD_INFO3, &
                             COLAMD_OK, COLAMD_OK_BUT_JUMBLED, &
                             COLAMD_ERROR_A_not_present, &
                             COLAMD_ERROR_p_not_present, &
                             COLAMD_ERROR_nrow_negative, &
                             COLAMD_ERROR_ncol_negative, &
                             COLAMD_ERROR_nnz_negative, &
                             COLAMD_ERROR_p0_nonzero, &
                             COLAMD_ERROR_A_too_small, &
                             COLAMD_ERROR_col_length_negative, &
                             COLAMD_ERROR_row_index_out_of_bounds, &
                             COLAMD_ERROR_out_of_memory
    use superlu_libc, only: slu_print, NL
    use superlu_fmt, only: fmt_d
    implicit none
    private

    ! Bind(C) symbol names depending on 32-bit vs 64-bit int_t
    character(len=*), parameter :: COLAMD_REC_NAME = &
        merge("colamd_l_recommended", "colamd_recommended  ", SUPERLU_INDEX_BITS == 64)
    character(len=*), parameter :: COLAMD_DEF_NAME = &
        merge("colamd_l_set_defaults", "colamd_set_defaults  ", SUPERLU_INDEX_BITS == 64)
    character(len=*), parameter :: COLAMD_MAIN_NAME = &
        merge("colamd_l", "colamd  ", SUPERLU_INDEX_BITS == 64)
    character(len=*), parameter :: SYMAMD_MAIN_NAME = &
        merge("symamd_l", "symamd  ", SUPERLU_INDEX_BITS == 64)
    character(len=*), parameter :: COLAMD_REP_NAME = &
        merge("colamd_l_report", "colamd_report  ", SUPERLU_INDEX_BITS == 64)
    character(len=*), parameter :: SYMAMD_REP_NAME = &
        merge("symamd_l_report", "symamd_report  ", SUPERLU_INDEX_BITS == 64)

    integer(c_int), parameter :: COLAMD_MAIN_VERSION = 2
    integer(c_int), parameter :: COLAMD_SUB_VERSION = 9
    character(len=*), parameter :: COLAMD_DATE = "Oct 10, 2014"

    integer(int_t), parameter, public :: COLAMD_TRUE  = 1_int_t
    integer(int_t), parameter, public :: COLAMD_FALSE = 0_int_t
    integer(int_t), parameter, public :: COLAMD_EMPTY = -1_int_t

    integer(int_t), parameter :: ALIVE              =  0_int_t
    integer(int_t), parameter :: DEAD               = -1_int_t
    integer(int_t), parameter :: DEAD_PRINCIPAL     = -1_int_t
    integer(int_t), parameter :: DEAD_NON_PRINCIPAL = -2_int_t

    ! Number of int_t words per Colamd_Col / Colamd_Row struct (6 and 4)
    integer(c_size_t), parameter :: COL_STRUCT_WORDS = 6_c_size_t
    integer(c_size_t), parameter :: ROW_STRUCT_WORDS = 4_c_size_t

    type, public :: Colamd_Col
        integer(int_t) :: start    ! index in A of first row, or DEAD
        integer(int_t) :: length   ! number of rows in column
        integer(int_t) :: shared1  ! thickness (alive) or parent (dead)
        integer(int_t) :: shared2  ! score (alive) or order (dead)
        integer(int_t) :: shared3  ! headhash / hash / prev
        integer(int_t) :: shared4  ! degree_next / hash_next
    end type Colamd_Col

    type, public :: Colamd_Row
        integer(int_t) :: start    ! index in A of first col
        integer(int_t) :: length   ! number of principal cols in row
        integer(int_t) :: shared1  ! degree or p
        integer(int_t) :: shared2  ! mark or first_column
    end type Colamd_Row

    public :: t_add, t_mult, colamd_c_size, colamd_r_size
    public :: init_rows_cols, init_scoring, find_ordering, order_children
    public :: detect_super_cols, garbage_collection, clear_mark, print_report

contains

    pure integer(int_t) function ones_complement(r)
        integer(int_t), intent(in) :: r
        ones_complement = -r - 1_int_t
    end function ones_complement

    pure integer(int_t) function dense_degree(alpha, n)
        real(dp), intent(in) :: alpha
        integer(int_t), intent(in) :: n
        dense_degree = int(max(16.0_dp, alpha * sqrt(real(n, dp))), int_t)
    end function dense_degree

    !> Add two non-negative size_t values with overflow check.
    function t_add(a, b, ok) result(res)
        integer(c_size_t), intent(in) :: a, b
        logical, intent(inout) :: ok
        integer(c_size_t) :: res

        if (.not. ok) then
            res = 0_c_size_t
            return
        end if
        if (a < 0_c_size_t .or. b < 0_c_size_t .or. &
            a > huge(0_c_size_t) - b) then
            ok = .false.
            res = 0_c_size_t
        else
            res = a + b
        end if
    end function t_add

    !> Compute a * k where k is a small non-negative integer, with overflow check.
    function t_mult(a, k, ok) result(res)
        integer(c_size_t), intent(in) :: a, k
        logical, intent(inout) :: ok
        integer(c_size_t) :: res, i

        res = 0_c_size_t
        do i = 1_c_size_t, k
            res = t_add(res, a, ok)
        end do
    end function t_mult

    function colamd_c_size(n_col, ok) result(res)
        integer(int_t), intent(in) :: n_col
        logical, intent(inout) :: ok
        integer(c_size_t) :: res
        res = t_mult(t_add(int(n_col, c_size_t), 1_c_size_t, ok), COL_STRUCT_WORDS, ok)
    end function colamd_c_size

    function colamd_r_size(n_row, ok) result(res)
        integer(int_t), intent(in) :: n_row
        logical, intent(inout) :: ok
        integer(c_size_t) :: res
        res = t_mult(t_add(int(n_row, c_size_t), 1_c_size_t, ok), ROW_STRUCT_WORDS, ok)
    end function colamd_r_size

    !> Construct row and column structures from input column-form matrix.
    function init_rows_cols(n_row, n_col, Row, Col, A, p, stats) result(ok_res)
        integer(int_t), intent(in) :: n_row, n_col
        type(Colamd_Row), intent(inout) :: Row(0:)
        type(Colamd_Col), intent(inout) :: Col(0:)
        integer(int_t), intent(inout) :: A(0:)
        integer(int_t), intent(inout) :: p(0:)
        integer(int_t), intent(inout) :: stats(0:)
        integer(int_t) :: ok_res

        integer(int_t) :: col_i, row_i, cp, cp_end, rp, rp_end, last_row

        ! Initialize columns and check column pointers
        do col_i = 0_int_t, n_col - 1_int_t
            Col(col_i)%start  = p(col_i)
            Col(col_i)%length = p(col_i + 1) - p(col_i)

            if (Col(col_i)%length < 0) then
                stats(COLAMD_STATUS) = int(COLAMD_ERROR_col_length_negative, int_t)
                stats(COLAMD_INFO1)  = col_i
                stats(COLAMD_INFO2)  = Col(col_i)%length
                ok_res = COLAMD_FALSE
                return
            end if

            Col(col_i)%shared1 = 1_int_t       ! thickness
            Col(col_i)%shared2 = 0_int_t       ! score
            Col(col_i)%shared3 = COLAMD_EMPTY  ! prev
            Col(col_i)%shared4 = COLAMD_EMPTY  ! degree_next
        end do

        ! Scan columns, compute row degrees, and check row indices
        stats(COLAMD_INFO3) = 0_int_t

        do row_i = 0_int_t, n_row - 1_int_t
            Row(row_i)%length  = 0_int_t
            Row(row_i)%shared2 = -1_int_t  ! mark
        end do

        do col_i = 0_int_t, n_col - 1_int_t
            last_row = -1_int_t
            cp     = p(col_i)
            cp_end = p(col_i + 1)

            do while (cp < cp_end)
                row_i = A(cp)
                cp = cp + 1

                if (row_i < 0 .or. row_i >= n_row) then
                    stats(COLAMD_STATUS) = int(COLAMD_ERROR_row_index_out_of_bounds, int_t)
                    stats(COLAMD_INFO1)  = col_i
                    stats(COLAMD_INFO2)  = row_i
                    stats(COLAMD_INFO3)  = n_row
                    ok_res = COLAMD_FALSE
                    return
                end if

                if (row_i <= last_row .or. Row(row_i)%shared2 == col_i) then
                    stats(COLAMD_STATUS) = int(COLAMD_OK_BUT_JUMBLED, int_t)
                    stats(COLAMD_INFO1)  = col_i
                    stats(COLAMD_INFO2)  = row_i
                    stats(COLAMD_INFO3)  = stats(COLAMD_INFO3) + 1
                end if

                if (Row(row_i)%shared2 /= col_i) then
                    Row(row_i)%length = Row(row_i)%length + 1
                else
                    Col(col_i)%length = Col(col_i)%length - 1
                end if

                Row(row_i)%shared2 = col_i
                last_row = row_i
            end do
        end do

        ! Compute row pointers
        Row(0)%start   = p(n_col)
        Row(0)%shared1 = Row(0)%start  ! p
        Row(0)%shared2 = -1_int_t      ! mark
        do row_i = 1_int_t, n_row - 1_int_t
            Row(row_i)%start   = Row(row_i - 1)%start + Row(row_i - 1)%length
            Row(row_i)%shared1 = Row(row_i)%start
            Row(row_i)%shared2 = -1_int_t
        end do

        ! Create row form
        if (stats(COLAMD_STATUS) == int(COLAMD_OK_BUT_JUMBLED, int_t)) then
            do col_i = 0_int_t, n_col - 1_int_t
                cp     = p(col_i)
                cp_end = p(col_i + 1)
                do while (cp < cp_end)
                    row_i = A(cp)
                    cp = cp + 1
                    if (Row(row_i)%shared2 /= col_i) then
                        A(Row(row_i)%shared1) = col_i
                        Row(row_i)%shared1 = Row(row_i)%shared1 + 1
                        Row(row_i)%shared2 = col_i
                    end if
                end do
            end do
        else
            do col_i = 0_int_t, n_col - 1_int_t
                cp     = p(col_i)
                cp_end = p(col_i + 1)
                do while (cp < cp_end)
                    row_i = A(cp)
                    cp = cp + 1
                    A(Row(row_i)%shared1) = col_i
                    Row(row_i)%shared1 = Row(row_i)%shared1 + 1
                end do
            end do
        end if

        ! Clear the row marks and set row degrees
        do row_i = 0_int_t, n_row - 1_int_t
            Row(row_i)%shared2 = 0_int_t            ! mark
            Row(row_i)%shared1 = Row(row_i)%length  ! degree
        end do

        ! Re-create columns if matrix was jumbled
        if (stats(COLAMD_STATUS) == int(COLAMD_OK_BUT_JUMBLED, int_t)) then
            Col(0)%start = 0_int_t
            p(0) = Col(0)%start
            do col_i = 1_int_t, n_col - 1_int_t
                Col(col_i)%start = Col(col_i - 1)%start + Col(col_i - 1)%length
                p(col_i) = Col(col_i)%start
            end do

            do row_i = 0_int_t, n_row - 1_int_t
                rp     = Row(row_i)%start
                rp_end = rp + Row(row_i)%length
                do while (rp < rp_end)
                    col_i = A(rp)
                    rp = rp + 1
                    A(p(col_i)) = row_i
                    p(col_i) = p(col_i) + 1
                end do
            end do
        end if

        ok_res = COLAMD_TRUE
    end function init_rows_cols

    !> Kill dense/empty rows and columns, compute initial scores and degree lists.
    subroutine init_scoring(n_row, n_col, Row, Col, A, head, knobs, &
                            p_n_row2, p_n_col2, p_max_deg)
        integer(int_t), intent(in) :: n_row, n_col
        type(Colamd_Row), intent(inout) :: Row(0:)
        type(Colamd_Col), intent(inout) :: Col(0:)
        integer(int_t), intent(inout) :: A(0:)
        integer(int_t), intent(inout) :: head(0:)
        real(dp), intent(in) :: knobs(0:)
        integer(int_t), intent(out) :: p_n_row2, p_n_col2, p_max_deg

        integer(int_t) :: c, r, row_i, cp, cp_end, new_cp, deg, col_length, &
                          score, n_col2, n_row2, dense_row_count, &
                          dense_col_count, min_score, max_deg, next_col

        ! Extract knobs
        if (knobs(COLAMD_DENSE_ROW) < 0.0_dp) then
            dense_row_count = n_col - 1_int_t
        else
            dense_row_count = dense_degree(knobs(COLAMD_DENSE_ROW), n_col)
        end if
        if (knobs(COLAMD_DENSE_COL) < 0.0_dp) then
            dense_col_count = n_row - 1_int_t
        else
            dense_col_count = dense_degree(knobs(COLAMD_DENSE_COL), min(n_row, n_col))
        end if

        max_deg = 0_int_t
        n_col2  = n_col
        n_row2  = n_row

        ! Kill empty columns (order last in natural order)
        do c = n_col - 1_int_t, 0_int_t, -1_int_t
            deg = Col(c)%length
            if (deg == 0_int_t) then
                n_col2 = n_col2 - 1_int_t
                Col(c)%shared2 = n_col2          ! order
                Col(c)%start   = DEAD_PRINCIPAL
            end if
        end do

        ! Kill dense columns (order last in natural order)
        do c = n_col - 1_int_t, 0_int_t, -1_int_t
            if (Col(c)%start < ALIVE) cycle
            deg = Col(c)%length
            if (deg > dense_col_count) then
                n_col2 = n_col2 - 1_int_t
                Col(c)%shared2 = n_col2
                cp     = Col(c)%start
                cp_end = cp + Col(c)%length
                do while (cp < cp_end)
                    row_i = A(cp)
                    cp = cp + 1
                    Row(row_i)%shared1 = Row(row_i)%shared1 - 1_int_t  ! degree--
                end do
                Col(c)%start = DEAD_PRINCIPAL
            end if
        end do

        ! Kill dense and empty rows
        do r = 0_int_t, n_row - 1_int_t
            deg = Row(r)%shared1
            if (deg > dense_row_count .or. deg == 0_int_t) then
                Row(r)%shared2 = DEAD
                n_row2 = n_row2 - 1_int_t
            else
                max_deg = max(max_deg, deg)
            end if
        end do

        ! Compute initial column scores
        do c = n_col - 1_int_t, 0_int_t, -1_int_t
            if (Col(c)%start < ALIVE) cycle
            score  = 0_int_t
            cp     = Col(c)%start
            new_cp = cp
            cp_end = cp + Col(c)%length
            do while (cp < cp_end)
                row_i = A(cp)
                cp = cp + 1
                if (Row(row_i)%shared2 < ALIVE) cycle
                A(new_cp) = row_i
                new_cp = new_cp + 1
                score = score + Row(row_i)%shared1 - 1_int_t
                score = min(score, n_col)
            end do
            col_length = new_cp - Col(c)%start
            if (col_length == 0_int_t) then
                n_col2 = n_col2 - 1_int_t
                Col(c)%shared2 = n_col2
                Col(c)%start   = DEAD_PRINCIPAL
            else
                Col(c)%length  = col_length
                Col(c)%shared2 = score
            end if
        end do

        ! Initialize degree lists
        do c = 0_int_t, n_col
            head(c) = COLAMD_EMPTY
        end do
        min_score = n_col
        do c = n_col - 1_int_t, 0_int_t, -1_int_t
            if (Col(c)%start >= ALIVE) then
                score = Col(c)%shared2
                next_col = head(score)
                Col(c)%shared3 = COLAMD_EMPTY  ! prev
                Col(c)%shared4 = next_col      ! degree_next
                if (next_col /= COLAMD_EMPTY) then
                    Col(next_col)%shared3 = c
                end if
                head(score) = c
                min_score = min(min_score, score)
            end if
        end do

        p_n_col2  = n_col2
        p_n_row2  = n_row2
        p_max_deg = max_deg
    end subroutine init_scoring

    !> Order the principal columns using approximate minimum degree.
    function find_ordering(n_row, n_col, Alen, Row, Col, A, head, n_col2, &
                           max_deg_in, pfree_in, aggressive) result(ngarbage)
        integer(int_t), intent(in) :: n_row, n_col, Alen, n_col2, max_deg_in, pfree_in
        type(Colamd_Row), intent(inout) :: Row(0:)
        type(Colamd_Col), intent(inout) :: Col(0:)
        integer(int_t), intent(inout) :: A(0:)
        integer(int_t), intent(inout) :: head(0:)
        logical, intent(in) :: aggressive
        integer(int_t) :: ngarbage

        integer(int_t) :: k, pivot_col, cp, cp_end, rp, rp_end, pivot_row, &
                          new_cp, new_rp, pivot_row_start, pivot_row_degree, &
                          pivot_row_length, pivot_col_score, needed_memory, &
                          row_i, col_i, max_score, cur_score, head_column, &
                          first_col, tag_mark, row_mark, set_difference, &
                          min_score, col_thickness, max_mark, &
                          pivot_col_thickness, prev_col, next_col, &
                          max_deg, pfree, h_idx
        integer(c_int64_t) :: hash

        max_deg  = max_deg_in
        pfree    = pfree_in
        max_mark = int(huge(0_c_int), int_t) - n_col
        tag_mark = clear_mark(0_int_t, max_mark, n_row, Row)
        min_score = 0_int_t
        ngarbage  = 0_int_t

        k = 0_int_t
        do while (k < n_col2)
            ! Select pivot column from head of minimum degree list
            do while (min_score < n_col)
                if (head(min_score) /= COLAMD_EMPTY) exit
                min_score = min_score + 1_int_t
            end do
            pivot_col = head(min_score)
            next_col  = Col(pivot_col)%shared4
            head(min_score) = next_col
            if (next_col /= COLAMD_EMPTY) then
                Col(next_col)%shared3 = COLAMD_EMPTY
            end if

            pivot_col_score = Col(pivot_col)%shared2
            Col(pivot_col)%shared2 = k  ! order
            pivot_col_thickness = Col(pivot_col)%shared1
            k = k + pivot_col_thickness

            ! Garbage collection if necessary
            needed_memory = min(pivot_col_score, n_col - k)
            if (pfree + needed_memory >= Alen) then
                pfree = garbage_collection(n_row, n_col, Row, Col, A, pfree)
                ngarbage = ngarbage + 1_int_t
                tag_mark = clear_mark(0_int_t, max_mark, n_row, Row)
            end if

            ! Compute pivot row pattern
            pivot_row_start  = pfree
            pivot_row_degree = 0_int_t
            Col(pivot_col)%shared1 = -pivot_col_thickness

            cp     = Col(pivot_col)%start
            cp_end = cp + Col(pivot_col)%length
            do while (cp < cp_end)
                row_i = A(cp)
                cp = cp + 1
                if (Row(row_i)%shared2 >= ALIVE) then
                    rp     = Row(row_i)%start
                    rp_end = rp + Row(row_i)%length
                    do while (rp < rp_end)
                        col_i = A(rp)
                        rp = rp + 1
                        col_thickness = Col(col_i)%shared1
                        if (col_thickness > 0_int_t .and. Col(col_i)%start >= ALIVE) then
                            Col(col_i)%shared1 = -col_thickness
                            A(pfree) = col_i
                            pfree = pfree + 1
                            pivot_row_degree = pivot_row_degree + col_thickness
                        end if
                    end do
                end if
            end do

            Col(pivot_col)%shared1 = pivot_col_thickness
            max_deg = max(max_deg, pivot_row_degree)

            ! Kill all rows used to construct pivot row
            cp     = Col(pivot_col)%start
            cp_end = cp + Col(pivot_col)%length
            do while (cp < cp_end)
                row_i = A(cp)
                cp = cp + 1
                Row(row_i)%shared2 = DEAD
            end do

            ! Select a row index to use as the new pivot row
            pivot_row_length = pfree - pivot_row_start
            if (pivot_row_length > 0_int_t) then
                pivot_row = A(Col(pivot_col)%start)
            else
                pivot_row = COLAMD_EMPTY
            end if

            ! Compute set differences
            rp     = pivot_row_start
            rp_end = rp + pivot_row_length
            do while (rp < rp_end)
                col_i = A(rp)
                rp = rp + 1

                col_thickness = -Col(col_i)%shared1
                Col(col_i)%shared1 = col_thickness

                ! Remove column from degree list
                cur_score = Col(col_i)%shared2
                prev_col  = Col(col_i)%shared3
                next_col  = Col(col_i)%shared4
                if (prev_col == COLAMD_EMPTY) then
                    head(cur_score) = next_col
                else
                    Col(prev_col)%shared4 = next_col
                end if
                if (next_col /= COLAMD_EMPTY) then
                    Col(next_col)%shared3 = prev_col
                end if

                ! Scan the column
                cp     = Col(col_i)%start
                cp_end = cp + Col(col_i)%length
                do while (cp < cp_end)
                    row_i = A(cp)
                    cp = cp + 1
                    row_mark = Row(row_i)%shared2
                    if (row_mark < ALIVE) cycle
                    set_difference = row_mark - tag_mark
                    if (set_difference < 0_int_t) then
                        set_difference = Row(row_i)%shared1  ! degree
                    end if
                    set_difference = set_difference - col_thickness
                    if (set_difference == 0_int_t .and. aggressive) then
                        Row(row_i)%shared2 = DEAD
                    else
                        Row(row_i)%shared2 = set_difference + tag_mark
                    end if
                end do
            end do

            ! Add up set differences for each column
            rp     = pivot_row_start
            rp_end = rp + pivot_row_length
            do while (rp < rp_end)
                col_i = A(rp)
                rp = rp + 1

                hash      = 0_c_int64_t
                cur_score = 0_int_t
                cp     = Col(col_i)%start
                new_cp = cp
                cp_end = cp + Col(col_i)%length

                do while (cp < cp_end)
                    row_i = A(cp)
                    cp = cp + 1
                    row_mark = Row(row_i)%shared2
                    if (row_mark < ALIVE) cycle
                    A(new_cp) = row_i
                    new_cp = new_cp + 1
                    hash = hash + int(row_i, c_int64_t)
                    cur_score = cur_score + (row_mark - tag_mark)
                    cur_score = min(cur_score, n_col)
                end do

                Col(col_i)%length = new_cp - Col(col_i)%start

                if (Col(col_i)%length == 0_int_t) then
                    ! Further mass elimination
                    Col(col_i)%start = DEAD_PRINCIPAL
                    pivot_row_degree = pivot_row_degree - Col(col_i)%shared1
                    Col(col_i)%shared2 = k  ! order
                    k = k + Col(col_i)%shared1
                else
                    ! Prepare for supercolumn detection
                    Col(col_i)%shared2 = cur_score
                    if (SUPERLU_INDEX_BITS == 32) then
                        hash = iand(hash, int(z'FFFFFFFF', c_int64_t))
                    end if
                    h_idx = int(mod(hash, int(n_col + 1_int_t, c_int64_t)), int_t)

                    head_column = head(h_idx)
                    if (head_column > COLAMD_EMPTY) then
                        first_col = Col(head_column)%shared3
                        Col(head_column)%shared3 = col_i
                    else
                        first_col = -(head_column + 2_int_t)
                        head(h_idx) = -(col_i + 2_int_t)
                    end if
                    Col(col_i)%shared4 = first_col  ! hash_next
                    Col(col_i)%shared3 = h_idx      ! hash
                end if
            end do

            ! Supercolumn detection
            call detect_super_cols(Col, A, head, pivot_row_start, pivot_row_length)

            ! Kill the pivotal column
            Col(pivot_col)%start = DEAD_PRINCIPAL

            ! Clear mark
            tag_mark = clear_mark(tag_mark + max_deg + 1_int_t, max_mark, n_row, Row)

            ! Finalize the new pivot row and column scores
            rp     = pivot_row_start
            new_rp = rp
            rp_end = rp + pivot_row_length
            do while (rp < rp_end)
                col_i = A(rp)
                rp = rp + 1
                if (Col(col_i)%start < ALIVE) cycle

                A(new_rp) = col_i
                new_rp = new_rp + 1

                ! Add new pivot row to column
                A(Col(col_i)%start + Col(col_i)%length) = pivot_row
                Col(col_i)%length = Col(col_i)%length + 1_int_t

                cur_score = Col(col_i)%shared2 + pivot_row_degree
                max_score = n_col - k - Col(col_i)%shared1
                cur_score = cur_score - Col(col_i)%shared1
                cur_score = min(cur_score, max_score)
                Col(col_i)%shared2 = cur_score

                ! Place column back in degree list
                next_col = head(cur_score)
                Col(col_i)%shared4 = next_col
                Col(col_i)%shared3 = COLAMD_EMPTY
                if (next_col /= COLAMD_EMPTY) then
                    Col(next_col)%shared3 = col_i
                end if
                head(cur_score) = col_i
                min_score = min(min_score, cur_score)
            end do

            ! Resurrect the new pivot row
            if (pivot_row_degree > 0_int_t) then
                Row(pivot_row)%start   = pivot_row_start
                Row(pivot_row)%length  = new_rp - pivot_row_start
                Row(pivot_row)%shared1 = pivot_row_degree
                Row(pivot_row)%shared2 = 0_int_t
            end if
        end do
    end function find_ordering

    !> Order the non-principal columns and write final permutation into p.
    subroutine order_children(n_col, Col, p)
        integer(int_t), intent(in) :: n_col
        type(Colamd_Col), intent(inout) :: Col(0:)
        integer(int_t), intent(inout) :: p(0:)

        integer(int_t) :: i, c, parent, order

        do i = 0_int_t, n_col - 1_int_t
            if (Col(i)%start /= DEAD_PRINCIPAL .and. &
                Col(i)%shared2 == COLAMD_EMPTY) then
                parent = i
                do
                    parent = Col(parent)%shared1
                    if (Col(parent)%start == DEAD_PRINCIPAL) exit
                end do

                c = i
                order = Col(parent)%shared2
                do
                    Col(c)%shared2 = order
                    order = order + 1_int_t
                    Col(c)%shared1 = parent
                    c = Col(c)%shared1
                    if (Col(c)%shared2 /= COLAMD_EMPTY) exit
                end do
                Col(parent)%shared2 = order
            end if
        end do

        do c = 0_int_t, n_col - 1_int_t
            p(Col(c)%shared2) = c
        end do
    end subroutine order_children

    !> Detect supercolumns by matching columns in hash buckets.
    subroutine detect_super_cols(Col, A, head, row_start, row_length)
        type(Colamd_Col), intent(inout) :: Col(0:)
        integer(int_t), intent(in) :: A(0:)
        integer(int_t), intent(inout) :: head(0:)
        integer(int_t), intent(in) :: row_start, row_length

        integer(int_t) :: hash, rp, rp_end, c, super_c, cp1, cp2, length, &
                          prev_c, i, col_i, head_column, first_col
        logical :: same

        rp     = row_start
        rp_end = rp + row_length
        do while (rp < rp_end)
            col_i = A(rp)
            rp = rp + 1
            if (Col(col_i)%start < ALIVE) cycle

            hash = Col(col_i)%shared3
            head_column = head(hash)
            if (head_column > COLAMD_EMPTY) then
                first_col = Col(head_column)%shared3
            else
                first_col = -(head_column + 2_int_t)
            end if

            super_c = first_col
            do while (super_c /= COLAMD_EMPTY)
                length = Col(super_c)%length
                prev_c = super_c

                c = Col(super_c)%shared4
                do while (c /= COLAMD_EMPTY)
                    if (Col(c)%length /= length .or. &
                        Col(c)%shared2 /= Col(super_c)%shared2) then
                        prev_c = c
                        c = Col(c)%shared4
                        cycle
                    end if

                    cp1 = Col(super_c)%start
                    cp2 = Col(c)%start
                    same = .true.
                    do i = 0_int_t, length - 1_int_t
                        if (A(cp1 + i) /= A(cp2 + i)) then
                            same = .false.
                            exit
                        end if
                    end do

                    if (.not. same) then
                        prev_c = c
                        c = Col(c)%shared4
                        cycle
                    end if

                    ! Two columns are identical: absorb c into super_c
                    Col(super_c)%shared1 = Col(super_c)%shared1 + Col(c)%shared1
                    Col(c)%shared1 = super_c
                    Col(c)%start   = DEAD_NON_PRINCIPAL
                    Col(c)%shared2 = COLAMD_EMPTY
                    Col(prev_c)%shared4 = Col(c)%shared4
                    c = Col(c)%shared4
                end do

                super_c = Col(super_c)%shared4
            end do

            ! Empty this hash bucket
            if (head_column > COLAMD_EMPTY) then
                Col(head_column)%shared3 = COLAMD_EMPTY
            else
                head(hash) = COLAMD_EMPTY
            end if
        end do
    end subroutine detect_super_cols

    !> Defragment and compact columns and rows in A[0..pfree-1].
    function garbage_collection(n_row, n_col, Row, Col, A, pfree) result(new_pfree)
        integer(int_t), intent(in) :: n_row, n_col, pfree
        type(Colamd_Row), intent(inout) :: Row(0:)
        type(Colamd_Col), intent(inout) :: Col(0:)
        integer(int_t), intent(inout) :: A(0:)
        integer(int_t) :: new_pfree

        integer(int_t) :: psrc, pdest, j, r, c, length

        ! Defragment the columns
        pdest = 0_int_t
        do c = 0_int_t, n_col - 1_int_t
            if (Col(c)%start >= ALIVE) then
                psrc = Col(c)%start
                Col(c)%start = pdest
                length = Col(c)%length
                do j = 0_int_t, length - 1_int_t
                    r = A(psrc)
                    psrc = psrc + 1
                    if (Row(r)%shared2 >= ALIVE) then
                        A(pdest) = r
                        pdest = pdest + 1
                    end if
                end do
                Col(c)%length = pdest - Col(c)%start
            end if
        end do

        ! Prepare to defragment the rows
        do r = 0_int_t, n_row - 1_int_t
            if (Row(r)%shared2 < ALIVE .or. Row(r)%length == 0_int_t) then
                Row(r)%shared2 = DEAD
            else
                psrc = Row(r)%start
                Row(r)%shared2 = A(psrc)            ! first_column
                A(psrc) = ones_complement(r)
            end if
        end do

        ! Defragment the rows
        psrc = pdest
        do while (psrc < pfree)
            if (A(psrc) < 0_int_t) then
                r = ones_complement(A(psrc))
                A(psrc) = Row(r)%shared2
                Row(r)%start = pdest
                length = Row(r)%length
                do j = 0_int_t, length - 1_int_t
                    c = A(psrc)
                    psrc = psrc + 1
                    if (Col(c)%start >= ALIVE) then
                        A(pdest) = c
                        pdest = pdest + 1
                    end if
                end do
                Row(r)%length = pdest - Row(r)%start
            else
                psrc = psrc + 1
            end if
        end do

        new_pfree = pdest
    end function garbage_collection

    !> Clear Row[].mark array if needed, return new tag_mark.
    function clear_mark(tag_mark_in, max_mark, n_row, Row) result(tag_mark)
        integer(int_t), intent(in) :: tag_mark_in, max_mark, n_row
        type(Colamd_Row), intent(inout) :: Row(0:)
        integer(int_t) :: tag_mark, r

        tag_mark = tag_mark_in
        if (tag_mark <= 0_int_t .or. tag_mark >= max_mark) then
            do r = 0_int_t, n_row - 1_int_t
                if (Row(r)%shared2 >= ALIVE) then
                    Row(r)%shared2 = 0_int_t
                end if
            end do
            tag_mark = 1_int_t
        end if
    end function clear_mark

    !> Print error status and statistics in stats[].
    subroutine print_report(method, has_stats, stats)
        character(len=*), intent(in) :: method
        logical, intent(in) :: has_stats
        integer(int_t), intent(in) :: stats(0:)

        integer(int_t) :: i1, i2, i3, status

        call slu_print(NL // method // " version " // &
                       fmt_d(COLAMD_MAIN_VERSION) // "." // &
                       fmt_d(COLAMD_SUB_VERSION) // ", " // COLAMD_DATE // ": ")

        if (.not. has_stats) then
            call slu_print("No statistics available." // NL)
            return
        end if

        i1     = stats(COLAMD_INFO1)
        i2     = stats(COLAMD_INFO2)
        i3     = stats(COLAMD_INFO3)
        status = stats(COLAMD_STATUS)

        if (status >= 0_int_t) then
            call slu_print("OK.  ")
        else
            call slu_print("ERROR.  ")
        end if

        select case (int(status, c_int))
        case (COLAMD_OK_BUT_JUMBLED, COLAMD_OK)
            if (int(status, c_int) == COLAMD_OK_BUT_JUMBLED) then
                call slu_print("Matrix has unsorted or duplicate row indices." // NL)
                call slu_print(method // ": number of duplicate or out-of-order row indices: " // &
                               fmt_d(i3) // NL)
                call slu_print(method // ": last seen duplicate or out-of-order row index:   " // &
                               fmt_d(i2) // NL)
                call slu_print(method // ": last seen in column:                             " // &
                               fmt_d(i1))
            end if
            call slu_print(NL)
            call slu_print(method // ": number of dense or empty rows ignored:           " // &
                           fmt_d(stats(COLAMD_DENSE_ROW)) // NL)
            call slu_print(method // ": number of dense or empty columns ignored:        " // &
                           fmt_d(stats(COLAMD_DENSE_COL)) // NL)
            call slu_print(method // ": number of garbage collections performed:         " // &
                           fmt_d(stats(COLAMD_DEFRAG_COUNT)) // NL)

        case (COLAMD_ERROR_A_not_present)
            call slu_print("Array A (row indices of matrix) not present." // NL)

        case (COLAMD_ERROR_p_not_present)
            call slu_print("Array p (column pointers for matrix) not present." // NL)

        case (COLAMD_ERROR_nrow_negative)
            call slu_print("Invalid number of rows (" // fmt_d(i1) // ")." // NL)

        case (COLAMD_ERROR_ncol_negative)
            call slu_print("Invalid number of columns (" // fmt_d(i1) // ")." // NL)

        case (COLAMD_ERROR_nnz_negative)
            call slu_print("Invalid number of nonzero entries (" // fmt_d(i1) // ")." // NL)

        case (COLAMD_ERROR_p0_nonzero)
            call slu_print("Invalid column pointer, p [0] = " // fmt_d(i1) // &
                           ", must be zero." // NL)

        case (COLAMD_ERROR_A_too_small)
            call slu_print("Array A too small." // NL)
            call slu_print("        Need Alen >= " // fmt_d(i1) // &
                           ", but given only Alen = " // fmt_d(i2) // "." // NL)

        case (COLAMD_ERROR_col_length_negative)
            call slu_print("Column " // fmt_d(i1) // &
                           " has a negative number of nonzero entries (" // &
                           fmt_d(i2) // ")." // NL)

        case (COLAMD_ERROR_row_index_out_of_bounds)
            call slu_print("Row index (row " // fmt_d(i2) // &
                           ") out of bounds (" // fmt_d(0_int_t) // " to " // &
                           fmt_d(i3 - 1_int_t) // ") in column " // &
                           fmt_d(i1) // "." // NL)

        case (COLAMD_ERROR_out_of_memory)
            call slu_print("Out of memory." // NL)
        end select
    end subroutine print_report

    ! ==========================================================================
    ! User-callable C API routines (exported via bind(C, name=...))
    ! ==========================================================================

    !> Returns recommended value of Alen for colamd, or 0 on invalid input/overflow.
    function colamd_recommended(nnz, n_row, n_col) &
        bind(C, name=COLAMD_REC_NAME) result(res)
        integer(int_t), value :: nnz, n_row, n_col
        integer(c_size_t) :: res

        integer(c_size_t) :: s, c, r
        logical :: ok

        ok = .true.
        if (nnz < 0_int_t .or. n_row < 0_int_t .or. n_col < 0_int_t) then
            res = 0_c_size_t
            return
        end if
        s = t_mult(int(nnz, c_size_t), 2_c_size_t, ok)
        c = colamd_c_size(n_col, ok)
        r = colamd_r_size(n_row, ok)
        s = t_add(s, c, ok)
        s = t_add(s, r, ok)
        s = t_add(s, int(n_col, c_size_t), ok)
        s = t_add(s, int(nnz / 5_int_t, c_size_t), ok)
        ok = ok .and. (s < int(huge(0_int_t), c_size_t))
        if (ok) then
            res = s
        else
            res = 0_c_size_t
        end if
    end function colamd_recommended

    !> Set default parameter knobs for colamd and symamd.
    subroutine colamd_set_defaults(knobs_ptr) bind(C, name=COLAMD_DEF_NAME)
        type(c_ptr), value :: knobs_ptr

        real(dp), pointer :: knobs(:)
        integer :: i

        if (.not. c_associated(knobs_ptr)) return
        call c_f_pointer(knobs_ptr, knobs, [COLAMD_KNOBS])
        knobs(0:COLAMD_KNOBS - 1) => knobs

        do i = 0, COLAMD_KNOBS - 1
            knobs(i) = 0.0_dp
        end do
        knobs(COLAMD_DENSE_ROW)  = 10.0_dp
        knobs(COLAMD_DENSE_COL)  = 10.0_dp
        knobs(COLAMD_AGGRESSIVE) = 1.0_dp
    end subroutine colamd_set_defaults

    !> Symmetric approximate minimum degree ordering.
    function symamd(n, A_ptr, p_ptr, perm_ptr, knobs_ptr, stats_ptr, &
                    allocate_fn, release_fn) bind(C, name=SYMAMD_MAIN_NAME) &
        result(res)
        abstract interface
            function alloc_iface(nmemb, sz) bind(C) result(ptr)
                import :: c_ptr, c_size_t
                integer(c_size_t), value :: nmemb, sz
                type(c_ptr) :: ptr
            end function alloc_iface
            subroutine release_iface(ptr) bind(C)
                import :: c_ptr
                type(c_ptr), value :: ptr
            end subroutine release_iface
        end interface

        integer(int_t), value :: n
        type(c_ptr), value :: A_ptr, p_ptr, perm_ptr, knobs_ptr, stats_ptr
        type(c_funptr), value :: allocate_fn, release_fn
        integer(int_t) :: res

        procedure(alloc_iface), pointer :: alloc_p
        procedure(release_iface), pointer :: release_p
        type(c_ptr) :: count_ptr, mark_ptr, M_ptr
        integer(int_t), pointer :: stats(:), p(:), A(:), perm(:), count(:), &
                                   mark(:), M(:)
        real(dp), pointer :: knobs_in(:)
        real(dp), target :: cknobs(0:COLAMD_KNOBS - 1), default_knobs(0:COLAMD_KNOBS - 1)
        integer(c_size_t) :: Mlen
        integer(int_t) :: n_row, nnz, i, j, k, mnz, pp, last_row, length, &
                          dummy_it, ierr

        if (.not. c_associated(stats_ptr)) then
            res = COLAMD_FALSE
            return
        end if
        call c_f_pointer(stats_ptr, stats, [COLAMD_STATS])
        stats(0:COLAMD_STATS - 1) => stats

        do i = 0_int_t, int(COLAMD_STATS - 1, int_t)
            stats(i) = 0_int_t
        end do
        stats(COLAMD_STATUS) = int(COLAMD_OK, int_t)
        stats(COLAMD_INFO1)  = -1_int_t
        stats(COLAMD_INFO2)  = -1_int_t

        if (.not. c_associated(A_ptr)) then
            stats(COLAMD_STATUS) = int(COLAMD_ERROR_A_not_present, int_t)
            res = COLAMD_FALSE
            return
        end if

        if (.not. c_associated(p_ptr)) then
            stats(COLAMD_STATUS) = int(COLAMD_ERROR_p_not_present, int_t)
            res = COLAMD_FALSE
            return
        end if

        if (n < 0_int_t) then
            stats(COLAMD_STATUS) = int(COLAMD_ERROR_ncol_negative, int_t)
            stats(COLAMD_INFO1)  = n
            res = COLAMD_FALSE
            return
        end if

        call c_f_pointer(p_ptr, p, [n + 1_int_t])
        p(0:n) => p

        nnz = p(n)
        if (nnz < 0_int_t) then
            stats(COLAMD_STATUS) = int(COLAMD_ERROR_nnz_negative, int_t)
            stats(COLAMD_INFO1)  = nnz
            res = COLAMD_FALSE
            return
        end if

        if (p(0) /= 0_int_t) then
            stats(COLAMD_STATUS) = int(COLAMD_ERROR_p0_nonzero, int_t)
            stats(COLAMD_INFO1)  = p(0)
            res = COLAMD_FALSE
            return
        end if

        if (.not. c_associated(knobs_ptr)) then
            call colamd_set_defaults(c_loc(default_knobs(0)))
            cknobs = default_knobs
        else
            call c_f_pointer(knobs_ptr, knobs_in, [COLAMD_KNOBS])
            knobs_in(0:COLAMD_KNOBS - 1) => knobs_in
            cknobs = knobs_in
        end if

        call c_f_procpointer(allocate_fn, alloc_p)
        call c_f_procpointer(release_fn, release_p)

        count_ptr = alloc_p(int(n + 1_int_t, c_size_t), c_sizeof(dummy_it))
        if (.not. c_associated(count_ptr)) then
            stats(COLAMD_STATUS) = int(COLAMD_ERROR_out_of_memory, int_t)
            res = COLAMD_FALSE
            return
        end if

        mark_ptr = alloc_p(int(n + 1_int_t, c_size_t), c_sizeof(dummy_it))
        if (.not. c_associated(mark_ptr)) then
            stats(COLAMD_STATUS) = int(COLAMD_ERROR_out_of_memory, int_t)
            call release_p(count_ptr)
            res = COLAMD_FALSE
            return
        end if

        call c_f_pointer(count_ptr, count, [n + 1_int_t])
        count(0:n) => count
        call c_f_pointer(mark_ptr, mark, [n + 1_int_t])
        mark(0:n) => mark
        call c_f_pointer(A_ptr, A, [max(nnz, 1_int_t)])
        A(0:) => A
        call c_f_pointer(perm_ptr, perm, [n + 1_int_t])
        perm(0:n) => perm

        ! Compute column counts of M, check if A is valid
        stats(COLAMD_INFO3) = 0_int_t

        do i = 0_int_t, n - 1_int_t
            mark(i) = -1_int_t
        end do

        do j = 0_int_t, n - 1_int_t
            last_row = -1_int_t
            length = p(j + 1) - p(j)
            if (length < 0_int_t) then
                stats(COLAMD_STATUS) = int(COLAMD_ERROR_col_length_negative, int_t)
                stats(COLAMD_INFO1)  = j
                stats(COLAMD_INFO2)  = length
                call release_p(count_ptr)
                call release_p(mark_ptr)
                res = COLAMD_FALSE
                return
            end if

            do pp = p(j), p(j + 1) - 1_int_t
                i = A(pp)
                if (i < 0_int_t .or. i >= n) then
                    stats(COLAMD_STATUS) = int(COLAMD_ERROR_row_index_out_of_bounds, int_t)
                    stats(COLAMD_INFO1)  = j
                    stats(COLAMD_INFO2)  = i
                    stats(COLAMD_INFO3)  = n
                    call release_p(count_ptr)
                    call release_p(mark_ptr)
                    res = COLAMD_FALSE
                    return
                end if

                if (i <= last_row .or. mark(i) == j) then
                    stats(COLAMD_STATUS) = int(COLAMD_OK_BUT_JUMBLED, int_t)
                    stats(COLAMD_INFO1)  = j
                    stats(COLAMD_INFO2)  = i
                    stats(COLAMD_INFO3)  = stats(COLAMD_INFO3) + 1_int_t
                end if

                if (i > j .and. mark(i) /= j) then
                    count(i) = count(i) + 1_int_t
                    count(j) = count(j) + 1_int_t
                end if

                mark(i)  = j
                last_row = i
            end do
        end do

        ! Compute column pointers of M (in perm)
        perm(0) = 0_int_t
        do j = 1_int_t, n
            perm(j) = perm(j - 1) + count(j - 1)
        end do
        do j = 0_int_t, n - 1_int_t
            count(j) = perm(j)
        end do

        ! Construct M
        mnz   = perm(n)
        n_row = mnz / 2_int_t
        Mlen  = colamd_recommended(mnz, n_row, n)
        M_ptr = alloc_p(Mlen, c_sizeof(dummy_it))
        if (.not. c_associated(M_ptr)) then
            stats(COLAMD_STATUS) = int(COLAMD_ERROR_out_of_memory, int_t)
            call release_p(count_ptr)
            call release_p(mark_ptr)
            res = COLAMD_FALSE
            return
        end if
        call c_f_pointer(M_ptr, M, [max(int(Mlen, int_t), 1_int_t)])
        M(0:) => M

        k = 0_int_t
        if (stats(COLAMD_STATUS) == int(COLAMD_OK, int_t)) then
            do j = 0_int_t, n - 1_int_t
                do pp = p(j), p(j + 1) - 1_int_t
                    i = A(pp)
                    if (i > j) then
                        M(count(i)) = k
                        count(i) = count(i) + 1_int_t
                        M(count(j)) = k
                        count(j) = count(j) + 1_int_t
                        k = k + 1_int_t
                    end if
                end do
            end do
        else
            do i = 0_int_t, n - 1_int_t
                mark(i) = -1_int_t
            end do
            do j = 0_int_t, n - 1_int_t
                do pp = p(j), p(j + 1) - 1_int_t
                    i = A(pp)
                    if (i > j .and. mark(i) /= j) then
                        M(count(i)) = k
                        count(i) = count(i) + 1_int_t
                        M(count(j)) = k
                        count(j) = count(j) + 1_int_t
                        k = k + 1_int_t
                        mark(i) = j
                    end if
                end do
            end do
        end if

        call release_p(count_ptr)
        call release_p(mark_ptr)

        ! Adjust knobs for M (no dense rows in M)
        cknobs(COLAMD_DENSE_COL) = cknobs(COLAMD_DENSE_ROW)
        cknobs(COLAMD_DENSE_ROW) = -1.0_dp

        ! Order the columns of M
        ierr = colamd(n_row, n, int(Mlen, int_t), M_ptr, perm_ptr, &
                      c_loc(cknobs(0)), stats_ptr)

        ! A dense column in colamd means a dense row and col in symamd
        stats(COLAMD_DENSE_ROW) = stats(COLAMD_DENSE_COL)

        call release_p(M_ptr)
        res = COLAMD_TRUE
    end function symamd

    !> Column approximate minimum degree ordering.
    function colamd(n_row, n_col, Alen, A_ptr, p_ptr, knobs_ptr, stats_ptr) &
        bind(C, name=COLAMD_MAIN_NAME) result(res)
        integer(int_t), value :: n_row, n_col, Alen
        type(c_ptr), value :: A_ptr, p_ptr, knobs_ptr, stats_ptr
        integer(int_t) :: res

        integer(int_t), pointer, contiguous :: stats(:), A(:), p(:)
        real(dp), pointer :: knobs_in(:)
        real(dp), target :: knobs(0:COLAMD_KNOBS - 1)
        type(Colamd_Row), allocatable :: Row(:)
        type(Colamd_Col), allocatable :: Col(:)
        integer(int_t) :: i, nnz, n_col2, n_row2, ngarbage, max_deg, Alen_work
        integer(c_size_t) :: Row_size, Col_size, need
        logical :: aggressive, ok

        if (.not. c_associated(stats_ptr)) then
            res = COLAMD_FALSE
            return
        end if
        call c_f_pointer(stats_ptr, stats, [COLAMD_STATS])
        stats(0:COLAMD_STATS - 1) => stats

        do i = 0_int_t, int(COLAMD_STATS - 1, int_t)
            stats(i) = 0_int_t
        end do
        stats(COLAMD_STATUS) = int(COLAMD_OK, int_t)
        stats(COLAMD_INFO1)  = -1_int_t
        stats(COLAMD_INFO2)  = -1_int_t

        if (.not. c_associated(A_ptr)) then
            stats(COLAMD_STATUS) = int(COLAMD_ERROR_A_not_present, int_t)
            res = COLAMD_FALSE
            return
        end if

        if (.not. c_associated(p_ptr)) then
            stats(COLAMD_STATUS) = int(COLAMD_ERROR_p_not_present, int_t)
            res = COLAMD_FALSE
            return
        end if

        if (n_row < 0_int_t) then
            stats(COLAMD_STATUS) = int(COLAMD_ERROR_nrow_negative, int_t)
            stats(COLAMD_INFO1)  = n_row
            res = COLAMD_FALSE
            return
        end if

        if (n_col < 0_int_t) then
            stats(COLAMD_STATUS) = int(COLAMD_ERROR_ncol_negative, int_t)
            stats(COLAMD_INFO1)  = n_col
            res = COLAMD_FALSE
            return
        end if

        call c_f_pointer(p_ptr, p, [n_col + 1_int_t])
        p(0:n_col) => p

        nnz = p(n_col)
        if (nnz < 0_int_t) then
            stats(COLAMD_STATUS) = int(COLAMD_ERROR_nnz_negative, int_t)
            stats(COLAMD_INFO1)  = nnz
            res = COLAMD_FALSE
            return
        end if

        if (p(0) /= 0_int_t) then
            stats(COLAMD_STATUS) = int(COLAMD_ERROR_p0_nonzero, int_t)
            stats(COLAMD_INFO1)  = p(0)
            res = COLAMD_FALSE
            return
        end if

        if (.not. c_associated(knobs_ptr)) then
            call colamd_set_defaults(c_loc(knobs(0)))
        else
            call c_f_pointer(knobs_ptr, knobs_in, [COLAMD_KNOBS])
            knobs_in(0:COLAMD_KNOBS - 1) => knobs_in
            knobs = knobs_in
        end if

        aggressive = (knobs(COLAMD_AGGRESSIVE) /= 0.0_dp)

        ! Check workspace size (matching C's Col/Row struct allocation inside A)
        ok = .true.
        Col_size = colamd_c_size(n_col, ok)
        Row_size = colamd_r_size(n_row, ok)

        need = t_mult(int(nnz, c_size_t), 2_c_size_t, ok)
        need = t_add(need, int(n_col, c_size_t), ok)
        need = t_add(need, Col_size, ok)
        need = t_add(need, Row_size, ok)

        if (.not. ok .or. Alen < 0_int_t .or. &
            need > int(Alen, c_size_t) .or. &
            need > int(huge(0_int_t), c_size_t)) then
            stats(COLAMD_STATUS) = int(COLAMD_ERROR_A_too_small, int_t)
            stats(COLAMD_INFO1)  = int(need, int_t)
            stats(COLAMD_INFO2)  = Alen
            res = COLAMD_FALSE
            return
        end if

        Alen_work = Alen - int(Col_size + Row_size, int_t)
        call c_f_pointer(A_ptr, A, [max(Alen_work, 1_int_t)])
        A(0:) => A

        allocate(Col(0:n_col), Row(0:n_row))

        ! Construct the row and column data structures
        if (init_rows_cols(n_row, n_col, Row, Col, A, p, stats) == COLAMD_FALSE) then
            deallocate(Col, Row)
            res = COLAMD_FALSE
            return
        end if

        ! Initialize scores, kill dense rows/columns
        call init_scoring(n_row, n_col, Row, Col, A, p, knobs, &
                          n_row2, n_col2, max_deg)

        ! Order the supercolumns
        ngarbage = find_ordering(n_row, n_col, Alen_work, Row, Col, A, p, &
                                 n_col2, max_deg, 2_int_t * nnz, aggressive)

        ! Order the non-principal columns
        call order_children(n_col, Col, p)

        ! Return statistics in stats
        stats(COLAMD_DENSE_ROW)    = n_row - n_row2
        stats(COLAMD_DENSE_COL)    = n_col - n_col2
        stats(COLAMD_DEFRAG_COUNT) = ngarbage

        deallocate(Col, Row)
        res = COLAMD_TRUE
    end function colamd

    !> Print colamd statistics report.
    subroutine colamd_report(stats_ptr) bind(C, name=COLAMD_REP_NAME)
        type(c_ptr), value :: stats_ptr
        integer(int_t), pointer :: stats(:)
        integer(int_t) :: dummy(0:0)

        if (c_associated(stats_ptr)) then
            call c_f_pointer(stats_ptr, stats, [COLAMD_STATS])
            stats(0:COLAMD_STATS - 1) => stats
            call print_report("colamd", .true., stats)
        else
            dummy(0) = 0_int_t
            call print_report("colamd", .false., dummy)
        end if
    end subroutine colamd_report

    !> Print symamd statistics report.
    subroutine symamd_report(stats_ptr) bind(C, name=SYMAMD_REP_NAME)
        type(c_ptr), value :: stats_ptr
        integer(int_t), pointer :: stats(:)
        integer(int_t) :: dummy(0:0)

        if (c_associated(stats_ptr)) then
            call c_f_pointer(stats_ptr, stats, [COLAMD_STATS])
            stats(0:COLAMD_STATS - 1) => stats
            call print_report("symamd", .true., stats)
        else
            dummy(0) = 0_int_t
            call print_report("symamd", .false., dummy)
        end if
    end subroutine symamd_report

end module colamd_mod
