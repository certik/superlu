! module superlu_types: bind(C) derived types for every struct in
! supermatrix.h and slu_util.h, all enum constants of superlu_enum_consts.h
! and supermatrix.h, and the constants/macros of slu_util.h.
!
! Layouts are verified against the C compiler by port_tests/layout_check.
! Pointer members are type(c_ptr); use c_f_pointer to access the data, e.g.
!
!     type(NCformat), pointer :: Astore
!     real(dp), pointer :: nzval(:)
!     call c_f_pointer(A%Store, Astore)
!     call c_f_pointer(Astore%nzval, nzval, [Astore%nnz])
!     nzval(0:) => nzval          ! 0-based, like the C code
!
! Enum-typed members and constants are integer(c_int).
! Callers MUST use an only: list (many names here, e.g. TRANS, COL, ROW,
! FACT, COLAMD, collide with natural variable/procedure names).
module superlu_types
    use iso_c_binding, only: c_int, c_ptr, c_double, c_float
    use superlu_kinds, only: int_t, dp
    implicit none
    private

    ! ------------------------------------------------------------------
    ! supermatrix.h enums
    ! ------------------------------------------------------------------
    ! Stype_t
    integer(c_int), parameter, public :: SLU_NC = 0, SLU_NCP = 1, SLU_NR = 2, &
        SLU_SC = 3, SLU_SCP = 4, SLU_SR = 5, SLU_DN = 6, SLU_NR_loc = 7
    ! Dtype_t
    integer(c_int), parameter, public :: SLU_S = 0, SLU_D = 1, SLU_C = 2, &
        SLU_Z = 3
    ! Mtype_t
    integer(c_int), parameter, public :: SLU_GE = 0, SLU_TRLU = 1, &
        SLU_TRUU = 2, SLU_TRL = 3, SLU_TRU = 4, SLU_SYL = 5, SLU_SYU = 6, &
        SLU_HEL = 7, SLU_HEU = 8

    ! ------------------------------------------------------------------
    ! superlu_enum_consts.h enums
    ! ------------------------------------------------------------------
    ! yes_no_t
    integer(c_int), parameter, public :: NO = 0, YES = 1
    ! fact_t
    integer(c_int), parameter, public :: DOFACT = 0, SamePattern = 1, &
        SamePattern_SameRowPerm = 2, FACTORED = 3
    ! rowperm_t
    integer(c_int), parameter, public :: NOROWPERM = 0, LargeDiag_MC64 = 1, &
        LargeDiag_HWPM = 2, MY_PERMR = 3
    integer(c_int), parameter, public :: LargeDiag_AWPM = LargeDiag_HWPM
    ! colperm_t
    integer(c_int), parameter, public :: NATURAL = 0, MMD_ATA = 1, &
        MMD_AT_PLUS_A = 2, COLAMD = 3, METIS_AT_PLUS_A = 4, PARMETIS = 5, &
        METIS_ATA = 6, ZOLTAN = 7, MY_PERMC = 8
    ! trans_t
    integer(c_int), parameter, public :: NOTRANS = 0, TRANS = 1, CONJ = 2
    ! DiagScale_t
    integer(c_int), parameter, public :: NOEQUIL = 0, ROW = 1, COL = 2, &
        BOTH = 3
    ! IterRefine_t
    integer(c_int), parameter, public :: NOREFINE = 0, SLU_SINGLE = 1, &
        SLU_DOUBLE = 2, SLU_EXTRA = 3
    ! MemType
    integer(c_int), parameter, public :: LUSUP = 0, UCOL = 1, LSUB = 2, &
        USUB = 3, LLVL = 4, ULVL = 5, NO_MEMTYPE = 6
    ! stack_end_t
    integer(c_int), parameter, public :: HEAD = 0, TAIL = 1
    ! LU_space_t
    integer(c_int), parameter, public :: SYSTEM = 0, USER = 1
    ! norm_t
    integer(c_int), parameter, public :: ONE_NORM = 0, TWO_NORM = 1, &
        INF_NORM = 2
    ! milu_t
    integer(c_int), parameter, public :: SILU = 0, SMILU_1 = 1, SMILU_2 = 2, &
        SMILU_3 = 3
    ! rule_t (also #defined with the same values in slu_util.h)
    integer(c_int), parameter, public :: NODROP = int(z'0000'), &
        DROP_BASIC = int(z'0001'), DROP_PROWS = int(z'0002'), &
        DROP_COLUMN = int(z'0004'), DROP_AREA = int(z'0008'), &
        DROP_SECONDARY = int(z'000E'), DROP_DYNAMIC = int(z'0010'), &
        DROP_INTERP = int(z'0100')
    ! PhaseType
    integer(c_int), parameter, public :: COLPERM = 0, ROWPERM = 1, RELAX = 2, &
        ETREE = 3, EQUIL = 4, SYMBFAC = 5, DIST = 6, FACT = 7, COMM = 8, &
        COMM_DIAG = 9, COMM_RIGHT = 10, COMM_DOWN = 11, SOL_COMM = 12, &
        SOL_GEMM = 13, SOL_TRSM = 14, SOL_TOT = 15, RCOND = 16, SOLVE = 17, &
        REFINE = 18, TRSV = 19, GEMV = 20, FERR = 21, NPHASES = 22

    ! ------------------------------------------------------------------
    ! slu_util.h constants
    ! ------------------------------------------------------------------
    integer(c_int), parameter, public :: SUPERLU_MAJOR_VERSION = 7, &
        SUPERLU_MINOR_VERSION = 0, SUPERLU_PATCH_VERSION = 1
    !> number of marker arrays used in the symbolic factorization
    integer(c_int), parameter, public :: NO_MARKER = 3
    integer(c_int), parameter, public :: SLU_EMPTY = -1
    integer(c_int), parameter, public :: EMPTY = SLU_EMPTY
    integer(c_int), parameter, public :: FALSE = 0, TRUE = 1
    !> multiple of drop_sum to be added to diagonal (MILU)
    real(dp), parameter, public :: MILU_ALPHA = 1.0e-2_dp

    ! ------------------------------------------------------------------
    ! colamd.h constants (used by get_perm_c.c and colamd.c)
    ! ------------------------------------------------------------------
    integer(c_int), parameter, public :: COLAMD_KNOBS = 20, COLAMD_STATS = 20, &
        COLAMD_DENSE_ROW = 0, COLAMD_DENSE_COL = 1, COLAMD_AGGRESSIVE = 2, &
        COLAMD_DEFRAG_COUNT = 2, COLAMD_STATUS = 3, COLAMD_INFO1 = 4, &
        COLAMD_INFO2 = 5, COLAMD_INFO3 = 6
    integer(c_int), parameter, public :: COLAMD_OK = 0, &
        COLAMD_OK_BUT_JUMBLED = 1, COLAMD_ERROR_A_not_present = -1, &
        COLAMD_ERROR_p_not_present = -2, COLAMD_ERROR_nrow_negative = -3, &
        COLAMD_ERROR_ncol_negative = -4, COLAMD_ERROR_nnz_negative = -5, &
        COLAMD_ERROR_p0_nonzero = -6, COLAMD_ERROR_A_too_small = -7, &
        COLAMD_ERROR_col_length_negative = -8, &
        COLAMD_ERROR_row_index_out_of_bounds = -9, &
        COLAMD_ERROR_out_of_memory = -10, COLAMD_ERROR_internal_error = -999

    ! ------------------------------------------------------------------
    ! supermatrix.h structs
    ! ------------------------------------------------------------------
    type, bind(C), public :: SuperMatrix
        integer(c_int) :: Stype     ! Stype_t
        integer(c_int) :: Dtype     ! Dtype_t
        integer(c_int) :: Mtype     ! Mtype_t
        integer(int_t) :: nrow
        integer(int_t) :: ncol
        type(c_ptr)    :: Store     ! void *
    end type SuperMatrix

    !> Stype == SLU_NC
    type, bind(C), public :: NCformat
        integer(int_t) :: nnz
        type(c_ptr)    :: nzval     ! void *
        type(c_ptr)    :: rowind    ! int_t *
        type(c_ptr)    :: colptr    ! int_t *
    end type NCformat

    !> Stype == SLU_NR
    type, bind(C), public :: NRformat
        integer(int_t) :: nnz
        type(c_ptr)    :: nzval     ! void *
        type(c_ptr)    :: colind    ! int_t *
        type(c_ptr)    :: rowptr    ! int_t *
    end type NRformat

    !> Stype == SLU_SC
    type, bind(C), public :: SCformat
        integer(int_t) :: nnz
        integer(int_t) :: nsuper
        type(c_ptr)    :: nzval          ! void *
        type(c_ptr)    :: nzval_colptr   ! int_t *
        type(c_ptr)    :: rowind         ! int_t *
        type(c_ptr)    :: rowind_colptr  ! int_t *
        type(c_ptr)    :: col_to_sup     ! int *
        type(c_ptr)    :: sup_to_col     ! int *
    end type SCformat

    !> Stype == SLU_SCP
    type, bind(C), public :: SCPformat
        integer(int_t) :: nnz
        integer(int_t) :: nsuper
        type(c_ptr)    :: nzval          ! void *
        type(c_ptr)    :: nzval_colbeg   ! int_t *
        type(c_ptr)    :: nzval_colend   ! int_t *
        type(c_ptr)    :: rowind         ! int_t *
        type(c_ptr)    :: rowind_colbeg  ! int_t *
        type(c_ptr)    :: rowind_colend  ! int_t *
        type(c_ptr)    :: col_to_sup     ! int *
        type(c_ptr)    :: sup_to_colbeg  ! int *
        type(c_ptr)    :: sup_to_colend  ! int *
    end type SCPformat

    !> Stype == SLU_NCP
    type, bind(C), public :: NCPformat
        integer(int_t) :: nnz
        type(c_ptr)    :: nzval     ! void *
        type(c_ptr)    :: rowind    ! int_t *
        type(c_ptr)    :: colbeg    ! int_t *
        type(c_ptr)    :: colend    ! int_t *
    end type NCPformat

    !> Stype == SLU_DN
    type, bind(C), public :: DNformat
        integer(int_t) :: lda
        type(c_ptr)    :: nzval     ! void *
    end type DNformat

    !> Stype == SLU_NR_loc
    type, bind(C), public :: NRformat_loc
        integer(int_t) :: nnz_loc
        integer(int_t) :: m_loc
        integer(int_t) :: fst_row
        type(c_ptr)    :: nzval     ! void *
        type(c_ptr)    :: rowptr    ! int_t *
        type(c_ptr)    :: colind    ! int_t *
    end type NRformat_loc

    !> struct NRformat_loc3d (SuperLU_DIST only; here for completeness)
    type, bind(C), public :: NRformat_loc3d
        type(c_ptr)    :: A_nfmt              ! NRformat_loc *
        type(c_ptr)    :: B3d                 ! void *
        integer(c_int) :: ldb
        integer(c_int) :: nrhs
        integer(c_int) :: m_loc
        type(c_ptr)    :: B2d                 ! void *
        type(c_ptr)    :: row_counts_int      ! int *
        type(c_ptr)    :: row_disp            ! int *
        type(c_ptr)    :: nnz_counts_int      ! int *
        type(c_ptr)    :: nnz_disp            ! int *
        type(c_ptr)    :: b_counts_int        ! int *
        type(c_ptr)    :: b_disp              ! int *
        integer(c_int) :: num_procs_to_send
        type(c_ptr)    :: procs_to_send_list  ! int *
        type(c_ptr)    :: send_count_list     ! int *
        integer(c_int) :: num_procs_to_recv
        type(c_ptr)    :: procs_recv_from_list  ! int *
        type(c_ptr)    :: recv_count_list     ! int *
    end type NRformat_loc3d

    ! ------------------------------------------------------------------
    ! slu_util.h structs
    ! ------------------------------------------------------------------
    type, bind(C), public :: superlu_options_t
        integer(c_int) :: Fact              ! fact_t
        integer(c_int) :: Equil             ! yes_no_t
        integer(c_int) :: ColPerm           ! colperm_t
        integer(c_int) :: Trans             ! trans_t
        integer(c_int) :: IterRefine        ! IterRefine_t
        real(c_double) :: DiagPivotThresh
        integer(c_int) :: SymmetricMode     ! yes_no_t
        integer(c_int) :: PivotGrowth       ! yes_no_t
        integer(c_int) :: ConditionNumber   ! yes_no_t
        integer(c_int) :: RowPerm           ! rowperm_t
        integer(c_int) :: ILU_DropRule
        real(c_double) :: ILU_DropTol
        real(c_double) :: ILU_FillFactor
        integer(c_int) :: ILU_Norm          ! norm_t
        real(c_double) :: ILU_FillTol
        integer(c_int) :: ILU_MILU          ! milu_t
        real(c_double) :: ILU_MILU_Dim
        integer(c_int) :: ParSymbFact       ! yes_no_t
        integer(c_int) :: ReplaceTinyPivot  ! yes_no_t
        integer(c_int) :: SolveInitialized  ! yes_no_t
        integer(c_int) :: RefineInitialized ! yes_no_t
        integer(c_int) :: PrintStat         ! yes_no_t
        integer(c_int) :: nnzL
        integer(c_int) :: nnzU
        integer(c_int) :: num_lookaheads
        integer(c_int) :: lookahead_etree   ! yes_no_t
        integer(c_int) :: SymPattern        ! yes_no_t
    end type superlu_options_t

    !> struct e_node / ExpHeader
    type, bind(C), public :: ExpHeader
        integer(int_t) :: size
        type(c_ptr)    :: mem       ! void *
    end type ExpHeader

    type, bind(C), public :: LU_stack_t
        integer(int_t) :: size
        integer(int_t) :: used
        integer(int_t) :: top1
        integer(int_t) :: top2
        type(c_ptr)    :: array     ! void *
    end type LU_stack_t

    type, bind(C), public :: SuperLUStat_t
        type(c_ptr)    :: panel_histo   ! int *
        type(c_ptr)    :: utime         ! double *
        type(c_ptr)    :: ops           ! flops_t * (float *)
        integer(c_int) :: TinyPivots
        integer(c_int) :: RefineSteps
        integer(c_int) :: expansions
    end type SuperLUStat_t

    type, bind(C), public :: mem_usage_t
        real(c_float) :: for_lu
        real(c_float) :: total_needed
    end type mem_usage_t

    type, bind(C), public :: GlobalLU_t
        type(c_ptr)    :: xsup      ! int *
        type(c_ptr)    :: supno     ! int *
        type(c_ptr)    :: lsub      ! int_t *
        type(c_ptr)    :: xlsub     ! int_t *
        type(c_ptr)    :: lusup     ! void *
        type(c_ptr)    :: xlusup    ! int_t *
        type(c_ptr)    :: ucol      ! void *
        type(c_ptr)    :: usub      ! int_t *
        type(c_ptr)    :: xusub     ! int_t *
        integer(int_t) :: nzlmax
        integer(int_t) :: nzumax
        integer(int_t) :: nzlumax
        integer(c_int) :: n
        integer(c_int) :: MemModel  ! LU_space_t
        integer(c_int) :: num_expansions
        type(c_ptr)    :: expanders ! ExpHeader *
        type(LU_stack_t) :: stack
    end type GlobalLU_t

    ! ------------------------------------------------------------------
    ! slu_util.h function-like macros
    ! ------------------------------------------------------------------
    public :: num_tempv, glu_int_array

contains

    !> NUM_TEMPV(m,w,t,b) = SUPERLU_MAX(m, (t + b)*w)
    pure integer(c_int) function num_tempv(m, w, t, b)
        integer(c_int), intent(in) :: m, w, t, b
        num_tempv = max(m, (t + b)*w)
    end function num_tempv

    !> GluIntArray(n) = 5 * (n) + 5
    pure integer(c_int) function glu_int_array(n)
        integer(c_int), intent(in) :: n
        glu_int_array = 5*n + 5
    end function glu_int_array

end module superlu_types
