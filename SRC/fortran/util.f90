!> Translation of SRC/util.c.
!>
!> Precision-independent utility functions: error abort, options defaults and
!> printing, SuperMatrix destructors, factor nonzero counting and fixupL,
!> StatInit/StatPrint/StatFree/LUFactFlops/LUSolveFlops, ifill, super_stats,
!> SpaSize, DenseSize, diagnostic printers and checkers.

!> Print message to stderr and exit with status -1.
subroutine superlu_abort_and_exit(msg) bind(C, name="superlu_abort_and_exit")
    use iso_c_binding, only: c_char, c_int
    use superlu_libc, only: libc_fputs, libc_stderr, libc_exit
    implicit none
    character(kind=c_char) :: msg(*)
    integer(c_int) :: ierr

    ierr = libc_fputs(msg, libc_stderr)
    call libc_exit(-1_c_int)
end subroutine superlu_abort_and_exit

!> Set the default values for the options argument.
subroutine set_default_options(options) bind(C, name="set_default_options")
    use iso_c_binding, only: c_double
    use superlu_types, only: superlu_options_t, DOFACT, YES, COLAMD, NOTRANS, &
                             NOREFINE, NO
    implicit none
    type(superlu_options_t) :: options

    options%Fact            = DOFACT
    options%Equil           = YES
    options%ColPerm         = COLAMD
    options%Trans           = NOTRANS
    options%IterRefine      = NOREFINE
    options%DiagPivotThresh = 1.0_c_double
    options%SymmetricMode   = NO
    options%PivotGrowth     = NO
    options%ConditionNumber = NO
    options%PrintStat       = YES
end subroutine set_default_options

!> Set the default values for the options argument for ILU.
subroutine ilu_set_default_options(options) bind(C, name="ilu_set_default_options")
    use iso_c_binding, only: c_double
    use superlu_types, only: superlu_options_t, LargeDiag_MC64, DROP_BASIC, &
                             DROP_AREA, INF_NORM, SILU
    use superlu_api, only: set_default_options
    implicit none
    type(superlu_options_t) :: options

    call set_default_options(options)

    ! further options for incomplete factorization
    options%DiagPivotThresh = 0.1_c_double
    options%RowPerm         = LargeDiag_MC64
    options%ILU_DropRule    = ior(DROP_BASIC, DROP_AREA)
    options%ILU_DropTol     = 1.0e-4_c_double
    options%ILU_FillFactor  = 10.0_c_double
    options%ILU_Norm        = INF_NORM
    options%ILU_MILU        = SILU
    options%ILU_MILU_Dim    = 3.0_c_double
    options%ILU_FillTol     = 1.0e-2_c_double
end subroutine ilu_set_default_options

!> Print the options setting.
subroutine print_options(options) bind(C, name="print_options")
    use superlu_types, only: superlu_options_t
    use superlu_libc, only: slu_print, NL
    use superlu_fmt, only: fmt_d, fmt_f
    implicit none
    type(superlu_options_t), intent(in) :: options
    character(len=1), parameter :: TAB = achar(9)

    call slu_print(".. options:" // NL)
    call slu_print(TAB // "Fact" // TAB // " " // fmt_d(options%Fact, 8) // NL)
    call slu_print(TAB // "Equil" // TAB // " " // fmt_d(options%Equil, 8) // NL)
    call slu_print(TAB // "ColPerm" // TAB // " " // fmt_d(options%ColPerm, 8) // NL)
    call slu_print(TAB // "DiagPivotThresh " // &
                   fmt_f(options%DiagPivotThresh, 4, 8) // NL)
    call slu_print(TAB // "Trans" // TAB // " " // fmt_d(options%Trans, 8) // NL)
    call slu_print(TAB // "IterRefine" // TAB // fmt_d(options%IterRefine, 4) // NL)
    call slu_print(TAB // "SymmetricMode" // TAB // &
                   fmt_d(options%SymmetricMode, 4) // NL)
    call slu_print(TAB // "PivotGrowth" // TAB // &
                   fmt_d(options%PivotGrowth, 4) // NL)
    call slu_print(TAB // "ConditionNumber" // TAB // &
                   fmt_d(options%ConditionNumber, 4) // NL)
    call slu_print(".." // NL)
end subroutine print_options

!> Print the ILU options setting.
subroutine print_ilu_options(options) bind(C, name="print_ilu_options")
    use superlu_types, only: superlu_options_t, MILU_ALPHA
    use superlu_libc, only: slu_print, NL
    use superlu_fmt, only: fmt_d, fmt_e, fmt_f
    implicit none
    type(superlu_options_t), intent(in) :: options
    character(len=1), parameter :: TAB = achar(9)
    character(len=32) :: hexbuf
    integer :: i, ic

    write(hexbuf, "(z0)") options%ILU_DropRule
    do i = 1, len_trim(hexbuf)
        ic = iachar(hexbuf(i:i))
        if (ic >= iachar("A") .and. ic <= iachar("F")) then
            hexbuf(i:i) = achar(ic + 32)
        end if
    end do

    call slu_print(".. ILU options:" // NL)
    call slu_print(TAB // "DiagPivotThresh" // TAB // &
                   fmt_e(options%DiagPivotThresh, 2, 6) // NL)
    call slu_print(TAB // "tau" // TAB // fmt_e(options%ILU_DropTol, 2, 6) // NL)
    call slu_print(TAB // "gamma" // TAB // fmt_f(options%ILU_FillFactor, 2, 6) // NL)
    call slu_print(TAB // "DropRule" // TAB // trim(hexbuf) // NL)
    call slu_print(TAB // "MILU" // TAB // fmt_d(options%ILU_MILU) // NL)
    call slu_print(TAB // "MILU_ALPHA" // TAB // fmt_e(MILU_ALPHA, 2, 6) // NL)
    call slu_print(TAB // "DiagFillTol" // TAB // &
                   fmt_e(options%ILU_FillTol, 2, 6) // NL)
    call slu_print(".." // NL)
end subroutine print_ilu_options

!> Deallocate the structure pointing to the actual storage of the matrix.
subroutine Destroy_SuperMatrix_Store(A) bind(C, name="Destroy_SuperMatrix_Store")
    use superlu_types, only: SuperMatrix
    use superlu_api, only: superlu_free
    implicit none
    type(SuperMatrix), intent(inout) :: A

    call superlu_free(A%Store)
end subroutine Destroy_SuperMatrix_Store

!> Deallocate SuperMatrix of type NC.
subroutine Destroy_CompCol_Matrix(A) bind(C, name="Destroy_CompCol_Matrix")
    use iso_c_binding, only: c_f_pointer
    use superlu_types, only: SuperMatrix, NCformat
    use superlu_api, only: superlu_free
    implicit none
    type(SuperMatrix), intent(inout) :: A
    type(NCformat), pointer :: Astore

    call c_f_pointer(A%Store, Astore)
    call superlu_free(Astore%rowind)
    call superlu_free(Astore%colptr)
    call superlu_free(Astore%nzval)
    call superlu_free(A%Store)
end subroutine Destroy_CompCol_Matrix

!> Deallocate SuperMatrix of type NR.
subroutine Destroy_CompRow_Matrix(A) bind(C, name="Destroy_CompRow_Matrix")
    use iso_c_binding, only: c_f_pointer
    use superlu_types, only: SuperMatrix, NRformat
    use superlu_api, only: superlu_free
    implicit none
    type(SuperMatrix), intent(inout) :: A
    type(NRformat), pointer :: Astore

    call c_f_pointer(A%Store, Astore)
    call superlu_free(Astore%colind)
    call superlu_free(Astore%rowptr)
    call superlu_free(Astore%nzval)
    call superlu_free(A%Store)
end subroutine Destroy_CompRow_Matrix

!> Deallocate SuperMatrix of type SC.
subroutine Destroy_SuperNode_Matrix(A) bind(C, name="Destroy_SuperNode_Matrix")
    use iso_c_binding, only: c_f_pointer
    use superlu_types, only: SuperMatrix, SCformat
    use superlu_api, only: superlu_free
    implicit none
    type(SuperMatrix), intent(inout) :: A
    type(SCformat), pointer :: Astore

    call c_f_pointer(A%Store, Astore)
    call superlu_free(Astore%rowind)
    call superlu_free(Astore%rowind_colptr)
    call superlu_free(Astore%nzval)
    call superlu_free(Astore%nzval_colptr)
    call superlu_free(Astore%col_to_sup)
    call superlu_free(Astore%sup_to_col)
    call superlu_free(A%Store)
end subroutine Destroy_SuperNode_Matrix

!> Deallocate SuperMatrix of type NCP.
subroutine Destroy_CompCol_Permuted(A) bind(C, name="Destroy_CompCol_Permuted")
    use iso_c_binding, only: c_f_pointer
    use superlu_types, only: SuperMatrix, NCPformat
    use superlu_api, only: superlu_free
    implicit none
    type(SuperMatrix), intent(inout) :: A
    type(NCPformat), pointer :: Astore

    call c_f_pointer(A%Store, Astore)
    call superlu_free(Astore%colbeg)
    call superlu_free(Astore%colend)
    call superlu_free(A%Store)
end subroutine Destroy_CompCol_Permuted

!> Deallocate SuperMatrix of type DN.
subroutine Destroy_Dense_Matrix(A) bind(C, name="Destroy_Dense_Matrix")
    use iso_c_binding, only: c_f_pointer
    use superlu_types, only: SuperMatrix, DNformat
    use superlu_api, only: superlu_free
    implicit none
    type(SuperMatrix), intent(inout) :: A
    type(DNformat), pointer :: Astore

    call c_f_pointer(A%Store, Astore)
    call superlu_free(Astore%nzval)
    call superlu_free(A%Store)
end subroutine Destroy_Dense_Matrix

!> Reset repfnz[] for the current column.
subroutine resetrep_col(nseg, segrep, repfnz) bind(C, name="resetrep_col")
    use iso_c_binding, only: c_int
    use superlu_kinds, only: int_t
    use superlu_types, only: SLU_EMPTY
    implicit none
    integer(c_int), value :: nseg
    integer(c_int), intent(in) :: segrep(0:*)
    integer(c_int), intent(inout) :: repfnz(0:*)
    integer(int_t) :: i, irep

    do i = 0, int(nseg, int_t) - 1
        irep = segrep(i)
        repfnz(irep) = SLU_EMPTY
    end do
end subroutine resetrep_col

!> Count the total number of nonzeros in factors L and U.
subroutine countnz(n, xprune, nnzL, nnzU, Glu) bind(C, name="countnz")
    use iso_c_binding, only: c_int, c_f_pointer
    use superlu_kinds, only: int_t
    use superlu_types, only: GlobalLU_t
    implicit none
    integer(c_int), value :: n
    integer(int_t), intent(in) :: xprune(0:*)
    integer(int_t), intent(out) :: nnzL, nnzU
    type(GlobalLU_t), intent(in) :: Glu
    integer(c_int) :: nsuper, fsupc, i, j
    integer(int_t) :: jlen
    integer(c_int), pointer :: xsup(:), supno(:)
    integer(int_t), pointer :: xlsub(:), xusub(:)

    call c_f_pointer(Glu%xsup, xsup, [n + 1])
    xsup(0:) => xsup
    call c_f_pointer(Glu%supno, supno, [n + 1])
    supno(0:) => supno
    call c_f_pointer(Glu%xlsub, xlsub, [n + 1])
    xlsub(0:) => xlsub
    call c_f_pointer(Glu%xusub, xusub, [n + 1])
    xusub(0:) => xusub

    nnzL   = 0
    nnzU   = xusub(n)
    nsuper = supno(n)

    if (n <= 0) return

    ! For each supernode
    do i = 0, nsuper
        fsupc = xsup(i)
        jlen = xlsub(fsupc + 1) - xlsub(fsupc)

        do j = fsupc, xsup(i + 1) - 1
            nnzL = nnzL + jlen
            nnzU = nnzU + (j - fsupc + 1)
            jlen = jlen - 1
        end do
    end do
end subroutine countnz

!> Count the total number of nonzeros in factors L and U (ILU variant).
subroutine ilu_countnz(n, nnzL, nnzU, Glu) bind(C, name="ilu_countnz")
    use iso_c_binding, only: c_int, c_f_pointer
    use superlu_kinds, only: int_t
    use superlu_types, only: GlobalLU_t
    implicit none
    integer(c_int), value :: n
    integer(int_t), intent(out) :: nnzL, nnzU
    type(GlobalLU_t), intent(in) :: Glu
    integer(c_int) :: nsuper, fsupc, i, j, jlen
    integer(c_int), pointer :: xsup(:), supno(:)
    integer(int_t), pointer :: xlsub(:), xusub(:)

    call c_f_pointer(Glu%xsup, xsup, [n + 1])
    xsup(0:) => xsup
    call c_f_pointer(Glu%supno, supno, [n + 1])
    supno(0:) => supno
    call c_f_pointer(Glu%xlsub, xlsub, [n + 1])
    xlsub(0:) => xlsub
    call c_f_pointer(Glu%xusub, xusub, [n + 1])
    xusub(0:) => xusub

    nnzL   = 0
    nnzU   = xusub(n)
    nsuper = supno(n)

    if (n <= 0) return

    ! For each supernode
    do i = 0, nsuper
        fsupc = xsup(i)
        jlen = int(xlsub(fsupc + 1) - xlsub(fsupc), c_int)

        do j = fsupc, xsup(i + 1) - 1
            nnzL = nnzL + jlen
            nnzU = nnzU + (j - fsupc + 1)
            jlen = jlen - 1
        end do
    end do
end subroutine ilu_countnz

!> Fix up the data storage lsub for L-subscripts.
!> Removes subscript sets for structural pruning and applies perm_r.
subroutine fixupL(n, perm_r, Glu) bind(C, name="fixupL")
    use iso_c_binding, only: c_int, c_f_pointer
    use superlu_kinds, only: int_t
    use superlu_types, only: GlobalLU_t
    implicit none
    integer(c_int), value :: n
    integer(c_int), intent(in) :: perm_r(0:*)
    type(GlobalLU_t), intent(inout) :: Glu
    integer(c_int) :: nsuper, fsupc, i, k
    integer(int_t) :: nextl, j, jstrt
    integer(c_int), pointer :: xsup(:), supno(:)
    integer(int_t), pointer :: lsub(:), xlsub(:)

    if (n <= 1) return

    call c_f_pointer(Glu%xsup, xsup, [n + 1])
    xsup(0:) => xsup
    call c_f_pointer(Glu%supno, supno, [n + 1])
    supno(0:) => supno
    call c_f_pointer(Glu%lsub, lsub, [Glu%nzlmax])
    lsub(0:) => lsub
    call c_f_pointer(Glu%xlsub, xlsub, [n + 1])
    xlsub(0:) => xlsub

    nextl  = 0
    nsuper = supno(n)

    ! For each supernode ...
    do i = 0, nsuper
        fsupc = xsup(i)
        jstrt = xlsub(fsupc)
        xlsub(fsupc) = nextl
        do j = jstrt, xlsub(fsupc + 1) - 1
            lsub(nextl) = perm_r(lsub(j)) ! Now indexed into P*A
            nextl = nextl + 1
        end do
        do k = fsupc + 1, xsup(i + 1) - 1
            xlsub(k) = nextl ! Other columns in supernode i
        end do
    end do

    xlsub(n) = nextl
end subroutine fixupL

!> Diagnostic print of segment info after panel_dfs().
subroutine print_panel_seg(n, w, jcol, nseg, segrep, repfnz) &
        bind(C, name="print_panel_seg")
    use iso_c_binding, only: c_int
    use superlu_libc, only: slu_print, NL
    use superlu_fmt, only: fmt_d
    implicit none
    integer(c_int), value :: n, w, jcol, nseg
    integer(c_int), intent(in) :: segrep(0:*), repfnz(0:*)
    integer(c_int) :: j, k
    character(len=1), parameter :: TAB = achar(9)

    do j = jcol, jcol + w - 1
        call slu_print(TAB // "col " // fmt_d(j) // ":" // NL)
        do k = 0, nseg - 1
            call slu_print(TAB // TAB // "seg " // fmt_d(k) // ", segrep " // &
                           fmt_d(segrep(k)) // ", repfnz " // &
                           fmt_d(repfnz((j - jcol) * n + segrep(k))) // NL)
        end do
    end do
end subroutine print_panel_seg

!> Initialize SuperLU stat.
subroutine StatInit(stat) bind(C, name="StatInit")
    use iso_c_binding, only: c_int, c_double, c_float, c_size_t, c_sizeof, &
                             c_associated, c_f_pointer, c_null_char
    use superlu_types, only: SuperLUStat_t, NPHASES
    use superlu_libc, only: NL
    use superlu_api, only: sp_ienv, int32Calloc, superlu_malloc, &
                           superlu_abort_and_exit
    implicit none
    type(SuperLUStat_t), intent(inout) :: stat
    integer(c_int) :: i, w, panel_size, relax
    real(c_double), pointer :: utime(:)
    real(c_float), pointer :: ops(:)

    panel_size = sp_ienv(1_c_int)
    relax = sp_ienv(2_c_int)
    w = max(panel_size, relax)
    stat%panel_histo = int32Calloc(w + 1_c_int)
    stat%utime = superlu_malloc(int(NPHASES, c_size_t) * c_sizeof(0.0_c_double))
    if (.not. c_associated(stat%utime)) then
        call superlu_abort_and_exit( &
            "SUPERLU_MALLOC fails for stat->utime" // NL // c_null_char)
    end if
    stat%ops = superlu_malloc(int(NPHASES, c_size_t) * c_sizeof(0.0_c_float))
    if (.not. c_associated(stat%ops)) then
        call superlu_abort_and_exit( &
            "SUPERLU_MALLOC fails for stat->ops" // NL // c_null_char)
    end if
    call c_f_pointer(stat%utime, utime, [NPHASES])
    utime(0:) => utime
    call c_f_pointer(stat%ops, ops, [NPHASES])
    ops(0:) => ops
    do i = 0, NPHASES - 1
        utime(i) = 0.0_c_double
        ops(i) = 0.0_c_float
    end do
    stat%TinyPivots = 0
    stat%RefineSteps = 0
    stat%expansions = 0
end subroutine StatInit

!> Display SuperLU stat.
subroutine StatPrint(stat) bind(C, name="StatPrint")
    use iso_c_binding, only: c_double, c_float, c_f_pointer
    use superlu_kinds, only: dp
    use superlu_types, only: SuperLUStat_t, NPHASES, FACT, SOLVE
    use superlu_libc, only: slu_print, NL
    use superlu_fmt, only: fmt_d, fmt_e, fmt_f
    implicit none
    type(SuperLUStat_t), intent(in) :: stat
    real(c_double), pointer :: utime(:)
    real(c_float), pointer :: ops(:)
    character(len=1), parameter :: TAB = achar(9)

    call c_f_pointer(stat%utime, utime, [NPHASES])
    utime(0:) => utime
    call c_f_pointer(stat%ops, ops, [NPHASES])
    ops(0:) => ops

    call slu_print("Factor time  = " // fmt_f(utime(FACT), 5, 8) // NL)
    if (utime(FACT) /= 0.0_dp) then
        call slu_print("Factor flops = " // fmt_e(real(ops(FACT), dp)) // &
                       TAB // "Mflops = " // &
                       fmt_f(real(ops(FACT), dp) * 1.0e-6_dp / utime(FACT), 2, 8) // NL)
    end if

    call slu_print("Solve time   = " // fmt_f(utime(SOLVE), 4, 8) // NL)
    if (utime(SOLVE) /= 0.0_dp) then
        call slu_print("Solve flops = " // fmt_e(real(ops(SOLVE), dp)) // &
                       TAB // "Mflops = " // &
                       fmt_f(real(ops(SOLVE), dp) * 1.0e-6_dp / utime(SOLVE), 2, 8) // NL)
    end if

    call slu_print("Number of memory expansions: " // fmt_d(stat%expansions) // NL)
end subroutine StatPrint

!> Deallocate SuperLU stat.
subroutine StatFree(stat) bind(C, name="StatFree")
    use superlu_types, only: SuperLUStat_t
    use superlu_api, only: superlu_free
    implicit none
    type(SuperLUStat_t), intent(inout) :: stat

    call superlu_free(stat%panel_histo)
    call superlu_free(stat%utime)
    call superlu_free(stat%ops)
end subroutine StatFree

!> Get operations for LU factorization.
real(c_float) function LUFactFlops(stat) bind(C, name="LUFactFlops")
    use iso_c_binding, only: c_float, c_f_pointer
    use superlu_types, only: SuperLUStat_t, NPHASES, FACT
    implicit none
    type(SuperLUStat_t), intent(in) :: stat
    real(c_float), pointer :: ops(:)

    call c_f_pointer(stat%ops, ops, [NPHASES])
    ops(0:) => ops
    LUFactFlops = ops(FACT)
end function LUFactFlops

!> Get operations for LU solve.
real(c_float) function LUSolveFlops(stat) bind(C, name="LUSolveFlops")
    use iso_c_binding, only: c_float, c_f_pointer
    use superlu_types, only: SuperLUStat_t, NPHASES, SOLVE
    implicit none
    type(SuperLUStat_t), intent(in) :: stat
    real(c_float), pointer :: ops(:)

    call c_f_pointer(stat%ops, ops, [NPHASES])
    ops(0:) => ops
    LUSolveFlops = ops(SOLVE)
end function LUSolveFlops

!> Fill an integer array with a given value.
subroutine ifill(a, alen, ival) bind(C, name="ifill")
    use iso_c_binding, only: c_int
    implicit none
    integer(c_int) :: a(0:*)
    integer(c_int), value :: alen, ival
    integer(c_int) :: i

    do i = 0, alen - 1
        a(i) = ival
    end do
end subroutine ifill

!> Print statistics of the supernodes.
subroutine super_stats(nsuper, xsup) bind(C, name="super_stats")
    use iso_c_binding, only: c_int, c_float
    use superlu_libc, only: slu_print, NL
    use superlu_fmt, only: fmt_d
    use superlu_api, only: ifill
    implicit none
    integer(c_int), value :: nsuper
    integer(c_int), intent(in) :: xsup(0:*)
    integer(c_int), parameter :: NBUCKS = 10
    integer(c_int) :: nsup1, i, isize, whichb, bl, bh, max_sup_size
    integer(c_int) :: bucket(0:NBUCKS-1)
    character(len=1), parameter :: TAB = achar(9)

    nsup1 = 0
    max_sup_size = 0

    do i = 0, nsuper
        isize = xsup(i + 1) - xsup(i)
        if (isize == 1) nsup1 = nsup1 + 1
        if (max_sup_size < isize) max_sup_size = isize
    end do

    call slu_print("    Supernode statistics:" // NL // TAB // &
                   "no of super = " // fmt_d(nsuper + 1_c_int) // NL)
    call slu_print(TAB // "max supernode size = " // fmt_d(max_sup_size) // NL)
    call slu_print(TAB // "no of size 1 supernodes = " // fmt_d(nsup1) // NL)

    ! Histogram of the supernode sizes
    call ifill(bucket, NBUCKS, 0_c_int)

    do i = 0, nsuper
        isize = xsup(i + 1) - xsup(i)
        whichb = int(real(isize, c_float) / real(max_sup_size, c_float) * &
                     real(NBUCKS, c_float), c_int)
        if (whichb >= NBUCKS) whichb = NBUCKS - 1
        bucket(whichb) = bucket(whichb) + 1
    end do

    call slu_print(TAB // "Histogram of supernode sizes:" // NL)
    do i = 0, NBUCKS - 1
        bl = int(real(i, c_float) * real(max_sup_size, c_float) / &
                 real(NBUCKS, c_float), c_int)
        bh = int(real(i + 1, c_float) * real(max_sup_size, c_float) / &
                 real(NBUCKS, c_float), c_int)
        call slu_print(TAB // "snode: " // fmt_d(bl + 1_c_int) // "-" // &
                       fmt_d(bh) // TAB // TAB // fmt_d(bucket(i)) // NL)
    end do
end subroutine super_stats

!> Estimate SPA size in KB.
real(c_float) function SpaSize(n, np, sum_npw) bind(C, name="SpaSize")
    use iso_c_binding, only: c_int, c_float, c_double
    implicit none
    integer(c_int), value :: n, np
    real(c_float), value :: sum_npw

    SpaSize = real(real(sum_npw * 8.0_c_float + real(np * 8, c_float) + &
                        real(n * 4, c_float), c_double) / 1024.0_c_double, c_float)
end function SpaSize

!> Estimate dense size in KB.
real(c_float) function DenseSize(n, sum_nw) bind(C, name="DenseSize")
    use iso_c_binding, only: c_int, c_float, c_double
    implicit none
    integer(c_int), value :: n
    real(c_float), value :: sum_nw

    DenseSize = real(real(sum_nw * 8.0_c_float + real(n * 8, c_float), c_double) / &
                     1024.0_c_double, c_float)
end function DenseSize

!> Check whether repfnz[] == SLU_EMPTY after reset.
subroutine check_repfnz(n, w, jcol, repfnz) bind(C, name="check_repfnz")
    use iso_c_binding, only: c_int, c_null_char
    use superlu_types, only: SLU_EMPTY
    use superlu_libc, only: libc_fputs, libc_stderr, NL
    use superlu_fmt, only: fmt_d
    use superlu_api, only: superlu_abort_and_exit
    implicit none
    integer(c_int), value :: n, w, jcol
    integer(c_int), intent(in) :: repfnz(0:*)
    integer(c_int) :: jj, k, ierr

    do jj = jcol, jcol + w - 1
        do k = 0, n - 1
            if (repfnz((jj - jcol) * n + k) /= SLU_EMPTY) then
                ierr = libc_fputs("col " // fmt_d(jj) // ", repfnz_col[" // &
                                  fmt_d(k) // "] = " // &
                                  fmt_d(repfnz((jj - jcol) * n + k)) // NL // &
                                  c_null_char, libc_stderr)
                call superlu_abort_and_exit("check_repfnz" // NL // c_null_char)
            end if
        end do
    end do
end subroutine check_repfnz

!> Print a summary of the testing results.
subroutine PrintSumm(type, nfail, nrun, nerrs) bind(C, name="PrintSumm")
    use iso_c_binding, only: c_char, c_int
    use superlu_libc, only: slu_print, f_string, NL
    use superlu_fmt, only: fmt_d, fmt_s
    implicit none
    character(kind=c_char), intent(in) :: type(*)
    integer(c_int), value :: nfail, nrun, nerrs

    if (nfail > 0) then
        call slu_print(fmt_s(f_string(type), 3) // " driver: " // &
                       fmt_d(nfail) // " out of " // fmt_d(nrun) // &
                       " tests failed to pass the threshold" // NL)
    else
        call slu_print("All tests for " // fmt_s(f_string(type), 3) // &
                       " driver passed the threshold (" // fmt_d(nrun, 6) // &
                       " tests run)" // NL)
    end if

    if (nerrs > 0) then
        call slu_print(fmt_d(nerrs, 6) // " error messages recorded" // NL)
    end if
end subroutine PrintSumm

!> Print content of int array.
subroutine print_int_vec(what, n, vec) bind(C, name="print_int_vec")
    use iso_c_binding, only: c_char, c_int
    use superlu_libc, only: slu_print, f_string, NL
    use superlu_fmt, only: fmt_d
    implicit none
    character(kind=c_char), intent(in) :: what(*)
    integer(c_int), value :: n
    integer(c_int), intent(in) :: vec(0:*)
    integer(c_int) :: i
    character(len=1), parameter :: TAB = achar(9)

    call slu_print(f_string(what) // NL)
    do i = 0, n - 1
        call slu_print(fmt_d(i) // TAB // fmt_d(vec(i)) // NL)
    end do
end subroutine print_int_vec

!> Print content of int array with index numbers after every tenth entry.
subroutine slu_PrintInt10(name, len, x) bind(C, name="slu_PrintInt10")
    use iso_c_binding, only: c_char, c_int
    use superlu_libc, only: slu_print, f_string, NL
    use superlu_fmt, only: fmt_d, fmt_s
    implicit none
    character(kind=c_char), intent(in) :: name(*)
    integer(c_int), value :: len
    integer(c_int), intent(in) :: x(0:*)
    integer(c_int) :: i
    character(len=1), parameter :: TAB = achar(9)

    call slu_print(fmt_s(f_string(name), 10) // ":")
    do i = 0, len - 1
        if (mod(i, 10) == 0) then
            call slu_print(NL // TAB // "[" // fmt_d(i, 2) // "-" // &
                           fmt_d(i + 9_c_int, 2) // "]")
        end if
        call slu_print(fmt_d(x(i), 6))
    end do
    call slu_print(NL)
end subroutine slu_PrintInt10

!> Validity check of a permutation.
subroutine check_perm(what, n, perm) bind(C, name="check_perm")
    use iso_c_binding, only: c_char, c_int, c_ptr, c_f_pointer, c_null_char
    use superlu_libc, only: slu_print, f_string, NL
    use superlu_fmt, only: fmt_d
    use superlu_api, only: int32Malloc, superlu_free, superlu_abort_and_exit
    implicit none
    character(kind=c_char), intent(in) :: what(*)
    integer(c_int), value :: n
    integer(c_int), intent(in) :: perm(0:*)
    integer(c_int) :: i
    type(c_ptr) :: marker_ptr
    integer(c_int), pointer :: marker(:)
    logical :: invalid

    marker_ptr = int32Malloc(n)
    if (n > 0) then
        call c_f_pointer(marker_ptr, marker, [n])
        marker(0:) => marker
        do i = 0, n - 1
            marker(i) = 0
        end do

        do i = 0, n - 1
            invalid = (perm(i) < 0 .or. perm(i) >= n)
            if (.not. invalid) invalid = (marker(perm(i)) == 1)
            if (invalid) then
                call slu_print(f_string(what) // ": Not a valid PERM[" // &
                               fmt_d(i) // "] = " // fmt_d(perm(i)) // NL)
                call superlu_abort_and_exit("check_perm" // NL // c_null_char)
            else
                marker(perm(i)) = 1
            end if
        end do
    end if

    call superlu_free(marker_ptr)
    call slu_print("check_perm: " // f_string(what) // ": n " // fmt_d(n) // NL)
end subroutine check_perm
