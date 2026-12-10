/* Coverage driver for utility / auxiliary routines called directly:
 * dgsequ, dlaqgs, dlangs, dgstrf + dgstrs, dgscon, dPivotGrowth, dGetDiagU,
 * sp_dgemv, sp_dgemm, dQuerySpace, dPrint_* printers, int printers, dmach,
 * dqselect, sp_ienv, option printers, matrix utilities of dutil.c.
 *   cov_util <hb file>
 */
#include "cov_common.h"

static void factor_and_check(const char *label, SuperMatrix *A, int colperm,
                             double thresh, int print_lu)
{
    int n = (int) A->ncol, i;
    int *perm_c = int32Malloc(n), *perm_r = int32Malloc(n), *etree = int32Malloc(n);
    SuperMatrix AC, L, U, B;
    superlu_options_t options;
    SuperLUStat_t stat;
    GlobalLU_t Glu;
    mem_usage_t mu;
    int_t info;
    int info2, relax, panel_size, t;
    double anorm, rcond, rpg, *b = doubleMalloc(3 * n), *xt = doubleMalloc(3 * n);
    double *diagU = doubleMalloc(n);
    static const char *norms[4] = {"M", "1", "O", "I"};

    printf("=== %s\n", label);
    memset(&options, 0, sizeof(options));
    set_default_options(&options);
    options.ColPerm = colperm;
    options.DiagPivotThresh = thresh;
    StatInit(&stat);
    get_perm_c(colperm, A, perm_c);
    sp_preorder(&options, A, perm_c, etree, &AC);
    panel_size = sp_ienv(1);
    relax = sp_ienv(2);
    dgstrf(&options, &AC, relax, panel_size, etree, NULL, 0, perm_c, perm_r,
           &L, &U, &Glu, &stat, &info);
    printf("dgstrf info %lld relax %d panel %d\n", (long long) info, relax, panel_size);
    if (info != 0) goto done;
    cov_LU(&L, &U);
    cov_ivec("perm_r", n, perm_r);
    cov_ivec("perm_c", n, perm_c);
    if (print_lu) {
        dPrint_SuperNode_Matrix("L", &L);
        dPrint_CompCol_Matrix("U", &U);
    }
    dQuerySpace(&L, &U, &mu);
    printf("dQuerySpace for_lu %.9e total_needed %.9e\n", mu.for_lu, mu.total_needed);
    for (i = 0; i < 4; ++i)
        printf("dlangs(%s) = %.17e\n", norms[i], dlangs((char *) norms[i], A));
    anorm = dlangs("1", A);
    dgscon("1", &L, &U, anorm, &rcond, &stat, &info2);
    printf("dgscon(1) rcond %.17e info %d\n", rcond, info2);
    anorm = dlangs("I", A);
    dgscon("I", &L, &U, anorm, &rcond, &stat, &info2);
    printf("dgscon(I) rcond %.17e info %d\n", rcond, info2);
    rpg = dPivotGrowth(n, A, perm_c, &L, &U);
    printf("dPivotGrowth %.17e\n", rpg);
    dGetDiagU(&L, diagU);
    cov_dvec("diagU", n, diagU);

    for (t = 0; t <= 2; ++t) {
        char name[32];
        cov_rhs(t, A, 3, xt, b);
        dCreate_Dense_Matrix(&B, n, 3, b, n, SLU_DN, SLU_D, SLU_GE);
        dgstrs(t, &L, &U, perm_c, perm_r, &B, &stat, &info2);
        snprintf(name, sizeof(name), "dgstrs(trans=%d) x", t);
        printf("dgstrs info %d\n", info2);
        cov_dvec(name, 3 * n, b);
        dinf_norm_error(3, &B, xt);
        Destroy_SuperMatrix_Store(&B);
    }
    Destroy_SuperNode_Matrix(&L);
    Destroy_CompCol_Matrix(&U);
done:
    Destroy_CompCol_Permuted(&AC);
    StatFree(&stat);
    SUPERLU_FREE(perm_c); SUPERLU_FREE(perm_r); SUPERLU_FREE(etree);
    SUPERLU_FREE(b); SUPERLU_FREE(xt); SUPERLU_FREE(diagU);
}

static void equil_check(const char *label, SuperMatrix *A)
{
    int n = (int) A->ncol, info;
    double *r = doubleMalloc(n), *c = doubleMalloc(n);
    double rowcnd, colcnd, amax;
    char equed[1];
    printf("=== equil %s\n", label);
    dgsequ(A, r, c, &rowcnd, &colcnd, &amax, &info);
    printf("dgsequ info %d rowcnd %.17e colcnd %.17e amax %.17e\n", info,
           rowcnd, colcnd, amax);
    cov_dvec("r", n, r);
    cov_dvec("c", n, c);
    dlaqgs(A, r, c, rowcnd, colcnd, amax, equed);
    printf("dlaqgs equed %c\n", equed[0]);
    cov_matrix("A_equil", A);
    /* force the other branches of dlaqgs */
    dlaqgs(A, r, c, 1.0, 0.01, amax, equed);
    printf("dlaqgs(rowcnd=1,colcnd=.01) equed %c\n", equed[0]);
    dlaqgs(A, r, c, 0.01, 1.0, amax, equed);
    printf("dlaqgs(rowcnd=.01,colcnd=1) equed %c\n", equed[0]);
    dlaqgs(A, r, c, 1.0, 1.0, 1e-320, equed);
    printf("dlaqgs(amax tiny) equed %c\n", equed[0]);
    cov_matrix("A_equil2", A);
    SUPERLU_FREE(r); SUPERLU_FREE(c);
}

static void blas_check(SuperMatrix *A)
{
    int n = (int) A->ncol, i;
    double *x = doubleMalloc(3 * n), *y = doubleMalloc(3 * n), *c = doubleMalloc(3 * n);
    for (i = 0; i < 3 * n; ++i) { x[i] = 1.0 / (i + 1); y[i] = 0.5 - i % 3; c[i] = 0.25 * i; }
    sp_dgemv("N", 1.5, A, x, 1, 0.25, y, 1);
    cov_dvec("sp_dgemv(N)", n, y);
    /* (non-unit strides are "Not implemented" in sp_dgemv: ABORT) */
    sp_dgemv("T", -2.0, A, x, 1, 1.0, y, 1);
    cov_dvec("sp_dgemv(T)", n, y);
    sp_dgemv("C", 0.5, A, x, 1, 0.0, y, 1);
    cov_dvec("sp_dgemv(C,beta=0)", n, y);
    sp_dgemv("N", 0.0, A, x, 1, 1.0, y, 1);
    cov_dvec("sp_dgemv(alpha=0)", n, y);
    sp_dgemm("N", "N", n, 3, n, 1.25, A, x, n, 0.5, c, n);
    cov_dvec("sp_dgemm(N)", 3 * n, c);
    sp_dgemm("T", "N", n, 2, n, 1.0, A, x, n, 0.0, c, n);
    cov_dvec("sp_dgemm(T)", 3 * n, c);
    SUPERLU_FREE(x); SUPERLU_FREE(y); SUPERLU_FREE(c);
}

static void misc_check(void)
{
    static const char *mach = "ESBPNRMULOX";
    double v[37];
    int i, iv[23];
    superlu_options_t options;
    SuperMatrix A, B, D;
    double *a, *at, *dense, *xtr;
    int_t *asub, *xa, *rowind, *colptr, nnz;

    printf("=== misc\n");
    for (i = 0; mach[i]; ++i) {
        char c[2] = {mach[i], 0};
        printf("dmach(%c) = %.17e\n", mach[i], dmach(c));
    }
    {
        char c[2] = {'e', 0}; /* lower case is not recognized by dmach */
        printf("dmach(e) = %.17e\n", dmach(c));
    }
    for (i = 1; i <= 8; ++i) printf("sp_ienv(%d) = %d\n", i, sp_ienv(i));
    for (i = 0; i < 37; ++i) v[i] = sin(1.0 + i * 0.7) * 100.0;
    for (i = -1; i <= 37; i += 6) {
        double w[37];
        memcpy(w, v, sizeof(v));
        printf("dqselect(37,%d) = %.17e\n", i, dqselect(37, w, i));
        cov_dvec("  reordered", 37, w);
    }
    printf("dqselect(1,0) = %.17e\n", dqselect(1, v, 0));
    {
        float fw[11];
        for (i = 0; i < 11; ++i) fw[i] = (float) v[i];
        printf("sqselect(11,4) = %.9e\n", sqselect(11, fw, 4));
    }
    for (i = 0; i < 23; ++i) iv[i] = (i * 7) % 23;
    print_int_vec("iv", 23, iv);
    slu_PrintInt10("iv10", 23, iv);
    check_perm("iv", 23, iv);
    print_double_vec("v", 5, v);
    ifill(iv, 23, -3);
    cov_ivec("ifill", 23, iv);
    dfill(v, 37, 2.5);
    cov_dvec("dfill", 37, v);

    memset(&options, 0, sizeof(options));
    set_default_options(&options);
    print_options(&options);
    ilu_set_default_options(&options);
    print_ilu_options(&options);
    printf("ilu defaults: thresh %.17e droprule %d droptol %.17e fill %.17e "
           "norm %d milu %d dim %.17e filltol %.17e rowperm %d\n",
           options.DiagPivotThresh, options.ILU_DropRule, options.ILU_DropTol,
           options.ILU_FillFactor, options.ILU_Norm, options.ILU_MILU,
           options.ILU_MILU_Dim, options.ILU_FillTol, options.RowPerm);

    /* small random matrix: printers and format conversions */
    cov_random_matrix(9, 2, 1, 0, 31, &nnz, &a, &asub, &xa);
    dCreate_CompCol_Matrix(&A, 9, 9, nnz, a, asub, xa, SLU_NC, SLU_D, SLU_GE);
    dPrint_CompCol_Matrix("A9", &A);
    {   /* dCopy_CompCol_Matrix copies into an existing B */
        double *ba;
        int_t *basub, *bxa;
        dallocateA(9, nnz, &ba, &basub, &bxa);
        dCreate_CompCol_Matrix(&B, 9, 9, nnz, ba, basub, bxa, SLU_NC, SLU_D, SLU_GE);
    }
    dCopy_CompCol_Matrix(&A, &B);
    cov_matrix("copy", &B);
    /* treat CSC of A as CSR of A^T and convert back */
    dCompRow_to_CompCol(9, 9, nnz, a, asub, xa, &at, &rowind, &colptr);
    cov_dvec("CompRow_to_CompCol nzval", (int) nnz, at);
    cov_itvec("CompRow_to_CompCol rowind", nnz, rowind);
    cov_itvec("CompRow_to_CompCol colptr", 10, colptr);
    {
        SuperMatrix R;
        dCreate_CompRow_Matrix(&R, 9, 9, nnz, at, rowind, colptr, SLU_NR, SLU_D, SLU_GE);
        Destroy_CompRow_Matrix(&R);
    }
    dense = doubleMalloc(9 * 4);
    xtr = doubleMalloc(9 * 2);
    dGenXtrue(9, 2, xtr, 9);
    cov_dvec("dGenXtrue", 18, xtr);
    dCreate_Dense_Matrix(&D, 9, 2, dense, 9, SLU_DN, SLU_D, SLU_GE);
    dFillRHS(NOTRANS, 2, xtr, 9, &A, &D);
    dPrint_Dense_Matrix("RHS", &D);
    dFillRHS(TRANS, 2, xtr, 9, &A, &D);
    cov_dvec("RHS^T", 18, dense);
    SUPERLU_FREE(xtr);
    {
        double *y = doubleMalloc(18);
        dCopy_Dense_Matrix(9, 2, dense, 9, y, 9);
        cov_dvec("dCopy_Dense_Matrix", 18, y);
        SUPERLU_FREE(y);
    }
    Destroy_SuperMatrix_Store(&D);
    SUPERLU_FREE(dense);
    Destroy_CompCol_Matrix(&B);
    Destroy_CompCol_Matrix(&A);
    PrintSumm("DGE", 0, 10, 0);
    PrintSumm("DGE", 2, 10, 3);
}

int main(int argc, char *argv[])
{
    int m, n;
    int_t nnz;
    double *a;
    int_t *asub, *xa;
    SuperMatrix A;

    if (argc != 2) { fprintf(stderr, "usage: %s file.rua\n", argv[0]); return 2; }
    misc_check();

    cov_read_hb(argv[1], &m, &n, &nnz, &a, &asub, &xa);
    dCreate_CompCol_Matrix(&A, m, n, nnz, a, asub, xa, SLU_NC, SLU_D, SLU_GE);
    blas_check(&A);
    factor_and_check("file COLAMD", &A, COLAMD, 1.0, 0);
    factor_and_check("file NATURAL thresh 0.01", &A, NATURAL, 0.01, 0);
    equil_check("file", &A);
    Destroy_CompCol_Matrix(&A);

    cov_random_matrix(12, 2, 1, 2, 2024, &nnz, &a, &asub, &xa);
    dCreate_CompCol_Matrix(&A, 12, 12, nnz, a, asub, xa, SLU_NC, SLU_D, SLU_GE);
    factor_and_check("random 12 (printed)", &A, MMD_AT_PLUS_A, 1.0, 1);
    equil_check("random 12 scaled", &A);
    Destroy_CompCol_Matrix(&A);

    cov_random_matrix(250, 5, 1, 4, 99, &nnz, &a, &asub, &xa);
    dCreate_CompCol_Matrix(&A, 250, 250, nnz, a, asub, xa, SLU_NC, SLU_D, SLU_GE);
    blas_check(&A);
    factor_and_check("random 250 scaled MMD_ATA", &A, MMD_ATA, 1.0, 0);
    equil_check("random 250 scaled", &A);
    Destroy_CompCol_Matrix(&A);
    return 0;
}
