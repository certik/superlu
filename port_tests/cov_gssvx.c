/* Coverage driver for the expert driver dgssvx and its pieces.
 *   cov_gssvx <hb file>
 */
#include "cov_common.h"

typedef struct {
    const char *label;
    int equil, colperm, trans, refine, symm;
    double thresh;
    int nrhs;
    int lwork_mode; /* 0: system malloc, 1: big user work, 3: query (-1) */
} cfg_t;

static void copy_matrix(SuperMatrix *src, SuperMatrix *dst)
{
    NCformat *s = (NCformat *) src->Store;
    int n = (int) src->ncol;
    double *a;
    int_t *asub, *xa;
    dallocateA(n, s->nnz, &a, &asub, &xa);
    memcpy(a, s->nzval, s->nnz * sizeof(double));
    memcpy(asub, s->rowind, s->nnz * sizeof(int_t));
    memcpy(xa, s->colptr, (n + 1) * sizeof(int_t));
    dCreate_CompCol_Matrix(dst, (int) src->nrow, n, s->nnz, a, asub, xa,
                           SLU_NC, SLU_D, SLU_GE);
}

static void print_results(int n, int nrhs, int_t info, char equed, double *R,
                          double *C, double rpg, double rcond, double *ferr,
                          double *berr, double *x, int *perm_c, int *perm_r,
                          int *etree, mem_usage_t *mu, SuperLUStat_t *stat)
{
    printf("info %lld equed %c\n", (long long) info, equed);
    printf("rpg %.17e rcond %.17e\n", rpg, rcond);
    printf("mem for_lu %.9e total_needed %.9e\n", mu->for_lu, mu->total_needed);
    printf("TinyPivots %d RefineSteps %d\n", stat->TinyPivots, stat->RefineSteps);
    cov_dvec("R", n, R);
    cov_dvec("C", n, C);
    cov_dvec("ferr", nrhs, ferr);
    cov_dvec("berr", nrhs, berr);
    cov_dvec("x", n * nrhs, x);
    cov_ivec("perm_c", n, perm_c);
    cov_ivec("perm_r", n, perm_r);
    cov_ivec("etree", n, etree);
}

static void run_cfg(SuperMatrix *A0, cfg_t *cf)
{
    int n = (int) A0->ncol, nrhs = cf->nrhs;
    SuperMatrix A, L, U, B, X;
    superlu_options_t options;
    SuperLUStat_t stat;
    GlobalLU_t Glu;
    mem_usage_t mem_usage;
    double *rhsb = doubleMalloc(n * nrhs), *rhsx = doubleMalloc(n * nrhs);
    double *xtrue = doubleMalloc(n * nrhs);
    double *R = doubleMalloc(n), *C = doubleMalloc(n);
    double *ferr = doubleMalloc(nrhs), *berr = doubleMalloc(nrhs);
    int *perm_c = int32Malloc(n), *perm_r = int32Malloc(n), *etree = int32Malloc(n);
    double rpg = 0., rcond = 0.;
    char equed[1] = {'N'};
    int_t info = 0, lwork = 0;
    void *work = NULL;

    printf("--- %s\n", cf->label);
    copy_matrix(A0, &A);
    memset(&options, 0, sizeof(options));
    set_default_options(&options);
    options.Equil = cf->equil;
    options.ColPerm = cf->colperm;
    options.Trans = cf->trans;
    options.IterRefine = cf->refine;
    options.SymmetricMode = cf->symm;
    options.DiagPivotThresh = cf->thresh;
    options.PivotGrowth = YES;
    options.ConditionNumber = YES;
    options.PrintStat = NO;

    cov_rhs(cf->trans, &A, nrhs, xtrue, rhsb);
    dCreate_Dense_Matrix(&B, n, nrhs, rhsb, n, SLU_DN, SLU_D, SLU_GE);
    dCreate_Dense_Matrix(&X, n, nrhs, rhsx, n, SLU_DN, SLU_D, SLU_GE);
    memset(rhsx, 0, n * nrhs * sizeof(double));
    memset(R, 0, n * sizeof(double));
    memset(C, 0, n * sizeof(double));
    memset(ferr, 0, nrhs * sizeof(double));
    memset(berr, 0, nrhs * sizeof(double));
    memset(&mem_usage, 0, sizeof(mem_usage));

    if (cf->lwork_mode == 1) lwork = 40 * 1000 * 1000;
    else if (cf->lwork_mode == 3) lwork = -1;
    if (lwork > 0) work = SUPERLU_MALLOC(lwork);

    StatInit(&stat);
    dgssvx(&options, &A, perm_c, perm_r, etree, equed, R, C, &L, &U, work,
           lwork, &B, &X, &rpg, &rcond, ferr, berr, &Glu, &mem_usage, &stat,
           &info);
    if (cf->lwork_mode == 3) {
        printf("query: info %lld for_lu %.9e total_needed %.9e\n",
               (long long) info, mem_usage.for_lu, mem_usage.total_needed);
    } else {
        print_results(n, nrhs, info, equed[0], R, C, rpg, rcond, ferr, berr,
                      rhsx, perm_c, perm_r, etree, &mem_usage, &stat);
        if (info == 0 || info == n + 1) {
            cov_LU(&L, &U);
            dQuerySpace(&L, &U, &mem_usage);
            printf("dQuerySpace for_lu %.9e total_needed %.9e\n",
                   mem_usage.for_lu, mem_usage.total_needed);
            dinf_norm_error(nrhs, &X, xtrue);
        }
        /* (singular cases leak L/U on purpose: keep the driver simple) */
        if ((info == 0 || info == n + 1) && lwork == 0) {
            Destroy_SuperNode_Matrix(&L);
            Destroy_CompCol_Matrix(&U);
        } else if ((info == 0 || info == n + 1) && lwork > 0) {
            Destroy_SuperMatrix_Store(&L);  /* data lives in work */
            Destroy_SuperMatrix_Store(&U);
        }
    }
    fflush(stdout);
    StatFree(&stat);
    if (work) SUPERLU_FREE(work);
    Destroy_CompCol_Matrix(&A);
    Destroy_SuperMatrix_Store(&B);
    Destroy_SuperMatrix_Store(&X);
    SUPERLU_FREE(rhsb); SUPERLU_FREE(rhsx); SUPERLU_FREE(xtrue);
    SUPERLU_FREE(R); SUPERLU_FREE(C); SUPERLU_FREE(ferr); SUPERLU_FREE(berr);
    SUPERLU_FREE(perm_c); SUPERLU_FREE(perm_r); SUPERLU_FREE(etree);
}

/* DOFACT -> SamePattern -> SamePattern_SameRowPerm -> FACTORED sequence. */
static void run_sequence(SuperMatrix *A0, int lwork_mode)
{
    int n = (int) A0->ncol, nrhs = 2, step, i;
    SuperMatrix A, L, U, B, X;
    superlu_options_t options;
    SuperLUStat_t stat;
    GlobalLU_t Glu;
    mem_usage_t mem_usage;
    double *rhsb = doubleMalloc(n * nrhs), *rhsx = doubleMalloc(n * nrhs);
    double *xtrue = doubleMalloc(n * nrhs);
    double *R = doubleMalloc(n), *C = doubleMalloc(n);
    double *ferr = doubleMalloc(nrhs), *berr = doubleMalloc(nrhs);
    int *perm_c = int32Malloc(n), *perm_r = int32Malloc(n), *etree = int32Malloc(n);
    double rpg, rcond;
    char equed[1] = {'N'};
    int_t info, lwork = 0;
    void *work = NULL;
    static const int facts[4] = {DOFACT, SamePattern, SamePattern_SameRowPerm, FACTORED};
    static const char *fname[4] = {"DOFACT", "SamePattern", "SamePattern_SameRowPerm", "FACTORED"};

    printf("--- fact sequence (lwork_mode %d)\n", lwork_mode);
    if (lwork_mode) { lwork = 60 * 1000 * 1000; work = SUPERLU_MALLOC(lwork); }
    memset(&options, 0, sizeof(options));
    set_default_options(&options);
    options.PivotGrowth = YES;
    options.ConditionNumber = YES;
    options.IterRefine = SLU_DOUBLE;
    options.PrintStat = NO;
    StatInit(&stat);
    for (step = 0; step < 4; ++step) {
        copy_matrix(A0, &A);
        if (step >= 1) { /* perturb values, same pattern */
            NCformat *s = (NCformat *) A.Store;
            double *v = (double *) s->nzval;
            for (i = 0; i < s->nnz; ++i) v[i] *= 1.0 + 0.01 * ((i % 7) - 3);
        }
        options.Fact = facts[step];
        cov_rhs(NOTRANS, &A, nrhs, xtrue, rhsb);
        if (step == 0) {
            dCreate_Dense_Matrix(&B, n, nrhs, rhsb, n, SLU_DN, SLU_D, SLU_GE);
            dCreate_Dense_Matrix(&X, n, nrhs, rhsx, n, SLU_DN, SLU_D, SLU_GE);
        }
        if (step == 1 && lwork == 0) {
            Destroy_SuperNode_Matrix(&L);
            Destroy_CompCol_Matrix(&U);
        }
        rpg = rcond = 0.;
        memset(ferr, 0, nrhs * sizeof(double));
        memset(berr, 0, nrhs * sizeof(double));
        memset(&mem_usage, 0, sizeof(mem_usage));
        printf("step %s\n", fname[step]);
        dgssvx(&options, &A, perm_c, perm_r, etree, equed, R, C, &L, &U, work,
               lwork, &B, &X, &rpg, &rcond, ferr, berr, &Glu, &mem_usage,
               &stat, &info);
        print_results(n, nrhs, info, equed[0], R, C, rpg, rcond, ferr, berr,
                      rhsx, perm_c, perm_r, etree, &mem_usage, &stat);
        if (info == 0) cov_LU(&L, &U);
        fflush(stdout);
        Destroy_CompCol_Matrix(&A);
    }
    if (lwork == 0) {
        Destroy_SuperNode_Matrix(&L);
        Destroy_CompCol_Matrix(&U);
    } else {
        Destroy_SuperMatrix_Store(&L);
        Destroy_SuperMatrix_Store(&U);
    }
    StatFree(&stat);
    if (work) SUPERLU_FREE(work);
    Destroy_SuperMatrix_Store(&B);
    Destroy_SuperMatrix_Store(&X);
    SUPERLU_FREE(rhsb); SUPERLU_FREE(rhsx); SUPERLU_FREE(xtrue);
    SUPERLU_FREE(R); SUPERLU_FREE(C); SUPERLU_FREE(ferr); SUPERLU_FREE(berr);
    SUPERLU_FREE(perm_c); SUPERLU_FREE(perm_r); SUPERLU_FREE(etree);
}

static void run_all(const char *label, SuperMatrix *A)
{
    static const int colperms[4] = {NATURAL, MMD_ATA, MMD_AT_PLUS_A, COLAMD};
    static const char *cpname[4] = {"NATURAL", "MMD_ATA", "MMD_AT_PLUS_A", "COLAMD"};
    char buf[160];
    int e, c, t;
    cfg_t cf;

    printf("===== %s\n", label);
    for (e = 0; e <= 1; ++e)
        for (c = 0; c < 4; ++c) {
            snprintf(buf, sizeof(buf), "Equil=%d ColPerm=%s", e, cpname[c]);
            cf = (cfg_t){buf, e ? YES : NO, colperms[c], NOTRANS, SLU_DOUBLE, NO, 1.0, 1, 0};
            run_cfg(A, &cf);
        }
    for (t = 1; t <= 2; ++t) {
        snprintf(buf, sizeof(buf), "Trans=%s nrhs=3", t == 1 ? "TRANS" : "CONJ");
        cf = (cfg_t){buf, YES, COLAMD, t == 1 ? TRANS : CONJ, SLU_DOUBLE, NO, 1.0, 3, 0};
        run_cfg(A, &cf);
    }
    cf = (cfg_t){"NOREFINE", YES, COLAMD, NOTRANS, NOREFINE, NO, 1.0, 2, 0};
    run_cfg(A, &cf);
    cf = (cfg_t){"thresh 0.1", YES, COLAMD, NOTRANS, SLU_DOUBLE, NO, 0.1, 1, 0};
    run_cfg(A, &cf);
    cf = (cfg_t){"SymmetricMode thresh 0.001", NO, MMD_AT_PLUS_A, NOTRANS, SLU_DOUBLE, YES, 0.001, 1, 0};
    run_cfg(A, &cf);
    cf = (cfg_t){"thresh 0.0", NO, COLAMD, NOTRANS, SLU_DOUBLE, NO, 0.0, 1, 0};
    run_cfg(A, &cf);
    cf = (cfg_t){"user work", YES, COLAMD, NOTRANS, SLU_DOUBLE, NO, 1.0, 2, 1};
    run_cfg(A, &cf);
    /* NOTE: a user work array that is too small is not tested: that path
     * is broken in the C code (dLUMemInit's retry loop duser_free's memory
     * that was never allocated, corrupting Glu->stack; a work array that
     * fits the initial guess but not a later expansion crashes in
     * dsnode_dfs).  See the WP0 report. */
    cf = (cfg_t){"lwork query", YES, COLAMD, NOTRANS, SLU_DOUBLE, NO, 1.0, 1, 3};
    run_cfg(A, &cf);
    run_sequence(A, 0);
    run_sequence(A, 1);
}

int main(int argc, char *argv[])
{
    int m, n;
    int_t nnz;
    double *a;
    int_t *asub, *xa;
    SuperMatrix A;
    cfg_t cf;

    if (argc != 2) { fprintf(stderr, "usage: %s file.rua\n", argv[0]); return 2; }
    cov_read_hb(argv[1], &m, &n, &nnz, &a, &asub, &xa);
    dCreate_CompCol_Matrix(&A, m, n, nnz, a, asub, xa, SLU_NC, SLU_D, SLU_GE);
    run_all(argv[1], &A);
    Destroy_CompCol_Matrix(&A);

    /* badly row-scaled random matrix: exercises equilibration */
    cov_random_matrix(200, 5, 1, 3, 777, &nnz, &a, &asub, &xa);
    dCreate_CompCol_Matrix(&A, 200, 200, nnz, a, asub, xa, SLU_NC, SLU_D, SLU_GE);
    run_all("random 200 row-scaled", &A);
    Destroy_CompCol_Matrix(&A);

    /* no explicit diagonal: heavy pivoting */
    cov_random_matrix(150, 6, 0, 0, 4242, &nnz, &a, &asub, &xa);
    dCreate_CompCol_Matrix(&A, 150, 150, nnz, a, asub, xa, SLU_NC, SLU_D, SLU_GE);
    cf = (cfg_t){"random 150 no-diag", YES, COLAMD, NOTRANS, SLU_DOUBLE, NO, 1.0, 1, 0};
    run_cfg(&A, &cf);
    cf = (cfg_t){"random 150 no-diag thresh 0.5 MMD_ATA", NO, MMD_ATA, TRANS, SLU_DOUBLE, NO, 0.5, 2, 0};
    run_cfg(&A, &cf);
    Destroy_CompCol_Matrix(&A);

    /* structurally singular: one empty column */
    cov_random_matrix(60, 3, 1, 0, 99, &nnz, &a, &asub, &xa);
    {
        int_t k, j0 = xa[30], j1 = xa[31], shift = j1 - j0;
        for (k = j1; k < nnz; ++k) { a[k - shift] = a[k]; asub[k - shift] = asub[k]; }
        for (k = 31; k <= 60; ++k) xa[k] -= shift;
        nnz -= shift;
    }
    dCreate_CompCol_Matrix(&A, 60, 60, nnz, a, asub, xa, SLU_NC, SLU_D, SLU_GE);
    cf = (cfg_t){"singular (empty column)", NO, NATURAL, NOTRANS, NOREFINE, NO, 1.0, 1, 0};
    run_cfg(&A, &cf);
    cf = (cfg_t){"singular (empty column) COLAMD equil", YES, COLAMD, NOTRANS, NOREFINE, NO, 1.0, 1, 0};
    run_cfg(&A, &cf);
    Destroy_CompCol_Matrix(&A);

    /* nearly singular: rcond < eps -> info = n+1 */
    cov_random_matrix(40, 3, 1, 0, 5, &nnz, &a, &asub, &xa);
    {
        int_t k;
        for (k = xa[7]; k < xa[8]; ++k) a[k] *= 1e-300;
    }
    dCreate_CompCol_Matrix(&A, 40, 40, nnz, a, asub, xa, SLU_NC, SLU_D, SLU_GE);
    cf = (cfg_t){"ill-conditioned", NO, COLAMD, NOTRANS, SLU_DOUBLE, NO, 1.0, 1, 0};
    run_cfg(&A, &cf);
    Destroy_CompCol_Matrix(&A);
    return 0;
}
