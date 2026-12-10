/* Coverage driver for ILU (dgsisx / dgsitrf) and MC64 (dldperm).
 *   cov_ilu <hb file>
 */
#include "cov_common.h"

typedef struct {
    const char *label;
    int droprule, milu, norm, rowperm, equil, colperm;
    double droptol, fillfactor, filltol, thresh;
} icfg_t;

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

static void run_ilu(SuperMatrix *A0, icfg_t *cf)
{
    int n = (int) A0->ncol, nrhs = 1;
    SuperMatrix A, L, U, B, X;
    superlu_options_t options;
    SuperLUStat_t stat;
    GlobalLU_t Glu;
    mem_usage_t mu;
    double *b = doubleMalloc(n), *x = doubleMalloc(n), *xt = doubleMalloc(n);
    double *R = doubleMalloc(n), *C = doubleMalloc(n);
    int *perm_c = int32Malloc(n), *perm_r = int32Malloc(n), *etree = int32Malloc(n);
    double rpg = 0., rcond = 0.;
    char equed[1] = {'N'};
    int_t info = 0;

    printf("--- %s\n", cf->label);
    copy_matrix(A0, &A);
    memset(&options, 0, sizeof(options));
    ilu_set_default_options(&options);
    options.ILU_DropRule = cf->droprule;
    options.ILU_MILU = cf->milu;
    options.ILU_Norm = cf->norm;
    options.RowPerm = cf->rowperm;
    options.Equil = cf->equil;
    options.ColPerm = cf->colperm;
    options.ILU_DropTol = cf->droptol;
    options.ILU_FillFactor = cf->fillfactor;
    options.ILU_FillTol = cf->filltol;
    options.DiagPivotThresh = cf->thresh;
    options.PivotGrowth = YES;
    options.ConditionNumber = YES;
    options.PrintStat = NO;
    cov_rhs(NOTRANS, &A, nrhs, xt, b);
    memset(x, 0, n * sizeof(double));
    memset(R, 0, n * sizeof(double));
    memset(C, 0, n * sizeof(double));
    memset(&mu, 0, sizeof(mu));
    dCreate_Dense_Matrix(&B, n, nrhs, b, n, SLU_DN, SLU_D, SLU_GE);
    dCreate_Dense_Matrix(&X, n, nrhs, x, n, SLU_DN, SLU_D, SLU_GE);
    StatInit(&stat);
    dgsisx(&options, &A, perm_c, perm_r, etree, equed, R, C, &L, &U, NULL, 0,
           &B, &X, &rpg, &rcond, &Glu, &mu, &stat, &info);
    printf("info %lld equed %c rpg %.17e rcond %.17e TinyPivots %d\n",
           (long long) info, equed[0], rpg, rcond, stat.TinyPivots);
    printf("mem for_lu %.9e total_needed %.9e\n", mu.for_lu, mu.total_needed);
    cov_dvec("R", n, R);
    cov_dvec("C", n, C);
    cov_ivec("perm_c", n, perm_c);
    cov_ivec("perm_r", n, perm_r);
    cov_ivec("etree", n, etree);
    cov_dvec("x", n, x);
    if (info >= 0 && info <= n + 1) {
        cov_LU(&L, &U);
        ilu_dQuerySpace(&L, &U, &mu);
        printf("ilu_dQuerySpace for_lu %.9e total_needed %.9e\n", mu.for_lu,
               mu.total_needed);
        Destroy_SuperNode_Matrix(&L);
        Destroy_CompCol_Matrix(&U);
    }
    fflush(stdout);
    StatFree(&stat);
    Destroy_CompCol_Matrix(&A);
    Destroy_SuperMatrix_Store(&B);
    Destroy_SuperMatrix_Store(&X);
    SUPERLU_FREE(b); SUPERLU_FREE(x); SUPERLU_FREE(xt);
    SUPERLU_FREE(R); SUPERLU_FREE(C);
    SUPERLU_FREE(perm_c); SUPERLU_FREE(perm_r); SUPERLU_FREE(etree);
}

static void run_ldperm(const char *label, SuperMatrix *A)
{
    NCformat *s = (NCformat *) A->Store;
    int n = (int) A->ncol, job, info;
    int_t nnz = s->nnz, i;
    int *perm = int32Malloc(n);
    double *u = doubleMalloc(n), *v = doubleMalloc(n);
    int_t *colptr = intMalloc(n + 1), *rowind = intMalloc(nnz);
    double *a = doubleMalloc(nnz);

    printf("=== dldperm %s\n", label);
    for (job = 1; job <= 5; ++job) {
        char name[32];
        /* dldperm may modify its inputs: pass fresh copies */
        for (i = 0; i <= n; ++i) colptr[i] = s->colptr[i];
        for (i = 0; i < nnz; ++i) { rowind[i] = s->rowind[i]; a[i] = ((double *) s->nzval)[i]; }
        for (i = 0; i < n; ++i) perm[i] = -7; /* job 1 leaves perm unset */
        memset(u, 0, n * sizeof(double));
        memset(v, 0, n * sizeof(double));
        info = dldperm(job, n, nnz, colptr, rowind, a, perm, u, v);
        printf("job %d info %d\n", job, info);
        snprintf(name, sizeof(name), "perm[job=%d]", job);
        cov_ivec(name, n, perm);
        if (job == 5) {
            cov_dvec("u", n, u);
            cov_dvec("v", n, v);
        }
    }
    SUPERLU_FREE(perm); SUPERLU_FREE(u); SUPERLU_FREE(v);
    SUPERLU_FREE(colptr); SUPERLU_FREE(rowind); SUPERLU_FREE(a);
}

static void run_all(const char *label, SuperMatrix *A)
{
    static const struct { int rule; const char *name; } rules[] = {
        {DROP_BASIC, "BASIC"},
        {DROP_BASIC | DROP_AREA, "BASIC|AREA"},
        {DROP_BASIC | DROP_PROWS, "BASIC|PROWS"},
        {DROP_BASIC | DROP_COLUMN, "BASIC|COLUMN"},
        {DROP_BASIC | DROP_AREA | DROP_DYNAMIC, "BASIC|AREA|DYNAMIC"},
        {DROP_BASIC | DROP_PROWS | DROP_INTERP, "BASIC|PROWS|INTERP"},
        {DROP_BASIC | DROP_COLUMN | DROP_INTERP, "BASIC|COLUMN|INTERP"},
        {DROP_BASIC | DROP_AREA | DROP_INTERP, "BASIC|AREA|INTERP"},
        {DROP_SECONDARY | DROP_DYNAMIC, "SECONDARY|DYNAMIC"},
        {NODROP, "NODROP"},
    };
    static const char *milus[4] = {"SILU", "SMILU_1", "SMILU_2", "SMILU_3"};
    static const char *normn[3] = {"ONE", "TWO", "INF"};
    char buf[200];
    icfg_t cf;
    int i;

    printf("===== %s\n", label);
    cf = (icfg_t){"defaults", DROP_BASIC | DROP_AREA, SILU, INF_NORM,
                  LargeDiag_MC64, YES, COLAMD, 1e-4, 10.0, 1e-2, 0.1};
    run_ilu(A, &cf);
    for (i = 0; i < (int) (sizeof(rules) / sizeof(rules[0])); ++i) {
        snprintf(buf, sizeof(buf), "DropRule=%s", rules[i].name);
        cf = (icfg_t){buf, rules[i].rule, SILU, INF_NORM, LargeDiag_MC64, YES,
                      COLAMD, 1e-3, 3.0, 1e-2, 0.1};
        run_ilu(A, &cf);
    }
    for (i = 0; i < 4; ++i) {
        snprintf(buf, sizeof(buf), "MILU=%s", milus[i]);
        cf = (icfg_t){buf, DROP_BASIC | DROP_AREA, i, INF_NORM, LargeDiag_MC64,
                      YES, COLAMD, 1e-2, 5.0, 1e-2, 0.1};
        run_ilu(A, &cf);
    }
    for (i = 0; i < 3; ++i) {
        snprintf(buf, sizeof(buf), "Norm=%s droptol 1e-2", normn[i]);
        cf = (icfg_t){buf, DROP_BASIC | DROP_PROWS, SILU, i, NOROWPERM, NO,
                      MMD_AT_PLUS_A, 1e-2, 2.0, 1e-3, 1.0};
        run_ilu(A, &cf);
    }
    cf = (icfg_t){"NOROWPERM Equil=NO NATURAL", DROP_BASIC, SILU, INF_NORM,
                  NOROWPERM, NO, NATURAL, 1e-4, 10.0, 1e-2, 0.1};
    run_ilu(A, &cf);
    cf = (icfg_t){"droptol 0 (complete LU)", DROP_BASIC, SILU, INF_NORM,
                  LargeDiag_MC64, YES, COLAMD, 0.0, 100.0, 1e-2, 0.1};
    run_ilu(A, &cf);
    cf = (icfg_t){"droptol 0.1 fill 1.5 MMD_ATA", DROP_BASIC | DROP_AREA |
                  DROP_DYNAMIC, SMILU_2, ONE_NORM, LargeDiag_MC64, YES,
                  MMD_ATA, 0.1, 1.5, 1e-1, 0.5};
    run_ilu(A, &cf);
    run_ldperm(label, A);
}

int main(int argc, char *argv[])
{
    int m, n;
    int_t nnz;
    double *a;
    int_t *asub, *xa;
    SuperMatrix A;

    if (argc != 2) { fprintf(stderr, "usage: %s file.rua\n", argv[0]); return 2; }
    cov_read_hb(argv[1], &m, &n, &nnz, &a, &asub, &xa);
    dCreate_CompCol_Matrix(&A, m, n, nnz, a, asub, xa, SLU_NC, SLU_D, SLU_GE);
    run_all(argv[1], &A);
    Destroy_CompCol_Matrix(&A);

    cov_random_matrix(300, 5, 1, 2, 31337, &nnz, &a, &asub, &xa);
    dCreate_CompCol_Matrix(&A, 300, 300, nnz, a, asub, xa, SLU_NC, SLU_D, SLU_GE);
    run_all("random 300 row-scaled", &A);
    Destroy_CompCol_Matrix(&A);

    /* zero-free diagonal not present: MC64 must permute rows */
    cov_random_matrix(200, 6, 0, 0, 2718, &nnz, &a, &asub, &xa);
    dCreate_CompCol_Matrix(&A, 200, 200, nnz, a, asub, xa, SLU_NC, SLU_D, SLU_GE);
    run_all("random 200 no-diag", &A);
    Destroy_CompCol_Matrix(&A);
    return 0;
}
