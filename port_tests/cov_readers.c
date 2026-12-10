/* Coverage driver for the matrix readers.
 *   cov_readers hb|rb|triple|mm <file>
 * dreadrb/dreadtriple read stdin (dreadrb even fcloses it), so every reader
 * runs in its own process.  After reading, the matrix is printed (checksums
 * and dPrint_CompCol_Matrix) and solved with dgssv.
 */
#include "cov_common.h"

int main(int argc, char *argv[])
{
    int m = 0, n = 0, info_i;
    int_t nnz = 0, info;
    double *a, *rhs, *xtrue;
    int_t *asub, *xa;
    int *perm_r, *perm_c;
    SuperMatrix A, L, U, B;
    superlu_options_t options;
    SuperLUStat_t stat;
    FILE *fp;

    if (argc != 3) {
        fprintf(stderr, "usage: %s hb|rb|triple|mm file\n", argv[0]);
        return 2;
    }
    if (!strcmp(argv[1], "hb") || !strcmp(argv[1], "mm")) {
        fp = fopen(argv[2], "r");
        if (!fp) { fprintf(stderr, "cannot open %s\n", argv[2]); return 2; }
        if (argv[1][0] == 'h') dreadhb(fp, &m, &n, &nnz, &a, &asub, &xa);
        else dreadMM(fp, &m, &n, &nnz, &a, &asub, &xa);
        /* dreadhb and dreadMM fclose(fp) themselves */
    } else {
        if (!freopen(argv[2], "r", stdin)) {
            fprintf(stderr, "cannot open %s\n", argv[2]);
            return 2;
        }
        if (argv[1][0] == 'r') dreadrb(&m, &n, &nnz, &a, &asub, &xa);
        else dreadtriple(&m, &n, &nnz, &a, &asub, &xa);
    }
    fflush(stdout);
    printf("read: m %d n %d nnz %lld\n", m, n, (long long) nnz);
    dCreate_CompCol_Matrix(&A, m, n, nnz, a, asub, xa, SLU_NC, SLU_D, SLU_GE);
    cov_matrix("A", &A);
    if (n <= 20) dPrint_CompCol_Matrix("A", &A);
    fflush(stdout);

    xtrue = doubleMalloc(n);
    rhs = doubleMalloc(n);
    cov_rhs(NOTRANS, &A, 1, xtrue, rhs);
    dCreate_Dense_Matrix(&B, n, 1, rhs, n, SLU_DN, SLU_D, SLU_GE);
    perm_r = int32Malloc(n);
    perm_c = int32Malloc(n);
    memset(&options, 0, sizeof(options));
    set_default_options(&options);
    options.ColPerm = MMD_AT_PLUS_A;
    StatInit(&stat);
    dgssv(&options, &A, perm_c, perm_r, &L, &U, &B, &stat, &info);
    printf("dgssv info %lld\n", (long long) info);
    if (info == 0) {
        cov_dvec("x", n, rhs);
        cov_ivec("perm_c", n, perm_c);
        cov_ivec("perm_r", n, perm_r);
        cov_LU(&L, &U);
        dinf_norm_error(1, &B, xtrue);
    }
    fflush(stdout);
    info_i = (int) info;
    (void) info_i;
    StatFree(&stat);
    SUPERLU_FREE(rhs);
    SUPERLU_FREE(xtrue);
    SUPERLU_FREE(perm_r);
    SUPERLU_FREE(perm_c);
    Destroy_CompCol_Matrix(&A);
    Destroy_SuperMatrix_Store(&B);
    if (info == 0) {
        Destroy_SuperNode_Matrix(&L);
        Destroy_CompCol_Matrix(&U);
    }
    return 0;
}
