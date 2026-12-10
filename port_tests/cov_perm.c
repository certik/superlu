/* Coverage driver for column orderings and elimination trees.
 *   cov_perm <hb file>
 * get_perm_c with permc_spec 0..3 (and getata / at_plus_a directly),
 * sp_preorder, sp_coletree, TreePostorder, plus a random matrix.
 */
#include "cov_common.h"

static void run(const char *label, SuperMatrix *A)
{
    int n = (int) A->ncol, spec, i;
    int *perm_c = int32Malloc(n), *etree = int32Malloc(n), *post;
    NCformat *Astore = (NCformat *) A->Store;
    SuperMatrix AC;
    superlu_options_t options;
    int_t bnz, *b_colptr, *b_rowind;

    printf("=== %s\n", label);
    for (spec = 0; spec <= 3; ++spec) {
        char name[64];
        get_perm_c(spec, A, perm_c);
        snprintf(name, sizeof(name), "perm_c[spec=%d]", spec);
        cov_ivec(name, n, perm_c);
        check_perm(name, n, perm_c);

        memset(&options, 0, sizeof(options));
        set_default_options(&options);
        options.Fact = DOFACT;
        options.ColPerm = spec;
        sp_preorder(&options, A, perm_c, etree, &AC);
        snprintf(name, sizeof(name), "etree[spec=%d]", spec);
        cov_ivec(name, n, etree);
        snprintf(name, sizeof(name), "perm_c_post[spec=%d]", spec);
        cov_ivec(name, n, perm_c);
        {
            NCPformat *s = (NCPformat *) AC.Store;
            cov_itvec("  AC.colbeg", n, s->colbeg);
            cov_itvec("  AC.colend", n, s->colend);
        }
        post = TreePostorder(n, etree);
        cov_ivec("  postorder", n, post);
        SUPERLU_FREE(post);
        Destroy_CompCol_Permuted(&AC);

        /* SymmetricMode path of sp_preorder */
        options.SymmetricMode = YES;
        get_perm_c(spec, A, perm_c);
        sp_preorder(&options, A, perm_c, etree, &AC);
        snprintf(name, sizeof(name), "etree_sym[spec=%d]", spec);
        cov_ivec(name, n, etree);
        Destroy_CompCol_Permuted(&AC);
    }

    /* identity column order etree directly */
    for (i = 0; i < n; ++i) perm_c[i] = i;
    sp_coletree(Astore->colptr, Astore->colptr + 1, Astore->rowind,
                (int) A->nrow, n, etree);
    cov_ivec("sp_coletree(natural)", n, etree);

    getata((int) A->nrow, n, Astore->nnz, Astore->colptr, Astore->rowind,
           &bnz, &b_colptr, &b_rowind);
    printf("getata: bnz %lld\n", (long long) bnz);
    cov_itvec("  ata_colptr", n + 1, b_colptr);
    cov_itvec("  ata_rowind", bnz, b_rowind);
    SUPERLU_FREE(b_colptr);
    if (bnz) SUPERLU_FREE(b_rowind);

    at_plus_a(n, Astore->nnz, Astore->colptr, Astore->rowind,
              &bnz, &b_colptr, &b_rowind);
    printf("at_plus_a: bnz %lld\n", (long long) bnz);
    cov_itvec("  apat_colptr", n + 1, b_colptr);
    cov_itvec("  apat_rowind", bnz, b_rowind);
    SUPERLU_FREE(b_colptr);
    if (bnz) SUPERLU_FREE(b_rowind);

    SUPERLU_FREE(perm_c);
    SUPERLU_FREE(etree);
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
    run(argv[1], &A);
    Destroy_CompCol_Matrix(&A);

    cov_random_matrix(300, 4, 0, 0, 12345, &nnz, &a, &asub, &xa);
    dCreate_CompCol_Matrix(&A, 300, 300, nnz, a, asub, xa, SLU_NC, SLU_D, SLU_GE);
    run("random 300 (no diagonal)", &A);
    Destroy_CompCol_Matrix(&A);
    return 0;
}
