/* Common helpers for the port coverage drivers (port_tests/cov_*.c).
 *
 * Everything printed here must be bit-for-bit reproducible between the C
 * reference build and the Fortran build: values are printed with %.17e
 * (round-trip precision) and arrays as count/sum/weighted-sum plus a 64-bit
 * FNV-1a hash of their raw bytes, so that any difference in any bit shows up.
 */
#ifndef PORT_COV_COMMON_H
#define PORT_COV_COMMON_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include "slu_ddefs.h"

/* library functions that are not declared in the public headers */
extern void getata(const int, const int, const int_t, const int_t *,
                   const int_t *, int_t *, int_t **, int_t **);
extern void at_plus_a(const int, const int_t, const int_t *, const int_t *,
                      int_t *, int_t **, int_t **);
extern double dlangs(char *, SuperMatrix *);
extern void dGetDiagU(SuperMatrix *, double *);
extern float sqselect(int, float *, int);
extern void print_options(const superlu_options_t *);
extern void print_ilu_options(const superlu_options_t *);

static uint64_t cov_fnv(const void *p, size_t nbytes)
{
    const unsigned char *b = (const unsigned char *) p;
    uint64_t h = 1469598103934665603ULL;
    size_t i;
    for (i = 0; i < nbytes; ++i) {
        h ^= b[i];
        h *= 1099511628211ULL;
    }
    return h;
}

static void cov_dvec(const char *name, int n, const double *x)
{
    double s = 0., a = 0., w = 0.;
    int i;
    if (n <= 0 || !x) { printf("%s: n=%d (empty)\n", name, n); return; }
    for (i = 0; i < n; ++i) { s += x[i]; a += fabs(x[i]); w += (i + 1) * x[i]; }
    printf("%s: n=%d sum=%.17e asum=%.17e wsum=%.17e hash=%016llx\n", name, n,
           s, a, w, (unsigned long long) cov_fnv(x, n * sizeof(double)));
    printf("%s: first=%.17e last=%.17e\n", name, x[0], x[n - 1]);
}

static void cov_ivec(const char *name, int n, const int *x)
{
    long long s = 0, w = 0;
    int i;
    if (n <= 0 || !x) { printf("%s: n=%d (empty)\n", name, n); return; }
    for (i = 0; i < n; ++i) { s += x[i]; w += (long long)(i + 1) * x[i]; }
    printf("%s: n=%d sum=%lld wsum=%lld hash=%016llx\n", name, n, s, w,
           (unsigned long long) cov_fnv(x, n * sizeof(int)));
}

static void cov_itvec(const char *name, int_t n, const int_t *x)
{
    long long s = 0, w = 0;
    int_t i;
    if (n <= 0 || !x) { printf("%s: n=%lld (empty)\n", name, (long long) n); return; }
    for (i = 0; i < n; ++i) { s += x[i]; w += (long long)(i + 1) * x[i]; }
    printf("%s: n=%lld sum=%lld wsum=%lld hash=%016llx\n", name, (long long) n,
           s, w, (unsigned long long) cov_fnv(x, n * sizeof(int_t)));
}

/* Deterministic pseudo random numbers (LCG), independent of libc rand(). */
static uint64_t cov_seed = 1;
static void cov_srand(uint64_t s) { cov_seed = s; }
static double cov_rand(void) /* in [0, 1) */
{
    cov_seed = cov_seed * 6364136223846793005ULL + 1442695040888963407ULL;
    return (double) (cov_seed >> 11) * (1.0 / 9007199254740992.0);
}

/* Random sparse n x n matrix in CSC (SuperLU malloc'ed arrays).
 *  diag:  1 = put a dominant-ish diagonal, 0 = no explicit diagonal
 *  scale: if > 0, scale row i by 10^(scale * (i%5 - 2)) (bad row scaling)
 */
static void cov_random_matrix(int n, int per_col, int diag, int scale,
                              uint64_t seed, int_t *nnz_out, double **a,
                              int_t **asub, int_t **xa)
{
    int j, k, nz, cnt;
    int *mark = int32Malloc(n);
    int *rows = int32Malloc(per_col + 1);
    int_t nnzmax = (int_t) n * (per_col + 1);
    cov_srand(seed);
    dallocateA(n, nnzmax, a, asub, xa);
    for (j = 0; j < n; ++j) mark[j] = -1;
    nz = 0;
    for (j = 0; j < n; ++j) {
        (*xa)[j] = nz;
        cnt = 0;
        if (diag) { rows[cnt++] = j; mark[j] = j; }
        for (k = 0; k < per_col; ++k) {
            int r = (int) (cov_rand() * n);
            if (mark[r] != j) { mark[r] = j; rows[cnt++] = r; }
        }
        /* insertion sort of row indices */
        for (k = 1; k < cnt; ++k) {
            int t = rows[k], m = k - 1;
            while (m >= 0 && rows[m] > t) { rows[m + 1] = rows[m]; --m; }
            rows[m + 1] = t;
        }
        for (k = 0; k < cnt; ++k) {
            double v = 2.0 * cov_rand() - 1.0;
            int r = rows[k];
            if (r == j && diag) v = (v < 0 ? -1.0 : 1.0) * (per_col + 1.0 + cov_rand());
            if (scale > 0) v *= pow(10.0, (double) (scale * (r % 5 - 2)));
            (*asub)[nz] = r;
            (*a)[nz] = v;
            ++nz;
        }
    }
    (*xa)[n] = nz;
    *nnz_out = nz;
    SUPERLU_FREE(mark);
    SUPERLU_FREE(rows);
}

/* Read a Harwell-Boeing file with dreadhb. */
static void cov_read_hb(const char *path, int *m, int *n, int_t *nnz,
                        double **a, int_t **asub, int_t **xa)
{
    FILE *fp = fopen(path, "r");
    if (!fp) { fprintf(stderr, "cannot open %s\n", path); exit(2); }
    dreadhb(fp, m, n, nnz, a, asub, xa); /* closes fp */
}

static void cov_matrix(const char *name, SuperMatrix *A)
{
    NCformat *Astore = (NCformat *) A->Store;
    printf("%s: %d x %d nnz %lld\n", name, (int) A->nrow, (int) A->ncol,
           (long long) Astore->nnz);
    cov_dvec("  nzval", (int) Astore->nnz, (double *) Astore->nzval);
    cov_itvec("  rowind", Astore->nnz, Astore->rowind);
    cov_itvec("  colptr", A->ncol + 1, Astore->colptr);
}

/* Print the L (SC format) and U (NC format) factors. */
static void cov_LU(SuperMatrix *L, SuperMatrix *U)
{
    SCformat *Lstore = (SCformat *) L->Store;
    NCformat *Ustore = (NCformat *) U->Store;
    int n = (int) L->ncol;
    printf("L: nnz %lld nsuper %lld\n", (long long) Lstore->nnz,
           (long long) Lstore->nsuper);
    cov_dvec("  L.nzval", (int) Lstore->nzval_colptr[n], (double *) Lstore->nzval);
    cov_itvec("  L.nzval_colptr", n + 1, Lstore->nzval_colptr);
    cov_itvec("  L.rowind", Lstore->rowind_colptr[n], Lstore->rowind);
    cov_itvec("  L.rowind_colptr", n + 1, Lstore->rowind_colptr);
    cov_ivec("  L.col_to_sup", n, Lstore->col_to_sup);
    cov_ivec("  L.sup_to_col", (int) Lstore->nsuper + 2, Lstore->sup_to_col);
    printf("U: nnz %lld\n", (long long) Ustore->nnz);
    cov_dvec("  U.nzval", (int) Ustore->colptr[n], (double *) Ustore->nzval);
    cov_itvec("  U.rowind", Ustore->colptr[n], Ustore->rowind);
    cov_itvec("  U.colptr", n + 1, Ustore->colptr);
}

/* x_true[i] = 1 + i/n (per column shifted), B = op(A) * x_true */
static void cov_rhs(int trans, SuperMatrix *A, int nrhs, double *xtrue, double *b)
{
    int n = (int) A->ncol, i, j;
    char tr[2] = "N";
    if (trans == TRANS) tr[0] = 'T';
    if (trans == CONJ) tr[0] = 'C';
    for (j = 0; j < nrhs; ++j)
        for (i = 0; i < n; ++i)
            xtrue[i + j * n] = 1.0 + (double) i / n + 0.5 * j;
    for (j = 0; j < nrhs; ++j) {
        for (i = 0; i < n; ++i) b[i + j * n] = 0.0;
        sp_dgemv(tr, 1.0, A, &xtrue[j * n], 1, 0.0, &b[j * n], 1);
    }
}

#endif
