#include "util.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/*
 * Cyclic Jacobi for a real symmetric matrix.
 * A is row-major and is destroyed.
 * V[node * n + k] receives orthonormal eigenvectors (row-major nodal layout).
 * lambda is unsorted on return; the diagonal of the converged A.
 */
static int jacobi(double *A, double *V, double *lambda, int n)
{
    const int max_sweeps = 100;
    double scale = 0.0;
    int i;
    int sweep = 0;
    for (i = 0; i < n * n; i++) {
        double a = fabs(A[i]);
        if (a > scale) {
            scale = a;
        }
    }
    if (scale == 0.0) {
        scale = 1.0;
    }
    memset(V, 0, (size_t)n * (size_t)n * sizeof(double));
    for (i = 0; i < n; i++) {
        V[(size_t)i * (size_t)n + (size_t)i] = 1.0;
    }

    sweep = 0;
    for (; sweep < max_sweeps; sweep++) {
        double off = 0.0;
        int p, q;
        for (p = 0; p < n; p++) {
            for (q = p + 1; q < n; q++) {
                double apq = A[(size_t)p * (size_t)n + (size_t)q];
                off += apq * apq;
            }
        }
        if (off <= 1e-24 * scale * scale) {
            break;
        }
        for (p = 0; p < n - 1; p++) {
            for (q = p + 1; q < n; q++) {
                double app = A[(size_t)p * (size_t)n + (size_t)p];
                double aqq = A[(size_t)q * (size_t)n + (size_t)q];
                double apq = A[(size_t)p * (size_t)n + (size_t)q];
                double tau, t, c, s;
                int r;
                if (fabs(apq) <= 1e-18 * scale) {
                    A[(size_t)p * (size_t)n + (size_t)q] = 0.0;
                    A[(size_t)q * (size_t)n + (size_t)p] = 0.0;
                    continue;
                }
                tau = (aqq - app) / (2.0 * apq);
                t = copysign(1.0, tau) / (fabs(tau) + sqrt(1.0 + tau * tau));
                c = 1.0 / sqrt(1.0 + t * t);
                s = t * c;
                A[(size_t)p * (size_t)n + (size_t)p] = app - t * apq;
                A[(size_t)q * (size_t)n + (size_t)q] = aqq + t * apq;
                A[(size_t)p * (size_t)n + (size_t)q] = 0.0;
                A[(size_t)q * (size_t)n + (size_t)p] = 0.0;
                for (r = 0; r < n; r++) {
                    double arp, arq;
                    if (r == p || r == q) {
                        continue;
                    }
                    arp = A[(size_t)r * (size_t)n + (size_t)p];
                    arq = A[(size_t)r * (size_t)n + (size_t)q];
                    A[(size_t)r * (size_t)n + (size_t)p] = c * arp - s * arq;
                    A[(size_t)p * (size_t)n + (size_t)r] = A[(size_t)r * (size_t)n + (size_t)p];
                    A[(size_t)r * (size_t)n + (size_t)q] = s * arp + c * arq;
                    A[(size_t)q * (size_t)n + (size_t)r] = A[(size_t)r * (size_t)n + (size_t)q];
                }
                for (r = 0; r < n; r++) {
                    double vrp = V[(size_t)r * (size_t)n + (size_t)p];
                    double vrq = V[(size_t)r * (size_t)n + (size_t)q];
                    V[(size_t)r * (size_t)n + (size_t)p] = c * vrp - s * vrq;
                    V[(size_t)r * (size_t)n + (size_t)q] = s * vrp + c * vrq;
                }
            }
        }
    }
    if (sweep == max_sweeps) {
        double off = 0.0;
        int p, q;
        for (p = 0; p < n; p++) {
            for (q = p + 1; q < n; q++) {
                double apq = A[(size_t)p * (size_t)n + (size_t)q];
                off += apq * apq;
            }
        }
        if (off > 1e-16 * scale * scale) {
            return DB_ERR_MAXITER;
        }
    }
    for (i = 0; i < n; i++) {
        lambda[i] = A[(size_t)i * (size_t)n + (size_t)i];
    }
    return DB_OK;
}

static void sort_eigenpairs(double *lambda, double *V, int n)
{
    int *idx = db_malloc((size_t)n, sizeof(int));
    double *lam = db_malloc((size_t)n, sizeof(double));
    double *Vt = db_malloc((size_t)n * (size_t)n, sizeof(double));
    int i, k, a;
    if (idx == NULL || lam == NULL || Vt == NULL) {
        free(idx);
        free(lam);
        free(Vt);
        /* In-place insertion sort fallback so a transient alloc failure
         * still leaves a correct ascending spectrum. */
        for (i = 1; i < n; i++) {
            double key = lambda[i];
            double *col = db_malloc((size_t)n, sizeof(double));
            int j;
            if (col == NULL) {
                return;
            }
            for (k = 0; k < n; k++) {
                col[k] = V[(size_t)k * (size_t)n + (size_t)i];
            }
            j = i - 1;
            while (j >= 0 && lambda[j] > key) {
                lambda[j + 1] = lambda[j];
                for (k = 0; k < n; k++) {
                    V[(size_t)k * (size_t)n + (size_t)(j + 1)] = V[(size_t)k * (size_t)n + (size_t)j];
                }
                j -= 1;
            }
            lambda[j + 1] = key;
            for (k = 0; k < n; k++) {
                V[(size_t)k * (size_t)n + (size_t)(j + 1)] = col[k];
            }
            free(col);
        }
        return;
    }
    for (i = 0; i < n; i++) {
        idx[i] = i;
        lam[i] = lambda[i];
    }
    for (a = 1; a < n; a++) {
        int key = idx[a];
        double kval = lam[key];
        int b = a - 1;
        while (b >= 0 && lam[idx[b]] > kval) {
            idx[b + 1] = idx[b];
            b -= 1;
        }
        idx[b + 1] = key;
    }
    for (k = 0; k < n; k++) {
        lambda[k] = lam[idx[k]];
        for (i = 0; i < n; i++) {
            Vt[(size_t)i * (size_t)n + (size_t)k] = V[(size_t)i * (size_t)n + (size_t)idx[k]];
        }
    }
    memcpy(V, Vt, (size_t)n * (size_t)n * sizeof(double));
    free(idx);
    free(lam);
    free(Vt);
}

static void orient_signs(double *V, int n)
{
    int k, i;
    for (k = 0; k < n; k++) {
        int pivot = 0;
        double mag = 0.0;
        for (i = 0; i < n; i++) {
            double a = fabs(V[(size_t)i * (size_t)n + (size_t)k]);
            if (a > mag) {
                mag = a;
                pivot = i;
            }
        }
        if (V[(size_t)pivot * (size_t)n + (size_t)k] < 0.0) {
            for (i = 0; i < n; i++) {
                V[(size_t)i * (size_t)n + (size_t)k] = -V[(size_t)i * (size_t)n + (size_t)k];
            }
        }
    }
}

int db_sym_eigh(const double *Q, int n, double *lambda, double *V)
{
    double *A;
    int i, j;
    int rc;
    double scale = 0.0;
    if (Q == NULL || lambda == NULL || V == NULL || n < 1 || n > DB_N_MAX) {
        return DB_ERR_ARG;
    }
    A = db_malloc((size_t)n * (size_t)n, sizeof(double));
    if (A == NULL) {
        return DB_ERR_NOMEM;
    }
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            double a = Q[(size_t)i * (size_t)n + (size_t)j];
            if (!isfinite(a)) {
                free(A);
                return DB_ERR_ARG;
            }
            if (fabs(a) > scale) {
                scale = fabs(a);
            }
        }
    }
    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            double a = Q[(size_t)i * (size_t)n + (size_t)j];
            double b = Q[(size_t)j * (size_t)n + (size_t)i];
            if (fabs(a - b) > 1e-8 * (1.0 + scale)) {
                free(A);
                return DB_ERR_ARG;
            }
        }
    }
    for (i = 0; i < n; i++) {
        A[(size_t)i * (size_t)n + (size_t)i] = Q[(size_t)i * (size_t)n + (size_t)i];
        for (j = i + 1; j < n; j++) {
            double s = 0.5 * (Q[(size_t)i * (size_t)n + (size_t)j] + Q[(size_t)j * (size_t)n + (size_t)i]);
            A[(size_t)i * (size_t)n + (size_t)j] = s;
            A[(size_t)j * (size_t)n + (size_t)i] = s;
        }
    }
    rc = jacobi(A, V, lambda, n);
    free(A);
    if (rc != DB_OK) {
        return rc;
    }
    sort_eigenpairs(lambda, V, n);
    orient_signs(V, n);
    return DB_OK;
}
