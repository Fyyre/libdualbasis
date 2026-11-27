#include "eigen.h"
#include "util.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

void db_spectrum_free(db_spectrum *s)
{
    if (s == NULL) {
        return;
    }
    free(s->lambda);
    free(s->V);
    memset(s, 0, sizeof(*s));
}

int db_spectrum_compute(db_spectrum *s, const double *Q, int n)
{
    int rc;
    double *lambda;
    double *V;
    if (s == NULL || Q == NULL || n < 1 || n > DB_N_MAX) {
        return DB_ERR_ARG;
    }
    lambda = db_malloc((size_t)n, sizeof(double));
    V = db_malloc((size_t)n * (size_t)n, sizeof(double));
    if (lambda == NULL || V == NULL) {
        free(lambda);
        free(V);
        return DB_ERR_NOMEM;
    }
    rc = db_sym_eigh(Q, n, lambda, V);
    if (rc != DB_OK) {
        free(lambda);
        free(V);
        return rc;
    }
    free(s->lambda);
    free(s->V);
    s->n = n;
    s->lambda = lambda;
    s->V = V;
    return DB_OK;
}

int db_spectrum_from_graph(db_spectrum *s, db_graph *g)
{
    int rc;
    if (s == NULL || g == NULL) {
        return DB_ERR_ARG;
    }
    rc = db_graph_laplacian(g);
    if (rc != DB_OK) {
        return rc;
    }
    return db_spectrum_compute(s, g->Q, g->n);
}

double db_eigen_atol(const double *lambda, int n)
{
    double m = 0.0;
    int i;
    if (lambda == NULL || n < 1) {
        return 1e-8;
    }
    for (i = 0; i < n; i++) {
        double a = fabs(lambda[i]);
        if (a > m) {
            m = a;
        }
    }
    return 1e-8 * (1.0 + m);
}

int db_rayleigh(const double *Q, int n, const double *y, double *out)
{
    double *Qy;
    double num;
    double den;
    int i, j;
    if (Q == NULL || y == NULL || out == NULL || n < 1) {
        return DB_ERR_ARG;
    }
    Qy = db_calloc((size_t)n, sizeof(double));
    if (Qy == NULL) {
        return DB_ERR_NOMEM;
    }
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            Qy[i] += Q[(size_t)i * (size_t)n + (size_t)j] * y[j];
        }
    }
    num = db_dot(y, Qy, n);
    den = db_dot(y, y, n);
    free(Qy);
    if (!(den > 0.0)) {
        return DB_ERR_ARG;
    }
    *out = num / den;
    return DB_OK;
}

int db_algebraic_connectivity(const db_spectrum *s, double *out)
{
    if (s == NULL || out == NULL || s->lambda == NULL || s->n < 2) {
        return DB_ERR_ARG;
    }
    *out = s->lambda[1];
    return DB_OK;
}

int db_zero_eigenvalue_count(const db_spectrum *s)
{
    int i;
    int c = 0;
    double tol;
    if (s == NULL || s->lambda == NULL) {
        return 0;
    }
    tol = db_eigen_atol(s->lambda, s->n);
    for (i = 0; i < s->n; i++) {
        if (fabs(s->lambda[i]) <= tol) {
            c += 1;
        }
    }
    return c;
}

int db_fiedler_vector(const db_spectrum *s, double *out)
{
    int i;
    if (s == NULL || out == NULL || s->V == NULL || s->n < 2) {
        return DB_ERR_ARG;
    }
    for (i = 0; i < s->n; i++) {
        out[i] = s->V[(size_t)i * (size_t)s->n + 1];
    }
    return DB_OK;
}

int db_fiedler_partition(const db_spectrum *s, double threshold, int *label)
{
    int i;
    double tol;
    if (s == NULL || label == NULL || s->n < 2 || s->lambda == NULL || s->V == NULL) {
        return DB_ERR_ARG;
    }
    tol = db_eigen_atol(s->lambda, s->n);
    if (fabs(s->lambda[1]) <= tol) {
        return DB_ERR_SINGULAR;
    }
    for (i = 0; i < s->n; i++) {
        double v = s->V[(size_t)i * (size_t)s->n + 1];
        label[i] = (v >= threshold) ? 1 : 0;
    }
    return DB_OK;
}

int db_eigencentrality(const db_spectrum *s, int k_lo, int k_hi, double *norm_out)
{
    int i, k;
    if (s == NULL || norm_out == NULL || s->V == NULL || k_lo < 0 || k_hi >= s->n || k_lo > k_hi) {
        return DB_ERR_ARG;
    }
    for (i = 0; i < s->n; i++) {
        double acc = 0.0;
        for (k = k_lo; k <= k_hi; k++) {
            double v = s->V[(size_t)i * (size_t)s->n + (size_t)k];
            acc += v * v;
        }
        norm_out[i] = sqrt(acc);
    }
    return DB_OK;
}

int db_angle_coupling(double angle_deg, double tol_deg, int *relation)
{
    if (relation == NULL || !isfinite(angle_deg) || !isfinite(tol_deg) || tol_deg < 0.0) {
        return DB_ERR_ARG;
    }
    if (fabs(angle_deg - 90.0) <= tol_deg) {
        *relation = DB_ANGLE_ISOLATED;
    } else if (angle_deg < 90.0) {
        *relation = DB_ANGLE_DIRECT;
    } else {
        *relation = DB_ANGLE_ONE_HOP;
    }
    return DB_OK;
}

int db_nodal_angles(const db_spectrum *s, int k_lo, int k_hi, double *angle_deg)
{
    double *norm;
    int i, j, k;
    int n;
    int rc;
    int dim;
    if (s == NULL || angle_deg == NULL || s->V == NULL || k_lo < 0 || k_hi >= s->n || k_lo > k_hi) {
        return DB_ERR_ARG;
    }
    n = s->n;
    dim = k_hi - k_lo + 1;
    norm = db_malloc((size_t)n, sizeof(double));
    if (norm == NULL) {
        return DB_ERR_NOMEM;
    }
    rc = db_eigencentrality(s, k_lo, k_hi, norm);
    if (rc != DB_OK) {
        free(norm);
        return rc;
    }
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            double dot = 0.0;
            double cosv;
            if (i == j) {
                angle_deg[(size_t)i * (size_t)n + (size_t)j] = 0.0;
                continue;
            }
            if (norm[i] < 1e-15 || norm[j] < 1e-15) {
                angle_deg[(size_t)i * (size_t)n + (size_t)j] = 90.0;
                continue;
            }
            for (k = 0; k < dim; k++) {
                double a = s->V[(size_t)i * (size_t)n + (size_t)(k_lo + k)];
                double b = s->V[(size_t)j * (size_t)n + (size_t)(k_lo + k)];
                dot += a * b;
            }
            cosv = dot / (norm[i] * norm[j]);
            if (cosv > 1.0) {
                cosv = 1.0;
            } else if (cosv < -1.0) {
                cosv = -1.0;
            }
            angle_deg[(size_t)i * (size_t)n + (size_t)j] = acos(cosv) * (180.0 / DB_PI);
        }
    }
    free(norm);
    return DB_OK;
}
