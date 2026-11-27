#include "util.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

void db_control_nodes_free(db_control_set *c)
{
    if (c == NULL) {
        return;
    }
    free(c->nodes);
    free(c->score);
    free(c->norm);
    memset(c, 0, sizeof(*c));
}

int db_most_central_node(const db_spectrum *s, int n_leading, int *node)
{
    double *norm;
    int i;
    int best;
    int rc;
    int lo;
    if (s == NULL || node == NULL || s->n < 1 || s->V == NULL) {
        return DB_ERR_ARG;
    }
    if (n_leading <= 0) {
        n_leading = 1;
    }
    if (n_leading > s->n) {
        n_leading = s->n;
    }
    norm = db_malloc((size_t)s->n, sizeof(double));
    if (norm == NULL) {
        return DB_ERR_NOMEM;
    }
    lo = s->n - n_leading;
    rc = db_eigencentrality(s, lo, s->n - 1, norm);
    if (rc != DB_OK) {
        free(norm);
        return rc;
    }
    best = 0;
    for (i = 1; i < s->n; i++) {
        if (norm[i] > norm[best] + 1e-15) {
            best = i;
        }
    }
    *node = best;
    free(norm);
    return DB_OK;
}

static void rank_nodes(const double *norm, int n, int *order)
{
    int i, a;
    for (i = 0; i < n; i++) {
        order[i] = i;
    }
    for (a = 1; a < n; a++) {
        int key = order[a];
        int b = a - 1;
        while (b >= 0) {
            int o = order[b];
            int worse = (norm[o] < norm[key] - 1e-15) ||
                        (fabs(norm[o] - norm[key]) <= 1e-15 && o > key);
            if (!worse) {
                break;
            }
            order[b + 1] = order[b];
            b -= 1;
        }
        order[b + 1] = key;
    }
}

int db_control_nodes(const db_spectrum *s, double ortho_tol_deg, int max_vectors,
                     db_control_set *out)
{
    double tol;
    double *norm = NULL;
    double *angle = NULL;
    int *order = NULL;
    int *best_nodes = NULL;
    int n, c, i, j;
    int n_pos = 0;
    int best_c = 0;
    int seen = 0;
    double best_dev = 0.0;
    if (s == NULL || out == NULL || s->lambda == NULL || s->V == NULL || s->n < 1) {
        return DB_ERR_ARG;
    }
    if (!isfinite(ortho_tol_deg) || ortho_tol_deg < 0.0) {
        return DB_ERR_ARG;
    }
    db_control_nodes_free(out);
    n = s->n;
    tol = db_eigen_atol(s->lambda, n);
    for (i = 0; i < n; i++) {
        if (fabs(s->lambda[i]) > tol) {
            n_pos += 1;
        }
    }
    if (max_vectors <= 0 || max_vectors > n_pos) {
        max_vectors = n_pos;
    }
    norm = db_malloc((size_t)n, sizeof(double));
    order = db_malloc((size_t)n, sizeof(int));
    angle = db_malloc((size_t)n * (size_t)n, sizeof(double));
    best_nodes = db_malloc((size_t)(n > 0 ? n : 1), sizeof(int));
    if (norm == NULL || order == NULL || angle == NULL || best_nodes == NULL) {
        free(norm);
        free(order);
        free(angle);
        free(best_nodes);
        return DB_ERR_NOMEM;
    }

    if (max_vectors < 1) {
        best_nodes[0] = 0;
        best_c = 1;
        best_dev = 0.0;
    }

    for (c = 1; c <= max_vectors; c++) {
        int lo = n - c;
        double dev = 0.0;
        int rc = db_eigencentrality(s, lo, n - 1, norm);
        if (rc != DB_OK) {
            free(norm);
            free(order);
            free(angle);
            free(best_nodes);
            return rc;
        }
        rank_nodes(norm, n, order);
        if (c >= 2) {
            rc = db_nodal_angles(s, lo, n - 1, angle);
            if (rc != DB_OK) {
                free(norm);
                free(order);
                free(angle);
                free(best_nodes);
                return rc;
            }
            for (i = 0; i < c; i++) {
                for (j = i + 1; j < c; j++) {
                    int a = order[i];
                    int b = order[j];
                    double d = fabs(angle[(size_t)a * (size_t)n + (size_t)b] - 90.0);
                    if (d > dev) {
                        dev = d;
                    }
                }
            }
        }
        if (c == 1 || dev <= ortho_tol_deg) {
            for (i = 0; i < c; i++) {
                best_nodes[i] = order[i];
            }
            best_c = c;
            best_dev = dev;
            if (c >= 2) {
                seen = 1;
            }
        } else if (seen) {
            break;
        }
    }

    /* Scores use the winning subspace. */
    if (best_c >= 1 && n_pos >= best_c) {
        int lo = n - best_c;
        int rc = db_eigencentrality(s, lo, n - 1, norm);
        if (rc != DB_OK) {
            free(norm);
            free(order);
            free(angle);
            free(best_nodes);
            return rc;
        }
        if (best_c >= 2) {
            rc = db_nodal_angles(s, lo, n - 1, angle);
            if (rc != DB_OK) {
                free(norm);
                free(order);
                free(angle);
                free(best_nodes);
                return rc;
            }
        }
    }

    out->nodes = db_malloc((size_t)best_c, sizeof(int));
    out->score = db_malloc((size_t)best_c, sizeof(double));
    out->norm = db_malloc((size_t)best_c, sizeof(double));
    if (out->nodes == NULL || out->score == NULL || out->norm == NULL) {
        db_control_nodes_free(out);
        free(norm);
        free(order);
        free(angle);
        free(best_nodes);
        return DB_ERR_NOMEM;
    }
    out->count = best_c;
    out->n_vectors = (n_pos >= best_c && best_c > 0) ? best_c : 0;
    out->max_angle_deviation_deg = best_dev;

    for (i = 0; i < best_c; i++) {
        int node = best_nodes[i];
        double denom = 0.0;
        out->nodes[i] = node;
        out->norm[i] = (n_pos >= best_c) ? norm[node] : 0.0;
        if (best_c >= 2 && n_pos >= best_c) {
            for (j = 0; j < best_c; j++) {
                if (i == j) {
                    continue;
                }
                denom += fabs(angle[(size_t)node * (size_t)n + (size_t)best_nodes[j]] - 90.0);
            }
            if (denom < 1e-6) {
                denom = 1e-6;
            }
            out->score[i] = out->norm[i] / denom;
        } else {
            out->score[i] = out->norm[i];
        }
    }

    /* Order by control centrality, then by node index. */
    for (i = 1; i < best_c; i++) {
        int node = out->nodes[i];
        double score = out->score[i];
        double nv = out->norm[i];
        int b = i - 1;
        while (b >= 0 && (out->score[b] < score - 1e-15 ||
                          (fabs(out->score[b] - score) <= 1e-15 && out->nodes[b] > node))) {
            out->nodes[b + 1] = out->nodes[b];
            out->score[b + 1] = out->score[b];
            out->norm[b + 1] = out->norm[b];
            b -= 1;
        }
        out->nodes[b + 1] = node;
        out->score[b + 1] = score;
        out->norm[b + 1] = nv;
    }

    free(norm);
    free(order);
    free(angle);
    free(best_nodes);
    return DB_OK;
}
