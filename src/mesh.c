#include "util.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

static void sort_ascending(double *a, int n)
{
    int i;
    for (i = 1; i < n; i++) {
        double key = a[i];
        int j = i - 1;
        while (j >= 0 && a[j] > key) {
            a[j + 1] = a[j];
            j -= 1;
        }
        a[j + 1] = key;
    }
}

static int check_n(int n, const double *lambda)
{
    if (lambda == NULL || n < 1 || n > DB_N_MAX) {
        return DB_ERR_ARG;
    }
    return DB_OK;
}

int db_mesh_complete_lambda(int n, double *lambda)
{
    int i;
    int rc = check_n(n, lambda);
    if (rc != DB_OK) {
        return rc;
    }
    lambda[0] = 0.0;
    for (i = 1; i < n; i++) {
        lambda[i] = (double)n;
    }
    return DB_OK;
}

int db_mesh_one_link_lambda(int n, double u, double *lambda)
{
    int i;
    int rc = check_n(n, lambda);
    if (rc != DB_OK || n < 2 || !isfinite(u)) {
        return DB_ERR_ARG;
    }
    lambda[0] = 0.0;
    lambda[1] = (double)n - 2.0 * u;
    for (i = 2; i < n; i++) {
        lambda[i] = (double)n;
    }
    sort_ascending(lambda, n);
    return DB_OK;
}

int db_mesh_two_links_lambda(int n, double u1, double u2, double *lambda)
{
    int i;
    double disc;
    double s;
    int rc = check_n(n, lambda);
    if (rc != DB_OK || n < 3 || !isfinite(u1) || !isfinite(u2)) {
        return DB_ERR_ARG;
    }
    disc = u1 * u1 + u2 * u2 - u1 * u2;
    if (disc < 0.0) {
        return DB_ERR_ARG;
    }
    s = sqrt(disc);
    lambda[0] = 0.0;
    lambda[1] = (double)n - u1 - u2 - s;
    lambda[2] = (double)n - u1 - u2 + s;
    for (i = 3; i < n; i++) {
        lambda[i] = (double)n;
    }
    sort_ascending(lambda, n);
    return DB_OK;
}

int db_mesh_balanced_node_lambda(int n, double u, double *lambda)
{
    int i;
    int rc = check_n(n, lambda);
    if (rc != DB_OK || n < 2 || !isfinite(u)) {
        return DB_ERR_ARG;
    }
    lambda[0] = 0.0;
    lambda[1] = (double)n * (1.0 - u);
    for (i = 2; i < n; i++) {
        lambda[i] = (double)n - u;
    }
    sort_ascending(lambda, n);
    return DB_OK;
}

int db_mesh_balanced_node_fiedler(int n, double *v)
{
    int i;
    double scale;
    if (v == NULL || n < 2 || n > DB_N_MAX) {
        return DB_ERR_ARG;
    }
    /* Sum to zero and unit norm. The special node is index 0 and is the
     * large component of opposite sign, equation (3.39). */
    scale = sqrt((double)n * (double)(n - 1));
    v[0] = -sqrt((double)(n - 1) / (double)n);
    for (i = 1; i < n; i++) {
        v[i] = 1.0 / scale;
    }
    return DB_OK;
}

int db_mesh_pendant_balanced_lambda(int n, double u, double *lambda)
{
    int i;
    double disc;
    double root;
    int rc = check_n(n, lambda);
    if (rc != DB_OK || n < 4 || !isfinite(u)) {
        return DB_ERR_ARG;
    }
    disc = (double)n * (double)n + (double)n * (2.0 * u - 4.0) + 9.0 * u * u - 12.0 * u + 4.0;
    if (disc < -1e-9) {
        return DB_ERR_ARG;
    }
    if (disc < 0.0) {
        disc = 0.0;
    }
    root = sqrt(disc);
    lambda[0] = 0.0;
    lambda[1] = ((double)n + 2.0 - 3.0 * u - root) / 2.0;
    lambda[2] = ((double)n + 2.0 - 3.0 * u + root) / 2.0;
    lambda[3] = (double)n - u;
    for (i = 4; i < n; i++) {
        lambda[i] = (double)n - 1.0;
    }
    sort_ascending(lambda, n);
    return DB_OK;
}

double db_mesh_pendant_balanced_limit(double u)
{
    return 2.0 - 2.0 * u;
}

int db_graph_complete(db_graph *g, int n, double weight)
{
    int i, j, rc;
    if (g == NULL || !isfinite(weight)) {
        return DB_ERR_ARG;
    }
    rc = db_graph_init(g, n);
    if (rc != DB_OK) {
        return rc;
    }
    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            rc = db_graph_set_edge(g, i, j, weight);
            if (rc != DB_OK) {
                db_graph_free(g);
                return rc;
            }
        }
    }
    return DB_OK;
}

int db_graph_mesh_one_link(db_graph *g, int n, double u)
{
    int rc = db_graph_complete(g, n, 1.0);
    if (rc != DB_OK) {
        return rc;
    }
    rc = db_graph_set_edge(g, 0, 1, 1.0 - u);
    if (rc != DB_OK) {
        db_graph_free(g);
    }
    return rc;
}

int db_graph_mesh_two_links(db_graph *g, int n, double u1, double u2)
{
    int rc;
    if (n < 3) {
        return DB_ERR_ARG;
    }
    rc = db_graph_complete(g, n, 1.0);
    if (rc != DB_OK) {
        return rc;
    }
    rc = db_graph_set_edge(g, 0, 1, 1.0 - u1);
    if (rc != DB_OK) {
        db_graph_free(g);
        return rc;
    }
    rc = db_graph_set_edge(g, 0, 2, 1.0 - u2);
    if (rc != DB_OK) {
        db_graph_free(g);
    }
    return rc;
}

int db_graph_mesh_balanced_node(db_graph *g, int n, double u)
{
    int j, rc;
    rc = db_graph_complete(g, n, 1.0);
    if (rc != DB_OK) {
        return rc;
    }
    for (j = 1; j < n; j++) {
        rc = db_graph_set_edge(g, 0, j, 1.0 - u);
        if (rc != DB_OK) {
            db_graph_free(g);
            return rc;
        }
    }
    return DB_OK;
}

int db_graph_mesh_pendant(db_graph *g, int n, double w)
{
    int i, j, rc;
    if (g == NULL || n < 4 || !isfinite(w)) {
        return DB_ERR_ARG;
    }
    rc = db_graph_init(g, n);
    if (rc != DB_OK) {
        return rc;
    }
    for (i = 0; i < n - 1; i++) {
        for (j = i + 1; j < n - 1; j++) {
            rc = db_graph_set_edge(g, i, j, 1.0);
            if (rc != DB_OK) {
                db_graph_free(g);
                return rc;
            }
        }
    }
    rc = db_graph_set_edge(g, n - 1, 0, w);
    if (rc != DB_OK) {
        db_graph_free(g);
        return rc;
    }
    rc = db_graph_set_edge(g, n - 1, 1, w);
    if (rc != DB_OK) {
        db_graph_free(g);
    }
    return rc;
}
