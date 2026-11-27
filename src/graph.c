#include "util.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

int db_graph_init(db_graph *g, int n)
{
    if (g == NULL || n < 1 || n > DB_N_MAX) {
        return DB_ERR_ARG;
    }
    db_graph_free(g);
    g->n = n;
    return DB_OK;
}

void db_graph_free(db_graph *g)
{
    if (g == NULL) {
        return;
    }
    free(g->src);
    free(g->dst);
    free(g->w);
    free(g->Q);
    memset(g, 0, sizeof(*g));
}

static int grow_edges(db_graph *g)
{
    int cap = g->m_cap == 0 ? 8 : g->m_cap * 2;
    int *src;
    int *dst;
    double *w;
    if (cap < g->m_cap) {
        return DB_ERR_DIM;
    }
    src = db_malloc((size_t)cap, sizeof(int));
    dst = db_malloc((size_t)cap, sizeof(int));
    w = db_malloc((size_t)cap, sizeof(double));
    if (src == NULL || dst == NULL || w == NULL) {
        free(src);
        free(dst);
        free(w);
        return DB_ERR_NOMEM;
    }
    if (g->m > 0) {
        memcpy(src, g->src, (size_t)g->m * sizeof(int));
        memcpy(dst, g->dst, (size_t)g->m * sizeof(int));
        memcpy(w, g->w, (size_t)g->m * sizeof(double));
    }
    free(g->src);
    free(g->dst);
    free(g->w);
    g->src = src;
    g->dst = dst;
    g->w = w;
    g->m_cap = cap;
    return DB_OK;
}

static void invalidate(db_graph *g)
{
    g->q_ready = 0;
}

int db_graph_find_edge(const db_graph *g, int i, int j)
{
    int e;
    if (g == NULL) {
        return -1;
    }
    for (e = 0; e < g->m; e++) {
        if ((g->src[e] == i && g->dst[e] == j) || (g->src[e] == j && g->dst[e] == i)) {
            return e;
        }
    }
    return -1;
}

int db_graph_add_edge(db_graph *g, int i, int j, double w)
{
    int e;
    int rc;
    if (g == NULL || i < 0 || j < 0 || i >= g->n || j >= g->n || i == j || !isfinite(w)) {
        return DB_ERR_ARG;
    }
    e = db_graph_find_edge(g, i, j);
    if (e >= 0) {
        g->w[e] += w;
        invalidate(g);
        return DB_OK;
    }
    if (g->m == g->m_cap) {
        rc = grow_edges(g);
        if (rc != DB_OK) {
            return rc;
        }
    }
    g->src[g->m] = i;
    g->dst[g->m] = j;
    g->w[g->m] = w;
    g->m += 1;
    invalidate(g);
    return DB_OK;
}

int db_graph_set_edge(db_graph *g, int i, int j, double w)
{
    int e;
    int rc;
    if (g == NULL || i < 0 || j < 0 || i >= g->n || j >= g->n || i == j || !isfinite(w)) {
        return DB_ERR_ARG;
    }
    e = db_graph_find_edge(g, i, j);
    if (e >= 0) {
        g->w[e] = w;
        invalidate(g);
        return DB_OK;
    }
    if (g->m == g->m_cap) {
        rc = grow_edges(g);
        if (rc != DB_OK) {
            return rc;
        }
    }
    g->src[g->m] = i;
    g->dst[g->m] = j;
    g->w[g->m] = w;
    g->m += 1;
    invalidate(g);
    return DB_OK;
}

int db_graph_scale_incident(db_graph *g, int node, double factor)
{
    int e;
    if (g == NULL || node < 0 || node >= g->n || !isfinite(factor)) {
        return DB_ERR_ARG;
    }
    for (e = 0; e < g->m; e++) {
        if (g->src[e] == node || g->dst[e] == node) {
            g->w[e] *= factor;
        }
    }
    invalidate(g);
    return DB_OK;
}

int db_graph_clone(const db_graph *src, db_graph *dst)
{
    int rc;
    int e;
    if (src == NULL || dst == NULL) {
        return DB_ERR_ARG;
    }
    rc = db_graph_init(dst, src->n);
    if (rc != DB_OK) {
        return rc;
    }
    for (e = 0; e < src->m; e++) {
        rc = db_graph_set_edge(dst, src->src[e], src->dst[e], src->w[e]);
        if (rc != DB_OK) {
            db_graph_free(dst);
            return rc;
        }
    }
    return DB_OK;
}

int db_graph_laplacian(db_graph *g)
{
    int e;
    size_t nn;
    if (g == NULL || g->n < 1) {
        return DB_ERR_ARG;
    }
    nn = (size_t)g->n * (size_t)g->n;
    free(g->Q);
    g->Q = db_calloc(nn, sizeof(double));
    g->q_ready = 0;
    if (g->Q == NULL) {
        return DB_ERR_NOMEM;
    }
    for (e = 0; e < g->m; e++) {
        int i = g->src[e];
        int j = g->dst[e];
        double w = g->w[e];
        g->Q[(size_t)i * (size_t)g->n + (size_t)i] += w;
        g->Q[(size_t)j * (size_t)g->n + (size_t)j] += w;
        g->Q[(size_t)i * (size_t)g->n + (size_t)j] -= w;
        g->Q[(size_t)j * (size_t)g->n + (size_t)i] -= w;
    }
    g->q_ready = 1;
    return DB_OK;
}

int db_graph_normalized_laplacian(const db_graph *g, double *Qn)
{
    double *strength;
    int i;
    int e;
    int n;
    if (g == NULL || Qn == NULL || g->n < 1) {
        return DB_ERR_ARG;
    }
    n = g->n;
    strength = db_calloc((size_t)n, sizeof(double));
    if (strength == NULL) {
        return DB_ERR_NOMEM;
    }
    memset(Qn, 0, (size_t)n * (size_t)n * sizeof(double));
    for (e = 0; e < g->m; e++) {
        strength[g->src[e]] += g->w[e];
        strength[g->dst[e]] += g->w[e];
    }
    for (i = 0; i < n; i++) {
        if (strength[i] > 0.0) {
            Qn[(size_t)i * (size_t)n + (size_t)i] = 1.0;
            strength[i] = 1.0 / sqrt(strength[i]);
        }
    }
    for (e = 0; e < g->m; e++) {
        int a = g->src[e];
        int b = g->dst[e];
        double off = -g->w[e] * strength[a] * strength[b];
        Qn[(size_t)a * (size_t)n + (size_t)b] += off;
        Qn[(size_t)b * (size_t)n + (size_t)a] += off;
    }
    free(strength);
    return DB_OK;
}

double db_link_weight(double measured_rate, double capacity)
{
    double w;
    if (!(capacity > 0.0) || !isfinite(capacity)) {
        return 0.0;
    }
    if (!isfinite(measured_rate) || measured_rate < 0.0) {
        measured_rate = 0.0;
    }
    w = 1.0 - measured_rate / capacity;
    if (w < 0.0) {
        return 0.0;
    }
    if (w > 1.0) {
        return 1.0;
    }
    return w;
}

static double db_clamp01(double x)
{
    if (x < 0.0) {
        return 0.0;
    }
    if (x > 1.0) {
        return 1.0;
    }
    return x;
}

static double db_saturated_ratio(double measured, double limit)
{
    double r;
    if (!(limit > 0.0) || !isfinite(limit)) {
        return 1.0;
    }
    if (!isfinite(measured) || measured < 0.0) {
        measured = 0.0;
    }
    r = measured / limit;
    if (r < 0.0) {
        return 0.0;
    }
    return r;
}

static double db_direction_factor(double rate, double rate_max, double rtt, double t_max, double psi)
{
    double factor;
    if (!isfinite(psi)) {
        return 0.0;
    }
    factor = 1.0 - psi * db_saturated_ratio(rate, rate_max) -
             (1.0 - psi) * db_saturated_ratio(rtt, t_max);
    return db_clamp01(factor);
}

double db_link_weight_324(double rate_ij, double rate_max_ij, double rtt_ij, double psi_ij,
                          double rate_ji, double rate_max_ji, double rtt_ji, double psi_ji,
                          double t_max)
{
    double left = db_direction_factor(rate_ij, rate_max_ij, rtt_ij, t_max, psi_ij);
    double right = db_direction_factor(rate_ji, rate_max_ji, rtt_ji, t_max, psi_ji);
    return db_clamp01(left * right);
}

double db_flow_link_weight(double flows, double max_flows)
{
    if (!isfinite(flows) || flows <= 0.0 || !isfinite(max_flows) || !(max_flows > 0.0)) {
        return DB_NOMINAL_FLOW_WEIGHT;
    }
    return db_clamp01(flows / max_flows);
}

int db_graph_set_flow_weights(db_graph *g, const double *flows)
{
    int e;
    double max_flows = 0.0;
    if (g == NULL || flows == NULL) {
        return DB_ERR_ARG;
    }
    for (e = 0; e < g->m; e++) {
        if (!isfinite(flows[e]) || flows[e] < 0.0) {
            return DB_ERR_ARG;
        }
        if (flows[e] > max_flows) {
            max_flows = flows[e];
        }
    }
    for (e = 0; e < g->m; e++) {
        g->w[e] = db_flow_link_weight(flows[e], max_flows);
    }
    invalidate(g);
    return DB_OK;
}

static const db_testbed_node DB_TESTBED[DB_TESTBED_N] = {
    {1, "Chicago", "10.10.0.1"},
    {2, "Sunnyvale", "10.10.0.2"},
    {3, "Los Angeles", "10.10.0.3"},
    {4, "Salt Lake City", "10.10.0.4"},
    {5, "Denver", "10.10.0.5"},
    {6, "El Paso", "10.10.0.6"},
    {8, "Cleveland", "10.10.0.8"},
    {9, "Washington, DC", "10.10.0.9"},
    {10, "Atlanta", "10.10.0.10"},
    {11, "Kansas City", "10.10.0.11"},
    {12, "Seattle", "10.10.0.12"},
    {13, "Houston", "10.10.0.13"},
    {14, "Nashville", "10.10.0.14"},
};

const db_testbed_node *db_testbed_nodes(void)
{
    return DB_TESTBED;
}

int db_testbed_index(int switch_id)
{
    int i;
    for (i = 0; i < DB_TESTBED_N; i++) {
        if (DB_TESTBED[i].switch_id == switch_id) {
            return i;
        }
    }
    return -1;
}

int db_graph_testbed(db_graph *g)
{
    /* Undirected edges implied by the Appendix B port tables. */
    static const int ends[][2] = {
        {1, 8},  {1, 11}, {1, 12}, {1, 14},
        {2, 3},  {2, 4},  {2, 12},
        {3, 4},  {3, 6},
        {4, 5},  {4, 12},
        {5, 6},  {5, 11},
        {6, 13},
        {8, 9},
        {9, 10},
        {10, 13}, {10, 14},
        {11, 13},
        {13, 14},
    };
    int rc;
    int e;
    int nedges = (int)(sizeof(ends) / sizeof(ends[0]));
    if (g == NULL) {
        return DB_ERR_ARG;
    }
    rc = db_graph_init(g, DB_TESTBED_N);
    if (rc != DB_OK) {
        return rc;
    }
    for (e = 0; e < nedges; e++) {
        int a = db_testbed_index(ends[e][0]);
        int b = db_testbed_index(ends[e][1]);
        rc = db_graph_set_edge(g, a, b, 1.0);
        if (rc != DB_OK) {
            db_graph_free(g);
            return rc;
        }
    }
    return DB_OK;
}

double db_eigen_drift_slope(double degree)
{
    return -degree;
}

int db_degree(const db_graph *g, int *degree)
{
    int e;
    if (g == NULL || degree == NULL) {
        return DB_ERR_ARG;
    }
    memset(degree, 0, (size_t)g->n * sizeof(int));
    for (e = 0; e < g->m; e++) {
        if (g->w[e] > 0.0) {
            degree[g->src[e]] += 1;
            degree[g->dst[e]] += 1;
        }
    }
    return DB_OK;
}

int db_strength(const db_graph *g, double *strength)
{
    int e;
    if (g == NULL || strength == NULL) {
        return DB_ERR_ARG;
    }
    memset(strength, 0, (size_t)g->n * sizeof(double));
    for (e = 0; e < g->m; e++) {
        strength[g->src[e]] += g->w[e];
        strength[g->dst[e]] += g->w[e];
    }
    return DB_OK;
}

int db_degree_centrality(const db_graph *g, double *centrality)
{
    int *degree;
    int i;
    int rc;
    double denom;
    if (g == NULL || centrality == NULL) {
        return DB_ERR_ARG;
    }
    degree = db_malloc((size_t)g->n, sizeof(int));
    if (degree == NULL) {
        return DB_ERR_NOMEM;
    }
    rc = db_degree(g, degree);
    if (rc != DB_OK) {
        free(degree);
        return rc;
    }
    denom = g->n > 1 ? (double)(g->n - 1) : 1.0;
    for (i = 0; i < g->n; i++) {
        centrality[i] = (double)degree[i] / denom;
    }
    free(degree);
    return DB_OK;
}

int db_connected_components(const db_graph *g, int *comp, int *count)
{
    int *stack;
    int *seen;
    int i;
    int e;
    int ncomp = 0;
    if (g == NULL || comp == NULL) {
        return DB_ERR_ARG;
    }
    seen = db_calloc((size_t)g->n, sizeof(int));
    stack = db_malloc((size_t)g->n, sizeof(int));
    if (seen == NULL || stack == NULL) {
        free(seen);
        free(stack);
        return DB_ERR_NOMEM;
    }
    for (i = 0; i < g->n; i++) {
        comp[i] = -1;
    }
    for (i = 0; i < g->n; i++) {
        int top;
        if (seen[i]) {
            continue;
        }
        top = 0;
        stack[top++] = i;
        seen[i] = 1;
        comp[i] = ncomp;
        while (top > 0) {
            int u = stack[--top];
            for (e = 0; e < g->m; e++) {
                int v = -1;
                if (!(g->w[e] > 0.0)) {
                    continue;
                }
                if (g->src[e] == u) {
                    v = g->dst[e];
                } else if (g->dst[e] == u) {
                    v = g->src[e];
                }
                if (v >= 0 && !seen[v]) {
                    seen[v] = 1;
                    comp[v] = ncomp;
                    stack[top++] = v;
                }
            }
        }
        ncomp += 1;
    }
    if (count != NULL) {
        *count = ncomp;
    }
    free(seen);
    free(stack);
    return DB_OK;
}

int db_ratio_cut(const db_graph *g, const int *label, double *out)
{
    int e;
    int i;
    int n0 = 0;
    int n1 = 0;
    double cut = 0.0;
    if (g == NULL || label == NULL || out == NULL) {
        return DB_ERR_ARG;
    }
    for (i = 0; i < g->n; i++) {
        if (label[i] == 0) {
            n0 += 1;
        } else if (label[i] == 1) {
            n1 += 1;
        } else {
            return DB_ERR_ARG;
        }
    }
    if (n0 == 0 || n1 == 0) {
        return DB_ERR_ARG;
    }
    for (e = 0; e < g->m; e++) {
        if (label[g->src[e]] != label[g->dst[e]]) {
            cut += g->w[e];
        }
    }
    *out = cut / (double)n0 + cut / (double)n1;
    return DB_OK;
}
