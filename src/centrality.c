#include "eigen.h"
#include "util.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

int db_eigenvector_centrality(const db_graph *g, double *centrality, double *lambda_out)
{
    double *A;
    double *lambda;
    double *V;
    int n, e, i;
    int rc;
    if (g == NULL || centrality == NULL || g->n < 1) {
        return DB_ERR_ARG;
    }
    n = g->n;
    A = db_calloc((size_t)n * (size_t)n, sizeof(double));
    lambda = db_malloc((size_t)n, sizeof(double));
    V = db_malloc((size_t)n * (size_t)n, sizeof(double));
    if (A == NULL || lambda == NULL || V == NULL) {
        free(A);
        free(lambda);
        free(V);
        return DB_ERR_NOMEM;
    }
    for (e = 0; e < g->m; e++) {
        int u = g->src[e];
        int v = g->dst[e];
        A[(size_t)u * (size_t)n + (size_t)v] += g->w[e];
        A[(size_t)v * (size_t)n + (size_t)u] += g->w[e];
    }
    rc = db_sym_eigh(A, n, lambda, V);
    if (rc != DB_OK) {
        free(A);
        free(lambda);
        free(V);
        return rc;
    }
    for (i = 0; i < n; i++) {
        centrality[i] = V[(size_t)i * (size_t)n + (size_t)(n - 1)];
    }
    if (lambda_out != NULL) {
        *lambda_out = lambda[n - 1];
    }
    free(A);
    free(lambda);
    free(V);
    return DB_OK;
}

int db_betweenness(const db_graph *g, double *centrality)
{
    int *degree;
    int **adj;
    int n, i, s, e;
    int rc;
    if (g == NULL || centrality == NULL) {
        return DB_ERR_ARG;
    }
    n = g->n;
    degree = db_calloc((size_t)n, sizeof(int));
    adj = db_calloc((size_t)n, sizeof(int *));
    if (degree == NULL || adj == NULL) {
        free(degree);
        free(adj);
        return DB_ERR_NOMEM;
    }
    for (e = 0; e < g->m; e++) {
        if (g->w[e] > 0.0) {
            degree[g->src[e]] += 1;
            degree[g->dst[e]] += 1;
        }
    }
    for (i = 0; i < n; i++) {
        adj[i] = db_malloc((size_t)(degree[i] > 0 ? degree[i] : 1), sizeof(int));
        if (adj[i] == NULL) {
            int k;
            for (k = 0; k < i; k++) {
                free(adj[k]);
            }
            free(adj);
            free(degree);
            return DB_ERR_NOMEM;
        }
        degree[i] = 0;
    }
    for (e = 0; e < g->m; e++) {
        int u, v;
        if (!(g->w[e] > 0.0)) {
            continue;
        }
        u = g->src[e];
        v = g->dst[e];
        adj[u][degree[u]++] = v;
        adj[v][degree[v]++] = u;
    }
    memset(centrality, 0, (size_t)n * sizeof(double));

    for (s = 0; s < n; s++) {
        int *stack = db_malloc((size_t)n, sizeof(int));
        int *queue = db_malloc((size_t)n, sizeof(int));
        int *sigma = db_calloc((size_t)n, sizeof(int));
        int *dist = db_malloc((size_t)n, sizeof(int));
        double *delta = db_calloc((size_t)n, sizeof(double));
        int **pred = db_calloc((size_t)n, sizeof(int *));
        int *pred_n = db_calloc((size_t)n, sizeof(int));
        int *pred_cap = db_calloc((size_t)n, sizeof(int));
        int qh = 0, qt = 0, top = 0;
        int v;
        if (stack == NULL || queue == NULL || sigma == NULL || dist == NULL || delta == NULL ||
            pred == NULL || pred_n == NULL || pred_cap == NULL) {
            rc = DB_ERR_NOMEM;
            goto done_s;
        }
        for (v = 0; v < n; v++) {
            dist[v] = -1;
        }
        sigma[s] = 1;
        dist[s] = 0;
        queue[qt++] = s;
        while (qh < qt) {
            int u = queue[qh++];
            int a;
            stack[top++] = u;
            for (a = 0; a < degree[u]; a++) {
                int w = adj[u][a];
                if (dist[w] < 0) {
                    dist[w] = dist[u] + 1;
                    queue[qt++] = w;
                }
                if (dist[w] == dist[u] + 1) {
                    if (pred_n[w] == pred_cap[w]) {
                        int cap = pred_cap[w] == 0 ? 2 : pred_cap[w] * 2;
                        int *np = db_malloc((size_t)cap, sizeof(int));
                        if (np == NULL) {
                            rc = DB_ERR_NOMEM;
                            goto done_s;
                        }
                        if (pred_n[w] > 0) {
                            memcpy(np, pred[w], (size_t)pred_n[w] * sizeof(int));
                        }
                        free(pred[w]);
                        pred[w] = np;
                        pred_cap[w] = cap;
                    }
                    pred[w][pred_n[w]++] = u;
                    sigma[w] += sigma[u];
                }
            }
        }
        while (top > 0) {
            int w = stack[--top];
            int p;
            for (p = 0; p < pred_n[w]; p++) {
                int u = pred[w][p];
                if (sigma[w] != 0) {
                    delta[u] += ((double)sigma[u] / (double)sigma[w]) * (1.0 + delta[w]);
                }
            }
            if (w != s) {
                centrality[w] += delta[w] * 0.5;
            }
        }
        rc = DB_OK;
    done_s:
        if (pred != NULL) {
            for (v = 0; v < n; v++) {
                free(pred[v]);
            }
        }
        free(pred);
        free(pred_n);
        free(pred_cap);
        free(stack);
        free(queue);
        free(sigma);
        free(dist);
        free(delta);
        if (rc != DB_OK) {
            for (i = 0; i < n; i++) {
                free(adj[i]);
            }
            free(adj);
            free(degree);
            return rc;
        }
    }
    for (i = 0; i < n; i++) {
        free(adj[i]);
    }
    free(adj);
    free(degree);
    return DB_OK;
}
