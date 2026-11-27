#include "util.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

int db_load_balance_path(const db_graph *g, const double *load, const double *capacity,
                         double demand, int src, int dst, int *path, int path_cap,
                         int *path_len)
{
    double *dist;
    int *hops;
    int *parent;
    unsigned char *used;
    int n, e, guard;
    if (g == NULL || load == NULL || capacity == NULL || path == NULL || path_len == NULL) {
        return DB_ERR_ARG;
    }
    if (!isfinite(demand) || demand < 0.0 || src < 0 || dst < 0 || src >= g->n || dst >= g->n) {
        return DB_ERR_ARG;
    }
    if (src == dst) {
        if (path_cap < 1) {
            return DB_ERR_DIM;
        }
        path[0] = src;
        *path_len = 1;
        return DB_OK;
    }
    n = g->n;
    dist = db_malloc((size_t)n, sizeof(double));
    hops = db_malloc((size_t)n, sizeof(int));
    parent = db_malloc((size_t)n, sizeof(int));
    used = db_calloc((size_t)n, 1);
    if (dist == NULL || hops == NULL || parent == NULL || used == NULL) {
        free(dist);
        free(hops);
        free(parent);
        free(used);
        return DB_ERR_NOMEM;
    }
    for (e = 0; e < n; e++) {
        dist[e] = INFINITY;
        hops[e] = 0x3fffffff;
        parent[e] = -1;
    }
    dist[src] = 0.0;
    hops[src] = 0;

    for (guard = 0; guard < n; guard++) {
        int u = -1;
        int v;
        for (v = 0; v < n; v++) {
            if (used[v] || !isfinite(dist[v])) {
                continue;
            }
            if (u < 0 || dist[v] < dist[u] - 1e-15 ||
                (fabs(dist[v] - dist[u]) <= 1e-15 && hops[v] < hops[u])) {
                u = v;
            }
        }
        if (u < 0) {
            break;
        }
        used[u] = 1;
        if (u == dst) {
            break;
        }
        for (e = 0; e < g->m; e++) {
            double util, alt;
            int nh;
            if (g->src[e] == u) {
                v = g->dst[e];
            } else if (g->dst[e] == u) {
                v = g->src[e];
            } else {
                continue;
            }
            if (!(capacity[e] > 0.0) || !isfinite(capacity[e]) || !isfinite(load[e])) {
                continue;
            }
            util = (load[e] + demand) / capacity[e];
            alt = dist[u] > util ? dist[u] : util;
            nh = hops[u] + 1;
            if (alt < dist[v] - 1e-15 || (fabs(alt - dist[v]) <= 1e-15 && nh < hops[v])) {
                dist[v] = alt;
                hops[v] = nh;
                parent[v] = u;
            }
        }
    }

    if (!isfinite(dist[dst])) {
        free(dist);
        free(hops);
        free(parent);
        free(used);
        return DB_ERR_PATH;
    }

    {
        int *rev = db_malloc((size_t)(n + 1), sizeof(int));
        int len = 0;
        int u = dst;
        if (rev == NULL) {
            free(dist);
            free(hops);
            free(parent);
            free(used);
            return DB_ERR_NOMEM;
        }
        while (u >= 0 && len <= n) {
            rev[len++] = u;
            if (u == src) {
                break;
            }
            u = parent[u];
        }
        if (len == 0 || rev[len - 1] != src) {
            free(rev);
            free(dist);
            free(hops);
            free(parent);
            free(used);
            return DB_ERR_PATH;
        }
        if (path_cap < len) {
            free(rev);
            free(dist);
            free(hops);
            free(parent);
            free(used);
            return DB_ERR_DIM;
        }
        for (e = 0; e < len; e++) {
            path[e] = rev[len - 1 - e];
        }
        *path_len = len;
        free(rev);
    }
    free(dist);
    free(hops);
    free(parent);
    free(used);
    return DB_OK;
}
