#include "util.h"

#include <stdlib.h>
#include <string.h>

void db_cover_free(db_cover *c)
{
    if (c == NULL) {
        return;
    }
    free(c->nodes);
    memset(c, 0, sizeof(*c));
}

typedef struct {
    int n;
    int m;
    int *eu;
    int *ev;
    unsigned char *in;
    int cur_size;
    unsigned char *best;
    int best_size;
    int budget;
    int hit_budget;
} db_vc;

static int matching_bound(db_vc *vc)
{
    unsigned char *used = db_calloc((size_t)vc->n, 1);
    int e, c = 0;
    if (used == NULL) {
        return 0;
    }
    for (e = 0; e < vc->m; e++) {
        int u = vc->eu[e];
        int v = vc->ev[e];
        if (vc->in[u] || vc->in[v] || used[u] || used[v]) {
            continue;
        }
        used[u] = 1;
        used[v] = 1;
        c += 1;
    }
    free(used);
    return c;
}

static void record(db_vc *vc)
{
    if (vc->cur_size < vc->best_size) {
        memcpy(vc->best, vc->in, (size_t)vc->n);
        vc->best_size = vc->cur_size;
    }
}

static void search(db_vc *vc, int edge_i)
{
    int u, v;
    if (vc->hit_budget) {
        return;
    }
    if (vc->budget-- <= 0) {
        vc->hit_budget = 1;
        return;
    }
    while (edge_i < vc->m && (vc->in[vc->eu[edge_i]] || vc->in[vc->ev[edge_i]])) {
        edge_i += 1;
    }
    if (edge_i >= vc->m) {
        record(vc);
        return;
    }
    if (vc->cur_size >= vc->best_size) {
        return;
    }
    if (vc->cur_size + matching_bound(vc) >= vc->best_size) {
        return;
    }
    u = vc->eu[edge_i];
    v = vc->ev[edge_i];
    vc->in[u] = 1;
    vc->cur_size += 1;
    search(vc, edge_i + 1);
    vc->in[u] = 0;
    vc->cur_size -= 1;
    if (vc->hit_budget) {
        return;
    }
    vc->in[v] = 1;
    vc->cur_size += 1;
    search(vc, edge_i + 1);
    vc->in[v] = 0;
    vc->cur_size -= 1;
}

int db_monitor_nodes(const db_graph *g, db_cover *out)
{
    db_vc vc;
    int e, i, m = 0;
    int rc = DB_OK;
    if (g == NULL || out == NULL) {
        return DB_ERR_ARG;
    }
    db_cover_free(out);
    memset(&vc, 0, sizeof(vc));
    for (e = 0; e < g->m; e++) {
        if (g->w[e] > 0.0) {
            m += 1;
        }
    }
    vc.n = g->n;
    vc.m = m;
    vc.eu = db_malloc((size_t)(m > 0 ? m : 1), sizeof(int));
    vc.ev = db_malloc((size_t)(m > 0 ? m : 1), sizeof(int));
    vc.in = db_calloc((size_t)g->n, 1);
    vc.best = db_calloc((size_t)g->n, 1);
    if (vc.eu == NULL || vc.ev == NULL || vc.in == NULL || vc.best == NULL) {
        rc = DB_ERR_NOMEM;
        goto done;
    }
    m = 0;
    for (e = 0; e < g->m; e++) {
        if (g->w[e] > 0.0) {
            vc.eu[m] = g->src[e];
            vc.ev[m] = g->dst[e];
            m += 1;
        }
    }
    /* 2-approximation from a maximal matching. It seeds the upper bound. */
    vc.best_size = 0;
    for (e = 0; e < vc.m; e++) {
        int u = vc.eu[e];
        int v = vc.ev[e];
        if (!vc.best[u] && !vc.best[v]) {
            vc.best[u] = 1;
            vc.best[v] = 1;
            vc.best_size += 2;
        }
    }
    vc.budget = 1000000;
    vc.hit_budget = 0;
    if (vc.m == 0) {
        vc.best_size = 0;
    } else {
        search(&vc, 0);
    }
    out->size = vc.best_size;
    out->exact = vc.hit_budget ? 0 : 1;
    out->nodes = db_malloc((size_t)(out->size > 0 ? out->size : 1), sizeof(int));
    if (out->nodes == NULL) {
        rc = DB_ERR_NOMEM;
        goto done;
    }
    m = 0;
    for (i = 0; i < g->n; i++) {
        if (vc.best[i]) {
            out->nodes[m++] = i;
        }
    }
    out->size = m;
done:
    free(vc.eu);
    free(vc.ev);
    free(vc.in);
    free(vc.best);
    if (rc != DB_OK) {
        db_cover_free(out);
    }
    return rc;
}
