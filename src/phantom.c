#include "util.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

int db_phantom_eval(db_graph *g, int hub, double phantom_weight, db_phantom *out)
{
    db_graph aug;
    db_spectrum spec;
    db_spectrum base;
    int e;
    int i;
    int k;
    int rc;
    int dominant;
    double mag;
    double pmag;
    memset(&aug, 0, sizeof(aug));
    memset(&spec, 0, sizeof(spec));
    memset(&base, 0, sizeof(base));
    if (g == NULL || out == NULL || g->n < 1 || g->n + 1 > DB_N_MAX) {
        return DB_ERR_ARG;
    }
    if (!(phantom_weight > 0.0) || !isfinite(phantom_weight)) {
        return DB_ERR_ARG;
    }
    memset(out, 0, sizeof(*out));
    if (hub < 0) {
        rc = db_spectrum_from_graph(&base, g);
        if (rc != DB_OK) {
            return rc;
        }
        rc = db_most_central_node(&base, 1, &hub);
        db_spectrum_free(&base);
        if (rc != DB_OK) {
            return rc;
        }
    }
    if (hub < 0 || hub >= g->n) {
        return DB_ERR_ARG;
    }
    rc = db_graph_init(&aug, g->n + 1);
    if (rc != DB_OK) {
        return rc;
    }
    for (e = 0; e < g->m; e++) {
        rc = db_graph_set_edge(&aug, g->src[e], g->dst[e], g->w[e]);
        if (rc != DB_OK) {
            db_graph_free(&aug);
            return rc;
        }
    }
    rc = db_graph_set_edge(&aug, hub, g->n, phantom_weight);
    if (rc != DB_OK) {
        db_graph_free(&aug);
        return rc;
    }
    rc = db_spectrum_from_graph(&spec, &aug);
    if (rc != DB_OK) {
        db_graph_free(&aug);
        return rc;
    }
    if (spec.n < 2) {
        db_spectrum_free(&spec);
        db_graph_free(&aug);
        return DB_ERR_DIM;
    }
    dominant = 0;
    mag = fabs(spec.V[1]);
    for (i = 1; i < spec.n; i++) {
        double a = fabs(spec.V[(size_t)i * (size_t)spec.n + 1]);
        if (a > mag) {
            mag = a;
            dominant = i;
        }
    }
    pmag = -1.0;
    out->phantom_peak = 0;
    for (k = 0; k < spec.n; k++) {
        double a = fabs(spec.V[(size_t)g->n * (size_t)spec.n + (size_t)k]);
        if (a > pmag) {
            pmag = a;
            out->phantom_peak = k;
        }
    }
    out->hub = hub;
    out->phantom = g->n;
    out->dominant_node = dominant;
    out->dominant_magnitude = mag;
    out->fiedler_index = 1;
    out->lambda2 = spec.lambda[1];
    out->phantom_fiedler = spec.V[(size_t)g->n * (size_t)spec.n + 1];
    if (dominant == g->n) {
        out->congested = 0;
        out->congested_node = -1;
    } else {
        out->congested = 1;
        out->congested_node = dominant;
    }
    db_spectrum_free(&spec);
    db_graph_free(&aug);
    return DB_OK;
}
