/*
 * Closed-loop sketch on a small access/core graph.
 * Build with: make examples/closed_loop && ./examples/closed_loop
 *
 * Core nodes 0..5 are a mesh. Access nodes 6..8 attach to the core.
 * Link weight is remaining capacity, w = 1 - rate/capacity.
 */
#include "dualbasis.h"

#include <stdio.h>
#include <string.h>

static void die(int rc, const char *what)
{
    fprintf(stderr, "%s: %s\n", what, db_strerror(rc));
}

int main(void)
{
    db_graph g;
    db_spectrum s;
    db_control_set ctrl;
    db_cover monitors;
    db_phantom ph;
    db_pf pf;
    int i, j, c;
    double ac = 0.0;
    int path[16];
    int len = 0;
    double load[64];
    double cap[64];
    double meas[1];
    double est[1];
    double prior[1];

    memset(&g, 0, sizeof(g));
    memset(&s, 0, sizeof(s));
    memset(&ctrl, 0, sizeof(ctrl));
    memset(&monitors, 0, sizeof(monitors));
    memset(&pf, 0, sizeof(pf));

    if (db_graph_init(&g, 9) != DB_OK) {
        return 1;
    }
    for (i = 0; i < 6; i++) {
        for (j = i + 1; j < 6; j++) {
            db_graph_set_edge(&g, i, j, 1.0);
        }
    }
    db_graph_set_edge(&g, 6, 0, 1.0);
    db_graph_set_edge(&g, 6, 1, 1.0);
    db_graph_set_edge(&g, 7, 2, 1.0);
    db_graph_set_edge(&g, 7, 3, 1.0);
    db_graph_set_edge(&g, 8, 4, 1.0);

    printf("%s\n", db_version());
    printf("nodes %d  edges %d\n", g.n, g.m);

    if (db_spectrum_from_graph(&s, &g) != DB_OK) {
        die(DB_ERR_ARG, "spectrum");
        return 1;
    }
    db_algebraic_connectivity(&s, &ac);
    printf("algebraic connectivity %.6f\n", ac);
    printf("zero eigenvalues %d\n", db_zero_eigenvalue_count(&s));

    /* Three leading eigenvectors, the depth used on the 13-node test bed. */
    if (db_control_nodes(&s, 25.0, 3, &ctrl) != DB_OK) {
        return 1;
    }
    printf("control nodes (%d vectors, max |angle-90| %.2f deg):", ctrl.n_vectors,
           ctrl.max_angle_deviation_deg);
    for (c = 0; c < ctrl.count; c++) {
        printf(" %d (chi %.4f)", ctrl.nodes[c], ctrl.score[c]);
    }
    printf("\n");

    if (db_monitor_nodes(&g, &monitors) != DB_OK) {
        return 1;
    }
    printf("monitor nodes (%s):", monitors.exact ? "minimum" : "approximate");
    for (c = 0; c < monitors.size; c++) {
        printf(" %d", monitors.nodes[c]);
    }
    printf("\n");

    if (db_phantom_eval(&g, -1, 0.2, &ph) != DB_OK) {
        return 1;
    }
    printf("phantom on hub %d  congested %d  lambda2 %.6f  phantom peak index %d\n", ph.hub,
           ph.congested, ph.lambda2, ph.phantom_peak);

    db_graph_scale_incident(&g, 8, 0.01);
    if (db_phantom_eval(&g, ph.hub, 0.2, &ph) != DB_OK) {
        return 1;
    }
    printf("after access node 8 is congested: flag %d node %d lambda2 %.6f peak %d\n", ph.congested,
           ph.congested_node, ph.lambda2, ph.phantom_peak);

    for (i = 0; i < g.m; i++) {
        cap[i] = 100.0;
        load[i] = 10.0;
    }
    /* Prefer the mesh over the congested spur by loading edges into node 8. */
    if (db_load_balance_path(&g, load, cap, 5.0, 6, 7, path, 16, &len) != DB_OK) {
        return 1;
    }
    printf("load-balance path 6 -> 7:");
    for (i = 0; i < len; i++) {
        printf(" %d", path[i]);
    }
    printf("\n");

    if (db_pf_init(&pf, 1, 40, 11) != DB_OK) {
        return 1;
    }
    pf.sigma_process = 0.2;
    pf.sigma_meas = 1.0;
    prior[0] = 40.0;
    db_pf_set_state(&pf, prior);
    meas[0] = 42.0;
    db_pf_predict(&pf, NULL);
    db_pf_update(&pf, meas);
    db_pf_estimate(&pf, est);
    printf("particle-filter rate estimate %.3f (measurement %.1f)\n", est[0], meas[0]);
    printf("link weight at that rate on a 100 Mbps link %.3f\n", db_link_weight(est[0], 100.0));

    db_pf_free(&pf);
    db_cover_free(&monitors);
    db_control_nodes_free(&ctrl);
    db_spectrum_free(&s);
    db_graph_free(&g);
    return 0;
}
