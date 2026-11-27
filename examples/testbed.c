/*
 * Unweighted dual-basis pass over the 13-node Internet2 test bed
 * (Figure 31 and the Appendix B port map).
 *
 *   make examples/testbed && ./examples/testbed
 */
#include "dualbasis.h"

#include <stdio.h>
#include <string.h>

int main(void)
{
    db_graph g;
    db_spectrum s;
    db_control_set ctrl;
    db_cover monitors;
    const db_testbed_node *city;
    double ac = 0.0;
    int i;
    double rate_weight;

    memset(&g, 0, sizeof(g));
    memset(&s, 0, sizeof(s));
    memset(&ctrl, 0, sizeof(ctrl));
    memset(&monitors, 0, sizeof(monitors));

    if (db_graph_testbed(&g) != DB_OK || db_spectrum_from_graph(&s, &g) != DB_OK) {
        return 1;
    }
    city = db_testbed_nodes();
    db_algebraic_connectivity(&s, &ac);
    printf("Internet2 test bed: %d nodes, %d links, algebraic connectivity %.4f\n", g.n, g.m, ac);

    if (db_control_nodes(&s, 25.0, 0, &ctrl) != DB_OK) {
        return 1;
    }
    printf("unweighted control nodes (%d leading vectors, max |angle-90| %.2f deg):\n",
           ctrl.n_vectors, ctrl.max_angle_deviation_deg);
    for (i = 0; i < ctrl.count; i++) {
        const db_testbed_node *n = &city[ctrl.nodes[i]];
        printf("  %s (%s)  chi %.4f\n", n->city, n->address, ctrl.score[i]);
    }

    if (db_monitor_nodes(&g, &monitors) != DB_OK) {
        return 1;
    }
    printf("monitor nodes (%s, %d):\n", monitors.exact ? "minimum" : "approximate", monitors.size);
    for (i = 0; i < monitors.size; i++) {
        printf("  %s\n", city[monitors.nodes[i]].city);
    }

    /* Nashville toward Chicago, half utilized, psi = 1, reverse direction idle. */
    rate_weight = db_link_weight_324(50.0, 100.0, 0.0, 1.0, 0.0, 100.0, 0.0, 1.0, 1.0);
    printf("Nashville-Chicago weight at 50/100 Mbps one way: %.3f\n", rate_weight);

    db_cover_free(&monitors);
    db_control_nodes_free(&ctrl);
    db_spectrum_free(&s);
    db_graph_free(&g);
    return 0;
}
