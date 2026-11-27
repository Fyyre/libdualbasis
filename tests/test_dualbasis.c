#include "dualbasis.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int g_failed = 0;

static void check(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL %s\n", msg);
        g_failed += 1;
    }
}

static void check_rc(int rc, const char *msg)
{
    if (rc != DB_OK) {
        fprintf(stderr, "FAIL %s (%s)\n", msg, db_strerror(rc));
        g_failed += 1;
    }
}

static int near(double a, double b, double tol)
{
    return fabs(a - b) <= tol;
}

static void check_spectrum_match(const char *name, const double *got, const double *exp, int n, double tol)
{
    int i;
    for (i = 0; i < n; i++) {
        if (!near(got[i], exp[i], tol)) {
            fprintf(stderr, "FAIL %s lambda[%d] got %.12g expected %.12g\n", name, i, got[i], exp[i]);
            g_failed += 1;
            return;
        }
    }
}

static double max_abs_diff(const double *a, const double *b, int n)
{
    double m = 0.0;
    int i;
    for (i = 0; i < n; i++) {
        double d = fabs(a[i] - b[i]);
        if (d > m) {
            m = d;
        }
    }
    return m;
}

static void test_link_and_laplacian(void)
{
    db_graph g;
    double qn[4];
    memset(&g, 0, sizeof(g));
    check(near(db_link_weight(0.0, 100.0), 1.0, 1e-15), "idle link weight");
    check(near(db_link_weight(100.0, 100.0), 0.0, 1e-15), "full link weight");
    check(near(db_link_weight(150.0, 100.0), 0.0, 1e-15), "overfull link weight");
    check(near(db_link_weight(25.0, 100.0), 0.75, 1e-15), "partial link weight");
    check(near(db_eigen_drift_slope(6.0), -6.0, 0.0), "eigen drift slope");
    check_rc(db_graph_init(&g, 2), "init 2");
    check_rc(db_graph_set_edge(&g, 0, 1, 3.0), "edge");
    check_rc(db_graph_add_edge(&g, 0, 1, 1.0), "add weight");
    check(g.m == 1, "duplicate edge is stored once");
    check(near(g.w[0], 4.0, 1e-15), "weights sum");
    check_rc(db_graph_laplacian(&g), "laplacian");
    check(near(g.Q[0], 4.0, 1e-12) && near(g.Q[1], -4.0, 1e-12), "Q = D - A");
    check_rc(db_graph_normalized_laplacian(&g, qn), "normalized");
    check(near(qn[0], 1.0, 1e-12) && near(qn[1], -1.0, 1e-12), "normalized off diagonal");
    db_graph_free(&g);
}

static void test_dual_basis_identities(void)
{
    db_graph g;
    db_spectrum s;
    int n = 5;
    int i, j, k;
    double orth_err = 0.0;
    double recon_err = 0.0;
    memset(&g, 0, sizeof(g));
    memset(&s, 0, sizeof(s));
    check_rc(db_graph_complete(&g, n, 1.0), "K5");
    check_rc(db_spectrum_from_graph(&s, &g), "spectrum K5");
    check(s.n == n, "order");
    check(near(s.lambda[0], 0.0, 1e-8), "K5 kernel");
    for (i = 1; i < n; i++) {
        check(near(s.lambda[i], 5.0, 1e-7), "K5 algebraic connectivity block");
    }
    for (k = 0; k < n; k++) {
        for (j = 0; j < n; j++) {
            double dot = 0.0;
            for (i = 0; i < n; i++) {
                dot += s.V[(size_t)i * (size_t)n + (size_t)k] * s.V[(size_t)i * (size_t)n + (size_t)j];
            }
            orth_err += fabs(dot - (k == j ? 1.0 : 0.0));
        }
    }
    check(orth_err < 1e-6, "eigenvectors orthonormal");
    {
        double trace = 0.0;
        double sum = 0.0;
        for (i = 0; i < n; i++) {
            double ray = 0.0;
            double y[5];
            trace += g.Q[(size_t)i * (size_t)n + (size_t)i];
            sum += s.lambda[i];
            for (j = 0; j < n; j++) {
                y[j] = s.V[(size_t)j * (size_t)n + (size_t)i];
            }
            check_rc(db_rayleigh(g.Q, n, y, &ray), "rayleigh");
            check(near(ray, s.lambda[i], 1e-6), "rayleigh equals eigenvalue");
        }
        check(near(trace, sum, 1e-6), "trace equals sum of eigenvalues");
    }
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            double acc = 0.0;
            for (k = 0; k < n; k++) {
                acc += s.V[(size_t)i * (size_t)n + (size_t)k] * s.lambda[k] *
                       s.V[(size_t)j * (size_t)n + (size_t)k];
            }
            recon_err += fabs(acc - g.Q[(size_t)i * (size_t)n + (size_t)j]);
        }
    }
    check(recon_err < 1e-6, "Q = V diag(lambda) V^T");
    db_spectrum_free(&s);
    db_graph_free(&g);
}

static void test_path_and_cut(void)
{
    db_graph g;
    db_spectrum s;
    int label[3];
    double cut = 0.0;
    int comp[3];
    int count = 0;
    double ac = -1.0;
    memset(&g, 0, sizeof(g));
    memset(&s, 0, sizeof(s));
    check_rc(db_graph_init(&g, 3), "path init");
    check_rc(db_graph_set_edge(&g, 0, 1, 1.0), "e01");
    check_rc(db_graph_set_edge(&g, 1, 2, 1.0), "e12");
    check_rc(db_spectrum_from_graph(&s, &g), "path spectrum");
    check(near(s.lambda[0], 0.0, 1e-8) && near(s.lambda[1], 1.0, 1e-7) && near(s.lambda[2], 3.0, 1e-7),
          "path eigenvalues 0,1,3");
    check_rc(db_algebraic_connectivity(&s, &ac), "ac");
    check(near(ac, 1.0, 1e-7), "path algebraic connectivity");
    label[0] = 0;
    label[1] = 1;
    label[2] = 1;
    check_rc(db_ratio_cut(&g, label, &cut), "ratio cut");
    check(near(cut, 1.5, 1e-12), "ratio cut value");
    check_rc(db_connected_components(&g, comp, &count), "components");
    check(count == 1 && db_zero_eigenvalue_count(&s) == 1, "one component");
    db_spectrum_free(&s);
    db_graph_free(&g);

    memset(&g, 0, sizeof(g));
    memset(&s, 0, sizeof(s));
    check_rc(db_graph_init(&g, 3), "two comp");
    check_rc(db_graph_set_edge(&g, 0, 1, 1.0), "only one edge");
    check_rc(db_spectrum_from_graph(&s, &g), "disc spectrum");
    check(db_zero_eigenvalue_count(&s) == 2, "two zero eigenvalues");
    check_rc(db_connected_components(&g, comp, &count), "two comp");
    check(count == 2, "component count");
    check(db_fiedler_partition(&s, 0.0, label) == DB_ERR_SINGULAR, "no Fiedler cut when disconnected");
    db_spectrum_free(&s);
    db_graph_free(&g);
}

static void test_normalized_complete(void)
{
    db_graph g;
    db_spectrum s;
    double qn[9];
    memset(&g, 0, sizeof(g));
    memset(&s, 0, sizeof(s));
    check_rc(db_graph_complete(&g, 3, 1.0), "K3");
    check_rc(db_graph_normalized_laplacian(&g, qn), "Qn");
    check_rc(db_spectrum_compute(&s, qn, 3), "norm spectrum");
    check(near(s.lambda[0], 0.0, 1e-7), "norm kernel");
    check(near(s.lambda[1], 1.5, 1e-6) && near(s.lambda[2], 1.5, 1e-6), "K3 normalized eigenvalues");
    check(s.lambda[2] <= 2.0 + 1e-9, "normalized bound");
    db_spectrum_free(&s);
    db_graph_free(&g);
}

static void compare_mesh(const char *name, db_graph *g, const double *closed)
{
    db_spectrum s;
    memset(&s, 0, sizeof(s));
    check_rc(db_spectrum_from_graph(&s, g), name);
    if (s.lambda != NULL) {
        check_spectrum_match(name, s.lambda, closed, g->n, 1e-6);
    }
    db_spectrum_free(&s);
}

static void test_mesh_closed_forms(void)
{
    db_graph g;
    double closed[16];
    double numerical_f[8];
    double closed_f[8];
    double dot, na, nb;
    int i;
    int n = 6;
    double u = 0.3;
    memset(&g, 0, sizeof(g));
    check_rc(db_mesh_one_link_lambda(n, u, closed), "one link formula");
    check_rc(db_graph_mesh_one_link(&g, n, u), "one link graph");
    compare_mesh("one dynamic link", &g, closed);
    db_graph_free(&g);

    memset(&g, 0, sizeof(g));
    check_rc(db_mesh_two_links_lambda(n, 0.2, 0.5, closed), "two link formula");
    check_rc(db_graph_mesh_two_links(&g, n, 0.2, 0.5), "two link graph");
    compare_mesh("two dynamic links", &g, closed);
    db_graph_free(&g);

    memset(&g, 0, sizeof(g));
    check_rc(db_mesh_balanced_node_lambda(n, u, closed), "balanced formula");
    check_rc(db_graph_mesh_balanced_node(&g, n, u), "balanced graph");
    compare_mesh("balanced spokes", &g, closed);
    db_graph_free(&g);

    memset(&g, 0, sizeof(g));
    n = 7;
    check_rc(db_graph_mesh_balanced_node(&g, n, 0.4), "fiedler graph");
    {
        db_spectrum s;
        memset(&s, 0, sizeof(s));
        check_rc(db_spectrum_from_graph(&s, &g), "fiedler spectrum");
        check_rc(db_fiedler_vector(&s, numerical_f), "numerical fiedler");
        check_rc(db_mesh_balanced_node_fiedler(n, closed_f), "closed fiedler");
        dot = 0.0;
        na = 0.0;
        nb = 0.0;
        for (i = 0; i < n; i++) {
            dot += numerical_f[i] * closed_f[i];
            na += numerical_f[i] * numerical_f[i];
            nb += closed_f[i] * closed_f[i];
        }
        check(fabs(dot) / sqrt(na * nb) > 1.0 - 1e-6, "fiedler direction");
        db_spectrum_free(&s);
    }
    db_graph_free(&g);
}

static void test_pendant(void)
{
    db_graph g;
    db_spectrum s;
    double closed[64];
    double err_small, err_large, l2;
    int n;
    double u = 0.35;
    memset(&g, 0, sizeof(g));
    memset(&s, 0, sizeof(s));
    n = 8;
    check_rc(db_mesh_pendant_balanced_lambda(n, u, closed), "pendant formula");
    check_rc(db_graph_mesh_pendant(&g, n, u), "pendant weight u");
    check_rc(db_spectrum_from_graph(&s, &g), "pendant spectrum u");
    err_small = max_abs_diff(s.lambda, closed, n);
    db_spectrum_free(&s);
    db_graph_free(&g);

    memset(&g, 0, sizeof(g));
    memset(&s, 0, sizeof(s));
    check_rc(db_graph_mesh_pendant(&g, n, 1.0 - u), "pendant weight 1-u");
    check_rc(db_spectrum_from_graph(&s, &g), "pendant spectrum 1-u");
    err_large = max_abs_diff(s.lambda, closed, n);
    check(err_large < 1e-6 && err_small > 1e-3, "pendant u is a unit-weight reduction");
    db_spectrum_free(&s);
    db_graph_free(&g);

    check_rc(db_mesh_pendant_balanced_lambda(12, u, closed), "limit n12");
    l2 = closed[1];
    check_rc(db_mesh_pendant_balanced_lambda(60, u, closed), "limit n60");
    check(fabs(closed[1] - db_mesh_pendant_balanced_limit(u)) <
              fabs(l2 - db_mesh_pendant_balanced_limit(u)),
          "algebraic connectivity approaches 2-2u");
    check(fabs(closed[1] - db_mesh_pendant_balanced_limit(u)) < 0.08, "n=60 is near the limit");
}

static void test_barbell_and_centrality(void)
{
    db_graph g;
    db_spectrum s;
    int label[6];
    int i, a, b;
    double fiedler[6];
    double between[6];
    double ev[6];
    double degc[6];
    double ev_lambda = 0.0;
    memset(&g, 0, sizeof(g));
    memset(&s, 0, sizeof(s));
    check_rc(db_graph_init(&g, 6), "barbell");
    check_rc(db_graph_set_edge(&g, 0, 1, 1), "b");
    check_rc(db_graph_set_edge(&g, 1, 2, 1), "b");
    check_rc(db_graph_set_edge(&g, 0, 2, 1), "b");
    check_rc(db_graph_set_edge(&g, 3, 4, 1), "b");
    check_rc(db_graph_set_edge(&g, 4, 5, 1), "b");
    check_rc(db_graph_set_edge(&g, 3, 5, 1), "b");
    check_rc(db_graph_set_edge(&g, 2, 3, 1), "bridge");
    check_rc(db_spectrum_from_graph(&s, &g), "barbell spectrum");
    check_rc(db_fiedler_vector(&s, fiedler), "barbell fiedler");
    check_rc(db_fiedler_partition(&s, 0.0, label), "partition");
    a = label[0];
    b = label[3];
    check(a != b, "cliques sit on opposite sides of the Fiedler cut");
    for (i = 0; i < 3; i++) {
        check(label[i] == a, "left clique agrees");
        check(label[i + 3] == b, "right clique agrees");
    }
    db_spectrum_free(&s);
    db_graph_free(&g);

    memset(&g, 0, sizeof(g));
    check_rc(db_graph_init(&g, 5), "star");
    for (i = 1; i < 5; i++) {
        check_rc(db_graph_set_edge(&g, 0, i, 1.0), "spoke");
    }
    check_rc(db_betweenness(&g, between), "betweenness");
    check(near(between[0], 6.0, 1e-9), "star center betweenness");
    check(near(between[1], 0.0, 1e-9), "leaf betweenness");
    check_rc(db_eigenvector_centrality(&g, ev, &ev_lambda), "ev centrality");
    check(ev_lambda > 1.0, "star spectral radius");
    for (i = 1; i < 5; i++) {
        check(ev[0] > ev[i], "center is the leading adjacency node");
    }
    check_rc(db_degree_centrality(&g, degc), "degree centrality");
    check(near(degc[0], 1.0, 1e-12), "center degree centrality");
    check(near(degc[1], 0.25, 1e-12), "leaf degree centrality");
    db_graph_free(&g);

    memset(&g, 0, sizeof(g));
    check_rc(db_graph_init(&g, 3), "path between");
    check_rc(db_graph_set_edge(&g, 0, 1, 1), "p");
    check_rc(db_graph_set_edge(&g, 1, 2, 1), "p");
    check_rc(db_betweenness(&g, between), "path between");
    check(near(between[1], 1.0, 1e-9) && near(between[0], 0.0, 1e-9), "middle of a path");
    db_graph_free(&g);
}

static void test_control_cover_route(void)
{
    db_graph g;
    db_spectrum s;
    db_control_set ctrl;
    db_cover cover;
    int i;
    int path[8];
    int len = 0;
    double load[8];
    double cap[8];
    memset(&g, 0, sizeof(g));
    memset(&s, 0, sizeof(s));
    memset(&ctrl, 0, sizeof(ctrl));
    memset(&cover, 0, sizeof(cover));
    check_rc(db_graph_init(&g, 6), "star control");
    for (i = 1; i < 6; i++) {
        check_rc(db_graph_set_edge(&g, 0, i, 1.0), "spoke");
    }
    check_rc(db_spectrum_from_graph(&s, &g), "star spectrum");
    check_rc(db_control_nodes(&s, 25.0, 0, &ctrl), "control");
    check(ctrl.count >= 1 && ctrl.nodes[0] == 0, "star control node is the center");
    check_rc(db_monitor_nodes(&g, &cover), "monitor");
    check(cover.exact == 1 && cover.size == 1 && cover.nodes[0] == 0, "star vertex cover");
    db_control_nodes_free(&ctrl);
    db_cover_free(&cover);
    db_spectrum_free(&s);
    db_graph_free(&g);

    memset(&g, 0, sizeof(g));
    memset(&cover, 0, sizeof(cover));
    check_rc(db_graph_init(&g, 3), "triangle");
    check_rc(db_graph_set_edge(&g, 0, 1, 1), "t");
    check_rc(db_graph_set_edge(&g, 1, 2, 1), "t");
    check_rc(db_graph_set_edge(&g, 0, 2, 1), "t");
    check_rc(db_monitor_nodes(&g, &cover), "triangle cover");
    check(cover.exact == 1 && cover.size == 2, "triangle cover size");
    db_cover_free(&cover);
    db_graph_free(&g);

    memset(&g, 0, sizeof(g));
    check_rc(db_graph_init(&g, 4), "two paths");
    check_rc(db_graph_set_edge(&g, 0, 1, 1), "p0");
    check_rc(db_graph_set_edge(&g, 1, 3, 1), "p1");
    check_rc(db_graph_set_edge(&g, 0, 2, 1), "p2");
    check_rc(db_graph_set_edge(&g, 2, 3, 1), "p3");
    load[0] = 9.0;
    load[1] = 9.0;
    load[2] = 0.0;
    load[3] = 0.0;
    cap[0] = cap[1] = cap[2] = cap[3] = 10.0;
    check_rc(db_load_balance_path(&g, load, cap, 1.0, 0, 3, path, 8, &len), "route");
    check(len == 3 && path[0] == 0 && path[1] == 2 && path[2] == 3, "picks the lightly loaded path");
    db_graph_free(&g);
}

static void test_particle(void)
{
    db_pf pf;
    double x0[1] = {50.0};
    double meas[1] = {50.0};
    double est[1];
    double xmax[1] = {80.0};
    int step;
    memset(&pf, 0, sizeof(pf));
    check_rc(db_pf_init(&pf, 1, 80, 7), "pf init");
    pf.sigma_process = 0.05;
    pf.sigma_meas = 0.5;
    check_rc(db_pf_set_xmax(&pf, xmax), "xmax");
    check_rc(db_pf_set_state(&pf, x0), "state");
    for (step = 0; step < 15; step++) {
        double input[1] = {0.0};
        check_rc(db_pf_predict(&pf, input), "predict");
        check_rc(db_pf_update(&pf, meas), "update");
    }
    check_rc(db_pf_estimate(&pf, est), "estimate");
    check(fabs(est[0] - 50.0) < 1.5, "particle filter tracks a steady rate");
    db_pf_free(&pf);
}

static void test_phantom(void)
{
    db_graph g;
    db_phantom ph;
    int i;
    memset(&g, 0, sizeof(g));
    memset(&ph, 0, sizeof(ph));
    check_rc(db_graph_init(&g, 7), "core+access");
    for (i = 0; i < 6; i++) {
        int j;
        for (j = i + 1; j < 6; j++) {
            check_rc(db_graph_set_edge(&g, i, j, 1.0), "core edge");
        }
    }
    check_rc(db_graph_set_edge(&g, 0, 6, 1.0), "access edge");
    check_rc(db_phantom_eval(&g, 0, 0.25, &ph), "healthy phantom");
    check(ph.congested == 0 && ph.congested_node < 0, "phantom dominates while the access link is healthy");
    check_rc(db_graph_set_edge(&g, 0, 6, 0.02), "congest access");
    check_rc(db_phantom_eval(&g, 0, 0.25, &ph), "congested phantom");
    check(ph.congested == 1 && ph.congested_node == 6, "access node takes the Fiedler direction");
    db_graph_free(&g);
}

static int neighbor(const db_graph *g, int a, int b)
{
    return db_graph_find_edge(g, a, b) >= 0;
}

static void test_full_text(void)
{
    db_graph g;
    db_spectrum s;
    db_control_set ctrl;
    db_cover cover;
    db_pf pf;
    const db_testbed_node *cities;
    int chicago, slc, houston, nashville, atlanta, seattle;
    int relation = 99;
    int count = 0;
    int comp[DB_TESTBED_N];
    double flows[4];
    double x0[1] = {10.0};
    double meas[1] = {16.0};
    double est[1];
    double counts[1] = {2.0};
    int i;

    check(near(db_link_weight_324(0, 100, 50, 1, 0, 100, 50, 1, 200), 1.0, 1e-12),
          "idle rate-only weight");
    check(near(db_link_weight_324(40, 100, 0, 1, 25, 100, 0, 1, 100), 0.45, 1e-12),
          "bidirectional rate weight");
    check(near(db_link_weight_324(0, 100, 50, 0, 0, 100, 25, 0, 200), 0.75 * 0.875, 1e-12),
          "rtt-only weight");
    check(near(db_link_weight_324(100, 100, 0, 0.5, 100, 100, 0, 0.5, 100), 0.25, 1e-12),
          "equal blend of a full rate and a clear rtt");
    check(near(db_flow_link_weight(0, 10), 0.05, 0.0), "nominal empty flow");
    check(near(db_flow_link_weight(4, 8), 0.5, 1e-15), "half the busiest flow");

    memset(&g, 0, sizeof(g));
    check_rc(db_graph_init(&g, 2), "flow graph");
    check_rc(db_graph_set_edge(&g, 0, 1, 1.0), "flow edge");
    check_rc(db_graph_set_edge(&g, 0, 1, 1.0), "second stored edge");
    /* set_edge replaces, so add a second distinct edge by using a 3-node graph. */
    db_graph_free(&g);
    memset(&g, 0, sizeof(g));
    check_rc(db_graph_init(&g, 3), "flow graph 3");
    check_rc(db_graph_set_edge(&g, 0, 1, 1.0), "e01");
    check_rc(db_graph_set_edge(&g, 1, 2, 1.0), "e12");
    flows[0] = 0.0;
    flows[1] = 5.0;
    check_rc(db_graph_set_flow_weights(&g, flows), "assign flows");
    check(near(g.w[0], 0.05, 1e-15) && near(g.w[1], 1.0, 1e-15), "zero-flow link stays present");

    check_rc(db_angle_coupling(70.0, 5.0, &relation), "angle direct");
    check(relation == DB_ANGLE_DIRECT, "below 90 is a direct link");
    check_rc(db_angle_coupling(118.0, 5.0, &relation), "angle hop");
    check(relation == DB_ANGLE_ONE_HOP, "above 90 is one hop");
    check_rc(db_angle_coupling(89.5, 1.0, &relation), "angle isolated");
    check(relation == DB_ANGLE_ISOLATED, "near 90 is isolated");

    memset(&pf, 0, sizeof(pf));
    check_rc(db_pf_init(&pf, 1, 20, 3), "flow pf");
    pf.sigma_process = 0.0;
    pf.sigma_meas = 0.5;
    check_rc(db_pf_set_state(&pf, x0), "flow state");
    check_rc(db_pf_predict_flows(&pf, counts, 3.0), "two flows at 3 bps");
    check_rc(db_pf_update(&pf, meas), "flow update");
    check_rc(db_pf_estimate(&pf, est), "flow estimate");
    check(fabs(est[0] - 16.0) < 1e-6, "flow count shifts the predicted rate");
    db_pf_free(&pf);

    db_graph_free(&g);
    memset(&g, 0, sizeof(g));
    memset(&s, 0, sizeof(s));
    memset(&ctrl, 0, sizeof(ctrl));
    memset(&cover, 0, sizeof(cover));
    check_rc(db_graph_testbed(&g), "test bed");
    check(g.n == 13 && g.m == 20, "thirteen nodes and twenty links");
    cities = db_testbed_nodes();
    chicago = db_testbed_index(1);
    slc = db_testbed_index(4);
    houston = db_testbed_index(13);
    nashville = db_testbed_index(14);
    atlanta = db_testbed_index(10);
    seattle = db_testbed_index(12);
    check(chicago == 0 && strcmp(cities[chicago].city, "Chicago") == 0, "Chicago is 10.10.0.1");
    check(strcmp(cities[nashville].address, "10.10.0.14") == 0, "Nashville address");
    check(neighbor(&g, nashville, chicago) && neighbor(&g, nashville, houston) &&
              neighbor(&g, nashville, atlanta),
          "Nashville's three server links");
    check(neighbor(&g, seattle, chicago) && neighbor(&g, seattle, slc) &&
              neighbor(&g, db_testbed_index(2), seattle),
          "Seattle links");
    check_rc(db_connected_components(&g, comp, &count), "test bed components");
    check(count == 1, "test bed is connected");
    check_rc(db_monitor_nodes(&g, &cover), "test bed monitors");
    check(cover.exact == 1 && cover.size == 8, "eight monitor nodes");
    check_rc(db_spectrum_from_graph(&s, &g), "test bed spectrum");
    check_rc(db_control_nodes(&s, 25.0, 0, &ctrl), "test bed control");
    check(ctrl.count == 3, "three unweighted control nodes");
    if (ctrl.count == 3) {
        int ids[3];
        for (i = 0; i < 3; i++) {
            ids[i] = cities[ctrl.nodes[i]].switch_id;
        }
        check(ids[0] == 1 && ids[1] == 4 && ids[2] == 13,
              "control order Chicago, Salt Lake City, Houston");
        check(near(ctrl.score[0], 0.1630, 5e-4), "Chicago control centrality");
        check(near(ctrl.score[1], 0.0536, 5e-4), "Salt Lake City control centrality");
        check(near(ctrl.score[2], 0.0422, 5e-4), "Houston control centrality");
        check(near(ctrl.max_angle_deviation_deg, 13.78, 0.02), "Salt Lake City-Houston angle");
    } else {
        fprintf(stderr, "  control count %d dev %.3f\n", ctrl.count, ctrl.max_angle_deviation_deg);
        for (i = 0; i < ctrl.count; i++) {
            fprintf(stderr, "  %s score %.4f norm %.4f\n", cities[ctrl.nodes[i]].city, ctrl.score[i],
                    ctrl.norm[i]);
        }
    }
    db_cover_free(&cover);
    db_control_nodes_free(&ctrl);
    db_spectrum_free(&s);
    db_graph_free(&g);
}

int main(void)
{
    test_link_and_laplacian();
    test_dual_basis_identities();
    test_path_and_cut();
    test_normalized_complete();
    test_mesh_closed_forms();
    test_pendant();
    test_barbell_and_centrality();
    test_control_cover_route();
    test_particle();
    test_phantom();
    test_full_text();
    if (g_failed != 0) {
        fprintf(stderr, "%d check(s) failed\n", g_failed);
        return 1;
    }
    printf("all dual-basis checks passed\n");
    return 0;
}
