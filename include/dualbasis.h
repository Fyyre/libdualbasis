/*
 * libdualbasis — C library for the spectral SDN methods in
 * Thomas C. Parker, "Spectral Graph Theory Analysis of Software-Defined
 * Networks to Improve Performance and Security", Naval Postgraduate School,
 * September 2015 (public release).
 *
 * The routines follow the derivations that are fixed by the characteristic
 * polynomials and the stated eigenvalue limits in that text:
 *
 *   - Laplacian, normalized Laplacian, dual basis Q = V diag(lambda) V^T
 *   - Laplacian eigencentrality, nodal angles, ratio cut, Fiedler partition
 *   - closed forms for mesh algebraic connectivity
 *   - phantom-node congestion flag
 *   - control-node selection by near-orthogonality of nodal vectors
 *   - SIR particle filter for link data rates
 *   - monitor nodes as a minimum vertex cover
 *   - discrete load balance (minimax link utilization)
 *
 * Equation (3.24) sets the undirected link weight to the product of the two
 * directed blends of rate and round-trip time. db_link_weight is the
 * rate-only factor of one direction (psi = 1). In the mesh closed forms,
 * u is the amount a unit link weight has been reduced, so the Laplacian
 * weight is 1 - u. The pendant-node formulas follow (3.31); the
 * n -> infinity limit of algebraic connectivity is 2 - 2u (Appendix A).
 * Chapter VI gives existing links with no flows the nominal weight 0.05.
 *
 * Dense Jacobi is aimed at the dissertation's sizes (tens to a few
 * hundred nodes). DB_N_MAX is 256.
 *
 * Eigenvectors are stored row-major: V[node * n + k] is node "node" on
 * eigenvalue k. Eigenvalues are ascending. Column k of V is the
 * eigencentrality vector; row "node" is the nodal vector.
 *
 * Every struct passed to an init/compute function must be zeroed, or must
 * be a previous result of that same function. Free before reuse if you
 * zero it again.
 */
#ifndef DUALBASIS_H
#define DUALBASIS_H

#ifdef __cplusplus
extern "C" {
#endif

#include <stddef.h>
#include <stdint.h>

#define DB_N_MAX 256

#define DB_OK 0
#define DB_ERR_ARG 1
#define DB_ERR_NOMEM 2
#define DB_ERR_DIM 3
#define DB_ERR_SINGULAR 4
#define DB_ERR_MAXITER 5
#define DB_ERR_LIMIT 6
#define DB_ERR_PATH 7

#define DB_PI 3.14159265358979323846

/* Chapter VI: an existing link that carries no flows is not a missing link. */
#define DB_NOMINAL_FLOW_WEIGHT 0.05

#define DB_TESTBED_N 13

/* Chapter VII observation on the nodal angle. */
#define DB_ANGLE_ONE_HOP (-1)
#define DB_ANGLE_ISOLATED 0
#define DB_ANGLE_DIRECT 1

typedef struct db_graph {
    int n;
    int m;
    int m_cap;
    int *src;
    int *dst;
    double *w;
    double *Q; /* n*n row-major Laplacian, valid when q_ready != 0 */
    int q_ready;
} db_graph;

typedef struct db_spectrum {
    int n;
    double *lambda; /* ascending, length n */
    double *V;      /* n*n, V[node * n + k] */
} db_spectrum;

typedef struct db_control_set {
    int count;
    int n_vectors;
    int *nodes;   /* highest control centrality first */
    double *score;
    double *norm;
    double max_angle_deviation_deg;
} db_control_set;

typedef struct db_phantom {
    int hub;
    int phantom;          /* index in the augmented graph (always n) */
    int congested;        /* 1 when a physical node dominates the Fiedler vector */
    int dominant_node;    /* augmented-graph index, may be the phantom */
    int congested_node;   /* physical node, or -1 when the phantom still dominates */
    int phantom_peak;     /* eigenvalue index of the phantom's largest |component| */
    int fiedler_index;    /* second-smallest eigenvalue (index 1 when n >= 2) */
    double lambda2;
    double phantom_fiedler;
    double dominant_magnitude;
} db_phantom;

typedef struct db_cover {
    int *nodes;
    int size;
    int exact; /* 1 if the set is a proven minimum vertex cover */
} db_cover;

typedef struct db_pf {
    int n_links;
    int n_particles;
    double sigma_process;
    double sigma_meas;
    double *x_max;     /* length n_links; non-finite means no upper clamp */
    double *particles; /* p * n_links + link */
    double *weights;
    double *estimate;
    uint64_t rng;
    int have_spare;
    double spare;
} db_pf;

const char *db_version(void);
const char *db_strerror(int err);

/* Relative zero tolerance 1e-8 * (1 + max |lambda|). */
double db_eigen_atol(const double *lambda, int n);

int db_graph_init(db_graph *g, int n);
void db_graph_free(db_graph *g);
int db_graph_clone(const db_graph *src, db_graph *dst);
int db_graph_add_edge(db_graph *g, int i, int j, double w);
int db_graph_set_edge(db_graph *g, int i, int j, double w);
int db_graph_find_edge(const db_graph *g, int i, int j);
int db_graph_scale_incident(db_graph *g, int node, double factor);
int db_graph_laplacian(db_graph *g);
int db_graph_normalized_laplacian(const db_graph *g, double *Qn);

/* One directed factor of (3.24) with psi = 1: clamp(1 - rate/capacity, 0, 1). */
double db_link_weight(double measured_rate, double capacity);

/*
 * Equation (3.24). Each direction contributes
 *   1 - psi * rate/rate_max - (1 - psi) * rtt/t_max,
 * clamped to [0, 1]. The link weight is the product of the two directions.
 * psi = 1 uses only data rate. psi = 0 uses only round-trip time.
 */
double db_link_weight_324(double rate_ij, double rate_max_ij, double rtt_ij, double psi_ij,
                          double rate_ji, double rate_max_ji, double rtt_ji, double psi_ji,
                          double t_max);

/*
 * Chapter VI weighted control-node graph. An existing link with no flows
 * has weight DB_NOMINAL_FLOW_WEIGHT. Otherwise the weight is
 * flows/max_flows, clamped to [0, 1].
 */
double db_flow_link_weight(double flows, double max_flows);
int db_graph_set_flow_weights(db_graph *g, const double *flows);

typedef struct db_testbed_node {
    int switch_id; /* controller id: 1..6 and 8..14, matching 10.10.0.<id> */
    const char *city;
    const char *address;
} db_testbed_node;

/* Thirteen-node Internet2 subset, Figure 31, edges from the Appendix B port map. */
const db_testbed_node *db_testbed_nodes(void);
int db_testbed_index(int switch_id);
int db_graph_testbed(db_graph *g);

int db_spectrum_compute(db_spectrum *s, const double *Q, int n);
int db_spectrum_from_graph(db_spectrum *s, db_graph *g);
void db_spectrum_free(db_spectrum *s);

int db_rayleigh(const double *Q, int n, const double *y, double *out);
int db_algebraic_connectivity(const db_spectrum *s, double *out);
int db_zero_eigenvalue_count(const db_spectrum *s);
int db_fiedler_vector(const db_spectrum *s, double *out);
int db_fiedler_partition(const db_spectrum *s, double threshold, int *label);

/* L2 norm of nodal components k_lo..k_hi inclusive. */
int db_eigencentrality(const db_spectrum *s, int k_lo, int k_hi, double *norm_out);
/* Pairwise angles in degrees. angle[i * n + j]. */
int db_nodal_angles(const db_spectrum *s, int k_lo, int k_hi, double *angle_deg);

/*
 * Chapter VII: angles below 90 degrees were directly connected nodes, and
 * angles above 90 degrees were one hop apart. |angle - 90| <= tol is isolated.
 * *relation is DB_ANGLE_DIRECT, DB_ANGLE_ISOLATED, or DB_ANGLE_ONE_HOP.
 */
int db_angle_coupling(double angle_deg, double tol_deg, int *relation);

/*
 * Ratio cut C(A,B)/|A| + C(B,A)/|B|. label[i] is 0 or 1.
 * Undirected, so the two cut terms share one cut weight.
 */
int db_ratio_cut(const db_graph *g, const int *label, double *out);

/* Slope d(lambda)/d(w) ~= -degree, equation (3.47). */
double db_eigen_drift_slope(double degree);

/* Connected components on edges with weight > 0. comp[i] in 0..count-1. */
int db_connected_components(const db_graph *g, int *comp, int *count);

int db_degree(const db_graph *g, int *degree);
int db_strength(const db_graph *g, double *strength);
int db_degree_centrality(const db_graph *g, double *centrality);
int db_eigenvector_centrality(const db_graph *g, double *centrality, double *lambda_out);
/* Undirected Freeman betweenness on hop distance. Unordered pairs. */
int db_betweenness(const db_graph *g, double *centrality);

/* Closed forms. u is the reduction from unit weight unless noted. */
int db_mesh_complete_lambda(int n, double *lambda);
int db_mesh_one_link_lambda(int n, double u, double *lambda);
int db_mesh_two_links_lambda(int n, double u1, double u2, double *lambda);
int db_mesh_balanced_node_lambda(int n, double u, double *lambda);
int db_mesh_balanced_node_fiedler(int n, double *v);
/* K_{n-1} plus one node joined to two clique nodes by edges of weight 1-u. */
int db_mesh_pendant_balanced_lambda(int n, double u, double *lambda);
double db_mesh_pendant_balanced_limit(double u);

int db_graph_complete(db_graph *g, int n, double weight);
int db_graph_mesh_one_link(db_graph *g, int n, double u);
int db_graph_mesh_two_links(db_graph *g, int n, double u1, double u2);
int db_graph_mesh_balanced_node(db_graph *g, int n, double u);
/* K_{n-1} on 0..n-2, node n-1 joined to nodes 0 and 1 with weight w. */
int db_graph_mesh_pendant(db_graph *g, int n, double w);

/*
 * Control nodes from the leading eigenvectors.
 * ortho_tol_deg is the largest |angle - 90| still treated as isolated
 * (the test bed rejected ~28 degrees and kept ~14).
 * max_vectors <= 0 uses every positive-eigenvalue eigenvector.
 * Vectors are added while the top nodes are not yet mutually near-
 * orthogonal. Once they are, the first added vector that breaks
 * orthogonality is rejected and the previous set is kept.
 */
int db_control_nodes(const db_spectrum *s, double ortho_tol_deg, int max_vectors,
                     db_control_set *out);
void db_control_nodes_free(db_control_set *c);

/* Largest leading-block norm. n_leading <= 0 means the single leading vector. */
int db_most_central_node(const db_spectrum *s, int n_leading, int *node);

/*
 * Attach a phantom of the given link weight to hub (or to the most central
 * node when hub < 0). Congestion is declared when a physical node's
 * |Fiedler component| exceeds the phantom's.
 */
int db_phantom_eval(db_graph *g, int hub, double phantom_weight, db_phantom *out);

/* Minimum vertex cover. Exact when the search finishes inside its budget. */
int db_monitor_nodes(const db_graph *g, db_cover *out);
void db_cover_free(db_cover *c);

/*
 * Path from src to dst minimizing the maximum edge utilization
 * (load + demand) / capacity. No hop penalty except as a tie break.
 * path receives the node sequence. *path_len includes both endpoints.
 */
int db_load_balance_path(const db_graph *g, const double *load, const double *capacity,
                         double demand, int src, int dst, int *path, int path_cap,
                         int *path_len);

int db_pf_init(db_pf *pf, int n_links, int n_particles, uint64_t seed);
void db_pf_free(db_pf *pf);
int db_pf_set_state(db_pf *pf, const double *x);
int db_pf_set_xmax(db_pf *pf, const double *x_max);
/* input_rate may be NULL (treated as zeros). One value per link. */
int db_pf_predict(db_pf *pf, const double *input_rate);
/* Equation (4.3) input: each link's added rate is flow_count * mean_rate. */
int db_pf_predict_flows(db_pf *pf, const double *flow_count, double mean_rate);
int db_pf_update(db_pf *pf, const double *measurement);
int db_pf_estimate(const db_pf *pf, double *out);

#ifdef __cplusplus
}
#endif

#endif
