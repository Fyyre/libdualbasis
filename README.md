# libdualbasis
## C99 library by Fyyre

`libdualbasis` is a C99 library for the spectral methods in Thomas C. Parker’s dissertation, *Spectral Graph Theory Analysis of Software-Defined Networks to Improve Performance and Security* (Naval Postgraduate School, September 2015, approved for public release).

The library turns a network into a weighted graph, decomposes its Laplacian, and uses that spectrum to estimate link rates, flag congestion, choose a small set of switches to control, and pick a load-balancing path. It is the numerical core of the closed-loop controller described in the dissertation. It does not speak OpenFlow or drive switches. The hardware test bed did that with a Ryu application (Appendix B) and a MATLAB script. This library is the calculation those programs were built around.

## Background

By 2015, large operators were moving packet forwarding into software-defined networks (SDNs). A central controller sees the whole topology and can install flow rules on every switch. Parker’s argument is that this controller is a closed-loop control system: it measures the network, estimates the state, and acts. The dissertation builds that loop from three pieces that already existed in other fields, then checks them on a 13-switch hardware test bed modeled on Internet2.

**The plant is a graph.** Switches are nodes and cables are undirected links. A link’s weight is not hop count. It is a number in `[0, 1]` that falls as the link gets busier, so a large weight means spare capacity. Equation (3.24) forms that weight from the measured data rate and the round-trip time in each direction. A factor ψ chooses how much of the weight comes from rate and how much from delay. ψ = 1 uses only rate. ψ = 0 uses only round-trip time. The undirected weight is the product of the two directed blends.

**The features come from the Laplacian spectrum.** The Laplacian `Q = D − A` mixes the topology with those weights. Because `Q` is real and symmetric it has an orthonormal basis of eigenvectors, `Q = V diag(λ) Vᵀ`. Parker calls `V` and `Vᵀ` the dual basis. One basis describes how central a node is at each eigenvalue (the columns of `V`). The other describes how a single node participates across the spectrum (the rows of `V`). The smallest eigenvalue is zero for a connected graph. The second-smallest, the algebraic connectivity, and its eigenvector, the Fiedler vector, split the network into two sparsely joined sides. The largest eigenvalues highlight the most central nodes.

That split is the same calculation used to cut an image into regions. The ratio cut, the cost of separating the graph into two groups, can be written as a Rayleigh quotient `yᵀ Q y / yᵀ y`. The eigenvectors of `Q` are the real-valued solutions of that cut. The dissertation uses the whole spectrum, not only the Fiedler vector, because a large network has more than one center.

**A phantom node makes congestion visible.** A virtual node is tied to the most central switch with a chosen weight. While the network is healthy, that phantom dominates the Fiedler vector. When some real node’s links are squeezed hard enough, that node takes over the Fiedler direction and the phantom’s largest component moves to a higher eigenvalue. The controller learns that congestion has started and which node is carrying it. The phantom does not say whether the cause is ordinary load or an attack. It only locates the squeeze.

**Not every switch has to be polled or reprogrammed.** Asking every switch for port counters, and recomputing a route at every switch, loads the controller and the control network. The minimum set of switches that touches every link is a minimum vertex cover. Those are the monitor nodes. The switches that actually steer traffic are the control nodes. They are the nodes whose vectors in the leading eigenvectors are both long and nearly at right angles to each other. A node at 90° to the others is isolated from them in the spectral picture, so steering at that node reaches a part of the network the others do not. On the unweighted 13-node test bed this procedure returns Chicago, Salt Lake City, and Houston, with control-centrality scores 0.1630, 0.0536, and 0.0422, and it needs eight monitor nodes. Chapter VI then repeats the same procedure on a weighted graph: each link’s weight is its share of the flows, and a link that exists but carries nothing is given weight 0.05 so it is not erased from the adjacency matrix. That weighted pass moves the control nodes when the servers sit on the West Coast.

**Rates are estimated, not trusted raw.** Port counters are noisy, and short flows (ARP, DNS) sit on top of the long UDP flows the test bed generated. The observer is a sampling-importance-resampling particle filter. Each particle is a guess of every link’s data rate. The predict step adds the flow count on that link times the mean rate of a flow, plus Gaussian process noise, and clamps the result to `[0, capacity]`. The update step reweights particles by how close they are to the new measurement and resamples. The estimate is the mean of the new sample. The dissertation tried a linear circuit model first (queue voltage on a capacitor, rate as current through a resistor) and dropped it. Packet networks are not linear and the noise is not a comfortable Gaussian, so the particle filter is the observer that shipped.

**The controller balances load through the control nodes only.** Other switches keep static routes. At a control node the controller chooses the path whose busiest link, after the new flow is added, is as light as possible. Longer paths are not penalized. The aim is to keep the minimum link weight large, which keeps spare capacity spread out instead of filling one link into the server.

The test bed was 13 HP switches and a set of Raspberry Pi hosts, with Ryu and OpenFlow 1.0 on the controller and MATLAB doing the spectrum, the particle filter, and the weights. The topology is a degree-pruned Internet2 map: Seattle, Sunnyvale, Los Angeles, Salt Lake City, Denver, El Paso, Cleveland, Washington, Atlanta, Kansas City, Chicago, Houston, and Nashville. Chapter V shows that the three unweighted control nodes raise the minimum link weight into Nashville by about 8 to 13 percent, depending on the traffic profile, and that a weighted recomputation is what makes the same idea work for a server in Sunnyvale.

Chapter VII notes one further observation and leaves it open. In the experiments, a nodal angle below 90° belonged to a pair of directly connected nodes, and an angle above 90° belonged to nodes one hop apart. The dissertation suggests using that coupling to place several controllers and to assign switches to them. It does not give a finished algorithm for that assignment. The library classifies an angle. It does not invent the community partition.

## What the library does
```
| Role in the control loop | Functions
| Build the weighted graph | `db_graph_init`, `db_graph_set_edge`, `db_link_weight`, `db_link_weight_324`, `db_graph_set_flow_weights`
| Laplacian and dual basis | `db_graph_laplacian`, `db_graph_normalized_laplacian`, `db_spectrum_from_graph`
| Read the spectrum | `db_algebraic_connectivity`, `db_fiedler_vector`, `db_fiedler_partition`, `db_eigencentrality`, `db_nodal_angles`, `db_ratio_cut`, `db_zero_eigenvalue_count`
| Closed forms for a mesh | `db_mesh_*` in `include/dualbasis.h`
| Congestion flag | `db_phantom_eval`
| Who to poll | `db_monitor_nodes`
| Who to steer | `db_control_nodes`
| Rate estimate | `db_pf_predict`, `db_pf_predict_flows`, `db_pf_update`
| Where to send the flow | `db_load_balance_path`
| The 13-node test bed | `db_graph_testbed`, `db_testbed_nodes`
| Angle observation from Chapter VII | `db_angle_coupling`
```

Other centrality measures from Chapter II are included because the dissertation compares them with the dual basis: degree, eigenvector centrality of the adjacency matrix, and unweighted betweenness.

The header is `include/dualbasis.h`. Return values are `DB_OK` or one of the `DB_ERR_*` codes. `db_strerror` turns a code into a short string.

## Layout

```
include/dualbasis.h     public API
src/                    graph, Jacobi eigensolver, spectrum, mesh
                        formulas, phantom node, control nodes,
                        particle filter, vertex cover, routing
tests/test_dualbasis.c  checks against the closed forms and Chapter V
examples/closed_loop.c  small access/core loop
examples/testbed.c      the 13-city Internet2 subset
Spectral graph theory analysis of SDNs to improve performance and security.pdf   full dissertation text this library follows
```

## Build

C99 compiler and `libm`. There are no other dependencies.

```sh
make            # libdualbasis.a, examples/closed_loop, examples/testbed
make test       # compile and run tests/test_dualbasis
make clean
```

`make test` checks the mesh eigenvalue formulas against the Jacobi solver, the Fiedler cut of a barbell, the particle filter, the phantom congestion flag, and the Chapter V test-bed numbers: three control nodes in the order Chicago, Salt Lake City, Houston, with the scores above, and a minimum vertex cover of size 8.

Run the examples with:

```sh
./examples/testbed
./examples/closed_loop
```

Link your own program with `-Iinclude -L. -ldualbasis -lm`.

## Conventions

**Spectrum storage.** Eigenvalues are ascending. `V[node * n + k]` is node `node` on eigenvalue `k`. Column `k` is the eigencentrality vector. Row `node` is the nodal vector. Each eigenvector is signed so that its largest component is positive. For a symmetric Laplacian the zero eigenvector is then the positive constant vector.

**Link weight and mesh parameter `u`.** `db_link_weight(rate, capacity)` is one directed factor of equation (3.24) with ψ = 1, clamped to `[0, 1]`. `db_link_weight_324` is the full product of both directions. In the mesh closed forms, `u` is how far a unit weight has been reduced, so the Laplacian weight of that edge is `1 - u`. Appendix A shows that a node hanging off a large mesh by two such edges has algebraic connectivity approaching `2 - 2u`.

**Flow weights.** `db_graph_set_flow_weights` divides each edge’s flow count by the busiest edge. An edge with a count of zero is set to `DB_NOMINAL_FLOW_WEIGHT` (0.05), matching Chapter VI. A zero in the adjacency matrix would mean the cable is gone.

**Memory.** Pass a zeroed struct, or a struct previously returned by the same function, into every init or compute call. `db_graph_init` on a live graph frees it first. Free with `db_graph_free`, `db_spectrum_free`, `db_control_nodes_free`, `db_cover_free`, or `db_pf_free` before you zero a struct by hand. Graphs are not safe to copy by assignment.

**Size.** The eigensolver is a dense Jacobi method, which is the right tool for the networks in the dissertation and a poor one for thousands of nodes. `DB_N_MAX` is 256. The exact vertex-cover search is budgeted; if it stops early, `db_cover.exact` is 0 and the returned set is a cover that may be larger than the minimum.

**Disconnected graphs.** `db_fiedler_partition` returns `DB_ERR_SINGULAR` when the algebraic connectivity is numerically zero. Use `db_connected_components` for reachability. A numeric eigensolver returns some orthonormal basis of the kernel, not the indicator vectors of each component, so component membership is read from the edges.

## An Example

Build a graph, compute the spectrum, and read off the control nodes:

```c
db_graph g;
db_spectrum s;
db_control_set ctrl;
memset(&g, 0, sizeof g);
memset(&s, 0, sizeof s);
memset(&ctrl, 0, sizeof ctrl);

db_graph_testbed(&g);
db_spectrum_from_graph(&s, &g);
db_control_nodes(&s, 25.0, 0, &ctrl);
/* ctrl.nodes[0] is Chicago on the unweighted test bed. */

db_control_nodes_free(&ctrl);
db_spectrum_free(&s);
db_graph_free(&g);
```

The tolerance `25` degrees is the gap in the test-bed narrative. An angle about 14° off orthogonal was kept. An angle about 28° off was rejected, which is what drops Sunnyvale when a fourth leading eigenvector is added.

To weigh a live link, pass both directions to `db_link_weight_324`. To recompute control nodes from the flow table, call `db_graph_set_flow_weights` and then `db_spectrum_from_graph` again. To estimate rates, create a `db_pf`, set `sigma_process` and `sigma_meas`, and on each one-second poll call `db_pf_predict_flows` with the per-link flow counts and then `db_pf_update` with the measured rates. `db_phantom_eval` reports whether a physical node has taken the Fiedler vector from the phantom.

## Further reading

Parker, T. C. *Spectral Graph Theory Analysis of Software-Defined Networks to Improve Performance and Security.* Ph.D. dissertation, Naval Postgraduate School, Monterey, California, September 2015.
See this directory for the full PDF.

The dual-basis idea and the phantom node are also in Parker’s papers with Johnson, Tummala, McEachen, and Scrofani (2014 and 2015), and in Jamie L. Johnson’s 2014 thesis, *Software Defined Network Monitoring Scheme Using Spectral Graph Theory and Phantom Nodes*. The load-balance inequalities are the traffic-engineering formulation of Agarwal, Kodialam, and Lakshman (INFOCOM 2013). The particle filter is the SIR filter of Arulampalam, Maskell, Gordon, and Clapp (IEEE Transactions on Signal Processing, 2002).
