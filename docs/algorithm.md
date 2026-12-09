# Construction guide

This is a map to the proposed proof, not a replacement for its hypotheses or arguments.

1. **Separate the lines by terminal position.** A cross line strictly separates S and T. Every other line selects a closed halfplane containing both terminals. Their intersection is the convex region P. A shortest path cannot leave and later return to the same available line, so it stays in P.
2. **Lift the cross lines.** Write each as n·x = h with unit normal n oriented from S toward T. Lift it to (n_x, n_y, h) in R³. Compute the convex hull K of these points.
3. **Keep selected switches.** Retain S and T, the vertices of P, each cross line's contacts with the boundary, and cross-line intersections inside P whose lifted pair is a hull edge. Geometric crossings at other points do not permit switching in this abstract graph.
4. **Join consecutive retained points on each road.** Weight edges by their Euclidean lengths and run Dijkstra.

The difficult claim is step 3. The generic hull theorem says every genuine cross-line turn of any shortest path is a hull edge. The proof uses an angular record dichotomy, a circle determined by all prior road contacts, prefix localization, and a shortcut excluding the first later secant of the circle. Contacts with unused lines and later exterior roads are included.

A 3D convex hull has linearly many edges. The other retained vertices also have linear complexity. This yields a linear-size abstract graph; it need not be a planar embedding because a drawn crossing need not be an interchange vertex.

## Degeneracies and the model

The proposed general algorithm removes duplicates, handles elementary connectivity cases, adds distant bounding roads, and consistently perturbs the augmented instance symbolically. The perturbed graph topology is retained while vertex coordinates and edge lengths are taken back to the original input. Originally parallel pairs cannot survive bounded clipping; collapsed labels and zero-length edges are retained.

The appendix specifies a deterministic Preparata–Hong hull construction with rational predicates on at most five perturbed road records, cleared degree at most 77, and an infinitesimal hierarchy base of 128. The construction and metric phases are separate: Dijkstra uses original lengths.

The theorem's model charges unit cost for exact real arithmetic, square roots, and comparisons of accumulated Euclidean lengths. It is not a bit-complexity result about comparing arbitrary sums of radicals.

## What the package implements

`shortestpath.solve` follows the generic sparse graph construction using float64 and SciPy/Qhull. It includes polar-dual halfplane intersection, logarithmic polygon clipping, and explicit operation counters. It does not implement the exact ordered-infinitesimal predicates or the deterministic PH hull. Qhull's internal work is not counted.

Its numerical rejection rules are conservative but incomplete. Use the exact small-instance audits to investigate candidate counterexamples, and use the manuscript for the universal argument.
