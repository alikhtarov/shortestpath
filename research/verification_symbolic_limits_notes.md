# Exact symbolic-limit graph audit

Written from `line_arrangement_hull_proof.tex` alone, without reading earlier
research helpers or reviews. The audit is an independent, deliberately slow
small-instance implementation. No counterexample was found in the cases below.

## Reproduction

```sh
python research/verification_symbolic_limits.py
```

The default seed is `20261009`. Results, exact distances, chosen terminal road
identifiers, all attempted rotation and offset rates, genericity failures, and
per-case counts are saved in `verification_symbolic_limits_results.json`.
The completed default run took approximately 9.9 seconds on this environment.
Use `--case NAME` for one named case, `--base-only` to omit transformed copies,
or `--seed INTEGER` for a different set of verified perturbation directions.

## What the implementation does

Every original road has a rational unit normal. Coincident roads are identified
before building either graph. The original full arrangement is built directly
from rational coordinate intersections; concurrent vertices are merged by their
coordinates, and every line's consecutive vertices are connected. Its edge
lengths use exact integer square roots of rational squared distances. Dijkstra
on this full graph supplies the baseline.

The symbolic construction has separate geometry routines. For fixed positive
integer rates `c_i,e_i`, it uses

\[
 A_i=a_i(1-c_i^2\varepsilon^2)-2b_ic_i\varepsilon,\quad
 B_i=b_i(1-c_i^2\varepsilon^2)+2a_ic_i\varepsilon,
\]
\[
 D_i=1+c_i^2\varepsilon^2,\qquad
 C_i=(h_i+e_i\varepsilon)D_i.
\]

Polynomials are coefficient arrays of Python `Fraction` objects. Their sign is
the sign of their **first nonzero coefficient**. There is no finite-epsilon
substitution, floating-point geometric predicate, numerical hull, or numerical
distance comparison. Timing is the only reported floating-point quantity.

The projected terminals and pair intersections have homogeneous polynomial
coordinates. Classification, polygon clipping, hull-facet orientation, and
incidence order are decided symbolically. Denominators are sign-normalized;
side and ordering predicates are polynomial comparisons after cross
multiplication.

Each accepted direction passes every pair-parallelism test, every triple-
concurrency test, every additional terminal-incidence test, and every signed
four-lift coplanarity test over the augmented road set. There are eight sign
patterns per distinct quartet: fixing its first sign loses nothing, because
reversing all four lifts changes the determinant's sign but not its vanishing.
The determinant is evaluated by its four last-column cofactors, so all eight
tests remain exact. Genericity is checked, not presumed from distinct rates.

A feasible original route gives a finite bound `U`. Four auxiliary roads are
the sides of the square centered at the original source with half-side `3U`;
they are perturbed along with the input. The polygon is enumerated by checking
all pairs against all exterior halfplanes. Separator hull facets are enumerated
by exact four-lift determinant signs. Only hull-edge separator crossings and
boundary contacts permit interchange. Incidences are sorted by symbolic line
parameter before any limit is taken.

Every pair of originally parallel distinct roads is checked to lie outside the
symbolic polygon, including pairs that would not be selected by the hull.
All retained intersection coordinates are then recomputed from the original
equations. The labeled topology is preserved, including distinct vertices that
now coincide and zero-length edges. Final edge weights use the original
rational unit tangent, with an assertion that the squared weight equals the
original squared Euclidean distance. The full arrangement and limiting graph
share the elementary Dijkstra routine but no geometric construction routines.

## Results

All **38 exact distance comparisons passed**: **36 symbolic-limit comparisons**
and two elementary cases. Cases had at most eight distinct original roads,
twelve roads after the distant box was added, and six symbolic separators.

| Family | Comparisons |
|---|---:|
| Parallel copies | 2 |
| Multiple concurrency | 4 |
| Terminal incidence bundles | 18 |
| Coplanar lifts / tangent lines | 6 |
| Coincident duplicate roads | 2 |
| Shortest-path ties | 4 |
| Shared terminal road / disconnected parallel roads | 2 |

Each non-elementary base geometry also has a rationally rotated, scaled,
translated, terminal-reversed copy. The triple-terminal-incidence geometry is
tested with **all nine choices** of designated source and target roads, before
and after the transformation. It therefore checks the proposed attachment
through an arbitrary chosen terminal road, rather than only one convenient
choice.

The accepted directions passed the following exact genericity checks:

| Predicate family | Checks |
|---|---:|
| Pair parallelism | 1,874 |
| Extra terminal incidence | 696 |
| Triple concurrency | 5,530 |
| Signed four-lift coplanarity | 87,856 |

One intentionally invalid first direction gave every road the same rotation
and offset rates. It was rejected with sixteen vanishing parallelism
polynomials. The subsequent sampled direction passed. No additional retries
were needed. Including the rejected attempt gives 1,919 pair-parallelism tests
and 714 additional-terminal-incidence tests; triple and quartet counts are
unchanged because rejection occurred before those stages.

The accepted constructions exercised:

| Event or graph count | Total |
|---|---:|
| Original/symbolic separator-classification changes | 39 |
| Separator pairs omitted by the perturbed hull | 17 |
| Sparse labeled vertices | 579 |
| Sparse edges | 813 |
| Zero-length limiting edges | 158 |
| Excess labels sharing a limiting coordinate | 127 |
| Originally parallel pairs excluded from the polygon | 328 |
| Pair clipping tests | 1,874 |
| Symbolic incidence-order comparisons | 1,487 |
| Hull-facet determinant lookups | 368 |

Thus the passing comparisons are not confined to nondegenerate or complete-
separator-graph cases. They exercise changes of separator class at terminals,
collapsing intersection labels, parallel intersections that escape to infinity,
and actual hull pair omissions.

## Limits of the evidence

This is a finite computational check, not a proof or a certified implementation.
The examples are deliberately structured and small; they do not constitute an
exhaustive search over arrangements. The audit found no failure of the limiting
graph construction on these examples and does not establish the generic hull
theorem, the continuity lemma, or the full proposed theorem.

The perturbation uses one variable with checked fixed rational rates. It does
**not** implement the draft's independent ordered infinitesimals, its constant-
cost multivariate predicate representation, or the optimized halfplane/hull
algorithms. For each accepted direction, nonzero univariate predicates justify
an eventual generic topology, but the code does not compute a numerical
stabilization radius. The bounded retry mechanism makes no claim that its
finite rate pool always contains a valid direction for arbitrary inputs.

The audit enumerates pairs, triples and signed quartets and clips against every
exterior halfplane. It makes no `O(N log N)` runtime or linear-size certification
claim. Rational unit normals make the final weights rational, so this also
does not test general exact comparisons of sums of radicals. The baseline is
independent at the geometric level, but its Fraction arithmetic and Dijkstra
engine are shared with the sparse comparison. Distances and topology counts
are recorded; shortest-path reconstructions are not part of this audit.
