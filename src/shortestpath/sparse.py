#!/usr/bin/env python3
"""Numerical, genuinely sparse prototype of the manuscript's generic graph.

Only the manuscript was used to design this implementation.  This module does
not import the reference checker or any of the earlier research programs.

``solve(lines, S, T)`` accepts roads (a, b, c), meaning a*x+b*y=c, and returns a
dictionary containing distance, path, path_roads, graph_size, and counters.
Road identifiers in path_roads index the supplied lines.  Points in path include
every graph vertex traversed, so consecutive collinear pieces are retained.

This is NOT an exact-arithmetic implementation, a symbolic perturbation
implementation, or independent evidence that the proposed theorem is true.
SciPy/Qhull supplies the two convex hulls; its internal operation counts and
worst-case running time are not certified here.  Genericity is an input
assumption.  Linear or O(N log N) checks reject near-parallel input roads,
multiple terminal incidences, nonsimplicial separator hull faces, and several
other degeneracies encountered by the sparse construction.  They do not
exhaustively certify all O(N^3) concurrency or O(N^4) coplanarity predicates.
No jitter, numerical perturbation, pairwise arrangement construction, or
fallback to a dense graph is used.

Halfplane intersection uses a polar-dual 2D hull.  Each separator is clipped in
O(log |P|) projections, using ordered outward edge normals followed by two
binary searches along monotone vertex chains.  Only separator-hull edges are
intersected; interval membership costs O(1) per candidate.  Each retained point
has at most two road incidences.  Incidences are sorted per road and Dijkstra
runs on the resulting sparse graph.  Counters measure the explicit Python
construction, including actual comparisons in the instrumented sorts and
binary searches; Qhull work is deliberately reported as uncounted.
"""

from __future__ import annotations

import argparse
from collections import Counter
from functools import cmp_to_key
import heapq
import itertools
import json
import math
from typing import Iterable, Sequence

import numpy as np
from scipy.spatial import ConvexHull, QhullError


DEFAULT_TOLERANCE = 2.0e-12
_EPS = np.finfo(float).eps


class NumericalDegeneracyError(ValueError):
    """The numerical generic algorithm declined an ambiguous/degenerate input."""

    def __init__(self, message: str, counters: Counter | None = None):
        super().__init__(message)
        self.counters = dict(counters or {})


def _cross(a: np.ndarray, b: np.ndarray) -> float:
    return float(a[0] * b[1] - a[1] * b[0])


def _counted_sort(items, key, counters: Counter, name: str):
    """Count actual comparisons, rather than labelling N log N as operations."""
    keyed = [(key(item), item) for item in items]

    def compare(x, y):
        counters[name] += 1
        return int(x[0] > y[0]) - int(x[0] < y[0])

    return [item for _, item in sorted(keyed, key=cmp_to_key(compare))]


def _intersection(n, h, i: int, j: int, tol: float, counters: Counter):
    counters["line_intersection_calls"] += 1
    determinant = _cross(n[i], n[j])
    if abs(determinant) <= tol:
        raise NumericalDegeneracyError(
            f"Numerically parallel roads in requested intersection ({i}, {j}).",
            counters,
        )
    x = np.array(
        [(h[i] * n[j, 1] - n[i, 1] * h[j]) / determinant,
         (n[i, 0] * h[j] - h[i] * n[j, 0]) / determinant],
        dtype=float,
    )
    if not np.all(np.isfinite(x)):
        raise NumericalDegeneracyError("Nonfinite line intersection.", counters)
    return x


def _error_scale(tol: float, *values: float) -> float:
    return tol * (1.0 + sum(abs(float(x)) for x in values))


class _ConvexPolygon:
    """CCW vertices, with boundary_roads[i] on vertex i -> vertex i+1."""

    def __init__(self, vertices, boundary_roads, normals, offsets, tol, counters):
        self.vertices = np.asarray(vertices)
        self.boundary_roads = list(boundary_roads)
        self.normals = normals
        self.offsets = offsets
        self.tol = tol
        self.counters = counters
        self.size = len(vertices)
        angles = [math.atan2(normals[i, 1], normals[i, 0]) % math.tau
                  for i in boundary_roads]
        # Polar convexity places the edge normals in cyclic angular order.
        # Rotate that order in linear time; do not sort polygon vertices.
        start = min(range(self.size), key=angles.__getitem__)
        self.angle_edges = [(start + k) % self.size for k in range(self.size)]
        self.angles = [angles[i] for i in self.angle_edges]
        counters["polygon_preprocess_items"] += self.size
        for i in range(1, self.size):
            if self.angles[i] <= self.angles[i - 1]:
                raise NumericalDegeneracyError(
                    "Dual hull did not give strictly ordered outward normals.",
                    counters,
                )

    def _maximum_vertex(self, direction) -> int:
        """Support query by binary search in outward-normal angle order."""
        self.counters["clip_support_queries"] += 1
        angle = math.atan2(direction[1], direction[0]) % math.tau
        lo, hi = 0, self.size
        while lo < hi:
            self.counters["clip_support_comparisons"] += 1
            mid = (lo + hi) // 2
            if self.angles[mid] < angle:
                lo = mid + 1
            else:
                hi = mid
        return self.angle_edges[lo % self.size]

    def _project(self, i: int, direction) -> float:
        self.counters["clip_vertex_projections"] += 1
        return float(np.dot(direction, self.vertices[i]))

    def clip(self, road: int):
        """Return (point, boundary road, tangent parameter) for both ports."""
        self.counters["clip_queries"] += 1
        normal, offset = self.normals[road], self.offsets[road]
        tangent = np.array([-normal[1], normal[0]])
        imin = self._maximum_vertex(-normal)
        imax = self._maximum_vertex(normal)
        fmin, fmax = self._project(imin, normal), self._project(imax, normal)
        err = _error_scale(self.tol, offset, fmin, fmax)
        if not fmin + err < offset < fmax - err:
            raise NumericalDegeneracyError(
                "Separator does not cross polygon interior with a safe margin.",
                self.counters,
            )

        ports = []
        for step in (1, -1):
            lo, hi = 0, ((imax - imin) * step) % self.size
            if hi == 0:
                raise NumericalDegeneracyError(
                    "Polygon support vertices collapsed.", self.counters)
            while hi - lo > 1:
                self.counters["clip_chain_comparisons"] += 1
                mid = (lo + hi) // 2
                vertex = (imin + step * mid) % self.size
                value = self._project(vertex, normal)
                if abs(value - offset) <= _error_scale(
                        self.tol, offset, np.linalg.norm(self.vertices[vertex])):
                    raise NumericalDegeneracyError(
                        "Separator passes through or too near a polygon vertex.",
                        self.counters,
                    )
                if value < offset:
                    lo = mid
                else:
                    hi = mid
            a = (imin + step * lo) % self.size
            b = (imin + step * hi) % self.size
            edge = a if step == 1 else b
            boundary_road = self.boundary_roads[edge]
            # Checking the two final endpoints also catches a hit found without
            # evaluating that vertex during the binary search.
            for endpoint in (a, b):
                value = self._project(endpoint, normal)
                if abs(value - offset) <= _error_scale(
                        self.tol, offset, np.linalg.norm(self.vertices[endpoint])):
                    raise NumericalDegeneracyError(
                        "Separator port is at or too near a polygon vertex.",
                        self.counters,
                    )
            point = _intersection(self.normals, self.offsets, road,
                                  boundary_road, self.tol, self.counters)
            ports.append((point, boundary_road, float(np.dot(tangent, point))))
        ports.sort(key=lambda port: port[2])  # Exactly two entries.
        if ports[1][2] - ports[0][2] <= _error_scale(
                self.tol, ports[0][2], ports[1][2]):
            raise NumericalDegeneracyError("Collapsed clipping interval.",
                                           self.counters)
        return ports


def _halfplane_polygon(n, h, exterior, midpoint, tol, counters):
    """Bounded halfplane intersection via polarity about an interior point."""
    ids = list(exterior)
    slack = h[ids] - n[ids] @ midpoint
    counters["halfplane_constraints"] = len(ids)
    for k, road in enumerate(ids):
        if slack[k] <= _error_scale(tol, h[road]):
            raise NumericalDegeneracyError(
                "Halfplane midpoint is not safely in the strict interior.",
                counters,
            )
    dual = n[ids] / slack[:, None]
    scale = float(np.max(np.linalg.norm(dual, axis=1)))
    dual /= scale  # Uniform scaling preserves both the hull and its origin.
    counters["halfplane_dual_hull_calls"] += 1
    counters["halfplane_dual_hull_input_points"] = len(ids)
    try:
        hull = ConvexHull(dual, qhull_options="Qc")
    except QhullError as exc:
        raise NumericalDegeneracyError(
            "Qhull could not construct the polar halfplane hull.", counters
        ) from exc
    if len(hull.coplanar):
        raise NumericalDegeneracyError(
            "Coincident/redundant-tight halfplanes or a boundary concurrency "
            "were reported by Qhull.", counters,
        )
    if np.any(hull.equations[:, -1] >= -tol):
        raise NumericalDegeneracyError(
            "Polar hull origin margin is too small (ill-conditioned box/P).",
            counters,
        )
    boundary = [ids[int(k)] for k in hull.vertices]
    count = len(boundary)
    counters["polygon_vertices"] = count
    vertices = [_intersection(n, h, boundary[i - 1], boundary[i], tol, counters)
                for i in range(count)]
    for i in range(count):
        edge = vertices[(i + 1) % count] - vertices[i]
        if np.linalg.norm(edge) <= _error_scale(tol, *vertices[i]):
            raise NumericalDegeneracyError("A boundary edge collapsed.", counters)
        # J times the outward normal is the CCW boundary direction.
        tangent = np.array([-n[boundary[i], 1], n[boundary[i], 0]])
        if float(np.dot(edge, tangent)) <= 0:
            raise NumericalDegeneracyError("Invalid polygon orientation.", counters)
    return _ConvexPolygon(vertices, boundary, n, h, tol, counters)


def _separator_pairs(n, h, separators, tol, counters):
    m = len(separators)
    counters["separator_hull_input_points"] = m
    if m <= 3:
        counters["small_separator_pair_cases"] += 1
        # The manuscript explicitly retains all pairs in these constant cases.
        return list(itertools.combinations(separators, 2))
    lifts = np.column_stack((n[separators], h[separators]))
    counters["separator_hull_calls"] += 1
    try:
        hull = ConvexHull(lifts, qhull_options="Qc")
    except QhullError as exc:
        raise NumericalDegeneracyError(
            "Separator lifts are coplanar/ill-conditioned for Qhull.", counters
        ) from exc
    counters["separator_hull_facets"] = len(hull.simplices)
    if len(hull.vertices) != m or len(hull.coplanar):
        raise NumericalDegeneracyError(
            "Qhull lost an expected unit-circle extreme lift or found coplanarity.",
            counters,
        )
    for facet, neighbours in enumerate(hull.neighbors):
        equation = hull.equations[facet]
        if abs(float(equation[-1])) <= tol:
            raise NumericalDegeneracyError(
                "A separator hull facet has three concurrent/near-concurrent roads.",
                counters,
            )
        for neighbour in neighbours:
            if neighbour < facet:
                continue
            counters["hull_adjacent_facet_checks"] += 1
            other = hull.equations[neighbour]
            if (np.linalg.norm(equation[:3] - other[:3]) <= 16 * tol
                    and abs(equation[-1] - other[-1]) <= 16 * tol):
                raise NumericalDegeneracyError(
                    "Coplanar/near-coplanar adjacent separator hull facets; "
                    "triangulation is not symbolic perturbation.", counters,
                )
    pairs = set()
    for simplex in hull.simplices:
        for i, j in ((0, 1), (1, 2), (2, 0)):
            a, b = separators[int(simplex[i])], separators[int(simplex[j])]
            pairs.add((min(a, b), max(a, b)))
    if len(pairs) > 3 * m - 6:
        raise NumericalDegeneracyError("Unexpected nonplanar hull edge count.",
                                       counters)
    return _counted_sort(pairs, lambda pair: pair, counters,
                         "hull_edge_sort_comparisons")


def _result(distance, path, path_roads, status, counters, vertices=0, edges=0,
            incidences=0, extra=None):
    result = {
        "distance": float(distance),
        "path": [tuple(map(float, point)) for point in path],
        "path_roads": list(map(int, path_roads)),
        "status": status,
        "graph_size": {"vertices": int(vertices), "edges": int(edges),
                       "incidences": int(incidences)},
        "counters": {key: int(value) for key, value in sorted(counters.items())},
        "certified": False,
        "arithmetic": "float64; unjoggled SciPy/Qhull hulls",
        "genericity": "assumed, with partial numerical degeneracy detection",
        "qhull_internal_operations": "not instrumented or bounded by this prototype",
    }
    if extra:
        result.update(extra)
    return result


def solve(lines: Iterable[Sequence[float]], S: Sequence[float],
          T: Sequence[float], *, tolerance: float = DEFAULT_TOLERANCE):
    """Build the proposed sparse generic graph and return its shortest path.

    ``tolerance`` is a numerical rejection threshold in coordinates where
    S=(0,0), T=(1,0).  Incidence tests scale it by magnitudes.  Terminal-road
    offsets accepted within this tolerance are snapped to the terminal; the
    greatest such adjustment is returned as terminal_offset_adjustment.
    Decrease the threshold only with awareness that this is not certification.

    Raises ValueError for invalid inputs, and NumericalDegeneracyError when an
    encountered event cannot safely be handled by this generic prototype.
    The elementary shared-road case is handled.  All-parallel data are rejected:
    float64 conversion may have collapsed distinct, nearly parallel directions.
    """
    counters = Counter()
    arr = np.asarray(list(lines), dtype=float)
    source, target = np.asarray(S, dtype=float), np.asarray(T, dtype=float)
    if arr.ndim != 2 or arr.shape[1:] != (3,) or len(arr) == 0:
        raise ValueError("lines must be a nonempty sequence of (a,b,c) triples")
    if source.shape != (2,) or target.shape != (2,):
        raise ValueError("S and T must be two-dimensional points")
    if not all(np.all(np.isfinite(x)) for x in (arr, source, target)):
        raise ValueError("All coefficients and coordinates must be finite")
    if not math.isfinite(tolerance) or not 32 * _EPS <= tolerance < 1e-3:
        raise ValueError("tolerance must be finite, >=32 machine eps, and <1e-3")
    tol = float(tolerance)
    N = len(arr)
    counters["input_roads"] = N
    lengths = np.hypot(arr[:, 0], arr[:, 1])
    if np.any(lengths == 0) or not np.all(np.isfinite(lengths)):
        raise ValueError("Every road must have a finite nonzero normal")
    n_original = arr[:, :2] / lengths[:, None]
    h_original = arr[:, 2] / lengths
    if not np.all(np.isfinite(h_original)):
        raise ValueError("Normalized road offsets must remain finite")
    counters["normalizations"] = N
    delta = target - source
    coordinate_scale = float(np.hypot(delta[0], delta[1]))
    if coordinate_scale == 0:
        residual = n_original @ source - h_original
        allowed = tol * (1 + np.abs(h_original) + np.linalg.norm(source))
        if not np.any(np.abs(residual) <= allowed):
            raise ValueError("The common terminal is not on any input road")
        return _result(0, [source], [], "direct", counters, vertices=1)
    if not math.isfinite(coordinate_scale):
        raise ValueError("Terminal separation overflowed")
    ex = delta / coordinate_scale
    ey = np.array([-ex[1], ex[0]])
    basis = np.column_stack((ex, ey))
    n = n_original @ basis
    h = (h_original - n_original @ source) / coordinate_scale
    rounding = 64 * _EPS * (np.abs(h_original)
                           + np.abs(n_original) @ np.abs(source)) / coordinate_scale
    if np.any(rounding > tol * (1 + np.abs(h))):
        raise NumericalDegeneracyError(
            "Translation/normalization loses too much precision; rescale input.",
            counters,
        )
    membership_tol = tol * (1 + np.abs(h) + np.abs(n[:, 0]))
    at_source = np.abs(h) <= membership_tol
    at_target = np.abs(n[:, 0] - h) <= membership_tol
    source_roads, target_roads = np.flatnonzero(at_source), np.flatnonzero(at_target)
    counters["terminal_incidence_tests"] = 2 * N
    if not len(source_roads) or not len(target_roads):
        raise ValueError("Each terminal must lie on the union of the input roads")
    shared = np.flatnonzero(at_source & at_target)
    if len(shared):
        # A tolerance-only shared-road shortcut could even connect two
        # disconnected, extremely close parallel roads.  Require the original
        # floating equations to report both incidences exactly; ambiguous cases
        # are rejected.  Information already lost before this call remains
        # unrecoverable, which is one reason this result is not certified.
        exact_shared = [int(i) for i in shared
                        if float(np.dot(arr[i, :2], source)) == arr[i, 2]
                        and float(np.dot(arr[i, :2], target)) == arr[i, 2]]
        if not exact_shared:
            raise NumericalDegeneracyError(
                "A road nearly contains both terminals; the direct-path "
                "shortcut is numerically ambiguous.", counters,
            )
        return _result(coordinate_scale, [source, target], [exact_shared[0]],
                       "direct", counters, vertices=2, edges=1, incidences=2)
    if len(source_roads) != 1 or len(target_roads) != 1:
        raise NumericalDegeneracyError(
            "The generic prototype requires exactly one road at each terminal.",
            counters,
        )
    q, t = int(source_roads[0]), int(target_roads[0])
    adjustment = max(abs(float(h[q])), abs(float(h[t] - n[t, 0])))
    h[q], h[t] = 0.0, n[t, 0]
    # Canonicalize unoriented directions for an O(N log N) parallelism check.
    reverse = (n[:, 1] < 0) | ((n[:, 1] == 0) & (n[:, 0] < 0))
    n[reverse] *= -1
    h[reverse] *= -1
    angles = np.arctan2(n[:, 1], n[:, 0])
    ordered = _counted_sort(range(N), lambda i: float(angles[i]), counters,
                            "direction_sort_comparisons")
    parallel_pairs = []
    for k in range(N):
        a, b = ordered[k - 1], ordered[k]
        counters["adjacent_direction_checks"] += 1
        if abs(_cross(n[a], n[b])) <= tol:
            parallel_pairs.append((a, b))
    if parallel_pairs:
        # Even exact equality here can be a float64 conversion artifact.  The
        # numerical prototype must not turn a very long finite path into an
        # assertion of disconnection.
        if np.all(n == n[0]):
            raise NumericalDegeneracyError(
                "All normalized roads are parallel, possibly after float64 "
                "collapse; disconnectedness is not certified.", counters,
            )
        raise NumericalDegeneracyError(
            "Parallel/near-parallel input roads require a nongeneric implementation.",
            counters,
        )

    # The unique terminal roads give a feasible route and the safe finite box.
    intersection = _intersection(n, h, q, t, tol, counters)
    U = float(np.linalg.norm(intersection)
              + np.linalg.norm(intersection - np.array([1.0, 0.0])))
    counters["feasible_route_intersections"] = 1
    if not math.isfinite(U) or U < 1 - 64 * tol:
        raise NumericalDegeneracyError("Ill-conditioned feasible-route length.", counters)
    box_radius = 3.0 * U
    # Orient separators S->T and other roads toward their common halfplane.
    separators, exterior = [], []
    for i in range(N):
        ds, dt = -h[i], n[i, 0] - h[i]
        if i not in (q, t) and ((ds < 0 < dt) or (dt < 0 < ds)):
            if min(abs(float(ds)), abs(float(dt))) <= membership_tol[i]:
                raise NumericalDegeneracyError("Near-terminal separator.", counters)
            if ds > 0:
                n[i], h[i] = -n[i], -h[i]
            separators.append(i)
        else:
            if ds + dt > 0:
                n[i], h[i] = -n[i], -h[i]
            exterior.append(i)
    counters["separator_roads"] = len(separators)
    counters["nonseparator_roads"] = len(exterior)
    box_normals = np.array([[1., 0.], [0., 1.], [-1., 0.], [0., -1.]])
    n = np.vstack((n, box_normals))
    h = np.concatenate((h, np.full(4, box_radius)))
    exterior.extend(range(N, N + 4))
    polygon = _halfplane_polygon(n, h, exterior, np.array([.5, 0.]), tol, counters)
    active = set(polygon.boundary_roads)
    if q not in active or t not in active:
        raise NumericalDegeneracyError("Terminal road disappeared from P boundary.",
                                       counters)
    pairs = _separator_pairs(n, h, separators, tol, counters)
    counters["hull_pair_candidates"] = len(pairs)

    points = []
    incidence = [[] for _ in range(N + 4)]

    def add_point(point, roads):
        vertex = len(points)
        points.append(np.asarray(point, dtype=float))
        for road in roads:
            tangent = np.array([-n[road, 1], n[road, 0]])
            incidence[road].append((float(np.dot(tangent, point)), vertex))
            counters["retained_point_incidences"] += 1
        return vertex

    source_vertex = add_point(np.array([0., 0.]), [q])
    target_vertex = add_point(np.array([1., 0.]), [t])
    for i, point in enumerate(polygon.vertices):
        add_point(point, [polygon.boundary_roads[i - 1], polygon.boundary_roads[i]])
    intervals = {}
    for road in separators:
        ports = polygon.clip(road)
        intervals[road] = (ports[0][2], ports[1][2])
        for point, boundary, parameter in ports:
            add_point(point, [road, boundary])
        counters["retained_ports"] += 2
    for a, b in pairs:
        point = _intersection(n, h, a, b, tol, counters)
        tangent = np.array([-n[a, 1], n[a, 0]])
        parameter = float(np.dot(tangent, point))
        lo, hi = intervals[a]
        counters["hull_interval_tests"] += 1
        err = _error_scale(tol, parameter, lo, hi)
        if abs(parameter - lo) <= err or abs(parameter - hi) <= err:
            raise NumericalDegeneracyError(
                "A hull intersection is at/near a polygon boundary contact.", counters)
        if lo < parameter < hi:
            # A constant-cost cross-check on the other road detects numerical
            # inconsistency without checking against all polygon halfplanes.
            other_parameter = float(np.dot([-n[b, 1], n[b, 0]], point))
            other_lo, other_hi = intervals[b]
            if not other_lo < other_parameter < other_hi:
                raise NumericalDegeneracyError(
                    "Inconsistent clipped-interval membership at a hull vertex.", counters)
            add_point(point, [a, b])
            counters["retained_hull_intersections"] += 1
        else:
            counters["discarded_hull_intersections"] += 1

    adjacency = [[] for _ in points]
    edge_count = 0
    for road, occurrences in enumerate(incidence):
        if not occurrences:
            continue
        counters["roads_with_incidences"] += 1
        counters["incidence_sort_items"] += len(occurrences)
        ordered_occurrences = _counted_sort(
            occurrences, lambda item: item[0], counters, "incidence_sort_comparisons")
        for (ta, a), (tb, b) in zip(ordered_occurrences, ordered_occurrences[1:]):
            if tb - ta <= _error_scale(tol, ta, tb):
                raise NumericalDegeneracyError(
                    f"Concurrent/near-coincident retained vertices on road {road}.",
                    counters,
                )
            weight = float(np.linalg.norm(points[b] - points[a]))
            adjacency[a].append((b, weight, road))
            adjacency[b].append((a, weight, road))
            edge_count += 1
    counters["graph_undirected_edges"] = edge_count
    counters["graph_vertices"] = len(points)

    distances = [math.inf] * len(points)
    predecessors = [None] * len(points)
    distances[source_vertex] = 0.0
    queue = [(0.0, source_vertex)]
    counters["dijkstra_heap_pushes"] += 1
    while queue:
        distance, a = heapq.heappop(queue)
        counters["dijkstra_heap_pops"] += 1
        if distance != distances[a]:
            counters["dijkstra_stale_pops"] += 1
            continue
        counters["dijkstra_settled_vertices"] += 1
        if a == target_vertex:
            break
        for b, weight, road in adjacency[a]:
            counters["dijkstra_edge_relaxations"] += 1
            candidate = distance + weight
            if candidate < distances[b]:
                distances[b] = candidate
                predecessors[b] = (a, road)
                heapq.heappush(queue, (candidate, b))
                counters["dijkstra_heap_pushes"] += 1
    if not math.isfinite(distances[target_vertex]):
        raise NumericalDegeneracyError(
            "Sparse graph disconnected despite a finite feasible route.", counters)
    if distances[target_vertex] > U + _error_scale(tol * 64, U):
        raise NumericalDegeneracyError(
            "Sparse distance exceeds the explicit feasible-route bound.", counters)
    path_vertices, path_roads = [target_vertex], []
    current = target_vertex
    while current != source_vertex:
        previous, road = predecessors[current]
        path_roads.append(road)
        path_vertices.append(previous)
        current = previous
    path_vertices.reverse()
    path_roads.reverse()
    if any(road >= N for road in path_roads):
        raise NumericalDegeneracyError(
            "Shortest graph path reached an auxiliary road despite the U bound.",
            counters,
        )
    path = [source + coordinate_scale * (basis @ points[v]) for v in path_vertices]
    # Preserve the exact supplied terminal arrays in the reported path.
    path[0], path[-1] = source, target
    total_incidence = int(counters["retained_point_incidences"])
    return _result(
        distances[target_vertex] * coordinate_scale, path, path_roads,
        "ok", counters, len(points), edge_count, total_incidence,
        {"feasible_route_length": U * coordinate_scale,
         "box_half_side": box_radius * coordinate_scale,
         "terminal_offset_adjustment": adjustment * coordinate_scale,
         "tolerance": tol},
    )


def random_example(size: int, seed: int = 1):
    """Generic random mixture, with S=(0,0), T=(1,0), for demonstrations."""
    if size < 2:
        raise ValueError("size must be at least two")
    rng = np.random.default_rng(seed)
    # These two lines meet at (.5,.75), giving a uniformly bounded box.
    lines = [(1.5, -1., 0.), (1.5, 1., 1.5)]
    for _ in range(size - 2):
        angle = rng.uniform(-1.45, 1.45)
        normal = (math.cos(angle), math.sin(angle))
        if rng.random() < .7:
            offset = normal[0] * rng.uniform(.04, .96)
        else:
            offset = normal[0] + rng.uniform(.04, 1.5)
            if rng.random() < .5:
                offset = -rng.uniform(.04, 1.5)
        lines.append((*normal, offset))
    return lines, (0., 0.), (1., 0.)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--size", type=int, default=24)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--scaling", action="store_true",
                        help="print sparse graph sizes and explicit operation counts")
    parser.add_argument("--input", help="JSON with keys lines, S, T")
    args = parser.parse_args()
    if args.scaling:
        rows = []
        for size in (16, 64, 256, 1024, 4096):
            roads, source, target = random_example(size, args.seed)
            result = solve(roads, source, target)
            c = result["counters"]
            rows.append({"N": size, "C": c["separator_roads"],
                         **result["graph_size"],
                         "hull_pairs": c["hull_pair_candidates"],
                         "intersections": c["line_intersection_calls"],
                         "clip_projections": c.get("clip_vertex_projections", 0),
                         "sort_comparisons": c.get("direction_sort_comparisons", 0)
                         + c.get("hull_edge_sort_comparisons", 0)
                         + c.get("incidence_sort_comparisons", 0)})
        print(json.dumps({"qhull_operations": "not counted", "rows": rows}, indent=2))
    else:
        if args.input:
            with open(args.input, encoding="utf-8") as stream:
                data = json.load(stream)
            lines, source, target = data["lines"], data["S"], data["T"]
        else:
            lines, source, target = random_example(args.size, args.seed)
        print(json.dumps(solve(lines, source, target), indent=2))


if __name__ == "__main__":
    main()
