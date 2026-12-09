#!/usr/bin/env python3
"""Independent small-instance exact symbolic-limit audit.

This script was written from line_arrangement_hull_proof.tex alone.  It is
deliberately exhaustive, uses no numerical epsilon, and is not an O(N log N)
implementation.  Polynomial coefficients and all final distances are Fractions.
The accepted one-parameter perturbation is checked against every genericity
condition used here, including all sign choices of every distinct lift quartet.

Run: python research/verification_symbolic_limits.py --output-prefix PATH
"""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass, replace
from fractions import Fraction as F
from functools import cmp_to_key
from heapq import heappop, heappush
from itertools import combinations, product
from math import isqrt
from pathlib import Path
import json
import random
import time


# ---- Exact univariate polynomials. No evaluation at a real epsilon occurs. ----
Poly = tuple[F, ...]
ZERO: Poly = ()
ONE: Poly = (F(1),)


def ptrim(values) -> Poly:
    values = list(values)
    while values and values[-1] == 0:
        values.pop()
    return tuple(values)


def pc(value) -> Poly:
    value = F(value)
    return (value,) if value else ZERO


def padd(a: Poly, b: Poly) -> Poly:
    out = list(a if len(a) >= len(b) else b)
    short = b if len(a) >= len(b) else a
    for i, x in enumerate(short):
        out[i] += x
    return ptrim(out)


def pneg(a: Poly) -> Poly:
    return tuple(-x for x in a)


def psub(a: Poly, b: Poly) -> Poly:
    return padd(a, pneg(b))


def pscale(a: Poly, k) -> Poly:
    k = F(k)
    return ptrim(x * k for x in a) if k else ZERO


def pmul(a: Poly, b: Poly) -> Poly:
    if not a or not b:
        return ZERO
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return ptrim(out)


def psign(a: Poly) -> int:
    """Sign as epsilon -> 0+ is the FIRST nonzero coefficient's sign."""
    for x in a:
        if x:
            return 1 if x > 0 else -1
    return 0


def pdet3(rows) -> Poly:
    a, b, c = rows
    return padd(
        psub(pmul(a[0], psub(pmul(b[1], c[2]), pmul(b[2], c[1]))),
             pmul(a[1], psub(pmul(b[0], c[2]), pmul(b[2], c[0])))),
        pmul(a[2], psub(pmul(b[0], c[1]), pmul(b[1], c[0]))),
    )


@dataclass(frozen=True)
class Road:
    a: F
    b: F
    h: F


def road(a, b, h) -> Road:
    a, b, h = F(a), F(b), F(h)
    assert a * a + b * b == 1, (a, b)
    if a < 0 or (a == 0 and b < 0):
        a, b, h = -a, -b, -h
    return Road(a, b, h)


def unit(t) -> tuple[F, F]:
    t = F(t)
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def angled(t, h) -> Road:
    return road(*unit(t), h)


@dataclass(frozen=True)
class Instance:
    name: str
    family: str
    roads: tuple[Road, ...]
    source: tuple[F, F]
    target: tuple[F, F]
    bad_first_direction: bool = False
    terminal_choices: tuple[int, int] = (0, 0)


def instance(name, family, roads, source, target, bad_first=False, terminal_choices=(0, 0)):
    return Instance(name, family, tuple(roads), tuple(map(F, source)),
                    tuple(map(F, target)), bad_first, terminal_choices)


# ---- Independent original geometry: no polynomial/homogeneous routines. ----
def original_meeting(line1: Road, line2: Road):
    determinant = line1.a * line2.b - line2.a * line1.b
    if determinant == 0:
        return None
    x = (line1.h * line2.b - line2.h * line1.b) / determinant
    y = (line1.a * line2.h - line2.a * line1.h) / determinant
    return x, y


def original_on(point, line: Road) -> bool:
    return line.a * point[0] + line.b * point[1] == line.h


def original_length(p, q) -> F:
    squared = (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2
    numerator, denominator = isqrt(squared.numerator), isqrt(squared.denominator)
    assert numerator * numerator == squared.numerator
    assert denominator * denominator == squared.denominator
    return F(numerator, denominator)


def dijkstra(adjacency, start, finish):
    distances = {start: F(0)}
    queue = [(F(0), start)]
    while queue:
        distance, u = heappop(queue)
        if distance != distances[u]:
            continue
        if u == finish:
            return distance
        for v, length in adjacency[u]:
            trial = distance + length
            if v not in distances or trial < distances[v]:
                distances[v] = trial
                heappush(queue, (trial, v))
    return None


def full_original_arrangement(lines, source, target):
    """Merge concurrent ORIGINAL vertices by coordinates; connect every road."""
    points = {source, target}
    nonparallel_pairs = 0
    for first, second in combinations(lines, 2):
        crossing = original_meeting(first, second)
        if crossing is not None:
            nonparallel_pairs += 1
            points.add(crossing)
    ordered_points = sorted(points)
    numbers = {p: i for i, p in enumerate(ordered_points)}
    adjacency = [[] for _ in ordered_points]
    edge_count = 0
    for line in lines:
        incident = [p for p in ordered_points if original_on(p, line)]
        incident.sort(key=lambda p: -line.b * p[0] + line.a * p[1])
        for p, q in zip(incident, incident[1:]):
            u, v = numbers[p], numbers[q]
            length = original_length(p, q)
            adjacency[u].append((v, length))
            adjacency[v].append((u, length))
            edge_count += 1
    return dijkstra(adjacency, numbers[source], numbers[target]), {
        "baseline_vertices": len(points), "baseline_edges": edge_count,
        "baseline_nonparallel_pairs": nonparallel_pairs,
    }


def finite_route_bound(lines, source, target, q, t):
    crossing = original_meeting(lines[q], lines[t])
    if crossing is not None:
        return original_length(source, crossing) + original_length(crossing, target)
    for middle in lines:
        left = original_meeting(lines[q], middle)
        right = original_meeting(lines[t], middle)
        if left is not None and right is not None:
            return (original_length(source, left) + original_length(left, right)
                    + original_length(right, target))
    return None


# ---- Symbolic geometry, disjoint from the original arrangement builder. ----
@dataclass(frozen=True)
class SymbolicRoad:
    A: Poly
    B: Poly
    C: Poly
    D: Poly


@dataclass(frozen=True)
class SymbolicPoint:
    X: Poly
    Y: Poly
    W: Poly


def perturb(line: Road, rotation_rate: F, offset_rate: F) -> SymbolicRoad:
    c, e = F(rotation_rate), F(offset_rate)
    A = (line.a, -2 * line.b * c, -line.a * c * c)
    B = (line.b, 2 * line.a * c, -line.b * c * c)
    D = (F(1), F(0), c * c)
    C = pmul((line.h, e), D)
    out = SymbolicRoad(ptrim(A), ptrim(B), C, D)
    assert psub(padd(pmul(out.A, out.A), pmul(out.B, out.B)), pmul(D, D)) == ZERO
    return out


def projection(point, line: SymbolicRoad) -> SymbolicPoint:
    x, y = point
    displacement = psub(psub(line.C, pscale(line.A, x)), pscale(line.B, y))
    W = pmul(line.D, line.D)
    return SymbolicPoint(padd(pscale(W, x), pmul(displacement, line.A)),
                         padd(pscale(W, y), pmul(displacement, line.B)), W)


def intersection(first: SymbolicRoad, second: SymbolicRoad) -> SymbolicPoint:
    X = psub(pmul(first.C, second.B), pmul(first.B, second.C))
    Y = psub(pmul(first.A, second.C), pmul(first.C, second.A))
    W = psub(pmul(first.A, second.B), pmul(first.B, second.A))
    sign = psign(W)
    assert sign != 0
    if sign < 0:
        X, Y, W = pneg(X), pneg(Y), pneg(W)
    return SymbolicPoint(X, Y, W)


def side_polynomial(line: SymbolicRoad, point: SymbolicPoint) -> Poly:
    return psub(padd(pmul(line.A, point.X), pmul(line.B, point.Y)),
                pmul(line.C, point.W))


def side(line: SymbolicRoad, point: SymbolicPoint) -> int:
    assert psign(point.W) > 0
    return psign(side_polynomial(line, point))


def compare_on_road(line: SymbolicRoad, p: SymbolicPoint, q: SymbolicPoint):
    # Parameter = (-B X + A Y)/(D W), with both denominators positive.
    p_numerator = psub(pmul(line.A, p.Y), pmul(line.B, p.X))
    q_numerator = psub(pmul(line.A, q.Y), pmul(line.B, q.X))
    return psign(psub(pmul(p_numerator, q.W), pmul(q_numerator, p.W)))


def lift_cofactors(lines, ids, triple_determinants):
    """Cofactors of column D in the determinant with rows (A,B,C,D)."""
    out = []
    for row_position, index in enumerate(ids):
        other_ids = tuple(j for j in ids if j != index)
        minor = triple_determinants[other_ids]
        out.append(pscale(pmul(lines[index].D, minor), (-1) ** (row_position + 3)))
    return tuple(out)


def signed_lift_determinant(cofactors, signs):
    # Multiply row i by sign_i: [sign_i A,sign_i B,sign_i C,D]
    # = sign_i * [A,B,C,sign_i D]. Expand the latter in its last column.
    result = ZERO
    sign_product = 1
    for cofactor, sign in zip(cofactors, signs):
        sign_product *= sign
        result = padd(result, pscale(cofactor, sign))
    return pscale(result, sign_product)


def genericity(lines, source, target, q, t):
    """Reject the whole direction if ANY required polynomial vanishes."""
    counts = Counter()
    failures = []
    for i, j in combinations(range(len(lines)), 2):
        polynomial = psub(pmul(lines[i].A, lines[j].B), pmul(lines[i].B, lines[j].A))
        counts["parallel_tests"] += 1
        if psign(polynomial) == 0:
            failures.append({"condition": "parallel", "roads": [i, j]})
    for label, point, chosen in (("S", source, q), ("T", target, t)):
        for i, line in enumerate(lines):
            polynomial = side_polynomial(line, point)
            if i == chosen:
                assert polynomial == ZERO
            else:
                counts["terminal_incidence_tests"] += 1
                if psign(polynomial) == 0:
                    failures.append({"condition": "extra_terminal_incidence",
                                     "terminal": label, "road": i})
    # Failed preliminary directions need not incur the expensive quartet pass.
    if failures:
        return None, counts, failures
    triple_determinants = {}
    for ids in combinations(range(len(lines)), 3):
        polynomial = pdet3([(lines[i].A, lines[i].B, lines[i].C) for i in ids])
        triple_determinants[ids] = polynomial
        counts["concurrency_tests"] += 1
        if psign(polynomial) == 0:
            failures.append({"condition": "triple_concurrency", "roads": list(ids)})
    if failures:
        return None, counts, failures
    quartet_signs = {}
    for ids in combinations(range(len(lines)), 4):
        cofactors = lift_cofactors(lines, ids, triple_determinants)
        for suffix in product((-1, 1), repeat=3):
            signs = (1,) + suffix
            polynomial = signed_lift_determinant(cofactors, signs)
            counts["signed_coplanarity_tests"] += 1
            sign = psign(polynomial)
            if sign == 0:
                failures.append({"condition": "signed_lift_coplanarity",
                                 "roads": list(ids), "signs": list(signs)})
            quartet_signs[ids, signs] = sign
    return (quartet_signs if not failures else None), counts, failures


def determinant_sign(ids, orientation, quartet_signs):
    sorted_ids = tuple(sorted(ids))
    signs = tuple(orientation[i] for i in sorted_ids)
    global_sign = signs[0]
    canonical_signs = tuple(s * global_sign for s in signs)
    # Reversing all signed lifts reverses three columns of the determinant.
    sign = global_sign * quartet_signs[sorted_ids, canonical_signs]
    inversions = sum(ids[i] > ids[j] for i in range(4) for j in range(i + 1, 4))
    return sign if inversions % 2 == 0 else -sign


def hull_edges(separator_ids, orientation, quartet_signs):
    if len(separator_ids) <= 3:
        return set(combinations(separator_ids, 2)), 0, 0
    edges, facets, predicate_count = set(), 0, 0
    for triple in combinations(separator_ids, 3):
        signs = []
        for fourth in separator_ids:
            if fourth not in triple:
                sign = determinant_sign(triple + (fourth,), orientation, quartet_signs)
                assert sign != 0
                signs.append(sign)
                predicate_count += 1
        if min(signs) == max(signs):
            facets += 1
            edges.update(combinations(triple, 2))
    return edges, facets, predicate_count


def limiting_coordinate(label, originals, source, target):
    if label == ("S",):
        return source
    if label == ("T",):
        return target
    _, i, j = label
    first, second = originals[i], originals[j]
    denominator = first.a * second.b - first.b * second.a
    assert denominator != 0, ("Originally parallel retained pair", i, j)
    # Direct original equations, NOT evaluation of a perturbed intersection.
    return ((first.h * second.b - first.b * second.h) / denominator,
            (first.a * second.h - first.h * second.a) / denominator)


def construct_limit_graph(originals, perturbed, source, target, S, T, q, t,
                          quartet_signs, original_count):
    n = len(originals)
    separators, exterior, orientation, halfplane_side = [], [], {}, {}
    classification_changes = 0
    for i, line in enumerate(perturbed):
        source_side, target_side = side(line, S), side(line, T)
        assert source_side != 0 or i == q
        assert target_side != 0 or i == t
        if source_side * target_side == -1:
            separators.append(i)
            orientation[i] = target_side
        else:
            exterior.append(i)
            halfplane_side[i] = source_side or target_side
            assert halfplane_side[i] != 0
        if i < original_count:
            line0 = originals[i]
            old_s = line0.a * source[0] + line0.b * source[1] - line0.h
            old_t = line0.a * target[0] + line0.b * target[1] - line0.h
            classification_changes += ((old_s * old_t < 0) != (i in orientation))

    def in_polygon(point):
        return all(halfplane_side[i] * side(perturbed[i], point) >= 0 for i in exterior)

    edges_of_hull, facet_count, facet_tests = hull_edges(separators, orientation, quartet_signs)
    vertices = {("S",): S, ("T",): T}
    incidence = {i: [] for i in range(n)}
    incidence[q].append(("S",))
    incidence[t].append(("T",))
    separator_set = set(separators)
    polygon_vertices = ports = hull_vertices = 0
    discarded_parallel_pairs = 0
    pair_clip_tests = 0
    for i, j in combinations(range(n), 2):
        selected = not (i in separator_set and j in separator_set) or (i, j) in edges_of_hull
        point = intersection(perturbed[i], perturbed[j])
        inside = in_polygon(point)
        pair_clip_tests += 1
        originally_parallel = originals[i].a * originals[j].b == originals[i].b * originals[j].a
        if originally_parallel:
            assert not inside, ("A parallel pair survived the bounding polygon", i, j)
            discarded_parallel_pairs += 1
        if not selected or not inside:
            continue
        label = ("I", i, j)
        vertices[label] = point
        incidence[i].append(label)
        incidence[j].append(label)
        kind = int(i in separator_set) + int(j in separator_set)
        polygon_vertices += kind == 0
        ports += kind == 1
        hull_vertices += kind == 2
    assert in_polygon(S) and in_polygon(T)
    assert ports == 2 * len(separators), (ports, separators)
    for i in exterior:
        nonterminal_count = sum(label[0] == "I" for label in incidence[i])
        assert nonterminal_count == 0 or nonterminal_count >= 2

    labels = list(vertices)
    label_number = {label: i for i, label in enumerate(labels)}
    limits = {label: limiting_coordinate(label, originals, source, target) for label in labels}
    adjacency = [[] for _ in labels]
    edge_count = zero_edges = order_comparisons = 0
    for i, line in enumerate(perturbed):
        def compare(left, right):
            nonlocal order_comparisons
            order_comparisons += 1
            sign = compare_on_road(line, vertices[left], vertices[right])
            assert sign != 0 or left == right, ("Unseparated symbolic vertices", left, right)
            return sign
        incident = sorted(incidence[i], key=cmp_to_key(compare))
        for left, right in zip(incident, incident[1:]):
            p, r = limits[left], limits[right]
            original = originals[i]
            assert original.a * p[0] + original.b * p[1] == original.h
            assert original.a * r[0] + original.b * r[1] == original.h
            # Unit rational tangent gives exact original Euclidean length.
            length = abs(-original.b * (r[0] - p[0]) + original.a * (r[1] - p[1]))
            assert length * length == (r[0] - p[0]) ** 2 + (r[1] - p[1]) ** 2
            u, v = label_number[left], label_number[right]
            adjacency[u].append((v, length))
            adjacency[v].append((u, length))
            edge_count += 1
            zero_edges += length == 0
    distance = dijkstra(adjacency, label_number[("S",)], label_number[("T",)])
    return distance, {
        "augmented_roads": n, "symbolic_separators": len(separators),
        "symbolic_exterior_roads": len(exterior), "classification_changes": classification_changes,
        "hull_edges": len(edges_of_hull), "hull_facets": facet_count,
        "hull_facet_determinant_lookups": facet_tests,
        "hull_pairs_omitted": len(separators) * (len(separators) - 1) // 2 - len(edges_of_hull),
        "polygon_vertices": polygon_vertices, "separator_ports": ports,
        "retained_hull_intersections": hull_vertices, "sparse_vertices": len(labels),
        "sparse_edges": edge_count, "zero_length_edges": zero_edges,
        "coincident_limit_labels": len(labels) - len(set(limits.values())),
        "originally_parallel_pairs_rejected": discarded_parallel_pairs,
        "pair_clipping_tests": pair_clip_tests, "symbolic_order_comparisons": order_comparisons,
    }


def audit_case(case: Instance, seed: int, max_attempts: int = 8):
    lines = list(dict.fromkeys(case.roads))
    baseline, result = full_original_arrangement(lines, case.source, case.target)
    result.update(name=case.name, family=case.family, input_roads=len(case.roads),
                  deduplicated_roads=len(lines), baseline_distance=str(baseline),
                  seed=seed)
    source_roads = [i for i, line in enumerate(lines) if original_on(case.source, line)]
    target_roads = [i for i, line in enumerate(lines) if original_on(case.target, line)]
    assert source_roads and target_roads
    if set(source_roads) & set(target_roads):
        distance = original_length(case.source, case.target)
        assert distance == baseline
        result.update(status="passed", mode="shared_terminal_road", sparse_distance=str(distance))
        return result
    q = source_roads[case.terminal_choices[0]]
    t = target_roads[case.terminal_choices[1]]
    bound = finite_route_bound(lines, case.source, case.target, q, t)
    if bound is None:
        assert baseline is None
        result.update(status="passed", mode="disconnected_parallel", sparse_distance="None")
        return result
    assert bound > 0 and baseline is not None and baseline <= bound
    old_count = len(lines)
    sx, sy = case.source
    extent = 3 * bound
    boxes = [road(1, 0, sx - extent), road(1, 0, sx + extent),
             road(0, 1, sy - extent), road(0, 1, sy + extent)]
    lines = list(dict.fromkeys(lines + boxes))
    rng = random.Random(seed)
    attempts = []
    accepted = None
    for attempt in range(max_attempts):
        if case.bad_first_direction and attempt == 0:
            rotations = offsets = [F(1)] * len(lines)
        else:
            rotations = list(map(F, rng.sample(range(1, 257), len(lines))))
            offsets = list(map(F, rng.sample(range(1, 257), len(lines))))
        perturbed = [perturb(line, c, e) for line, c, e in zip(lines, rotations, offsets)]
        S, T = projection(case.source, perturbed[q]), projection(case.target, perturbed[t])
        quartet_signs, tests, failures = genericity(perturbed, S, T, q, t)
        attempts.append({"attempt": attempt + 1, "accepted": not failures,
                         "rotation_rates": list(map(str, rotations)),
                         "offset_rates": list(map(str, offsets)),
                         "genericity_tests": dict(tests), "failures": failures})
        if not failures:
            accepted = perturbed, S, T, quartet_signs
            break
    assert accepted is not None, (case.name, "No verified generic direction", attempts)
    perturbed, S, T, quartet_signs = accepted
    distance, details = construct_limit_graph(lines, perturbed, case.source, case.target,
                                              S, T, q, t, quartet_signs, old_count)
    assert distance == baseline, (case.name, "Distance mismatch", distance, baseline)
    result.update(details)
    result.update(status="passed", mode="symbolic_limit", sparse_distance=str(distance),
                  feasible_route_bound=str(bound), source_road=q, target_road=t,
                  terminal_road_choices=list(case.terminal_choices),
                  attempts=attempts, generic_direction_retries=len(attempts) - 1)
    return result


def explicit_cases():
    cases = []
    cases.append(instance("parallel_copies", "parallel copies", [
        road(1, 0, 0), road(1, 0, 1), road(1, 0, 2),
        road(0, 1, 0), road(0, 1, 1), angled(F(1, 2), F(4, 5)),
    ], (0, -1), (2, 2), bad_first=True))
    cases.append(instance("fourfold_concurrency", "multiple concurrency", [
        road(1, 0, -3), road(1, 0, 3), road(1, 0, 0),
        road(0, 1, 0), angled(F(1, 2), 0), angled(F(-1, 2), 0),
    ], (-3, -2), (3, 2)))
    cases.append(instance("two_concurrent_bundles", "multiple concurrency", [
        road(0, 1, -2), road(0, 1, 2), road(1, 0, -1), road(1, 0, 1),
        angled(F(1, 2), F(-3, 5)), angled(F(-1, 2), F(-3, 5)),
        angled(F(1, 3), F(4, 5)), angled(F(-1, 3), F(4, 5)),
    ], (-3, -2), (3, 2)))
    cases.append(instance("triple_terminal_bundles", "terminal incidence bundles", [
        road(1, 0, 0), road(0, 1, 0), angled(F(1, 2), 0),
        road(1, 0, 4), road(0, 1, 3), angled(F(-1, 3), F(7, 5)),
        angled(F(1, 3), F(5, 2)),
    ], (0, 0), (4, 3)))
    tangent_normals = [F(0), F(1, 3), F(1, 2), F(1), F(2), F(-1)]
    cases.append(instance("six_circle_tangents", "coplanar lifts / tangent lines",
                          [angled(t, 1) for t in tangent_normals], (1, -2), (-2, 1)))
    # Six strict separator lifts in one plane; generic hull filtering omits pairs.
    separators = [angled(t, 0) for t in [F(-1, 2), F(-1, 3), F(-1, 5),
                                       F(1, 5), F(1, 3), F(1, 2)]]
    cases.append(instance("six_coplanar_concurrent_separators", "coplanar lifts / tangent lines",
                          [road(0, 1, -1), road(0, 1, 1)] + separators,
                          (-4, -1), (4, 1)))
    tangent_separators = [angled(t, 1) for t in [F(-1, 2), F(-1, 3), F(-1, 5),
                                               F(1, 5), F(1, 3), F(1, 2)]]
    cases.append(instance("six_coplanar_tangent_separators", "coplanar lifts / tangent lines",
                          [road(0, 1, -1), road(0, 1, 1)] + tangent_separators,
                          (-4, -1), (4, 1)))
    cases.append(instance("duplicates_with_terminal_bundles", "coincident duplicate roads", [
        road(1, 0, 0), road(-1, 0, 0), road(0, 1, 0), road(0, -1, 0),
        road(1, 0, 3), road(-1, 0, -3), road(0, 1, 2), road(0, -1, -2),
        angled(F(1, 2), 1), angled(F(1, 2), 1),
    ], (0, 0), (3, 2)))
    cases.append(instance("symmetric_two_route_tie", "ties", [
        road(1, 0, -1), road(1, 0, 1), road(0, 1, -1), road(0, 1, 1),
    ], (-1, 0), (1, 0)))
    cases.append(instance("grid_many_route_ties", "ties", [
        road(1, 0, 0), road(1, 0, 1), road(1, 0, 2),
        road(0, 1, 0), road(0, 1, 1), road(0, 1, 2),
    ], (0, 0), (2, 2)))
    cases.append(instance("all_parallel_disconnected", "elementary cases", [
        road(1, 0, -1), road(1, 0, 0), road(1, 0, 1),
    ], (-1, 0), (1, 0)))
    cases.append(instance("shared_terminal_road", "elementary cases", [
        road(1, 0, 0), road(0, 1, 0), road(0, 1, 1), angled(F(1, 2), 0),
    ], (0, 0), (0, 3)))
    # The continuity argument attaches terminals through arbitrary chosen roads.
    # Exercise every one of the 3 x 3 choices in this incidence-bundle case.
    terminal_bundle = next(case for case in cases if case.name == "triple_terminal_bundles")
    for q_choice, t_choice in product(range(3), repeat=2):
        if (q_choice, t_choice) != (0, 0):
            cases.append(replace(terminal_bundle,
                                 name=f"triple_terminal_bundles_choice_{q_choice}_{t_choice}",
                                 terminal_choices=(q_choice, t_choice)))
    return cases


def transformed(case: Instance, suffix: str, swap: bool, scale: F):
    # Rational orthogonal map (x,y)->((3x-4y)/5,(4x+3y)/5), then
    # scale and translation; this preserves rational unit road normals.
    ux, uy = F(7, 3), F(-5, 2)
    def point(p):
        return (scale * (3 * p[0] - 4 * p[1]) / 5 + ux,
                scale * (4 * p[0] + 3 * p[1]) / 5 + uy)
    lines = []
    for line in case.roads:
        a, b = (3 * line.a - 4 * line.b) / 5, (4 * line.a + 3 * line.b) / 5
        lines.append(road(a, b, scale * line.h + a * ux + b * uy))
    source, target = point(case.source), point(case.target)
    if swap:
        source, target = target, source
    choices = tuple(reversed(case.terminal_choices)) if swap else case.terminal_choices
    return instance(case.name + suffix, case.family, lines, source, target,
                    terminal_choices=choices)


def make_summary(results, elapsed):
    symbolic = [r for r in results if r["mode"] == "symbolic_limit"]
    totals = Counter()
    attempts = Counter()
    accepted = Counter()
    for result in symbolic:
        for key in ["classification_changes", "hull_pairs_omitted", "sparse_vertices",
                    "sparse_edges", "zero_length_edges", "coincident_limit_labels",
                    "originally_parallel_pairs_rejected", "pair_clipping_tests",
                    "symbolic_order_comparisons", "hull_facet_determinant_lookups"]:
            totals[key] += result[key]
        for attempt in result["attempts"]:
            attempts.update(attempt["genericity_tests"])
            if attempt["accepted"]:
                accepted.update(attempt["genericity_tests"])
    return {
        "status": "passed", "exact_distance_comparisons": len(results),
        "symbolic_limit_distance_comparisons": len(symbolic),
        "elementary_distance_comparisons": len(results) - len(symbolic),
        "families": dict(Counter(r["family"] for r in results)),
        "max_augmented_roads": max((r["augmented_roads"] for r in symbolic), default=0),
        "max_symbolic_separators": max((r["symbolic_separators"] for r in symbolic), default=0),
        "generic_direction_retries": sum(r["generic_direction_retries"] for r in symbolic),
        "accepted_direction_genericity_tests": dict(accepted),
        "all_attempt_genericity_tests": dict(attempts), "totals": dict(totals),
        "elapsed_seconds": round(elapsed, 3),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-prefix", default="research/verification_symbolic_limits_results")
    parser.add_argument("--case", help="Run only an exact named base case.")
    parser.add_argument("--base-only", action="store_true")
    parser.add_argument("--seed", type=int, default=20261009)
    args = parser.parse_args()
    cases = explicit_cases()
    if args.case:
        cases = [case for case in cases if case.name == args.case]
        if not cases:
            parser.error("Unknown case name")
    elif not args.base_only:
        # Different geometry, chosen terminal roads and independently sampled rates.
        cases += [transformed(case, "_rotated_reversed", True, F(2, 3))
                  for case in cases if case.family != "elementary cases"]
    started = time.monotonic()
    results = []
    output = Path(args.output_prefix)
    output.parent.mkdir(parents=True, exist_ok=True)
    for index, case in enumerate(cases):
        one_started = time.monotonic()
        result = audit_case(case, args.seed + 997 * index)
        result["elapsed_seconds"] = round(time.monotonic() - one_started, 3)
        results.append(result)
        # Checkpoint exact case results; a later failure never erases prior evidence.
        output.with_suffix(".json").write_text(json.dumps({"complete": False, "cases": results}, indent=2) + "\n")
        print(f"PASS {case.name}: {result['baseline_distance']} = {result['sparse_distance']}"
              f" ({result['elapsed_seconds']:.3f}s)", flush=True)
    summary = make_summary(results, time.monotonic() - started)
    report = {"complete": True, "summary": summary, "cases": results}
    output.with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
