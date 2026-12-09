"""Exact audit of concavity with an upper bound on the number of cross runs.

The oracle uses the full arrangement, including portions outside the exterior
polygon. All arithmetic is Fraction. This is a research oracle, not a fast
algorithm for the original problem.
"""
from fractions import Fraction as F
from pathlib import Path
import heapq, json, random, sys, time
from two_circle_certificate import normal, dot, tangent, sub, intersect


S, T = (F(0), F(0)), (F(1), F(0))


def graph(roads):
    points = {S: 0, T: 1}
    inc = [set() for _ in roads]
    for i, a in enumerate(roads):
        if dot(a, S) == a[2]: inc[i].add(0)
        if dot(a, T) == a[2]: inc[i].add(1)
        for j, b in enumerate(roads[:i]):
            p = intersect(a, b)
            if p is not None:
                k = points.setdefault(p, len(points))
                inc[i].add(k); inc[j].add(k)
    coords = list(points)
    adj = [[] for _ in coords]
    for i, (a, ids) in enumerate(zip(roads, inc)):
        e = tangent(a)
        ids = sorted(ids, key=lambda k: dot(e, coords[k]))
        for u, v in zip(ids, ids[1:]):
            w = abs(dot(e, sub(coords[v], coords[u])))
            assert w > 0  # Concurrent vertices were merged exactly.
            adj[u].append((v, w, i)); adj[v].append((u, w, i))
    return coords, adj


def oracle(roads, limit, prepared=None):
    coords, adj = prepared if prepared is not None else graph(roads)
    cross = [min(dot(a, S), dot(a, T)) < a[2] <
             max(dot(a, S), dot(a, T)) for a in roads]
    start = (0, 0, False)
    ds = {start: F(0)}; prev = {}; queue = [(F(0), start)]
    while queue:
        d, state = heapq.heappop(queue)
        if ds[state] != d: continue
        u, k, last = state
        if u == 1:
            edges = []; z = state
            while z != start:
                before, road = prev[z]
                edges.append((before[0], z[0], road)); z = before
            edges.reverse()
            supports = []
            for _, _, i in edges:
                if not supports or roads[supports[-1]][:2] != roads[i][:2]:
                    supports.append(i)
            assert len(supports) == len(set(supports)), supports
            return d, supports
        for v, weight, road in adj[u]:
            flag = cross[road]; new_k = k + (flag and not last)
            if new_k > limit: continue
            z = (v, new_k, flag); nd = d + weight
            if z not in ds or nd < ds[z]:
                ds[z] = nd; prev[z] = state, road
                heapq.heappush(queue, (nd, z))
    raise ValueError('No path under the run bound')


def signed_continuation(roads0, roads1, seq):
    pp = []
    for roads in (roads0, roads1):
        pp.append([S] + [intersect(roads[a], roads[b])
                         for a, b in zip(seq, seq[1:])] + [T])
    total = F(0); reversed_piece = False
    for j, i in enumerate(seq):
        e = tangent(roads0[i])
        at0 = dot(e, sub(pp[0][j+1], pp[0][j]))
        assert at0
        at1 = (1 if at0 > 0 else -1) * dot(e, sub(pp[1][j+1], pp[1][j]))
        total += at1; reversed_piece |= at1 < 0
    return total, reversed_piece


def main(count=300):
    seed = 2026100719; rng = random.Random(seed); start = time.time()
    strict_jensen = strict_support = reversed_cases = restricted_gaps = 0
    for trial in range(count):
        params = rng.sample(range(-19, 20), rng.randint(9, 17))
        ns = [normal(F(k, 20)) for k in params]
        h0 = [F(0), F(0), ns[2][0], ns[3][0]]; h1 = h0.copy()
        for i in range(4, len(ns)):
            chamber = rng.randrange(3)
            if chamber == 0:
                h0.append(ns[i][0]*F(rng.randint(1,39),40))
                h1.append(ns[i][0]*F(rng.randint(1,39),40))
            else:
                eps0, eps1 = F(rng.randint(1,60),200), F(rng.randint(1,60),200)
                h0.append(-eps0 if chamber == 1 else ns[i][0]+eps0)
                h1.append(-eps1 if chamber == 1 else ns[i][0]+eps1)
        lam = F(rng.randint(1,9),10)
        r0 = [(*n,h) for n,h in zip(ns,h0)]
        r1 = [(*n,h) for n,h in zip(ns,h1)]
        rm = [(*n,(1-lam)*a+lam*b) for n,a,b in zip(ns,h0,h1)]
        gr0, gr1, grm = graph(r0), graph(r1), graph(rm)
        unbounded, _ = oracle(r0,len(ns),gr0)
        for cap in (0,1,2):
            d0, seq = oracle(r0,cap,gr0)
            d1, _ = oracle(r1,cap,gr1); dm, _ = oracle(rm,cap,grm)
            signed, reverse = signed_continuation(r0,r1,seq)
            assert dm >= (1-lam)*d0 + lam*d1, (trial,cap,'Jensen')
            assert signed >= d1, (trial,cap,'support')
            strict_jensen += dm > (1-lam)*d0+lam*d1
            strict_support += signed > d1; reversed_cases += reverse
            restricted_gaps += d0 > unbounded
    data = dict(seed=seed,instances=count,run_caps=[0,1,2],checks=3*count,
                strict_jensen=strict_jensen,strict_support=strict_support,
                reversed_formal_routes=reversed_cases,
                restricted_distances_above_unrestricted=restricted_gaps,
                status='All comparisons exact; no counterexample',
                seconds=time.time()-start)
    Path('research/bounded_runs_exact_validation.json').write_text(json.dumps(data,indent=2))
    print(data)


if __name__ == '__main__': main(int(sys.argv[1]) if len(sys.argv)>1 else 300)
