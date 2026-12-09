"""Exact audits of the source insertion lemma for arbitrarily many C runs.

This is an existence-construction audit, not a fast shortest-path algorithm.
All unit normals, incidences and Euclidean lengths are rational. A full
arrangement Dijkstra proves uniqueness; a separate run-constrained Dijkstra
proves that one fewer C run gives a strictly longer path.
"""
from fractions import Fraction as F
from pathlib import Path
import heapq, json, sys, time
from bounded_runs_exact import graph, oracle, S, T
from two_circle_certificate import normal, tangent, dot, sub, intersect
from fan_hull_counter_exact import stringify


def audit(roads):
    pp, adj = graph(roads)
    ds = {0: F(0)}; ways = {0: 1}; prev = {}; queue = [(F(0), 0)]
    while queue:
        d, u = heapq.heappop(queue)
        if ds[u] != d: continue
        if u == 1:
            seq = []; v = u
            while v:
                v, r = prev[v]; seq.append(r)
            seq.reverse()
            seq = [r for j,r in enumerate(seq) if not j or r != seq[j-1]]
            return d, seq, ways[u], (pp, adj)
        for v, w, r in adj[u]:
            nd = d+w
            if v not in ds or nd < ds[v]:
                ds[v] = nd; ways[v] = ways[u]; prev[v] = (u,r)
                heapq.heappush(queue, (nd,v))
            elif nd == ds[v]:
                ways[v] = min(2, ways[v]+ways[u])
    raise ValueError('Disconnected')


def local_coefficients(tq, tp, tc):
    # x=|theta_c-theta_p|, y=|theta_q-theta_c|.
    cot_x_half = (1+tp*tc)/abs(tp-tc)
    tan_y_half = abs(tq-tc)/(1+tq*tc)
    tan_xy_half = abs(tq-tp)/(1+tq*tp)
    aa = cot_x_half-tan_y_half
    bb = tan_xy_half-tan_y_half
    assert aa > 0 and bb > 0
    return aa, bb, bb/(2*aa)


def local_audit(roads, newp, newc, oldq, aa, bb, eps, delta):
    a = intersect(roads[newp],roads[newc])
    b = intersect(roads[newc],roads[oldq])
    v = intersect(roads[newp],roads[oldq])
    def length(u,v,r): return abs(dot(tangent(roads[r]),sub(u,v)))
    # Choose X on q, one unit past B in the direction V->B.
    eq = tangent(roads[oldq]); sign = 1 if dot(eq,sub(b,v)) > 0 else -1
    x = tuple(b[j]+sign*eq[j] for j in range(2))
    direct = length(S,v,newp)+length(v,x,oldq)
    detour = length(S,a,newp)+length(a,b,newc)+length(b,x,oldq)
    assert detour-direct == delta*aa-eps*bb == -eps*bb/2
    return detour-direct


def insert(params, roads, sequence):
    q,r = sequence[:2]; nq = roads[q][:2]
    assert roads[q][2] == 0 and 0 < roads[r][2] < roads[r][0]
    for power in range(1,16):
        m = 2**power
        tp = params[q]+(params[r]-params[q])/m
        tc = params[q]+(params[r]-params[q])/(2*m)
        if tp in params or tc in params: continue
        np,nc = normal(tp),normal(tc)
        # First prove that the limiting concurrent bundle still has the old
        # unique shortest positive-length curve. Exact Dijkstra also rejects
        # directions which leave a ties/instability issue for this audit.
        limiting = roads+[(*np,F(0)),(*nc,F(0))]
        d0,seq0,ways0,_ = audit(limiting)
        if seq0 != sequence or ways0 != 1: continue
        aa,bb,lam = local_coefficients(params[q],tp,tc)
        old_min = min(abs(a[2]) for j,a in enumerate(roads) if j != q)
        eps = old_min/10
        for shrink in range(150):
            trial = roads.copy(); trial[q] = (*nq,-eps)
            delta = lam*eps
            trial += [(*np,F(0)),(*nc,delta)]
            newp,newc = len(roads),len(roads)+1
            expected = [newp,newc]+sequence
            d,seq,ways,g = audit(trial)
            if seq == expected and ways == 1:
                assert 0 < delta < nc[0]
                local_gap = local_audit(trial,newp,newc,q,aa,bb,eps,delta)
                return params+[tp,tc],trial,seq,dict(
                    direction_divisor=m,scale_reductions=shrink,
                    epsilon=eps,delta=delta,lambda_ratio=lam,
                    local_advantage=-local_gap,limiting_distance=d0,
                    new_distance=d,unique=True)
            eps /= 10
    raise AssertionError('Search budget exhausted; this is not a theorem failure')


def main(max_runs=7):
    start = time.time()
    params = [F(1,2),F(-1,2),F(1,2)]
    ns = [normal(t) for t in params]
    roads = [(*ns[0],F(0)),(*ns[1],ns[1][0]/2),(*ns[2],ns[2][0])]
    d,seq,ways,_ = audit(roads)
    assert seq == [0,1,2] and ways == 1
    stages = [dict(runs=1,roads=roads,params=params,sequence=seq,distance=d,
                   unique=True,best_one_fewer_runs='infinity')]
    for k in range(2,max_runs+1):
        params,roads,seq,step = insert(params,roads,seq)
        d,seq2,ways,g = audit(roads)
        assert seq2 == seq and ways == 1 and len(seq) == len(roads) == 2*k+1
        flags = [0 < a[2] < a[0] for a in roads]
        assert [flags[r] for r in seq] == [bool(j%2) for j in range(len(seq))]
        restricted,restricted_seq = oracle(roads,k-1,g)
        assert restricted > d
        stage = dict(runs=k,roads=roads,params=params,sequence=seq,distance=d,
                     unique=True,best_one_fewer_runs=restricted,
                     restricted_sequence=restricted_seq,gap=restricted-d,
                     insertion=step)
        stages.append(stage)
        print('runs',k,'lines',len(roads),'gap',float(restricted-d),
              'direction_divisor',step['direction_divisor'],
              'scale_reductions',step['scale_reductions'],flush=True)
    out = dict(status='Exact rational verification; full graph plus run constraint',
               stages=stages,seconds=time.time()-start)
    Path('research/arbitrary_runs_gadget_exact_validation.json').write_text(
        json.dumps(stringify(out),indent=2))
    print('All checks passed; seconds',out['seconds'],flush=True)


if __name__ == '__main__': main(int(sys.argv[1]) if len(sys.argv)>1 else 7)
