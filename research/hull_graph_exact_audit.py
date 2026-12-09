"""Exact correctness audit of the proposed C-only convex-hull graph.

This is deliberately slow: supporting pairs and polygon boundary vertices are
enumerated. It is NOT an implementation of the O(N log N) construction, nor of
the symbolic degeneracy algorithm. Rational unit normals make all lengths
rational, so the sparse/full distance comparison uses no floating arithmetic.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
import heapq, json, random, sys, time
from two_circle_certificate import dot, sub, tangent, intersect, normal
from prescribed_source_adjunction_exact import audit
from adjunction_hull_probe import lower_edge
from core_reference_probe import build_core
from fan_hull_counter_exact import stringify


def sparse(roads, S, T):
    cs, es, oriented = [], [], list(roads)
    for i, r in enumerate(roads):
        x, y = dot(r, S)-r[2], dot(r, T)-r[2]
        if x*y < 0:
            cs.append(i)
            if x > 0: oriented[i] = tuple(-v for v in r)
        else:
            es.append((i, 1 if x > 0 or y > 0 else -1))
    def inside(p):
        return all(sign*(dot(roads[i],p)-roads[i][2]) >= 0 for i,sign in es)
    pairs = []
    for a,b in combinations(cs,2):
        if lower_edge(oriented,cs,a,b)[0] or lower_edge(oriented,cs,a,b,True)[0]:
            pairs.append((a,b))
    points = {S:0,T:1}
    for a,b in pairs:
        p = intersect(roads[a],roads[b])
        if p is not None and inside(p): points.setdefault(p,len(points))
    eids = {i for i,_ in es}
    for a,b in combinations(range(len(roads)),2):
        if a not in eids and b not in eids: continue
        p = intersect(roads[a],roads[b])
        if p is not None and inside(p): points.setdefault(p,len(points))
    pp = list(points); adj = [[] for _ in pp]
    for i,r in enumerate(roads):
        v = tangent(r)
        ids = sorted((k for k,p in enumerate(pp) if dot(r,p)==r[2]),
                     key=lambda k: dot(v,pp[k]))
        for a,b in zip(ids,ids[1:]):
            w = abs(dot(v,sub(pp[b],pp[a])))
            adj[a].append((b,w,i)); adj[b].append((a,w,i))
    ds = {0:F(0)}; prev = {}; queue = [(F(0),0)]
    while queue:
        d,u = heapq.heappop(queue)
        if d != ds[u]: continue
        if u == 1:
            seq = []; v = 1
            while v: v,i = prev[v]; seq.append(i)
            seq.reverse()
            return d, dict(separators=len(cs), hull_pairs=len(pairs),
                           vertices=len(pp), edges=sum(map(len,adj))//2,
                           sequence=seq)
        for v,w,i in adj[u]:
            nd = d+w
            if v not in ds or nd < ds[v]:
                ds[v]=nd; prev[v]=(u,i); heapq.heappush(queue,(nd,v))
    return None, dict(separators=len(cs), hull_pairs=len(pairs), vertices=len(pp))


def main(count):
    rng=random.Random(2026100913); start=time.time()
    stats=dict(seed=2026100913, attempts=count, comparisons=0, constructed=0,
               construction_limit_hits=0, max_roads=0, max_vertices=0,
               max_hull_pairs=0, full_path_cc_bends=0)
    for trial in range(count):
        if trial%5 == 0:
            try: roads,S,T,pa,sg,cl=build_core(rng,rng.randint(1,4))
            except AssertionError as err:
                if 'search exhausted' not in str(err): raise
                stats['construction_limit_hits']+=1; continue
            stats['constructed']+=1
        else:
            n=rng.randint(5,24)
            # Includes normals throughout the circle; each C is reoriented.
            params=rng.sample(range(-300,301),n)
            ns=[normal(F(p,101)) for p in params]
            S,T=(F(0),F(0)),(F(1),F(0))
            roads=[(*ns[0],F(0)),(*ns[1],ns[1][0])]
            for nn in ns[2:]:
                lo,hi=sorted((F(0),nn[0]))
                kind=rng.randrange(5)
                h=(lo+(hi-lo)*F(rng.randint(1,999),1000) if kind<3
                   else lo-F(rng.randint(1,999),1000) if kind==3
                   else hi+F(rng.randint(1,999),1000))
                roads.append((*nn,h))
            # Reject parallel directions in this generic graph audit.
            if any(intersect(a,b) is None for a,b in combinations(roads,2)): continue
        full,seq,ways=audit(roads,S,T)
        got,details=sparse(roads,S,T)
        assert got==full, stringify(dict(trial=trial,roads=roads,S=S,T=T,
                                        full=full,sparse=got,full_sequence=seq,details=details))
        is_c=lambda i:(dot(roads[i],S)-roads[i][2])*(dot(roads[i],T)-roads[i][2])<0
        stats['full_path_cc_bends']+=sum(is_c(a) and is_c(b) for a,b in zip(seq,seq[1:]))
        stats['comparisons']+=1
        stats['max_roads']=max(stats['max_roads'],len(roads))
        stats['max_vertices']=max(stats['max_vertices'],details['vertices'])
        stats['max_hull_pairs']=max(stats['max_hull_pairs'],details['hull_pairs'])
    stats.update(seconds=time.time()-start,status='All sparse/full exact distances agree; finite audit, not a proof')
    Path('research/hull_graph_exact_validation.json').write_text(json.dumps(stats,indent=2))
    print(stats,flush=True)


if __name__=='__main__': main(int(sys.argv[1]) if len(sys.argv)>1 else 500)
