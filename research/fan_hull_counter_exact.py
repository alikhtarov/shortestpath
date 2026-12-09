"""Exact hull and distance certificates for two fan-label counterexamples.
No SciPy or floating-point predicates. This is a research audit, not a
subquadratic algorithm. Hull membership is via rational supporting planes.
"""
from fractions import Fraction as F
from pathlib import Path
import heapq, itertools, json
from bounded_runs_exact import graph
from two_circle_certificate import dot, tangent, sub, intersect


def hull_test(roads, cc, a, b):
    if roads[a][1]/roads[a][0] > roads[b][1]/roads[b][0]: a,b=b,a
    z=intersect(roads[a],roads[b]);n=tuple(roads[a][j]+roads[b][j] for j in range(2))
    c=1+dot(roads[a],roads[b]); inside=[]; outside=[]
    for k in cc:
        if k in (a,b):continue
        q=c-dot(roads[k],n)
        assert q
        tau=-(roads[k][2]-dot(roads[k],z))/q
        (inside if q<0 else outside).append((tau,k))
    low = not inside or not outside or max(outside)[0] <= min(inside)[0]
    up = not inside or not outside or max(inside)[0] <= min(outside)[0]
    return low,up,dict(inside=inside,outside=outside)


def shortest(adj, target, good, absorbing):
    ds={0:F(0)};prev={};queue=[(F(0),0)]
    while queue:
        d,u=heapq.heappop(queue)
        if ds[u]!=d:continue
        if u==target:
            seq=[]; nodes=[u]
            while u!=0:
                u,r=prev[u];seq.append(r);nodes.append(u)
            seq.reverse();nodes.reverse()
            merged=[r for i,r in enumerate(seq) if i==0 or r!=seq[i-1]]
            return d,merged,nodes
        if u in absorbing:continue
        for v,w,r in adj[u]:
            if not good[v]:continue
            nd=d+w
            if v not in ds or nd<ds[v]:
                ds[v]=nd;prev[v]=(u,r);heapq.heappush(queue,(nd,v))
    return None,[],[]


def audit(roads, cc, query, absorbing=False):
    assert all(dot(r,r)==1 for r in roads)
    pp,adj=graph(roads);query_id=pp.index(query)
    lo=min(cc,key=lambda r:roads[r][1]/roads[r][0]);hi=max(cc,key=lambda r:roads[r][1]/roads[r][0])
    ee=[i for i in range(len(roads)) if i not in cc]
    def inside(p):
        return all(dot(roads[i],p)>=roads[i][2] if roads[i][2]<=0 else
                   dot(roads[i],p)<=roads[i][2] for i in ee)
    good=[inside(p) and all(dot(roads[i],p)<=roads[i][2] for i in (lo,hi)) for p in pp]
    if not good[query_id]:return None
    ports={k for k,p in enumerate(pp) if good[k] and any(dot(roads[i],p)==roads[i][2] for i in (lo,hi))}
    if query_id not in ports:return None
    stop=ports if absorbing else set()
    full=shortest(adj,query_id,good,stop)
    keep={k for k,p in enumerate(pp) if good[k] and any(dot(roads[i],p)==roads[i][2] for i in ee+[lo,hi])}
    lookup={p:k for k,p in enumerate(pp)}; edges=[];witnesses=[]
    for a,b in itertools.combinations(cc,2):
        low,up,cert=hull_test(roads,cc,a,b)
        if low or up:
            edges.append((a,b));k=lookup[intersect(roads[a],roads[b])]
            if good[k]:keep.add(k)
        else:
            witnesses.append(dict(pair=(a,b),lower_inside=min(cert['inside']),lower_outside=max(cert['outside']),
                                  upper_inside=max(cert['inside']),upper_outside=min(cert['outside'])))
    sparse=[[] for _ in pp]
    for i,r in enumerate(roads):
        e=tangent(r);ids=sorted([k for k in keep if dot(r,pp[k])==r[2]],key=lambda k:dot(e,pp[k]))
        for a,b in zip(ids,ids[1:]):
            w=abs(dot(e,sub(pp[b],pp[a])))
            sparse[a].append((b,w,i));sparse[b].append((a,w,i))
    sp=shortest(sparse,query_id,good,stop)
    ordinary=shortest(adj,query_id,good,set())
    ordinary_sparse=shortest(sparse,query_id,good,set())
    unrestricted=shortest(adj,query_id,[True]*len(pp),set())
    relevant=[]
    for a,b in zip(full[1],full[1][1:]):
        if a not in cc or b not in cc:continue
        if tuple(sorted((a,b))) not in edges:
            relevant += [w for w in witnesses if w['pair']==tuple(sorted((a,b)))]
    return dict(roads=roads,C=cc,point=query,extremes=(lo,hi),absorbing=absorbing,
                full=full[:2],sparse=sp[:2],ordinary=ordinary[:2],ordinary_sparse=ordinary_sparse[:2],
                unrestricted=unrestricted[:2],missing_turn_certificates=relevant,
                hull_edges=edges,ports=len(ports))


def bad(out):
    return out is not None and out['full'][0] is not None and (out['sparse'][0] is None or out['full'][0]<out['sparse'][0])


def stringify(x):
    if isinstance(x,F):return str(x)
    if isinstance(x,dict):return {k:stringify(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [stringify(v) for v in x]
    return x


def main():
    outputs=[]
    for kind,absorbing in [('fan',False),('first_exit',True)]:
        file='research/fan_hull_label_example.json' if kind=='fan' else 'research/first_exit_hull_label_example.json'
        obj=json.loads(Path(file).read_text());roads=[tuple(map(F,r)) for r in obj['roads']]
        query=tuple(map(F,obj['point']));nb=obj['nb'];cc=list(range(nb,len(roads)))
        initial=audit(roads,cc,query,absorbing);assert bad(initial)
        full_ids=list(range(len(roads)));keep=full_ids.copy()
        essential={0,1,*initial['extremes']}
        essential.update(i for i,r in enumerate(roads) if dot(r,query)==r[2])
        for remove in full_ids:
            if remove in essential:continue
            new=[k for k in keep if k!=remove]
            new_out=audit([roads[k] for k in new],[j for j,k in enumerate(new) if k in cc],query,absorbing)
            if bad(new_out):keep=new
        out=audit([roads[k] for k in keep],[j for j,k in enumerate(keep) if k in cc],query,absorbing)
        assert bad(out) and out['ordinary'][0]==out['unrestricted'][0]
        out['original_indices']=keep;out['original_full']=initial['full'][0];out['original_sparse']=initial['sparse'][0]
        outputs.append(out)
        print(kind,'remaining',keep,'full',out['full'],'sparse',out['sparse'],'ordinary',out['ordinary'],flush=True)
    result=dict(status='Hull supporting-plane predicates, coordinates, and graph distances all exact rational arithmetic',cases=outputs)
    Path('research/fan_hull_counter_exact_validation.json').write_text(json.dumps(stringify(result),indent=2))


if __name__=='__main__':main()
