"""Exact audit of a two-circle reference for unimodal alternating routes.

All coordinates, unit normals, distances and signed affine forms are rational.
The proof is in two_circle_checkpoint_20261007.txt; this is its audit.
"""
from fractions import Fraction as F
import heapq,itertools,json,math,random,sys,time
from pathlib import Path


def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(q,a):return q*a[0],q*a[1]
def tangent(n):return -n[1],n[0]
def cross(a,b):return a[0]*b[1]-a[1]*b[0]
def normal(t):return (1-t*t)/(1+t*t),2*t/(1+t*t)
def intersect(a,b):
    det=cross(a,b)
    if not det:return None
    return (a[2]*b[1]-a[1]*b[2])/det,(a[0]*b[2]-a[2]*b[0])/det


def explicit_distance(roads,S,T):
    if S==T:return F(0)
    points={S:0,T:1};inc=[set() for _ in roads]
    for i,a in enumerate(roads):
        if dot(a,S)==a[2]:inc[i].add(0)
        if dot(a,T)==a[2]:inc[i].add(1)
        for j,b in enumerate(roads[:i]):
            p=intersect(a,b)
            if p is not None:
                k=points.setdefault(p,len(points));inc[i].add(k);inc[j].add(k)
    coords=list(points);adj=[[] for _ in coords]
    for road,ids in zip(roads,inc):
        e=tangent(road);ids=sorted(ids,key=lambda k:dot(e,coords[k]))
        for a,b in zip(ids,ids[1:]):
            w=abs(dot(e,sub(coords[b],coords[a])))
            adj[a].append((b,w));adj[b].append((a,w))
    ds={0:F(0)};q=[(F(0),0)]
    while q:
        d,u=heapq.heappop(q)
        if d!=ds[u]:continue
        if u==1:return d
        for v,w in adj[u]:
            nd=d+w
            if v not in ds or nd<ds[v]:ds[v]=nd;heapq.heappush(q,(nd,v))
    raise ValueError('Disconnected')


def signature(ns):
    # Unit normals occupy an open semicircle. Tangents alternate, and each
    # used line must be crossed from its S side to its T side.
    signs=[1 if cross(ns[0],ns[1])>0 else -1]
    signs += [-signs[0]*(-1)**j for j in range(len(ns)-1)]
    widths=[]
    for j,(a,b) in enumerate(zip(ns,ns[1:])):
        if signs[j]*cross(a,b)<=0:return None
        widths.append(abs(cross(a,b))/(1+dot(a,b))) # tan(interior angle/2)
    peak=max(range(len(widths)),key=widths.__getitem__)
    if any(a>=b for a,b in zip(widths[:peak],widths[1:peak+1])):return None
    if any(a<=b for a,b in zip(widths[peak:],widths[peak+1:])):return None
    return signs,peak,widths


def signed_route(roads,S,T,signs):
    pts=[S]+[intersect(a,b) for a,b in zip(roads,roads[1:])]+[T]
    lengths=[s*dot(tangent(r),sub(b,a)) for r,s,a,b in zip(roads,signs,pts,pts[1:])]
    return sum(lengths,F(0)),lengths


def reference(ns,Rs=F(1),Rt=F(1)):
    sig=signature(ns)
    assert sig is not None
    signs,peak,widths=sig;a,b=ns[peak],ns[peak+1]
    B=add(a,b);c=1+dot(a,b)
    cs=mul(-Rs/c,B);ct=mul(Rt/c,B)
    S=add(cs,mul(Rs,ns[0]));T=sub(ct,mul(Rt,ns[-1]))
    roads=[]
    for j,n in enumerate(ns):
        q=1-dot(n,B)/c
        h=Rs*q if j<=peak else -Rt*q
        roads.append((*n,h))
    assert dot(ns[0],S)==roads[0][2] and dot(ns[-1],T)==roads[-1][2]
    assert dot(ns[0],T)>roads[0][2] and dot(ns[-1],S)<roads[-1][2]
    assert all(dot(r,S)<r[2]<dot(r,T) for r in roads[1:-1])
    cost,lengths=signed_route(roads,S,T,signs)
    expected=(Rs+Rt)*widths[peak]
    assert min(lengths)>0
    assert cost==expected==explicit_distance(roads,S,T)
    return roads,S,T,expected


def main(count):
    seed=2026100712;rng=random.Random(seed);start=time.time()
    reversed_count=0;strict_bound=0;maxroads=0;attempts=0
    for trial in range(count):
        m=rng.randint(3,8);maxroads=max(maxroads,m)
        ns=[normal(F(i,17)) for i in rng.sample(range(-16,17),m)]
        while True:
            attempts+=1;rng.shuffle(ns);sig=signature(ns)
            if sig is not None:break
        signs,peak,widths=sig
        ref,Sr,Tr,dr=reference(ns,F(rng.randint(1,7),3),F(rng.randint(1,7),3))
        S=(F(0),F(0));T=(F(1),F(0))
        hs=[F(0)]+[n[0]*F(rng.randint(1,19),20) for n in ns[1:-1]]+[ns[-1][0]]
        roads=[(*n,h) for n,h in zip(ns,hs)]
        signed,lengths=signed_route(roads,S,T,signs)
        actual=explicit_distance(roads,S,T)
        assert actual<=signed,(trial,roads,actual,signed)
        reversed_count+=min(lengths)<0;strict_bound+=actual<signed
    result=dict(seed=seed,trials=count,status='Reference optimality and global upper bounds verified exactly',
                maxroads=maxroads,reference_attempts=attempts,reversed_formal_routes=reversed_count,
                strict_global_bounds=strict_bound,seconds=time.time()-start)
    Path('research/two_circle_validation.json').write_text(json.dumps(result,indent=2))
    print(result)


if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 300)
