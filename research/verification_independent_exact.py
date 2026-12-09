"""Independent exact falsification harness for the generic hull-graph claim.

No imports from the existing research code. Input roads are rational (a,b,c)
with rational sqrt(a*a+b*b). The unrestricted oracle uses elimination,
Euclidean square roots and Bellman certificates. The sparse construction uses
homogeneous intersections, determinant-enumerated hull facets and independent
scalar clipping. Both are intentionally slow; this does not test the fast
construction's asymptotic complexity or symbolic degeneracy handling.
"""
from fractions import Fraction as Q
from collections import defaultdict
from itertools import combinations
from math import isqrt
from pathlib import Path
import heapq, json, random, sys, time


def rational_root(v):
    v=Q(v); a=isqrt(v.numerator); b=isqrt(v.denominator)
    assert a*a==v.numerator and b*b==v.denominator, ('irrational length',v)
    return Q(a,b)


def complete_oracle(lines,S,T):
    """Full arrangement, independently built by substitution/elimination."""
    points={S:0,T:1}; on=[set() for _ in lines]; seen={}; concurrent=False
    for i,(a,b,c) in enumerate(lines):
        for p in (S,T):
            if a*p[0]+b*p[1]==c:on[i].add(points[p])
        for j,(u,v,w) in enumerate(lines[:i]):
            if a*v==b*u: raise ValueError('parallel input in generic audit')
            if b:
                x=(w-v*c/b)/(u-v*a/b); y=(c-a*x)/b
            else:
                x=c/a; y=(w-u*x)/v
            p=(x,y)
            assert a*x+b*y==c and u*x+v*y==w
            if p in seen:concurrent=True
            seen[p]=(j,i); k=points.setdefault(p,len(points));on[i].add(k);on[j].add(k)
    if sum(S in {p for p,k in points.items() if k in ids} for ids in on)!=1:
        raise ValueError('multiple source incidence in generic audit')
    if sum(1 in ids for ids in on)!=1:raise ValueError('multiple target incidence in generic audit')
    if concurrent:raise ValueError('concurrent input in generic audit')
    pp=list(points);edges=[];adj=[[] for _ in pp]
    for i,(a,b,c) in enumerate(lines):
        # Lexicographic order is monotone on every nonvertical line; on vertical
        # lines it orders by y. This does not use sparse tangent coordinates.
        ids=sorted(on[i],key=lambda j:pp[j])
        for x,y in zip(ids,ids[1:]):
            dx=pp[x][0]-pp[y][0];dy=pp[x][1]-pp[y][1]
            w=rational_root(dx*dx+dy*dy)
            edges.append((x,y,w,i));adj[x].append((y,w,i));adj[y].append((x,w,i))
    ds=[None]*len(pp);ds[0]=Q(0);prev={};queue=[(Q(0),0)]
    while queue:
        d,u=heapq.heappop(queue)
        if ds[u]!=d:continue
        for v,w,i in adj[u]:
            nd=d+w
            if ds[v] is None or nd<ds[v]:ds[v]=nd;prev[v]=(u,i);heapq.heappush(queue,(nd,v))
    assert all(x is not None for x in ds)
    # A feasible path and a dual feasible vertex potential certify the optimum.
    assert ds[0]==0
    for u,v,w,i in edges:assert abs(ds[u]-ds[v])<=w
    path=[1];roads=[];v=1;cost=Q(0)
    while v:
        u,i=prev[v];cost+=rational_root(sum((pp[u][j]-pp[v][j])**2 for j in (0,1)))
        path.append(u);roads.append(i);v=u
    assert cost==ds[1]
    roads.reverse();roads=[i for j,i in enumerate(roads) if j==0 or i!=roads[j-1]]
    return ds[1], dict(points=pp,edges=edges,potentials=ds,path=list(reversed(path)),roads=roads)


def homogeneous_meet(l,m):
    X=l[2]*m[1]-l[1]*m[2]
    Y=l[0]*m[2]-l[2]*m[0]
    Z=l[0]*m[1]-l[1]*m[0]
    return (X/Z,Y/Z) if Z else None


def det3(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])


def sparse_graph(lines,S,T):
    sep=[];half=[];lift={};lengths=[]
    for i,(a,b,c) in enumerate(lines):
        L=rational_root(a*a+b*b);lengths.append(L)
        s=a*S[0]+b*S[1]-c;t=a*T[0]+b*T[1]-c
        if s*t<0:
            sep.append(i);sign=1 if s<0 else -1;lift[i]=(sign*a/L,sign*b/L,sign*c/L)
        else:
            sign=1 if s<=0 and t<=0 else -1
            half.append((i,sign*a,sign*b,sign*c))
    kept=set()
    if len(sep)<=3:kept=set(combinations(sep,2))
    else:
        for i,j,k in combinations(sep,3):
            origin=lift[i];u=tuple(lift[j][r]-origin[r] for r in range(3));v=tuple(lift[k][r]-origin[r] for r in range(3))
            sides=[det3(u,v,tuple(lift[z][r]-origin[r] for r in range(3))) for z in sep if z not in (i,j,k)]
            if not all(sides):raise ValueError('coplanar separator lifts in generic audit')
            if all(s>0 for s in sides) or all(s<0 for s in sides):kept.update(combinations((i,j,k),2))
    if len(sep)>=4:assert len(kept)==3*len(sep)-6
    points={S:0,T:1};inc=defaultdict(set)
    def insert(p,ids):
        k=points.setdefault(p,len(points))
        for i in ids:inc[i].add(k)
    for i,(a,b,c) in enumerate(lines):
        for p in (S,T):
            if a*p[0]+b*p[1]==c:insert(p,[i])
    def inside(p):return all(a*p[0]+b*p[1]<=c for _,a,b,c in half)
    for e,f in combinations(half,2):
        p=homogeneous_meet(e[1:],f[1:])
        if p is not None and inside(p):insert(p,[e[0],f[0]])
    for i in sep:
        a,b,c=lines[i];p=(c/a,Q(0)) if a else (Q(0),c/b);v=(-b,a)
        low,high=None,None;lowroad,highroad=None,None
        for j,A,B,C in half:
            slope=A*v[0]+B*v[1];rhs=C-A*p[0]-B*p[1]
            if slope>0 and (high is None or rhs/slope<high):high=rhs/slope;highroad=j
            if slope<0 and (low is None or rhs/slope>low):low=rhs/slope;lowroad=j
            if slope==0:assert rhs>=0
        if low is not None and high is not None:assert low<high
        for t,j in ((low,lowroad),(high,highroad)):
            if t is not None:insert((p[0]+t*v[0],p[1]+t*v[1]),[i,j])
    for i,j in kept:
        p=homogeneous_meet(lines[i],lines[j])
        if p is not None and inside(p):insert(p,[i,j])
    pp=list(points);adj=[[] for _ in pp];edge_count=0
    for i,ids in inc.items():
        a,b,c=lines[i];ids=sorted(ids,key=lambda k:-b*pp[k][0]+a*pp[k][1])
        for u,v in zip(ids,ids[1:]):
            # Independent length formula: normalized tangent projection.
            w=abs(-b*(pp[v][0]-pp[u][0])+a*(pp[v][1]-pp[u][1]))/lengths[i]
            assert w>0
            adj[u].append((v,w));adj[v].append((u,w));edge_count+=1
    ds={0:Q(0)};queue=[(Q(0),0)]
    while queue:
        d,u=heapq.heappop(queue)
        if ds[u]!=d:continue
        if u==1:return d,dict(separators=len(sep),hull_edges=len(kept),vertices=len(pp),edges=edge_count)
        for v,w in adj[u]:
            nd=d+w
            if v not in ds or nd<ds[v]:ds[v]=nd;heapq.heappush(queue,(nd,v))
    return None,dict(separators=len(sep),hull_edges=len(kept),vertices=len(pp),edges=edge_count)


FAMILIES=('mixed','dense_separators','near_parallel','near_concurrent','near_coplanar_lifts','crowded_exterior','endpoint_clusters')


def sample(rng,index):
    family=FAMILIES[index%len(FAMILIES)];n=rng.randint(7,17);digits=rng.choice([4,9,18,30])
    raw=[];params=set()
    while len(raw)<n:
        if family=='near_parallel':r=Q(2,7)+Q(rng.randint(-100,100),10**digits)
        elif family=='near_coplanar_lifts':r=Q(rng.randint(-60,60),101)
        elif family=='dense_separators':r=Q(rng.randint(-98,98),101)
        else:r=Q(rng.randint(-300,300),101)
        p,q=r.numerator,r.denominator;a=q*q-p*p;b=2*p*q;L=q*q+p*p
        key=Q(b,a) if a else None
        if key in params or a==0:continue
        params.add(key);raw.append((Q(a),Q(b),Q(L)))
    S,T=(Q(0),Q(0)),(Q(1),Q(0));lines=[(*raw[0][:2],Q(0)),(*raw[1][:2],raw[1][0])]
    center=(Q(rng.randint(1,9),10),Q(rng.randint(-5,5),10))
    for i,(a,b,L) in enumerate(raw[2:],2):
        if family=='near_concurrent':c=a*center[0]+b*center[1]+L*Q(rng.randint(-99,99),10**digits)
        elif family=='near_coplanar_lifts':c=a/2+L*(Q(1,10)+Q(rng.randint(-99,99),10**digits))
        else:
            prob=90 if family=='dense_separators' else 20 if family=='crowded_exterior' else 60
            inside=rng.randrange(100)<prob
            if inside:
                z=Q(rng.randint(1,999),1000)
                if family=='endpoint_clusters':z=Q(rng.randint(1,99),10**digits);z=z if rng.randrange(2) else 1-z
                c=a*z
            else:
                gap=Q(rng.randint(1,999),1000)
                if family in ('crowded_exterior','endpoint_clusters'):gap=Q(rng.randint(1,99),10**digits)
                c=min(Q(0),a)-L*gap if rng.randrange(2) else max(Q(0),a)+L*gap
        lines.append((a,b,c))
    return family,lines,S,T


def plain(value):
    if isinstance(value,Q):return str(value)
    if isinstance(value,dict):return {str(k):plain(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [plain(v) for v in value]
    return value


def main(count=700):
    seed=2026100914;rng=random.Random(seed);start=time.time()
    out=dict(seed=seed,attempts=count,comparisons=0,excluded={},families={},max_roads=0,max_vertices=0,cc_bends=0,max_positive_supports=0,max_interior_exterior_supports=0,
             coverage=dict(cases_with_cc_bend=0,cases_with_internal_exterior_and_cc=0,max_c_runs=0,max_cc_bends=0))
    cases=[];best=[];counter=None
    for i in range(count):
        family,lines,S,T=sample(rng,i)
        try:
            full,cert=complete_oracle(lines,S,T);got,sz=sparse_graph(lines,S,T)
        except ValueError as e:
            reason=str(e);out['excluded'][reason]=out['excluded'].get(reason,0)+1;continue
        if got!=full:
            counter=dict(index=i,family=family,lines=lines,S=S,T=T,full=full,sparse=got,certificate=cert,graph=sz)
            break
        cs={j for j,(a,b,c) in enumerate(lines) if (a*S[0]+b*S[1]-c)*(a*T[0]+b*T[1]-c)<0}
        cc=sum(a in cs and b in cs for a,b in zip(cert['roads'],cert['roads'][1:]))
        ext=sum(j not in cs for j in cert['roads'][1:-1]);supports=len(cert['roads'])
        kinds=[j in cs for j in cert['roads']]
        runs=sum(v and (j==0 or not kinds[j-1]) for j,v in enumerate(kinds))
        cover=out['coverage'];cover['cases_with_cc_bend']+=cc>0
        cover['cases_with_internal_exterior_and_cc']+=cc>0 and ext>0
        cover['max_c_runs']=max(cover['max_c_runs'],runs);cover['max_cc_bends']=max(cover['max_cc_bends'],cc)
        out['comparisons']+=1;out['families'][family]=out['families'].get(family,0)+1
        out['max_roads']=max(out['max_roads'],len(lines));out['max_vertices']=max(out['max_vertices'],sz['vertices']);out['cc_bends']+=cc
        out['max_positive_supports']=max(out['max_positive_supports'],supports);out['max_interior_exterior_supports']=max(out['max_interior_exterior_supports'],ext)
        case=dict(index=i,family=family,lines=lines,S=S,T=T,distance=full,cc_bends=cc,exterior_supports=ext,roads=cert['roads'])
        cases.append(case)
        best.append((cc+2*ext,supports,i,case,cert));best.sort(key=lambda v:v[:3],reverse=True);best=best[:5]
        if (i+1)%100==0:print('attempts',i+1,'comparisons',out['comparisons'],'seconds',round(time.time()-start,2),flush=True)
    out.update(seconds=time.time()-start,status='COUNTEREXAMPLE' if counter else 'All independent exact comparisons and Bellman certificates passed',counterexample=counter)
    Path('research/verification_independent_exact_results.json').write_text(json.dumps(plain(out),indent=2))
    Path('research/verification_independent_cases.json').write_text(json.dumps(plain(cases),indent=2))
    Path('research/verification_independent_certificates.json').write_text(json.dumps(plain([dict(case=x[3],certificate=x[4]) for x in best]),indent=2))
    print(plain({k:v for k,v in out.items() if k!='counterexample'}),flush=True)
    if counter:print(plain(counter),flush=True)


if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 700)
