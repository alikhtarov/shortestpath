"""Independent floating-point falsification search; no manuscript helper imports."""
import math, heapq, json
import numpy as np
from scipy.spatial import ConvexHull

rng=np.random.default_rng(918726551)
stats=dict(instances=0,cc_turns=0,record_turns=0,prefix_circles=0,unused_witnesses=0,later_secant_checks=0,plane_checks=0)
worst={'secant_margin':float('inf'),'plane_margin':float('inf')}

def angular_inside(normal,lo,hi):
    theta=math.atan2(normal[1],normal[0])
    return any(lo-1e-10 <= theta+k*math.pi <= hi+1e-10 for k in (-2,-1,0,1,2))

def trial(tnum):
    nc=int(rng.integers(3,24)); ne=int(rng.integers(0,10))
    # Source and target roads plus strict separators and exterior roads.
    thetas=list(rng.uniform(-1.50,1.50,2+nc+ne))
    ns=np.array([[math.cos(a),math.sin(a)] for a in thetas])
    hs=np.zeros(len(ns)); hs[1]=ns[1,0]
    for i in range(2,2+nc):
        f=float(rng.uniform(.002,.998))
        hs[i]=f*ns[i,0]
    for i in range(2+nc,len(ns)):
        scale=10**float(rng.uniform(-2,1))
        hs[i]=(-scale if rng.random()<.5 else ns[i,0]+scale)
    n=len(ns)
    xy=[]; contacts=[]; per=[[] for _ in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            det=ns[i,0]*ns[j,1]-ns[i,1]*ns[j,0]
            if abs(det)<1e-9: return
            p=np.array([(hs[i]*ns[j,1]-ns[i,1]*hs[j])/det,(ns[i,0]*hs[j]-hs[i]*ns[j,0])/det])
            vid=len(xy); xy.append(p); contacts.append((i,j)); per[i].append(vid);per[j].append(vid)
    sid=len(xy);xy.append(np.array([0.,0.]));contacts.append((0,));per[0].append(sid)
    tid=len(xy);xy.append(np.array([1.,0.]));contacts.append((1,));per[1].append(tid)
    xy=np.array(xy); adj=[[] for _ in xy]
    for i,ids in enumerate(per):
        tangent=np.array([-ns[i,1],ns[i,0]])
        ids.sort(key=lambda v: float(xy[v]@tangent))
        for v,w in zip(ids,ids[1:]):
            d=float(np.linalg.norm(xy[v]-xy[w]));adj[v].append((w,d,i));adj[w].append((v,d,i))
    dd=[float('inf')]*len(xy);prev=[None]*len(xy);dd[sid]=0.;queue=[(0.,sid)]
    while queue:
        d,v=heapq.heappop(queue)
        if d!=dd[v]:continue
        if v==tid:break
        for w,c,line in adj[v]:
            if d+c<dd[w]:
                dd[w]=d+c;prev[w]=(v,line);heapq.heappush(queue,(d+c,w))
    verts=[tid];roads=[]
    while verts[-1]!=sid:
        v,line=prev[verts[-1]]; roads.append(line);verts.append(v)
    verts.reverse();roads.reverse()
    cset=set(range(2,2+nc)); cs=sorted(cset)
    if len(cs)>=4:
        h=ConvexHull(np.column_stack((ns[cs],hs[cs])))
        edges=set()
        for face in h.simplices:
            for z in range(3):edges.add(tuple(sorted((cs[int(face[z])],cs[int(face[(z+1)%3])]))))
    else:edges={tuple(sorted((i,j))) for i in cs for j in cs if i<j}
    for k in range(1,len(verts)-1):
        b,a=roads[k-1],roads[k]
        if b==a or b not in cset or a not in cset:continue
        stats['cc_turns']+=1
        if tuple(sorted((b,a))) not in edges:
            raise RuntimeError(('hull edge failure',tnum,k,b,a,ns.tolist(),hs.tolist()))
        lo,hi=sorted((thetas[b],thetas[a])); earlier={i for v in verts[:k] for i in contacts[v]};later={i for v in verts[k+1:] for i in contacts[v]}
        pre=all(angular_inside(ns[i],lo,hi) for i in earlier)
        post=all(angular_inside(ns[i],lo,hi) for i in later)
        if not(pre or post):raise RuntimeError(('record failure',tnum,k,b,a,ns.tolist(),hs.tolist()))
        stats['record_turns']+=1
    # Audit both temporal orientations; circle formulas are invariant under reflections.
    for reverse in (False,True):
        vv=verts[::-1] if reverse else verts
        rr=roads[::-1] if reverse else roads
        sn=-ns if reverse else ns; sh=-hs if reverse else hs
        for k in range(1,len(vv)-1):
            b,a=rr[k-1],rr[k]
            if b==a or b not in cset or a not in cset:continue
            nb,na=sn[b],sn[a];mid=nb+na;mid/=np.linalg.norm(mid)
            earlier={i for v in vv[:k] for i in contacts[v]}
            delta=math.acos(float(np.clip(nb@na,-1,1)))/2
            oriented={i:(sn[i],sh[i]) if float(sn[i]@mid)>0 else (-sn[i],-sh[i]) for i in earlier}
            if not all(float(ni@mid)>=math.cos(delta)-1e-10 for ni,hi in oriented.values()):continue
            mm=earlier-{b,a};B=nb+na;C0=1+float(nb@na);Z=xy[vv[k]]
            tis={i:(float(ni@Z)-hi)/(C0-float(ni@B)) for i in mm for ni,hi in [oriented[i]]}
            q=min(tis,key=tis.get);tau=tis[q];O=Z+tau*B;R=-tau*C0
            if R<=0:raise RuntimeError(('nonpositive radius',tnum))
            stats['prefix_circles']+=1
            if q not in rr[:k]:stats['unused_witnesses']+=1
            used_after={i for v in vv[k+1:] for i in contacts[v]}
            for i in used_after-{b,a,q}:
                margin=(abs(float(sn[i]@O)-sh[i])-R)/max(1.,R)
                worst['secant_margin']=min(worst['secant_margin'],margin);stats['later_secant_checks']+=1
                if margin < -1e-7:raise RuntimeError(('later secant failure',tnum,reverse,k,q,i,margin,ns.tolist(),hs.tolist()))
            for i in cset-{b,a,q}:
                margin=(sh[i]-(float(sn[i]@O)+R))/max(1.,R)
                worst['plane_margin']=min(worst['plane_margin'],margin);stats['plane_checks']+=1
                if margin < -1e-7:raise RuntimeError(('plane failure',tnum,reverse,k,q,i,margin,ns.tolist(),hs.tolist()))
    stats['instances']+=1

for case in range(6000):trial(case)
print(json.dumps({'stats':stats,'minimum_nontangent_margins':worst},indent=2))
