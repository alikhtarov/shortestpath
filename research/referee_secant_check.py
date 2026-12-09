from fractions import Fraction as F
from itertools import combinations, product
import heapq, json, math, random

def dot(x,y): return x[0]*y[0]+x[1]*y[1]
def cross(x,y): return x[0]*y[1]-x[1]*y[0]
def add(x,y): return (x[0]+y[0],x[1]+y[1])
def sub(x,y): return (x[0]-y[0],x[1]-y[1])
def scale(s,x): return (s*x[0],s*x[1])
def J(x): return (-x[1],x[0])
def intersect(l,r):
    n,h=l; m,k=r; d=cross(n,m)
    if d==0: return None
    return ((h*m[1]-n[1]*k)/d,(n[0]*k-h*m[0])/d)
def inside(n,b,a):
    orient=1 if cross(b,a)>0 else -1
    if orient*cross(b,n)>0 and orient*cross(n,a)>0: return 1
    if orient*cross(b,n)<0 and orient*cross(n,a)<0: return -1
    return 0
def det3(rows):
    a,b,c=rows
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def signed_generic(lines):
    for inds in combinations(range(len(lines)),4):
        p=[(*lines[i][0],lines[i][1]) for i in inds]
        for signs in product((-1,1),repeat=3):
            r=[tuple(signs[j]*p[j+1][k]-p[0][k] for k in range(3)) for j in range(3)]
            if det3(r)==0: return False
    return True
def graph(lines,S,T):
    pts=[]; inc=[]; lists=[[] for _ in lines]
    seen=set()
    for i,j in combinations(range(len(lines)),2):
        P=intersect(lines[i],lines[j])
        if P is None or P in seen: return None
        seen.add(P); v=len(pts); pts.append(P); inc.append({i,j})
        lists[i].append(v); lists[j].append(v)
    terminals=[]
    for P in (S,T):
        if P in seen: return None
        ids=[i for i,(n,h) in enumerate(lines) if dot(n,P)==h]
        if len(ids)!=1: return None
        v=len(pts); terminals.append(v); pts.append(P); inc.append(set(ids)); lists[ids[0]].append(v)
    adj=[[] for _ in pts]
    for i,vs in enumerate(lists):
        w=J(lines[i][0]); vs.sort(key=lambda v:dot(w,pts[v]))
        for u,v in zip(vs,vs[1:]):
            d=abs(dot(w,sub(pts[v],pts[u])))
            adj[u].append((v,d,i)); adj[v].append((u,d,i))
    si,ti=terminals; dist={si:F(0)}; prev={}; heap=[(F(0),si)]
    while heap:
        d,u=heapq.heappop(heap)
        if d!=dist[u]: continue
        if u==ti: break
        for v,w,i in adj[u]:
            nd=d+w
            if v not in dist or nd<dist[v]:
                dist[v]=nd; prev[v]=(u,i); heapq.heappush(heap,(nd,v))
    nodes=[ti]; roads=[]
    while nodes[-1]!=si:
        u,i=prev[nodes[-1]]; nodes.append(u); roads.append(i)
    nodes.reverse(); roads.reverse()
    return pts,inc,nodes,roads,dist[ti]

counts={k:0 for k in ['attempts','accepted_arrangements','prefix_turns','used_q','unused_q','past_contacts','future_contacts','separator_support_tests','sources_at_tangency','prefix_arrangements','generic_prefix_arrangements']}
examples={}
def audit(lines,S,T,forced_path=None):
    g=graph(lines,S,T)
    if g is None:return
    pts,inc,nodes,roads,dist=g
    if forced_path is not None:
        # Include every unused-road crossing on each proposed segment.
        route=[S]+[intersect(lines[i],lines[j]) for i,j in zip(forced_path,forced_path[1:])]+[T]
        lookup={p:i for i,p in enumerate(pts)}; nn=[lookup[S]]; rr=[]; length=F(0)
        for road,A,B in zip(forced_path,route,route[1:]):
            d=sub(B,A); coord=lambda P:dot(d,sub(P,A)); top=dot(d,d)
            onseg=sorted((p for p in pts if dot(lines[road][0],p)==lines[road][1] and 0<coord(p)<=top),key=coord)
            for p in onseg: nn.append(lookup[p]); rr.append(road)
            length+=abs(dot(J(lines[road][0]),d))
        assert length==dist,(length,dist)
        nodes,roads=nn,rr
    sep={}
    for i,(n,h) in enumerate(lines):
        s=dot(n,S)-h; t=dot(n,T)-h
        if s*t<0: sep[i]=(n,h) if s<0 else (scale(-1,n),-h)
    counts['accepted_arrangements']+=1
    any_prefix=False
    for k in range(1,len(nodes)-1):
        b,a=roads[k-1],roads[k]
        if b==a or b not in sep or a not in sep:continue
        nb,hb=sep[b]; na,ha=sep[a]
        past=set().union(*(inc[v] for v in nodes[:k]))
        M=past-{b,a}; orient={i:inside(lines[i][0],nb,na) for i in M}
        if not all(orient.values()): continue
        any_prefix=True
        assert M
        counts['prefix_turns']+=1
        Z=pts[nodes[k]]; B=add(nb,na); C0=1+dot(nb,na)
        tau={}; nl={}
        for i in M:
            sign=orient[i]; ni=scale(sign,lines[i][0]); hi=sign*lines[i][1]
            Q=C0-dot(ni,B); assert Q<0
            assert dot(ni,Z)>hi
            tau[i]=(dot(ni,Z)-hi)/Q; nl[i]=(ni,hi)
        q=min(tau,key=tau.get)
        if sum(x==tau[q] for x in tau.values())>1: continue
        O=add(Z,scale(tau[q],B)); R=-tau[q]*C0
        assert R>0
        for i in M|{b,a}:
            n,h=lines[i]; assert abs(dot(n,O)-h)>=R
            counts['past_contacts']+=1
        nq,hq=nl[q]; handed=1 if cross(nb,na)>0 else -1
        ey=scale(handed,J(nq)); xy=lambda P:(dot(nq,sub(P,O))/R,dot(ey,sub(P,O))/R)
        used=[j for j in range(k) if roads[j]==q]
        if used:
            j=used[0]; A=pts[nodes[j]]; Bp=pts[nodes[j+1]]
            U=scale(F(1,2),add(A,Bp))
            if xy(U)[1]==0: U=add(scale(F(1,3),A),scale(F(2,3),Bp))
            L=abs(dot(J(nq),sub(Bp,U)))
            for z in range(j+1,k):L+=abs(dot(J(lines[roads[z]][0]),sub(pts[nodes[z+1]],pts[nodes[z]])))
            counts['used_q']+=1
            active=roads[j:k]
        else:
            js=[j for j in range(k) if q in inc[nodes[j]]]
            assert len(js)==1
            j=js[0]; U=pts[nodes[j]]; L=F(0)
            for z in range(j,k): L+=abs(dot(J(lines[roads[z]][0]),sub(pts[nodes[z+1]],pts[nodes[z]])))
            assert U==intersect(lines[q],lines[b])
            counts['unused_q']+=1
            active=roads[j:k]
            examples.setdefault('unused_q',{'lines':lines,'S':S,'T':T,'path_roads':roads,'turn':(b,a),'q':q,'circle':(O,R),'U':U})
        x,s=xy(U); assert x==1 and s<0
        assert set(active)<={q,b}
        fz=abs(cross(nb,na))/C0
        assert L/R==fz+s
        if dot(sub(S,O),sub(S,O))==R*R:
            counts['sources_at_tangency']+=1
        for i in set().union(*(inc[v] for v in nodes[k+1:])):
            n,h=lines[i]; assert abs(dot(n,O)-h)>=R,('future secant',lines,S,T,roads,q,O,R,i)
            counts['future_contacts']+=1
        for i,(n,h) in sep.items():
            assert h>=dot(n,O)+R,('hull support',lines,S,T,roads,q,O,R,i)
            counts['separator_support_tests']+=1
    if any_prefix:
        counts['prefix_arrangements']+=1
        assert signed_generic(lines),('nongeneric relevant arrangement',lines)
        counts['generic_prefix_arrangements']+=1
    return dist

def pyth(p,q):
    return (F(q*q-p*p,q*q+p*p),F(2*p*q,q*q+p*p))

q=((F(1),F(0)),F(1)); b=((F(3,5),F(-4,5)),F(1)); a=((F(3,5),F(4,5)),F(1)); c=((F(4,5),F(-3,5)),F(5))
special=[q,b,a,c]
assert signed_generic(special)
assert audit(special,(F(1),F(0)),(F(7),F(1)),[0,1,2,3])==9
examples['tangent_source']={'lines':special,'S':(F(1),F(0)),'T':(F(7),F(1)),'forced_path':[0,1,2,3],'distance':F(9)}

normals=list(set(pyth(p,q) for p in range(-9,10) for q in range(1,10) if math.gcd(abs(p),q)==1))
normals.sort()
rng=random.Random(9102026)
for z in range(1400):
    counts['attempts']+=1
    N=rng.randint(5,9); ns=[]
    while len(ns)<N:
        n=rng.choice(normals)
        if all(cross(n,m) for m in ns):ns.append(n)
    lines=[(n,F(rng.randint(-1000,1000),37)) for n in ns]
    S=add(scale(lines[0][1],ns[0]),scale(F(rng.randint(-100,100),7),J(ns[0])))
    T=add(scale(lines[-1][1],ns[-1]),scale(F(rng.randint(-100,100),7),J(ns[-1])))
    audit(lines,S,T)

# Directly exercise both first-secant configurations, which cannot occur in
# an actual shortest-path instance if the lemma is right. Every input and
# every asserted squared-length comparison here is an exact rational.
direct={'case_1':0,'case_2':0,'near_tangency':0}
for case in (1,2):
    for z in range(700):
        tb=-F(rng.randint(1,9),10); ta=F(rng.randint(1,9),10)
        nb=pyth(tb.numerator,tb.denominator); na=pyth(ta.numerator,ta.denominator)
        Z=intersect((nb,F(1)),(na,F(1)))
        s=tb*F(rng.randint(1,9),10); U=(F(1),s)
        r=F(rng.randint(1,99),100)
        te=(-1/ta)*(1-r)+tb*r if case==1 else ta*(1-r)+(-1/tb)*r
        m=pyth(te.numerator,te.denominator)
        low=max(dot(m,Z),dot(m,U)); assert -1<low<1
        if z<200:
            k=1-(1-low)*F(1,10**80);direct['near_tangency']+=1
        else:k=low+(1-low)*F(rng.randint(1,999),1000)
        assert -1<k<1 and dot(m,Z)<k and dot(m,U)<k
        if case==1:
            X=intersect(((F(1),F(0)),F(1)),(m,k)); v=J(m)
            assert X[1]<s<0 and dot(v,X)>0
            FX=-X[1]
        else:
            X=intersect((nb,F(1)),(m,k));v=scale(-1,J(m))
            assert dot(J(nb),sub(X,Z))>0 and dot(v,X)>0
            FX=dot(J(nb),X);assert FX>0
        assert all(dot(n,v)>0 for n in ((F(1),F(0)),nb,na))
        t=1+max(F(0),*((1-dot(n,X))/dot(n,v) for n in ((F(1),F(0)),nb,na)))
        Y=add(X,scale(t,v));assert dot(m,Y)==k
        assert Y[0]>1 and dot(nb,Y)>1 and dot(na,Y)>1
        assert dot(X,X)-1==FX*FX
        assert dot(Y,Y)-1>(FX+t)**2
        if case==1:
            route=(s-X[1])+t
        else:
            qb=(F(1),tb)
            route=(s-tb)+dot(J(nb),sub(X,qb))+t
        assert route==s+FX+t
        direct['case_'+str(case)]+=1

with open('research/referee_secant_independent_results.json','w') as f:
    json.dump({'counts':counts,'direct':direct,'examples':examples},f,default=str,indent=2)
print(json.dumps(counts,indent=2))
print(json.dumps(direct,indent=2))
print('examples saved: '+', '.join(examples))
