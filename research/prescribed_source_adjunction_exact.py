"""Prescribed-angle source adjunction: exact existence and bound audits.

The source may be moved along its first positive segment. This lets a fixed
finite bundle of prescribed intermediate directions be added at the source
without improving a unique reference path. Opening the bundle then prepends
either a separating road, or a separating road and an exterior chain.

This intentionally slow reference builder uses full-arrangement Dijkstra.
It is not a subquadratic algorithm for an input arrangement.
"""
from fractions import Fraction as F
from pathlib import Path
import heapq,json,random,time,sys
from two_circle_certificate import *
from arbitrary_runs_gadget_exact import local_coefficients


def audit(roads,S,T):
    points={S:0,T:1};inc=[set() for _ in roads]
    for i,a in enumerate(roads):
        if dot(a,S)==a[2]:inc[i].add(0)
        if dot(a,T)==a[2]:inc[i].add(1)
        for j,b in enumerate(roads[:i]):
            p=intersect(a,b)
            if p is not None:
                k=points.setdefault(p,len(points));inc[i].add(k);inc[j].add(k)
    pp=list(points);adj=[[] for _ in pp]
    for i,(road,ids) in enumerate(zip(roads,inc)):
        e=tangent(road);ids=sorted(ids,key=lambda k:dot(e,pp[k]))
        for a,b in zip(ids,ids[1:]):
            w=abs(dot(e,sub(pp[b],pp[a])))
            adj[a].append((b,w,i));adj[b].append((a,w,i))
    ds={0:F(0)};ways={0:1};prev={};queue=[(F(0),0)]
    while queue:
        d,u=heapq.heappop(queue)
        if ds[u]!=d:continue
        if u==1:
            seq=[];v=1
            while v:v,i=prev[v];seq.append(i)
            seq.reverse();seq=[i for j,i in enumerate(seq) if not j or i!=seq[j-1]]
            return d,seq,ways[u]
        for v,w,i in adj[u]:
            nd=d+w
            if v not in ds or nd<ds[v]:
                ds[v]=nd;ways[v]=ways[u];prev[v]=(u,i);heapq.heappush(queue,(nd,v))
            elif nd==ds[v]:ways[v]=min(2,ways[v]+ways[u])
    raise ValueError('Disconnected')


def stable_bundle(roads,S,T,params,newparams,signs):
    q,r=roads[:2];X=intersect(q,r)
    assert sum(dot(a,X)==a[2] for a in roads)==2
    assert all(min(params[:2])<p<max(params[:2]) for p in newparams)
    for power in range(0,25):
        U=add(X,mul(F(1,10**power),sub(S,X)))
        extra=[(*normal(p),dot(normal(p),U)) for p in newparams]
        d,seq,ways=audit(roads+extra,U,T)
        cost,lens=signed_route(roads,U,T,signs)
        if d==cost and seq==list(range(len(roads))) and ways==1:
            assert min(lens)>0
            return U,power
    raise AssertionError(('stable source bundle search exhausted',params,newparams))


def local_chain(p,c,es):
    """Return local negative E heights; last es is the old source road."""
    q=es[-1];sg=-1 if q>p else 1
    aa,bb,lam=local_coefficients(es[0],p,c)
    for power in range(1,16):
        base=10**power
        ep=[F(base**j) for j in range(len(es))]
        rr=[(*normal(p),F(0)),(*normal(c),lam)]+[(*normal(e),-x) for e,x in zip(es,ep)]
        X=intersect(rr[-2],rr[-1])
        # The last incoming road is c when the chain has only one E road.
        X=add(X,mul(sg,tangent(rr[-1])))
        signs=[-sg,sg]+[sg]*len(es)
        val,ll=signed_route(rr,(F(0),F(0)),X,signs)
        if min(ll)<=0:continue
        verts=[(F(0),F(0))]+[intersect(a,b) for a,b in zip(rr,rr[1:])]+[X]
        if not all(dot(e,z)>=e[2] for e in [rr[0]]+rr[2:] for z in verts):continue
        direct=[rr[0]]+rr[2:]
        dd,dl=signed_route(direct,(F(0),F(0)),X,[sg]*len(direct))
        if min(dl)<=0:continue
        assert val-dd==-bb/2
        d,seq,ways=audit(rr,(F(0),F(0)),X)
        assert d==val and seq==list(range(len(rr))) and ways==1
        return lam,ep,signs,power
    raise AssertionError(('local E chain search exhausted',p,c,es))


def prepend(roads,S,T,params,signs,classes,p,c=None,extras=()):
    """C-only if c=None; otherwise p,C(c),E(extras),E(old q),old tail."""
    q,r=params[:2]
    assert classes[1] in ('C','T')
    newparams=[p] if c is None else [p,c]+list(extras)
    assert not set(newparams)&set(params) and len(set(newparams))==len(newparams)
    if c is not None:
        ordered=[r,p,c]+list(extras)+[q]
        assert ordered==sorted(ordered,reverse=q<r)
    U,bundle_power=stable_bundle(roads,S,T,params,newparams,signs)
    if c is None:
        newsg=[-signs[0]]+signs
        newcl=['S','C']+classes[1:]
        newpa=[p]+params
    else:
        lam,eps,local_signs,chain_power=local_chain(p,c,list(extras)+[q])
        newsg=local_signs[:-1]+signs
        newcl=['S','C']+['E']*(1+len(extras))+classes[1:]
        newpa=[p,c]+list(extras)+params
    size=sum(abs(v) for v in sub(T,U))
    for power in range(1,61):
        rho=size/F(10**power)
        if c is None:
            changed=[(*roads[0][:2],roads[0][2]+rho)]+roads[1:]
            trial=[(*normal(p),dot(normal(p),U))]+changed
        else:
            inserted=[(*normal(p),dot(normal(p),U)),(*normal(c),dot(normal(c),U)+rho*lam)]
            inserted += [(*normal(e),dot(normal(e),U)-rho*x) for e,x in zip(extras,eps)]
            changed=[(*roads[0][:2],roads[0][2]-rho*eps[-1])]+roads[1:]
            trial=inserted+changed
        if any(not (dot(a,U)<a[2]<dot(a,T)) for a,k in zip(trial,newcl) if k=='C'):continue
        if any(not (a[2]<min(dot(a,U),dot(a,T))) for a,k in zip(trial,newcl) if k=='E'):continue
        if any(not (max(dot(a,U),dot(a,T))<a[2]) for a,k in zip(trial,newcl) if k=='F'):continue
        val,ll=signed_route(trial,U,T,newsg)
        if min(ll)<=0:continue
        d,seq,ways=audit(trial,U,T)
        if d==val and seq==list(range(len(trial))) and ways==1:
            return trial,U,T,newpa,newsg,newcl,dict(bundle_power=bundle_power,opening_power=power)
    raise AssertionError(('source adjunction search exhausted',newpa,newcl))


def reverse_reference(roads,S,T,params,signs,classes):
    # Reverse the path, reflect x, and negate road normals. Rational normal
    # parameters remain in (-1,1); source/target exterior sides interchange.
    flip={'S':'T','T':'S','C':'C','E':'F','F':'E'}
    return ([(a[0],-a[1],-a[2]) for a in roads[::-1]],(-T[0],T[1]),(-S[0],S[1]),
            [-p for p in params[::-1]],[-s for s in signs[::-1]],
            [flip[k] for k in classes[::-1]])


def main(count):
    seed=2026100826;rng=random.Random(seed);start=time.time()
    stats=dict(seed=seed,trials=count,steps=0,max_roads=0,max_bundle_power=0,max_opening_power=0,
               reversed_formal_routes=0,strict_global_bounds=0,max_exterior_runs=0,
               target_adjunction_steps=0)
    for trial in range(count):
        params=[F(-4,5),F(4,5)]
        if trial%2:params.reverse()
        ns=[normal(p) for p in params];signs=[1,-1] if params[0]<params[1] else [-1,1]
        roads=[(*n,F(0)) for n in ns]
        S=mul(-signs[0],tangent(ns[0]));T=mul(signs[1],tangent(ns[1]))
        classes=['S','T']
        # Ensure a positive C support next to the target, so adjunction may
        # also be applied there after reflection and path reversal.
        p=(params[0]+params[1])/2
        roads,S,T,params,signs,classes,_=prepend(roads,S,T,params,signs,classes,p)
        for j in range(rng.randint(2,5)):
            reverse=bool(rng.randrange(2))
            if reverse:
                roads,S,T,params,signs,classes=reverse_reference(roads,S,T,params,signs,classes)
            q,r=params[:2]
            if rng.randrange(3)==0:
                p=r+(q-r)*F(rng.randint(2,8),10)
                args=dict(p=p)
            else:
                k=rng.randint(0,2)
                pieces=sorted(rng.sample(range(1,20),k+2))
                vals=[r+(q-r)*F(x,20) for x in pieces]
                args=dict(p=vals[0],c=vals[1],extras=vals[2:])
            if set([args['p']]+([] if 'c' not in args else [args['c']]+args['extras']))&set(params):
                if reverse:roads,S,T,params,signs,classes=reverse_reference(roads,S,T,params,signs,classes)
                continue
            roads,S,T,params,signs,classes,data=prepend(roads,S,T,params,signs,classes,**args)
            stats['steps']+=1
            stats['target_adjunction_steps']+=reverse
            stats['max_bundle_power']=max(stats['max_bundle_power'],data['bundle_power'])
            stats['max_opening_power']=max(stats['max_opening_power'],data['opening_power'])
            if reverse:roads,S,T,params,signs,classes=reverse_reference(roads,S,T,params,signs,classes)
        stats['max_roads']=max(stats['max_roads'],len(roads))
        stats['max_exterior_runs']=max(stats['max_exterior_runs'],sum(k in ('E','F') and classes[j-1]!=k for j,k in enumerate(classes)))
        U,V=(F(0),F(0)),(F(1),F(0));rr=[]
        for n,k in zip([a[:2] for a in roads],classes):
            if k=='S':h=F(0)
            elif k=='T':h=n[0]
            elif k=='C':h=n[0]*F(rng.randint(1,99),100)
            elif k=='E':h=-F(rng.randint(1,99),100)
            else:h=n[0]+F(rng.randint(1,99),100)
            rr.append((*n,h))
        val,ll=signed_route(rr,U,V,signs)
        actual=explicit_distance(rr,U,V)
        assert actual<=val,(trial,params,classes,actual,val)
        stats['reversed_formal_routes']+=min(ll)<0
        stats['strict_global_bounds']+=actual<val
    stats.update(seconds=time.time()-start,status='Unique prescribed-angle references and independent signed bounds checked exactly')
    Path('research/prescribed_source_adjunction_validation.json').write_text(json.dumps(stats,indent=2));print(stats,flush=True)


if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 100)
