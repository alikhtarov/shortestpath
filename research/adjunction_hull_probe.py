"""Adversarial exact check of the still-conjectural terminal-strip graph.

Use prescribed-angle adjunction to construct known UNIQUE optima with many
interleaved E runs. Test their positive C-C bends against the candidate hulls
using exact one-dimensional supporting-plane intervals, avoiding floating
3D hull construction on these scale-separated references.
"""
from fractions import Fraction as F
from pathlib import Path
import random,json,time,sys
from two_circle_certificate import *
from prescribed_source_adjunction_exact import prepend,reverse_reference
from fan_hull_counter_exact import stringify


def build(rng,steps=5):
    params=[F(-4,5),F(4,5)]
    if rng.randrange(2):params.reverse()
    ns=[normal(p) for p in params];sg=[1,-1] if params[0]<params[1] else [-1,1]
    roads=[(*n,F(0)) for n in ns]
    S=mul(-sg[0],tangent(ns[0]));T=mul(sg[1],tangent(ns[1]));cl=['S','T']
    roads,S,T,params,sg,cl,_=prepend(roads,S,T,params,sg,cl,(params[0]+params[1])/2)
    for step in range(steps):
        rev=bool(rng.randrange(2))
        if rev:roads,S,T,params,sg,cl=reverse_reference(roads,S,T,params,sg,cl)
        q,r=params[:2]
        if rng.randrange(2):args=dict(p=r+(q-r)*F(rng.randint(2,18),20))
        else:
            k=rng.randint(0,2);parts=sorted(rng.sample(range(1,20),k+2))
            vals=[r+(q-r)*F(z,20) for z in parts]
            args=dict(p=vals[0],c=vals[1],extras=vals[2:])
        new=[args['p']]+([] if 'c' not in args else [args['c']]+args['extras'])
        if not set(new)&set(params):
            roads,S,T,params,sg,cl,_=prepend(roads,S,T,params,sg,cl,**args)
        if rev:roads,S,T,params,sg,cl=reverse_reference(roads,S,T,params,sg,cl)
    return roads,S,T,params,sg,cl


def lower_edge(roads,ids,a,b,flip=False):
    Z=intersect(roads[a],roads[b]);B=add(roads[a],roads[b]);C=1+dot(roads[a],roads[b])
    lo=[];hi=[];sg=-1 if flip else 1
    for i in ids:
        if i in (a,b):continue
        Q=C-dot(roads[i],B)
        assert Q!=0
        tau=-sg*(roads[i][2]-dot(roads[i],Z))/Q
        (lo if Q>0 else hi).append((tau,i))
    ll=max(lo) if lo else None;hh=min(hi) if hi else None
    return not(ll and hh and ll[0]>hh[0]),dict(lower=ll,upper=hh)


def check(roads,S,T,params,sg,cl):
    cs=[i for i,k in enumerate(cl) if k=='C']
    if len(cs)<2:return [],0
    left=min(cs,key=lambda i:params[i]);right=max(cs,key=lambda i:params[i])
    Z=intersect(roads[left],roads[right]);failures=[];tested=0
    for a,b in zip(range(len(roads)-1),range(1,len(roads))):
        if cl[a]!='C' or cl[b]!='C':continue
        tested+=1
        if a in (left,right) or b in (left,right):continue
        details=[];kept=False
        for terminal,flip in [(0,False),(len(roads)-1,True)]:
            sign=-1 if flip else 1
            active=[i for i in cs if i in (left,right) or sign*(roads[i][2]-dot(roads[i],Z))<0]
            if not(params[left]<params[terminal]<params[right]) or a not in active or b not in active:
                details.append(dict(terminal=terminal,inactive=True));continue
            mixed=(params[a]<params[terminal])!=(params[b]<params[terminal])
            good,witness=lower_edge(roads,active+[terminal],a,b,flip)
            kept |= mixed and good
            details.append(dict(terminal=terminal,mixed=mixed,lower_edge=good,witness=witness))
        if not kept:failures.append(dict(pair=(a,b),details=details))
    return failures,tested


def main(count):
    seed=2026100827;rng=random.Random(seed);start=time.time()
    stats=dict(seed=seed,trials=0,cc_bends=0,max_roads=0)
    for trial in range(count):
        data=build(rng,rng.randint(3,7));roads,S,T,params,sg,cl=data
        bad,cc=check(*data);stats['trials']+=1;stats['cc_bends']+=cc
        stats['max_roads']=max(stats['max_roads'],len(roads))
        if bad:
            out=dict(trial=trial,roads=roads,S=S,T=T,params=params,signs=sg,classes=cl,
                     failures=bad,length=signed_route(roads,S,T,sg)[0],unique=True)
            Path('research/adjunction_hull_counter.json').write_text(json.dumps(stringify(out),indent=2))
            stats.update(status='Exact counterexample found',counterexample=out)
            print('COUNTER',trial,cl,bad,flush=True);break
    else:stats['status']='Exact finite audit; no counterexample, not a proof'
    stats['seconds']=time.time()-start
    Path('research/adjunction_hull_validation.json').write_text(json.dumps(stringify(stats),indent=2));print({k:v for k,v in stats.items() if k!='counterexample'},flush=True)


if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 300)
