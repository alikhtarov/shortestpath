"""Audit source localization and the next-separating-support obstruction.

Includes C predecessors and unused inside witnesses. Following exterior roads
are oriented inward, including originally target-side roads. This is a finite
audit of the proof, not a general sparse-graph algorithm.
"""
from fractions import Fraction as F
from pathlib import Path
import random,json,time,sys
from two_circle_certificate import *
from prescribed_source_adjunction_exact import audit
from core_reference_probe import build_core
from fan_hull_counter_exact import stringify


def make_random(rng):
    n=rng.randint(7,18);pa=[F(x,101) for x in rng.sample(range(-99,100),n)]
    ns=[normal(u) for u in pa];S,T=(F(0),F(0)),(F(1),F(0))
    rr=[(*ns[0],F(0)),(*ns[1],ns[1][0])];cl=['S','T']
    for nn in ns[2:]:
        kind=rng.choice(['C','C','C','E','F'])
        h=nn[0]*F(rng.randint(1,99),100) if kind=='C' else -F(rng.randint(1,99),1000) if kind=='E' else nn[0]+F(rng.randint(1,99),1000)
        rr.append((*nn,h));cl.append(kind)
    D,seq,ways=audit(rr,S,T)
    vv=[S]+[intersect(rr[a],rr[b]) for a,b in zip(seq,seq[1:])]+[T]
    sg=[1 if dot(tangent(rr[i]),sub(b,a))>0 else -1 for i,a,b in zip(seq,vv,vv[1:])]
    return rr,S,T,pa,sg,cl,seq,ways


def restart(rr,S,T,seq,sg,witness,bend):
    vv=[S]+[intersect(rr[a],rr[b]) for a,b in zip(seq,seq[1:])]+[T]
    for j,i in enumerate(seq[:bend+1]):
        if i==witness:return None
        X=intersect(rr[i],rr[witness])
        if X is None:continue
        e=mul(sg[j],tangent(rr[i]));u=dot(e,sub(X,vv[j]));length=dot(e,sub(vv[j+1],vv[j]))
        if not 0<u<length:continue
        sign=1 if cross(rr[witness],rr[i])>0 else -1
        travel=mul(sign,tangent(rr[witness]));local=[rr[witness]]+[rr[k] for k in seq[j:]]
        signs=[sign]+sg[j:];scale=abs(T[0]-X[0])+abs(T[1]-X[1])
        for power in range(1,61):
            U=sub(X,mul(scale/F(10**power),travel))
            if not dot(rr[i],U)<rr[i][2]<dot(rr[i],T):continue
            A,ll=signed_route(local,U,T,signs)
            if min(ll)<=0:continue
            D,path,ways=audit(local,U,T)
            if D==A and path==list(range(len(local))) and ways==1:
                return dict(contact_support=i,power=power,contact=X,new_source=U,roads=local,signs=signs,length=D)
        raise AssertionError('Contact-localization opening exhausted')
    raise AssertionError('No interior first contact found')


def independent_outward_bound(rr,seq,sg,cl,j,k,rng):
    # Orient every exterior normal inward; its travel sign changes if flipped.
    roads=[];signs=[];kinds=[]
    for i,s in zip(seq,sg):
        flip=cl[i]=='F';r=rr[i]
        roads.append(tuple(-x for x in r) if flip else r)
        signs.append(-s if flip else s);kinds.append('E' if flip else cl[i])
    ns=[r[:2] for r in roads];S,T=(F(0),F(0)),(F(1),F(0));test=[]
    for pos,(n,kind) in enumerate(zip(ns,kinds)):
        h=F(0) if pos==0 else n[0] if pos==len(ns)-1 else min(F(0),n[0])-F(rng.randint(1,99),100) if kind=='E' else n[0]*F(rng.randint(1,99),100)
        assert pos in (0,len(ns)-1) or kind=='E' or n[0]>0
        test.append((*n,h))
    formal=test[:j]+[test[k]]+test[j+1:]
    B=signed_route(formal,S,T,signs)[0]
    D=explicit_distance(test[:j]+test[j+1:],S,T)
    assert D<=B,(D,B,seq,j,k)


def main(count):
    rng=random.Random(2026100905);start=time.time()
    stats=dict(seed=2026100905,trials=count,eligible_bends=0,C_predecessors=0,
               E_predecessors=0,terminal_predecessors=0,target_continuations=0,
               following_target_exterior=0,inside_witnesses=0,unused_witnesses=0,
               source_chain_checks=0,independent_bounds=0,contact_openings=0,
               construction_limit_hits=0)
    examples=[]
    for tr in range(count):
        if tr%3==0:
            try:rr,S,T,pa,sg,cl=build_core(rng,rng.randint(1,4))
            except AssertionError as err:
                if 'search exhausted' not in str(err):raise
                stats['construction_limit_hits']+=1;continue
            seq=list(range(len(rr)));ways=1
        else:rr,S,T,pa,sg,cl,seq,ways=make_random(rng)
        if ways!=1:continue
        for j in range(1,len(seq)-2):
            b,a=seq[j:j+2]
            if cl[b]!='C' or cl[a]!='C':continue
            low,high=sorted([pa[b],pa[a]]);Z=intersect(rr[b],rr[a]);B=add(rr[b],rr[a]);C=1+dot(rr[b],rr[a])
            contacted=[i for i,kind in enumerate(cl) if kind=='C' and dot(rr[i],Z)>rr[i][2]]+seq[:j]
            if not all(low<pa[i]<high for i in contacted):continue
            k=j+2
            while k<len(seq)-1 and cl[seq[k]] in ('E','F'):k+=1
            c=seq[k]
            if not (pa[c]<pa[b] if pa[b]<pa[a] else pa[c]>pa[b]):continue
            if k<len(seq)-1 and cl[c]!='C':continue
            stats['eligible_bends']+=1;stats['target_continuations']+=k==len(seq)-1
            stats['following_target_exterior']+=any(cl[i]=='F' for i in seq[j+2:k])
            def tau(i):return (dot(rr[i],Z)-rr[i][2])/(C-dot(rr[i],B))
            q,p=seq[0],seq[j-1];assert tau(c)<=tau(q)
            if cl[p]=='C':
                stats['C_predecessors']+=1
                assert tau(c)<=tau(p)<=tau(q)
                stats['source_chain_checks']+=1
            elif j==1:stats['terminal_predecessors']+=1
            else:stats['E_predecessors']+=1
            independent_outward_bound(rr,seq,sg,cl,j,k,rng);stats['independent_bounds']+=1
            for d,kind in enumerate(cl):
                if kind!='C' or not low<pa[d]<high or dot(rr[d],Z)<=rr[d][2]:continue
                assert tau(c)<=tau(d),(tr,b,a,c,d,tau(c),tau(d))
                stats['inside_witnesses']+=1
                if d not in seq:
                    stats['unused_witnesses']+=1
                    if stats['contact_openings']<60:
                        example=restart(rr,S,T,seq,sg,d,j)
                        assert example is not None;stats['contact_openings']+=1
                        if len(examples)<3:examples.append(example)
    stats.update(seconds=time.time()-start,status='All exact next-support inequalities, outward bounds, and contact openings passed',examples=examples)
    Path('research/contact_witness_validation.json').write_text(json.dumps(stringify(stats),indent=2))
    print(stringify({k:v for k,v in stats.items() if k!='examples'}),flush=True)


if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 600)
