"""Exact independent check of both first-secant shortcut formulas.

The square-root inequality is checked by squaring positive rational quantities.
"""
from fractions import Fraction as F
from pathlib import Path
import random,json,time,sys
from two_circle_certificate import *
from fan_hull_counter_exact import stringify


def main(count):
    rng=random.Random(2026100912);start=time.time();stats=dict(seed=2026100912,cases=count,lower=0,upper=0,near_tangency=0)
    examples=[]
    for tr in range(count):
        while True:
            ub=-F(rng.randint(1,300),100);ua=F(rng.randint(1,300),100)
            if 1+ub*ua>0:break
        b=(*normal(ub),F(1));a=(*normal(ua),F(1));q=(F(1),F(0),F(1))
        Z=intersect(b,a);s=ub*F(rng.randint(1,99),100);S=(F(1),s)
        lower=bool(tr%2)
        if lower:um=ub+(-1/ua-ub)*F(rng.randint(1,99),100)
        else:um=ua+(-1/ub-ua)*F(rng.randint(1,99),100)
        nm=normal(um);lower_h=max(dot(nm,Z),dot(nm,S),F(-1))
        assert lower_h<1
        eps=F(1,10**30) if tr%5==0 else F(rng.randint(1,99),100)
        h=1-eps*(1-lower_h);e=(*nm,h)
        assert -1<h<1 and dot(nm,Z)<h and dot(nm,S)<h
        v=tangent(e) if lower else mul(-1,tangent(e))
        assert v[0]>0
        Q=intersect(q,e)
        needed=max(F(0),(1-dot(b,Q))/dot(b,v),(1-dot(a,Q))/dot(a,v))
        Y=add(Q,mul(needed+F(rng.randint(1,20)),v))
        assert Y[0]>1 and dot(b,Y)>1 and dot(a,Y)>1
        if lower:
            assert Q[1]<s<0
            cost=s-Q[1]+dot(v,sub(Y,Q));stats['lower']+=1
        else:
            V=intersect(q,b);X=intersect(b,e)
            assert dot(tangent(b),sub(X,Z))>0 and dot(v,sub(Y,X))>0
            cost=s-V[1]+dot(tangent(b),sub(X,V))+dot(v,sub(Y,X));stats['upper']+=1
        # cost < sqrt(|Y|^2-1)+s; both sides after subtracting s are positive.
        gap=dot(Y,Y)-1-(cost-s)**2
        assert cost-s>0 and gap>0,(tr,ub,ua,um,h,S,Y,cost,gap)
        stats['near_tangency']+=tr%5==0
        if len(examples)<4:examples.append(dict(source=S,b=b,a=a,secant=e,contact=Y,shortcut_length=cost,squared_gap=gap,lower=lower))
    stats.update(seconds=time.time()-start,status='Both strict shortcut inequalities passed exactly',examples=examples)
    Path('research/secant_length_inequality_validation.json').write_text(json.dumps(stringify(stats),indent=2))
    print(stringify({k:v for k,v in stats.items() if k!='examples'}),flush=True)


if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 1000)
