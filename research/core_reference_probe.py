"""Construct references with nontrivial cores, not only a two-road peak."""
from fractions import Fraction as F
from pathlib import Path
import json,random,time,sys
from two_circle_certificate import *
from prescribed_source_adjunction_exact import prepend,reverse_reference,audit
from adjunction_hull_probe import check
from fan_hull_counter_exact import stringify


def bases():
    root=Path(__file__).parent;out=[]
    d=json.loads((root/'arbitrary_runs_gadget_exact_validation.json').read_text())
    src=[('runs_'+str(s['runs']),s) for s in d['stages'][1:6]]
    src += [('virtual_valley',json.loads((root/'virtual_cross_valley_validation.json').read_text()))]
    S,T=(F(0),F(0)),(F(1),F(0))
    for name,s in src:
        rr=[tuple(map(F,r)) for r in s['roads']];seq=s['sequence'];rr=[rr[i] for i in seq]
        pa=[F(s['params'][i]) for i in seq];cl=['S']
        for r in rr[1:-1]:cl.append('E' if r[2]<dot(r,S) else 'F' if r[2]>dot(r,T) else 'C')
        cl+=['T'];vv=[S]+[intersect(a,b) for a,b in zip(rr,rr[1:])]+[T]
        sg=[1 if dot(tangent(r),sub(b,a))>0 else -1 for r,a,b in zip(rr,vv,vv[1:])]
        D,ss,ways=audit(rr,S,T)
        assert D==F(s['distance']) and ss==list(range(len(rr))) and ways==1
        out.append((name,(rr,S,T,pa,sg,cl)))
    return out


BASES=None
def build_core(rng,steps=3):
    global BASES
    if BASES is None:BASES=bases()
    name,data=rng.choice(BASES);roads,S,T,pa,sg,cl=data
    for _ in range(steps):
        rev=bool(rng.randrange(2))
        if rev:roads,S,T,pa,sg,cl=reverse_reference(roads,S,T,pa,sg,cl)
        q,r=pa[:2]
        if rng.randrange(2):args=dict(p=r+(q-r)*F(rng.randint(2,18),20))
        else:
            k=rng.randint(0,1);z=sorted(rng.sample(range(1,20),k+2))
            vals=[r+(q-r)*F(t,20) for t in z]
            args=dict(p=vals[0],c=vals[1],extras=vals[2:])
        new=[args['p']]+([] if 'c' not in args else [args['c']]+args['extras'])
        if not set(new)&set(pa):roads,S,T,pa,sg,cl,_=prepend(roads,S,T,pa,sg,cl,**args)
        if rev:roads,S,T,pa,sg,cl=reverse_reference(roads,S,T,pa,sg,cl)
    return roads,S,T,pa,sg,cl


def main(count):
    rng=random.Random(2026100902);start=time.time()
    stats=dict(seed=2026100902,attempts=count,references=0,cc_bends=0,max_roads=0,construction_limit_hits=0)
    counter=None
    for trial in range(count):
        try:data=build_core(rng,rng.randint(1,4))
        except AssertionError as err:
            if 'search exhausted' not in str(err):raise
            stats['construction_limit_hits']+=1;continue
        rr,S,T,pa,sg,cl=data;bad,nc=check(*data)
        stats['references']+=1;stats['cc_bends']+=nc;stats['max_roads']=max(stats['max_roads'],len(rr))
        if bad:
            counter=dict(trial=trial,roads=rr,source=S,target=T,params=pa,signs=sg,classes=cl,
                         missing=bad,distance=signed_route(rr,S,T,sg)[0])
            break
    stats.update(seconds=time.time()-start,status='Counterexample' if counter else 'Finite exact audit; no counterexample')
    if counter:
        stats['counterexample']=counter
        Path('research/core_reference_counter.json').write_text(json.dumps(stringify(counter),indent=2))
    Path('research/core_reference_validation.json').write_text(json.dumps(stringify(stats),indent=2))
    print(stringify({k:v for k,v in stats.items() if k!='counterexample'}),flush=True)


if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 200)
