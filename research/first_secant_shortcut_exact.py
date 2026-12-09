"""Exact audit of the candidate first-secant proof for prefix-record bends.

This verifies the stronger empty-disk conclusion on actual unique geodesics,
including exterior supports and source localization. It does not replace proof.
"""
from fractions import Fraction as F
from pathlib import Path
import random,json,time,sys
from two_circle_certificate import *
from prescribed_source_adjunction_exact import audit
from contact_witness_exact import make_random,restart
from core_reference_probe import build_core
from fan_hull_counter_exact import stringify


def main(count):
    rng=random.Random(2026100911);start=time.time()
    stats=dict(seed=2026100911,trials=count,prefix_bends=0,used_minima=0,
               unused_minima=0,strict_separator_checks=0,terminal_checks=0,
               future_exterior_checks=0,future_circle_checks=0,construction_limit_hits=0)
    counter=None
    for tr in range(count):
        if tr%4==0:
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
            lo,hi=sorted([pa[b],pa[a]]);Z=intersect(rr[b],rr[a]);B=add(rr[b],rr[a]);C=1+dot(rr[b],rr[a])
            past=set(seq[:j])|{i for i,kind in enumerate(cl) if kind=='C' and i not in (b,a) and dot(rr[i],Z)>rr[i][2]}
            if not past or not all(lo<pa[i]<hi for i in past):continue
            def tau(i):return (dot(rr[i],Z)-rr[i][2])/(C-dot(rr[i],B))
            q=min(past,key=tau);t=tau(q);R=-t*C;O=add(Z,mul(t,B))
            assert R>0
            stats['prefix_bends']+=1
            if q in seq:
                stats['used_minima']+=1
                assert q==seq[j-1],('prefix_collapse',tr,seq,j,q)
            else:
                stats['unused_minima']+=1
                opened=restart(rr,S,T,seq,sg,q,j)
                assert opened['contact_support']==b,('unused_prefix_collapse',tr,seq,j,q)
            for i,kind in enumerate(cl):
                if kind not in ('C','S','T'):continue
                if kind=='C':stats['strict_separator_checks']+=1
                else:stats['terminal_checks']+=1
                if rr[i][2]<dot(rr[i],O)+R:
                    counter=dict(kind='lower_plane',trial=tr,roads=rr,source=S,target=T,sequence=seq,
                                 params=pa,classes=cl,pair=[b,a],q=q,center=O,radius=R,violator=i)
                    break
            if counter:break
            for i in seq[j+2:]:
                stats['future_circle_checks']+=1
                stats['future_exterior_checks']+=cl[i] in ('E','F')
                if abs(rr[i][2]-dot(rr[i],O))<R:
                    counter=dict(kind='future_secant',trial=tr,roads=rr,source=S,target=T,sequence=seq,
                                 params=pa,classes=cl,pair=[b,a],q=q,center=O,radius=R,violator=i)
                    break
            if counter:break
        if counter:break
    stats.update(trials_run=tr+1,seconds=time.time()-start,
                 status='Counterexample' if counter else 'All exact prefix-collapse, lower-plane, and future-road disk checks passed',
                 counterexample=counter)
    Path('research/first_secant_shortcut_validation.json').write_text(json.dumps(stringify(stats),indent=2))
    print(stringify({k:v for k,v in stats.items() if k!='counterexample'}),flush=True)
    if counter:print(stringify(counter),flush=True)


if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 1500)
