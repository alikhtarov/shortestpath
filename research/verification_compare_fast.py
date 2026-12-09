"""Compare the independently written numerical sparse solver to exact cases.

Tolerance-based agreements are numerical evidence, not exact certificates.
Rejected cases remain in the reported denominator and are never successes.
"""
from pathlib import Path
from fractions import Fraction as Q
import json, math
from verification_sparse_fast import solve, NumericalDegeneracyError


def main():
    cases=json.loads(Path('research/verification_independent_cases.json').read_text())
    out=dict(corpus_size=len(cases),accepted=0,rejected=0,errors=[],families={},
             rejection_reasons={},max_abs_error=0.0,max_rel_error=0.0,
             max_vertices_per_road=0.0,max_edges_per_road=0.0,path_checks=0)
    for c in cases:
        fam=c['family'];f=out['families'].setdefault(fam,dict(accepted=0,rejected=0,errors=0))
        lines=[[float(Q(x)) for x in row] for row in c['lines']]
        S=[float(Q(x)) for x in c['S']];T=[float(Q(x)) for x in c['T']]
        try:
            r=solve(lines,S,T)
            assert math.isfinite(r['distance']), ('nonfinite_answer',r['status'])
            val=float(Q(c['distance']));err=abs(r['distance']-val);rel=err/max(abs(val),1)
            assert rel<=1e-8,('distance_mismatch',c['distance'],r['distance'],rel)
            points=r['path'];ids=r['path_roads']
            assert len(ids)+1==len(points),('path_shape',len(points),len(ids))
            assert math.dist(points[0],S)<1e-8 and math.dist(points[-1],T)<1e-8,'path_terminals'
            length=0.0
            for a,b,i in zip(points,points[1:],ids):
                A,B,C=lines[i];norm=math.hypot(A,B)
                for p in (a,b):
                    assert abs(A*p[0]+B*p[1]-C)/norm<1e-8*(1+math.hypot(*p)),('road_incidence',i,p)
                length+=math.dist(a,b)
            assert abs(length-r['distance'])<1e-8*(1+length),'path_length'
            out['accepted']+=1;f['accepted']+=1;out['path_checks']+=1
            out['max_abs_error']=max(out['max_abs_error'],err);out['max_rel_error']=max(out['max_rel_error'],rel)
            n=len(lines)
            out['max_vertices_per_road']=max(out['max_vertices_per_road'],r['graph_size']['vertices']/n)
            out['max_edges_per_road']=max(out['max_edges_per_road'],r['graph_size']['edges']/n)
        except NumericalDegeneracyError as e:
            out['rejected']+=1;f['rejected']+=1;key=str(e).split('(')[0].strip()
            out['rejection_reasons'][key]=out['rejection_reasons'].get(key,0)+1
        except Exception as e:
            f['errors']+=1;out['errors'].append(dict(index=c['index'],family=fam,error=repr(e)))
    Path('research/verification_fast_comparison_results.json').write_text(json.dumps(out,indent=2))
    print(json.dumps(out,indent=2),flush=True)


if __name__=='__main__':main()
