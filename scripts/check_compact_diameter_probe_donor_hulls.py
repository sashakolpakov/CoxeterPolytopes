"""Price a common linear Lorentz separator on all saved one-end height donors."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT,inherited_lock


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,required=True)
    out=(ROOT/ap.parse_args().out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_diameter_pair as pair,compact_nine_traces as traces,conic
    scope=ROOT/"results/compact_distance_20261223/n9"
    Cset=traces.trace_forms()[2]
    files=sorted(set(scope.glob("*/*/original_point.exact.json"))|set(scope.glob("*/*/*/original_point.exact.json"))|
                 set(scope.glob("*/*/original_feasible_point.exact.json")))
    fields={}; parents={}
    for path in files:
        data=json.loads(path.read_bytes())
        for side in ("D9","E8:1"):
            tag=side.replace(":","_")
            m=Q(data.get(f"flow_{tag}_mass","0"))
            if not m or f"flow_{tag}_square_8_8" not in data:continue
            h=tuple(Q(data[f"flow_{tag}_height_{i}"])/m for i in range(9))
            H=tuple(tuple(Q(data[f"flow_{tag}_square_{min(i,j)}_{max(i,j)}"])/m for j in range(9)) for i in range(9))
            label=path.relative_to(ROOT).as_posix()
            fields.setdefault((side,h,H),[]).append(label)
            parents[label]=sha256(path.read_bytes()).hexdigest()
    results={}
    for side in ("D9","E8:1"):
        C=Cset[side]; A=pair.metric(side); I=range(9)
        points=[(h,H) for t,h,H in fields if t==side]
        u=Q(313,1000); c=(1+4*u*u)/(1-4*u*u); s=2*u/(1-4*u*u)
        roots=[Q(isqrt(x.numerator*10**14//x.denominator)+1,10**7) for x in [C[i][i] for i in I]]
        assert all(v*v>=C[i][i] for i,v in enumerate(roots))
        factors=[("positive_spherical_octant",Q(-9958,10000),roots)]
        assert Q(9958,10000)**2<Q(120,121)
        if side=="D9":
            factors.append(("interior_second_edge",1-c,[s*v for v in C[1]]))
        fits=[]
        for name,const,b in factors:
            values=[]
            for h,H in points:
                m=const+sum(v*w for v,w in zip(b,h))
                y=[const*h[j]+sum(H[i][j]*b[i] for i in I) for j in I]
                candidates=[]
                if m>0:
                    candidates=[[Q(round(x*10**6),10**6) for x in [sum(C[i][j]*y[j] for j in I)/m for i in I]]]
                values.append((m,y,candidates))
            proposals=[v for _,_,vv in values for v in vv]
            best=None
            for v in proposals:
                norm=sum(v[i]*A[i][j]*v[j] for i in I for j in I)
                margins=[(1+norm)*m-2*sum(a*b for a,b in zip(v,y)) for m,y,_ in values]
                score=(sum(x>=0 for x in margins),max(margins))
                if best is None or score<best[0]:best=(score,v,margins)
            if best:
                score,v,margins=best
                fits.append(dict(factor=name,tangent=v,negative_margins=sum(x<0 for x in margins),
                          outcomes=[dict(margin=m,source_files=fields[side,h,H]) for m,(h,H) in zip(margins,points)]))
        results[side]=dict(distinct_donors=len(points),common_tangents=fits)
    conic.write_json(out,dict(status="EXACT_DONOR_MEAN_AND_COVARIANCE_HULL_PRICING",cells=results,
                              files=parents,source_sha256=sha256(Path(__file__).read_bytes()).hexdigest()))
    print({t:(v["distinct_donors"],[(r["factor"],r["negative_margins"]) for r in v["common_tangents"]]) for t,v in results.items()})


if __name__=="__main__":main()
