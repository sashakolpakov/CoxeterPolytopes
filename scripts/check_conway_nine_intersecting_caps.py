"""Fit a Coxeter chain of intersecting mirrors along the exposed P8 edge."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import arb, arb_mat, ctx
from sympy import Matrix, sympify

from check_conway_nine_double_bugaenko import BASIS, MIRROR, P8, enclosure
from search_conway_nine_bugaenko_two_edge_caps import normalized, source_point
from solve_compact_distance_lp import ROOT, inherited_lock


BASE = ROOT/"results/conway_nine_double_bugaenko_20261225.json"
PARENT = ROOT/"results/conway_nine_bugaenko_oblique_cap_20261225.json"


def row(matrix,i):
    return arb_mat([[matrix[i,j] for j in range(matrix.ncols())]])


def stack(rows):
    return arb_mat([[r[0,j] for j in range(r.ncols())] for r in rows])


def frame():
    parent, source, archive = [json.loads(p.read_bytes()) for p in (PARENT,BASE,P8)]
    for p in [BASE,P8]:
        assert parent["source_sha256"][str(p.relative_to(ROOT))] == sha256(p.read_bytes()).hexdigest()
    old,metric = (Matrix(source[k]).applyfunc(sympify) for k in ("row_coordinates","metric"))
    o,g = enclosure(old),enclosure(metric)
    vsets=archive["geometry"]["vertices"]
    points=[source_point(old,metric,v,next(i for i in range(11) if i not in v))[0] for v in vsets]
    alpha=row(o,11)/arb(2).sqrt()
    def point(weights):
        vs=[t*points[i] for i,t in weights]
        return normalized(sum(vs[1:],vs[0]),g)
    basis=stack([row(o,k) for k in (*BASIS,11)])
    image=stack([row(o,MIRROR[k]) for k in BASIS]+[row(o,11)])
    iso=basis.inv()*image
    caps=[row(o,j) for j in range(12,17)]
    s0=parent["common_s"]
    b0=arb(s0*s0+2).sqrt()
    caps+= [c*iso for c in caps]
    centers=parent["centers_vertex_weights"]
    caps+= [s0*point(w)-b0*alpha for w in centers]
    walls=[row(o,j) for j in range(12)] + caps
    assert len(walls)==60
    return g,vsets,points,alpha,walls,centers,s0


def solve_scale(length,n,s0):
    b0=arb(s0*s0+2).sqrt()
    def steps(s):
        s=arb(s)
        end=(b0*(s*s+2).sqrt()/(s0*s)).acosh()
        step=(1+2/(s*s)).acosh()
        return end,step
    def residual(s):
        end,step=steps(s)
        return 2*end+(n-1)*step-length
    lo=arb(1)
    while residual(lo)<0:
        lo/=2
    hi=2*lo
    while residual(hi)>0:
        hi*=2
    assert residual(lo)>0 and residual(hi)<0
    for _ in range(96):
        mid=(lo+hi)/2
        val=residual(mid)
        if val>0:
            lo=mid
        elif val<0:
            hi=mid
        else:
            break
    s=lo.union(hi)
    return (s,*steps(s))


def fit_chain(i,j,n,data):
    g,verts,points,a,walls,centers,s0=data
    dot=lambda u,v:(u*g*v.transpose())[0,0]
    p,q=points[i],points[j]
    C=-dot(p,q)
    length=C.acosh()
    edge_walls=set(verts[i]) & set(verts[j])
    assert len(edge_walls)==7 and C>1
    tangent=(q-C*p)/(C*C-1).sqrt()
    s,end,step=solve_scale(length,n,s0)
    b=(s*s+2).sqrt()
    end_indices=[22+centers.index([[k,1]]) for k in (i,j)]
    rs=[]
    worst=arb(-10**30)
    for k in range(n):
        t=end+k*step
        r=s*(t.cosh()*p + t.sinh()*tangent)-b*a
        orthogonal=edge_walls.copy()
        if k==0:
            orthogonal.add(end_indices[0])
        if k==n-1:
            orthogonal.add(end_indices[1])
        for h,c in enumerate(walls):
            prod=dot(r,c)
            if h in orthogonal:
                assert prod.contains(0), (h,str(prod))
            elif not prod < -2:
                return None
            else:
                worst=max(worst,prod.upper())
        for h,c in enumerate(rs):
            prod=dot(r,c)
            if h==k-1:
                assert prod.contains(0)
            elif not prod < -2:
                return None
            else:
                worst=max(worst,prod.upper())
        rs.append(r)
    # Neighboring open covering balls overlap by the hyperbolic law of cosines
    # cosh d=cosh R*cosh S < cosh(R+S), including the two terminal caps.
    R=(b/s).acosh()
    R0=(arb(s0*s0+2).sqrt()/s0).acosh()
    assert R+R0>end and (n==1 or 2*R>step)
    return rs,dict(edge=[i,j],added=n,length=str(length),scale=str(s),
        first_distance=str(end),neighbor_distance=str(step),largest_ultraparallel_upper=str(worst),
        coverage_end_overlap=str(R+R0-end),coverage_internal_overlap=str(2*R-step))


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",required=True,type=Path)
    ap.add_argument("--max-length",type=int,default=64)
    args=ap.parse_args()
    out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result file with assertions enabled")
    ctx.prec=192
    data=frame()
    g,verts,points,a,old,_,_=data
    escape=None
    result=None
    for n in range(1,args.max_length+1):
        fit=fit_chain(0,1,n,data)
        if fit is None:
            continue
        rows,result=fit
        for i,j in combinations(range(41),2):
            p=normalized(points[i]+points[j],g)
            x=p-a
            vals=x*g*stack(old[12:]+rows).transpose()
            if all(vals[0,k]<0 for k in range(vals.ncols())):
                escape=dict(midpoint=[i,j],largest_outer_wall_upper=str(max(vals[0,k].upper() for k in range(vals.ncols()))))
                break
        break
    sources=[Path(__file__),P8,BASE,PARENT,Path(__file__).with_name("check_conway_nine_double_bugaenko.py"),
             Path(__file__).with_name("search_conway_nine_bugaenko_two_edge_caps.py")]
    out.write_text(json.dumps(dict(bridge=result,remaining_ideal_direction=escape,maximum_chain_length=args.max_length,
        source_sha256={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources}),indent=2)+"\n")
    print("Bridge",result,"remaining ideal direction",escape,flush=True)


if __name__=="__main__":
    main()
