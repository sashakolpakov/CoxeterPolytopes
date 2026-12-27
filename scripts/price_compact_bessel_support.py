"""Price physical axial support of the original fourth-order Bessel moments of a frozen point."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import os
import sys

from check_compact_isotropic_endpoint_primal import ROOT, TARGET, inherited_lock, read


def multiply(p,q):
    out=defaultdict(Q)
    for (i,j),v in p.items():
        for (k,l),w in q.items():
            out[i+k,j+l]+=v*w
    return {k:v for k,v in out.items() if v}


def prices(point):
    from flint import fmpq,fmpq_mat
    from research.global_formulation import compact_endpoint_bessel as bessel, conic

    types=("D9","D9")
    _,_,coords=bessel.schema(types)
    def value(powers):
        return conic.value(coords[tuple(sorted(powers))],point)
    assert value(())==1
    r,a,b=(value((i,)) for i in (bessel.R,bessel.A,bessel.B))
    assert all(value((i,i))==v*v for i,v in zip((bessel.R,bessel.A,bessel.B),(r,a,b)))
    assert a==b
    W=point["tubemark_D9_D9_m_0_W"]
    E,N,K=1-r*r,a*a-r*r,a-r*b
    k=K/E
    V=N-K*k
    assert V>0 and W>0
    moments={(i,j):fmpq(str(value((bessel.U,)*i+(bessel.V,)*j))) for i in range(5) for j in range(5-i)}
    # A point along the second edge with tanh(L/2)=L0 exists at every D9 diameter endpoint.
    # Its length stays below the inherited tanh(L_actual)^2 >= 64/79.
    L0=Q(1567,2500)
    assert 0<L0<1 and (2*L0/(1+L0*L0))**2<=Q(64,79)
    coshL=(1+L0*L0)/(1-L0*L0)
    sinhL=2*L0/(1-L0*L0)
    assert coshL*coshL-sinhL*sinhL==1 and (coshL-1)/sinhL==L0
    # For an actual marked vertex, compare both its distance and its projection
    # perpendicular to the diameter with this one compulsory chamber point.
    tube_cap=r*W/(E*sinhL)
    linear={
        "diameter_second_edge_lower":{(1,0):1,(0,0):-L0},
        "diameter_unit_upper":{(0,0):1,(1,0):-1},
        "mark_containment":{(0,1):1},
        "mark_time_upper":{(0,0):a,(0,1):-1},
        "mark_distance_to_edge_point":{(0,0):1-coshL*a,(0,1):sinhL},
        "tube_residual_upper":{(0,0):tube_cap,(0,1):-1,(1,0):k},
        "tube_residual_lower":{(0,0):tube_cap,(0,1):1,(1,0):-k}}
    quadratic={
        "diameter_length":{(0,0):E,(2,0):-1},
        "mark_length":{(0,0):N,(0,2):-1},
        "shared_tangent_gram":{(0,0):E*N-K*K,(2,0):-N,(0,2):-E,(1,1):2*K},
        "compulsory_edge_tube":{(0,0):W-sinhL**2*E,(2,0):sinhL**2}}
    all_g={**linear,**quadratic}
    degrees={name:(1 if name in linear else 2) for name in all_g}
    # Precompute shifted moment matrices of the monomials once. FLINT avoids
    # repeated Python gcds on the large exact fourth moments.
    def expect(poly,s=0,t=0):
        return sum(fmpq(str(c))*moments[i+s,j+t] for (i,j),c in poly.items())
    def plain(q):
        return Q(int(q.numerator),int(q.denominator))
    negatives=[]
    stats=defaultdict(int)
    axial=None
    for length in range(5):
        for labels in combinations_with_replacement(all_g,length):
            degree=sum(degrees[g] for g in labels)
            if degree>4:
                continue
            poly={(0,0):Q(1)}
            for g in labels:
                poly=multiply(poly,all_g[g])
            basis=[(0,0),(1,0),(0,1)] if degree<=2 else [(0,0)]
            M=fmpq_mat([[expect(poly,i+k,j+l) for i,j in basis] for k,l in basis])
            label="*".join(labels) or "unit"
            stats[f"order_{len(basis)}_blocks"]+=1
            for size in range(1,len(basis)+1):
                for axes in combinations(range(len(basis)),size):
                    det=fmpq_mat([[M[i,j] for j in axes] for i in axes]).det()
                    stats["principal_minors"]+=1
                    if det<0:
                        negatives.append(dict(block=label,axes=axes,determinant=plain(det)))
            if labels==("diameter_second_edge_lower","diameter_unit_upper"):
                axial=dict(scalar=plain(M[0,0]),first_axis_weighted=plain(M[1,1]),
                           one_dimensional_localizer_determinant=plain(M[0,0]*M[1,1]-M[0,1]**2))
    assert axial is not None
    return dict(lower_second_axis=L0,edge_point_sinh=sinhL,linear_generators=list(linear),
                quadratic_generators=list(quadratic),fourth_order_x_interval=axial,
                tests=dict(stats),negative_minor_count=len(negatives),first_negative_minors=negatives[:4])


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import conic,solver_gate as gate
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--point",type=Path,default=TARGET/"isotropicSpread1")
    args=parser.parse_args()
    out,path=(ROOT/args.out).resolve(),(ROOT/args.point).resolve()
    assert out.parent==ROOT/"results" and not out.exists() and path.parent==TARGET
    model,reg=TARGET/"model.json",TARGET/"registration/result.json"
    digest=gate.file_digest(model)
    gate.check_registered_input(digest,reg)
    rc,raw=read(path/"result.json"),read(path/"original_point.exact.json")
    assert digest==rc["model_sha256"] and conic.digest_bytes(conic.canonical(raw))==rc["point_sha256"]
    data=prices({k:Q(v) for k,v in raw.items()})
    sources=[Path(__file__).resolve(),model,reg,path/"original_point.exact.json",path/"result.json",
             ROOT/"research/global_formulation/compact_endpoint_bessel.md",
             ROOT/"research/global_formulation/compact_endpoint_bessel.py",
             ROOT/"scripts/check_compact_diameter_interior_edge_probes.py",
             ROOT/"research/global_formulation/compact_d9_opening_rows.md",
             ROOT/"research/global_formulation/compact_bessel_support.md"]
    conic.write_json(out,dict(status="EXACT_FIXED_NINE_BESSEL_SUPPORT_PRICING",prices=data,model_sha256=digest,
        point_sha256=rc["point_sha256"],source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in sources},
        accepted_bounds_changed=False))
    print("Bessel interval and joint support",data["tests"],"negative minors",data["negative_minor_count"],flush=True)


if __name__=="__main__":
    main()
