"""Price diameter comparisons between lateral edges at both ends of the E8 singleton edge."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path
import os
import sys

from register_compact_edge_dominance import ROOT,inherited_lock,read

MODEL=ROOT/"results/compact_distance_20261223/n9/sharedWallProjection1sdp"
OUTPUT=ROOT/"results/compact_e8_adjacent_edge_transport_20261226.json"
CAP=Q(100,1101)
FLOOR=Q(41,1000)


def roots(x):
    """An inclusion bracket of width at most 2^-128 for an exact rational square root."""
    assert x>=0
    x=Q(x)
    grid=1<<128
    lower=Q(isqrt((x.numerator*grid**2)//x.denominator),grid)
    upper=lower if lower**2==x else lower+Q(1,grid)
    assert lower**2<=x<=upper**2
    return lower,upper


def gram_controls():
    # Three-dimensional spatial coordinates plus one negative time coordinate.
    # The two lateral rays and the singleton line are genuine hyperbolic geodesics.
    # No chamber realization is assumed for this algebraic regression.
    p=(Q(1),Q(0),Q(0),Q(0));n=(Q(0),Q(1),Q(0),Q(0))
    def lin(a,x,b,y):return tuple(a*u+b*v for u,v in zip(x,y,strict=True))
    def dot(x,y):return -x[0]*y[0]+sum(a*b for a,b in zip(x[1:],y[1:],strict=True))
    a,b=Q(5,4),Q(3,4)
    s=b/a
    pp=lin(a,p,-b,n); v=lin(b,p,-a,n)
    u=(Q(0),Q(0),Q(1),Q(0))
    repetitions=0
    for cu,su in ((Q(0),Q(1)),(Q(3,5),Q(4,5)),(Q(1),Q(0))):
        g=(Q(0),Q(0),cu,su)
        for ti,tj in product((Q(1,4),Q(3,5),Q(12,13)),repeat=2):
            yi=lin(1,p,ti,u); yj=lin(1,p,tj,g)
            proj=lin(1,yj,-dot(yj,v),v)
            assert dot(v,proj)==0 and proj==lin(a,pp,tj,g)
            rr=dot(yi,yi)*dot(proj,proj)/dot(yi,proj)**2
            assert rr*(1-cu*(1-s*s)*ti*tj)**2==(1-ti*ti)*(1-s*s)*(1-(1-s*s)*tj*tj)
            assert (1-s*s)*(1-(1-s*s)*tj*tj)<=1-tj*tj+s*s-s**4
            repetitions+=1
            tstar2=(1-s*s)/(1+3*s*s)
            assert 1/(1-tstar2)==(1+3*s*s)/(4*s*s) and tstar2/(1-tstar2)==(1-s*s)/(4*s*s)
    return repetitions


def lower_observation(A,B,I0,m,d,mean,second):
    # A lower bounds the positive coefficient of I and B upper bounds the coefficient
    # multiplying the nonnegative mixed first moment. All four estimates remain necessary.
    assert A>=B>=0 and m>0 and 0<=mean<=m and mean*mean<=m*second
    centered=(d-I0**2/m)*(second-mean**2/m)
    assert centered>=0
    return max((A-B)*I0,A*I0-B*CAP*mean,A*I0-B*roots(d*second)[1],
               (A-B*mean/m)*I0-B*roots(centered)[1])


def price(point,conic,metric):
    m=point["N_A1"]; n=point["N_D9"]
    assert m+n==1 and m==point["N_E8"]
    d=m-point["E_A1"]-point["E_E8"]
    dd=n-point["E_D9"]
    T=point["strict_cosh_squared_radius"]
    S=point["time_product_A1_0_0"]
    if not m:
        assert not d and not S
        return dict(status="NO_MARKED_E8_MASS",mass=m,records={})
    assert T>0 and 0<d<=m*CAP**2 and (not n or dd>0)
    Tmax=T-(n*n/dd if n else 0)
    assert d*Tmax>=m*m and m*FLOOR**2<=S<=m
    I0=max(d/CAP,roots(m**3/Tmax)[0])
    assert I0*I0<=m*d
    A=roots((1+3*FLOOR**2)/(1-FLOOR**2))[0]
    sech_upper=roots(1-FLOOR**2)[1]
    records={}
    for i,j in product(range(8),repeat=2):
        g2=metric[i][j]**2/(metric[i][i]*metric[j][j])
        assert metric[i][j]>0 and 0<g2<=1
        g=roots(g2)[1]
        mi=point[f"T_E8_{i}"];si=point[f"time_product_E8_{i}_{i}"]
        sj=point[f"time_product_E8_{j}_{j}"];cross=point[f"time_product_E8_{min(i,j)}_{max(i,j)}"]
        hi=m-si; hj=m-sj
        assert 0<=hi<=m and 0<=hj<=m and 0<=cross<=m
        upper_square=min(cross,si,sj)
        floor_lower=lower_observation(A,g*sech_upper,I0,m,d,mi,si)
        project_lower=lower_observation(Q(1),g*(1-FLOOR**2),I0,m,d,cross,upper_square)
        floor_slack=4*S*hi-floor_lower**2
        project_slack=hi*(hj+S-S*S/m)-project_lower**2
        basic=(1-g)*d/CAP
        basic_slack=4*S*hi-basic**2
        # One explicit current-coordinate affine tangent, in addition to optimization
        # over every positive tangent parameter by the determinant calculation.
        if hi and S:
            lam=roots(S/hi)[1]
        else:
            lam=Q(1)
        rhs=(1-g)/CAP
        row=conic.plus({f"time_product_A1_0_0":1/lam},
                       {f"time_product_E8_{i}_{i}":-lam,"N_A1":lam},
                       {"N_A1":-rhs,"E_A1":rhs,"E_E8":rhs})
        linear_slack=conic.value(row,point)
        assert linear_slack==S/lam+lam*hi-basic
        records[f"{i}_{j}"]=dict(cosine_squared=g2,rational_cosine_upper=g,
             marked_squared_sech=hi,other_squared_sech=hj,
             floor_rhs_lower=floor_lower,projection_rhs_lower=project_lower,
             floor_squared_slack=floor_slack,projection_squared_slack=project_slack,
             basic_all_tangent_squared_slack=basic_slack,explicit_tangent=lam,explicit_tangent_slack=linear_slack,
             explicit_tangent_row=row,violates=min(floor_slack,project_slack,basic_slack)<0)
    return dict(status="EXACT_RATIONAL_ADJACENT_EDGE_MOMENT_PRICES",mass=m,other_type_mass=n,typed_deficit=d,
            squared_singleton_speed=S,upper_type_reciprocal_square=Tmax,positive_radius_mean_lower=I0,
            minimum_floor_squared_slack=min(v["floor_squared_slack"] for v in records.values()),
            minimum_projection_squared_slack=min(v["projection_squared_slack"] for v in records.values()),
            violating_pairs=[k for k,v in records.items() if v["violates"]],records=records)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with --parent-lock")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--point-dir",type=Path,default=MODEL/"angleRepair1")
    parser.add_argument("--out",type=Path,default=OUTPUT)
    args=parser.parse_args()
    out=(ROOT/args.out).resolve();source=(ROOT/args.point_dir).resolve()
    assert out.parent==ROOT/"results" and not out.exists() and source.is_relative_to(MODEL)
    from research.global_formulation import conic,solver_gate as gate
    from research.global_formulation.compact_distances import inverse
    from research.global_formulation.compact_nine_traces import trace_forms
    from research.global_formulation.compact_e8_opening_rows import data
    digest=gate.file_digest(MODEL/"model.json")
    gate.check_registered_input(digest,MODEL/"registration/result.json")
    saved=read(source/"result.json")
    assert saved["status"]=="EXACT_ORIGINAL_SDP_FEASIBLE"
    registered=read(MODEL/"result.json")
    assert saved["verified_preflight"]["frozen_input_sha256"]==registered["model_sha256"]==digest
    assert saved["original_equations"]==registered["equations"] and sum(saved["checks"].values())==registered["cones"]
    point_file=source/"original_point.exact.json"
    assert gate.file_digest(point_file)==saved["original_point_sha256"]
    point={k:Q(v) for k,v in read(point_file).items()}
    metric=inverse(("E",8))
    graph=data.graph("E",8)
    raw=[[Q(1) if i==j else -Q(1,2) if j in graph[i] else Q(0) for j in range(8)] for i in range(8)]
    assert all(sum(raw[i][k]*metric[k][j] for k in range(8))==int(i==j) for i,j in product(range(8),repeat=2))
    flow=trace_forms()[2]["E8:1"]
    order=(4,3,2,1,0,5,6,7)
    assert all(flow[i][j]==metric[order[i]][order[j]] for i,j in product(range(8),repeat=2))
    assert metric[4][6]**2/(metric[4][4]*metric[6][6])==Q(1,2)
    controls=gram_controls()
    result=price(point,conic,metric)
    assert len(result["records"])==(64 if point["N_A1"] else 0)
    files=[Path(__file__).resolve(),MODEL/"model.json",MODEL/"registration/result.json",MODEL/"result.json",source/"result.json",point_file]
    for name in ("compact_e8_adjacent_edge_transport.md","compact_e8_opening_rows.md","compact_endpoint_scalar_gram_lp.md",
                 "compact_jung_contact_gap.md","compact_diameter_reciprocal.md","compact_diameter_pair.md",
                 "compact_distances.py","compact_nine_traces.py","compact_wall_flow.py","data.py"):
        files.append(ROOT/"research/global_formulation"/name)
    conic.write_json(out,dict(status=result["status"],prices=result,uniform_reciprocal_cap=CAP,
        marked_singleton_speed_floor=FLOOR,exact_hyperbolic_projection_controls=controls,
        source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in files},actual_point_sha256=saved["original_point_sha256"],
        new_scientific_model_registered=False,accepted_bounds_changed=False))
    print(result["status"],"E8 mass",point["N_A1"],"violating pairs",result.get("violating_pairs",[]),flush=True)


if __name__=="__main__":
    main()
