"""Test the complete known finite/dotted support of the tilted second-edge marginal."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import os
import sys

from register_compact_edge_dominance import ROOT, inherited_lock, read


BASE = ROOT/"results/compact_distance_20261223/n9/sharedWallProjection1sdp"
OUTPUT = ROOT/"results/compact_d9_tilted_second_support_20261226.json"
NOTE = ROOT/"research/global_formulation/compact_d9_tilted_second_support.md"
OBS = tuple(f"law_D9_1_3_left_{k}_0" for k in range(5))
FINITE = "flow_D9_wall_2_0_mass"
SHARED = "flow_D9_wall_6_0_mass"
DOTTED = "flow_D9_wall_2_1_mass"
LABELS = tuple(f"shared_wall_D9_6_label{m}_mass" for m in (4,5))
CHANGE4 = ((2,0,2,-1,0), (0,1,0,0,1), (0,0,0,1,0), (0,1,0,0,-1), (2,0,-2,-1,0))
SHIFT = Q(-13,2)


def shifted_coefficients(k):
    return [comb(k,j)*8**j*SHIFT**(k-j) if j<=k else Q(0) for j in range(5)]


POLYS = [shifted_coefficients(k) for k in range(1,5)]
MEAS = [[sum(p[i]*CHANGE4[i][j] for i in range(5))/4 for j in range(5)] for p in POLYS]


def observation(w):
    scale=(1+w*w)**2
    z=8*w-(0*w+13)/2
    return [z**k/scale for k in range(1,5)]


def raw_observation(w):
    den=1+w*w
    t,h=2*w/den,(1-w*w)/den
    return [1,t,h,t*t,t*h]


def qsum(u,v):
    return sum(a*b for a,b in zip(u,v,strict=True))


def enclosure(x,ball,bits=88):
    bound=1
    while not (x>ball(Q(-bound)) and x<ball(Q(bound))):
        bound*=2
        if bound>2**80:
            raise ArithmeticError("could not enclose the computed value")
    lo,hi=Q(-bound),Q(bound)
    while hi-lo>Q(1,2**bits):
        mid=(lo+hi)/2
        if x>=ball(mid):
            lo=mid
        elif x<=ball(mid):
            hi=mid
        else:
            lo,hi=mid-Q(1,2**bits),mid+Q(1,2**bits)
            break
    assert ball(lo)<=x<=ball(hi)
    return lo,hi


def finite_orders(receipts):
    base,joint,dotted=receipts
    assert base["status"]=="EXACT_D9_FINITE_SECOND_ORDER_AT_MOST_95_WITH_RADIUS_INPUT"
    assert joint["status"]=="EXACT_D9_FINITE_JOINT_ANGULAR_EXCLUSIONS" and joint["all_positive_exclusions_have_exact_duals"]
    assert dotted["status"]=="EXACT_D9_SECOND_DISJOINT_GAP_WITH_MIDPOINT_BOUND"
    assert Q(dotted["disjoint_contact_gap_lower"])==Q(1,26112)
    out={}
    for kind,floor,last in (("long",7,86),("fork",4,18)):
        top=base[f"first_excluded_{kind}_order"]
        records=joint["record"][kind]
        assert {int(v) for v in records}==set(range(4,top))-{6}
        for rec in records.values():
            if rec["excluded"]:
                assert set(rec["branches"])=={"6","7","8"}
                assert all(b["excluded"] and Q(b["lower_gap"])>0 and b["multipliers"] for b in rec["branches"].values())
        out[kind]=[m for m in range(floor,top) if m!=6 and not records[str(m)]["excluded"]]
        assert max(out[kind])==last
    return out


def edge_w(kind,gamma,arb):
    if kind=="long":
        k,c=1/arb(2).sqrt(),arb(1)/2
    else:
        assert kind=="fork"
        k,c=1/arb(8).sqrt(),arb(1)/4
    h=k/(2*(gamma+c))
    return ((1-h)/(1+h)).sqrt()


def negative_proof(y,columns,dotboxes,shared,point,ball,subdivisions):
    """Use a globally valid quartic certificate with rational Bernstein lower bounds."""
    finite_vals=[ball(y[0])+qsum(list(map(ball,y[2:])),v[2:]) for k,_,v in columns if k=="finite"]
    fmin=min(enclosure(v,ball)[0] for v in finite_vals)
    yf=y[0]+max(Q(0),-fmin)
    poly=[y[1]*c+sum(y[k+2]*POLYS[k][j] for k in range(4))
          for j,c in enumerate((1,0,2,0,1))]
    worst=None
    for l,u in dotboxes.values():
        for idx in range(subdivisions):
            a=l+(u-l)*idx/subdivisions
            delta=(u-l)/subdivisions
            monomial=[sum(poly[i]*comb(i,j)*a**(i-j)*delta**j for i in range(j,5)) for j in range(5)]
            coeff=[sum(monomial[j]*Q(comb(i,j),comb(4,j)) for j in range(i+1)) for i in range(5)]
            lo=min(coeff)
            worst=lo if worst is None else min(worst,lo)
    # Denominator (1+w²)² is at least 1. This covers even stationary points between grid nodes.
    yd=y[1]+max(Q(0),-worst)
    coeff=[sum(y[i+2]*MEAS[i][j] for i in range(4)) for j in range(5)]
    row={key:a for key,a in zip(OBS,coeff)}
    row[OBS[0]]+=yd
    row[FINITE]=yf-yd
    row[SHARED]=-yd
    atom_lowers=[]
    for name,w in zip(LABELS,shared):
        lo=enclosure(qsum(list(map(ball,y[2:])),observation(w)),ball)[0]
        row[name]=-lo
        atom_lowers.append(lo)
    row={k:v for k,v in row.items() if v}
    slack=sum(a*point[k] for k,a in row.items())
    return dict(slack=slack,necessary_original_row=row,initial_direction=y,
                finite_margin_correction=yf-y[0],dotted_margin_correction=yd-y[1],
                bernstein_subdivisions_per_interval=subdivisions,shared_lowers=atom_lowers)


def positive_proof(indexes,columns,atoms,target,rawtarget,ball,arb_mat):
    if len(indexes)!=6:
        return None
    matrix=arb_mat([[columns[j][2][i] for j in indexes] for i in range(6)])
    if not abs(matrix.det())>0:
        return None
    weights=matrix.inv()*arb_mat([[v] for v in target])
    if not all(weights[j,0]>0 for j in range(6)):
        return None
    raw=[raw_observation(atoms[columns[j][1]]) for j in indexes]
    for i,v in enumerate(rawtarget):
        interval=sum(weights[j,0]*raw[j][i] for j in range(6))-v
        assert not interval>0 and not interval<0
    return [dict(branch=columns[j][0],atom=columns[j][1],weight_bracket=enclosure(weights[n,0],ball))
            for n,j in enumerate(indexes)]


def verify(point,orders,maximum,arb,arb_mat,ball,atom):
    import numpy as np
    from scipy.optimize import linprog
    from threadpoolctl import threadpool_limits
    T,F,A,D=(point[k] for k in (OBS[0],FINITE,SHARED,DOTTED))
    a4,a5=(point[k] for k in LABELS)
    J=T-A-F
    assert a4+a5==A and F+A+D==point["N_D9"] and 0<=J<=D and min(a4,a5,F)>=0
    shared=[edge_w("long",(arb.pi()/m).cos(),arb) for m in (4,5)]
    for m,w in zip((4,5),shared):
        other=atom(m)["W_D9_1"]
        assert not w>other and not w<other
    raw=[ball(point[k])-ball(a4)*x-ball(a5)*y for k,x,y in zip(OBS,*map(raw_observation,shared))]
    target=[ball(F),ball(J),*[qsum(list(map(ball,c)),raw) for c in MEAS]]
    atoms={}
    categories={}
    for kind,labels in orders.items():
        for m in labels:
            key=f"{kind}/{m}"
            atoms[key]=edge_w(kind,(arb.pi()/m).cos(),arb)
            categories[key]="finite"
    outer,inner={},{}
    for kind in orders:
        w0=edge_w(kind,ball(Q(1)+Q(1,26112)),arb)
        lo,hi=enclosure(w0,ball)
        assert hi<maximum<1
        outer[kind]=(lo,maximum)
        inner[kind]=(hi+Q(1,2**75),maximum-Q(1,2**75))
    assert outer["long"][0]<outer["fork"][0]
    for w in map(Q,("3/4","4/5","19/20")):
        assert observation(w)==[qsum(c,raw_observation(w)) for c in MEAS]
    result=dict(tilted_mass=T,unshared_finite_mass=F,shared_masses=[a4,a5],
                tilted_dotted_mass=J,total_dotted_mass=D,pure_dotted_mass=D-J,unshared_finite_orders=orders,
                dotted_support_outer=outer,tilted_observations={k:point[k] for k in OBS})
    best=None
    for denominator in (12,48,192):
        for kind,(l,u) in inner.items():
            for j in range(denominator+1):
                w=l+(u-l)*j/denominator
                tag=f"{kind}/dotted/{w}"
                atoms[tag]=ball(w)
                categories[tag]="dotted"
        columns=[(kind,key,[arb(int(kind=="finite")),arb(int(kind=="dotted")),*observation(atoms[key])])
                 for key,kind in categories.items()]
        X=np.array([[float(v) for v in col] for _,_,col in columns],dtype=float).T
        b=np.array([float(x) for x in target])
        opts=dict(dual_feasibility_tolerance=1e-10,primal_feasibility_tolerance=1e-10)
        with threadpool_limits(limits=1):
            dual=linprog(b,A_ub=-X.T,b_ub=np.zeros(X.shape[1]),bounds=(-1.,1.),method="highs-ds",options=opts)
        if dual.success:
            direction=[Q(round(float(x)*10**11),10**11) for x in dual.x]
            for parts in (16,128):
                row=negative_proof(direction,columns,outer,shared,point,ball,parts)
                if best is None or row["slack"]<best["slack"]:
                    best=row
                if row["slack"]<0:
                    return dict(**result,status="EXACT_TILTED_SECOND_SUPPORT_SEPARATION",certificate=row)
        for obj in (np.zeros(X.shape[1]),np.cos(np.arange(X.shape[1])*1.7)):
            with threadpool_limits(limits=1):
                primal=linprog(obj,A_eq=X,b_eq=b,bounds=(0,None),method="highs-ds",options=opts)
            if primal.success:
                nz=[i for i,x in enumerate(primal.x) if x>1e-13]
                witness=positive_proof(nz,columns,atoms,target,raw,ball,arb_mat)
                if witness:
                    return dict(**result,status="EXACT_TILTED_SECOND_SUPPORT_REPRESENTATION",
                                residual_atoms=witness,weight_definition="unique solution of the six displayed moment equations")
    return dict(**result,status="TILTED_SECOND_SUPPORT_UNRESOLVED",best_valid_row=best)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Run under the scientific watchdog")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--point-dir",type=Path,default=BASE/"angleRepair1")
    parser.add_argument("--out",type=Path,default=OUTPUT)
    args=parser.parse_args()
    folder=(ROOT/args.point_dir).resolve()
    out=(ROOT/args.out).resolve()
    assert folder.is_relative_to(BASE) and out.parent==ROOT/"results" and not out.exists()
    from flint import arb,arb_mat,ctx
    from check_compact_shared_wall_laws import atom,ball
    from research.global_formulation import conic,solver_gate as gate
    from research.global_formulation.compact_half_edge_support import support
    digest=gate.file_digest(BASE/"model.json")
    gate.check_registered_input(digest,BASE/"registration/result.json")
    saved=read(folder/"result.json")
    reg=read(BASE/"result.json")
    pointfile=folder/"original_point.exact.json"
    assert saved["status"]=="EXACT_ORIGINAL_SDP_FEASIBLE" and gate.file_digest(pointfile)==saved["original_point_sha256"]
    assert saved["verified_preflight"]["frozen_input_sha256"]==reg["model_sha256"]==digest
    assert saved["original_equations"]==reg["equations"] and sum(saved["checks"].values())==reg["cones"]
    src=[ROOT/"results"/f"compact_d9_{s}_20261226.json" for s in ("second_order_cutoff","joint_opening_angles","second_disjoint_gap")]
    receipts=list(map(read,src))
    for rec in receipts:
        assert all(gate.file_digest(ROOT/p)==v for p,v in rec["source_sha256"].items())
    orders=finite_orders(receipts)
    maximum=min(support()["D9",1][1],Q(249,250))
    ctx.prec=384
    result=verify({k:Q(v) for k,v in read(pointfile).items()},orders,maximum,arb,arb_mat,ball,atom)
    src.extend([Path(__file__).resolve(),NOTE,BASE/"registration/result.json",BASE/"result.json",folder/"result.json",
                ROOT/"scripts/check_compact_shared_wall_laws.py"])
    for s in ("compact_half_edge_support.py","compact_half_edge_support.md","compact_d9_finite_unshared_axis.md",
              "compact_d9_ridge_marginals.md","compact_d9_mask_angle_gluing.md","compact_d9_shared_opening_atoms.md"):
        src.append(ROOT/"research/global_formulation"/s)
    result.update(original_model_sha256=digest,point_sha256=saved["original_point_sha256"],
                  source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in src},
                  accepted_bounds_changed=False,scientific_model_changed=False)
    conic.write_json(out,result)
    print(result["status"],result.get("certificate",{}).get("slack",""),flush=True)


if __name__=="__main__":
    main()
