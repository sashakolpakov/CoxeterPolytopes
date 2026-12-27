"""Price the whole-ridge conclusion against the unconditional original D9 marginals."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from check_compact_common_face_covariance import ROOT,inherited_lock,read

NOTE="research/global_formulation/compact_d9_ridge_marginals.md"
EVIDENCE=ROOT/"results/compact_d9_second_bond_gap_20261226.json"
BASE=ROOT/"results/compact_distance_20261223/n9"


def normal_range(kind,m,root):
    if m is None:
        low=high=Q(1)
    else:
        # Classical 333/106 < pi < 22/7; the first two nonconstant Taylor terms enclose cos.
        lo,hi=Q(333,106*m),Q(22,7*m)
        low,high=1-hi**2/2,1-lo**2/2+hi**4/24
        if m==4:low,high=root(Q(1,2)),root(Q(1,2),True)
        if m==5:low,high=(1+root(Q(5)))/4,(1+root(Q(5),True))/4
    c,k=(Q(1,2),Q(1,8)) if kind=="long" else (Q(1,4),Q(1,32))
    return root(k)/(high+c),root(k,True)/(low+c)


def unit(key):
    return {key:Q(1)}


def build(add,root,delta):
    lo70,_=normal_range("long",70,root)
    _,hi71=normal_range("long",71,root)
    linf,_=normal_range("long",None,root)
    f70,_=normal_range("fork",70,root)
    _,b=normal_range("fork",4,root)
    a=(lo70+hi71)/2
    assert 0<f70<b<linf<hi71<a<lo70<Q(1,2)
    A=(a-linf)*(hi71-b)
    D=(a-b)**2/4
    assert A>0 and D>0 and Q(64,79)>Q(3,4)
    M=unit("N_D9")
    T=unit("law_D9_1_3_left_0_0")
    R=unit("law_D9_1_3_left_2_0")
    S=add((1,T),(-1,unit("law_D9_1_3_left_3_0")))
    P=add((1,M),(-1,T))
    fs=unit("flow_D9_wall_2_0_mass")
    shared=unit("flow_D9_wall_6_0_mass")
    dotted=unit("flow_D9_wall_2_1_mass")
    J=add((1,T),(-1,fs),(-1,shared))
    eH=add((-1,S),(a+b,R),(-a*b,T))
    high=add((1,eH),(-D,J))
    pR=add((1,M),(-2,unit("Y_D9_1")),(-1,R))
    pS=add((1,M),(-1,unit("time_product_D9_1_1")),(-1,S))
    gap=add((1,unit("X_D9_1")),(-1,unit("W_D9_1")))
    lower={"pure_constant":add((delta,P))}
    for s in (Q(2,3),Q(3,4),Q(4,5),Q(9,10),Q(1)):
        c=(1-s*s)/(1+s*s)
        assert 0<=c<Q(1,2) and s*s==(1-c)/(1+c)
        d=s/(1-c*c)
        lower[f"pure_tangent_{s.numerator}_{s.denominator}"]=add((s+c*d-Q(21,50),pR),(-d,pS))
    rows={}
    for name,B in lower.items():
        rows[name]=add((1,gap),(-1,B))
        rows[name+"_and_high"]=add((50*A,rows[name]),(-1,high))
    min_shared,_=normal_range("long",5,root)
    wf=root((1-f70)/(1+f70),True)
    ws=root((1-min_shared)/(1+min_shared),True)
    dmin=Q(499,124501)
    assert 0<ws<wf<Q(249,250) and 0<dmin<f70<min_shared
    rows["finite_70_max_half"]=add((wf,fs),(ws,shared),(Q(249,250),dotted),(-1,unit("W_D9_1")))
    rows["tilted_min_sech"]=add((1,R),(-f70,fs),(-min_shared,shared),(-dmin,J))
    rows["tilted_min_sech_square"]=add((1,S),(-f70*f70,fs),(-min_shared**2,shared),(-dmin**2,J))
    return rows,dict(a=a,b=b,A=A,D=D,long70_lower=lo70,long71_upper=hi71,long_inf_lower=linf,
                     fork70_lower=f70,fork4_upper=b,finite_unshared_half_upper=wf,finite_shared_half_upper=ws)


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import conic,solver_gate as gate
    from research.global_formulation.compact_distances import root
    from research.global_formulation.compact_edge_axial_dominance import add
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--target",choices=("endpoint","lp"),required=True)
    parser.add_argument("--out",required=True,type=Path)
    args=parser.parse_args()
    out=(ROOT/args.out).resolve()
    assert out.parent==ROOT/"results" and not out.exists()
    evidence=read(EVIDENCE)
    assert evidence["status"]=="EXACT_D9_HIGH_SECOND_BOND_CUTOFF_CONSTANTS_VERIFIED"
    assert evidence["fork_excluded_at_or_above"]==71 and Q(evidence["long_tip_gap_strict_lower"])==Q(1,50)
    assert all(gate.file_digest(ROOT/name)==sha for name,sha in evidence["source_sha256"].items())
    rows,constants=build(add,root,Q(evidence["pure_dotted_gap_lower"]))
    if args.target=="endpoint":
        model=BASE/"endpointSupport1sdp"
        f=model/"boundedAxis1/original_point.exact.json"
        receipt=model/"boundedAxis1/result.json"
        raw=read(f)
    else:
        model=BASE/"edgeDominance1lp"
        f=model/"soplex/result.json"
        receipt=model/"soplex/original_check.json"
        assert read(receipt)["exact"]["exact_optimum_verified"]
        raw=read(f)["primal"]["values"]
    point={k:Q(v) for k,v in raw.items()}
    ph=conic.digest_bytes(conic.canonical(point))
    assert ph==read(receipt)["point_sha256"]
    model_sha=gate.file_digest(model/"model.json")
    gate.check_registered_input(model_sha,model/"registration/result.json")
    prices={name:conic.value(row,point) for name,row in rows.items()}
    failed={name:value for name,value in prices.items() if value<0}
    pins=[Path(__file__).resolve(),ROOT/NOTE,EVIDENCE,ROOT/"research/global_formulation/compact_d9_mask_angle_gluing.md",
          ROOT/"research/global_formulation/compact_joint_angles.py",f,receipt,model/"model.json",model/"registration/result.json"]
    conic.write_json(out,dict(status="EXACT_UNCONDITIONAL_D9_RIDGE_PRICES",model_sha256=model_sha,point_sha256=ph,
         constants=constants,rows=rows,prices=prices,failed=failed,accepted_bounds_changed=False,
         source_sha256={**evidence["source_sha256"],**{str(p.relative_to(ROOT)):gate.file_digest(p) for p in pins}}))
    print("D9 unconditional ridge prices",len(prices),"negative",{k:float(v) for k,v in failed.items()},flush=True)


if __name__=="__main__":
    main()
