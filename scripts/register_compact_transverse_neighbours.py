"""Register, price, and repair the fixed-nine transverse-neighbour inequality."""
from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from copy import deepcopy
from fractions import Fraction as Q
import gc
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT,inherited_lock
from run_compact_distance_model import register

BASE=ROOT/"results/compact_distance_20261223/n9/sharedWall1sdp"
CHILD=BASE.parent/"transverseNeighbours1sdp"
BOND=ROOT/"results/compact_transverse_bond_coverage_20261226"


def read(p):
    return json.loads(p.read_bytes())


def known_points(conic,gate):
    paths=(BASE/"neighbourRepair1/original_point.exact.json",BOND/"repaired_transverse_point.exact.json")
    receipts=(read(paths[0].parent/"result.json"),read(BOND/"result.json"))
    assert receipts[0]["status"]=="EXACT_FEASIBLE_REGISTERED_SHARED_WALL_MODEL"
    assert receipts[0]["model_sha256"]==gate.file_digest(BASE/"model.json")
    assert receipts[1]["status"]=="EXACT_STRICT_BOND_CUT_AND_TRANSVERSE_REPAIR_VERIFIED"
    bound=[]
    for p,rc,key in zip(paths,receipts,("point_sha256","repaired_point_sha256")):
        raw=read(p)
        assert conic.digest_bytes(conic.canonical(raw))==rc[key]
        bound.append((rc[key],{k:Q(v) for k,v in raw.items()}))
    return bound


def publish(ext,conic,gate):
    if CHILD.exists():
        raise ValueError("Registered inputs are immutable")
    parhash=gate.file_digest(BASE/"model.json")
    prior=gate.check_registered_input(parhash,BASE/"registration/result.json")
    sources=set(prior["bound_artifacts"])
    paths=(Path(__file__),Path(ext.__file__),ROOT/ext.NOTE,BASE/"model.json",BASE/"registration/result.json",
           ROOT/"research/global_formulation/compact_angular_diameter_edges.md",
           ROOT/"research/global_formulation/compact_angular_surplus.md",
           ROOT/"research/global_formulation/compact_diameter_transverse_mark.md",
           ROOT/"research/global_formulation/compact_transverse_extrema.md",
           ROOT/"research/global_formulation/compact_transverse_bond_coverage.md",
           ROOT/"scripts/check_compact_transverse_bond_coverage.py",ROOT/"scripts/check_compact_wall_example.py",
           ROOT/"scripts/verify_compact_endpoint_primal_and_price.py",ROOT/"data/known_examples/bugaenko_compact_h8.json")
    sources.update(str(p.resolve().relative_to(ROOT)) for p in paths)
    pins={p:gate.file_digest(ROOT/p) for p in sorted(sources)}
    analytic=ext.analytic_control()
    geometric=ext.h8_control()
    parent=conic.read_model(BASE/"model.json")
    extras=ext.build(parent)
    assert len(extras)==3
    prices={}
    for digest,pt in known_points(conic,gate):
        slacks=[conic.value(b["entries"][0][0],pt) for b in extras]
        assert slacks[0]<0 and slacks[1:]==[0,0]
        prices[digest]=slacks
    meta=deepcopy(parent["metadata"])
    meta["actual_polytope_lift"]=ext.NOTE
    meta["uniform_strengthening_level"]+=1
    child=conic.model(parent["variables"],parent["blocks"]+extras,parent["equations"],meta)
    assert child["equations"]==parent["equations"] and child["blocks"][:-3]==parent["blocks"]
    assert gate.scientific_contract(child)["intrinsic_feature_coordinates"]==26
    counts=dict(variables=len(child["variables"]),equations=len(child["equations"]),cones=len(child["blocks"]))
    CHILD.mkdir()
    conic.write_json(CHILD/"model.json",child)
    conic.write_json(CHILD/"objective.json",read(BASE/"objective.json"))
    conic.write_json(CHILD/"reference.json",read(BASE/"reference.json"))
    del child,parent
    gc.collect()
    conic.write_json(CHILD/"local_lifts.json",dict(status="TRANSVERSE_NEIGHBOUR_REGRESSIONS_PASSED",
        source_bindings=pins,h8_control=geometric,exact_box=analytic,parent_witness_prices=prices))
    conic.write_json(CHILD/"family.json",dict(family_id="H9_simultaneous_transverse_neighbour_fork",
        parameter_domain="Precisely dimension nine, every facet count and every possible marked link and actual set of entering walls.",
        uniform_lift_argument=ext.NOTE,source_references=sorted(sources),implementation_modules=sorted(sources),
        local_lift_receipt=str((CHILD/"local_lifts.json").relative_to(ROOT)),
        moment_registry="Quadratic in the existing common normalized endpoint distances, inverse Gram coefficients and the full numbered transverse link Gram.",
        rank_conditions_treatment="Original nine directions and their common Lorentz projection give finite edge-length caps. A missing face and a nonspherical retained link make the simultaneous cap branch impossible.",
        independence_status="A checked open neighborhood of two attained marked moment vectors is separated. Independent geometric review pending."))
    with open(os.devnull,"w") as quiet,redirect_stdout(quiet):
        register(BASE/"model.json",CHILD/"model.json",CHILD)
    reg=read(CHILD/"registration/result.json")
    assert reg["all_parent_constraints_retained"] and reg["parent_input_sha256"]==parhash
    conic.write_json(CHILD/"result.json",dict(status="REGISTERED_FIXED_H9_TRANSVERSE_NEIGHBOUR_COMPARISON",
        parent_sha256=parhash,model_sha256=reg["new_input_sha256"],new_cones=3,
        accepted_bounds_changed=False,free_feature_potentials=26,parent_witness_prices=prices,**counts))
    print("registered",counts,"old prices",prices,flush=True)


def candidate(old):
    from research.global_formulation import compact_diameter_transverse_mark as mark
    from check_compact_transverse_bond_coverage import key,special,reverse
    after=dict(old)
    col=(2,4,6,8,4,4)
    def change(v):
        if not special(v) or int(v[1])>=7:
            return Q(1),v
        i=int(v[1])
        if i==6:
            return Q(1,3),v
        if v[0] in "lm":
            return (Q(1,3),v[0]+"6") if i==3 else (Q(1),v)
        return Q(col[i],3),v[0]+"6"
    for types,cell,(names,_,__,___) in mark.cells():
        if old[cell["coord"](0,0)]==0:
            continue
        assert types==("D9","D9") and old[cell["coord"](0,0)]==1
        lookup={key(s,t):k for k,(s,t) in names.items()}
        for k,(s,t) in names.items():
            if special(s) or special(t):
                lookup.setdefault(key(reverse(s),reverse(t)),k)
        for k,(s,t) in names.items():
            if special(s) or special(t):
                a,x=change(s)
                b,y=change(t)
                after[k]=a*b*old[lookup[key(x,y)]]
    return after


def replay(ext,conic,gate):
    from flint import fmpq
    import numpy as np
    from verify_compact_endpoint_primal_and_price import rat,psd
    out=CHILD/"centralFrame1"
    if out.exists():
        raise ValueError("Use the saved point and receipt")
    d=gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(d,CHILD/"registration/result.json")
    (ph,original),_=known_points(conic,gate)
    pt=candidate(original)
    problem=conic.read_model(CHILD/"model.json")
    assert set(pt)==set(problem["variables"])
    x={k:rat(v) for k,v in pt.items()}
    x[""]=fmpq(1)
    def val(e):
        return sum((x[k] if a==1 else -x[k] if a==-1 else rat(a)*x[k] for k,a in e.items()),fmpq(0))
    for label,e in zip(problem["metadata"]["equality_labels"],problem["equations"],strict=True):
        assert val(e)==0,label
    methods=Counter()
    prices={}
    for blk in problem["blocks"]:
        M=blk["entries"]
        if len(M)==1:
            v=val(M[0][0])
            assert v>=0,blk["name"]
            if blk["name"].startswith("transverse_neighbour_"):
                prices[blk["name"]]=str(v)
            methods["scalar"]+=1
        else:
            try:
                methods[psd([[val(e) for e in row] for row in M],np)]+=1
            except AssertionError as exc:
                raise AssertionError(blk["name"]) from exc
    assert len(prices)==3
    # Check the three geometric caps themselves at the changed mark.
    a=ext.A0
    t=(1-ext.R0)/2
    caps={}
    for axis,D,k,U in ((3,8,Q(3,4),8*t/3),(4,3,Q(2,3),4*t/3),(5,3,Q(2,3),4*t/3)):
        f2=U*U/(D*a*a)
        cap2=4*f2/(1+f2)**2
        assert k<cap2<1
        caps[str(axis)]=dict(squared_cap=cap2,squared_short_side_threshold=k)
    out.mkdir()
    conic.write_json(out/"original_point.exact.json",pt)
    result=dict(status="EXACT_FEASIBLE_FULL_TRANSVERSE_NEIGHBOUR_SDP",model_sha256=d,
        point_sha256=conic.digest_bytes(conic.canonical(pt)),parent_point_sha256=ph,
        changed_coordinates=sum(pt[k]!=v for k,v in original.items()),new_prices=prices,
        squared_edge_caps=caps,variables=len(pt),equations=len(problem["equations"]),cones=sum(methods.values()),
        methods=dict(methods),accepted_bounds_changed=False)
    conic.write_json(out/"result.json",result)
    print("exact full replay",result["equations"],result["cones"],prices,flush=True)


if __name__=="__main__":
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.set_int_max_str_digits(300000)
    sys.path.insert(0,str(ROOT))
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import conic,solver_gate as gate,compact_transverse_neighbour_cut as ext
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","repair"))
    arg=parser.parse_args()
    (publish if arg.action=="register" else replay)(ext,conic,gate)
