"""Certify the physical-radius family by binding the anchors and all radius occurrences."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from check_compact_axis_residual_budget import NINE,ROOT,verified_point,inherited_lock,read


BASE=NINE/"circuitPair1sdp"
T="strict_cosh_squared_radius"
K=Q(2,375)
H=Q(10000,1212201)


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    from research.global_formulation import conic,solver_gate as gate
    import repair_compact_native_active_faces as repair
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--e8",default="pureE8Limit1")
    parser.add_argument("--d9",default="pureD9Limit1")
    args=parser.parse_args()
    out=args.out.resolve()
    assert not out.exists() and out.parent==ROOT/"results"
    assert args.e8.isalnum() and args.d9.isalnum()
    ready=BASE/"ready1"
    checked=gate.verify_native(ready/"input.dat-s",ready/"solver_ready.json")
    assert checked["frozen_input_sha256"]==gate.file_digest(BASE/"model.json")
    model=conic.read_model(BASE/"model.json")
    eqs=model["equations"]
    names=set(model["variables"])
    assert len(names)==17349 and len(eqs)==12375 and len(model["blocks"])==133002
    assert all(T not in f for f in eqs)
    one={"":Q(1)}
    d={"":Q(1),**{n:Q(-1) for n in names if n.startswith("E_")}}
    t={T:Q(1)}
    mass={"N_D9":Q(1)}
    u={"flow_D9_mass":Q(1)}
    v={"flow_E8_1_mass":Q(1)}
    forms={T:[[d,one],[one,t]],"typed_reciprocal_arrow":[
        [t,u,v],[u,dict(u,flow_D9_energy=Q(-1)),{}],[v,{},dict(v,flow_E8_1_energy=Q(-1))]],
        "circuit_pair_radius":[[conic.plus(t,{"":-1/K},conic.times(1/K-1/H,mass))]]}
    price=[[conic.plus({"":K},conic.times(H-K,mass),conic.times(-1,d))]]
    blocks=[]
    matched=set()
    hit=0
    for b in model["blocks"]:
        if b["name"]=="circuit_pair_deficit":
            assert b["entries"]==price
            hit+=1
        if any(T in f for r in b["entries"] for f in r):
            assert b["name"] not in matched and b["entries"]==forms[b["name"]]
            matched.add(b["name"])
        else:
            blocks.append(b)
    assert hit==1 and matched==set(forms) and len(blocks)==132999
    reduced=dict(model,blocks=blocks)
    pins={}
    def bind(path):
        pins[str(path.resolve().relative_to(ROOT))]=gate.file_digest(path)
    for p in [Path(__file__),Path(conic.__file__),Path(gate.__file__),Path(repair.__file__),
              Path(repair.exact.__file__),ROOT/"scripts/check_compact_axis_residual_budget.py",
              ROOT/"research/global_formulation/compact_circuit_interpolation.md"]:
        bind(p)
    anchors={}
    points={}
    for m,cap,tag,limit in ((0,K,"pureE8Cap1",args.e8),(1,H,"pureD9Cap1",args.d9)):
        pt,cert,paths=verified_point(BASE/tag,gate)
        assert cert["verified_preflight"]==checked and cert["reloaded_original_checked"]
        for p in paths:
            bind(p)
        edge=BASE/limit/"original_point.exact.json"
        bind(edge)
        bind(edge.parent/"result.json")
        z={k:Q(x) for k,x in read(edge).items()}
        for expected,p in [(cap,pt),(Q(0),z)]:
            assert set(p)==names and conic.value(d,p)==expected
            assert p["N_D9"]==p["flow_D9_mass"]==m
            assert p["N_E8"]==p["flow_E8_1_mass"]==1-m
            assert p["flow_D9_energy"]==m*(1-expected)
            assert p["flow_E8_1_energy"]==(1-m)*(1-expected)
        assert pt[T]==1/cap and z[T]==0
        assert all(conic.value(e,z)==0 for e in eqs)
        failed,methods,_,_=repair.inspect(reduced,blocks,z,1)
        assert not failed and sum(methods.values())==132999
        anchors[tag]=dict(cap=cap,mass=m,limit=limit,limit_checks=methods,
            limit_equations=len(eqs),attaining_point_sha256=cert["original_point_sha256"],
            zero_deficit_is_feasible=False)
        points[m]=(z,pt,cap)
    # Test a mixed point with one common reciprocal, far below either upper bound.
    sample_d=Q(1,1000)
    mixed={k:sum((1-sample_d/cap)*z[k]+sample_d/cap*p[k] for z,p,cap in points.values())/2 for k in names}
    mixed[T]=1/sample_d
    assert conic.value(d,mixed)==sample_d and mixed["N_D9"]==Q(1,2)
    assert all(conic.value(e,mixed)==0 for e in eqs)
    failed,counts,witnesses,_=repair.inspect(model,model["blocks"],mixed,3)
    assert not failed and sum(counts.values())==133002,witnesses
    sample=out.with_name(out.stem+"_mixed.exact.json")
    assert not sample.exists()
    conic.write_json(sample,mixed)
    assert {k:Q(x) for k,x in read(sample).items()}==mixed
    assert all(gate.file_digest(ROOT/k)==v for k,v in pins.items())
    conic.write_json(out,dict(status="EXACT_CIRCUIT_INTERPOLATION_CHECKS",source_sha256=pins,
        verified_preflight=checked,anchors=anchors,all_radius_blocks=forms,deficit_price=price,
        mixed_sample=dict(D=sample_d,radius=mixed[T],mass=mixed["N_D9"],equations=len(eqs),
            checks=counts,point=str(sample.relative_to(ROOT)),point_sha256=gate.file_digest(sample)),
        scientific_model_changed=False,accepted_bounds_changed=False))
    print("EXACT_CIRCUIT_INTERPOLATION_CHECKS",counts,flush=True)


if __name__=="__main__":
    main()
