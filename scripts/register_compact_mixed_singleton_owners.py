"""Register the nine actual-neighbour rows and verify a complete rational fixed-H9 repair."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

from register_compact_transverse_neighbours import ROOT, inherited_lock, read
from register_compact_short_edge_matching import write_child
from run_compact_distance_model import register


BASE = ROOT/"results/compact_distance_20261223/n9/threeSingletons1sdp"
CHILD = BASE.parent/"mixedSingletonOwners1sdp"
CASES = ("balanced2", "newSingletonWalls1", "twoNodeMark601")
STATUSES = ("EXACT_FEASIBLE_FULL_THREE_SINGLETON_NEIGHBOUR_SDP",
            "EXACT_FULL_H9_SDP_WITH_THREE_REALIZABLE_SINGLETON_NEIGHBOURS",
            "EXACT_FULL_FIXED_H9_SDP_AT_TWO_NODE_601_MARK")


def full_replay(model, point):
    from flint import fmpq
    import numpy as np
    from verify_compact_endpoint_primal_and_price import rat, psd
    assert point.keys() == set(model["variables"])
    x = {k:rat(v) for k,v in point.items()}
    x[""] = fmpq(1)
    def value(e):
        return sum((x[k] if a==1 else -x[k] if a==-1 else rat(a)*x[k] for k,a in e.items()),fmpq(0))
    for name,row in zip(model["metadata"]["equality_labels"],model["equations"],strict=True):
        assert value(row)==0,name
    methods=Counter()
    for b in model["blocks"]:
        rows=b["entries"]
        if len(rows)==1:
            assert value(rows[0][0])>=0,b["name"]
            methods["scalar"]+=1
        else:
            try:
                methods[psd([[value(e) for e in line] for line in rows],np)]+=1
            except AssertionError as exc:
                raise AssertionError(b["name"]) from exc
    return dict(methods)


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.set_int_max_str_digits(300000)
    sys.path.insert(0,str(ROOT))
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import compact_central_singleton_owners as central
    from research.global_formulation import compact_mixed_singleton_owners as two
    from research.global_formulation import conic,solver_gate as gate

    parser=ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--register-and-repair",action="store_true")
    mode.add_argument("--out",type=Path,help="Write a pricing receipt only")
    args=parser.parse_args()
    if args.out:
        out=(ROOT/args.out).resolve()
        assert out.is_relative_to(ROOT/"results") and not out.exists()
    elif CHILD.exists():
        raise ValueError("Use the existing registration")
    h=gate.file_digest(BASE/"model.json")
    preg=gate.check_registered_input(h,BASE/"registration/result.json")
    checks={case:central.control(case) for case in CASES[:2]}
    checks[CASES[2]]=two.control()
    sources=set(preg["bound_artifacts"])
    extras=[Path(__file__),Path(central.__file__),Path(two.__file__),ROOT/central.NOTE,ROOT/two.NOTE,
            BASE/"model.json",BASE/"registration/result.json",BASE/"local_lifts.json",
            ROOT/"scripts/register_compact_short_edge_matching.py",
            ROOT/"scripts/verify_compact_endpoint_primal_and_price.py",
            ROOT/"scripts/check_compact_sixteen_wall_mark.py",ROOT/"scripts/check_compact_three_singleton_walls.py",
            ROOT/"research/global_formulation/compact_transverse_neighbour_cut.md",
            ROOT/"results/compact_mixed_singleton_owners_20261226.json"]
    prior=read(extras[-1])
    assert prior["status"]=="EXACT_MIXED_SINGLETON_OWNER_SEPARATION_AT_601" and prior["model_sha256"]==h
    assert checks[CASES[2]]==read_as_rational(prior["analytic_bounds"],checks[CASES[2]])
    all_points, hashes={},{}
    for name,status in zip(CASES,STATUSES,strict=True):
        src=BASE/name/"original_point.exact.json"
        receipt=BASE/name/"result.json"
        rc, raw=read(receipt),read(src)
        assert rc["status"]==status and rc["model_sha256"]==h
        digest=conic.digest_bytes(conic.canonical(raw))
        assert digest==rc["point_sha256"]
        hashes[name]=digest
        all_points[name]={k:Q(v) for k,v in raw.items()}
        extras.extend((src,receipt))
    sources.update(str(p.resolve().relative_to(ROOT)) for p in extras)
    points=list(all_points.values())
    assert all(p.keys()==points[0].keys() for p in points)
    repaired={k:sum((p[k] for p in points),Q(0))/len(points) for k in points[0]}
    schema={"variables":list(repaired)}
    rows=two.build(schema)+central.build(schema)
    assert len(rows)==9 and len({b["name"] for b in rows})==9
    def price(p):
        return {b["name"]:conic.value(b["entries"][0][0],p) for b in rows}
    prices={k:price(p) for k,p in all_points.items()}
    for name,by_row in prices.items():
        bad=[k for k,v in by_row.items() if v<0]
        assert len(bad)==1 and by_row[bad[0]]==-1
        assert (bad[0].startswith("mixed_singleton_owners") if name==CASES[2] else name in bad[0])
    repair_prices=price(repaired)
    assert all((v>0 if "D9_D9" in k else v==0) for k,v in repair_prices.items())
    pins={k:gate.file_digest(ROOT/k) for k in sorted(sources)}
    assert all(pins.get(k,gate.file_digest(ROOT/k))==v for k,v in prior["source_sha256"].items())
    summary=dict(status="EXACT_NINE_MIXED_OWNER_ROWS_ON_THREE_ORIGINAL_POINTS", controls=checks, parent_sha256=h,
                 sources=pins, point_sha256=hashes, original_prices=prices, averaged_prices=repair_prices,
                 accepted_bounds_changed=False)
    if args.out:
        conic.write_json(out,summary)
        return
    parent=conic.read_model(BASE/"model.json")
    assert parent["metadata"]["threshold"]==parent["metadata"]["upper_dimension"]==9
    meta=dict(parent["metadata"],actual_polytope_lift=central.NOTE,
              uniform_strengthening_level=parent["metadata"]["uniform_strengthening_level"]+1)
    CHILD.mkdir()
    write_child(parent,rows,meta,conic,base=BASE,child_dir=CHILD)
    child=conic.read_model(CHILD/"model.json")
    assert child==dict(parent,metadata=meta,blocks=parent["blocks"]+rows)
    assert gate.scientific_contract(child)["intrinsic_feature_coordinates"]==26
    del parent
    gc.collect()
    dimensions=dict(variables=len(child["variables"]),equations=len(child["equations"]),cones=len(child["blocks"]))
    methods=full_replay(child,repaired)
    del child
    gc.collect()
    for name in ("objective.json","reference.json"):
        os.link(BASE/name,CHILD/name)
    inherited=read(BASE/"local_lifts.json")["projected_length_regression"]
    assert len(inherited["edge_rows"])==8
    conic.write_json(CHILD/"local_lifts.json",dict(status="EXACT_THREE_MIXED_OWNER_NEIGHBOUR_CONTROLS_PASSED",
        source_bindings=pins, analytic_controls=checks, parent_point_prices=prices,
        rational_repair_prices=repair_prices, inherited_actual_edge_comparisons=inherited))
    conic.write_json(CHILD/"family.json",dict(family_id="fixed_H9_mixed_singleton_owner_comparisons",
        parameter_domain="All facet counts, compact H9 chambers, numbered spherical links and Coxeter labels in the fixed-nine parent.",
        uniform_lift_argument=central.NOTE,source_references=sorted(sources),implementation_modules=sorted(sources),
        local_lift_receipt=str((CHILD/"local_lifts.json").relative_to(ROOT)),
        moment_registry="Existing pair-cell joint moments of both diameter ends, one transverse mark, and its incident Gram.",
        rank_conditions_treatment="True Lorentz endpoint identities, exact inverse of a spherical subdiagram, and compulsory points on actual faces.",
        independence_status="Local geometry has a source-bound internal review. The full dimension-nine problem remains open."))
    with open(os.devnull,"w") as sink,redirect_stdout(sink):
        register(BASE/"model.json",CHILD/"model.json",CHILD)
    ch=gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(ch,CHILD/"registration/result.json")
    reg=read(CHILD/"registration/result.json")
    assert reg["all_parent_constraints_retained"] and reg["parent_input_sha256"]==h
    conic.write_json(CHILD/"result.json",dict(summary,model_sha256=ch,added_scalar_cones=len(rows),
        status="REGISTERED_NINE_MIXED_OWNER_ROWS_THREE_PREVIOUS_POINTS_SEPARATED"))
    dest=CHILD/"average1"
    dest.mkdir()
    conic.write_json(dest/"original_point.exact.json",repaired)
    conic.write_json(dest/"result.json",dict(status="EXACT_FULL_FIXED_H9_MIXED_OWNER_ROWS_FEASIBLE",
        model_sha256=ch,point_sha256=conic.digest_bytes(conic.canonical(repaired)),
        **dimensions,methods=methods,weights={k:Q(1,3) for k in CASES},parent_point_sha256=hashes,
        exact_added_prices=repair_prices,accepted_bounds_changed=False))
    print("Fixed H9 exact full replay",dimensions,flush=True)


def read_as_rational(raw, shape):
    if isinstance(shape,dict):
        assert shape.keys()==raw.keys()
        return {k:read_as_rational(raw[k],v) for k,v in shape.items()}
    if isinstance(shape,(list,tuple)):
        assert len(shape)==len(raw)
        return type(shape)(read_as_rational(x,y) for x,y in zip(raw,shape,strict=True))
    return Q(raw) if isinstance(shape,Q) else raw


if __name__=="__main__":
    main()
