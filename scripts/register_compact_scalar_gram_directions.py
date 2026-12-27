"""Register and solve a scalar extension using exact negative directions from the full Gram blocks."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

import solve_compact_edge_dominance_lp as runner
from register_compact_edge_dominance import ROOT, inherited_lock, read, register, write_child


FOLDER = ROOT/"results/compact_distance_20261223/n9"
BASE = FOLDER/"contactJung1lp"
FULL = FOLDER/"contactJung1sdp"
CHILD = FOLDER/"scalarGramDirections1lp"
PRICE = ROOT/"results/compact_strict_scalar_gram_20261226.json"
NOTE = "research/global_formulation/compact_scalar_gram_directions.md"


def signed_points(receipt, conic):
    interval = BASE/"strictInterval1"
    audit = read(interval/"original_check.json")
    maximum = read(BASE/"soplex/original_check.json")
    assert maximum["exact"]["exact_optimum_verified"] and audit["minimum_auxiliary_exact"]["exact_optimum_verified"]
    files = {"minimum":interval/"minimum/result.json", "maximum":BASE/"soplex/result.json",
             "strict":interval/"strict_point.exact.json"}
    hashes = {"minimum":audit["lower_point_sha256"], "maximum":maximum["point_sha256"],
              "strict":audit["strict_point_sha256"]}
    assert hashes == receipt["point_sha256"]
    points = {}
    for name,path in files.items():
        raw = read(path)
        vals = raw if name=="strict" else raw["primal"]["values"]
        points[name] = {k:Q(v) for k,v in vals.items()}
        assert conic.digest_bytes(conic.canonical(points[name])) == hashes[name]
    return points, [*files.values(), interval/"original_check.json", BASE/"soplex/original_check.json"]


def choose(cuts):
    candidates = []
    for cut in cuts:
        prices = {k:Q(v) for k,v in cut["prices"].items()}
        if prices["maximum"] >= 0:
            continue
        scale = max(abs(Q(c)) for c in cut["row"].values())
        entire = max(prices["minimum"],prices["maximum"]) < 0
        assert entire == cut["entire_segment_negative"]
        candidates.append((not entire, prices["maximum"]/scale, int(cut["block_index"]),
                           len(cut["direction"]), cut))
    picked = []
    names, rows = set(), set()
    for *_,cut in sorted(candidates, key=lambda x:x[:4]):
        if cut["block"] in names:
            continue
        coeff = {k:Q(v) for k,v in cut["row"].items()}
        scale = max(abs(v) for v in coeff.values())
        key = tuple(sorted((k,v/scale) for k,v in coeff.items() if v))
        if key in rows:
            continue
        picked.append(cut)
        names.add(cut["block"])
        rows.add(key)
        if len(picked)==6:
            break
    return picked


def verify_cut(block, cut, allowed, points, conic):
    matrix = block["entries"]
    assert matrix and block["name"]==cut["block"]
    v = {int(k):Q(c) for k,c in cut["direction"].items() if Q(c)}
    assert v and all(0<=i<len(matrix) for i in v)
    row = {}
    for i,x in v.items():
        for j,y in v.items():
            if j < i:
                continue
            assert matrix[i][j]==matrix[j][i]
            row = conic.plus(row, conic.times(x*y*(1 if i==j else 2), matrix[i][j]))
    assert row=={k:Q(c) for k,c in cut["row"].items() if Q(c)} and set(row) <= allowed
    prices = {k:conic.value(row,p) for k,p in points.items()}
    assert prices=={k:Q(c) for k,c in cut["prices"].items()} and prices["maximum"]<0
    # Check the full matrix contraction at an arbitrary extension of the
    # incumbent, including terms whose unavailable variables cancel in the row.
    def value_at_incumbent(form):
        pt=points["maximum"]
        return sum((c*(pt.get(k,Q(1)) if k else 1) for k,c in form.items()),Q(0))
    direct = sum((x*y*value_at_incumbent(matrix[i][j]) for i,x in v.items()
                  for j,y in v.items()),Q(0))
    assert direct==prices["maximum"]
    probe = {i:Q((-1)**i*(i+1),i+2) for i in v}
    rank_one = sum((x*y*probe[i]*probe[j] for i,x in v.items() for j,y in v.items()),Q(0))
    assert rank_one==sum((v[i]*probe[i] for i in v),Q(0))**2
    support = dict(full_block=block["name"], block_index=cut["block_index"], direction=cut["direction"],
                   row=row, prices=prices, rank_one_control=rank_one,
                   entire_segment_negative=cut["entire_segment_negative"])
    return row, support


def freeze():
    from research.global_formulation import conic, solver_gate as gate
    receipt = read(PRICE)
    assert receipt["status"]=="EXACT_SCALAR_SEGMENT_ORIGINAL_SDP_PRICES"
    chosen = choose(receipt["cuts"])
    if not chosen:
        print("No exact negative price at the scalar maximizer; no child created.",flush=True)
        return False
    parent_hash = gate.file_digest(BASE/"model.json")
    full_hash = gate.file_digest(FULL/"model.json")
    assert parent_hash==receipt["scalar_model_sha256"] and full_hash==receipt["full_model_sha256"]
    pins = set()
    for folder,digest in ((BASE,parent_hash),(FULL,full_hash)):
        registry = gate.check_registered_input(digest,folder/"registration/result.json")
        pins.update(registry["bound_artifacts"])
        pins.update(str((folder/n).relative_to(ROOT)) for n in
                    ("model.json","local_lifts.json","registration/result.json","family.json"))
    for name,h in receipt["source_sha256"].items():
        assert gate.file_digest(ROOT/name)==h
        pins.add(name)
    points,controls = signed_points(receipt,conic)
    pins.update(str(p.relative_to(ROOT)) for p in controls)
    full = conic.read_model(FULL/"model.json")
    assert full["metadata"]["threshold"]==full["metadata"]["upper_dimension"]==9
    source_blocks = [full["blocks"][int(cut["block_index"])] for cut in chosen]
    del full
    gc.collect()
    parent = conic.read_model(BASE/"model.json")
    assert all(len(b["entries"])==1 for b in parent["blocks"])
    allowed = set(parent["variables"])|{""}
    meta = parent["metadata"]
    assert meta["threshold"]==meta["upper_dimension"]==9
    extra, manifests = [], []
    for block,cut in zip(source_blocks,chosen,strict=True):
        row, manifest = verify_cut(block,cut,allowed,points,conic)
        name = "scalar_original_gram_direction_"+str(cut["block_index"])
        extra.append(dict(name=name,entries=[[row]]))
        manifests.append(manifest)
    assert not {b["name"] for b in extra}.intersection(b["name"] for b in parent["blocks"])
    del source_blocks, points
    gc.collect()
    metadata = dict(meta, actual_polytope_lift=NOTE,
                    uniform_strengthening_level=meta["uniform_strengthening_level"]+1)
    CHILD.mkdir(exist_ok=True)
    if not (CHILD/"model.json").exists():
        write_child(parent,extra,metadata,conic,base=BASE,child_dir=CHILD)
    child_model = conic.read_model(CHILD/"model.json")
    assert child_model==dict(parent,metadata=metadata,blocks=parent["blocks"]+extra)
    assert gate.scientific_contract(child_model)["intrinsic_feature_coordinates"]==26
    counts=dict(variables=len(parent["variables"]),equations=len(parent["equations"]),
                old_cones=len(parent["blocks"]),new_cones=len(child_model["blocks"]),added_scalar_rows=len(extra))
    del parent,child_model
    gc.collect()
    for name in ("objective.json","reference.json"):
        if not (CHILD/name).exists():
            os.link(BASE/name,CHILD/name)
        assert gate.file_digest(BASE/name)==gate.file_digest(CHILD/name)
        pins.add(str((BASE/name).relative_to(ROOT)))
    pins.update((NOTE,str(PRICE.relative_to(ROOT)),str(Path(__file__).resolve().relative_to(ROOT))))
    local = CHILD/"local_lifts.json"
    local_record=dict(status="ORIGINAL_FULL_GRAM_DIRECTIONS_AND_THREE_SCALAR_PRICES_PASSED",
                     source_bindings={k:gate.file_digest(ROOT/k) for k in sorted(pins)},
                     selected=manifests, original_points_sha256=receipt["point_sha256"],
                     accepted_bounds_changed=False, **counts)
    if local.exists() and read(local)!=conic.plain(local_record):
        assert not (CHILD/"registration").exists()
        old=read(local)
        assert old["status"]=="ORIGINAL_FULL_GRAM_DIRECTIONS_AND_THREE_SCALAR_PRICES_VERIFIED"
        new=conic.plain(local_record)
        own=str(Path(__file__).resolve().relative_to(ROOT))
        old["status"]=new["status"]
        old["source_bindings"][own]=new["source_bindings"][own]
        assert old==new and not (CHILD/"local_lifts_before_registration.json").exists()
        local.rename(CHILD/"local_lifts_before_registration.json")
    if not local.exists():
        conic.write_json(local,local_record)
    family_record=dict(family_id="fixed_nine_original_gram_direction_scalar",
                     parameter_domain="Every compact Coxeter nine-polytope in the registered endpoint reductions.",
                     uniform_lift_argument=NOTE, source_references=sorted(pins),implementation_modules=sorted(pins),
                     local_lift_receipt=str(local.relative_to(ROOT)),
                     moment_registry="Existing variables of the scalar contact-Jung model, linked to the same observables in the full SDP.",
                     rank_conditions_treatment="The original PSD quadratic form is nonnegative for each selected rational direction.",
                     independence_status="Each new scalar row has strictly negative price at the verified maximizing assignment.")
    if not (CHILD/"family.json").exists():
        conic.write_json(CHILD/"family.json",family_record)
    assert read(CHILD/"family.json")==family_record
    with open(os.devnull,"w") as sink,redirect_stdout(sink):
        register(BASE/"model.json",CHILD/"model.json",CHILD)
    sha=gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(sha,CHILD/"registration/result.json")
    conic.write_json(CHILD/"result.json",dict(status="REGISTERED_FIXED_H9_SCALAR_GRAM_DIRECTIONS",
                     parent_model_sha256=parent_hash, full_model_sha256=full_hash,
                     model_sha256=sha,accepted_bounds_changed=False,**counts))
    print("Registered original Gram directions",counts,flush=True)
    return True


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--seconds",type=int,default=240)
    parser.add_argument("--freeze-only",action="store_true")
    args=parser.parse_args()
    if not (CHILD/"registration/result.json").exists() and not freeze():
        return
    assert (CHILD/"registration/result.json").is_file()
    if args.freeze_only:
        return
    import prepare_conic_scalar_append as prepare
    if not (CHILD/"pass1").exists():
        runner.invoke(prepare,["--model",CHILD,"--parent-prepared",BASE/"pass1","--output",CHILD/"pass1"])
    runner.CHILD=CHILD
    runner.invoke(runner,["--seconds",args.seconds])


if __name__=="__main__":
    main()
