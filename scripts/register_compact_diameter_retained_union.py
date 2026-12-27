"""Join retained openings to the full secondary-wall endpoint SDP on their literal common parent."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from copy import deepcopy
import gc
import json
import os
from pathlib import Path
import sys

from run_compact_distance_model import register
from solve_compact_distance_lp import ROOT,inherited_lock

DESCRIPTION="research/global_formulation/compact_diameter_retained_union.md"


def local(fixture):
    F,_,dot,walls,_,vertices,rays,norms,_=fixture.example()
    result=[]
    for p,q in ((32,33),(33,32)):
        w=dot(rays[p],rays[q])
        ep=1+dot(rays[q],rays[q])*norms[p]/(w*w)
        d=norms[p]*norms[q]/(w*w)
        assert ep==1-d
        invnorm=F(1)/(2*norms[q])
        for i in vertices[p]:
            for j in vertices[p]:
                a=dot(rays[q],walls[i]);b=dot(rays[q],walls[j])
                old=a*b*norms[p]/(2*w*w)
                assert old==a*b*d*invnorm
        result.append(dict(endpoint=p,opposite=q,energy=ep.encoded(),common_wall_squares=len(vertices[p])**2))
    return result


def union(common,retained,secondary,conic):
    vars0=common["variables"]
    assert retained["variables"]==vars0 and secondary["variables"][:len(vars0)]==vars0
    nb,ne=len(common["blocks"]),len(common["equations"])
    for x in (secondary,retained):
        assert x["blocks"][:nb]==common["blocks"] and x["equations"][:ne]==common["equations"]
        assert x["metadata"]["equality_labels"][:ne]==common["metadata"]["equality_labels"]
        for key in ("measure_mass_scales","threshold","upper_dimension","intrinsic_feature_coordinates"):
            assert x["metadata"][key]==common["metadata"][key]
    registry=common["metadata"]["moment_coordinates"]
    assert retained["metadata"]["moment_coordinates"]==registry
    large=secondary["metadata"]["moment_coordinates"]
    assert set(large)==set(registry)
    for k,v in registry.items():
        assert large[k][:len(v)]==v
        if k!="marked_vertex":assert large[k]==v
        else:assert large[k][len(v):]==[[[name],name] for name in secondary["variables"][len(vars0):]]
    added_b=retained["blocks"][nb:]
    added_e=retained["equations"][ne:]
    labels=retained["metadata"]["equality_labels"][ne:]
    assert not {b["name"] for b in secondary["blocks"]}&{b["name"] for b in added_b}
    assert not set(secondary["metadata"]["equality_labels"])&set(labels)
    meta=deepcopy(secondary["metadata"])
    meta["equality_labels"].extend(labels)
    meta["actual_polytope_lift"]=DESCRIPTION
    meta["uniform_strengthening_level"]=1+max(x["metadata"]["uniform_strengthening_level"] for x in (retained,secondary))
    result=conic.model(secondary["variables"],[*secondary["blocks"],*added_b],[*secondary["equations"],*added_e],meta)
    sb,se=len(secondary["blocks"]),len(secondary["equations"])
    assert result["blocks"][:sb]==secondary["blocks"] and result["equations"][:se]==secondary["equations"]
    assert result["blocks"][:nb]+result["blocks"][sb:]==retained["blocks"]
    assert result["equations"][:ne]+result["equations"][se:]==retained["equations"]
    return result,dict(common_variables=len(vars0),retained_cones=len(retained["blocks"]),
                       secondary_cones=sb,original_cones=len(result["blocks"]),original_equations=len(result["equations"]),
                       added_cones=len(added_b),added_equations=len(added_e),both_original_arrays_reconstructed=True)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    parser=ArgumentParser(description=__doc__)
    for k in ("common","retained","secondary","output"):parser.add_argument("--"+k,type=Path,required=True)
    args=parser.parse_args()
    common,retained,secondary,out=((ROOT/k).resolve() for k in (args.common,args.retained,args.secondary,args.output))
    base=ROOT/"results/compact_distance_20261223/n9"
    if any(k.parent!=base for k in (common,retained,secondary,out)) or out.exists():
        raise ValueError("Use the three registered H9 inputs and a fresh union output")
    sys.path.insert(0,str(ROOT))
    import check_compact_wall_example as fixture
    from research.global_formulation import conic,solver_gate as gate
    def key(p):return str((ROOT/p).resolve().relative_to(ROOT))
    def read(p):return json.loads(p.read_bytes())
    sources={key(p) for p in (Path(__file__),fixture.__file__,conic.__file__,gate.__file__,DESCRIPTION,
        "research/global_formulation/compact_retained_opening_support.md","research/global_formulation/compact_diameter_secondary.md",
        "research/global_formulation/compact_diameter_pair.md","scripts/run_compact_distance_model.py",
        "scripts/register_global_constraint_change_20261125.py","scripts/solve_compact_distance_lp.py",
        "research/global_formulation/strengthening.py","scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
        "data/known_examples/bugaenko_compact_h8.json")}
    for x in (common,retained,secondary):
        reg=gate.check_registered_input(gate.file_digest(x/"model.json"),x/"registration/result.json")
        sources.update(reg["bound_artifacts"])
        sources.update(key(x/k) for k in ("model.json","registration/result.json","objective.json","reference.json","local_lifts.json"))
        assert read(x/"objective.json")=={} and read(x/"local_lifts.json")["status"].endswith("PASSED")
    assert read(secondary/"result.json")["status"]=="SECONDARY_WALLS_REGISTERED"
    assert read(retained/"result.json")["status"]=="RETAINED_OPENING_CONSTRAINTS_REGISTERED"
    sources.update(key(x/"result.json") for x in (common,retained,secondary))
    def bind():return {p:gate.file_digest(ROOT/p) for p in sorted(sources)}
    pins=bind()
    control=local(fixture)
    small=conic.read_model(common/"model.json")
    one=conic.read_model(retained/"model.json")
    whole=conic.read_model(secondary/"model.json")
    model,stats=union(small,one,whole,conic)
    assert gate.scientific_contract(model)["intrinsic_feature_coordinates"]==26
    out.mkdir()
    conic.write_json(out/"model.json",model)
    conic.write_json(out/"objective.json",{})
    conic.write_json(out/"reference.json",read(secondary/"reference.json"))
    del small,one,whole,model
    gc.collect()
    assert bind()==pins
    conic.write_json(out/"local_lifts.json",dict(status="BOTH_ENDPOINT_OPENING_ARRAYS_PASSED",actual_H8=control,
                  original_source_controls={key(x):gate.file_digest(x/"local_lifts.json") for x in (retained,secondary)},
                  source_bindings=pins,geometric_review="pending",**stats))
    conic.write_json(out/"family.json",dict(family_id="compact_nine_diameter_retained_union",
        parameter_domain="All compact hyperbolic Coxeter nine-polytopes under the two-sided diameter lift.",
        uniform_lift_argument=DESCRIPTION,source_references=sorted(sources),implementation_modules=sorted(sources),
        local_lift_receipt=key(out/"local_lifts.json"),moment_registry="The full secondary-wall endpoint registry with every coordinate of the retained one-endpoint model in unchanged units.",
        rank_conditions_treatment="Both input models retain their exact PSD and rank relaxations.",
        independence_status="Both input arrays are reconstructed by literal projection. Source-bound geometric review is pending."))
    with open(os.devnull,"w") as quiet,redirect_stdout(quiet):register(secondary/"model.json",out/"model.json",out)
    r=read(out/"registration/result.json")
    assert r["all_parent_constraints_retained"] and r["parent_input_sha256"]==gate.file_digest(secondary/"model.json") and bind()==pins
    conic.write_json(out/"result.json",dict(status="DIAMETER_RETAINED_UNION_REGISTERED",model_sha256=gate.file_digest(out/"model.json"),
                  retained_source=key(retained),common_source=key(common),secondary_source=key(secondary),accepted_bounds_changed=False,**stats))
    print(stats,flush=True)


if __name__=="__main__":main()
