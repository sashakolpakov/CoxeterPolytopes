"""Freeze the common-wall and facet-count extension, then verify its exact feasibility."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import gc
import json
import os
from pathlib import Path
import sys

from run_compact_distance_model import register
from solve_compact_distance_lp import ROOT, inherited_lock


BASE = Path("results/compact_distance_20261223/n9/vinberglinks1sdp")
CHILD = BASE.parent/"facetcountlinks1sdp"
FLOOR = Path("results/compact_fifteen_exclusion_20261225.json")
WEDGE = Path("results/compact_diameter_exterior_square_20261225.json")
REPAIR = BASE/"maskglue1"
DOC = Path("research/global_formulation/compact_nine_facet_count_sdp.md")
H8 = Path("data/known_examples/bugaenko_compact_h8.json")
F = "marked_chamber_original_facet_count"


def read(path):
    return json.loads((ROOT/path).read_bytes())


def names_and_rows(variables):
    types = ("D9","E8_1")
    masses = [f"flow_{k}_mass" for k in types]
    groups = [v for v in variables if v.endswith("_mass") and
              any(v.startswith(f"flow_{k}_wall_") for k in types)]
    assert all(m in variables for m in masses)
    for k in types:
        masks = [int(v.split("_wall_")[1].split("_")[0]) for v in groups if v.startswith(f"flow_{k}_")]
        assert masks and all(0 < m < (1 << 9) for m in masks)
    return {
        "chamber_facet_floor_sixteen":{F:1, **dict.fromkeys(masses,-16)},
        "chamber_contains_incident_and_opposite_walls":{F:1, **dict.fromkeys(masses,-9),
                                                         **dict.fromkeys(groups,-1)}}


def incidence_control():
    data = read(H8)
    vertices = [frozenset(v) for v in data["geometry"]["vertices"]]
    n = data["dimension"]
    total = len(data["wall_gram"])
    counts = []
    for vertex in vertices:
        assert len(vertex) == n
        opposites = set()
        for i in vertex:
            adjacent = [u for u in vertices if u != vertex and u.issuperset(vertex-{i})]
            neighbor, = adjacent
            opposite, = neighbor-vertex
            opposites.add(opposite)
        assert vertex.isdisjoint(opposites) and n+len(opposites) <= total
        counts.append(len(opposites))
    assert (n,total,len(counts)) == (8,11,41)
    return dict(vertices=len(counts), minimum_opposites=min(counts), maximum_opposites=max(counts))


def freeze(conic,gate):
    from research.global_formulation import compact_d9_mask_angle_gluing as glue
    from research.global_formulation import compact_diameter_exterior_square as exterior
    from research.global_formulation import compact_diameter_pair as pair, compact_nine_traces as traces

    out = ROOT/CHILD
    if out.exists():
        raise ValueError("Use the frozen result or archive a separate scientific edition")
    parent_hash = gate.file_digest(ROOT/BASE/"model.json")
    parent = gate.check_registered_input(parent_hash,ROOT/BASE/"registration/result.json")
    repair = read(REPAIR/"result.json")
    wedge = read(WEDGE)
    floor = read(FLOOR)
    assert repair["status"] == "EXACT_D9_JOINT_MASK_SCALAR_AND_MARGINAL_REPAIR"
    assert wedge["status"] == "EXACT_DIAMETER_EXTERIOR_SQUARE_PRICING" and not wedge["cuts_saved_point"]
    assert floor["dimension"] == 9 and floor["facets"] == 15 and floor["surviving_terminal_branches"] == 0
    assert read(BASE/"objective.json") == {}
    expected = {}
    paths = set(parent["bound_artifacts"])
    for receipt in (repair, wedge, floor):
        for p,digest in receipt["source_bindings"].items():
            assert expected.setdefault(p,digest) == digest
        paths.update(receipt["source_bindings"])
    paths.update(map(str,(BASE/"model.json",BASE/"objective.json",BASE/"reference.json",REPAIR/"result.json",
                          REPAIR/"original_point.exact.json",DOC,FLOOR,WEDGE,H8)))
    paths.update(("scripts/run_compact_distance_model.py","scripts/register_global_constraint_change_20261125.py",
                  "research/global_formulation/compact_wall_flow.md","research/global_formulation/compact_angular_fourteen.md",
                  "research/global_formulation/compact_diameter_exterior_square.md",
                  "research/global_formulation/compact_d9_mask_angle_gluing.md",
                  str(Path(__file__).resolve().relative_to(ROOT))))
    paths.update(str(Path(mod.__file__).resolve().relative_to(ROOT))
                 for mod in (conic, gate, glue, exterior, pair, traces))
    def pins():
        return {p:gate.file_digest(ROOT/p) for p in sorted(paths)}
    sources = pins()
    assert all(sources[p] == h for p,h in expected.items())
    baseline = conic.read_model(ROOT/BASE/"model.json")
    meta = deepcopy(baseline["metadata"])
    assert F not in baseline["variables"]
    meta["moment_coordinates"]["marked_vertex"].append([[F],F])
    equations, inequalities = glue.rows()
    census = names_and_rows(baseline["variables"])
    extra = [dict(name=k,entries=[[row]]) for k,row in (inequalities | census).items()]
    inverses = traces.trace_forms()[2]
    for l,r in combinations_with_replacement(pair.TYPES,2):
        tag = "diameter_"+l.replace(":","_")+"_"+r.replace(":","_")
        a,b = pair.metric(l),pair.metric(r)
        cell = pair.cell(tag,a,inverses[l],b,inverses[r],l==r,(l,r))
        extra.append(exterior.block(tag,a,b,cell["coord"]))
    assert len(equations)==5 and len(extra)==7
    assert set(equations).isdisjoint(meta["equality_labels"])
    assert {s["name"] for s in extra}.isdisjoint(s["name"] for s in baseline["blocks"])
    meta["equality_labels"].extend(equations)
    meta["actual_polytope_lift"] = str(DOC)
    meta["uniform_strengthening_level"] += 1
    model = conic.model([*baseline["variables"],F], [*baseline["blocks"],*extra],
                        [*baseline["equations"],*equations.values()],meta)
    assert gate.scientific_contract(model)["intrinsic_feature_coordinates"] == 26
    controls = dict(count_control=incidence_control(), event_controls=glue.controls(),
                    exterior_square_control=str(WEDGE), fifteen_facet_verification=str(FLOOR))
    out.mkdir()
    conic.write_json(out/"model.json",model)
    conic.write_json(out/"objective.json",{})
    conic.write_json(out/"reference.json",{**read(BASE/"reference.json"),F:18})
    conic.write_json(out/"local_lifts.json",dict(status="DIMENSION_NINE_FACET_COUNT_LINK_CONTROLS_PASSED",
                                                source_bindings=sources,**controls))
    del model, baseline
    gc.collect()
    conic.write_json(out/"family.json",dict(
        family_id="compact_nine_facet_count_and_shared_angle_events",
        parameter_domain="Every hypothetical compact Coxeter nine-polytope under the inherited marked lift; all facet counts and labels.",
        uniform_lift_argument=str(DOC), implementation_modules=sorted(paths), source_references=sorted(paths),
        local_lift_receipt=str(CHILD/"local_lifts.json"),
        moment_registry="Use the original endpoint and angular laws; the common facet count is integrated with their marked occupation.",
        rank_conditions_treatment="The exterior-square contraction and shared edge laws hold on physical observations and are averaged in their existing coordinates.",
        independence_status="Two scalar rows violate the original constant-diameter point. The registered system is checked separately on a repaired point. Geometric review pending."))
    with open(os.devnull,"w") as quiet, redirect_stdout(quiet):
        register(ROOT/BASE/"model.json",out/"model.json",out)
    assert pins() == sources
    reg = read(CHILD/"registration/result.json")
    assert reg["all_parent_constraints_retained"] and reg["parent_input_sha256"]==parent_hash
    conic.write_json(out/"result.json",dict(status="REGISTERED_NINE_FACET_COUNT_AND_LINK_SDP",
                     model_sha256=gate.file_digest(out/"model.json"), added_cones=7, added_equations=5,
                     added_variables=1, free_feature_potentials=26, accepted_bounds_changed=False))
    print("REGISTERED_NINE_FACET_COUNT_AND_LINK_SDP",flush=True)


def verify(conic,gate):
    out = ROOT/CHILD/"primal1"
    if out.exists():
        raise ValueError("Use the retained exact verification")
    report = read(CHILD/"result.json")
    digest = gate.file_digest(ROOT/CHILD/"model.json")
    assert report["model_sha256"] == digest
    gate.check_registered_input(digest, ROOT/CHILD/"registration/result.json")
    model = conic.read_model(ROOT/CHILD/"model.json")
    point = {k:Q(v) for k,v in read(REPAIR/"original_point.exact.json").items()}
    assert conic.digest_bytes(conic.canonical(point)) == read(REPAIR/"result.json")["point_sha256"]
    point[F] = Q(18)
    assert set(point) == set(model["variables"])
    out.mkdir()
    conic.write_json(out/"original_point.exact.json",point)
    saved = {k:Q(v) for k,v in read(CHILD/"primal1/original_point.exact.json").items()}
    assert point==saved
    checked = conic.check_point(model,saved)
    assert checked["positive_semidefinite"]
    conic.write_json(out/"original_check.json",checked)
    assert gate.file_digest(ROOT/CHILD/"model.json") == digest
    slacks = {k:conic.value(r,saved) for k,r in names_and_rows(model["variables"]).items()}
    assert min(slacks.values()) >= 0 and point["flow_D9_mass"] == 1 and point["flow_E8_1_mass"] == 0
    r = point["diameter_D9_D9_0_1"]
    e = point["E_D9"]
    assert r==Q(1,10000) and e == 1-r*r
    conic.write_json(out/"result.json",dict(status="EXACT_STRENGTHENED_DIMENSION_NINE_SDP_FEASIBLE",
        model_sha256=digest, point_sha256=checked["candidate_sha256"], equations=checked["equalities_checked"],
        cones=len(checked["blocks"]), variables=len(saved), free_feature_potentials=26,
        facet_count_moment=point[F], facet_count_row_slacks=slacks, energy=e, reciprocal_cosh=r,
        accepted_bounds_changed=False))
    print("EXACT_STRENGTHENED_DIMENSION_NINE_SDP_FEASIBLE",e,len(checked["blocks"]),flush=True)


if __name__ == "__main__":
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.set_int_max_str_digits(200000)
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic, solver_gate
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("freeze","verify"))
    args = parser.parse_args()
    (freeze if args.action=="freeze" else verify)(conic,solver_gate)
