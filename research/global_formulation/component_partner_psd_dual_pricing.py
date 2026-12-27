"""Price physical component Gram and integer-gap forms at two exact LP points.

The original point is the complete marked-wall parent witness checked by
the registration driver. The second is the exact optimum of the recorded
outer scalar LP, independently replayed here. Only the registered parent
population coordinates used in the Gram forms are read from the outer
point. No values are assigned to its missing parent coordinates.

At each actual finite vertex or cusp the direction is a square or a product
of consecutive integers, integrated against the positive physical vertex
measure. Its validity is independent of where it was priced. The two
sources select cuts only. Equal positive multiples have one normalized
row, with the directions and both rational slacks retained for replay.
"""
from fractions import Fraction as F
import json
from pathlib import Path

from . import component_partner_psd as psd, conic, projected_lp_solver as exact
from . import projected_soplex as native


BANK = "component_partner_psd_dual_pricing"
SOURCE = "research/global_formulation/component_partner_psd_dual_pricing.py"
ROOT = native.ROOT
FAMILY = "results/global_projected_families_20261202/marked_wall_stars"
MODEL = FAMILY+"/model.json"
OBJECTIVE = FAMILY+"/objectives.json"
WITNESS = "results/global_marked_wall_columns_native_20261203/full-exact.json"
RECEIPT = "results/global_marked_wall_upper_native_20261203/result.json"
RECEIPT_SHA = "b1f86b340cc9e19a733a4e768f07688ee564440af348e4b367c9efcbca574ebb"
REPORT_SHA = "d4a2aa03cf92a59f0f64f6f597f185b5e877e4620e66b324fd0f90a9a199ccaa"
ORIGINS = ("full_parent_witness","outer_optimum")
NATIVE_INPUTS = ("problem.exact.json","objective.exact.json","native_primal.sol","native_dual.sol")


def _read(path):
    return json.loads((ROOT/path).read_bytes())


def _result_path(saved):
    """Relocate a historical absolute path under this checkout's results directory."""
    parts = Path(saved).parts
    if parts.count("results")!=1 or ".." in parts:
        raise ValueError("Expected one repository-relative results path")
    return str(Path(*parts[parts.index("results"):]))


def _native_paths(receipt):
    base = _result_path(receipt["native_directory"])
    if Path(base).parent!=Path("results") or not Path(base).name.startswith("projected_soplex_warm_"):
        raise ValueError("Expected a recorded native warm-start result directory")
    return base+"/result.json", {name:base+"/rational/"+name for name in NATIVE_INPUTS}


def _receipt():
    if native._sha(ROOT/RECEIPT)!=RECEIPT_SHA:
        raise ValueError("The frozen outer upper-bound receipt changed")
    return _read(RECEIPT)


NATIVE_REPORT,NATIVE_FILES = _native_paths(_receipt())
SOURCES = tuple(sorted(set((*psd.SOURCES,SOURCE,MODEL,OBJECTIVE,WITNESS,RECEIPT,
    NATIVE_REPORT,*NATIVE_FILES.values(),"research/global_formulation/projected_lp_solver.py",
    "scripts/bound_registered_mixed_outer_20261203.py",
    "scripts/price_registered_outer_flow_boxes_20261203.py"))))


def _price_sources(parent,original):
    receipt = _receipt()
    if _native_paths(receipt)!=(NATIVE_REPORT,NATIVE_FILES):
        raise ValueError("The native artifact paths differ from the frozen source list")
    historical = {_result_path(s):h for s,h in receipt["original_sources"].items()
                  if "results" in Path(s).parts}
    files = {RECEIPT:RECEIPT_SHA,NATIVE_REPORT:REPORT_SHA,**{s:historical[s] for s in (MODEL,OBJECTIVE,WITNESS)}}
    if native._sha(ROOT/NATIVE_REPORT)!=REPORT_SHA:
        raise ValueError("The retained exact native optimum report changed")
    report = _read(NATIVE_REPORT)
    files.update({path:report["artifact_sha256"][name] for name,path in NATIVE_FILES.items()})
    if any(native._sha(ROOT/path)!=h for path,h in files.items()):
        raise ValueError("A scientific or native pricing input changed")
    parent_hash = receipt["scientific_model_sha256"]
    objective = {v:F(c) for v,c in _read(OBJECTIVE)["excess"].items()}
    if exact._digest(parent)!=parent_hash or _read(NATIVE_FILES["objective.exact.json"])!=conic.plain(objective):
        raise ValueError("Pricing requires the identical scientific parent and excess objective")
    original_report = _read(WITNESS)
    saved = original_report["primal"]["values"]
    if (set(original)!=set(parent["variables"]) or saved.keys()!=original.keys() or
            any(isinstance(q,float) or F(q)!=F(saved[v]) for v,q in original.items()) or
            original_report["model_sha256"]!=parent_hash or original_report["objective_sha256"]!=exact._digest(objective)
            or original_report["exact_check"]["exact_primal_verified"] is not True):
        raise ValueError("Pricing requires the full original witness checked by the parent driver")
    del original_report,saved
    if receipt["outer_sha256"]!=report["model_sha256"] or report["objective_sha256"]!=exact._digest(objective):
        raise ValueError("The native outer optimum has different model or objective bindings")
    outer = conic.read_model(ROOT/NATIVE_FILES["problem.exact.json"])
    audit = exact.verify_solution(outer,objective,report)
    if not audit["exact_optimum_verified"] or audit!=receipt["outer_check"]:
        raise ValueError("The original native outer optimum failed exact primal and dual replay")
    if any(isinstance(v,float) for v in report["primal"]["values"].values()):
        raise ValueError("An outer pricing coordinate is inexact")
    points = {ORIGINS[0]:{v:F(q) for v,q in original.items()},
              ORIGINS[1]:{v:F(q) for v,q in report["primal"]["values"].items()}}
    binding = dict(files=files,scientific_model_sha256=parent_hash,outer_model_sha256=receipt["outer_sha256"],
                   objective_sha256=report["objective_sha256"],outer_exact_check=audit,
                   outer_coordinates=len(outer["variables"]),outer_full_feasibility_claimed=False)
    return points,binding


def _normalized(row):
    nonzero = [(k,F(c)) for k,c in row.items() if c]
    if not nonzero:
        raise ValueError("An empty form cannot separate either source")
    scale = max(abs(c) for _,c in nonzero)
    return tuple(sorted((k,c/scale) for k,c in nonzero))


def _combine(parent_blocks,points,candidates):
    """Merge by actual normalized rational coefficients, preserving each source occurrence."""
    selected = {}
    counts = {name:0 for name in ORIGINS}
    for origin,side,direction,raw in candidates:
        key = _normalized(raw)
        row = dict(key)
        if conic.value(row,points[origin])>=0:
            raise ValueError("A direction does not strictly separate its own pricing source")
        counts[origin] += 1
        selected.setdefault(key,[]).append(dict(source=origin,side=side,direction=direction))
    supports = {frozenset(v for v,_ in key) for key in selected}
    inherited = set()
    if selected:
        for block in parent_blocks:
            entries = block["entries"]
            if len(entries)==1 and len(entries[0])==1:
                old = {v:c for v,c in entries[0][0].items() if c}
                if frozenset(old) in supports:
                    key = _normalized(old)
                    if key in selected:
                        inherited.add(key)
    blocks,rows = [],[]
    for key,occurrences in sorted(selected.items()):
        row = dict(key)
        digest = psd._hash(row)
        name = BANK+"_"+digest
        slacks = {origin:conic.value(row,points[origin]) for origin in ORIGINS}
        rows.append(dict(label=name,normalized_sha256=digest,sources=occurrences,normalized_slacks=slacks,
                         inherited=key in inherited))
        if key not in inherited:
            blocks.append(dict(name=name,entries=[[row]]))
    stats = dict(proposed_by_source=counts,distinct_proposed=len(rows),already_in_parent=len(inherited),
        retained_by_source={s:sum(not row["inherited"] and any(o["source"]==s for o in row["sources"])
                                  for row in rows) for s in ORIGINS},
        retained_separating_by_source={s:sum(not row["inherited"] and row["normalized_slacks"][s]<0
                                            for row in rows) for s in ORIGINS})
    return blocks,rows,stats


def _directions(parent,points,prices):
    for origin in ORIGINS:
        details = prices[origin]
        for side,pop,unit,rank in psd._sides(parent):
            forms,_,_ = psd._side(parent,side,pop,unit,rank,points[origin])
            for record in details["sections"][side]["rows"]:
                terms = tuple(map(tuple,record["terms"]))
                row = psd._row(forms,terms,*psd._ab(record["rule"],record["offset"]))
                if psd._hash(row)!=record["row_sha256"]:
                    raise ValueError("A proposed population row differs from its native rational direction")
                yield origin,side,record["label"],row


def _status(blocks):
    return "EXACT_TWO_SOURCE_SEPARATING_ROWS" if blocks else "NO_NEW_TWO_SOURCE_SEPARATING_ROW_FOUND"


def extend(parent,point):
    if BANK in parent["metadata"]:
        raise ValueError("The two-source pricing family is already present")
    points,bindings = _price_sources(parent,point)
    prices = {}
    for origin in ORIGINS:
        _,prices[origin] = psd.extend(parent,points[origin])
    blocks,rows,stats = _combine(parent["blocks"],points,_directions(parent,points,prices))
    details = dict(status=_status(blocks),bindings=bindings,prices=prices,rows=rows,counts=stats,
        added_variables=0,added_equalities=0,added_scalar_rows=len(blocks),accepted_bounds_changed=False)
    if not blocks:
        return parent,details
    return conic.model(parent["variables"],[*parent["blocks"],*blocks],parent["equations"],
                       dict(parent["metadata"],**{BANK:details})),details


def verify_pricing(parent,point,details):
    points,bindings = _price_sources(parent,point)
    if (conic.plain(bindings)!=conic.plain(details["bindings"]) or set(details["prices"])!=set(ORIGINS)):
        raise ValueError("Different files, LP, objective or pricing points on replay")
    checks = {origin:psd.verify_pricing(parent,points[origin],details["prices"][origin]) for origin in ORIGINS}
    blocks,rows,counts = _combine(parent["blocks"],points,_directions(parent,points,details["prices"]))
    if (conic.plain(rows)!=conic.plain(details["rows"]) or counts!=details["counts"] or
            details["added_scalar_rows"]!=len(blocks) or details["status"]!=_status(blocks)
            or details["added_variables"]!=0 or details["added_equalities"]!=0):
        raise ValueError("The two-source direction, cross-price, normalized row or retention record changed")
    return dict(status=details["status"],source_replays=checks,normalized_rows_replayed=len(blocks))


def local_checks():
    parent_check = psd.local_checks()
    a,b = ORIGINS
    points = {a:{"x":F(-1),"y":F(1)},b:{"x":F(-2),"y":F(-3)}}
    candidates = [(a,"finite","A",{"x":F(2)}),(b,"finite","B",{"x":F(5)}),
                  (b,"ideal","C",{"y":F(7)})]
    parent = [dict(name="old",entries=[[{"y":F(4)}]])]
    blocks,rows,counts = _combine(parent,points,candidates)
    shared = next(row for row in rows if len(row["sources"])==2)
    if (len(blocks)!=1 or blocks[0]["entries"]!=[[{"x":F(1)}]] or
            shared["normalized_slacks"]!={a:F(-1),b:F(-2)} or counts["already_in_parent"]!=1 or
            counts["proposed_by_source"]!={a:1,b:2} or _normalized({"x":1})==_normalized({"x":-1})):
        raise ValueError("Two-source scaling, orientation, prices or parent-prefix deduplication failed")
    if _combine(parent,points,[])[0]:
        raise ValueError("An empty pricing batch added scalar constraints")
    return dict(native=parent_check,positive_proportional_rows_coalesced=True,signed_orientation_checked=True,
                uncompleted_outer_pricing_supported=True,ancestor_row_not_duplicated=True,empty_batch=True)
