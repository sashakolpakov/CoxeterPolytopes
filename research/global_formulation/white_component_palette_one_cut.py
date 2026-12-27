"""Append just the most violated original-unit row found by the palette pricer.

Run the full interval/class screen and the existing bounded finalist pricing
once. Rank the emitted finalists by their exact per-two-face scalar slack
before any row normalization. Break ties by the content-based row ID and
the canonical palette witness. A proof replay uses the saved palette, source
support and rational tolls to reconstruct the universal finite rank-packing
bound and ideal contribution. It does not rerun the screening or global
price search. A no-cut receipt describes that pricing run and asserts no
exhaustion of valid prices, palettes outside the screen, or geometric data.
"""
from fractions import Fraction as F

from . import conic, shared_mixed_edges as mixed, surviving_rank_population as top
from . import triangle_ratio_pricing as ranking, white_component_palette as palette
from . import white_rank_payment as white
from .cusp_height_pricing import _checked_point
from .moments import Program


BANK = "white_component_palette_one_cut"
SOURCES = tuple(sorted(set((*palette.SOURCES,"research/global_formulation/white_component_palette_one_cut.py"))))


def _digest(value):
    return conic.digest_bytes(conic.canonical(value))


def _choose(items):
    candidates = [item for item in items if F(item["exact_dual_slack"])<0]
    return min(candidates,key=lambda v:(F(v["exact_dual_slack"]),v["row_id"],conic.canonical(v))) if candidates else None


def _reconstruct(parent,point,witness):
    lo,hi,mode = witness["palette"]
    pal = lo,hi,mode
    a,high = F(witness["score"]),witness["high"]
    if not (type(lo) is int and type(hi) is int and 1<=lo<=hi<=palette.N-2 and
            mode in palette.MODES and a in white.SCORES and type(high) is bool):
        raise ValueError("Unrecognized palette, color or score for replay")
    finite,ideal,sf,si = mixed._populations(parent)
    known = tuple(sorted(t for t,slot in finite.items() if point[slot]))
    given = {tuple(t):F(v) for t,v in witness["tolls"]}
    if (len(given)!=len(witness["tolls"]) or not set(given)<=set(known)
            or any(v<=0 for v in given.values())):
        raise ValueError("Noncanonical or invalid component toll witness")
    toll = {t:given.get(t,F(0)) for t in known}
    known_ideal = tuple(sorted(t for t,slot in ideal.items() if point[slot]))
    states = tuple(st for st in top._states(finite) if point[ranking._state_name(*st)])
    polys = {t:palette._poly(t,pal) for t in known}
    floors = palette._bounds(states,known,polys,toll,high,a)
    row = palette._project(white._face_cap(a),finite,ideal,sf,si,floors,known,known_ideal,toll,pal,high,a)
    row_id = palette.BANK+"_"+_digest(row)[:16]
    slack = conic.value(row,point)
    if row_id!=witness["row_id"] or slack!=F(witness["exact_dual_slack"]) or slack>=0:
        raise ValueError("Regenerated original-coordinate row, exact slack or content ID differs")
    return row


def _summary(record):
    return {k:record[k] for k in ("n","complete_rank_intervals","component_families","source_signature_groups",
            "screened_score_color_groups","positive_screen_opportunities","pricing_finalists",
            "promising_groups_outside_finalist_budget","finalists_per_mode_per_color","source_support",
            "source_ideal_support")}


def _checked_record(parent,point,record):
    if record["source_point_sha256"]!=_digest(point) or record["exhaustion_claimed"] is not False:
        raise ValueError("Source binding or scope of the palette receipt changed")
    summary = record["screen"]
    items = record["finalist_slacks"]
    if (summary["pricing_finalists"]!=len(items) or summary["positive_screen_opportunities"]!=
            len(items)+summary["promising_groups_outside_finalist_budget"]):
        raise ValueError("The palette screening and finalist bookkeeping disagree")
    negative = [(F(v),rid) for v,rid in items if F(v)<0]
    if any((F(v)<0)!=(rid is not None) for v,rid in items):
        raise ValueError("A recorded negative finalist lost its row identifier")
    choice = record["selected"]
    if not negative:
        if (choice is not None or record["added_scalar_rows"]!=0 or
                record["status"]!="NO_VIOLATED_PALETTE_FINALIST_RECORDED"):
            raise ValueError("A no-cut receipt contains an unexpected row or claim")
        return None
    if (choice is None or (F(choice["exact_dual_slack"]),choice["row_id"])!=min(negative) or
            record["added_scalar_rows"]!=1 or record["status"]!="EXACT_ONE_PALETTE_CUT"):
        raise ValueError("The selected row is not the strongest recorded original-unit violation")
    return _reconstruct(parent,point,choice)


def extend(parent,point):
    if top.BANK not in parent["metadata"]:
        raise ValueError("Missing the top-state packing used to price the palette")
    point = _checked_point(parent,point)
    forms,report = palette._search(parent,point)
    chosen = _choose(report["checks"])
    record = dict(source_point_sha256=_digest(point),screen=_summary(report),pricing_record_sha256=_digest(report),
        finalist_slacks=[[v["exact_dual_slack"],v["row_id"]] for v in report["checks"]],selected=chosen,
        added_scalar_rows=int(chosen is not None),added_variables=0,exhaustion_claimed=False,
        accepted_bounds_changed=False,status="EXACT_ONE_PALETTE_CUT" if chosen else "NO_VIOLATED_PALETTE_FINALIST_RECORDED")
    row = _checked_record(parent,point,record)
    if row is None:
        if forms:
            raise ValueError("A separated palette row was lost")
        return parent,record
    row_id = chosen["row_id"]
    if row!=forms[row_id] or any(b["name"]==row_id for b in parent["blocks"]):
        raise ValueError("The one-cut projection changed the priced row or repeated a parent constraint")
    p = Program()
    p.ge(row_id,row)
    key = BANK+"_"+_digest(row)[:16]
    if key in parent["metadata"]:
        raise ValueError("The one-cut receipt is already present in the parent")
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       dict(parent["metadata"],**{key:record})),record


def verify_pricing(parent,point,details):
    row = _checked_record(parent,_checked_point(parent,point),details)
    return dict(selected_rows=int(row is not None),exact_original_row_reconstructed=row is not None,
                minimum_recorded_finalist_slack_checked=True,screening_repeated=False,exhaustion_claimed=False)


def local_checks():
    items = [dict(exact_dual_slack=F(-3,7),row_id="b"),dict(exact_dual_slack=F(-3,7),row_id="a"),
             dict(exact_dual_slack=F(-1,4),row_id="c")]
    if _choose(items)["row_id"]!="a" or _choose([dict(exact_dual_slack=0,row_id=None)]) is not None:
        raise ValueError("One-cut selection lost the strongest original-unit price")
    return dict(palette=palette.local_checks(),negative_tie_and_no_cut_selection=True)
