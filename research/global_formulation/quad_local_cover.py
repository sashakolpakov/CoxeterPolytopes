"""The complete finite-eight/ideal-five local face theorem in dimension 57.

The cited composition applies to every finite-sided finite-volume hyperbolic
Coxeter polytope of dimension at most 80, including every product cusp.
It assigns a finite unit to same-component distance <=8, distance 9 with
a whole-component leaf, or whole rank <=17. A finite cross-component pair
earns one half if one marked component has rank <=5 and the other mark is
one of the designated fork or middle nodes. The ideal rule is literal on
every whole varying factor through order 17, and pays distance <=5 or
feature-near distances 6..9 at every higher order. The complete source
proves two units on each triangle without using coupons, and one on each
quadrilateral using these coupons. No ambient extension is needed.

Subtract the finite nonleaf distance-nine pairs of rank >=18 from the
parent's coarse finite pool. At an ideal corner add the pointwise positive
and negative differences from the current literal payment with their own
signs. At order >=18 the two ideal laws coincide. Count each small-factor
pair with multiplicity V/(r+1), for every possible choice of spectators.
The sums of all three face-class allocations recover these complete
vertex populations. The cross-coupon count is a product of the two
different finite factor multiplicities, times the numbers of eligible
marked nodes. Existing second moments give that product exactly. For a
missing type product retain its true aggregate over all small factors at
the designated larger type, and bound it on each side by available rank.
These split weights leave all 26 original potentials free in the dual.
"""
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path

from . import coarse_face_capacity as coarse, conic, data, shared_mixed_edges
from .moments import Program


N = 57
BANK = "finite_eight_ideal_five_cover"
RESULT = "results/fresh_finite8_ideal5_combined_payments_20261017"
SOURCES = (*coarse.SOURCES, RESULT+".md", RESULT+".json",
           "results/fresh_ideal5_small_factor_payments_20261017.md",
           "results/fresh_finite8_a17_d11_coupon_budget_20261017.md",
           "scripts/fresh_finite8_ideal5_combined_payments_20261017.py",
           "research/global_formulation/shared_mixed_edges.py")
ROOT = Path(__file__).resolve().parents[2]

# Complement of the accepted pair set in the frozen 16-target census.
# The local check compares a digest of ALL reconstructed paid pairs to
# the same canonical projection of the archived source, including A,D.
_MISSING = {
    ("B",14): "0-11 1-11 11-12 11-13",
    ("B",15): "0-12 1-12 2-12 12-13 12-14",
    ("B",16): "0-11 0-12 0-13 1-12 1-13 2-13 3-13 11-14 11-15 12-14 12-15 13-14 13-15",
    ("B",17): "0-10 0-11 0-12 0-13 0-14 1-11 1-12 1-13 1-14 2-12 2-13 2-14 3-13 3-14 4-14 "
              "10-15 10-16 11-15 11-16 12-15 12-16 13-15 13-16 14-15 14-16",
    ("C",14): "0-10 0-11 0-12 0-13 1-13 2-13 3-13",
    ("C",15): "0-10 0-11 0-12 0-13 0-14 1-13 1-14 2-14 3-14 4-14",
    ("C",16): "0-10 0-11 0-12 0-13 0-14 0-15 1-12 1-13 1-14 1-15 2-13 2-14 2-15 3-14 3-15 4-15 5-15",
    ("C",17): "0-10 0-11 0-12 0-13 0-14 0-15 0-16 1-11 1-12 1-13 1-14 1-15 1-16 "
              "2-12 2-13 2-14 2-15 2-16 3-13 3-14 3-15 3-16 4-14 4-15 4-16 5-15 5-16 6-16",
}


@cache
def _small_paid(kind,m):
    pairs = set(combinations(range(m),2))
    if m <= 13:
        return pairs
    if kind == "A":
        return {(i,j) for i,j in pairs if min(j-i,m-j+i)<=5}
    if kind == "D":
        left, right = (0,m-4,m-3), (m-5,m-2,m-1)
        return pairs-{tuple(sorted((i,j))) for i in left for j in right}
    return pairs-{tuple(map(int,p.split("-"))) for p in _MISSING[kind,m].split()}


@cache
def _ideal_differences():
    old = data.literal_module()
    result = {}
    for kind,r in shared_mixed_edges._types(True):
        m = r+1
        increase = decrease = F(0)
        if m<=17:
            paid = _small_paid(kind,m)
            for i,j in combinations(range(m),2):
                delta = int((i,j) in paid) - old.affine_weight(kind,m,i,j)
                increase += max(0,delta)
                decrease += max(0,-delta)
        result[kind,r] = (increase,decrease)
    return result


def _finite_lost(kind,r):
    if r<=17:
        return 0
    # For A/B the r-9 pairs along the path include two leaf cases.
    # In D there is one long-end leaf and two fork-end leaf cases.
    return r-12 if kind=="D" else r-11


def _coupon_nodes(kind,r):
    if kind=="D" and 11<=r<=16:
        return 3
    if kind=="A" and r in (13,15):
        return 1
    return 2 if (kind,r)==("A",17) else 0


def _coupons(parent, finite, scale, add, program):
    entries = parent["metadata"]["moment_coordinates"][shared_mixed_edges.FINITE]
    slots = {tuple(sorted(m)):v for m,v in entries}
    total = {}
    for (kind,r),large in finite.items():
        positions = _coupon_nodes(kind,r)
        if not positions:
            continue
        represented, missing = {}, {}
        for (other,s),small in finite.items():
            if s>5:
                continue
            key = tuple(sorted((f"u_{kind}{r}",f"u_{other}{s}")))
            if key in slots:
                represented[slots[key]] = s*scale/N**2
            else:
                missing[small] = (s*((N-s)//r))*scale/N**3
        marked = represented
        if missing:
            remainder = add(f"local_cover_unrepresented_small_marks_at_{kind}{r}")
            budget = conic.form(**{large:(N-r)*scale/N**3})
            program.ge(f"local_cover_{kind}{r}_large_side_rank",
                       conic.plus(budget,conic.times(-1,represented),conic.times(-1,remainder)))
            program.ge(f"local_cover_{kind}{r}_small_side_rank",conic.plus(missing,conic.times(-1,remainder)))
            marked = conic.plus(represented,remainder)
        total = conic.plus(total,conic.times(F(positions,2),marked))
    return total


def extend(parent):
    meta = parent["metadata"]
    if coarse.REGISTRY not in meta["moment_coordinates"] or BANK in meta["moment_coordinates"]:
        raise ValueError("Expected the coarse face marginal before this local cover")
    finite,ideal,sf,si = shared_mixed_edges._populations(parent)
    program, names = Program(), []
    def add(name):
        names.append(name)
        row = conic.form(**{name:1})
        program.ge(name+"_nonnegative",row)
        return row
    totals = {"finite_loss": {slot:sf*_finite_lost(k,r)/N**3 for (k,r),slot in finite.items()
                               if _finite_lost(k,r)}}
    for side,index in (("ideal_increase",0),("ideal_decrease",1)):
        totals[side] = {ideal[k,r]: si*diff[index]/(N*(r+1))
                        for (k,r),diff in _ideal_differences().items() if diff[index]}
    totals["coupon"] = _coupons(parent,finite,sf,add,program)
    pools = {k:[] for k in totals}
    for group in coarse.GROUPS:
        allocated = {}
        for role,total in totals.items():
            allocated[role] = add("local_cover_"+group+"_"+role) if total else {}
            pools[role].append(allocated[role])
        base = conic.form(**{"coarse_paid_"+group+"_finite":1})
        finite_pay = conic.plus(base,conic.times(-1,allocated["finite_loss"]))
        known_finite = conic.plus(*(conic.form(**{f"{group}_atom{j}":1}) for j in coarse.FINITE_PAID_ATOMS))
        program.ge(group+"_local_cover_retains_finite_atoms",conic.plus(finite_pay,conic.times(-1,known_finite)))
        old_ideal = conic.form(**{group+"_atom2":1})
        i = conic.plus(old_ideal,allocated["ideal_increase"],conic.times(-1,allocated["ideal_decrease"]))
        program.ge(group+"_local_cover_lost_ideal_paid",conic.plus(old_ideal,conic.times(-1,allocated["ideal_decrease"])))
        program.ge(group+"_local_cover_added_ideal_unpaid",conic.plus(
            conic.form(**{group+"_ideal_corner":1}),conic.times(-1,old_ideal),conic.times(-1,allocated["ideal_increase"])))
        program.ge(group+"_local_cover_ideal_coarse_ceiling",conic.plus(
            conic.form(**{"coarse_paid_"+group+"_ideal":1}),conic.times(-1,i)))
        program.ge(group+"_local_cover_coupon_at_right",conic.plus(
            conic.form(**{group+"_right_corner":1}),conic.times(-2,allocated["coupon"])))
        if group=="triangle":
            program.ge("local_cover_triangle_two_regular_units",conic.plus(finite_pay,i,conic.form(triangles=-2)))
        if group=="quad":
            program.ge("local_cover_quadrilateral_total",conic.plus(finite_pay,i,allocated["coupon"],conic.form(quadrilaterals=-1)))
    for role,available in totals.items():
        if available:
            program.eq("local_cover_"+role+"_marginal",conic.plus(*pools[role],conic.times(-1,available)))
    details = dict(dimension=N, source_theorem_domain="finite-sided finite-volume Coxeter chambers of dimension at most 80",
        finite_types=len(finite), ideal_types=len(ideal), new_coordinates=len(names),
        added_equalities=len(program.equations), added_scalar_rows=len(program.blocks),
        face_proof=RESULT+".md", all_spectator_factors_allowed=True,
        original_weights_remain_free=True, raw_second_product_scale=sf/N**2)
    newmeta = dict(meta,moment_coordinates={**meta["moment_coordinates"],BANK:[[[v],v] for v in names]},
        measure_mass_scales={**meta["measure_mass_scales"],BANK:1},
        equality_labels=[*meta["equality_labels"],*program.labels],
        equality_positive_divisors=[*meta["equality_positive_divisors"],*program.equality_scales],
        finite_eight_ideal_five_cover=details)
    return conic.model([*parent["variables"],*names],[*parent["blocks"],*program.blocks],
                       [*parent["equations"],*program.equations],newmeta),details


def local_checks():
    receipt = json.loads((ROOT/(RESULT+".json")).read_text())
    if (receipt["quadrilateral_minimum"],receipt["triangle_minimum"],receipt["finite_budget_dimension_maximum"]) != ("1","2",80):
        raise ValueError("The source composition or its dimension range changed")
    replay = []
    for m in range(14,18):
        for k in ("A","B","C","D"):
            paid = sorted(_small_paid(k,m))
            if len(paid)!=receipt["small_order_costs"][str(m)][k]:
                raise ValueError("The paid-set projection disagrees with the source composition")
            replay.append(dict(kind=k,order=m,paid_pairs=paid))
    projection = (json.dumps(replay,separators=(",",":"))+"\n").encode()
    if sha256(projection).hexdigest()!="1773948c1655085a0bd93fd6730ee69fd5852393ce21a779aaca2bf2f0ebad75":
        raise ValueError("The 16 literal paid sets differ from the frozen source pair lists")
    finite_cases = 0
    for k,r in shared_mixed_edges._types(False):
        if r<=17:
            continue
        graph = data.graph(k,r)
        lost = sum(distance==9 and j>i and len(graph[i])>1 and len(graph[j])>1
                   for i in range(r) for j,distance in coarse._distances(graph,i).items())
        if lost!=_finite_lost(k,r):
            raise ValueError("The finite paid complement disagrees with a native pair census")
        finite_cases += 1
    for (k,r),(up,down) in _ideal_differences().items():
        if up<0 or down<0 or up+down>comb(r+1,2):
            raise ValueError("Invalid ideal weight split")
    # In a D16 + A3 + A1 + A37 forest the 12 cross pairs contribute six.
    # A3 is absent from the D16 pair registry; its three marked nodes use
    # the missing-product variable. This is a real rank-normalization test.
    fixture = shared_mixed_edges._fixture()
    finite,_,sf,_ = shared_mixed_edges._populations(fixture)
    fixture["metadata"]["moment_coordinates"][shared_mixed_edges.FINITE] = [
        [["u_A1","u_D16"],"pair_A1_D16"]]
    p = Program()
    def add(name):
        return conic.form(**{name:1})
    coupons = _coupons(fixture,finite,sf,add,p)
    point = {key:F(0) for key in coupons}
    for k,r in (("D",16),("A",3),("A",1),("A",37)):
        point[finite[k,r]] = N
    point["pair_A1_D16"] = 1
    point["local_cover_unrepresented_small_marks_at_D16"] = 3
    if conic.value(coupons,point)!=6:
        raise ValueError("Finite product terms and missing cross pairs use different units")
    return dict(full_affine_paid_sets=16, native_long_finite_censuses=finite_cases,
                finite_mixed_moment_and_missing_pair_fixture=True, exact_archived_pair_projection_sha256=sha256(projection).hexdigest())
