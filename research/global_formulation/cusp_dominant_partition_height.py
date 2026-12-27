"""Exact cusp height conditional on a factor of more than half the rank.

For a cusp of total affine rank R=n-1 let X_r be uniform on the integers
-r,-r+2,...,r. Factor variables are independent; height is H=E|sum X_r|.
At most one factor has rank r>R/2. For each such r and every s<=R-r we
record the integral of the number of rank-s companions over the cusps
whose dominant rank is r, in the same count/n units as the parent bins.
Their rank sum is (R-r) times the number of rank-r factors and at most
floor((R-r)/s) companions of rank s can occur in each such cusp.
Subtracting all companion counts leaves the small-only population.

Write z for the sum of the companion variables. Then |z|<=R-r<=r. Direct
summation on the step-two lattice gives the conditional absolute mean
    E_X |X_r+z| = (r+1)/2 + (z^2 - [R even])/(2(r+1)).
For example, as z increases by two, pairing the positive and negative
summands shows that this conditional mean increases by 2(z+1)/(r+1)
for z>=0 in the allowed range. Evaluating at z=0 or 1 determines the
constant. Taking expectations replaces z^2 by sum s(s+2)/3. This proves
the dominant-population contribution exactly, linear in the observations.

Subtract that contribution from the parent's same H/n coordinate. In
the remaining population use the sign-walk lower, uniform upper and
all 29 unimodal-variance tangent inequalities. Proofs of the three are
in cusp_height_support.py and cusp_uniform_height_envelope.py. Each row
is a necessary sum over actual cusps with nonnegative population weights.
The formulas work in both parities; this LP instantiates n=57,R=56.
All short and long affine types and all companion ranks remain covered.
No enumeration or solver call occurs on import.
"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from . import conic, cusp_rank_packing
from .cusp_height_support import N, R, _factor_slots, sign_height, uniform_height
from .cusp_partition_height import _height
from .cusp_uniform_height_envelope import TANGENCIES
from .moments import Program

ROOT = Path(__file__).resolve().parents[2]
BANK = "cusp_dominant_companions"
SMALL = range(1,R//2+1)
BIG = range(R//2+1,R+1)
SOURCES = ("research/global_formulation/cusp_dominant_partition_height.py",
    "research/global_formulation/cusp_rank_packing.py",
    "research/global_formulation/cusp_rank_lift.py", "research/global_formulation/cusp_height_support.py",
    "research/global_formulation/cusp_partition_height.py", "research/global_formulation/cusp_uniform_height_envelope.py",
    "research/global_formulation/data.py", "research/global_formulation/conic.py",
    "research/global_formulation/moments.py")


def _bindings():
    return {s: sha256((ROOT/s).read_bytes()).hexdigest() for s in SOURCES}


def _constant(r,total):
    return F(r+1,2)-F(int(total%2==0),2*(r+1))


def _companion(r,s):
    return F(s*(s+2),6*(r+1))


def _difference(left,right):
    return conic.plus(left,conic.times(-1,right))


def extend(parent):
    before = _bindings()
    old = parent["metadata"]
    if BANK in old["moment_coordinates"]:
        raise ValueError("Dominant companion occupations already registered")
    factors, mass, height, scale = _factor_slots(parent)
    by_rank = {r: {} for r in range(1,R+1)}
    for item in factors:
        by_rank[item["rank"]][item["variable"]] = F(1)
    if not all(by_rank.values()):
        raise ValueError("Incomplete total-rank populations")
    p, names = Program(), []
    small = {s: dict(by_rank[s]) for s in SMALL}
    dominant = {}
    for r in BIG:
        balance = conic.times(R-r,by_rank[r])
        dominant = conic.plus(dominant,conic.times(_constant(r,R),by_rank[r]))
        for s in range(1,R-r+1):
            name = f"cusp_companion_{r}_{s}"
            names.append(name)
            variable = conic.form(**{name: 1})
            p.ge(name+"_nonnegative",variable)
            p.ge(name+"_maximum",_difference(conic.times((R-r)//s,by_rank[r]),variable))
            balance = _difference(balance,conic.times(s,variable))
            dominant[name] = _companion(r,s)
            small[s][name] = F(-1)
        if r<R:
            p.eq(f"cusp_companion_rank_sum_{r}",balance)
    for s, row in small.items():
        p.ge(f"cusp_smallonly_rank_{s}_nonnegative",row)

    small_mass = conic.plus(conic.form(**{mass:F(1,N)}),*(conic.times(-1,by_rank[r]) for r in BIG))
    small_height = _difference(conic.form(**{height: 1}),dominant)
    p.ge("cusp_smallonly_mass_nonnegative",small_mass)
    p.ge("cusp_smallonly_sign_lower",_difference(small_height,conic.times(sign_height(R),small_mass)))
    p.ge("cusp_smallonly_uniform_upper",_difference(conic.times(uniform_height(R),small_mass),small_height))
    triple_variance = conic.plus(*(conic.times(s*(s+2),small[s]) for s in SMALL))
    for t in TANGENCIES:
        upper = conic.plus(conic.times(F(t,2)+F(R%2,8*t),small_mass),
                           conic.times(F(1,8*t),triple_variance))
        p.ge(f"cusp_smallonly_variance_t{t}",_difference(upper,small_height))
    if len(names)!=378 or len(p.equations)!=27:
        raise ValueError("The complete dominant-rank and companion census changed")
    details = dict(total_rank=R,n=N,large_ranks=list(BIG),small_ranks=list(SMALL),
        common_raw_ideal_measure_scale=scale, parent_mass=mass,parent_height=height,
        small_only_mass=small_mass,small_only_height=small_height,
        dominant_height=dominant,small_only_counts=small,
        added_variables=len(names),added_equations=len(p.equations),added_scalar_rows=len(p.blocks),
        source_bindings=before,actual_polytope_lift="integrated companion count/n conditional on unique dominant rank")
    metadata = dict(old,moment_coordinates={**old["moment_coordinates"],BANK:[[[name],name] for name in names]},
        measure_mass_scales={**old["measure_mass_scales"],BANK:scale},
        equality_labels=[*old["equality_labels"],*p.labels],
        equality_positive_divisors=[*old["equality_positive_divisors"],*p.equality_scales],
        cusp_dominant_partition_height=details)
    child = conic.model([*parent["variables"],*names],[*parent["blocks"],*p.blocks],
                        [*parent["equations"],*p.equations],metadata)
    if _bindings()!=before:
        raise ValueError("A bound source changed during the dominant height extension")
    return child,details


def local_checks():
    before = _bindings()
    signed_checks = 0
    for total in (*range(1,21),55,56,57):
        for r in range(total//2+1,total+1):
            for z in range(-(total-r),total-r+1,2):
                direct = F(sum(abs(x+z) for x in range(-r,r+1,2)),r+1)
                expected = _constant(r,total)+F(z*z,2*(r+1))
                if direct!=expected:
                    raise ValueError("Conditional height differs from direct signed summation")
                signed_checks+=1
    parent = cusp_rank_packing._fixture_parent()
    meta = parent["metadata"]
    ideal = "projected_ideal_vertices"
    height = "fixture_absolute_height"
    registry = dict(meta["moment_coordinates"])
    registry[ideal] = [*registry[ideal],[["absolute_height"],height]]
    parent = conic.model([*parent["variables"],height],parent["blocks"],parent["equations"],
                        dict(meta,moment_coordinates=registry))
    child, details = extend(parent)
    point = dict.fromkeys(child["variables"],F(0))
    # Every legal (dominant rank, companion rank) interface occurs in the
    # tagged population. Repeated forests simply add another population unit.
    profiles = []
    for r in BIG:
        if r==R:
            profiles.append((("A",r),))
        for s in range(1,R-r+1):
            remainder = R-r-s
            profiles.append((("A",r),("A",s))+((("A",remainder),) if remainder else ()))
    profiles += [(("D",31),("A",17),("E",8)), (("A",28),("A",28)),
                 (("D",10),)*4+(("D",16),), (("A",1),)*R]
    small_height, small_mass, big_height = F(0), F(0), F(0)
    for profile in profiles:
        parts = [s for _,s in profile]
        if sum(parts)!=R:
            raise ValueError("Invalid arithmetic control")
        H = _height(parts)
        unit = F(1,N)
        point["fixture_ideal_mass"]+=1
        point[height]+=H*unit
        for (kind,s),count in Counter(profile).items():
            cusp_rank_packing._set_factor(point,kind,s,count)
        r = max(parts)
        if 2*r>R:
            companions = Counter(parts)
            del companions[r]
            exact = _constant(r,R)+sum(_companion(r,s)*k for s,k in companions.items())
            if H!=exact:
                raise ValueError("The quadratic dominant formula fails an actual product distribution")
            big_height+=H*unit
            for s,k in companions.items():
                point[f"cusp_companion_{r}_{s}"]+=k*unit
        else:
            small_height+=H*unit
            small_mass+=unit
    conic.check_point(child,point)
    if (conic.value(details["small_only_height"],point)!=small_height
            or conic.value(details["small_only_mass"],point)!=small_mass
            or conic.value(details["dominant_height"],point)!=big_height
            or len(child["variables"])-len(parent["variables"])!=378
            or child["blocks"][:len(parent["blocks"])]!=parent["blocks"]
            or child["equations"][:len(parent["equations"])]!=parent["equations"]):
        raise ValueError("The conditional measure units or parent retention changed")
    if _bindings()!=before:
        raise ValueError("A bound source changed during the dominant height regressions")
    return dict(status="CUSP_DOMINANT_PARTITION_HEIGHT_CHECKED",
        direct_signed_lattice_checks=signed_checks,complete_companion_slots_checked=378,
        integrated_product_fixture_size=len(profiles),all_small_only_variance_tangents=len(TANGENCIES),
        full_raw_height_split_checked=True, source_bindings=before)
