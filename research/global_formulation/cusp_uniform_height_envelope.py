"""Uniform variance and dominant-factor upper supports for cusp height.

Let the total factor rank be R and let V=sum_i r_i(r_i+2)/3 be the
variance of the sum of the independent centered uniform rank variables.
Its symmetric unimodal distribution is a mixture of centered discrete
uniforms on nested intervals of the same parity. For each such uniform
X_m, 4(E|X_m|)^2 <= 3 Var(X_m) + (R mod 2), by the elementary uniform
absolute-mean formula. Jensen's inequality gives this bound also for the
mixture. Thus for H=E|sum X_ri| and every t>0,
    H <= t/2 + [3V + (R mod 2)]/(8t).

If r>R/2 occurs there is precisely one such factor. The remaining sum is
symmetric unimodal with support of rank R-r, hence its absolute value is
stochastically dominated by the uniform of that rank. The conditional
expectation of |X_r+z| is even and nondecreasing in |z|. Consequently
H<=h(r,R-r)=E|X_r+X_(R-r)|. The other factors have variance at least
their total rank R-r. We can therefore subtract from the variance upper
bound, once at the dominant factor, the positive part of
    t/2 + [3*(r*(r+2)/3+R-r)+(R mod 2)]/(8t) - h(r,R-r).

Since sum r_i = R the bound is an additive rational cost on ALL ranks.
This proof covers both parities and arbitrary total rank. The registered
LP instantiates R=56 and all integer tangencies 1..29. Each row is summed
in the same ideal population as the parent, with its count/n and H/n
coordinates. No new moment variables or selected cusp diagrams are used.
"""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from . import conic
from .cusp_height_support import N, R, _factor_slots, two_uniform_height
from .cusp_partition_height import _height, _partitions, _row, _variance_costs
from .moments import Program

ROOT = Path(__file__).resolve().parents[2]
TANGENCIES = tuple(range(1,30))
SOURCES = ("research/global_formulation/cusp_uniform_height_envelope.py",
    "research/global_formulation/cusp_partition_height.py", "research/global_formulation/cusp_height_support.py",
    "research/global_formulation/cusp_height_pricing.py", "research/global_formulation/cusp_rank_lift.py",
    "research/global_formulation/data.py", "research/global_formulation/conic.py",
    "research/global_formulation/moments.py")


def _bindings():
    return {s: sha256((ROOT/s).read_bytes()).hexdigest() for s in SOURCES}


def costs(total,t):
    if type(total) is not int or total<1 or type(t) is not int or t<1:
        raise ValueError("This construction uses positive integer total rank and tangent")
    if total%2==0:
        return _variance_costs(t,total)
    # The odd-parity lattice adds one to three times the variance.
    constant = F(t,2)+F(1,8*t)
    result = {}
    for r in range(1,total+1):
        variance_term = F(r*(r+2),8*t)
        cost = constant*F(r,total)+variance_term
        if 2*r>total:
            minimum = constant+variance_term+F(3*(total-r),8*t)
            cost -= max(0,minimum-two_uniform_height(r,total-r))
        result[r] = cost
    return result


def extend(parent):
    before = _bindings()
    factors, mass, height, scale = _factor_slots(parent)
    p = Program()
    for t in TANGENCIES:
        row = _row(factors,height,scale,costs(R,t))
        p.ge(f"uniform_ideal_height_variance_dominant_t{t}",row)
    if len(p.blocks)!=len(TANGENCIES):
        raise ValueError("A declared uniform tangent row was omitted")
    details = dict(n=N, total_rank=R, tangencies=list(TANGENCIES),
        all_affine_types=len(factors), ideal_scale=scale, ideal_mass_slot=mass,
        ideal_height_slot=height, row_units="parent scale times integrated (sum rank costs minus H)/n",
        complete_lift="all integral rank partitions via variance support and unique dominant factor",
        all_original_rows_and_coordinates_retained=True, added_coordinates=0,
        added_inequalities=len(p.blocks), source_bindings=before)
    child = conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                        dict(parent["metadata"],cusp_uniform_height_envelope=details))
    if _bindings()!=before:
        raise ValueError("A height envelope source changed during registration")
    return child,details


def local_checks():
    before = _bindings()
    checks = 0
    for total in range(1,13):
        ranks = tuple(range(1,total+1))
        tables = [costs(total,t) for t in TANGENCIES]
        for parts in _partitions(ranks,total):
            H = _height(parts)
            if 4*H**2>sum(r*(r+2) for r in parts)+(total%2):
                raise ValueError("Symmetric unimodal variance inequality failed")
            for table in tables:
                if sum(table[r] for r in parts)<H:
                    raise ValueError("An exact rational tangent excludes a rank partition")
                checks+=1
    full_checks = 0
    for t in TANGENCIES:
        table = costs(R,t)
        for r in range(R+1):
            computed = table.get(r,0)+table.get(R-r,0)
            target = two_uniform_height(r,R-r)
            if computed<target or (min(r,R-r)<=1 and computed!=target):
                raise ValueError("A full-rank two-factor support or sharp control failed")
            full_checks+=1
    table = costs(R,14)
    profile = (10,10,10,10,16)
    if sum(table[r] for r in profile)!=F(97,7) or _height(profile)!=F(292320,22627):
        raise ValueError("The five-factor height budget changed")
    # With one ideal population unit, counts are multiplicity/N and height
    # is H/N. The parent scale N recovers exactly the unnormalized slack.
    factors = [dict(variable="ten",rank=10),dict(variable="sixteen",rank=16)]
    actual = conic.value(_row(factors,"height",N,table),dict(
        ten=F(4,N),sixteen=F(1,N),height=_height(profile)/N))
    if actual!=F(97,7)-_height(profile):
        raise ValueError("The integrated cusp-height units differ")
    if _bindings()!=before:
        raise ValueError("A height envelope source changed during arithmetic checks")
    return dict(status="CUSP_UNIFORM_HEIGHT_ENVELOPE_CHECKED",all_parity_small_profiles=checks,
                full_rank_binary_controls=full_checks, raw_unit_check=True,
                five_factor_uniform_upper="97/7",source_bindings=before)
