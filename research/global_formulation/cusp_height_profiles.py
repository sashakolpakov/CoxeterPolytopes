"""Joint product-height bounds for every cusp rank profile above a resolution.

In the small-only population of cusp_dominant_partition_height, condition on
the complete multiset P of ranks >= K. Its independent signed uniforms have
sum S. The remaining factors have ranks < K and fixed total s. Among such
sums Z, in convex order the smallest is s fair signs and the largest packs
as many ranks K-1 as possible, followed by the remainder. Indeed increasing
(a,b) to (a+1,b-1) for a>=b>=1, within the rank cap, increases the absolute
tails. At signed position 2j-a-b the old mass is min(j+1,a+b-j+1,b+1)
divided by (a+1)(b+1). The new-to-old ratio exceeds one on the two tails
and is below one on the central plateau. Symmetry converts this to convex
order, preserved on adding independent summands. Splitting into fair signs
gives the other extreme.

For h(z)=E|S+z|, on the lattice of the residual sum the centered step-two
second difference is 4 Pr(S=-z) when the total rank is even. On the residual
interval let m,M be the least and greatest of these probabilities at its
interior lattice points. Then h(z)-m*z^2/2 and M*z^2/2-h(z) are convex.
The convex-order comparisons bound E h(Z) above by each of the expressions
    H_packed - m*(V_packed-V)/2 and H_signs + M*(V-V_signs)/2,
where V=sum r(r+2)/3 over the small ranks. Each actual cusp contributes its
profile mass, residual variance and height in the common count/n units.
Their sums recover the parent mass, middle-rank census, residual variance
and height. Every integer profile is covered. The convex-order statement
is rank-uniform; the curvature formula here uses even total rank.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from pathlib import Path

from . import conic, cusp_dominant_partition_height as dominant
from .cusp_partition_height import _height, _partitions
from .moments import Program

ROOT = Path(__file__).resolve().parents[2]
SOURCES = tuple(sorted(set(dominant.SOURCES) | {"research/global_formulation/cusp_height_profiles.py"}))
CUTOFF = 8
BANK = "cusp_height_profiles"


def _bindings():
    return {s:sha256((ROOT/s).read_bytes()).hexdigest() for s in SOURCES}


@cache
def _law(parts):
    counts = (1,)
    for rank in parts:
        expanded = []
        window = 0
        for j in range(len(counts)+rank):
            if j < len(counts):
                window += counts[j]
            if j > rank:
                window -= counts[j-rank-1]
            expanded.append(window)
        counts = tuple(expanded)
    return counts


def _variance(parts):
    return F(sum(r*(r+2) for r in parts),3)


def _profiles(total, maximum, cutoff):
    def visit(start, remaining, prefix):
        yield prefix
        for r in range(start,min(remaining,maximum)+1):
            yield from visit(r, remaining-r, prefix+(r,))
    return visit(cutoff,total,())


@cache
def _extremes(parts, total, cutoff):
    middle = sum(parts)
    s = total-middle
    quotient,remainder = divmod(s,cutoff-1)
    packed = (cutoff-1,)*quotient + ((remainder,) if remainder else ())
    counts = _law(parts)
    mass = sum(counts)
    curvature = [F(counts[(middle-z)//2],mass) if abs(z)<=middle else F(0)
                 for z in range(-s+2,s,2)]
    means = [sum(c*abs(2*i-middle+2*j-s) for i,c in enumerate(counts)) for j in range(s+1)]
    def joined_height(other):
        law = _law(other)
        return F(sum(c*m for c,m in zip(law,means)),mass*sum(law))
    signs = (1,)*s
    return (_variance(signs),_variance(packed),joined_height(signs),joined_height(packed),
            min(curvature,default=F(0))/2,max(curvature,default=F(0))/2)


def _form(row):
    return {k:F(v) for k,v in row.items()}


def extend(parent):
    before = _bindings()
    meta = parent["metadata"]
    if BANK in meta or (meta["threshold"],meta["upper_dimension"]) != (57,57):
        raise ValueError("Expected a dimension-57 model without profile heights")
    pool = meta["cusp_dominant_partition_height"]
    total = pool["total_rank"]
    if total != 56:
        raise ValueError("Expected the even total rank 56")
    rank_counts = {int(k):_form(row) for k,row in pool["small_only_counts"].items()}
    middle = {r:dict(rank_counts[r]) for r in range(CUTOFF,total//2+1)}
    mass, height = _form(pool["small_only_mass"]),_form(pool["small_only_height"])
    variance = conic.plus(*(conic.times(F(r*(r+2),3),rank_counts[r]) for r in range(1,CUTOFF)))
    p, names = Program(), []
    profiles = variable_variances = 0
    for parts in _profiles(total,total//2,CUTOFF):
        profiles += 1
        code = "_".join(map(str,parts)) or "empty"
        name = "cusp_profile_"+code
        names.append(name)
        p.ge(name+"_nonnegative",{name:F(1)})
        mass[name] = -1
        for r,k in Counter(parts).items():
            middle[r][name] = -k
        v0,v1,h0,h1,b0,b1 = _extremes(parts,total,CUTOFF)
        if v0 == v1:
            if h0 != h1:
                raise ValueError("Unique residual law has inconsistent heights")
            variance[name],height[name] = -v0,-h0
            continue
        variable_variances += 1
        vol = name+"_variance"
        names.append(vol)
        variance[vol] = -1
        p.ge(vol+"_min",{vol:F(1),name:-v0})
        p.ge(vol+"_max",{vol:F(-1),name:v1})
        upper0 = {name:h1-b0*v1,vol:b0}
        upper1 = {name:h0-b1*v0,vol:b1}
        if b0 == b1:
            if h1-b0*v1 != h0-b1*v0:
                raise ValueError("Constant-curvature bounds disagree")
            height[name],height[vol] = -(h1-b0*v1),-b0
        else:
            h = name+"_height"
            names.append(h)
            p.ge(h+"_sign_lower",{h:F(1),name:-h0})
            p.ge(h+"_packed_upper",{**upper0,h:F(-1)})
            p.ge(h+"_variance_upper",{**upper1,h:F(-1)})
            height[h] = -1
    p.eq("cusp_profile_mass",mass)
    for r,row in middle.items():
        p.eq(f"cusp_profile_rank_{r}",row)
    p.eq("cusp_profile_shared_residual_variance",variance)
    p.eq("cusp_profile_shared_height",height)
    details = dict(cutoff=CUTOFF,total_rank=total,small_only_rank_maximum=total//2,
        profiles=profiles,profiles_with_free_residual_variance=variable_variances,
        new_coordinates=len(names), equalities=len(p.equations), inequalities=len(p.blocks),
        lift="mass, residual variance and absolute height per complete middle-rank multiset, in count/n units",
        source_bindings=before)
    updated = dict(meta,moment_coordinates={**meta["moment_coordinates"],BANK:[[[v],v] for v in names]},
        measure_mass_scales={**meta["measure_mass_scales"],BANK:pool["common_raw_ideal_measure_scale"]},
        equality_labels=[*meta["equality_labels"],*p.labels],
        equality_positive_divisors=[*meta["equality_positive_divisors"],*p.equality_scales],
        **{BANK:details})
    if before != _bindings():
        raise ValueError("A profile source changed during generation")
    return conic.model([*parent["variables"],*names],[*parent["blocks"],*p.blocks],
                       [*parent["equations"],*p.equations],updated),details


def local_checks():
    checks = 0
    for total in range(2,23,2):
        for cutoff in range(2, min(7,total)+1):
            all_profiles = set(_profiles(total,total,cutoff))
            used = set()
            for parts in _partitions(tuple(range(1,total+1)),total):
                profile = tuple(r for r in parts if r>=cutoff)
                used.add(profile)
                v = _variance([r for r in parts if r<cutoff])
                v0,v1,h0,h1,b0,b1 = _extremes(profile,total,cutoff)
                H = _height(parts)
                if not (v0<=v<=v1 and h0<=H<=min(h1-b0*(v1-v),h0+b1*(v-v0))):
                    raise ValueError("A true product violates its profile supports")
                checks+=1
            if used != all_profiles:
                raise ValueError("The profile census omits actual rank partitions")
    for parts in ((28,28),(8,8,8,16,16),(1,1,17,18,19),(1,2,5,8,17,23),(1,)*56,(7,)*8):
        mid = tuple(r for r in parts if r>=CUTOFF)
        v = _variance(tuple(r for r in parts if r<CUTOFF))
        v0,v1,h0,h1,b0,b1 = _extremes(mid,56,CUTOFF)
        if not h0<=_height(parts)<=min(h1-b0*(v1-v),h0+b1*(v-v0)):
            raise ValueError("Full-rank signed-uniform check failed")
    return dict(status="CUSP_PROFILE_HEIGHT_CHECKED",all_small_partition_controls=checks,
                full_rank_controls=6,source_bindings=_bindings())
