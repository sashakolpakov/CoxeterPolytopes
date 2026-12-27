"""Link the common height histogram to each complete parent population.

Let X=2j-R at a vertex of a simple vertex link. The parent histogram selects
either j or R-j, preserving every even function of X. A cusp's h-distribution
is a convolution of centered uniforms X_s on {-s,-s+2,...,s}. A factor has
variance v(s)=s(s+2)/3 and fourth cumulant c(s)=-2s(s+2)(s(s+2)+2)/15,
as follows by summing the first four powers of the integers 0,...,s.
Independence gives E[X^2]=V and E[X^4]=3V^2+sum c(s), where V=sum v(s).
The rank populations determine the integrals of V and of the cumulant sum.

In each existing middle-rank profile or dominant-rank group we know the
mass, the integrated V, and its pointwise bounds l,u. The secant gives
V^2<=(l+u)V-lu. At any anchor a one has V^2>=2aV-a^2. Sum these rows after
assigning each of the two extreme or middle anchors in each group. The
resulting rows use one shared fourth moment without any auxiliary variables.

To bound a centered outer tail in a middle profile, its full list of ranks
at least the source cutoff stays fixed. The remaining ranks give, at each
threshold, a probability between those obtained from all fair signs and
from packing ranks up to cutoff-1. The elementary factor-transfer proof
in cusp_height_profiles shows that (a,b)->(a+1,b-1) moves probability from
the center to the tails. Adding a symmetric unimodal lattice law preserves
this order, as proved in height_face_vector. In a dominant-rank group retain
both its unique rank r and a distinguished companion s. Bound the remaining
R-r-s ranks by signs and by one uniform, and average with weight s/(R-r)
over actual companions. At r=R the law is known exactly. All probabilities
refer to one side J<=a with a<R/2 in the symmetrized histogram.

There is a further incidence condition on the histogram alone. Truncate
every vertex of the bounded Klein closure by small disjoint slices. The
result T is simple as the vertex links are simple and each original edge
is simple transversely. For a generic height write a_j for link vertices of
index j below the original vertex level and H_j for all such link vertices.
The corresponding truncated vertex has indegree j+1 below, j above. Hence
h_j(T)=H_j-a_j+a_(j-1). Reversing the height carries below at j to above
at R-j; averaging the two equal h-vectors expresses h_j(T) as
(p_(R-j)+p_(j-1))/2 in terms of the selected-index histogram p. Dividing all
quantities by f2 preserves h_j(T)>=h_(j-1)(T) through the middle; see
Khovanskii (1986), §1.2, Assertions 1–2, for the simple-polytope h-vector.
The normalizations of rank and histogram coordinates follow height_face_vector.
The parent source implements this rank-uniform argument for n=57.
"""
from fractions import Fraction as F
from functools import cache

from . import conic, cusp_height_profiles as profiles, cusp_height_support as support
from . import height_face_vector as histogram
from .moments import Program


N, R = histogram.N, histogram.R
THRESHOLDS = (0, 7, 13, 19, 24, 27)
BANK = "height_even_moments"
SOURCES = tuple(sorted(set((*histogram.SOURCES,*profiles.SOURCES,
                            "research/global_formulation/height_face_vector.py"))))


def _var(s):
    return F(s*(s+2),3)


def _cumulant(s):
    w = s*(s+2)
    return -F(2*w*(w+2),15)


@cache
def _tails(parts):
    law = profiles._law(parts)
    if sum(parts) != R:
        raise ValueError("Outer tail requires a complete rank partition")
    size = sum(law)
    return tuple(F(sum(law[:a+1]),size) for a in THRESHOLDS)


def _add(row, multiplier, form):
    for slot,value in form.items():
        row[slot] = row.get(slot, 0)+multiplier*value


def _affine_form(parent):
    factors,_,_,scale = support._factor_slots(parent)
    by_rank = {r:{} for r in range(1,R+1)}
    for item in factors:
        by_rank[item["rank"]][item["variable"]] = F(1)
    return by_rank,scale/N


def extend(parent):
    meta = parent["metadata"]
    if (BANK in meta or histogram.BANK not in meta["moment_coordinates"]
            or profiles.BANK not in meta or meta[profiles.BANK]["cutoff"] != profiles.CUTOFF):
        raise ValueError("Requires a shared histogram and the complete registered rank profiles")
    by_rank,unit = _affine_form(parent)
    names = [f"selected_height_index_{j}" for j in range(N)]
    finite_slots = {tuple(m):slot for m,slot in meta["moment_coordinates"][histogram.FINITE]}
    finite = {finite_slots[()]: F(meta["measure_mass_scales"][histogram.FINITE])/N**4}
    finite_abs2 = sum((2*j-R)**2 for j in range(N))
    finite_abs4 = sum((2*j-R)**4 for j in range(N))
    v2 = conic.plus({name:F((2*j-R)**2) for j,name in enumerate(names) if 2*j!=R},
                    conic.times(-finite_abs2,finite))
    v4 = conic.plus({name:F((2*j-R)**4) for j,name in enumerate(names) if 2*j!=R},
                    conic.times(-finite_abs4,finite))
    for s,row in by_rank.items():
        _add(v2,-unit*_var(s),row)
        _add(v4,-unit*_cumulant(s),row)

    program = Program()
    program.eq("height_exact_second_moment",v2)
    fourth_lower = [dict(v4) for _ in range(3)]
    fourth_upper = {k:-v for k,v in v4.items()}
    tails_lower, tails_upper = [], []
    for a in THRESHOLDS:
        left = {name:F(1,2) for j,name in enumerate(names) if min(j,R-j)<=a}
        observed = conic.plus(left,conic.times(-a-1,finite))
        tails_lower.append(observed)
        tails_upper.append(conic.times(-1,observed))

    def variance_group(mass, variance, lo, hi):
        _add(fourth_upper,3*unit*(lo+hi),variance)
        _add(fourth_upper,-3*unit*lo*hi,mass)
        for form,a in zip(fourth_lower,(lo,(lo+hi)/2,hi),strict=True):
            _add(form,-6*unit*a,variance)
            _add(form,3*unit*a*a,mass)

    def tail_group(mass, low_parts, high_parts, weight=1):
        low, high = _tails(tuple(sorted(low_parts))), _tails(tuple(sorted(high_parts)))
        for i,(lo,hi) in enumerate(zip(low,high,strict=True)):
            _add(tails_lower[i],-unit*weight*lo,mass)
            _add(tails_upper[i],unit*weight*hi,mass)

    registered = set(parent["variables"])
    cutoff = profiles.CUTOFF
    for parts in profiles._profiles(R,R//2,cutoff):
        residual = R-sum(parts)
        signs = (1,)*residual
        quotient,remainder = divmod(residual,cutoff-1)
        packed = (cutoff-1,)*quotient + ((remainder,) if remainder else ())
        name = "cusp_profile_"+("_".join(map(str,parts)) or "empty")
        mass = {name:F(1)}
        fixed = profiles._variance(parts)
        lo, hi = fixed+_var(1)*residual, fixed+profiles._variance(packed)
        vol = name+"_variance"
        if lo==hi:
            variance = conic.times(lo,mass)
        else:
            if vol not in registered:
                raise ValueError("Missing registered variance on a variable rank profile")
            variance = conic.plus(conic.times(fixed,mass),{vol:F(1)})
        variance_group(mass,variance,lo,hi)
        tail_group(mass,parts+signs,parts+packed)
    for r in range(R//2+1,R+1):
        mass, leftover = by_rank[r], R-r
        variance = conic.times(_var(r),mass)
        if not leftover:
            tail_group(mass,(r,),(r,))
        for s in range(1,leftover+1):
            companion = {f"cusp_companion_{r}_{s}":F(1)}
            _add(variance,_var(s),companion)
            rest = leftover-s
            tail_group(companion,(r,s)+(1,)*rest,(r,s)+((rest,) if rest else ()), F(s,leftover))
        variance_group(mass,variance,_var(r)+leftover,_var(r)+_var(leftover))

    program.ge("height_fourth_secant",fourth_upper)
    for i,row in enumerate(fourth_lower):
        program.ge(f"height_fourth_tangent_{i}",row)
    for i,a in enumerate(THRESHOLDS):
        program.ge(f"height_profile_lower_tail_{a}",tails_lower[i])
        program.ge(f"height_profile_upper_tail_{a}",tails_upper[i])
    def truncated_h(j):
        return {names[i]:F(1,2) for i in (R-j,j-1) if 0<=i<=R}
    for j in range(1,(N//2)+1):
        program.ge(f"height_truncated_h_unimodal_{j}",
                   conic.plus(truncated_h(j),conic.times(-1,truncated_h(j-1))))
    details = dict(dimension=N, thresholds=THRESHOLDS, middle_rank_resolution=cutoff,
        common_ideal_unit=unit, new_coordinates=0, added_equalities=len(program.equations),
        added_scalar_rows=len(program.blocks), actual_polytope_lift=__doc__)
    updated = dict(meta,equality_labels=[*meta["equality_labels"],*program.labels],
        equality_positive_divisors=[*meta["equality_positive_divisors"],*program.equality_scales],
        **{BANK:details})
    return conic.model(parent["variables"],[*parent["blocks"],*program.blocks],
                       [*parent["equations"],*program.equations],updated),details


def local_checks():
    controls = ((56,), (28,28), (29,1,3,23), (2,3,6,18,27), (1,)*56, (7,)*8)
    for parts in controls:
        law = profiles._law(parts)
        for k in (2,4):
            measured = F(sum(w*(2*j-R)**k for j,w in enumerate(law)),sum(law))
            v = sum(map(_var,parts))
            predicted = v if k==2 else 3*v*v+sum(map(_cumulant,parts))
            if measured!=predicted:
                raise ValueError("Rank cumulants disagree with an explicit product h-distribution")
        observed = _tails(parts)
        big = max(parts)
        if 2*big>R:
            remaining = list(parts)
            remaining.remove(big)
            for s in remaining:
                rest = R-big-s
                lo = _tails((big,s)+(1,)*rest)
                hi = _tails((big,s)+((rest,) if rest else ()))
                if any(not l<=x<=h for l,x,h in zip(lo,observed,hi,strict=True)):
                    raise ValueError("Dominant-companion envelopes exclude a product link")
        else:
            middle = tuple(s for s in parts if s>=profiles.CUTOFF)
            leftover = R-sum(middle)
            q,r = divmod(leftover,profiles.CUTOFF-1)
            lo = _tails(middle+(1,)*leftover)
            hi = _tails(middle+(profiles.CUTOFF-1,)*q+((r,) if r else ()))
            if any(not l<=x<=h for l,x,h in zip(lo,observed,hi,strict=True)):
                raise ValueError("Middle-rank envelopes exclude a product link")
    return dict(complete_product_controls=len(controls), threshold_count=len(THRESHOLDS),
                second_and_fourth_raw_moments_checked=True)
