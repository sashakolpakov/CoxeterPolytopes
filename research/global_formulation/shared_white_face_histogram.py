"""One common face, corner and coarse-payment histogram for large white ranks.

Bin 28 contains all faces with maximum supporting component rank <=28.
Bins 29..55 record that rank exactly. These supports and their bins are
fixed over each whole face. Split face and corner occupations by bin and
face size, using the parent's two/one coarse-payment theorem on triangles
and quadrilaterals. All occupations, including payments, are per two-face.

At a finite vertex with a rank-r>28 component T, it is unique. Two marks
in T use its two-deletion histogram; one mark in T uses its single deletion
and has n-r unpaid partners; two outside leave T intact. The latter pay
precisely the sum of paid native pairs in the spectator components. One
rank-r reservation serves all bins, bounded on the actual top/second-rank
states by the complete integer rank knapsack. The combined reservations
come from the same parent small-component paid census.

At a cusp with giant affine T of rank r>28 a varying pair in T has
multiplicity V/(r+1). If another factor varies, each deleted node of T
occurs independently. Conditional on that node the number of corners per
V is (56-r)/(2(r+1)); the number paid per V is
sum_{spectator U} p_U/(rank(U)+1)/(r+1). Thus all bins use the same
V-weighted spectator reservation per giant type with its exact one-node
deletion proportions. Its lower and upper bounds are over all affine
rank partitions of 56-r. A second conservation inequality reserves the
remaining small-component payment for cusps with no giant. The exact
low bin is the complement of all the high bins for both endpoint types.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, prod

from . import coarse_face_capacity as coarse, conic, shared_mixed_edges as mixed
from . import supporting_counts, surviving_rank_population as top, triangle_ratio_pricing as ranking
from . import uniform_white_rank_payment as uniform, white_rank_payment as white
from .moments import Program


N = mixed.N
LOW = N // 2
BINS = tuple(range(LOW, N-1))
GROUPS = coarse.GROUPS
FACE = ("triangles", "quadrilaterals", "large_faces", "extra_sides")
BANK = "shared_white_face_histogram"
SOURCES = tuple(sorted(set((*uniform.SOURCES,
    "research/global_formulation/shared_white_face_histogram.py"))))


def _add(form, slot, value):
    if value:
        form[slot] = form.get(slot, F(0)) + value


def _minus(form):
    return conic.times(-1, form)


def _finite_bin(t, h):
    r = t[1]
    singles, two, paid, _ = white._native(t, False)
    d = N-r
    count = two[h]-two[h-1] + d*(singles[h]-singles[h-1])
    if h == r:
        count += comb(d, 2)
    return count, paid[h]-paid[h-1]


def _ideal_bin(t, h):
    r = t[1]
    _,two,paid,_ = white._native(t, True)
    rho = F(uniform._affine_single(t,h-1)-uniform._affine_single(t,h), r+1)
    return (F(two[h]-two[h-1], r+1) + rho*F(N-1-r, 2),
            F(paid[h]-paid[h-1], r+1), rho)


def _new(p, names, suffix):
    name = BANK+"_"+suffix
    names.append(name)
    p.ge(name+"_nonnegative", {name:F(1)})
    return name


def _reservation(p,names,suffix,lo,hi):
    if lo == hi:
        return lo
    name = _new(p,names,suffix)
    value = {name:F(1)}
    p.ge(name+"_lower",conic.plus(value,_minus(lo)))
    p.ge(name+"_upper",conic.plus(hi,_minus(value)))
    return value


def _finite_reservations(p,names,finite,unit):
    small = {v:unit*uniform._cost(t,False) for t,v in finite.items()
             if t[1] <= LOW and uniform._cost(t,False)}
    ranges = {r:({}, {}) for r in range(LOW,N+1)}
    for kind,r,s in top._states(finite):
        st = ranking._state_name(kind,r,s)
        lo,hi = uniform._any_second(r,s)
        if r <= LOW:
            lo += uniform._cost((kind,r),False)
            hi += uniform._cost((kind,r),False)
        lower, upper = ranges[max(LOW,r)]
        _add(lower, st, unit*lo)
        _add(upper, st, unit*hi)
    by_rank = {r:_reservation(p,names,f"finite_spectators_{r}",*ranges[r]) for r in range(LOW+1,N+1)}
    remainder = conic.plus(small,*(_minus(row) for row in by_rank.values()))
    lo,hi = ranges[LOW]
    p.ge(BANK+"_finite_small_native_lower",conic.plus(remainder,_minus(lo)))
    p.ge(BANK+"_finite_small_native_upper",conic.plus(hi,_minus(remainder)))
    return by_rank


def _ideal_reservations(p,names,ideal,unit):
    small_mass, small_paid, by_type = {}, {}, {}
    for t,slot in ideal.items():
        kind,r = t
        # sum V*r/56 over all factor occurrences gives sum V over cusps.
        small_mass[slot] = unit*(F(r,N-1)-int(r>LOW))
        if r <= LOW:
            _add(small_paid,slot,unit*uniform._cost(t,True))
            continue
        lo,hi = uniform._packing(N-1-r,N-1-r,True)
        by_type[t] = _reservation(p,names,f"ideal_spectators_{kind}{r}",
            {slot:unit*lo} if lo else {},{slot:unit*hi} if hi else {})
    remainder = conic.plus(small_paid,*(_minus(row) for row in by_type.values()))
    lo,hi = uniform._packing(N-1,LOW,True)
    p.ge(BANK+"_ideal_no_giant_mass", small_mass)
    p.ge(BANK+"_ideal_small_native_lower",conic.plus(remainder,conic.times(-lo,small_mass)))
    p.ge(BANK+"_ideal_small_native_upper",conic.plus(conic.times(hi,small_mass),_minus(remainder)))
    return by_type


def _native_histogram(p,names,finite,ideal,sf,si):
    uf,ui = sf/N**3,si/N
    finite_q = _finite_reservations(p,names,finite,uf)
    ideal_q = _ideal_reservations(p,names,ideal,ui)
    # In each bin record finite corners, finite payments, ideal corners,
    # and ideal payments. At an ideal vertex each occurrence is V-weighted.
    totals = [
        {slot:uf*F(comb(N,2)*t[1],N) for t,slot in finite.items()},
        {slot:uf*uniform._cost(t,False) for t,slot in finite.items()},
        {slot:ui*F(t[1],2) for t,slot in ideal.items()},
        {slot:ui*uniform._cost(t,True) for t,slot in ideal.items()}]
    bins = {}
    for h in BINS[1:]:
        fc,fp,ic,ip = {},dict(finite_q[h]),{},{}
        for t,slot in finite.items():
            if t[1] >= h:
                count,paid = _finite_bin(t,h)
                _add(fc,slot,uf*count)
                _add(fp,slot,uf*paid)
        for t,slot in ideal.items():
            if t[1] >= h:
                count,paid,rho = _ideal_bin(t,h)
                _add(ic,slot,ui*count)
                _add(ip,slot,ui*paid)
                for q,value in ideal_q[t].items():
                    _add(ip,q,rho*value)
        bins[h] = fc,fp,ic,ip
    bins[LOW] = tuple(conic.plus(total,*(_minus(bins[h][j]) for h in BINS[1:]))
                      for j,total in enumerate(totals))
    return bins


def extend(parent, point=None):
    meta = parent["metadata"]
    if top.BANK not in meta or BANK in meta:
        raise ValueError("Requires complete top-state marginals and a fresh histogram")
    finite,ideal,sf,si = mixed._populations(parent)
    p,names = Program(),[]
    hist = _native_histogram(p,names,finite,ideal,sf,si)
    marginals = {}
    for h in BINS:
        def role(native):
            key = _new(p,names,f"{h}_{native}")
            marginals.setdefault(native,{})[key] = F(1)
            return {key:F(1)}
        T,Q,R,X = [role(k) for k in FACE]
        counts = [conic.times(3,T),conic.times(4,Q),conic.plus(conic.times(5,R),X)]
        local = [[],[],[],[]]
        for g,corners in zip(GROUPS,counts,strict=True):
            I = role(g+"_ideal_corner")
            fc = conic.plus(corners,_minus(I))
            pf = role("coarse_paid_"+g+"_finite")
            pi = role("coarse_paid_"+g+"_ideal")
            for dest,expr in zip(local,(fc,pf,I,pi),strict=True):
                dest.append(expr)
            p.ge(f"{BANK}_{h}_{g}_finite_slots",conic.plus(fc,_minus(pf)))
            p.ge(f"{BANK}_{h}_{g}_ideal_slots",conic.plus(I,_minus(pi)))
            if g in ("triangle","quad"):
                need = conic.times(-2,T) if g=="triangle" else _minus(Q)
                p.ge(f"{BANK}_{h}_{g}_payment",conic.plus(pf,pi,need))
        for label,actual,target in zip(("finite_corners","finite_paid","ideal_corners","ideal_paid"),
                                        local,hist[h],strict=True):
            p.eq(f"{BANK}_{h}_{label}",conic.plus(*actual,_minus(target)))
    for original,row in marginals.items():
        p.eq(BANK+"_total_"+original,conic.plus(row,{original:F(-1)}))
    details = dict(ambient_dimension=N, pooled_low_through=LOW, largest_white_bins=BINS,
                   source_population_pricing=False, added_variables=len(names),
                   added_scalar_rows=len(p.blocks),added_equalities=len(p.equations),
                   native_histogram_columns=["finite_corners","finite_paid","ideal_corners","ideal_paid"],
                   finite_giant_reservations_by_rank=True,affine_giant_reservations_by_type=True,
                   bounded_joint_small_component_reserves=True)
    extra = dict(meta,**{BANK:details},moment_coordinates={**meta["moment_coordinates"],
        BANK:[[[v],v] for v in names]},measure_mass_scales={**meta["measure_mass_scales"],BANK:F(1)},
        equality_labels=[*meta["equality_labels"],*p.labels],
        equality_positive_divisors=[*meta["equality_positive_divisors"],*p.equality_scales])
    return conic.model([*parent["variables"],*names],[*parent["blocks"],*p.blocks],
                       [*parent["equations"],*p.equations],extra),details


def _direct(forest, affine):
    # Count literal corners by the complete white diagram. Cusp fixtures
    # have two factors, so all independent spectator-node choices are small.
    graphs = [supporting_counts.labelled_graph(*t,affine) for t in forest]
    orders = [len(g) for g in graphs]
    one = [[white._maxpart(g,(i,)) for i in range(len(g))] for g in graphs]
    counts,paid = Counter(),Counter()
    for i,g in enumerate(graphs):
        for a in range(len(g)):
            distance = coarse._distances(g,a)
            for b in range(a+1,len(g)):
                inside = white._maxpart(g,(a,b))
                flag = len(g)<=17 or distance[b]<=9
                spectators = one[1-i] if affine else [max([0,*orders[:i],*orders[i+1:]])]
                for outside in spectators:
                    h = max(LOW,inside,outside)
                    counts[h] += 1
                    paid[h] += int(flag)
    if not affine:
        for i,j in combinations(range(len(forest)),2):
            rest = max([0,*[r for k,r in enumerate(orders) if k not in (i,j)]])
            for a in one[i]:
                for b in one[j]:
                    counts[max(LOW,rest,a,b)] += 1
    return counts,paid


def _three_bin_fixture():
    # For either threshold the isolated outer bin uses 3/4 of a quad;
    # the other side uses both triangles and the leftover quarter quad.
    # Both outer bins attain paid/corners=1/4. At any bin,
    # P-C/4 >= (2-3/4)T if R=0. Thus each must contain only quads,
    # requiring 3/2 quads overall, while the parent has one.
    for t,q,pt,pq,c,pay in ((0,F(3,4),0,F(3,4),3,F(3,4)),
                             (2,F(1,4),F(9,2),F(1,4),7,F(19,4))):
        if not (2*t<=pt<=3*t and q<=pq<=4*q and 3*t+4*q==c and pt+pq==pay):
            raise ValueError("An isolated-threshold witness fails its exact face capacities")
    if 2*F(3,4)<=1:
        raise ValueError("The outer bins no longer exceed the shared quadrilateral mass")


def local_checks():
    finite = ([("D",57)], [("D",40),("A",17)], [("A",29),("D",17),("B",11)])
    affine = ([("A",40),("D",16)],[("B",30),("A",26)],[("D",29),("C",27)])
    for is_ideal,forests in ((False,finite),(True,affine)):
        for forest in forests:
            t = forest[0]
            count,paid = _direct(forest,is_ideal)
            spectator = sum(uniform._cost(u,is_ideal) for u in forest[1:])
            V = prod(r+1 for _,r in forest) if is_ideal else 1
            for h in BINS[1:]:
                if is_ideal:
                    nc,np,rho = _ideal_bin(t,h)
                    expected = V*nc,V*(np+rho*spectator)
                else:
                    nc,np = _finite_bin(t,h)
                    expected = nc,np+(spectator if h==t[1] else 0)
                if expected != (count[h],paid[h]):
                    raise ValueError("Shared high-rank census disagrees with literal white deletions")
            all_corners = V*F(N-1,2) if is_ideal else comb(N,2)
            all_paid = V*sum(uniform._cost(u,is_ideal) for u in forest)
            if sum(count.values())!=all_corners or sum(paid.values())!=all_paid:
                raise ValueError("Pooled low bin fails its native corner or payment marginal")
    _three_bin_fixture()
    return dict(native_finite_forests=len(finite),native_affine_products=len(affine),exact_high_bins=BINS[1:],
                exact_low_complement=True, common_three_bin_obstruction=True)
