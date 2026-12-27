"""Share each marked finite vertex's squared-cosine supply across face sizes.

For two marks i,j in a spherical component with positive definite root Gram
G, the two rays in their corner are along dual fundamental vectors. Thus
x=cos²(theta)=(G^-1_ij)^2/(G^-1_ii G^-1_jj), invariant under positive
rescaling of the roots. Marks in different components have x=0 (right);
an ideal corner has x=1. This is the finite-corner construction in the LP
manuscript and the parent's inverse-Gram angle tables.

Each within-component mark contributes the three nonnegative shares W,
K-W, 1-K, with W the manuscript's finite same-component weight and K
the parent's coarse distance payment. Their sums for each face size are
already observed. Introduce the corresponding shares of its finite x sum,
each actual mark giving weight*x to the group of its polygon. For any union
of face sizes the selected marks have lower sum >= t times their mass minus
sum w*(t-x)_+ over every available mark, and upper sum <= t times their
mass plus sum w*(x-t)_+ over those marks. The capacities integrate over the
master's complete spherical component census. The all-size union has the
exact total sum on crystallographic components. Interval bounds on H and I
are used with the adverse endpoint. Fractional W splits both mass and angle
in the same proportion. All ranks, forests and dihedral labels are covered.

Number A_m and B_m along the path, and D_m along the m-2 trunk then the
two leaves. For A, the dual vectors are e1+...+ei-i/(m+1) sum e_j. For B,
they are initial coordinate sums up to irrelevant positive scaling. For D,
the trunk also uses coordinate sums; the two last vectors are
(e1+...+e_(m-1) +/- e_m)/2. These give the squared ratios used below. For E
and F we invert the parent's rationally scaled root Gram exactly. For H and
the entire I2 family the enclosing interval [0,1] is always valid.
Dividing original counts by f2 and applying the finite population's count/n
convention gives the scale in the parent's capacity rows. This fixed-rank
implementation instantiates the uniform geometric argument at n=57.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb

from . import coarse_face_capacity as coarse, conic, data, shared_mixed_edges as mixed
from .moments import Program


N = 57
BANK = "finite_angle_spectrum"
CLASSES = ("ordinary", "coarse_only", "uncovered")
THRESHOLDS = (F(1,32), F(1,16), F(1,8), F(1,4), F(1,2), F(3,4), F(7,8))
SOURCES = tuple(sorted(set((*coarse.SOURCES,"research/global_formulation/shared_mixed_edges.py",
    "research/global_formulation/finite_rank_packing.py","arxiv/linear_programming_dimension_bounds/main.tex"))))


def _inverse(matrix):
    n = len(matrix)
    aug = [list(row)+[F(int(i==j)) for j in range(n)] for i,row in enumerate(matrix)]
    for i in range(n):
        pivot = aug[i][i]
        if pivot<=0:
            raise ValueError("Expected a positive definite root Gram")
        aug[i] = [c/pivot for c in aug[i]]
        for j in range(n):
            if j!=i and aug[j][i]:
                factor = aug[j][i]
                aug[j] = [b-factor*a for b,a in zip(aug[j],aug[i],strict=True)]
    return [row[n:] for row in aug]


def _ratio(inv,i,j):
    return inv[i][j]**2/(inv[i][i]*inv[j][j])


def _interval(kind,r,i,j,inv):
    a,b = i+1,j+1
    if kind=="A":
        x = F(a*(r+1-b),b*(r+1-a))
    elif kind=="B":
        x = F(a,b)
    elif kind=="D":
        if b<=r-2:
            x = F(a,b)
        elif a<=r-2:
            x = F(a,r)
        else:
            x = F((r-2)**2,r*r)
    elif kind in ("E","F"):
        x = _ratio(inv,i,j)
    elif kind in ("H","I"):
        return F(0),F(1)
    else:
        raise ValueError("Unrecognized spherical type")
    return x,x


@cache
def _tables():
    literal = data.literal_module()
    tables = {}
    for kind,r in mixed._types(False):
        graph = data.graph(kind,r)
        inv = _inverse(data.rational_root_Gram(kind,r)) if kind in ("E","F") else None
        # Each class stores a histogram of exact values or enclosing intervals.
        bins = [{} for _ in CLASSES]
        for i in range(r-1):
            dist = coarse._distances(graph,i)
            for j in range(i+1,r):
                W = literal.finite_same_weight((kind,r),i,j)
                K = int(r<=17 or dist[j]<=9)
                if not 0<=W<=K:
                    raise ValueError("The finite weight shares must form a partition")
                interval = _interval(kind,r,i,j,inv)
                for bin_,weight in zip(bins,(W,K-W,1-K),strict=True):
                    if weight:
                        bin_[interval] = bin_.get(interval,0)+weight
        table = {}
        for cls,bin_ in zip(CLASSES,bins,strict=True):
            table[cls,"lo"] = sum((w*lo for (lo,hi),w in bin_.items()),F(0))
            table[cls,"hi"] = sum((w*hi for (lo,hi),w in bin_.items()),F(0))
            for t in THRESHOLDS:
                table[cls,t,"lo"] = sum((w*(t-lo) for (lo,hi),w in bin_.items() if lo<t),F(0))
                table[cls,t,"hi"] = sum((w*(hi-t) for (lo,hi),w in bin_.items() if hi>t),F(0))
        tables[kind,r] = table
    return tables


def _group_scales(group):
    corners = {"triangle":conic.form(triangles=3), "quad":conic.form(quadrilaterals=4),
               "residual":conic.form(large_faces=5,extra_sides=1)}[group]
    finite_acute = conic.plus(corners,{group+"_ideal_corner":F(-1),group+"_right_corner":F(-1)})
    W = {f"{group}_atom{j}":phi[1] for j,phi in enumerate(data.atoms()) if phi[1]}
    K = {f"coarse_paid_{group}_finite":F(1)}
    return (W,conic.plus(K,conic.times(-1,W)),conic.plus(finite_acute,conic.times(-1,K)))


def extend(parent):
    meta = parent["metadata"]
    if BANK in meta["moment_coordinates"] or coarse.REGISTRY not in meta["moment_coordinates"]:
        raise ValueError("Requires parent coarse payments and a new spectrum bank")
    finite,_,scale,_ = mixed._populations(parent)
    tables = _tables()
    if set(finite)!=set(tables):
        raise ValueError("The spectrum lacks a complete spherical census")
    def capacity(key):
        return {finite[c]:scale*row[key]/N**3 for c,row in tables.items() if row[key]}
    p, names = Program(), []
    atoms, angles = {}, {}
    for group in coarse.GROUPS:
        for cls,mass in zip(CLASSES,_group_scales(group),strict=True):
            name = f"{group}_finite_angle_{cls}"
            names.append(name)
            angles[group,cls] = {name:F(1)}
            atoms[group,cls] = mass
            p.ge(name+"_nonnegative",angles[group,cls])
            p.ge(name+"_at_most_mass",conic.plus(mass,{name:F(-1)}))
        p.eq(group+"_finite_angle_split",conic.plus({group+"_angle_square":F(1),
             group+"_ideal_corner":F(-1)},*({f"{group}_finite_angle_{c}":F(-1)} for c in CLASSES)))
    for cls in CLASSES:
        for length in (1,2,3):
            for subset in combinations(coarse.GROUPS,length):
                prefix = "finite_spectrum_"+"_".join(subset)+"_"+cls
                x = conic.plus(*(angles[g,cls] for g in subset))
                m = conic.plus(*(atoms[g,cls] for g in subset))
                if length == len(coarse.GROUPS):
                    p.ge(prefix+"_total_lower",conic.plus(x,conic.times(-1,capacity((cls,"lo")))))
                    p.ge(prefix+"_total_upper",conic.plus(capacity((cls,"hi")),conic.times(-1,x)))
                    continue
                for i,t in enumerate(THRESHOLDS):
                    diff = conic.plus(x,conic.times(-t,m))
                    p.ge(f"{prefix}_lower_{i}",conic.plus(diff,capacity((cls,t,"lo"))))
                    p.ge(f"{prefix}_upper_{i}",conic.plus(conic.times(-1,diff),capacity((cls,t,"hi"))))
    details = dict(dimension=N, thresholds=THRESHOLDS, all_nonempty_unions=7,
                   classes=CLASSES, full_spherical_types=len(finite), source_lift=__doc__,
                   new_coordinates=len(names), equalities=len(p.equations), inequalities=len(p.blocks))
    updated = dict(meta,moment_coordinates={**meta["moment_coordinates"],BANK:[[[name],name] for name in names]},
        measure_mass_scales={**meta["measure_mass_scales"],BANK:1},
        equality_labels=[*meta["equality_labels"],*p.labels],
        equality_positive_divisors=[*meta["equality_positive_divisors"],*p.equality_scales],
        finite_angle_spectrum=details)
    return conic.model([*parent["variables"],*names],[*parent["blocks"],*p.blocks],
                       [*parent["equations"],*p.equations],updated),details


def local_checks():
    tables = _tables()
    for (kind,r),row in tables.items():
        lo = sum(row[c,"lo"] for c in CLASSES)
        hi = sum(row[c,"hi"] for c in CLASSES)
        old_lo,old_hi = data.component_angle_bounds(kind,r)
        if kind in ("H","I"):
            if not 0<=lo<=old_lo<=old_hi<=hi<=comb(r,2):
                raise ValueError("A noncrystallographic interval lost a possible angle")
        elif not lo==hi==old_lo==old_hi:
            raise ValueError("Angle partition lost the complete intrinsic cosine sum")
    checked = 0
    for kind,r in (("A",8),("B",8),("D",8),("F",4),("E",8)):
        inv = _inverse(data.rational_root_Gram(kind,r))
        for i,j in combinations(range(r),2):
            x = _ratio(inv,i,j)
            if _interval(kind,r,i,j,inv)!=(x,x):
                raise ValueError("An individual marked-pair formula disagrees with inverse Gram")
            checked+=1
    return dict(complete_type_sums_checked=len(tables), individual_exact_Gram_pairs_checked=checked,
                noncrystallographic_spectra="full rational outer interval", face_unions=7)
