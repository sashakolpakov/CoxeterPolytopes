"""One marked-pair capacity for compact, mixed and wholly ideal triangles.

At an ideal vertex the link is a product of simplices. An edge of that link
(the two-face corner) varies in a single affine factor T. Its two sidewall
marks are in T; all the other nodes of T support the face. The selected
supporting walls and the two marks have diagram T together with one-node
deletions of all the other affine factors. Those other diagrams are spherical.
Consequently every singular principal subdiagram of this corner contains all
of T. A fixed pair in T occurs exactly V/(r+1) times at a product cusp whose
link has V vertices, with r the rank of T.

For every triangular two-face the full star has a negative direction and its
three marked deletions are PSD, including at nonsimple ideal vertices. Take
a minimal indefinite connected principal core L. It contains all marks.
As in finite_core_embeddings, Chein's simplex bound gives |L|<=10.
For any triangle for which EVERY varying ideal factor has rank >=9, the three
marked deletions within L are actually spherical: each has at most nine
nodes, but a nonspherical deletion would contain an entire varying affine
factor of order >=10. Every bond in L is finite (each pair survives some
marked deletion). The complete marked core grammar of finite_core_embeddings
therefore applies without any restriction on the number of ideal corners.
Its derivation requires spherical deletions of L, not spherical whole
ambient corner diagrams.

When the surviving marks in a deletion of L belong to a connected piece,
its full labelled marked tree embeds either in a native spherical component
at a finite vertex or in the varying affine factor at an ideal vertex.
For an affine cycle, enumerate injective labelled tree maps to the cycle;
a connected tree of order <=9 cannot wrap the entire eligible cycle of
order >=10. The inherited common-contact test discards ideal pairs which
cannot occur in a triangle. Give each descriptor a nonnegative price at
each endpoint type, and each native pair the largest price it can host.
Every triangle with a small varying ideal factor is paid in full by one
eligible pair in such a factor, with one common exceptional price.

Costs of all face statuses share these same native budgets. For a right
triangle the unique right corner is finite, with marks in distinct native
components (the inverse of a connected spherical Gram has strictly positive
entries). Its marks must therefore be disconnected in the corresponding
deletion of L. Keep only these colorings when bounding the payment of a
right triangle. Summing costs over actual triangles counts every finite pair
and every product-link edge at most once. A numerical LP proposes prices
only. Original-unit rows, coverage for every coloring and classification
branch and the observed slack are checked over the rationals.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations
import warnings

from . import conic, finite_core_embeddings as compact, polygon_vertex_status as status
from . import shared_mixed_edges as mixed, supporting_counts as sc, triangle_schur_capacity as schur
from .cusp_height_pricing import _checked_point
from .moments import Program


BANK = "all_triangle_core_embeddings"
SOURCES = tuple(sorted(set((*compact.SOURCES,*status.SOURCES,*schur.SOURCES,
    "research/global_formulation/all_triangle_core_embeddings.py",
    "research/global_formulation/triangle_schur_capacity.py"))))
CLASSES = tuple((j,right) for j in range(4) for right in range(2) if j<3 or not right)


@cache
def _colored():
    descriptors,patterns,_ = compact._cores()
    k = len(descriptors)
    rows = defaultdict(set)
    for pattern in patterns:
        padded = (*pattern,*([None]*(3-len(pattern))))
        for j in range(4):
            for ideals in combinations(range(3),j):
                finite_gap = any(d is None and i not in ideals for i,d in enumerate(padded))
                terms = tuple(sorted(d+k*(i in ideals) for i,d in enumerate(padded) if d is not None))
                rows[j,0].add(terms)
                if finite_gap:
                    rows[j,1].add(terms)
    if set(rows)!=set(CLASSES):
        raise ValueError("A triangle status has no colored core")
    return {cls:tuple(sorted(rows[cls])) for cls in CLASSES}


@cache
def _affine_pairs(kind,rank):
    masks = schur.contacts(kind,rank)
    eligible = {(a,b) for a,b in combinations(range(rank+1),2) if masks[a]&masks[b]}
    if rank<=8:
        return Counter(),len(eligible)
    descriptors,_,_ = compact._cores()
    groups = defaultdict(list)
    for j,descriptor in enumerate(descriptors):
        *native,a,b = descriptor
        groups[tuple(native)].append((a,b,j))
    host = sc.labelled_graph(kind,rank,affine=True)
    pairs = defaultdict(int)
    for shape,needs in groups.items():
        for mapping in compact._embeddings(compact._native(shape),host):
            for a,b,j in needs:
                target = tuple(sorted((mapping[a],mapping[b])))
                if target in eligible:
                    pairs[target] |= 1 << j
    return Counter(pairs.values()),0


def _demands():
    demands = {}
    for j,m in status.TRIS:
        name = status._class_name("triangle",j,m)
        right = status._role_name("triangle",j,m,"right")
        demands[j,0] = {name:F(1)}
        if j<3:
            demands[j,0][right] = F(-1)
            demands[j,1] = {right:F(1)}
    return demands


def _coverage(prices,small):
    descriptors,_,_ = compact._cores()
    if len(prices)!=2*len(descriptors) or min(small,*prices)<0:
        raise ValueError("Missing or negative finite/ideal marked-core price")
    coverage = {}
    for cls,patterns in _colored().items():
        val = min(sum((prices[i] for i in p),F(0)) for p in patterns)
        coverage[cls] = min(val,small) if cls[0] else val
    return coverage


def _histograms(parent,point):
    finite,ideal,sf,si = mixed._populations(parent)
    supplies = Counter()
    small = F(0)
    for key,slot in finite.items():
        mass = point[slot]*sf/mixed.N**3
        if mass<0:
            raise ValueError("Negative finite incidence supply")
        if mass:
            for mask,number in compact._inventory(*key).items():
                supplies[0,mask] += number*mass
    for key,slot in ideal.items():
        mass = point[slot]*si/(mixed.N*(key[1]+1))
        if mass<0:
            raise ValueError("Negative ideal incidence supply")
        if mass:
            counts,exception = _affine_pairs(*key)
            small += exception*mass
            for mask,number in counts.items():
                supplies[1,mask] += number*mass
    demands = {cls:conic.value(row,point) for cls,row in _demands().items()}
    if min(demands.values())<0:
        raise ValueError("A polygon status count is negative")
    return supplies,small,demands


def _propose(parent,point):
    import numpy as np
    from scipy.optimize import linprog, OptimizeWarning
    from scipy.sparse import coo_matrix
    supplies,small,demands = _histograms(parent,point)
    k = len(compact._cores()[0])
    exception = 2*k
    reward = {cls:exception+1+i for i,cls in enumerate(CLASSES)}
    bins = {b:exception+1+len(reward)+i for i,b in enumerate(sorted(supplies))}
    dimension = 2*k+1+len(reward)+len(bins)
    ii,jj,vv,rhs = [],[],[],[]
    def row(terms):
        i = len(rhs)
        for j,value in terms:
            ii.append(i)
            jj.append(j)
            vv.append(value)
        rhs.append(0)
    for cls,patterns in _colored().items():
        for pattern in patterns:
            row([(reward[cls],1),*((j,-1) for j in pattern)])
        if cls[0]:
            row(((reward[cls],1),(exception,-1)))
    for (ideality,mask),index in bins.items():
        for j in compact._members(mask):
            row(((k*ideality+j,1),(index,-1)))
    matrix = coo_matrix((vv,(ii,jj)),shape=(len(rhs),dimension)).tocsr()
    mass = max([F(1),small,*supplies.values(),*demands.values()])
    objective = np.zeros(dimension)
    objective[exception] = float(small/mass)
    for cls,index in reward.items():
        objective[index] = -float(demands[cls]/mass)
    for b,index in bins.items():
        objective[index] = float(supplies[b]/mass)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",OptimizeWarning)
        solved = linprog(objective,A_ub=matrix,b_ub=rhs,bounds=(0,1),method="highs-ds",
                         options={"threads":1,"time_limit":30})
    if solved.x is None:
        return [F(1,2)]*(2*k),F(1)
    values = [max(F(0),F(float(v)).limit_denominator(10000)) for v in solved.x[:exception+1]]
    return values[:exception],values[exception]


def _record(parent,point,prices,small):
    descriptors,_,_ = compact._cores()
    rewards = _coverage(prices,small)
    finite,ideal,sf,si = mixed._populations(parent)
    row = conic.plus(*(conic.times(-rewards[cls],r) for cls,r in _demands().items()))
    k = len(descriptors)
    @cache
    def cost(ideality,mask):
        return max(prices[ideality*k+i] for i in compact._members(mask))
    for key,slot in finite.items():
        value = sum((count*cost(0,mask) for mask,count in compact._inventory(*key).items()),F(0))
        if value:
            row[slot] = sf*value/mixed.N**3
    for key,slot in ideal.items():
        counts,exception = _affine_pairs(*key)
        value = sum((count*cost(1,mask) for mask,count in counts.items()),small*exception)
        if value:
            row[slot] = si*value/(mixed.N*(key[1]+1))
    slack = conic.value(row,point)
    row_id = BANK+"_"+conic.digest_bytes(conic.canonical(row))[:16]
    details = dict(n=mixed.N,row_id=row_id,original_unit_slack=slack,
        native_prices=[[list(d),prices[i],prices[k+i]] for i,d in enumerate(descriptors)],
        small_factor_price=small,small_factor_max_rank=8,
        demands=[[j,r,rewards[j,r]] for j,r in CLASSES],
        colorings=[[j,r,len(_colored()[j,r])] for j,r in CLASSES],
        source_point_sha256=conic.digest_bytes(conic.canonical(point)),
        classification_reference=compact.short.REFERENCE,added_variables=0,added_scalar_rows=int(slack<0),
        status="EXACT_ALL_TRIANGLE_CORE_PRICE_VIOLATED" if slack<0 else "NO_ALL_TRIANGLE_CORE_SEPARATION_FOUND",
        accepted_bounds_changed=False)
    return row,details


def extend(parent,point):
    point = _checked_point(parent,point)
    prices,small = _propose(parent,point)
    row,details = _record(parent,point,prices,small)
    if not details["added_scalar_rows"]:
        return parent,details
    label = details["row_id"]
    if label in parent["metadata"]:
        raise ValueError("The certified point violates a previously imposed shared triangle row")
    p = Program()
    p.ge(label,row)
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       dict(parent["metadata"],**{label:details})),details


def verify_pricing(parent,point,details):
    descriptors,_,_ = compact._cores()
    pairs = {tuple(d):(F(p),F(q)) for d,p,q in details["native_prices"]}
    if set(pairs)!=set(descriptors) or len(pairs)!=len(details["native_prices"]):
        raise ValueError("Missing or repeated native price descriptor")
    exact = [pairs[d][i] for i in (0,1) for d in descriptors]
    _,expected = _record(parent,point,exact,F(details["small_factor_price"]))
    if conic.plain(expected)!=conic.plain(details):
        raise ValueError("The shared colored-core payments, native budgets or source slack failed")
    return dict(exact_colored_coverage_verified=True,exact_source_slack_verified=True,
                added_rows=expected["added_scalar_rows"])


def local_checks():
    k = len(compact._cores()[0])
    cover = _coverage([F(1,2)]*(2*k),F(1))
    if min(cover.values())!=1 or any(len(terms)!=2 for cls,rs in _colored().items()
                                        if cls[1] for terms in rs):
        raise ValueError("The two connected payments or the disconnected right corner was lost")
    # A right triangle with two ideal points cannot consume a finite internal pair.
    if any(min(terms)<k for terms in _colored()[2,1]):
        raise ValueError("The unique finite right vertex had a connected core pair")
    if _affine_pairs("A",1)!=(Counter(),1) or _affine_pairs("A",8)[0]:
        raise ValueError("The parallel pair or rank-eight exceptional boundary was lost")
    cycle,_ = _affine_pairs("A",9)
    bonds = {d[:2]:i for i,d in enumerate(compact._cores()[0]) if d[:2]==("A",2)}
    index = bonds["A",2]
    if sum(v for mask,v in cycle.items() if mask&(1<<index))!=10:
        raise ValueError("The ten native single bonds in the rank-nine affine cycle were not all embedded")
    return dict(status="ALL_TRIANGLE_CORE_EMBEDDINGS_LOCAL_CHECKS_PASSED",
                marked_tree_descriptors=k,unbounded_dihedral_cover_inherited=True,
                rank_one_parallel_exception_verified=True,rank_nine_cycle_bonds_verified=10,
                colored_class_sizes=[[j,r,len(_colored()[j,r])] for j,r in CLASSES],
                accepted_bounds_changed=False)
