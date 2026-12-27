"""Finite tail moment rows for signed-axis connected and branching cube charges.

For every finite vertex v and each spherical component T in its native diagram,
let r be its rank. Split components into paths, D trees and E6,E7,E8 trees.
Use shift s=3 for D and s=0 otherwise. One common family of variables is

M[g,a,b] = sum_(v,T in g) binom(r-s,a) binom(n-r,b) / f2.

The indices satisfy a+b<=6. Each sum is finite for any particular polytope
in any ambient dimension n>=6. The same finite rows in these moments
therefore apply on the entire integer tail. All moments must be those of the
same finite-vertex population in the actual-polytope lift. The positive-size
numbers C_d count compact cubical d-faces divided by f2.

For j>=3 marks in a single native component the visible graph is connected.
A path contributes j-1 edges. In a trivalent tree, let B_j count j-subsets
of noncentral vertices meeting all three open arms. Eliminating the native
white fork creates one triangle precisely for these subsets. If the fork is
marked, the graph branches iff all three arms also have marks. Thus the total
number of visible edges over all j-subsets is (j-1)binom(r,j)+B_j. The total
restricted to branching visible graphs is (j-1)(B_j+B_(j-1))+B_j. Choose
the remaining d-j marks anywhere in the n-r other directions at the same
vertex. This gives the unconditional supply of acute edge ends; every
compact-square charge counted by the signed-axis lower bound consumes a
distinct flag in this supply.

D_r has arm lengths 1,1,r-3, so B_j=binom(r-3,j-2) for j>=3 and
B_2=0. Vandermonde's identity expands binom(r,j) in binom(r-3,a).
All E ranks are fixed. This yields exact, nonnegative coefficients of the
moments above including their unbounded D and path rank tails. Incorporating
the fixed-57 role-conditioned square thresholds requires additional moments;
the rows here encode the unconditional graph supply exactly.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb

from . import tail_cubical_vertex_cost as costs


SOURCES = tuple(sorted({*costs.SOURCES, "research/global_formulation/tail_cubical_polynomial_supply.py"}))
GROUPS = ("path", "D", "E6", "E7", "E8")
ARMS = {"E6": (1,2,2), "E7": (1,2,3), "E8": (1,2,4)}


def group(kind, rank):
    if kind == "E" and rank in (6,7,8):
        return "E"+str(rank)
    if kind == "D" and rank >= 4:
        return "D"
    if ((kind == "A" and rank >= 1) or (kind == "B" and rank >= 2)
            or (kind,rank) in {("F",4),("H",3),("H",4),("I",2)}):
        return "path"
    raise ValueError("Unrecognized finite component")


def _choose(n, j):
    return comb(n,j) if 0 <= j <= n else 0


def _exceptional_triples(arms, j):
    return sum((-1)**m*_choose(sum(arms)-sum(subset),j)
               for m in range(4) for subset in combinations(arms,m))


def coefficients(d, k, branch):
    """Coefficient of M[group,a,b] in the unconditional signed-edge capacity."""
    if not 3 <= k <= d <= 6 or d < 4:
        raise ValueError("Use 4<=d<=6 and 3<=k<=d")
    terms = Counter()
    for j in range(k,d+1):
        b = d-j
        if not branch:
            terms["path",j,b] += j-1
            for i in range(j+1):
                terms["D",i,b] += (j-1)*_choose(3,j-i)
        terms["D",j-2,b] += j if branch else 1
        if branch and j >= 4:
            terms["D",j-3,b] += j-1
        for name,arms in ARMS.items():
            rank = 1+sum(arms)
            white = _exceptional_triples(arms,j)
            if branch:
                count = j*white+(j-1)*_exceptional_triples(arms,j-1)
            else:
                count = (j-1)*_choose(rank,j)+white
            terms[name,0,b] += count
    return {key:x for key,x in terms.items() if x}


def evaluate(terms, n, kind, r):
    if n < r:
        raise ValueError("A component cannot exceed the ambient rank")
    tag = group(kind,r)
    sites = r-3 if tag=="D" else r
    return sum(c*_choose(sites,a)*_choose(n-r,b) for (g,a,b),c in terms.items() if tag==g)


def moment_name(tag, a, b):
    return f"cube_vertex_component_{tag}_binomial_{a}_{b}"


def tail_rows():
    rows = {}
    for d in (4,5,6):
        minima = costs.inventory(d)
        for branch,label in ((False,"connected"),(True,"branched")):
            for k,demand in enumerate(minima[label],3):
                if demand:
                    row = {moment_name(*key):Fraction(value)
                           for key,value in coefficients(d,k,branch).items()}
                    row[f"compact_cube_f{d}"] = Fraction(-demand)
                    rows[f"d{d}_{label}_k{k}"] = row
    return rows


def local_checks():
    checks = 0
    for n in (9,57,60,97):
        types = [("A",1),("I",2),("F",4),("H",3),("H",4),("D",4),("D",5),
                 ("E",6),("E",7),("E",8),("D",n),("A",n-1),("B",n-2)]
        for kind,r in types:
            profiles = costs._pair_profiles(kind,r)
            for d in (4,5,6):
                for k in range(3,d+1):
                    for branch in (False,True):
                        direct = 0
                        if r>=k and (not branch or kind in ("D","E")):
                            for role in profiles:
                                for (p,missing),multiplicity in role.items():
                                    direct += multiplicity*costs.completion_count(n,d,r,p,k,missing if branch else ())
                        terms = coefficients(d,k,branch)
                        if evaluate(terms,n,kind,r) != direct:
                            raise ValueError("The symbolic tail capacity differs from native path-pair counting")
                        if any(a+b>d or c<=0 for (_,a,b),c in terms.items()):
                            raise ValueError("Inconsistent tail moment degree or coefficient")
                        checks += 1
    rows = tail_rows()
    moments = {v for row in rows.values() for v in row if v.startswith("cube_vertex_component_")}
    return dict(coefficient_checks=checks,tested_dimensions=[9,57,60,97],
                geometric_domain="every integral n >= 6",max_moment_degree=6,
                registered_graph_costs=len(rows),component_moments=len(moments),
                maximum_rank_unbounded=True)
