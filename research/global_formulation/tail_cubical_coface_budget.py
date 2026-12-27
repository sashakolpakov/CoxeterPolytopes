"""Count compact cubical facets in p-faces, p=5,6,7, in every ambient n>=p.

Write c for the number of compact cubical facets of an individual p-face
G, and m for its total number of facets. A compact cubical facet has
2p-2 distinct neighbors, so c=0 when m<2p-1. If m=2p-1, every other
facet meets that facet and the induced good adjacency graph is a clique.
Four good facets would give three good neighbors of one of them. Their
ridges are on different axes by the opposite-pair lemma, hence there
would be an extra common cap missing this facet, impossible. Thus c<=3.

Suppose m=2p and G is not combinatorially cubical. If c>=p then the
good adjacency graph has minimum degree at least c-2: each compact
cubical facet misses exactly one of all the other facets. A complete
graph on at least five vertices minus a matching is connected. Every
such degree is at least three, so the complete-neighborhood argument
of tail_obstruction_incidence makes this graph a clique. It has order
at least p, forcing G itself to be a cube by the cap argument. Thus
c<=p-1 in this case. For m>=2p+1 the general bound is c<=m-p.

For a genuine noncube this proves the two majorants

     p c <= (p+1)(m-p-1),
 (p-1)c <= (p+1)(m-p-2 + [G simplex]).

Indeed the simplex has m=p+1 and c=0. At m=2p-1 the only limiting
case for the second bound is p=5, c=3; at m=2p the c<=p-1 bound
suffices. For m>=2p+1 each inequality holds already for c=m-p.
A compact cube has 2p facets and c=2p; a noncompact cube has at least
p noncompact facets through any ideal vertex, hence c<=p. Adding the
appropriate correction for each kind and summing gives the two rows.

Every p-simplex contains binom(p+1,5) four-simplices. Each four-simplex
lies in at most binom(5,p-4) p-simplices: by uniqueness of the maximal
simplex class of a triangle, they all lie in its class of order <=10.
Hence S_p <= binom(5,p-4)/binom(p+1,5) H5, where H5 counts four-faces
with five facets. All p-face totals and populations use a common f2
denominator. These statements are independent of ambient rank.
"""
from fractions import Fraction as F
from math import comb

from . import all_triangle_simplex_classes as classes, conic
from . import cubical_ridge_growth as growth, tail_obstruction_incidence as obstruction

BANK = "tail_cubical_coface_budget"
SOURCES = tuple(sorted({*obstruction.SOURCES, *classes.SOURCES,
                        "research/global_formulation/tail_cubical_coface_budget.py",
                        "research/global_formulation/all_triangle_simplex_classes.py"}))


def aggregate_rows(n):
    """Forms on a dimension-independent collection of normalized face counts."""
    if type(n) is not int or n<7:
        raise ValueError("The full family counts faces through dimension seven.")
    rows = {}
    for p in range(5,8):
        d = p-1
        cofaces = n-d
        c,next_c,next_j = growth.cube_name(d),growth.cube_name(p),f"ideal_vertex_cube_f{p}"
        common = {f"count_f{d}":F((p+1)*cofaces)}
        rows[f"cubical_facets_dimension_{p}"] = conic.plus(common,{
            c:F(-p*cofaces),f"count_f{p}":F(-(p+1)**2),next_c:F(p*p+1),next_j:F(1)})
        sp = F(comb(5,p-4),comb(p+1,5))
        rows[f"cubical_facets_simplex_supply_{p}"] = conic.plus(common,{
            c:F(-(p-1)*cofaces),f"count_f{p}":F(-(p+1)*(p+2)),
            "count_h5":(p+1)*sp,next_c:F(p*p-p+2),next_j:F(2)})
    return rows


def symbolic_rows(first):
    if first not in (57,58):
        raise ValueError("Parity rays start at dimension 57 or 58.")
    rows = aggregate_rows(first)
    after = aggregate_rows(first+2)
    return {key:[row,conic.plus(after[key],conic.times(-1,row))] for key,row in rows.items()}


def row_forms(parent=None,point=None,n=57):
    rows = aggregate_rows(n)
    for key,row in rows.items():
        for d in range(5,8):
            factor = row.pop(f"count_f{d}",F(0))
            if factor:
                row = conic.plus(row,conic.times(factor,growth.face_count(n,d)))
        rows[key] = row
    return rows


def local_checks():
    majorants = 0
    for p in range(5,8):
        for m in range(p+1,2*p+9):
            c = (0 if m<2*p-1 else 3 if m==2*p-1 else p-1 if m==2*p else m-p)
            if p*c>(p+1)*(m-p-1) or (p-1)*c>(p+1)*(m-p-2+int(m==p+1)):
                raise ValueError("A noncube graph majorant is insufficient.")
            majorants += 1
        for c,cc,jj in ((2*p,1,0),(p,0,1)):
            if (p*c!=(p+1)*(p-1)+(p*p+1)*cc+jj or
                    (p-1)*c!=(p+1)*(p-2)+(p*p-p+2)*cc+2*jj):
                raise ValueError("A cubical correction does not give equality.")
        for k in range(5,11):
            if comb(k,p+1)*comb(p+1,5)>comb(k,5)*comb(5,p-4):
                raise ValueError("The maximal simplex-class incidence budget failed.")
    for first in (57,58):
        rows = symbolic_rows(first)
        if any(conic.plus(a,conic.times(4,b))!=aggregate_rows(first+8)[key]
               for key,(a,b) in rows.items()):
            raise ValueError("The aggregate parity row is not affine in the tail index.")
    return dict(face_dimensions=[5,6,7],noncube_graph_majorant_fixtures=majorants,
                compact_and_ideal_cubical_corrections_tight=True,maximal_simplex_order=10,
                aggregate_tail_degree=1)
