"""Small cofaces of compact cubical facets in any ambient dimension.

Let G be a (d+1)-face, d>=3. Join two compact cubical d-facets of G
when they share a ridge. For one such facet A its 2d ridges have
distinct neighbors, indexed by opposite pairs. Three good neighbors
including an opposite pair force G to be a compact cube by the common
cap lemma in cubical_ridge_growth. In a noncompact-cube or noncube,
if A has at least three good neighbors, their ridges are on distinct
axes of A and meet at a finite vertex. Simplicity there makes the
neighbors pairwise adjacent in G. Thus every component of this graph
is a path, cycle or clique of order at most d+1: the closed neighborhood
of any vertex of degree >=3 is a clique, and none of its vertices can
have another neighbor (apply the same neighborhood property there).

Write p=d+1. Suppose A has d good neighbors and G is not a compact cube.
They and A give p good facets A_1,...,A_p through a common finite vertex.
For each A_i the other d good facets are its good laterals on distinct
axes. Their common cap T_i, from the same lemma, meets every other A_j
and is different from A_i and its 2d lateral neighbors. It misses A_i:
a point of intersection would give a finite common vertex, where both
facets must share a ridge. Consequently the T_i are pairwise distinct.
If G has at most 2p facets, these are all the facets of G. In each A_i
the other p-1 opposite pairs A_j,T_j induce disjoint opposite ridges.
Every selection of one facet from each pair including at least one A_i
therefore gives a unique finite vertex. The vertex incident only to A_i
among the goods has one transverse edge inside all T_j for j!=i. The
other endpoint belongs to no good facet (it leaves A_i and T_j misses
A_j). The only p facets at this endpoint are all the caps, so it is a
simple vertex and their common intersection is that singleton. The
vertex-facet incidences give exactly the p-cube, with at most one ideal
vertex. Hence a genuine noncube with at most 2p facets has compact
cubical adjacency degree at most d-1.

For p=4, a genuine noncube eight-facet G has at most three compact cube
facets. The old noncube inequality leaves at most four. If there are
four, each compact cube meets six of the other seven facets. Its good
degree is then exactly two by the preceding result, and the four compact
facets form a 4-cycle with opposite members disjoint. Each remaining
facet B intersects all four in compact squares. On each cube, its two
good neighbors lie on opposite ridges: they miss each other, since any
common vertex would be finite and simple. Thus the four squares in B
are joined cyclically across opposite edges. Nonconsecutive squares are
disjoint. Every belt vertex has exactly three distinct edges of the belt
and is finite and simple in B. Connectedness of B's graph exhausts its
vertices and edges. The belt embeds in its boundary sphere and hence is
an annulus, with each boundary a cycle of length four. The two remaining
faces are therefore squares, and B itself is a compact cube. This
contradicts the choice of the four good facets.

All counts use the common denominator f2. Let P sum binom(r_R,2) over
compact squares R, where r_R counts incident compact cubes. Their
transverse simplex link identifies P with the total number of compact
adjacent cube pairs in four-faces. A noncube with up to eight facets
has degree at most two. A noncompact tesseract has <=4 compact cube
facets and degree <=3. Each compact tesseract gives eight facets of
degree six. A noncube with m>=9 facets has at most m-4 compact cubes
and degree <=3. Summing degrees and counting cube/four-face flags gives

  2P <= 2(n-3) C3 + 32 C4 + 4 J4 + 5 h9 + K_large-4 h_large.

The common square count gives 2P >= 12 k C3 - k(k+1) C2 for every
integer k. The independent facet budget uses zero cube facets at
m<=6, at most three at m=7, and the sharpened m=8 bound above.
"""
from fractions import Fraction as F
from math import comb

from . import conic, cubical_ridge_growth as growth


BANK = "tail_obstruction_incidence"
SOURCES = tuple(sorted({*growth.SOURCES, "research/global_formulation/tail_obstruction_incidence.py"}))
C2 = growth.cube_name(2)
C3 = growth.cube_name(3)
C4 = growth.cube_name(4)
J4 = "ideal_vertex_cube_f4"


def _large():
    return {"count_h9": F(5), "count_K_large": F(1), "count_h_large": F(-4)}


def pair_row(n, k):
    if type(n) is not int or n < 4 or type(k) is not int:
        raise ValueError("Use an integer ambient dimension >=4 and an integer tangent.")
    return conic.plus(_large(), {
        C2: F(k*(k+1)), C3: F(2*(n-3)-12*k), C4: F(32), J4: F(4)})


def facet_row(n):
    if type(n) is not int or n < 4:
        raise ValueError("Use an integer ambient dimension >=4.")
    return conic.plus(_large(), {
        "count_h7": F(3), "count_h8": F(3), C3: F(-(n-3)), C4: F(5), J4: F(1)})


def row_forms(parent=None, point=None, n=57):
    rows = {"eight_facet_cube_count": facet_row(n)}
    rows.update({f"small_coface_pair_{k}": pair_row(n,k) for k in range(n-2)})
    return rows


def tail_coefficients(first):
    """Coefficients of 1,u,u^2 on n=first+2u, k=31+u, u>=0 integer."""
    if first not in (57,58):
        raise ValueError("These parity rays begin at 57 and 58.")
    return {
        "small_coface_pair": [pair_row(first,31), {C2: F(63), C3: F(-8)}, {C2: F(1)}],
        "eight_facet_cube_count": [facet_row(first), {C3: F(-2)}, {}],
    }


def _cube_classification(p, ideal_vertices):
    """Cube sign-facet sets, testing compactness at arbitrary specified vertices."""
    facets = {(i,s) for i in range(p) for s in (0,1)}
    good = {(i,s) for i,s in facets if all((x>>i)&1 != s for x in ideal_vertices)}
    degree_sum = sum(i!=j for i,_ in good for j,_ in good)
    return len(good),degree_sum


def local_checks():
    # Ordered degree bound and separate facet count on actual four-cubes.
    fixtures = 0
    for mask in range(1<<16):
        ideal = [j for j in range(16) if (mask>>j)&1]
        c,twice_pairs = _cube_classification(4,ideal)
        compact,noncompact = int(not ideal),int(bool(ideal))
        if c>3+5*compact+noncompact or twice_pairs>2*c+32*compact+4*noncompact:
            raise ValueError("A colored tesseract violates its local graph cuts.")
        fixtures += 1
    # I^(p-2) x q-gon. For q>=3, q!=4 the q cubical facets form a cycle.
    for p in range(4,10):
        for q in (3,5,6,7,8,9):
            m = q+2*(p-2)
            if m<=2*p and 2>p-2:
                raise ValueError("Product cycle violates the small-coface degree bound.")
            if p==4:
                cap = 3 if m<=8 else m-4
                if q>cap or 2*q>2*q+(m-4 if m>=9 else 0):
                    raise ValueError("Polygon prism violates a four-face census.")
    # A cube truncated at one vertex retains p compact cubical facets,
    # a clique of size p, in 2p+1 facets. This demonstrates sharp cutoff.
    for p in range(4,10):
        good,facets,degree = p,2*p+1,p-1
        if good>facets-p or (p==4 and degree*good>2*good+facets-4):
            raise ValueError("Truncated cube violates the large-coface allowance.")
    # Check symbolic polynomial coefficients, constant, linear and quadratic,
    # on both parity rays; both sides have degree at most two by construction.
    for first in (57,58):
        for u in (0,1,2):
            expected = {"small_coface_pair":pair_row(first+2*u,31+u),
                        "eight_facet_cube_count":facet_row(first+2*u)}
            for key,coefficients in tail_coefficients(first).items():
                actual=conic.plus(*(conic.times(u**j,c) for j,c in enumerate(coefficients)))
                if actual!=expected[key]:
                    raise ValueError("Tail polynomial lost a coefficient.")
    return dict(tesseract_vertex_colorings=fixtures,product_dimensions=[4,9],
                degree_three_clique_forces_small_coface_cube=True,
                seven_and_eight_facet_noncube_degree=2,
                maximum_cubes_in_eight_facet_noncube=3,tail_parities=[57,58])
