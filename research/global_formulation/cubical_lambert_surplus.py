"""Excess acute edges of actual cube facets forced by a compact tesseract.

Choose one intrinsic acute crossing for each of the six pairs of opposite
facet classes of the tesseract. Such a crossing exists by Lorentz index
one. Its negative Gram entry stays negative after projecting off further
supporting facets. The graph of chosen crossings on the eight signed
facets contains a two-edge path i--j--k without the closing edge. Indeed,
in the absence of one the graph is a union of cliques. Consecutive edges
use three distinct axes because there is only one chosen edge per pair.
Each clique selects at most one sign per axis and occurs at a common
finite vertex. Mutually visible native spherical marks require at least
as many leaves as marks in their spanning tree (for at least two marks).
The spherical classification bounds every clique by three. An axis is
represented by the at most two clique labels containing its signed facets.
Every two axes share exactly one label. Pairwise intersecting sets of size
at most two either have a common label or form the three distinct pairs
of a triangle. Four axes cannot occur in either case: a common clique
would have size four. Singleton clique labels are allowed in this argument.

In the cubical facet at the middle sign j, projection off that wall makes
the other two facets adjacent by an acute dihedral. Their new sign pair
differs from the originally selected crossing for i,k, so this cube has
at least four acute edges. At either sign on the fourth axis l the same
path forces another acute angle on the corresponding (i,k) square. Thus
there are two parallel squares with multiple acute angles, on opposite
facets l+/l-. Those two facets and the j facet are three different
physical cubes with a non-Lambert square.

For a compact cube C let e(C) be its intrinsic number of acute edges
minus three. For a compact square Q let s(Q) be its number of acute
plane angles minus one. Both are nonnegative. The complete abstract
tesseract-sign calculation gives lower supports for (sum e(C),sum s(Q))
within each tesseract, using only its forced angles. Local projection
off one additional wall makes a crossing negative when it was already
negative or both facets were adjacent to that wall. At a finite vertex
every pair in the same marked connected component gives acute plane
angles. A vertex signing containing a 4-cycle of chosen dihedrals
cannot arise from a spherical tree: suppressing unmarked valence-two
nodes in the subtree spanned by the four marked nodes gives a tree and
at most one unmarked trivalent node replaced by a triangle.

Globally sum e(C) <= U/2 - 3 H_3, where U counts available endpoints
of acute cube edges. Each compact cube lies in n-3 four-faces; each
compact square lies in binom(n-2,2) four-faces. Each higher compact
cube contains 2**(d-4) binom(d,4) tesseracts, and each four-face lies
in binom(n-4,d-4) d-faces. All counts are normalized by f2.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb

from . import conic, hypercube_direction_supply as direction, three_face_cube_flags as cubes

BANK = "cubical_lambert_surplus"
SOURCES = tuple(sorted({*direction.SOURCES, "research/global_formulation/cubical_lambert_surplus.py"}))
AXES = range(4)
PAIRS = tuple(combinations(AXES,2))


def _sign_patterns():
    # First incidence on each axis has sign zero by independently flipping
    # its two facets. Every orbit has 16 members.
    first = {axis:next(pair for pair in PAIRS if axis in pair) for axis in AXES}
    free = [(pair,axis) for pair in PAIRS for axis in pair if first[axis]!=pair]
    for signs in product((0,1),repeat=len(free)):
        assignment = dict(zip(free,signs))
        yield {(i,j):(assignment.get(((i,j),i),0),assignment.get(((i,j),j),0)) for i,j in PAIRS}


def _local(chosen):
    squares = Counter()
    cube_edges = Counter()
    for bits in product((0,1),repeat=4):
        graph = [set() for _ in AXES]
        for (i,j),signs in chosen.items():
            if signs==(bits[i],bits[j]):
                graph[i].add(j)
                graph[j].add(i)
        if any(len(graph[i] & graph[j])>=2 for i,j in PAIRS):
            return None
        for i,j in PAIRS:
            outside = tuple(h for h in AXES if h not in (i,j))
            a,b=outside
            # A square angle sees paths through either or both fixed axes.
            if (j in graph[i] or graph[i] & graph[j] or
                    (b in graph[a] and ((a in graph[i] and b in graph[j]) or
                                         (b in graph[i] and a in graph[j])))):
                squares[i,j,tuple(bits[h] for h in outside)]+=1
            for fixed,other in ((a,b),(b,a)):
                # Count the edge just once, at transverse sign other=0.
                if bits[other]==0 and (j in graph[i] or fixed in graph[i] & graph[j]):
                    cube_edges[fixed,bits[fixed]]+=1
    if len(squares)!=24 or len(cube_edges)!=8 or min(cube_edges.values())<3:
        raise ValueError("A chosen crossing failed its cube or square baseline")
    bad_cubes=set()
    for (i,j,signs),v in squares.items():
        if v>1:
            bad_cubes.update(zip([h for h in AXES if h not in (i,j)],signs))
    return (sum(cube_edges.values())-24,sum(squares.values())-24,
            sum(e>=4 for e in cube_edges.values()),sum(s>=2 for s in squares.values()),len(bad_cubes))


@cache
def _inventory():
    rows=Counter()
    discarded=0
    for chosen in _sign_patterns():
        stat=_local(chosen)
        if stat is None:
            discarded+=1
        else:
            rows[stat]+=1
    if (sum(rows.values())+discarded!=256 or not rows or
            any(e<1 or s<2 or ec<1 or sq<2 or cb<3 for e,s,ec,sq,cb in rows)):
        raise ValueError("Tesseract Lambert-surplus argument failed its complete sign census")
    return rows,discarded


def _supports():
    points={(e,s) for e,s,_,_,_ in _inventory()[0]}
    pareto=sorted((e,s) for e,s in points if not any(
        (h,t)!=(e,s) and h<=e and t<=s for h,t in points))
    slopes={(F(1),F(0)),(F(0),F(1))}
    for (e,s),(h,t) in combinations(pareto,2):
        a=F(s-t,h-e)
        if all(a*x+y>=a*e+s for x,y in pareto):
            slopes.add((a,F(1)))
    return [(a,b,min(a*e+b*s for e,s in points)) for a,b in sorted(slopes)]


def row_forms(parent,point=None):
    n=cubes.N
    q=cubes._q()
    acute=conic.plus(*cubes._compact_masses())
    square=conic.times(comb(n-2,2),conic.plus(acute,conic.times(-1,q)))
    cube=conic.times(n-3,conic.plus(conic.times(F(1,2),cubes.cube_supply(parent,point)),
                                   {"compact_cube_f3":F(-3)}))
    forms={}
    for idx,(a,b,demand) in enumerate(_supports()):
        capacity=conic.plus(conic.times(a,cube),conic.times(b,square))
        for d in range(4,direction.MAX_CUBE_DIMENSION+1):
            multiplicity=direction.subface_multiplicity(d,4)
            repeats=direction.coface_capacity(n,d,4)
            forms[f"d{d}_surplus_{idx}"]=conic.plus(conic.times(repeats,capacity),
                {f"compact_cube_f{d}":-demand*multiplicity})
    return forms


def local_checks():
    inventory,discarded=_inventory()
    return dict(complete_sign_assignments=4096,sign_flip_orbits=256,
        infeasible_four_cycle_orbits=discarded,accepted_orbits=sum(inventory.values()),
        min_acute_cube_edge_surplus=min(p[0] for p in inventory),
        min_square_angle_surplus=min(p[1] for p in inventory),
        min_cubes_with_extra_acute_edge=min(p[2] for p in inventory),
        min_squares_with_extra_angle=min(p[3] for p in inventory),
        min_non_lambert_cube_facets=min(p[4] for p in inventory),
        exact_joint_supports=_supports())
