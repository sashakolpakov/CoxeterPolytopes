"""Count compact cubical three-faces forced by all-finite quadrilaterals.

All counts are divided by f_2. Call a polygon marked if it is an all-finite
quadrilateral. In a noncubical three-face G a marked face Q has at most
two marked neighbors across its four sides. To see this, suppose three
successive neighbors are marked. Write v1,...,v4 for the vertices of Q.
Their outgoing edges end at w1,...,w4. Consecutive outer edges w1w2,
w2w3,w3w4 belong to the three given squares. All w's are finite and lie
off Q. Consecutive w's differ. If w1=w3, trivalence at that vertex
forces w2=w4. This gives K3,3 on the four v's and the two w's, contrary
to planarity. The same argument works in reverse for w2=w4. If w1=w4,
the distinct neighbors v1,v4,w2,w3 violate trivalence.

The fourth side facet S at v4v1 contains w4,w1. The remaining facet H
at w2, between w1w2 and w2w3, continues through w3w4 by trivalence
at w3: the other facet on w2w3 is the middle square. S and H are
distinct, since the first given square would otherwise have v1,w1,w2
in common with S. Thus S and H share the edge w1w4, by convexity and
the face-intersection property. In particular the boundary of H contains
the cycle w1,w2,w3,w4,w1 and is exactly this quadrilateral. All eight
vertices now have degree three in the subgraph. G is a compact cube by
connectedness of its graph. This proof permits ideal vertices anywhere
outside the inspected patch, using the closed projective realization.

Each noncubical marked face uses at least two sides abutting unmarked
faces. The latter each supply at most their number of finite-finite sides.
Each polygon belongs to n-2 three-faces, by its spherical simplex link.
Consequently 12 C >= (n-2)(6q-Sff), where C counts compact cubical
three-faces, q counts marked faces, Sff counts finite-finite polygon
sides. A polygon with s sides, j ideal vertices and m mixed sides has
s-j-m/2 finite-finite sides.

There is a second demand on C. Let m_e count marked polygons incident to
a finite-finite edge e. Its spherical simplex link puts each pair of
these polygons together in exactly one three-face. Thus the number of
unordered marked-face adjacencies is P=sum_e binom(m_e,2). Counting from
marked faces instead gives P <= (n-2)q + 6C: a noncube has at most two
marked neighbors per marked face, and a compact cube has four per face.
There are Sff/(n-1) finite-finite edges and sum_e m_e=4q. For every
integer k, the pointwise inequality (m_e-k)(m_e-k-1)>=0 therefore yields
6C >= (4k-(n-2))q - binom(k+1,2) Sff/(n-1).

A compact cube has three edge classes, each crossed by a prismatic
four-circuit. Each class has an acute dihedral: if all were right, the
spans of the two opposite pairs of side normals would be orthogonal,
and both indefinite since opposite compact cube facets are disjoint
and ultraparallel. Indeed a positive definite Gram of two facets gives
an actual ridge by Vinberg's face test, and for a parabolic opposite
pair the sum of its unit normals is a future null chamber point, which
compactness excludes. This contradicts Lorentz index one. Charge both
endpoints of one acute edge in each class. Each endpoint charge is the
corner of a marked cube face with an acute outgoing dihedral; thus 6C
is at most the total A of such outgoing flags at all marked polygons.

At a marked corner with marks a,b, the n-2 choices of G correspond to
deleting i different from a,b. The outgoing dihedral is acute exactly
when a,b remain connected after deleting i: the Schur correction has
positive inverse entries within each connected white component. Thus a
same-component pair at graph distance d supplies n-2-(d-1) flags; a
cross-component pair supplies zero. For each of the two coarse-payment
classes bound the sum of d-1 below by h times the class's marked-face
corner mass minus the sum of (h-(d-1))_+ over all available native pairs
in that class. This gives a verified upper U >= A. Both C and A eliminate
against either demand to give scalar cuts. These counts allow arbitrary spectators,
cusp types and polygon sizes. Intrinsic cube angles may vary continuously.

Sources: Vinberg, Hyperbolic reflection groups (1985), Theorems 3.1-3.2;
Andreev, On convex polyhedra of finite volume in Lobachevskii space
(1970), Theorem 2, m3. See notes/lp/global_sources.md.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations

from . import coarse_face_capacity as coarse, conic, data, polygon_vertex_status as status
from . import shared_mixed_edges as mixed


BANK = "three_face_cube_flags"
N = mixed.N
SOURCES = tuple(sorted({*mixed.SOURCES, *status.SOURCES,
                        "research/global_formulation/three_face_cube_flags.py",
                        "research/global_formulation/polygon_vertex_status.py",
                        "research/global_formulation/coarse_face_capacity.py",
                        "notes/lp/global_sources.md"}))


def _q():
    return {status._class_name("quad", 0, 0): F(1)}


def finite_sides():
    """Finite-finite sides of all polygons per two-face."""
    perimeter = conic.form(triangles=3, quadrilaterals=4, large_faces=5, extra_sides=1)
    loss = conic.form(residual_ideal_corner=1)
    loss[status.RESIDUAL] = F(1, 2)
    for group, classes in (("triangle",status.TRIS), ("quad",status.QUADS)):
        for j,m in classes:
            if j or m:
                loss[status._class_name(group,j,m)] = j+F(m,2)
    return conic.plus(perimeter, conic.times(-1, loss))


def cube_pair_demand(k, n=N):
    """Integer edge-pair lower bound on 12 times the compact cubes per two-face."""
    if not isinstance(k,int) or not 0<=k<=n-2:
        raise ValueError("Edge-pair threshold must lie between 0 and n-2")
    return conic.plus(conic.times(2*(4*k-(n-2)), _q()),
                      conic.times(-F(k*(k+1),n-1), finite_sides()))


def cube_demand(n=N, point=None):
    """Lower bound on 12 times compact cubes; a point also prices edge-pair cuts."""
    base = conic.times(n-2, conic.plus(conic.times(6, _q()), conic.times(-1, finite_sides())))
    if point is None:
        return base
    return max([base, *(cube_pair_demand(k,n) for k in range(n-1))],
               key=lambda row: conic.value(row,point))


def _compact_masses():
    right = {status._role_name("quad", 0, 0, "right"): F(1)}
    acute = conic.plus(conic.times(4, _q()), conic.times(-1, right))
    paid = {status._role_name("quad", 0, 0, role): F(1)
            for role in ("finite", "coarse_extra_finite")}
    return paid, conic.plus(acute, conic.times(-1, paid))


@cache
def _histogram(kind, rank):
    graph = data.graph(kind, rank)
    hist = (Counter(), Counter())
    for a in range(rank):
        for b, distance in coarse._distances(graph, a).items():
            if a < b:
                index = 0 if rank <= 17 or distance <= 9 else 1
                hist[index][distance-1] += 1
    return hist


def cube_supply(parent, point=None):
    """Upper bound on 6 times the compact-cube count per two-face."""
    finite, _, scale, _ = mixed._populations(parent)
    bound = {}
    for index, mass in enumerate(_compact_masses()):
        hist = {key: _histogram(*key)[index] for key in finite}
        threshold = 0
        if point is not None:
            combined = Counter()
            for key, slot in finite.items():
                weight = point[slot]*scale/N**3
                if weight:
                    for distance, count in hist[key].items():
                        combined[distance] += count*weight
            observed = conic.value(mass, point)
            threshold = min({0, N-2, *combined}, key=lambda h: (
                (N-2-h)*observed + sum((h-d)*c for d,c in combined.items() if d<h), h))
        shortfall = {}
        for key, slot in finite.items():
            rebates = sum((threshold-d)*c for d,c in hist[key].items() if d<threshold)
            if rebates:
                shortfall[slot] = rebates*scale/N**3
        bound = conic.plus(bound, conic.times(N-2-threshold, mass), shortfall)
    return bound


def supply_rows(parent, point=None):
    """Original-coordinate necessary inequality, using 12 C demand and 6 C supply."""
    return {"cube_prismatic_edge_flags": conic.plus(conic.times(2, cube_supply(parent, point)),
                                                     conic.times(-1, cube_demand(point=point)))}


def _prism(n):
    return [tuple(range(n)), tuple(range(n, 2*n)),
            *((i, (i+1)%n, n+(i+1)%n, n+i) for i in range(n))]


def _edge_set(face):
    return {tuple(sorted((a,b))) for a,b in zip(face, (*face[1:], face[0]), strict=True)}


def _check_boundary(faces, finite, cube):
    edges = [_edge_set(face) for face in faces]
    incidence = Counter(e for boundary in edges for e in boundary)
    if any(count != 2 for count in incidence.values()):
        raise ValueError("Fixture must be a closed polygon boundary")
    marked = {i for i,face in enumerate(faces) if len(face)==4 and set(face)<=finite}
    if not cube:
        for i in marked:
            if sum(bool(edges[i] & edges[j]) for j in marked if i!=j)>2:
                raise ValueError("Noncube has too many marked neighbors")
    finite_sides_in_faces = sum(sum(set(e)<=finite for e in boundary) for boundary in edges)
    slack = 12*int(cube)-6*len(marked)+finite_sides_in_faces
    if slack<0:
        raise ValueError("Cube forcing inequality failed")
    local_pairs = sum(bool(edges[i] & edges[j]) for i,j in combinations(marked,2))
    if local_pairs>len(marked)+6*int(cube):
        raise ValueError("Local compact-quadrilateral adjacency count exceeds its cube bound")
    # With n=3 the parent itself is its sole three-face. Every finite-finite
    # edge has two incident facets, exercising both relevant integer tangents.
    for k in (0,1):
        if local_pairs < 4*k*len(marked)-F(k*(k+1),4)*finite_sides_in_faces:
            raise ValueError("Finite-finite edge factorial census failed")
    return slack


def local_checks():
    """Finite flag fixtures and path identities; the general lifting proofs are above."""
    tight_noncubes = 0
    for n in (3, 4, 5, 6):
        faces = _prism(n)
        vertices = set(range(2*n))
        for missing in (set(), {0}, {0, n}):
            cube = n==4 and not missing
            slack = _check_boundary(faces, vertices-missing, cube)
            if cube and slack:
                raise ValueError("The compact cube must give equality in the demand")
            if not cube and not slack:
                tight_noncubes += 1
    pyramid = [(0,1,2,3), (0,1,4), (1,2,4), (2,3,4), (3,0,4)]
    _check_boundary(pyramid, set(range(4)), False)
    if not tight_noncubes:
        raise ValueError("Expected tight noncubical three-face fixtures")
    for kind, rank in (("A", 8), ("B", 9), ("D", 9), ("E", 6)):
        graph = data.graph(kind, rank)
        deletions = mixed._deletions(graph)
        for a,b in combinations(range(rank),2):
            d = coarse._distances(graph,a)[b]
            observed = sum(bool(masks[a] & (1 << b)) for i,(_,masks) in enumerate(deletions)
                           if i not in (a,b))
            if observed!=rank-2-(d-1):
                raise ValueError("Deleting a third wall gave the wrong dihedral count")
    return dict(prism_color_fixtures=12, ideal_apex_square_pyramids=1,
                tight_noncubes=tight_noncubes, finite_deletion_templates=4)
