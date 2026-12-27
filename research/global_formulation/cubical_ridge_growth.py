"""Compact cubical facets in a common higher-dimensional face.

Write C_j for the count of compact combinatorial j-cubes, with all counts
divided by f_2. Let F be one such d-cube facet of a (d+1)-face G, d>=2.
Its 2d lateral neighbors H_i^+ and H_i^- in G are distinct: two facets of
a polytope have a single common face. Call a lateral good if it too is a
compact d-cube. At a bottom vertex x of F the incident facets of G are F
and the d laterals with signs x. The vertex is simple because it is finite.
Their d laterals intersect in an edge xw_x transverse to F.

In a good lateral H, its facet opposite H intersect F is a ridge of G,
shared with a unique cap facet T_H. For every bottom x in H this ridge
contains w_x, which is finite. At w_x the d laterals at x still appear,
and T_H is the unique further facet: it omits x since its intersection
with H is the opposite ridge. Thus good laterals on different axes
have the same cap (their bottom ridges meet at a vertex). Whenever at
least two axes occur, the intersection graph of good ridges is connected.
The common cap T differs from F and every lateral H_i^a. Indeed a good
lateral in a different axis meets H_i^a on F, whereas its ridge in T lies
off F.

An opposite pair of good laterals and any third good lateral force G to be
a compact (d+1)-cube. The opposite pair covers every x in F, so all w_x
are finite in T with exactly the d laterals with signs x and T incident.
In particular they are distinct as x varies. For a bottom edge xz,
the d-1 common laterals intersect in a polygon containing x,z,w_x,w_z
(its dimension is two at the simple vertex x). Its intersection with T
is an edge containing the distinct vertices w_x,w_z, hence w_xw_z is an
edge. Each of the 2^(d+1) vertices now has its full valence d+1 in the
prism graph. Connectedness excludes other vertices. To see the face
lattice directly, every incident facet of these vertices is F, T or a
lateral. Their vertex sets are exactly the corresponding 2d+2 halves of
this Boolean cube. The argument uses the bounded projective closure of G
and permits ideal vertices outside the inspected faces.

A noncube therefore has at most d good neighbors of F. If d>=3 it also
has at least d+1 distinct noncubical facets. This is immediate when F has
at most d-1 good laterals or G has no compact cubical facet. In the
remaining case it has d good laterals on distinct axes and a common cap T.
If T were a compact d-cube, all H_i^a intersect T in distinct facets of
T (use a covered vertex with the specified sign and simplicity at w_x).
Two different H cannot give the same ridge of G in T. For i different
from j the two prescribed signs occur together at a covered x: choose a
third good axis at its good sign. Thus all cross-axis lateral facets
meet in T. A cube has 2d facets and exactly one opposite to each, so its
opposite pairs are exactly H_i^+,H_i^- intersected with T. For every
bottom sign word x, its d lateral facets now have a vertex in T.
The intersection of their parent laterals in G is the edge at x, whose
other endpoint must be that vertex. The same prism argument forces G
to be a compact cube. Hence T is an additional noncubical facet.

Each compact (d-1)-cube R belongs to L=n-d+1 d-faces; its normal link
is a simplex. If r_R of them are compact cubes, their pairs correspond
to unordered adjacent cubical facets of (d+1)-faces, with no repetition.
Let P=sum_R binom(r_R,2). The preceding bound on good neighbors gives
P <= d(n-d)C_d/2 + d(d+1)C_{d+1}. Since sum_R r_R=2d C_d and r_R is
integral, every k=0,...,L-1 gives the lower tangent
P >= 2dk C_d - binom(k+1,2)C_{d-1}. The k=L-1 tangent is also the
cross-neighbor budget obtained by counting missing neighbors at F.
"""
from fractions import Fraction as F
from math import comb

from . import conic


BANK = "cubical_ridge_growth"
SOURCES = ("research/global_formulation/cubical_ridge_growth.py",
           "research/global_formulation/height_face_vector.py",
           "research/global_formulation/three_face_cube_flags.py",
           "notes/lp/global_sources.md")


def cube_name(d):
    if type(d) is not int or d < 2:
        raise ValueError("Cubical coordinates start with compact squares")
    return "quad_0_ideal_0_mixed_sides" if d == 2 else f"compact_cube_f{d}"


def face_count(n, d):
    """Total f_d/f_2 in the existing scientific coordinates."""
    if type(d) is not int or not 1 <= d <= n:
        raise ValueError("Invalid face dimension")
    if d <= 4:
        return {f"count_f{d}": F(1)}
    return {f"selected_height_index_{j}": F(comb(j, d-1), 2) for j in range(d-1, n)}


def ridge_rows(n, d):
    if type(n) is not int or type(d) is not int or not 3 <= d < n:
        raise ValueError("Use 3 <= cube dimension < ambient dimension")
    lower, current, upper = (cube_name(i) for i in (d-1, d, d+1))
    cofaces = n-d
    rows = {
        "cubical_facet_supply": {current: F(cofaces), upper: F(-2*(d+1))},
        "noncube_facet_supply": conic.plus(conic.times(cofaces, face_count(n,d)),
            {current: F(-cofaces), upper: F(d+1)}, conic.times(-d-1, face_count(n,d+1))),
    }
    for k in range(cofaces+1):
        rows[f"ridge_pairs_{k}"] = conic.plus({
            upper: F(d*(d+1)), current: F(d*cofaces, 2)-2*d*k, lower: F(comb(k+1, 2))})
    return rows


def _cube_faces(n, j):
    return comb(n,j)*2**(n-j) if 0 <= j <= n else 0


def _point(faces, cubes):
    n = len(faces)-1
    values = {f"count_f{i}": F(faces[i]) for i in range(1, min(n,4)+1)}
    # Exact inversion of sum_{j>=l} binom(j,l)h_j = 2 f_{l+1}.
    for j in range(n):
        values[f"selected_height_index_{j}"] = F(2*sum((-1)**(l-j)*comb(l,j)*faces[l+1]
                                                        for l in range(j,n)))
    values.update({cube_name(i): F(cubes[i]) for i in range(2,n+1)})
    return values


def local_checks():
    examples = 0
    for n in range(4,10):
        whole = [_cube_faces(n,j) for j in range(n+1)]
        truncated = [whole[j]+(comb(n,j+1) if j<n else 0)-(j==0) for j in range(n+1)]
        surviving = [whole[j]-comb(n,j) for j in range(n+1)]
        cases = [(whole,whole), (truncated,surviving)]
        for p in (3,5):
            # Product of an (n-2)-cube and a p-gon. Its compact cubes
            # project to vertices and edges of the polygon.
            cubes = [p*(_cube_faces(n-2,j)+_cube_faces(n-2,j-1)) for j in range(n+1)]
            faces = [cubes[j]+_cube_faces(n-2,j-2) for j in range(n+1)]
            cases.append((faces,cubes))
        for faces,cubes in cases:
            point = _point(faces,cubes)
            for d in range(3,n):
                rows = ridge_rows(n,d)
                if conic.value(face_count(n,d+1),point) != faces[d+1]:
                    raise ValueError("Height does not reproduce the coface census")
                if any(conic.value(row,point)<0 for row in rows.values()):
                    raise ValueError("A cubical incidence bound failed on an explicit polytope")
                if faces is whole:
                    if any(conic.value(rows[key],point) for key in (
                            "cubical_facet_supply","noncube_facet_supply",f"ridge_pairs_{n-d}")):
                        raise ValueError("A full hypercube should saturate these incidence budgets")
            examples += 1
    return dict(cube_prism_and_truncation_examples=examples, dimensions=[4,9],
                common_cap_proof=True, exact_ridge_pair_tangents=True)
