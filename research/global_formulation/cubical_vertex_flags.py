"""Count compact cubical facets alongside simplices in actual four-faces.

Write H for four-simplices (the five-facet four-faces), D for tetrahedral
three-faces and T for all triangles, including ideal vertex types. The
unique maximal simplex class of a triangle contains every simplex face
on that triangle: its other vertices give triangles on a fixed edge
with the same endpoint factors. Conversely, every subset of vertices
of the class spans a face. A class of K vertices contributes C(K,3),
C(K,4), C(K,5) to T,D,H respectively, and 3<=K<=10. In particular
10H<=21T and 6D>=5H. A size-ten class has an ideal vertex, so it
also supplies at least C(9,2) ideal triangle corners.

In a four-face with m facets, c compact cubes, t tetrahedra and b
triangular bipyramids, the noncubical-facet bound gives m-c>=4 unless
the face is itself a compact tesseract. For completeness, if at most
three other facets occur, all vertices are finite (a vertex belongs to
at least four facets) and hence simple. A noncube requires a non-square
two-face; each noncube facet has at least two nonsquare polygons. Indeed
a square in a noncube simple three-face needs two nonsquare neighbors
by the compact-square neighbor lemma. With exactly two nonsquares all
squares neighbor both. Euler gives twice the number of squares as the
sum of their side counts; the two nonsquares are disjoint, and use all
vertices. Their other edges pair them, making a prism. With three
exceptional facets A,B,D each must be such a prism, their non-square
bases being AB,BD,DA. At a vertex on AB the other two facets are cubes
and their common square is transverse to AB. Traversing this square,
the exceptional facet pair cycles AB,BD,DA, as the transverse edge in
each prism joins its two disjoint bases. Its length cannot be four.
If every facet is a cube the compact simple four-face is a tesseract
(the cubical closure argument).

Each triangular ridge of a tetrahedron or triangular bipyramid requires
a distinct neighboring noncube facet; thus m-c>=5 for t>0 and m-c>=7
for b>0. Since t+b<=m-c, this gives c+t/5+3b/7<=m-4 except for the
tesseract, where the correction is 4. At m=6 no cube fits since its
six neighbors are distinct. At m=5 the facet counts are (c,t,b)=(0,5,0).
Every three-face has n-3 four-face cofaces. All counts are divided by f2.
"""
from fractions import Fraction as F
from math import comb

from . import all_triangle_simplex_classes as classes, conic, three_face_cube_flags as cube
from . import simplex_prism_incidence as simplex


BANK = "cubical_vertex_flags"
N = classes.N
C3, C4 = "compact_cube_f3", "compact_cube_f4"
SOURCES = tuple(sorted({*classes.SOURCES, *cube.SOURCES, *simplex.SOURCES,
                        "research/global_formulation/cubical_vertex_flags.py"}))


def row_forms(parent):
    h5, h6 = "count_h5", "count_h6"
    triangles = {"triangles": F(1)}
    corners = {classes.TRI[j]: F(j) for j in range(1, 4)}
    bounds = {
        "pentachora_triangle_classes": {"triangles": F(21), h5: F(-10)},
        "pentachora_ideal_corners": conic.plus(
            conic.times(F(3, 2), triangles), conic.times(2, corners), {h5:F(-1)}),
    }
    # For six facets use t<=6, b=0, c=0. The coefficient six fifths
    # replaces m-4=2. The five-facet contribution is exactly one.
    budget = {"count_K4": F(1), "count_f4": F(-4), h6: F(-4, 5),
              C4: F(4), C3: F(-(N-3)), "count_B": F(-3*(N-3), 7)}
    bounds["cube_tetrahedron_pentachoron"] = conic.plus(budget, {h5: F(-(N-3), 6)})
    # At an FF edge all incident triangles share its class. Their count
    # z is at most eight. Each pair determines a tetrahedron. A single
    # tetrahedron can be charged on at most its six physical edges.
    total = {classes.TRI[0]: F(3), classes.TRI[1]: F(1)}
    ff = simplex._ff_edges(parent)
    for k in range(1, 8):
        minimum = conic.plus(conic.times(k, total), conic.times(-comb(k+1,2), ff))
        bounds[f"cube_tetrahedron_edge_{k}"] = conic.plus(budget, conic.times(F(-(N-3),30), minimum))
    return bounds


def local_checks():
    for m,s,_ in classes._classes():
        k = m+s
        tri, tet, four = (comb(k,j) for j in (3,4,5))
        if (10*four>21*tri or 5*four>6*tet or
                2*four>3*tri+4*s*comb(k-1,2)):
            raise ValueError("The marked simplex class violates its incidence bound")
    for q in range(4, 12):
        for t in range(q+1):
            for b in range(q-t+1):
                if (t and q<5) or (b and q<7):
                    continue
                if F(t,5)+F(3*b,7)>q-4:
                    raise ValueError("Unauthorized tetrahedral or bipyramidal debit")
    for z in range(9):
        if any(comb(z,2)<k*z-comb(k+1,2) for k in range(1,8)):
            raise ValueError("Edge secant has the wrong sign")
    return dict(simplex_order_at_most=10, pentachoron_triangle_multiplicity=10,
                maximum_pentachora_per_triangle=21, tetrahedron_facets=4,
                triangular_bipyramid_facets=6, complete_maximal_classes=True)
