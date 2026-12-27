# Eight pairs of opposite facets in a compact Coxeter chamber

No compact hyperbolic Coxeter polytope can have eight pairs of facets
such that the two facets in each pair are disjoint and **every choice
of one facet from each pair has a common point**. This statement
concerns sixteen facets in any ambient dimension. Other facets may
meet their common faces.

## Two restrictions on the bonds

Use unit outward normals and call a meeting pair bonded when its
dihedral angle is less than a right angle. Its Gram entry is then
at most \(-1/2\). All off-diagonal entries of a Coxeter chamber Gram
matrix are nonpositive.

The Gram entry of two disjoint facets in a compact chamber is strictly
below \(-1\). Indeed, if their two-by-two Gram matrix is positive
definite, its inverse is entrywise nonnegative. Orthogonally projecting
a strict interior point off the span of the two normals adds a
nonnegative combination of the normals to that point. The projection
is future timelike and satisfies the other inequalities, so it gives
a point on both facets. If the entry is \(-1\), the sum of the normals
is a nonzero future null vector satisfying all facet inequalities.
The geodesic ray from an interior point towards it contradicts
compactness.

For any two of the eight pairs, their four cross pairs meet. At least
one cross pair must be bonded. Otherwise the four normals have a
block diagonal Gram matrix with two negative eigenvalues, one from
each disjoint pair. The ambient Lorentz form has negative index one.

On the other hand, the normals of any transversal of the eight pairs
are perpendicular to a common finite point, so they lie in a positive
definite space. Their bond graph is a forest. A cycle of length \(k\)
would give a sum of its \(k\) normals of squared norm at most
\(k+2k(-1/2)=0\). The sum is nonzero because its product with a strict
interior point is negative. Consequently each transversal has at most
seven bonds.

## Counting the transversals

Let \(B\) count the bonds among the sixteen facets. Every one of the
\(\binom82=28\) choices of two facet pairs needs a cross bond, so
\(B\ge 28\). Each bond lies in exactly \(2^6=64\) of the \(2^8=256\)
transversals. Counting incidences with their bonds gives
\[
28\cdot64\ \le\ 64B\ \le\ 7\cdot256=28\cdot64 .
\]
Equality forces exactly one cross bond between each two facet pairs
and exactly seven bonds in **every** transversal.

Fix the choices in six pairs. Write \(N_{ab}\) for the number of
bonds when the remaining two choices are \(a,b\in\{0,1\}\). Since all
four counts equal seven,
\[
N_{00}-N_{01}-N_{10}+N_{11}=0.
\]
Every bond involving any of the six fixed choices cancels. The unique
cross bond between the two varying pairs occurs in exactly one of the
four terms and contributes \(+1\) or \(-1\). This contradiction proves
the assertion.

## The 34-facet chamber with two \(D_9\) vertices

The sixteen lateral facets are the lower and upper sides of an
eight-dimensional box. Over every box corner the two end graphs bound
a segment of positive length. Its endpoints witness a finite common
face for each of the 256 choices. Opposite sides of a single coordinate
are disjoint. The proof therefore excludes every compact hyperbolic
Coxeter realization of this face lattice, even if both end diagrams
and every dihedral angle may change. [Box construction](compact_radial_axis_caps_and_hull.md) ·
[Coordinates and facet incidences](../../scripts/build_compact_radial_simple_box.py)
