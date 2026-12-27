# Counting the nonright ridges of every face

Use a compact Coxeter chamber of dimension \(n=9\) or \(10\), or
the eight-dimensional example. The geometric estimate (1) needs
only compactness and nonobtuse dihedral angles. In particular the
angles on a face need not be submultiples of \(\pi\). We use the
Coxeter hypothesis to group incidences in (2) and (3).

## Passing to a facet

For a \(d\)-face \(F\), let \(B(F)\) be the number of its ridges
with dihedral angle less than \(\pi/2\). We claim
\[
                   B(F)\ge d\qquad (d\ge5).                     \tag{1}
\]
The outward normals to distinct walls have nonpositive products
by the [projection argument](README.md#why-the-dimension-drops-by-two).
Projecting off a wall subtracts a nonnegative number from the
products of all remaining pairs. The new normals can be normalized
at every incident facet. In particular all faces are nonobtuse.
For two intersecting facets of a facet, their two parent facets
intersect as well.

Join two facets of \(F\) whenever they meet at a nonright angle.
On passing to the facet at a node of degree \(a\), delete the
node and join its neighbors in pairs. The graph of the facet
is a subgraph of this graph by the projection formula. For
\(a=1,2\) we lose at least one edge. For \(a=3\) we also lose
at least one if two neighbors are already joined.

## The five-dimensional starting point

Write \(m,v,p\) for the numbers of facets, vertices and polygons
of a simple five-polytope. Then \(p=2v+2m-4\). For example,
orient the edges by a generic linear functional in the Klein model.
Counting faces by their minima gives outdegree counts
\((1,m-5,b,b,m-5,1)\) for some \(b\). Indeed outdegrees five
and four count the minimum and the remaining facet minima, and
reversal preserves the counts since the face totals determine
them by triangular inversion. Each vertex of outdegree \(j\)
counts \(\binom j2\) polygon minima.

Suppose there are at most four nonright ridges. First, \(m\ge9\).
Pass to facets twice, each time using a node of degree one or two
if any edges remain. Such a node exists since minimum positive
degree three requires six edges. The resulting simple polyhedron
has \(f\le m-2\) faces and at most two nonright edges. At most
five polygon corners are acute, one per endpoint of a nonright
edge and at most one extra at a common endpoint by projection.
A hyperbolic triangle needs at least two acute corners, a
quadrilateral at least one. By Euler's formula we need at least
\(5f-2(3f-6)=12-f\) acute corners. Thus \(f\ge7\).

Now count acute polygon corners in the five-polytope itself.
There are \(10v\) corners in all. At least
\[
        5p-10v+\sum_P (|P|-5)_+
          =10(m-2)+\sum_P (|P|-5)_+
\]
are acute, where \(|P|\) counts vertices of a polygon. At a vertex
an acute corner corresponds to releasing two of the five walls
connected by a path among those walls, by the projection test
below. Charge it to a shortest path. Each path contributes at
most once per vertex containing all its walls.

* A single bond contributes at most \(2m-8\) corners. Its ridge
  is a simple polyhedron with at most \(m-2\) faces.
* An induced path of two bonds lies on the three walls of a
  polygon if they meet. Its contribution is at most the size of
  that polygon. Distinct such paths give distinct polygons.
  After subtracting the excess in the preceding display, each
  therefore costs at most five.
* Paths of three and four bonds contribute at most two and one,
  respectively, by simplicity.

The last two items together cost at most 30. Of the at most
six pairs of bonds, let \(w\) be incident pairs. Each path of
length three uses a disjoint outer pair and one of at most two
middle bonds. There is at most one path of length four as it
uses all four bonds. For \(w\le5\) the cost is at most
\(5w+4(6-w)+1\le30\). For \(w=6\) only paths of length two
contribute.

Consequently \(10(m-2)\le4(2m-8)+30\), so \(m=9\) and equality
holds throughout. Each of the four ridges has seven faces and
hence meets every other wall. The facets incident to a nonright
ridge form a nonempty proper subset of the nine facets. Their
normals are orthogonal to all remaining normals.

This orthogonal splitting contradicts compactness. The normals
span the ambient Lorentz space, since the \(d\) normals at a
vertex span its orthogonal complement and any wall missing the
vertex completes them. Of the two orthogonal summands one is
positive definite. Project an interior timelike vector onto it.
The projection is nonzero, has negative products with walls in
that summand and vanishing products with the others. Adding a
positive multiple of it to the original vector reaches the light
cone with every wall inequality strict. This proves (1) for \(d=5\).

## All higher dimensions

Argue by induction and suppose that the graph has fewer than \(d\)
edges. It has at least one edge since any facet of a right-angled
polytope is right-angled. Losing even one edge on passing to a
facet contradicts the induction hypothesis. Hence every nonisolated
node has degree at least three. There are at most \(2(d-1)/3\)
such nodes among at least \(d+1\) facets. An isolated facet
creates no new bonds. If it misses a nonisolated facet, it loses
all the bonds incident to that facet. Thus every isolated facet
meets every nonisolated facet orthogonally, giving the forbidden
splitting again. This proves (1) with no upper limit on \(d\).

## Linear rows on the ordinary face counts

Use the [existing occurrence counts](compact_angular_links.md),
with their common factor \(\delta/M\). Set \(r=n-d\).
Each ridge in a \(d\)-face is given by a set \(S\) of \(r+2\)
meeting walls and two of its nodes \(i,j\). The parent face
retains \(R=S-\{i,j\}\). Its ridge is nonright exactly when
\(i,j\) belong to the same connected component in \(S\).
Indeed the projected product is
\[
        G_{ij}-G_{iR}G_{RR}^{-1}G_{Rj}.
\]
Both contributions are nonpositive, and the inverse has strictly
positive entries exactly within connected components. This follows
by expanding the inverse of the positive definite matrix
\(G_{RR}=I-A\) in powers of the symmetric nonnegative matrix \(A\).
Thus a direct bond or a path via \(R\) is necessary and sufficient.

Each occurrence of a component \(D\) at rank \(r+2\) therefore
contributes \(\binom{|D|}2\) nonright ridge incidences. Summing (1)
gives
\[
      \sum_D\binom{|D|}2 M_{r+2,D}\ge dS_r.                     \tag{2}
\]
For a component type \(U\) at rank \(r\) weight (1) by the number
of occurrences of \(U\) in \(R\). Define \(a(D,U)\) by deleting
each unordered pair in \(D\) and summing the number of surviving
occurrences of \(U\) in that component. A mark outside \(D\)
survives every deletion. This gives
\[
 \sum_D\left(a(D,U)M_{r+2,D}+
      \binom{|D|}2 P_{r+2,D,U}\right)\ge dM_{r,U}.             \tag{3}
\]
Use zero for unavailable pair counts. The pairs count distinct
occurrences in order, including when \(D=U\). Each mark is also
bounded by \(\lfloor r/|U|\rfloor\). Thus its slack in (3) is
at most that multiple of the slack in (2). The two dihedral
columns for labels at least six use nonnegative shares of one
occurrence. Both have the same deletion rules and neither can
lie in a larger spherical component. This proves the rows without
a cutoff on labels, wall distances or the number of facets.

The [implementation](compact_angular_ridges.py) uses only existing
counts. The example check recomputes the sign of each projected
product from the Gram matrix, independently of the component rule.
The same extension includes the [two-length inequalities](compact_angular_coshes.md).
Both families retain the [parent incidence lift](compact_angular_endpoint_prices.md)
unchanged. These are proposed rows awaiting geometric review.
