# Two short edges and the paths on a quadrilateral

Keep the [common edge, vertex and polygon weights](compact_angular_quadrilaterals.md).
At a vertex \(p\), write \(i,j\) for the old walls released by
two edges and \(h,w\) for the corresponding entering walls.
A singleton edge is one contained in no triangle.

## A length bound for every two singleton edges

If both edges are singletons, then
\[
             \sinh L_i\sinh L_j\ge\tfrac12,\qquad
             t_i^2+t_j^2\ge\tfrac23,\quad t_i=\tanh L_i.       \tag{1}
\]
This includes arbitrary disjoint distances and all finite labels.

Suppose the product is smaller. The entering walls are distinct
and the polygon of the two edges has at least four sides.
Use the [plane calculation](compact_angular_speed.md). It has
exactly four, since otherwise the product is at least one.
Each projected corner cosine must be below \(1/2\) by the same
calculation. The four adjacent ambient pairs are therefore
orthogonal, since projection can only increase the cosine and a
nonzero contact is at least \(1/2\).

Take the shorter edge \(i\). Then \(t_i^2<1/3\).
At **each end**, the correlation of the released root with every
other root is smaller than \(t_i\), by
[disjointness after removing a retaining wall](compact_angular_strips.md).
Hence its spherical component is \(A_1\) or \(A_2\).
A bond of label at least four would give squared correlation
at least \(1/2\). A tree with at least three nodes contains a
three-node path starting at or passing through the root. On a
simple three-node path the adjacent squared correlation is \(1/3\),
and extra nodes or stronger bonds can only increase it.

If present, denote the unique neighbor of \(i\) by \(r\), and
the unique neighbor of \(h\) at the other end by \(s\).
They differ from \(j\). They cannot be the same retaining wall,
as that would require \(L_i>2\operatorname{artanh}(1/2)\).
Thus \(s\), when present, is isolated among the old walls.
Write \(\mu=-n_i\cdot n_h\), and use
\(u_h=(-n_a\cdot n_h)_{a\in I}\), \(C=G_I^{-1}\).
The vector \(u_h\) is supported on \(i\) and possibly \(s\).
Since \(h\perp w\), the [normal decomposition](compact_angular_directions.md)
gives
\[
   0<\gamma_h\gamma_w=u_h^\top C u_w,\qquad
              \gamma_h=-p\cdot n_h\le\sinh L_i .
\]
The old entry of \(u_w\) at \(i\) is zero. Therefore the only
possible contributions are \((2\mu/3)(u_w)_r\) and
\((u_w)_s/2\), with absent nodes omitted.

If just one contributes, at node \(v=r\) or \(s\), the full
product is \((Cu_h)_v(Cu_w)_v/C_{vv}\). After division by
\(\gamma_h\gamma_w\) it is at most \(t_v^2<1\) by (1) of the
normal decomposition, because both edges are singletons.
If both contribute, both endpoint components are \(A_2\).
There is no common branch, so \(\cosh L_i=4\mu/3>1\).
The two contributions total at least \(\mu/3+1/4>1/2\).
Both alternatives contradict the assumed product bound.

For the second assertion of (1) set \(a=\sinh^2 L_i\),
\(b=\sinh^2 L_j\). Then \(ab\ge1/4\), and
\(a+b+4ab\ge2\). This is exactly the claimed sum inequality
after clearing denominators. The constant is attained for a
quadrilateral with three right angles and angle \(\pi/3\) at
the fourth corner, at the opposite corner when the incident
lengths agree. In that plane take orthogonal old walls and two
new walls, each with a disjoint opposite of negative product
\(\sqrt{3/2}\) and zero contact with the other old wall.
Their mutual negative product is \(1/2\).

If a vertex has \(s\ge2\) singleton edges, summing (1) over
pairs gives \(\sum_{\rm singleton} t_i^2\ge s/3\).
For every \(s\) from zero to \(n\) we can use
\(n(s-1)/(3(n-1))\). Multiply by \(H^2\) before summing.
Compare the demand to the total speed less the minimum on the
other groups, and separately to every tangent bound on the
singleton sums from the same two ends of the edges.

## A common retaining wall

Consider an unbonded quadrilateral. Let \(R\) be the retaining
walls, with \(q\) components. For each corner of positive cosine
take the unique path connecting its two side walls in their
spherical diagram with \(R\). Its internal vertices form a
nonempty path in \(R\). There is at least one such path by the
[opposite pair argument](compact_all_vertices.md#which-corners-have-positive-cosine).
A path of length \(d\) has \(d-1\) internal vertices and
contributes cosine at least \(1/(d+1)\), by the inverse Gram on
the simple path and monotonicity.

If a retaining wall \(r\) lies on all the paths, deleting it
separates the two opposite pairs in the contact graph, even if
each pair is kept together as a single set. Indeed any route
joining the pairs would give a path at one corner. After projecting
off \(R-r\), the two pairs then lie in orthogonal subspaces.
Both cannot have a negative eigenvalue by Lorentz signature.
A singular positive semidefinite Gram is impossible by compactness.
Thus one opposite pair becomes spherical with \(R-r\).
The other remains indefinite. If both pairs were spherical,
the full Gram would be positive definite of order \(n+1\),
impossible in signature \((n,1)\).

For the spherical pair one can add either member of the other
pair, since that additional projected normal is spacelike
and orthogonal to the first pair. This gives the third vertex
of a triangle on each of the two corresponding opposite edges.
Consequently at **every** corner, exactly one of its two groups
has \(r\) as an additional mark. The two adjacent edges cannot
both be singletons.

If there is no common retaining wall, two paths have disjoint
interiors. Indeed pairwise intersecting paths of a forest have
a common vertex. Root their common tree and choose a path whose
nearest vertex to the root is deepest. Every intersecting path
whose nearest vertex is no deeper contains that vertex.
Disjoint interiors have at most \(n-q\) nodes altogether,
since they use at most two of the \(q\) components on \(n-2\)
nodes. Their lengths \(d_1,d_2\) obey
\[
     d_1+d_2\le n+2-q,\qquad
     \sum k\ge\frac{1}{d_1+1}+\frac{1}{d_2+1}
                   \ge\frac4{n+4-q}.                          \tag{2}
\]
For any polygon with at least two positive corners we always
have \(\sum k\ge2/(n+1-q)\), since a single component uses at
most \(n-1-q\) retained walls.

## Charges

Split the unbonded polygon heights by the following cases.

* With a single positive corner use the existing Lambert weight
  at that corner and three copies at zero cosine.
* With at least two positive corners and a common retaining node
  use one new part of the height at each corner.
* For the remaining polygons use the difference. Within this
  difference mark the corners with two singleton edges.

Apply the [length estimates](compact_angular_speed.md)
to the common weight using each case's cosine sum, truncated
at \(1/2\) when necessary. Use (1) also on the marked
singleton corners. Leave the excess vertex weight under the
original estimate. For the third case the sum of the cosine
upper estimates pays (2). For each integer \(b\) the sum of
\((b-d)_+\) on the positive paths pays at least
\(2b-(n+2-q)\) per such polygon. A shared case of the second
kind has two to four positive corners.

For a group of size \(a\ge2\) at its oriented edge \(i\),
the [eligible directions](compact_angular_quadrilaterals.md)
bound the number of other corners it can pay. Use the
squared edge height, at least the common polygon weight.
These available slots pay for each corner that has a
nonsingleton edge. For positive corners restrict the second
direction to the same component. Multiplying by \(a-1\)
pays for incidences with extra marks. A Lambert quadrilateral
of path length \(d\) requires \(4(d-1)\) of these incidences.
A polygon of the second kind above requires at least four.

At a positive corner, for a specified marked component,
count the extra marks of the group of \(i\) on the path to
each eligible \(j\). Charge at least one mark for a common
path and \(d-1\) for a Lambert path, using both orientations.
Keep also the count of corners with at least one such mark.

At a Lambert corner these marks satisfy an additional test.
Let \(k=k_{ij}\). On the branch of the old tree starting
towards \(j\) from \(i\), the entering wall \(h\) has no contacts,
since the corner between \(h,j\) is right after projection.
For every node \(v\) in this branch, inverse positivity or
tree separation gives \(d_h\cdot U_v=k_{iv}/t_i\).
If marked this is \(1/t_v\), otherwise it is at most \(t_v<1\).
The correlations decrease along the path from \(i\). Indeed
they multiply across each intermediate vertex by the inverse
identity for a separating node. Hence the marked part is an
initial segment. The normalized distance \(A\) between the
opposite lines satisfies \(A^2=(1-k^2)\cosh^2 L_i\) by the
right angle at the other end. Intersect the interval
\[
                   A^2-1=\frac{t_i^2-k^2}{1-t_i^2}
\]
with the [opposite distance test](compact_angular_lambert.md)
at the actual exchanged label. Use the common simplex images
for all these capacities, taking upper estimates and maxima
over ambiguous mark positions. No list of vertex forests is
used. All scores are before averaging and all original feature
coefficients remain free.
