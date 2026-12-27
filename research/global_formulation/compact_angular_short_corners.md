# Short polygons through vertices with a specified retaining edge

**Research proposal for the ordinary count LP.** For every compact
Coxeter chamber of dimension nine or ten use all original incidence and
height data, distances and 26 free feature prices. The comparison
concerns only vertex and polygon counts and uses no hypothesis about
the diameter. It applies also to the control in dimension eight.

## Pick a set of edge types

Mark every vertex lying on an edge retaining one component of rank
\(n-1\) of type \(D\) in dimension ten and \(B,D,E\) in dimensions
eight and nine. Marking does not assert that a vertex is extremal.
Whether a vertex is marked depends on a single component \(T\) of its
incident diagram. In fact, the edge is obtained by deleting one node,
so \(T\) contains the full connected rank \(n-1\) diagram. Its rank is
\(n-1\) or \(n\), and its complement is forced. There is at most one
such \(T\) per vertex. Every other vertex is unmarked, with no
restrictions on its components or the labels. The
[generator](compact_angular_short_corners.py) obtains the marked
components by all deletions in the finite irreducible schema. A pooled
dihedral cannot contain one of these edges.

Write \(V,F\) for numbers of vertices and polygons, \(N=\binom n2\)
and \(M_T\) for the number of occurrences at vertices of each such
\(T\). Suppose that for each marked vertex we have an upper bound
\(b_T\) on the following sum over its unordered direction pairs.
Charge eight for a corner of a triangle all of whose vertices are
marked, three for such a quadrilateral corner and zero otherwise.
Then
\[
       12(5F-NV)\ \le\ A\big(V-\sum_T M_T\big)+\sum_T b_T M_T,    \tag{1}
\]
where \(A=12(N+12)\) in dimensions eight and nine and
\(A=12(N+1)\) in ten.
Indeed \(NV\) counts polygon corners. The positive contributions
to the left are 24 per triangle and 12 per quadrilateral. If the
polygon has an unmarked vertex, charge 12 at each unmarked
corner. This always pays enough except in a triangle with just
one unmarked vertex. Charge 12 more at that vertex.

For the first two dimensions, group directions at one vertex by
their entering wall. Each group has size at most four by the
[minimal empty set argument](compact_angular_diameter_edges.md).
Every triangular corner uses a pair within a group. The maximum
number of pairs in groups of these sizes summing to eight or
nine is twelve, attained by two fours with at most one remaining
direction.

In dimension ten both marked vertices of such an exceptional
triangle have simply laced diagrams. Of all pairs of walls
in the union of the three vertex diagrams, only the two walls
released at the unmarked corner occur together solely there.
This pair must have a label of at least four, since otherwise
the union is simply laced and must be spherical. It follows
that there is exactly one such bond at the unmarked corner.
This uniquely determines the pair of directions, so at most
one extra charge is necessary. The bound on ordinary mass follows
by multiplying by the common weight.

## Testing a direction pair at one marked vertex

Let \(G\) be the unit Gram of its incident walls, \(C=G^{-1}\).
Write \(p\) for the unit future vertex and \(n_k\) for its wall
normals. Any wall \(h\) entering on release of \(i\) has contacts
\(u_k=-h\cdot n_k\ge0\) and decomposition
\[
 h=\sqrt{P}\,p-\sum_k (Cu)_k n_k,\qquad P=u^\top Cu-1>0.
\]
The positive root is forced since \(h\) misses \(p\).
All marked components in this test have labels only three and
four. Thus when the neighbor is marked, the off-axis contacts
\(u_k,\ k\ne i\) come from adding a spherical node of degree
at most three, with bonds simple except for at most one four.
All such attachments to the actual remaining labeled nodes are
tested by their rooted tree shape. The components at a marked
vertex have rank at least \(n-1\) apart from at most one isolated
node. Matching the large component therefore determines the
whole result.

For directions \(i,j\), take all pairs of these choices at the
two neighboring vertices. If the polygon is triangular, the
two entering walls coincide. The two off-axis lists must agree
on the common retained walls and they then fix every contact.
Discard the candidate if \(P\le0\), or if all bonds including
those of the original vertex are simple. The latter union would
be spherical by the [simply laced argument](README.md#why-the-remaining-chamber-is-flag),
although it contains a vertex basis and one further wall.
This is a test on this union alone.

For each exact contact list test also for a singular subdiagram
after removing one or two old walls. For a set \(J\) of removed
indices, put \(w=Cu\). The Schur complement of the remaining
old walls in the Gram enlarged by \(h\) is
\[
                    w_J^\top (C_{JJ})^{-1}w_J-P.
\]
This follows by eliminating the old walls in two steps.
Zero is impossible by compactness. Testing only these small \(J\)
can leave extra possibilities.

If the polygon is a quadrilateral, the two incoming walls \(h,h'\)
meet at the fourth vertex. Together with the \(n-2\) retained
walls and a new mutual label \(m=2,3,4\), they must give a
marked vertex. When the shape permits no such label discard the
pair. Otherwise with contacts \(u,v\) the [common-vertex
identity](compact_angular_squares.md) requires
\[
          \sqrt{P(u)P(v)}-u^\top Cv=\cos(\pi/m).                 \tag{2}
\]
The old labels in these two contacts are allowed to be unbounded.

## A monotonicity test for an infinite interval

The only unfixed entries are \(x=u_i,\ y=v_j\). Test
\(0,1/2,1/\sqrt2\) individually. For the remaining values
use the lower and upper enclosures
\[
 [809/1000,81/100],\quad[866/1000,867/1000],\quad[7/8,1],
 \quad [1,\infty).
\]
The first two enclose \((1+\sqrt5)/4\) and \(\sqrt3/2\).
For labels at least seven use \(\pi/7<1/2\) and
\(\cos t\ge1-t^2/2\). The last range includes every disjoint distance.
The strict inequalities at a quadrilateral are
\[
 P(u)<(Cu)_i^2/C_{ii},\qquad P(u)>(Cu)_j^2/C_{jj}
\]
and their analogues with \(v,i,j\) interchanged. For the first
inequality the wall \(h\) closes axis \(i\). For the second,
it cannot also close axis \(j\). Indeed the Schur complement
on the old walls other than \(j\) equals
\((Cu)_j^2/C_{jj}-P(u)\). A positive value would give a
spherical vertex, necessarily the other endpoint on axis \(j\),
so the polygon would be triangular. Zero is excluded by
the [null-vector test](compact_angular_affine.md). For \(i\)
the first positive Schur complement is independent of \(x\).
The expression \(P(u)-(Cu)_j^2/C_{jj}\) is increasing for
\(x\ge0\), since it equals the cost on the old walls other than
\(j\) minus one, with an entrywise nonnegative inverse.

Where these tests hold, the derivative of the left side of (2)
with respect to \(x\) is
\[
       (Cu)_i\sqrt{P(v)/P(u)}-(Cv)_i>0.
\]
The other derivative has the same sign. Weak inequalities at
the left endpoint of a continuous range suffice if both
squared heights are positive. Thus one evaluation at the two
lower endpoints can exclude their whole product when the left
side exceeds the largest possible cosine. All operands to the
squared test are nonnegative and in \(\mathbb Q(\sqrt2)\).
Pass to the next enclosure only when the current upper endpoint
still fails the strict second-axis inequality. Use the first
remaining lower endpoint for **all** larger contacts. If it fails
the sufficient monotonicity test, allow the pair. On singleton
choices discard an impossible second-axis sign, a singular
subdiagram or an entirely simply laced union as above. With
two singleton choices test (2) exactly for each permitted bond.

For each direction pair take eight if any triangular choice
survives, otherwise three if any quadrilateral choice survives,
otherwise zero. A surviving choice gives only an allowance.
This uses all markable transitions and does not require them to
occur together. The resulting upper bounds and (1) are proposed
necessary conditions pending review and computational checks.
