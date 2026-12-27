# Long polygons within and across Coxeter sections

Use the common interior vector \(z\), \(\delta=-z^2>0\), and unit
wall heights \(f_i=-z\cdot n_i\) of the [angular model](compact_angular_model.md).
For meeting walls \(S\) write
\[
 e_S=f_S^\top G_S^{-1}f_S,\qquad W_S=\delta+e_S.
\]
The [walk expansion](compact_angular_walks.md) writes
\(W_S=\sum_{J\subseteq S}w_J\) with nonnegative weights and
\(w_\varnothing=\delta\). All sums below omit the common normalization
by \(\sum_p H_p^2\) and any overall conic scale. The
[generator](compact_angular_long_sections.py) introduces no columns,
uses the same chamber and centre as its parent and leaves all feature
coefficients free. The supporting arguments are proposed for review.
They give no dimension exclusion by themselves.

## Weights of pairs and triples

Call a polygon long if it has at least five sides. In a face \(X\)
of dimension \(m\) write \(C(X)\) for its number of long corners.
For fixed \(m<n\) the [weighted face counts](compact_angular_weighted.md)
give
\[
 C_m=\sum_{|J|=n-m} w_J C(P_J)
     =\binom m2 V_{m,0}-3T_m-4Q_m ,
\]
where \(P_J\) is the face retaining \(J\). The three columns in
order are \(\mathrm{walk\_vertex}_m,\mathrm{walks}_{m,\mathrm{triangle}}\)
and \(\mathrm{walks}_{m,\mathrm{quad}}\).
We use the [failed-exchange count](compact_angular_outer_polygon.md#counting-failed-exchanges)
\(13C(X)\ge5 f_0(X)\) for a nonproduct, with product always
meaning a combinatorial product of simplices. It applies to
any face of the original compact chamber. In particular a
[compact Coxeter chamber of dimension at least seven](compact_angular_outer_polygon.md#a-restriction-on-products-and-on-large-meeting-labels)
is a nonproduct.

In dimensions nine and ten we strengthen the corner count. We use
\[
               11 C_{n-k}\ \ge\
      10\sum_p\sum_{J\ {\rm eligible\ at}\ p}w_J,
                  \qquad k=1,2,3 .                       \tag{1}
\]
Here \(J\) ranges over subsets of \(k\) incident walls at \(p\).

* At \(k=1\) every facet is a nonproduct by the
  [facet theorem](compact_angular_outer_polygon.md#every-facet-contains-a-polygon-with-at-least-five-sides).
* At \(k=2\) include every bond of label at least four. The
  [two-wall projection](compact_angular_descent.md#passing-to-the-marked-faces)
  gives a compact Coxeter chamber of dimension at least seven.
  This includes bonds inside larger components.
* At \(k=3\) in dimension ten take every \(B_3,H_3\). Each is
  the attachment of a third wall to the heavy pair, so the
  [second descent](compact_angular_sections8.md#a-second-descent-inside-every-heavy-section)
  gives a compact Coxeter seven-chamber.
* At \(k=3\) in dimension nine take \(B_3\) within an \(F_4\)
  and \(H_3\) within an \(H_4\) at \(p\). Both \(B_3\)'s
  within an \(F_4\) are counted. These sections are compact
  Coxeter six-chambers. The added hypothesis at just one vertex
  implies that the section is a nonproduct, as proved below.

For each \(P_J\) charged on the right, at most its vertex count
is charged. The other \(P_J\) contribute nonnegatively on the
left. Thus (1) follows from the next count. At \(k=3,n=9\)
the code uses the stronger marked inequality proved below.

The [support forms](compact_angular_walk_capacity.md#bounds-and-control)
apply on all labelled components with the same identification as
in the parent. The coefficient of an off-diagonal wall product
is doubled. For a nonpooled component take the lower walk
matrix, since every wall product is nonnegative. The matrices
are obtained by alternating principal inverses on deleting leaves,
using lower bounds for additions, upper bounds for subtractions
and a final lower floor of zero by the walk expansion. In the
whole dihedral pool from five on the weight of the two-node set
is exactly \(X_1^2+X_2^2-e\). This follows by deleting each
axis in turn. No upper cutoff on the label is used.

## Counting the failures seen along an edge

In a nonproduct \(d\)-face \(X\) write \(v=f_0(X)\), \(C=C(X)\).
We prove \(11C\ge10v\) for \(6\le d\le9\), and \(13C\ge20v\)
for the whole chamber in dimensions nine and ten. At each vertex \(q\)
form the graph whose nodes are the directions of \(X\) there.
Join two nodes when their polygon is long. Write \(c=c(q)\)
for its number of edges, so \(\sum_q c(q)=C\).

Use the minimal failed exchanges and notation of
[the corner count](compact_angular_outer_polygon.md#counting-failed-exchanges).
The size-two failures at \(q\) are exactly its \(c\) long
corners. Put \(b=1\) for a proper section and \(b=2\) for the
chamber. Supply only \(b\) units of failure per vertex, giving
priority to size two. For \(b=2\) this is possible because
every facet is a nonproduct. Choose the remaining failures so
that any pair of directions at a source is in at most one unit
of selected triples. The only issue is when two larger failures
are needed. Use one of size at least four if available. Otherwise
all failures are triples, and we can choose two meeting in at
most one element unless all meet in pairs. In this last case take
two of them, say \(123,124\). Every other triple contains \(12\)
or is \(134,234\). The intersection of all failures is empty,
so both \(134,234\) occur. Take half of each of the four triples.

A larger failure \(A\) at \(p\), of size \(t\), per unit gives
each pair \(i,j\in A\) weight \(1/\binom t2\) at the long corner
of \(I_{A-\{i,j\}}\). Send half this weight to each neighbor
on that polygon. Let \(L(q)\) be the total received from these
larger failures. Consequently
\[
 bv=\sum_q(\min(b,c(q))+L(q)).
\]

Fix an edge \(uv\) of the graph at \(q\). Consider the load
received across direction \(u\) on this polygon. In the above
notation \(q=I_{A-\{j\}}\), \(u=h_i\) and \(v=j\), where
\(h_i\) is the arriving wall at \(p\) on releasing \(i\).
Let \(S\) be the union over these contributions of the extra
arrivals \(h_k\), \(k\in A-\{i,j\}\). At the sending corner
every such arrival lies in any one fixed minimal empty subset
of its failed fourth vertex, along with the two main arrivals.
Hence \(s=|S|\le3\). A given subset of \(S\) determines at
most one contributing failure, by reversing exchanges at the
sender as in the corner count. The load from this side is at
most \(g(s)/2\), where
\[
 g(s)=\sum_{r=1}^s\binom sr/\binom{r+2}2,\qquad
 (g(0),g(1),g(2),g(3))=(0,1/3,5/6,8/5).
\]

For each such \(h_k\), the directions \(u,h_k\) at \(q\)
give a square by reversing two successful exchanges. But
\(v,h_k\) give a long corner. Indeed \(q\) is a neighbor
on the long polygon charged by the pair \(j,k\) at
\(I_{A-\{j,k\}}\). Thus every extra direction is adjacent
to \(v\) and nonadjacent to \(u\). The other side has the
opposite pattern. Its set of size \(s'\) is disjoint from
\(S\), and each of these directions witnesses a different
graph edge besides \(uv\). Hence
\[
 s+s'\le\min(d-2,c-1).
\]
For \(c=1,2,3,4\), maximizing \((g(s)+g(s'))/2\)
gives respectively \(0,1/6,5/12,4/5\) as upper bounds on
\(L(q)/c\). There is no contribution when \(c=0\).

For \(c\ge5\) count the triple contributions in two ways.
Work within a connected component of the graph on \(r\)
directions, \(r\le\min(d,c+1)\). Charge a triple contribution
to \(v\) in the notation above. At a node of degree \(k\)
there are \(k\) choices of \(u\) and at most
\(\min(3,k-1)\) choices of the extra arrival. The bound is
\(k\min(3,k-1)/6\). The contributions from sizes four and
five at the same node are at most \(kh(k)\), where
\[
 h(k)=\binom{\min(3,k-1)}2/12+\binom{\min(3,k-1)}3/20 .
\]
Alternatively charge a triple to \(u\). At a node of degree
\(k\) there are at most \(3k\) choices counted with their
weights, and also at most \(r-1-k\). Indeed its extra arrival
must be a nonneighbor in this component. Fixing these two
reverse directions determines the source by reversing both
exchanges, and fixes two of its original directions. The
selection rule limits their joint triple weight to one,
even as \(v\) varies.

Use the second accounting on a fraction \(x\) of the triple
weight and the first on the rest. Since degrees sum to twice
the number of edges, \(L(q)/c\) is at most the largest value of
\[
 2h(k)+(1-x)\min(1,(k-1)/3)
     +x\min(1,(r-1-k)/(3k)).
\]
Only \(k=1,2,3,4\) need checking since the expression is
nonincreasing thereafter. Substitution gives the following bounds.

| \(c\) | Maximum \(r\) used | \(x\) | Upper bound |
|---|---|---|---|
| 5 or 6 | 7 | \(9/10\) | \(9/10\) |
| 7 | 8 | \(19/20\) | \(19/20\) |
| at least 8, \(d\le9\) | 9 | \(19/20\) | \(29/30\) |
| at least 8, \(d=10\) | 10 | 1 | \(61/60\) |

Including \(\min(b,c)/c\) gives at most \(11/10\) in a
proper section and \(13/10\) in the chamber. This proves both
claims. In the chamber the multiplier is the common \(\delta\) and the corner
columns are those of the ordinary chamber row of (16).

## A six-chamber with the indicated attachment

Let \(A=B_3\) or \(H_3\) and let \(x\) be the additional wall
completing \(A\) to \(F_4\) or \(H_4\). In the section \(P_A\)
the facet given by \(x\) is perpendicular to every facet it
meets. Indeed a connected spherical diagram cannot strictly
extend \(F_4\) or \(H_4\), so every such further original wall
is perpendicular to the entire four-node diagram. In a product
the factor containing \(x\) must therefore be a segment. Otherwise
\(x\) meets every other facet and gives an isolated node in the
Lannér diagram of that factor. Here the diagrams of the factors
use the **unit normals in the Coxeter section**.

Let \(y\) be the opposite facet of that segment in the section.
Write \(b\) for the negative product of the projected unit normals
of \(x,y\). We have \(b>1\) by disjointness and compactness.
In fact \(b\ge\sqrt2\). To see this, let \(\ell\) denote the
length of an original unit normal projected off \(A\). An
attachment completing the same maximal diagram as \(x\) is
impossible for \(y\), since then the timelike pair \(x,y\)
would be orthogonal to all other factors. Each of those contains
its own timelike direction, contrary to Lorentz signature.

For \(H_3\) the only connected extension is \(H_4\), so \(y\)
is perpendicular to \(A\). Here \(\ell_x^{-2}=6+2\sqrt5\)
by the [terminal inverse diagonal](compact_angular_surplus.md#two-small-gram-calculations).
Thus \(b\ge1/(2\ell_x)>\sqrt2\). For \(B_3\), number the path
from the simple end, with double bond \(2,3\). The inverse
entries at \(11,33,13\) are \(2,3,\sqrt2\).
The attachment of \(x\) at node 3 gives \(\ell_x=1/2\).
If \(y\) is perpendicular to \(A\), then \(b\) is twice the
original negative product. Being greater than one, it is at
least \(\sqrt2\). Otherwise the only remaining connected
extension is \(B_4\) at node 1, with \(\ell_y=1/\sqrt2\).
For original negative product \(u\),
\[
            b=\frac{u+\sqrt2/4}{\ell_x\ell_y}.
\]
The value \(u=0\) gives one and \(u\ge1/2\) gives more than
\(\sqrt2\). The extension possibilities here follow from
the connected spherical diagrams of rank four.

Every other factor must touch \(y\) since no factor touches
\(x\). The [Schur comparison (13)](compact_angular_outer_polygon.md#factors-of-dimension-at-least-three)
at \(y\) gives \(\sum_D d_D(v_D)<4\) for one contacted
node per remaining factor. In particular there are at most
three such factors. They must supply five dimensions.

* A four-simplex has only one possible contact node. At this
  node its residual pivot is below \(-1\), by the
  [five-node calculation](compact_angular_surplus.md#two-small-gram-calculations).
  The pivot at \(y\) after eliminating \(x\) is \(1-b^2\le-1\).
  The single cross entry has magnitude less than one. These
  pivots therefore give two negative directions.
* A tetrahedron cannot coexist with another tetrahedron or a
  triangle by the [factor comparisons](compact_angular_outer_polygon.md#factors-of-dimension-at-least-three).
  One tetrahedron and two segments would cost at least \(2+1+1\).
* The [triangle comparisons](compact_angular_outer_polygon.md#triangle-factors)
  permit at most two triangles. Two triangles and a segment
  require both selected triangle nodes at \(y\) to be weak,
  of diagonal \(4/3\), since \(2+4/3+1>4\). Each triangle
  has at most one weak node. Their mutual bond must have a
  weak end, and its other end must also be weak, since the
  first end already touches \(y\) and \((4/3)(1+2)=4\).
  This gives a nonspherical cycle on three simultaneously
  selectable nodes.

The remaining possibilities have dimension less than five,
which proves the assertion.

## Counting marked vertices in a triple section

Let \(X=P_A\) for \(A=B_3,H_3\), and mark the vertices where
a wall \(x\) completes \(A\) to \(F_4,H_4\), respectively.
Write \(m\) for their number, \(v=f_0(X)\), \(d=\dim X\ge5\).
The completing wall is unique at a mark by maximality. Its
entire facet is marked and meets each neighbor at right angles.
For an unmarked vertex let \(r\) count its marked neighbors.
Then \(\sum r\le m\), since a mark has just one edge leaving
its marked facet.

At each mark count the \(d-1\) corners joining this departing
edge to a direction in the marked facet. Their polygons have
two consecutive right angles, so cannot be triangles. In a
square the two vertices opposite the marked side are unmarked.
Indeed all the other incident walls retained along the
departing edges are perpendicular to \(A+x\). A completion
at either opposite vertex must therefore be the opposite
wall, giving four right angles, which is impossible. Each
such square thus has two counted corners and two unmarked
corners, the latter using one edge to a mark and one to an
unmarked neighbor. There are at most \(\sum r(d-r)\) such
unmarked corners.

Also each pair of edges from an unmarked vertex to marks
gives a long polygon. Equal arriving walls would give a
triangle with two right angles. Distinct completing walls
cannot meet at the fourth vertex of a square. These long
corners are disjoint from those counted at the marks. Hence
\[
 C(X)\ge(d-1)m-\sum\left(r(d-r)-\binom r2\right)
       \ge6m-3v ,
\]
using \(r(d-r)-\binom r2\le(d-4)r+3\) for integral \(r\).
The LP uses \(C(X)\ge3m-3(v-m)\), the lower support form
for marks and the upper support form for unmarked vertices.
For \(d=6,7\) a section with a mark is a nonproduct by the
previous arguments. Eliminating \(v\) using \(11C(X)\ge10v\)
gives \(43C(X)\ge60m\), also true if \(m=0\). We multiply by the same
\(w_A\) throughout each section and sum, using nonnegativity
on every other section.

## Opposite corners across a right-angled facet

This comparison works also in dimension eight. It uses the
following marks on a full component \(T=A+i\) of the vertex.
Indices are those of the [labelled templates](data.py), starting
at zero.

| \(T\) | \(A\) | Allowed \(i\) | \(a_T\) |
|---|---|---|---|
| \(F_4\) | \(B_3\) | 0 and 3 | \(1/2\) |
| \(H_4\) | \(H_3\) | 3 | \(1/2\) |
| \(E_8\) | \(E_7\) | 4 | \(1\) |

The three diagrams \(T\) are maximal among connected spherical
diagrams. For each mark at \(p\) and every exterior direction
\(j\notin T\) charge the corner on \(i,j\) the amount
\[
           b_A=e_A+a_T\delta=e_T-X_i^2+a_T\delta.           \tag{2}
\]
Deleting the wall \(i\) in its component proves the equality.
One may choose any subfamily of the table and any set of
values of the number \(r\) of components retaining the
polygon. Use the same choices throughout each comparison.

This corner is right. So is the other end of the edge
releasing \(j\), since it still contains \(T\). The polygon
cannot be triangular. If it is long, all the marks on this
corner together cost at most the common squared height of
the polygon. Indeed each of the two directions can supply
at most one mark, and if both do then the marks come from
distinct components. Their retained energies add and the
coefficients of \(\delta\) sum to at most one, since no
second marked component fits alongside an \(E_8\).
The available amount is therefore the sum of
\(\mathrm{size\_z}_{5,r,2,0,0}\) over the chosen \(r\)'s.
These are precisely the [long corners between distinct
components](compact_angular_sizes.md).

If the polygon is a quadrilateral then at least one of its
other two corners is nonright, by hyperbolic angle defect.
At such a corner \(p'\) write \(h\) for the release bringing
back \(i\) and \(j'\) for the other release. The marks at the
two original right corners for this side of the square are
identical, including \(A\) and \(r\). Charge at most \(2b_A\)
to a nonright corner, choosing just one when both qualify.
At \(p'\) the directions \(h,j'\) belong to the same connected
component \(U\), since an angle between different components
is right. They need not be adjacent in \(U\). For \(c'\)
components at \(p'\) the grade is
\[
 r=c'-2+\deg_U h+\deg_U j'-\mathbf 1_{h\sim j'}.            \tag{3}
\]
Indeed deleting the two nodes from a tree removes their
incident bonds, counting a common bond only once.

There are two possible positions of \(A\) at \(p'\).

1. **A separate component.** Fix this occurrence of \(A\)
   and another occurrence \(U\). In \(U\) let \(R\) be the
   directions whose release brings in a wall completing
   \(A\) to the indicated \(T\). No pair from \(R\) spans a
   quadrilateral. Equal arrivals give a triangle, and distinct
   arrivals cannot occur together at the fourth vertex, since
   \(T\) admits no connected spherical extension. Thus a
   charged pair has exactly one member of \(R\), which
   determines the orientation and the returning wall.
   The pair specifies the polygon, so its total charge for
   this \(A\) is at most \(2b_A\). For the chosen grades let
   \(k(c',U)\) be the maximum, over all subsets of \(U\), of
   the number of pairs crossing the subset and satisfying
   (3). For all grades this is \(\lfloor |U|^2/4\rfloor\).
   The upper payment is the sum over ordered, distinct
   occurrences of
   \[
     2k(c',U)\big(
       \mathrm{charge}_{c',A,U}+a_T\mathrm{ordinary\_pair}_{c',A,U}
              \big),                                      \tag{4}
   \]
   with the columns already summing over all such occurrences
   for a given type pair. The ordinary pair is stored in
   sorted order and counts ordered distinct occurrences for
   equal types. The charge is the energy of the first one.
2. **A subset of \(U\).** At the neighboring vertex containing
   \(T\), every exterior node is perpendicular to \(A\).
   Only \(h\) was added at \(p'\). Hence \(h\) is the unique
   neighbor of the subset \(A\) outside that subset within \(U\).
   Use every copy of \(A\) in \(U\) with this property.
   For each, count all \(j'\in U-(A\cup\{h\})\) satisfying
   (3), and charge \(2b_A\) per choice. Each choice specifies
   the reverse edge and the polygon, as required. Enclose
   \(e_A\) from above using the upper principal inverse from
   the [walk calculation](compact_angular_walks.py) against
   the existing wall products, and add \(a_T\delta\) per
   occurrence. No such subset with room for \(j'\) occurs
   inside the variable dihedral pool.

These alternatives exhaust the positions, since \(A\) is
connected and only \(h\) can attach to it. For each eligible
mark and each [rank partition](compact_angular_rank_parts.md)
\(L\) of the vertex with \(c=|L|\), remove one copy of
\(|T|\). For each remaining rank \(u\) take the minimum
number of nodes \(j\) with
\[
                      r=c-1+\deg(j)
\]
in the selected grades, over the connected types of rank
\(u\). This formula follows by deleting the tip \(i\) and
the exterior node \(j\). Sum the minima with multiplicity
to obtain \(m_{L,T}\), exactly \(n-|T|\) for all grades.
The required lower payment summed over marks is
\[
      \sum_{L,T,i}m_{L,T}
      \big(\mathrm{energy}_{L,T}-\mathrm{axis}_{L,T,i}
                   +a_T\mathrm{count}_{L,T}\big) .         \tag{5}
\]
These are the existing rank-partition columns. The rows say
that the long-corner budget plus the two upper payments
covers (5). They take each nonempty family from the table,
omitting \(E_8\) when there is no exterior direction, and
use each single grade or the full range \(1\le r\le
\max_T(n-|T|)\), discarding duplicate rows. The calculations
apply before averaging over component labellings. The pooled
dihedral degrees are always one.

## Scope of the control

The eight-dimensional control uses the same exact incenter
as the parent. It computes the walk weights on the face
poset and checks the pair and triple coefficient enclosures
at the observed components. It measures both kinds of
component counts, energy, axes and the long right corners
directly, checks nonright payments on the observed squares
and evaluates every generated dimension-eight row. The
fixture has wall normals of squared length two, so the
unit wall products use a factor of \(1/2\). It also checks
the ordinary nonproduct bound in the chamber and the marked
count \(C\ge6m-3v\) separately on each triple section. Formula (1) is
not asserted in dimension eight. The fixture need not exhibit
every type in the table or verify the higher-dimensional
geometric inputs.
