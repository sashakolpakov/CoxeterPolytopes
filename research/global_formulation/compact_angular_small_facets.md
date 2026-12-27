# Seven-faces and the number of vertices in dimension ten

Use the [ordered polygon and face model](compact_angular_planar.md)
on every compact Coxeter chamber in dimension ten, dimension nine,
and dimension eight as a control. A product below is a seven-face
of type \(\Delta^4\times\Delta^3\). Write \(v(X)\) for the number
of vertices of a polytope \(X\). The proposed bound in dimension ten
is \(v(P)\ge226\). This counts vertices and does not exclude
the chamber. Independent review remains open.

## Why a seven-face cannot be a prism over a four-simplex times a triangle

Suppose the seven-face has type
\(\Delta^4\times\Delta^2\times\Delta^1\). Use \(K\) for its retaining
walls and \(A,B,D\) for the original walls on the three factors, in
order. Their sizes are \(5,3,2\). Any proper subset of each factor's
sides meets simultaneously with \(K\). By the
[ambient missing-set argument](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls)
the set \(A\) is Lannér and we may choose Lannér diagrams
\[
                U=B\cup K',\qquad V=D\cup K'',\qquad K',K''\subseteq K .
\]
In particular \(|K'|\le2\). If \(K'\) is empty, the
[five-node and triangle argument](compact_angular_sections8.md#small-chamber-bounds-used-below)
applies to \(A,B\). It uses only that these are ambient Lannér
diagrams whose proper subsets meet in every combination. Thus
\(|K'|=1\) or \(2\).

Use unit outward normals. The timelike spans of \(A\) and \(U\)
cannot be orthogonal, and the same applies to \(A,V\).
Every wall outside \(A\) in this configuration meets each proper
subset of \(A\). Hence all its bonds to \(A\) use the same node
\(x\in A\), by the [five-node calculation](compact_angular_surplus.md#two-small-gram-calculations).
In the notation there, the maximum inverse diagonal at \(x\) on
proper subsets is \(d_A(x)\ge8/5\), and its pivot on eliminating
\(A-x\) is \(s_A(x)<-1\).

For any \(W\) made up of retainers, at most two members of \(B\)
and at most one member of \(D\), let \(u\) give the cosines from
\(x\) to \(W\), with zeros for perpendicularity. The relevant
Schur complement is
\[
                 u^\top G_W^{-1}u<1/d_A(x)\le5/8.              \tag{1}
\]
Indeed a proper subset attaining \(d_A(x)\) meets \(W\). The inverse
is entrywise nonnegative. We may decrease labels or discard nodes or
bonds in lower bounds on inverse entries, by the nonnegative series
for the inverse of a spherical Gram. Every neighbor of \(x\) in
\(W\) has inverse diagonal strictly below \(5/2\).

### The bond must go through a shared retainer

Suppose \(y\in U\) and \(z\in V\) are **distinct** neighbors of \(x\).
For every subset of \(U\) containing \(y\) and at most two nodes of
\(B\), adjoin \(z\), which belongs to \(K\cup D\). By (1) the inverse
diagonal at \(y\) in that subset is strictly below \(3/2\). Indeed
the contribution at \(z\) costs at least \(1/4\), and that at \(y\)
costs at least a quarter of its diagonal.

Every connected triple has inverse diagonal at least \(3/2\) at
each node, using the simple three-node path. Thus \(y\in B\) and
no connected triple through \(y\) includes a retainer. In particular
the distance from \(y\) to \(K'\) in \(U\) is at least three.
The three members of \(B\) must begin a shortest path
\(y,u_1,u_2,R\) with \(R\in K'\). The first bond is simple since
a label of at least four already gives diagonal at least two in
the pair. A cycle is impossible here. A shorter cycle in \(U\)
would be nonspherical, and a cycle on all four or five nodes puts
a retainer within distance two.

By the [small Gram calculation](compact_angular_surplus.md#two-small-gram-calculations),
a four- or five-node Lannér tree must have a five. For four
nodes the only possibility is the path \(3,5,3\), since the
path \(3,3,5\) is spherical. For five nodes every connected four-node
subset containing a five must be \(H_4\). If both retainers
attach at \(u_2\), the three-arm star there forbids a five on
any of its arms and the remaining bond is simple. Otherwise the
diagram is a path. A five must be terminal, so the labels are
\(3,3,3,5\). These arguments also rule out labels above five
by the connected triple test.

In either path a second neighbor of \(x\) in \(U\) is impossible.
A retainer has a connected triple through it with at most two
members of \(B\), so it cannot satisfy the preceding \(3/2\)
test if \(z\) is distinct from it. If \(z\) itself is a retainer
on this path, it lies on an \(H_3\) using at most two members
of \(B\). Its diagonal exceeds \(5/2\) by the same small Gram
calculation. A second neighbor in \(B\) would give three neighbors
in one allowed \(W\), already costing \(3/4\).
The sole bond \(xy\) to \(U\) is simple since a double or larger
bond and the bond to \(z\) also cost at least \(3/4\).

For \(3,5,3\) elimination from the other end gives
\(s_U(y)=1-3/(4(3-\phi^2))<-1/2\), where \(\phi=(1+\sqrt5)/2\).
For \(3,3,3,5\) the five-node calculation gives \(s_U(y)=-\phi\).
Eliminating \(A-x,U-y\) now leaves two negative pivots with
product greater than \(1/2\) and cross entry \(-1/2\), a negative
definite plane. This contradicts Lorentz signature.

Consequently there is exactly one neighbor \(z\) of \(x\) in
\(U\cup V\), and \(z\in K'\cap K''\).

### The shared retainer cannot complete the two missing sets

If \(U\) has four nodes then \(K'=\{z\}\), and every proper subset
of \(U\) containing \(z\) is allowed in (1). The
[four-node calculation](compact_angular_surplus.md#two-small-gram-calculations)
gives \(d_U(z)\ge2\) and the only case below \(5/2\) is the
four-cycle with one double bond and \(z\) off that bond.
Then \(s_U(z)=1-(5+2\sqrt2)/4<-1/2\), and \(xz\) must be simple
by (1). Again the two pivots give a negative definite plane.

For five nodes write \(K'=\{z,R\}\). The
[forced path proof](compact_angular_four_three.md#the-forced-path)
applies with its contacted node \(y=z\) and other node \(R\).
To check its hypotheses, a diagonal of at least \(5/2\) at \(z\)
is forbidden on every deletion of a member of \(B\) by (1).
These are exactly the single deletions other than \(z,R\).
Every triple through \(z\) is allowed as well. The pivot
\(s_U(z)<-1\) is impossible by the two-pivot test, since \(xz\)
is the only bond to \(A\) and its cosine is less than one.
Thus \(d_U(z)\ge4\) by the five-node calculation.

For clarity, on the five-cycle with a single double bond the
endpoints of that bond already fail on a centered triple. A node
adjacent to such an endpoint off the bond has two different
bad deletions, by the \(F_4,B_4\) diagonals in the forced path
proof. Only one deletion, that of \(R\), is unavailable. The
opposite node fails the pivot test. With a five, a node at
distance at most one from the bond fails the \(H_3\) test.
Distance three gives a path ending with a last-triple violation
or with \(s_U(z)=-\phi\). At distance two the \(H_4\) through
\(z\) must omit \(R\). If \(R\) attaches to any of its first
three nodes, deleting \(z\) leaves an \(H_4\) and gives
\(s_U(z)<-1\). This leaves the path \(5,3,3,3\), in which
\(z,R\) are the fourth and fifth nodes. The final bond is
simple by the centered triple bound at \(z\).

Delete the first node, a member of \(B\). The remaining \(A_4\)
has diagonal \(12/5\) at \(z\). Adding one wall of \(D\) or of
\(K\setminus K'\) is allowed in (1). If it attaches at \(R\),
the simple five-node path has diagonal three at \(z\). If it
attaches at \(z\), a three-arm star gives diagonal four there.
Thus neither \(R\) nor \(z\) touches any such wall. This makes
it impossible for the connected diagram \(V\) to contain \(z\)
and the two members of \(D\). The prism is excluded.

## Counts in seven and eight dimensions

Use the [face-vector inequalities](compact_angular_sections8.md#vertex-lower-bounds-in-dimensions-six-through-eight)
and the following elementary fact. If two disjoint facets cover
the vertices of a simple polytope, its face lattice is the prism
over either facet. Every vertex in one facet has one edge to
the other and conversely. The matched endpoints retain the same
other walls, giving the prism incidence matrix.

For a seven-face with at least ten facets the cited argument gives
at least 36 vertices for eleven or more facets and at least 34 for
ten pairwise meeting facets. Otherwise two disjoint facets each
have eight sides, hence type \(\Delta^4\times\Delta^2\) or
\(\Delta^3\times\Delta^3\), with 15 or 16 vertices. The only
possibility below 32 is 30 by parity of the vertex count. It
would be the excluded prism.

For an eight-face with at least twelve facets the
[disjoint-facet count](compact_angular_sections8.md#how-disjoint-facets-constrain-the-next-two-dimensions)
already gives 64 vertices if all facets meet pairwise. With a
disjoint pair and no product we now have \(32+32\).
If a product \(A\) occurs, choose two nonproducts \(B,C\)
disjoint from \(A\), as in the cited count. Write
\(x=20,\ y=v(B),\ z=v(C),\ w=v(B\cap C)\), using zero for
the empty face. Let \(t\) count vertices outside the three.
The cited argument gives at most one outside vertex receiving
two or more edges from \(A\), and it receives at most four.

### Facet sizes in a seven-face with 32 vertices

We first check that a seven-face \(Y\) of size 32 has no facet
of size 21 or 22. It has ten facets and a disjoint pair \(D,E\)
of sizes 15 or 16 as above. The eight remaining labels occur
as side walls on both. If both sizes are 16 the prism description
gives only sizes 16 and 24. Otherwise one or two vertices lie
outside the pair.

At any such vertex the degree in \(Y\) is seven. At most three
edges can enter a size-15 member. Indeed two force seven of
its eight side labels, the union of two different retained
six-tuples. Of the two blocks of sizes five and three, one
is fully present. It must be the triple by the five-wall rule,
and the releases are in this triple. For a member of size 16
the analogous bound is four, with the releases in a full block
of four. Thus the degree is exhausted by \(3+4\) for one outside
vertex and \(3+3+1\) for two. The full blocks are disjoint since
the corresponding edges release different labels.

A facet \(W\) distinct from \(D,E\) meets a size-16 member
in 12 vertices. It meets a size-15 member in 12 or 10,
with 10 precisely for a label of its triple. At most one of the
two contributions can be 10. When this happens all the outside
vertices lie on \(W\), since they carry the triple. Thus
\(v(W)\ge23\). Equality requires sizes 15 and 16 and a label in
the triple of the size-15 member.

### A product facet in an eight-face

Return to \(A,B,C\) in the eight-face. Suppose \(v\le63\).
The union bound \(v\ge20+32+32/5+t\) gives \(t\le4\).
Let \(m\) count edges between the outside set and \(A\), and
let \(l\) count edges inside the outside set. Thus
\(m\le t+3\), \(2l\le t(t-1)\). No edge from the outside
can enter \(B\cap C\), since it acquires only one wall. Each
vertex on exactly one of \(B,C\) has one edge leaving that
facet, usable only once. Consequently
\[
 20-m+8t-m-2l\le y+z-2w,\qquad
 2v\ge60+y+z+9t-t^2-6.
\]
For \(2\le t\le4\) this is impossible. For \(t=1\) it requires
\(y=z=32\), \(v=63\) and \(w=22\), already excluded.
For \(t=0\) take \(m=l=0\) to get \(2v\ge60+y+z\). Sizes
\(32,32\) would give \(w=21\) or 22. Only \(y=32,z=34,w=23\)
remains, after interchanging \(B,C\).

Write \(Y=B, Z=C, W=Y\cap Z\). There are 20 vertices on
exactly one of \(Y,Z\), so the edges leaving \(A\) match them
bijectively to its vertices. Each facet of \(Y\) other than
\(W\) contains a vertex off \(W\), hence its label is retained
along one of these edges to \(A\). The same is true in \(Z\).
Each has at least ten sides. Thus both use exactly the nine
labels of the sides of \(A\) and the label for their common facet.

In \(Y\) take the disjoint \(D,E\) above, of sizes 15 and 16.
The sole outside vertex releases a triple \(T\) toward \(D\)
and a four-set \(Q\) toward \(E\). Denote the eighth label
by \(h\). The label of \(W\) belongs to \(T\). The two blocks
on \(D\) are \(T,Q\cup\{h\}\), and those on \(E\) are
\(Q,T\cup\{h\}\). On the nine common labels, the vertices of
\(Y\) off \(W\) omit exactly the pairs
\[
    \{E,i\}\quad(i\in Q\cup\{h\}),\qquad \{D,i\}\quad(i\in Q).
\]
The vertices in \(A\) omit one label from each of its blocks of
sizes five and four. The matching forces \(Q\cup\{h\}\) to be
the block of five, since all five can be omitted with \(E\).
It follows that \(\{D,h\}\) occurs on the \(Z\) side of the
matching. In \(W\) there are five vertices omitting
\(\{D,h,i\}\), one for each \(i\in Q\cup\{E\}\). Four come
from \(E\) and the fifth is the outside vertex in \(Y\).
Each shares six facets in \(Z\) with the vertex omitting
\(\{D,h\}\) off \(W\), so each is adjacent to it by simplicity.
Five edges entering \(W\) contradict the simplex group bound.
This proves **64 vertices for every eight-face with at least
twelve sides**.

## Nine dimensions

A nine-face has at least thirteen facets. With no disjoint pair
all of them have at least twelve sides. Summing their vertex
counts gives \(9v\ge13\cdot64\), so \(v\ge94\). With a disjoint
pair use the earlier bound 120 for a
[general nine-face](compact_angular_sections8.md#how-disjoint-facets-constrain-the-next-two-dimensions).

## The whole ten-chamber

By the [whole-chamber bounds](compact_angular_disjoint_child.md#the-whole-chamber-and-the-two-published-inputs),
there are at least sixteen facets and at least two disjoint pairs.
In the graph on the facets joining disjoint pairs, a node for a
facet with thirteen sides has degree at least two. Call it small.
All other nodes have at least fourteen sides and therefore at
least 108 vertices by the [nine-face bound](compact_angular_sections8.md#how-disjoint-facets-constrain-the-next-two-dimensions).

If any component is a single edge, its ends both meet the two
members of a second disjoint pair. This gives disjoint facets
in each end, so each has at least 120 vertices and their union
has at least 240.

Otherwise any nonisolated node occurs on a path of two edges.
For the middle facet of size \(x\) and the ends of sizes \(y,z\),
use the [edge inequality](compact_angular_min_vertices.md#an-eight-face-without-product-facets)
with \(c=4\). This case of the inequality only uses simplicity and
the bound of four on simplex groups. We get
\[
                 4v(P)\ge5x+11(y+z)/5.
\]
Every term comes from a facet with at least 94 vertices. If one
facet has at least 108, the right side is at least
\(5\cdot94+11(108+94)/5>900\), proving \(v(P)\ge226\).

There remains the case that every nonisolated node is small.
On these nodes meeting is transitive. Indeed the two intersections
with a common neighbor in the meeting graph are facets of a
nine-face with thirteen sides. They intersect by the
[zero disjoint-pair bound at surplus four](compact_angular_disjoint_child.md#consequences-for-the-existing-counts).
The disjointness graph is therefore complete multipartite.
Three classes already give 282 vertices. For two classes each
has at least two members by the degree bound.

Choose two facets in one class with sizes \(x\le y\). Their union
has size at least \(y+x/5\), so at least 113 since \(x\ge94\).
The two unions are disjoint, giving the claimed 226.

## Joint lift and rows

The [rows](compact_angular_small_facets.py) use the same ordinary
counts and [support weights](compact_angular_weighted.md) as
the parent. Use 32 vertices on seven-faces of surplus three,
64 on eight-faces of surplus at least four and 94 on nine-faces
of surplus four. For the whole ten-chamber use 226. Multiply
each comparison by the common weight of its supporting face
and add within each surplus class. The vertex sum in dimension
\(d\) is \(\sum_j(d+1-2j)G_j\) on the stored sums of \(g\)-entries.
On eight-faces of surplus at least five retain the stronger 72
from the [disjoint-facet argument](compact_angular_min_vertices.md)
when there is no product. No marginal equality is multiplied by
a new measurement.

For the simultaneous extension of the ten-dimensional model
start from its full polygon and face data. Use the same incenter,
the same wall normals, the same edge intervals and the same
actual flags throughout. Keep all 26 feature prices free, the
complete finite component types and the same tag assignment on
each dihedral label across all observations. No extra assumption
on facet count, label size, distance or rank is required. In order,
add the observations in the following proofs.

* The [facet partitions](compact_angular_flag_groups.md),
  [polygon types](compact_angular_polygon_types.md) and
  [volume comparisons](compact_angular_flag_volume.md) apply
  to the same incidences.
* The [edge intervals](compact_angular_speed_bins.md),
  [incenter moments](compact_inradius_moments.md),
  [face moments](compact_angular_face_moments.md),
  [walk capacities](compact_angular_walk_capacity.md) and
  [corner simplexes](compact_angular_ears.md) use that one metric.
* The [rank-eight transfer](compact_angular_mark_transfer.md),
  [projected areas](compact_angular_cross_turns.md),
  [disjoint-facet counts](compact_angular_min_vertices.md) and
  [turn comparisons](compact_angular_jensen.md) hold pointwise
  or after their specified sums.
* The [assignment of active ridges](compact_angular_active_loads.md)
  uses one graph on these same walls. The vertex and incenter
  comparisons use the very same assignment, including all
  developed tree components.

Each family keeps the lift of the earlier ones. Ordering the rows
by module and sorting the variable names by frequency only changes
indices. The retained eight-dimensional chamber tests the seven-face
comparison with actual incidences. Its single eight-face is a mark,
so the unmarked and higher-dimensional cases require the proofs above.
