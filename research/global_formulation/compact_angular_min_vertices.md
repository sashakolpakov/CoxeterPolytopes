# Counting edges between two disjoint facets

For a compact Coxeter nine-chamber with \(m\) facets the proposed
bounds are
\[
 f_0\ge130\quad(m=14),\qquad f_0\ge144\quad(m\ge15).
\]
Use the [whole-chamber inputs](compact_angular_disjoint_child.md#the-whole-chamber-and-the-two-published-inputs)
that \(m\ge14\) and there are at least two disjoint pairs.
The proof uses the [previous section bounds](compact_angular_sections8.md#how-disjoint-facets-constrain-the-next-two-dimensions).
It applies the Coxeter condition only to original walls and to
chambers obtained by the proved development. Independent review
of the geometric inputs and this argument remains open.

Write \(v(X)\) for the number of vertices. Call a seven-face
\(\Delta^4\times\Delta^3\) a product in this note. An eight-face
with eleven facets is a mark. In a simple polytope, when two disjoint
facets cover all vertices, the polytope is combinatorially a prism
over either facet. Indeed the edges leaving one facet match its
vertices bijectively with those of the other, preserving all the
other incident walls. This gives the prism incidence matrix.

## An eight-face without product facets

Let \(F\) be such an eight-face with at least twelve sides, in
ambient dimension eight, nine or ten. Every facet has at least
ten sides and hence at least 30 vertices by the
[face-vector bounds](compact_angular_sections8.md#vertex-lower-bounds-in-dimensions-six-through-eight).
A seven-face with eleven or more sides has at least 36 vertices.
With ten sides and no disjoint pair it has at least 34. Otherwise
each of a disjoint pair has eight sides and is a product of
simplices of dimensions four and two, or three and three.
Thus a seven-face of size 30 is a prism
\(\Delta^4\times\Delta^2\times\Delta^1\). Every seven-face has
even size by the degree sum.

If \(Y\) is a facet of size 30, an outside vertex of \(F\) has at
most **three** edges entering \(Y\). Indeed two such edges force
all eight walls at the vertex in \(F\) to be side walls of \(Y\),
as each retains seven and the two subsets differ. The ten side
walls of \(Y\) split into blocks of sizes five, three and two.
A vertex of \(Y\) omits one from each. The two labels already
omitted at the outside vertex therefore belong to different blocks.
Each edge entering \(Y\) releases a member of the one full block.
That block cannot have size five by the
[ambient missing-set rule](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).

Suppose \(X\) is disjoint from two facets \(Y,Z\). Put
\(x=v(X), y=v(Y), z=v(Z), w=v(Y\cap Z)\) and let \(t\) count the
vertices outside their union. The [edge count](compact_angular_sections8.md#how-disjoint-facets-constrain-the-next-two-dimensions)
gives
\[
 x\le y+z-2w+ct,\quad v(F)=x+y+z-w+t,
 \quad w\le 2(y+z)/5 .
\]
Here \(c=3\) for \(x=30\) and otherwise \(c=4\) by the
[simplex group bound](compact_angular_groups.md#partition-the-directions).
In the first case \(3v(F)\ge4x+8(y+z)/5\ge216\).
In the second \(4v(F)\ge5x+11(y+z)/5\ge292\) since \(x\ge32\).

Consequently **thirteen or more sides give at least 72 vertices**.
Indeed if the graph of disjoint pairs is a nonempty matching,
the ends of a pair each have at least eleven sides. With no
disjoint pair, \(g_2\ge10\) suffices in the vertex formula.
With twelve sides and no disjoint pair, \(g_2=6\) gives at least 64.

### The case of twelve sides

Suppose \(v(F)\le63\) and take a disjoint pair \(Y,Z\). We can
assume \(v(Y)=30\) by parity. At most three vertices lie outside
the pair. One is impossible since at most \(3+4\) edges can go
from it to the pair. With two, \(Z\) also has size 30, and each
outside vertex has degree at most \(3+3+1\).

With three, both facets have size 30, and each outside vertex
has three edges to each facet and two to the other outside
vertices. The ten other sides meet both facets since each meets
ten sides. Their blocks of size three must be disjoint. They
give the two disjoint sets of releasing directions at an outside
vertex. The triple of \(Z\) contains at most one interval label
of \(Y\), since the full triple of \(Z\) is present at that
vertex, whereas one interval label of \(Y\) is missing.

A direct edge from \(Y\) to \(Z\) keeps all seven side labels.
Its endpoint in \(Y\) therefore omits exactly one label from
the triple of \(Z\). If these three labels belong to the block
of five of \(Y\), only \(3\cdot3\cdot2=18\) endpoints are
possible. If one is an interval label, exactly one of the two
choices of omitted interval label works for each choice on the
other blocks, giving \(5\cdot3=15\). But at least \(30-9=21\)
edges must cross directly.

Only the prism with 60 vertices remains. It has type
\(\Delta^4\times\Delta^2\times\Delta^1\times\Delta^1\).
The next argument excludes it in ambient dimension nine.
As an eight-dimensional chamber it is already excluded by the
[five-node and triangle argument](compact_angular_sections8.md#small-chamber-bounds-used-below).
We keep 60 in ambient dimension ten.

## The 60-vertex prism with one retaining wall

Let \(R\) be its retaining wall and let \(A,B\) be the side
blocks of size five and three. The first is an ambient Lannér
diagram. The second cannot itself be Lannér by the same
five-node and triangle argument. Hence \(U=B\cup\{R\}\) is
Lannér. Each wall among \(U\) and the two interval pairs meets
every proper subset of \(A\). The two indefinite spans of
\(A,U\) cannot be orthogonal. By the
[five-node calculation](compact_angular_surplus.md#two-small-gram-calculations)
all contacts with \(A\) use one node \(x\), with
\(d_A(x)\ge8/5\) and \(s_A(x)<-1\).
For \(W\) consisting of \(R\), at most two members of \(B\)
and at most one from each interval, every proper subset of \(A\)
meets \(W\). Taking the Schur complement at a subset attaining
\(d_A(x)\) gives
\[
 u^\top G_W^{-1}u <1/d_A(x)\le5/8,\qquad u_i=-x\cdot i .
\]
All normals are outward unit normals. We can drop nodes and
bonds for lower bounds on the inverse entries by the nonnegative
series for the inverse of a spherical Gram.

Suppose one of the two interval pairs, say \(D\), is disjoint
in the ambient chamber. Its indefinite span forces a neighbor of
\(x\) in \(D\). This contact costs at least \(1/4\) in the
displayed inequality. There can only be one
neighbor \(y\) in \(U\), since two would fit with that member
of \(D\) in one allowed \(W\). The bond \(xy\) is simple since
a larger label would cost at least \(1/2\). On every triple
through \(y\) containing \(R\), the inverse diagonal at \(y\)
must be below \(3/2\), using the inequality with that same member of \(D\).
No such triple is connected, by the simple three-node path.
Thus \(U\) is a path from \(y\) to \(R\), with simple first
bond by the same diagonal test on the first pair.

Its labels must be \(3,5,3\). Indeed a four-node Lannér tree
has a five by the [small Gram calculations](compact_angular_surplus.md#two-small-gram-calculations).
Larger labels are excluded by sphericity of the triples. A
terminal five at \(R\) forces the middle label to be three,
giving spherical \(H_4\). A middle five forces the other two
labels to be three. Writing \(\phi=(1+\sqrt5)/2\) and eliminating
from the far end gives
\[
                  s_U(y)=1-\frac{3}{4(3-\phi^2)}<-1/2.
\]
Eliminating \(A-x,U-y\) leaves a negative definite plane,
since the pivots have product greater than \(1/2\) and the
only cross entry is \(-1/2\). This is impossible.

If the eight-face has **neither** interval pair disjoint in
the chamber, \(R\) touches a node from each interval because
it completes each missing pair to a Lannér triple. It also
touches a member of \(B\) by connectedness of \(U\). These
three neighbors occur together with \(R\) in a meeting set.
All three bonds must be simple, since the sum of their squared
cosines must be less than one. There can be no second neighbor
in \(B\), by the same test on a four-arm star. Write \(b\) for
the unique neighbor there. The triple on \(R\) and the two
interval neighbors gives inverse diagonal at least two at
\(R\). Adjoining \(b\) gives diagonal at least two at \(b\).
Any further member of \(B\) meets all four of these walls
simultaneously, so every bond from \(b\) into \(B\) is simple.
Since \(R\) is a leaf, \(U\) is now either the simple fork or
a path \(3,3,j\), \(j\le5\), all spherical. Thus the eight-face
is impossible without needing a five-node analysis of \(U\).

## The whole nine-chamber

If there is a mark \(F\), the three walls
\(c_Q,c_P,c_{P'}\) in the
[nine-dimensional parent argument](compact_angular_disjoint_child.md#why-sixteen-does-not-suffice)
are pairwise disjoint and all disjoint from \(F\). Each of these
four facets has at least 41 vertices, giving at least 164.

If there is a product and no mark, take its
[distinguished eight-face](compact_angular_product_counts.md#the-extra-vertex-and-the-marks)
\(Y\), with outward unit normal \(e\). Its two
[selected vertices](compact_angular_mark_transfer.md#adding-the-unpaired-seven-dimensional-products)
\(q,p\) have distance cosine \(t=\phi^6\). At each \(X=q,p\)
the eight side normals there are perpendicular to \(e\) and form
two \(H_4\)'s or an \(E_8\). Follow the edge releasing \(e\).
The opposite wall \(c_X\) is perpendicular to the eight normals
because neither component has a connected spherical extension.
It lies in the plane of \(X,e\). The signs at \(X\) and on \(e\)
and unit norm give
\[
              c_X=\kappa_X X-\sqrt{1+\kappa_X^2}\,e,\qquad \kappa_X>0.
\]
The omitted side wall of contact \(\sqrt\phi\) at \(X\) is
perpendicular to \(e\), so its contact with \(c_X\) is
\(\kappa_X\sqrt\phi\ge1/2\). This uses the ambient Coxeter gap
and positivity of the contact. Thus \(c_X\) is disjoint from
\(Y\), and
\[
 c_q\cdot c_p\le\kappa_q\kappa_p(1+4\phi-t)
             \le(1+4\phi-t)/(4\phi)=-\phi .
\]
The three distinct disjoint facets give at least \(3\cdot60=180\)
vertices by the earlier bound for unmarked eight-faces.

We may now assume that there are no products and hence no marks.
Each facet has at least 64 vertices. A facet disjoint from two
others already gives \(4v(P)\ge5x+11(y+z)/5\) by the same
edge count with \(c=4\), so \(v(P)>144\). Otherwise the graph of
disjoint pairs is a matching. The ends of a pair each have
\(m-2\) sides, giving \(2\cdot72\) when \(m\ge15\).

For \(m=14\) we get \(v(P)\ge128\). Equality would make the
chamber a prism over an eight-face \(F\) of size 64. A second
disjoint pair gives disjoint facets of \(F\). Neither can have
size 30, since its product with the prism interval would be
the forbidden 60-vertex facet. Both must therefore have size
32, and \(P=\Delta^1\times\Delta^1\times T\) combinatorially.
Here \(T\) has ten sides and 32 vertices. It has a disjoint pair
as the pairwise meeting bound is 34. Both members have eight
sides and neither can be \(\Delta^4\times\Delta^2\) by the
same 60-vertex exclusion, using both intervals. Hence both
are \(\Delta^3\times\Delta^3\), with 16 vertices apiece.
The prism conclusion for \(T\) now contradicts the
[whole-chamber exclusion of two three-simplex factors](compact_angular_surplus.md#the-incompatible-pairs).
The degree sum in dimension nine gives the claimed 130.

## Linear comparisons

The [generator](compact_angular_min_vertices.py) uses the parent
[ordinary and weighted counts](compact_angular_weighted.md) on
every chamber in dimensions nine and ten, with dimension eight
as a control. It keeps the common normalization, all previous
measurements, all labels and the 26 free potentials. It can be
combined with the [polygon comparisons](compact_angular_jensen.md).
Use each supporting \(m\)-face with its own nonnegative walk
weight, including the empty support for the ordinary count.
For every eight-face of that support write \(b\) for its number
of sides minus eight, pooling \(b\ge8\). The only new coordinate
per class and support dimension is the count \(A_{m,b}\) of
eight-faces containing a product, with that same weight.

Write \(G_j\) for the sums of \(g_j\) on a class. For \(b\ge4\),
\(0\le A_{m,b}\le G_0\). On each eight-face the number \(N\) of
product facets is at most \(b-3\) and at most twice the number of
disjoint pairs divided by \(b\), by the
[product count](compact_angular_product_counts.md#eight-dimensional-parents).
In one supporting dimension the total of \(N\) off the marks is
\(J=(m-7)P_m-2L_m\), since each product has \(m-7\)
eight-dimensional parents in its support and each mark contains two.
Consequently
\[
 \sum_b A_{m,b}\le J\le
 \sum_{b=4}^7(b-3)A_{m,b}+G_{1,\ge8}-3G_{0,\ge8}+A_{m,\ge8}.
\]
The last summand bounds \(N\) by \(b-4+\mathbf1_{N>0}\).
In each exact class \((b-2)A_{m,b}\) also bounds from below
the sum of disjoint pairs there, in the sense that each face
with a product has at least \(b-2\) such pairs, the degree of
one product. Thus
\(\binom b2 G_0-G_2\ge(b-2)A_{m,b}\).

Use \(V=\sum_{j=0}^4(9-2j)G_j\) for the vertex sum of the
class. With \(h=72\) for \(b\ge5\), and \(h=64\) for \(b=4\)
in ambient dimension eight or nine, impose
\[
 V\ge hG_0-(h-60)A_{m,b}.
\]
In dimension ten at \(b=4\) keep the parent 60. On nine-faces of
surplus at least six use 120. A disjoint pair gives this by
the section bound, and otherwise \(g_2\ge15\) already suffices.
For the whole nine-chamber use 130 on surplus five and 144
on every larger class. In dimension ten use 130 also for the
[developed tree chambers](compact_angular_sections8.md#a-vertex-count-for-the-same-trees).
All these counts are on the same polytope before summation.
No aggregate identity is multiplied by another variable.

The eight-dimensional control has a single marked eight-face and
two products, hence no unmarked parent. This tests the zero class
and the subtraction of the two marked incidences. It cannot test
the nonempty new classes or the nine-dimensional lower bound.
