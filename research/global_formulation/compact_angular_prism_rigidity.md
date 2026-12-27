# A seven-dimensional prism determines an eight-dimensional chamber

**Proposed lemma, pending independent review.** Let \(P\) be a compact
hyperbolic Coxeter chamber of dimension \(n=8,9,10\). Call an eight-face
with eleven facets a *mark*, as in the
[eight-face argument](compact_angular_disjoint_child.md#the-eight-face).
In this note a *prism* means a seven-face with face lattice
\(\Delta^1\times\Delta^3\times\Delta^3\).

Every prism is a facet of a unique mark. Conversely each mark contains
exactly one prism. Distinct prisms are disjoint. In particular a compact
Coxeter eight-chamber with even one such facet is the eleven-wall
Bugaenko chamber. The assertion makes no assumption about whether a
general proper face is Coxeter.

## Two sets of four walls

Let \(K\) be the \(n-7\) original walls retaining the prism. Write
\(D=\{a,b\},U,V\) for the original side walls of its three factors,
of sizes two, four and four. Any proper subsets of all three factors
meet simultaneously with all of \(K\). All Gram matrices use the
original outward unit normals. We use the
[ambient intersection test and Lannér bound](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).
A set of meeting walls has positive definite Gram and conversely.
A minimal empty intersection is indefinite with every proper subset
spherical and has at most five walls.

Choose minimal empty sets in \(K\cup U\) and \(K\cup V\).
They have the form \(B=U\) or \(U\cup\{y\}\), and \(C=V\) or
\(V\cup\{z\}\), where \(y,z\) belong to \(K\). Indeed omitting
any member of the relevant four-set forces a meeting. Also choose
a minimal empty set \(D'\subseteq K\cup D\). It contains both ends
of the prism. Each minimal empty set is connected, since an indefinite
orthogonal sum has an indefinite summand.

We first prove that \(B,C\) have a common retainer. The argument
uses the same small diagrams as the
[two tetrahedra calculation](compact_angular_eleven.md#three-simplex-factors).
Here \(D\) has only two members, so one cannot assume that a neighbor
in \(D'\) can be retained together with either member of \(D\).

### Inverse diagonals on allowed deletions

For a node \(i\) of \(B\), let \(\delta_B(i)\) be the largest inverse
diagonal at \(i\) after deleting one **ordinary** member of \(U\)
other than \(i\). Define \(\delta_C\) similarly. Write \(s_B(i)\)
for the pivot at \(i\) after eliminating the entire complement of
\(i\) in \(B\). The inverse diagonals on spherical subdiagrams can
only decrease on deleting bonds or nodes. This follows by expanding
\((I-A)^{-1}\) in powers of the nonnegative cosine matrix \(A\).

If \(B,C\) are disjoint and a bond of cosine \(\mu\) joins \(i,j\)
in them, the two maximizing deletions can be used together. Keep
only that cross bond. The Schur complement gives
\[
                 \mu^2\delta_B(i)\delta_C(j)<1.                 \tag{1}
\]
Every cross cosine here is at least \(1/2\) and less than one.
With a single cross bond the two remaining pivots after eliminating
all other nodes are \(s_B(i),s_C(j)\), with cross entry \(-\mu\).
They cannot form a negative definite plane in a Lorentz space.

We record the needed bounds. For the diagrams and pivots we use the
[small Gram calculations](compact_angular_surplus.md#two-small-gram-calculations)
and the [five-node shapes](compact_angular_eleven.md#diagram-tests).
Write \(\phi=(1+\sqrt5)/2\).

* On four nodes \(\delta\ge2\). A value below \(8/3\) requires a
  four-cycle with a single double bond, at one of the two nodes off
  that bond. The two nodes are adjacent and their pivots are
  \(-(1+2\sqrt2)/4\). Indeed an endpoint of a double on a cycle
  has diagonal at least four on its centered triple. In the cases
  with a five, each node is in an \(H_3\), or is the far tip of
  \(5,3,m\) with \(m\ge4\) and has diagonal at least three on the
  last triple. The minimum \(H_3\) diagonal is \((5+\sqrt5)/2\).
* On five nodes \(\delta\ge3/2\) since one can keep a connected
  triple through any specified node and omit an ordinary node.
  On the five-cycle with one double only the opposite node can
  have \(\delta<8/3\). Its centered triple gives at least two
  and its pivot is \(-1-\sqrt2\). Indeed the endpoints of the
  double fail on their centered triples. Number the cycle with
  the double at \(1,2\). At 3, deleting either 4 or 5 gives
  diagonal four on \(F_4\) or \(B_4\), respectively. At least
  one deletion is ordinary. Reflect for node 5.
* The five-node trees are the path \(5,3,3,m\), \(m=3,4,5\),
  and the fork made by adding a second simple leaf at node 3 of
  \(H_4\), numbered from the five. The first three nodes fail
  the \(8/3\) test on \(H_3\). In a path the far tip can qualify
  only for \(m=3\), by the last triple. Its pivot is \(-\phi\).
  Node 4 can qualify only if the fifth node is the retainer,
  since otherwise one can keep \(H_4\). The centered triple then
  forces \(m=3\), and deleting 1 gives diagonal \(12/5\) at 4.
  In a fork either simple leaf can qualify only when the other
  is the retainer, and its pivot is below \(-1\), since its
  neighbor has inverse diagonal \(16\phi^2-4\) on the other
  \(H_4\). Its centered path with nodes 3 and the other leaf
  alone would give only \(3/2\) at that leaf. Keeping node 2
  as well gives \(D_4\) and diagonal two there.

It follows that on either diagram the nodes with \(\delta<8/3\)
number at most two, adjacent when there are two. A value below two
is possible only at the far simple tip of \(5,3,3,3\).

### Why distinct extensions are impossible

Suppose \(B,C\) are disjoint. Their timelike spans cannot be
orthogonal. If both have four nodes, (1) already forbids a bond.
Otherwise (1) requires \(\delta<8/3\) at each endpoint. Two
cross bonds would form a triangle or a four-cycle on a meeting
set by adjacency of the qualifying nodes. Such a cycle is
nonspherical by testing on the all-ones vector. Thus the bond
is unique.

For one four-set and one five-set, the five-node endpoint has
\(\delta<2\), hence is the far simple tip. The bond is simple
by (1), and the two negative pivots have product
\(\phi(1+2\sqrt2)/4>1/4\), impossible. For two five-sets both
pivots cannot be below \(-1\). Up to exchange, the first diagram
is therefore the path
\[
              u_1\ \overset{5}{-}\ u_2-u_3-u_4-y
\]
with cross endpoint \(u_4\). Its partner \(w\) in \(C\) has
\(\delta_C(w)<5/3\) and is the far simple tip of another
\(5,3,3,3\) path. The cross bond is simple by (1).

Take \(t\) in \(D\) or in \(K\setminus\{y,z\}\). It cannot
touch any member of \(B\) by a bond.

* On the triple \(u_1,u_2,u_3\), the first two inverse diagonals
  are \(3/(3-\phi^2)\) and \(4/(3-\phi^2)\), both above four.
  On \(\{u_2,u_3,u_4,y,w\}\) the diagram is \(D_5\) with
  inverse diagonal four at \(u_3\). Indeed the central inverse
  diagonal is six and the first node of its length-two arm
  gives \(4/3+6(2/3)^2=4\). Each test set meets with \(t\),
  even if \(w\) is the retainer \(z\).
* A further neighbor of \(u_4\) would cost at least
  \((12/5)(3/2+1)/4>1\) using \(B-u_1\), an allowed connected
  triple through \(w\) in \(C\), and \(t\). A neighbor of \(y\)
  raises the diagonal at \(u_4\) to at least three on the
  resulting five-node path. This is too large against the
  same triple since \(3(3/2)/4>1\).

If \(w=z\), then \(z\) cannot touch \(t\) either. Keeping an
allowed connected triple through \(w\) and adjoining \(t\)
gives diagonal at least \(1/(1-1/3-1/4)=12/5\) at \(w\).
This violates (1) against \(B-u_1\) by the same Schur test.
The retainer \(y\) is isolated in \(K\cup D\) by uniqueness
of the cross bond, and so is \(z\) if \(w=z\). Thus \(D'\)
omits those isolated retainers. All of \(B\) is orthogonal
to \(D'\), contradicting their two timelike spans.

We have proved \(B=U\cup\{h\}, C=V\cup\{h\}\) for a common
retainer \(h\).

## The common retainer

On each side the largest inverse diagonal at \(h\) on proper
subsets is at least \(8/5\). Every single deletion retaining
\(h\) is now ordinary. Its maximum gives a contribution of
at least \(3/8\) to the subtraction from the unit pivot at
\(h\). Both maximizing subsets are allowed simultaneously.
Consequently neither maximum can reach four, since
\(3/4+3/8>1\). No member of \(D\cup(K\setminus\{h\})\)
can touch \(h\), since \(3/8+3/8+1/4=1\). These estimates
remain valid on dropping all other cross bonds.

By the five-node calculation each of \(U,V\) is now either

* a path \(H_4\) with \(h\) joined simply to node 4, or
* a path \(F_4\) with \(h\) joined simply to both ends.

For either side a bond to a member of \(D\), another retainer,
or a node of the opposite side is impossible at any \(F_4\)
node, by the two-deletion and centered-triple tests above.
It is also impossible at the first two \(H_4\) nodes by their
\(H_3\) diagonals. In particular any cross bond from \(U\) to
\(V\) could only use nodes 3 or 4 on two \(H_4\) paths.
Their paths through \(h\) would then close a cycle on at most
two ordinary nodes per side, a meeting set. Hence \(U\perp V\).

Each \(t\in D\cup(K\setminus\{h\})\) can have at most one
bond to these paths. Contact at both 3 and 4 of one path
would close a triangle. Contact at both fourth nodes would
close a four-cycle through \(h\). A contact at 3 with the
first three nodes retained must extend \(H_3\) to \(H_4\)
by a simple bond. The resulting \(H_4\) admits no connected
spherical extension, so \(t\) cannot touch the other path
as well. A bond at 4 is simple too, since deleting 1 gives
diagonal \(12/5\) there and a double would cost at least
\((12/5)/2>1\).

### The norm of the required projection

Let \(L=\operatorname{span}(U,V,h)\). Eliminating the two
orthogonal spherical paths leaves pivot \(-s\) at \(h\), where
\[
  s=\alpha_U+\alpha_V-1,\qquad
  \alpha_{H_4}=\phi^2,\quad \alpha_{F_4}=2+\sqrt2.
\]
Indeed the \(H_4\) terminal inverse diagonal is \(4\phi^2\).
The two \(F_4\) end diagonals are four and the end-to-end
inverse entry is \(2\sqrt2\). Thus \(s\ge2\phi^2-1=\phi^3\)
with equality just for two \(H_4\)'s. The nine normals are
independent, \(L\) has signature \((8,1)\), and \(L^\perp\)
is positive definite.

Let \(G\) be their Gram and \(C_0\) the inverse of an \(H_4\)
path Gram. Its entries satisfy
\[
 (C_0)_{44}=4\phi^2,\quad
 (C_0)_{34}=8\phi^2-2,\quad
 (C_0)_{33}=16\phi^2-4.
\]
The last two follow by multiplying the inverse by the last
column of the path Gram. Block inversion gives
\[
\begin{aligned}
 (G^{-1})_{44}&=4\phi^2-\frac{4\phi^4}{s}\ge4,\\
 (G^{-1})_{33}&=16\phi^2-4-\frac{(8\phi^2-2)^2}{4s}
                        \ge 6\phi+7>4 .
\end{aligned}
\]
For the latter substitution use \((4\phi^2-1)^2=5\phi^6\).
If \(t\) has just one simple contact at \(i\) its projection
to \(L\) has square \((G^{-1})_{ii}/4\). This cannot exceed
one, and equality puts \(t\) itself in \(L\). Thus every such
wall is in \(L^\perp\) or is in \(L\) with the unique simple
contact at node 4 of one of two \(H_4\)'s. In the second
case the nine prescribed products determine the vector
uniquely. There are at most two such vectors.

The minimal empty set \(D'\) is connected and indefinite.
All its members lie in \(L\) or \(L^\perp\), and it cannot
lie in the latter. In particular \(a,b\) are both in \(L\).
They are distinct and so must use the two different paths.
Name them with \(a\) attached to \(v_4\), \(b\) to \(u_4\).
Every member of \(E=K\setminus\{h\}\) is therefore orthogonal
to \(L\). In particular \(h\) is isolated in \(K\).

## Closing the eight-face

The eight-face \(Y\) retained by \(E\) contains the prism at
\(h\). The eleven normals \(U,V,h,a,b\) lie in its Lorentz
space \(E^\perp=L\). The only unspecified product is
\(a\cdot b\). Block inversion as above gives
\((G^{-1})_{u_4v_4}=-4\phi^4/s\), so \(a\cdot b=-\phi\).
This is the [Bugaenko diagram](../../data/known_examples/bugaenko_compact_h8.json)
with \(h\) in the position called \(x\) in the
[mark calculation](compact_angular_disjoint_child.md#the-eight-face).

To check that further walls cannot truncate this configuration,
the following are 41 actual vertices of \(Y\), with \(E\)
suppressed.

* There is \(U\cup V\), by orthogonality.
* There are the 32 prism vertices on \(h\), one of \(a,b\),
  three nodes of \(U\) and three nodes of \(V\).
* For each \(j\) there is \(\{a\}\cup U\cup(V-\{v_j\})\);
  also use the four choices with \(a,U,V\) exchanged for
  \(b,V,U\). Indeed \(V\cup\{a\}\) is the same Lannér path
  as \(V\cup\{h\}\), orthogonal to \(U\). The opposite
  calculation is identical.

Each spherical test includes \(E\) by orthogonality. The ambient
intersection test checks all the remaining wall inequalities.
At the first vertex the eight neighbors in the last group
exhaust its degree. A prism vertex has seven neighbors in the
prism and its eighth edge releases \(h\) to reach the last
group. A vertex in the last group has one edge to the first
vertex, three changing the omission in its incomplete path
and four entering the prism. In each case the asserted
neighbors share seven incident sides, so are adjacent by
simplicity. The graph is closed and the edge graph of \(Y\)
is connected. This proves the claim about the whole eight-face.

The minimal empty side sets of \(Y\) are now exactly
\[
       ab,\quad Ub,\quad Uh,\quad Vh,\quad Va ,
\]
writing juxtaposition for union. Indeed the maximal subsets
avoiding them are precisely the 41 vertex sets. On retaining
\(h\), the minimal empty sets reduce to \(ab,U,V\), giving
the prism. On retaining either \(a\) or \(b\) the opposite
end disappears and just two minimal empty sets remain. On
retaining a path node, all five remain, with its path shortened
by one. Thus only \(h\) gives a prism. The
[eleven-facet lemma](compact_angular_eleven.md) and
[structure of marks](compact_angular_disjoint_child.md#the-eight-face)
give the same description for every mark. For the whole
eight-chamber the disjoint pair also follows from the
[mutually intersecting facets theorem](compact_angular_disjoint_child.md#the-whole-chamber-and-the-two-published-inputs).
Since [distinct marks are disjoint](compact_angular_disjoint_child.md#disjointness-in-the-whole-chamber),
the mark containing a given prism is unique and distinct
prisms are disjoint.

## Consequences for the homogeneous counts

In the [nine-face argument](compact_angular_nine_links.md#two-disjoint-pairs-with-four-different-labels)
an eight-face of size 64 with two disjoint pairs on four
different labels would have face lattice
\(\Delta^1\times\Delta^1\times\Delta^3\times\Delta^3\).
Its four interval-end facets are prisms, two of which meet.
This is impossible. Hence **the count \(Q\) there is zero**
for every support dimension. In particular the inequality
\(V\ge67G_0-D-Q-A\) in that notation simplifies to
\[
                     V\ge67G_0-D-A .
\]
This leaves open the other size-64 case, where two pairs
share a label.

### The one remaining vertex in an eight-face

In fact every eight-face with twelve facets and **no**
\(\Delta^4\times\Delta^3\) facet has at least 66 vertices.
For zero or one disjoint pair this follows from the
[twelve-facet estimates](compact_angular_facet_transfer.md#an-eight-face-with-twelve-facets).
They also give at most two disjoint pairs. If there are two,
they must use four different labels, since a facet missing two
others would have nine sides and would be the excluded product.
The case of 64 vertices has just been ruled out. Suppose there
are 65.

Choose a disjoint pair \(Y,Z\) in this eight-face \(X\). We
recall the matching argument from the same estimates. Each of
\(Y,Z\) has ten facets, and by the
[seven-face count](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions)
and parity each has 32 vertices. The only vertex \(p\) outside
them has four edges to each, by the
[simplex group bound](compact_angular_groups.md#partition-the-directions).
The other 28 vertices on each side match one-to-one along edges
leaving that facet. Each matched pair retains the same seven
of the ten common labels. The eight edges from \(p\) each
release a different one of its eight labels. Thus the two
facet sizes for any one label differ by exactly one if the
label occurs at \(p\) and are equal otherwise.

Each of \(Y,Z\) has a [unique small pair](compact_angular_small_facets.md#facet-sizes-in-a-seven-face-with-32-vertices)
of disjoint facets of sizes 15 or 16, and all its other facets
have at least 23 vertices. The small labels must therefore agree.
Write \(D,E\) for the corresponding facets of \(X\). They cannot
both occur at \(p\), since then some neighbor on \(Y\) would
retain both. Nor can both be absent, since \(Y\) has at most
two vertices off its pair. In particular \(D,E\) are disjoint
in \(X\), since no vertex can lie on both.

Say \(p\in D\) and \(p\notin E\). The sizes of \(Y\cap E\)
and \(Z\cap E\) are equal, and their sum is \(v(E)\ge32\)
by the same seven-face bound since \(E\) is no product facet.
Thus both sizes are 16. Those of \(Y\cap D,Z\cap D\) differ
by one, so exchange \(Y,Z\) if necessary to make \(v(Z\cap D)=16\).
Both \(Z\) and \(E\) are now covered by two disjoint size-16
facets. Each of these six-faces is \(\Delta^3\times\Delta^3\)
by the small-pair description. The
[prism argument](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions)
makes \(Z,E\) prisms meeting at 16 vertices, a contradiction.
Thus on the same weighted counts one also has
\[
                         V\ge66G_0-2A .
\]
This uses the preexisting 64-vertex bound on the \(A\) faces
containing a product. The argument does not rule out size 65
in that class.

### Counting prisms with a common support

For a supporting \(m\)-face \(X\), let \(R(X),L(X)\) count
prisms and marks contained in it. Use the
[common walk weights](compact_angular_weighted.md) \(w_J\) of
its retaining set \(J\). Write \(R_m,L_m\) for the respective
sums with those weights and the same normalization throughout.
For \(8\le m\le n\) we have
\[
         R_m=L_m\quad(m\ne n-1),\qquad
         R_{n-1}=L_{n-1}+\sum_{\text{marks }Y}w_{\{h_Y\}}
                 \quad(n\ge9).
\]
Here \(h_Y\) is the side giving the prism of \(Y\) and
the last sum includes the same normalization. Indeed \(X\)
contains the prism precisely for \(J\subseteq E\cup\{h_Y\}\)
and contains its mark precisely for \(J\subseteq E\).
The only positive-weight difference is the singleton
\(\{h_Y\}\), since \(h_Y\) is isolated among the retainers
of that prism and disconnected nonempty supports have zero
walk weight. In particular an eight-face retained by a
bonded pair in dimension ten can contain a prism only if
it is a mark.

## Separate unreviewed application to Coxeter seven-chambers

**Proposed bound.** A compact hyperbolic Coxeter seven-chamber
has at least eleven facets and at least 36 vertices. Here we
work with a whole chamber in dimension seven. A general seven-face
in a higher-dimensional chamber need not satisfy these bounds.
In particular the preceding prism classification has no such
implication for arbitrary seven-faces.

### Hypotheses and the three Gale possibilities

Use the [small chamber bounds](compact_angular_sections8.md#small-chamber-bounds-used-below),
which exclude fewer than ten facets in dimension seven. Suppose
there are ten. We use the published disjoint-pair input of
Felikson and Tumarkin, [Theorem A](https://arxiv.org/pdf/math/0604248#page=2),
in dimension seven as in the
[whole-chamber argument](compact_angular_disjoint_child.md#the-whole-chamber-and-the-two-published-inputs).
This is the only step here that needs existence of a disjoint pair.

By the [Gale run description](compact_angular_surplus.md#three-extra-facets)
for a simple \(d\)-polytope with \(d+3\) facets, the ten labels form
\(2k+1\) nonempty cyclic runs. The minimal empty sets are exactly
the unions of \(k\) consecutive runs. In this whole chamber they
are ambient Lannér diagrams, so have size at most five. A missing
pair implies \(k=1\) or 2.

* For \(k=1\) we have three simplex factors, one a segment.
  The other dimensions are four and two or three and three.
  The first is excluded by the
  [five-node and triangle comparison](compact_angular_sections8.md#small-chamber-bounds-used-below)
  and the second by the [four-node comparison](compact_angular_surplus.md#the-incompatible-pairs).
  Those tests concern whole chambers and use simultaneous
  meeting of proper subsets of each factor.
* For \(k=2\) choose consecutive singleton runs \(a,b\) realizing
  the pair and write the cyclic order \(a,b,U,X,V\).
  If \(s=|X|\), then \(|U|,|V|\le5-s\) and
  \(10\le2+s+2(5-s)\). Thus \(s\le2\), and the remaining sizes
  \((|U|,s,|V|)\) are \((4,1,3)\) up to reversal or \((3,2,3)\).

In the last two cases the only minimal empty sets are
\[
                   ab,\quad bU,\quad UX,\quad XV,\quad Va .
\]
Consequently every set avoiding all five must have positive
definite Gram. We use the same inverse-diagonal tests as above.
In particular a wall meeting every proper subset of a five-node
Lannér diagram can touch that diagram only at its unique possible
node with maximum proper inverse diagonal below four. Call that
node exceptional.

### Four, one, three

Write \(X=\{x\}\). Every member of \(V\) meets every proper subset
of \(Ux\). Since \(xV\) is connected, \(x\) is exceptional in
\(Ux\). On \(U\cup\{x,b\}\) the only minimal empty sets are
\(Ux,Ub\). By the [six-node observation](compact_angular_eleven.md#two-neighboring-five-sets)
the shared \(U\) is \(A_4\) or \(H_4\). Exceptionality of \(x\)
requires \(U\) to be \(F_4\) or \(H_4\), so \(U=H_4\) with \(x\)
joined simply at 4. The same observation puts \(b\) at 3 or 4
by a simple bond, with \(x,b\) perpendicular.

Deleting \(u_1\) gives \(D_5\) on \(u_2,u_3,u_4,x,b\).
The inverse diagonal at \(x\) is two when it is the far tip
of the length-two arm, and \(5/2\) when it is a short leaf.
These values follow from the central inverse diagonal six and
the two arm inversions. Every proper subset of \(V\) meets this
\(D_5\). Thus any bond out of \(x\) to \(V\) is simple, and
no such neighbor can have a bond of label at least four in
\(V\). Indeed such a pair would give inverse diagonal at least
two at that neighbor, violating the strict product bound (1).

Now \(xV\) is a connected four-node Lannér diagram. Its possible
tree or cycle must have a bond of label at least four, since
the simple trees are spherical and a simple cycle is affine.
The only edge that can be heavy is one with both endpoints
at distance at least two from \(x\). This forces a path starting
at \(x\) with labels \(3,3,m\). Its terminal triple requires
\(m\le5\), and every such path is spherical. This excludes
the first pattern.

### Three, two, three

Each member of \(V\) meets every proper subset of \(UX\), and
each member of \(U\) meets every proper subset of \(VX\).
Since \(V\) must touch \(X\) in \(VX\), the exceptional node
of \(UX\) exists and belongs to \(X\). The reverse holds as
well. If the two exceptional nodes coincided, the other node
of \(X\) could touch neither \(U\) nor \(V\). It would be a
leaf next to the exceptional node, impossible on a cycle and
also on a path with the exceptional node itself a leaf.

Thus \(X=\{z,w\}\) with \(z\) exceptional in \(VX\) and \(w\)
in \(UX\). Of this pair only \(z\) can touch \(U\) and only \(w\)
can touch \(V\). Neither diagram can be a cycle since its exceptional node
has just one possible neighbor in it. There is no bond between
\(U,V\). The full diagram on the eight nodes is therefore
\[
       u_1\ \overset{5}{-}\ u_2-u_3-z-w-v_3-v_2\ \overset{5}{-}\ v_1 .
\]
Here and above unmarked bonds are simple.

The wall \(b\) meets every proper subset of \(VX\), so only
\(z\) there can touch \(b\). If \(bz\) is a bond, \(b\) cannot
touch \(u_2,u_3\) since either contact would close a cycle in
a meeting set. Connectivity of \(bU\) forces a bond to \(u_1\),
necessarily simple by the triple with \(u_2\). But then
\(\{u_2,u_1,b,z,w\}\) would meet despite containing at least
the path \(5,3,3,3\). This is impossible. Hence the only
contacts of \(b\) to the eight-node diagram are in \(U\).

Contacts at \(u_1,u_2\) must be simple by the triple containing
the five. A contact at \(u_3\) is simple too, since
\(\{u_2,u_3,z,b\}\) meets and a heavy third arm at \(u_3\)
would give squared cosines summing to at least one. Two
consecutive nodes of \(U\) cannot both touch \(b\), by the
triangle test. At least one of \(u_1,u_2\) must touch \(b\),
since a sole simple bond at \(u_3\) makes \(bU\) spherical.

We finish by projecting \(b\) to the eight-node span. The
inverse Gram \(C\) of either outer \(H_3\) path has entries
\[
       C_{11}=3\phi^2,\quad C_{22}=4\phi^2,\quad
       C_{33}=4-\phi^{-2},\quad C_{13}=\phi^3,\quad C_{23}=2\phi^2 .
\]
These follow by cofactors using determinant \((3-\phi^2)/4\).
After eliminating both paths the central two-by-two matrix
has diagonal \(\beta=1-C_{33}/4=1/(4\phi^2)<1/10\)
and cross entry \(-1/2\). It has one negative eigenvalue and
its inverse has diagonal
\[
                 -\gamma=-\frac{\beta}{1/4-\beta^2},
                 \qquad 0<\gamma<1/2 .
\]
Thus the eight-node Gram is invertible of signature \((7,1)\).
Its inverse restricted to \(U\) has entries
\[
                        M_{ij}=C_{ij}-\gamma C_{i3}C_{3j}/4 .
\]
In particular \(M_{11},M_{22}>4\) since \(C_{11}>7\),
\(C_{22}>10\), \(C_{13}<9/2\) and \(C_{23}<6\). Also
\(M_{13},M_{33}>0\) since \(C_{33}<4\). If \(I\) indexes the
contacts of \(b\) in \(U\), its projected square is
\(\sum_{i,j\in I} M_{ij}/4\). The only possibilities for \(I\)
are \(\{1\},\{2\},\{1,3\}\), giving a square strictly above one
in every case. This contradicts the unit norm of \(b\), since
the eight nodes already span the ambient Lorentz space.

### The 36-vertex consequence

The seven-chamber has at least eleven facets. With surplus
at least four, the [face-vector inequalities](compact_angular_sections8.md#vertex-lower-bounds-in-dimensions-six-through-eight)
give \(g_1\ge3,\ g_2\ge2,\ g_3\ge1\), and hence
\[
                          f_0=8+6g_1+4g_2+2g_3\ge36 .
\]

### Transfer to a marked pair

Combining the ten-facet exclusion with the [eleven-facet argument](#eleven-facets-in-dimension-seven)
below gives at least eleven facets and 40 vertices. This applies, in particular,
to every section of a compact
nine-chamber cut out by a meeting pair of label at least four,
by the [two-wall projection](compact_angular_descent.md#passing-to-the-marked-faces).
In the [section notation](compact_angular_sections8.md#linear-rows)
the total-facet and vertex rows (5) and (7) can thus use 11
and 40 respectively on every such label class. If the separate
eleven-facet lemma is omitted, the vertex coefficient is 36. In the two
bins for labels at least six all sides are perpendicular, so
row (4) can also use 11 there. The same seven-chamber bounds
apply to attached sides of heavy eight-sections whenever the
[second descent](compact_angular_sections8.md#a-second-descent-inside-every-heavy-section)
gives a Coxeter seven-chamber.

These deductions use the cited local diagram, disjoint-pair
and face-count inputs. They do not classify unmarked eight-chambers,
exclude heavy labels, or resolve dimensions nine and ten. No
numerical verification or change to a reviewed dimension bound
is claimed.

## Independent proposed lemma on small facets

This section uses simplicity, the [five-wall rule](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls),
the [face-vector bounds](compact_angular_links.md#the-same-count-in-each-face)
and the [two-simplex classification](compact_angular_sections8.md#small-chamber-bounds-used-below).
Here \(D(X)\) counts pairs of disjoint facets, and \(v(X)\) counts
vertices. For a \(d\)-face with \(d+b\) facets we use
\(g_2=\binom b2-D(X)\). All labels refer to the additional original
walls defining facets of the face in question. No Coxeter property
of the face is required.

### Eleven facets in dimension seven

Every seven-face \(X\) with eleven facets has
\[
                   D(X)\le3,\qquad g_2(X)\ge3,\qquad v(X)\ge40.
\]
Indeed \(g_2(X)\ge2\) already gives \(D(X)\le4\). Suppose there
are four edges in the graph joining disjoint facets. The degree
is at most two since a six-face has at least eight sides. A
matching is impossible. Each endpoint would have nine sides
and inherit the three other disjoint pairs, contradicting
\(g_2\ge1\) in dimension six.

Let \(A\) be a node of degree two with neighbors \(B,C\).
The eight sides of \(A\) make it a product of simplices of
dimensions \(4,2\) or \(3,3\). In particular all sides of \(A\)
meet pairwise. Every graph edge must therefore use \(B\) or
\(C\). To cover four edges both have degree two and they are
not adjacent. If \(D\) is the other neighbor of \(B\), applying
the same argument at \(B\) shows that \(A,D\) cover all edges.
Thus the other neighbor of \(C\) is also \(D\). The graph is a
four-cycle and seven isolated nodes.

The opposite facets \(A,D\) meet. Their intersection has as
sides exactly the seven isolated labels \(I\), since every side
of \(A\) meets its side \(A\cap D\). The side labels of \(A\)
split into two simplex blocks of sizes \(5,3\) or \(4,4\).
On \(A\cap D\) the block containing the label \(D\) shortens
by one, with the other block unchanged. The two blocks on the
intersection are intrinsic, being its two minimal empty sets
of sides. A vertex of \(A\) outside \(D\) must omit \(D\) and
one label of the unchanged block. It therefore retains six
members of \(I\). The analogous statement holds in \(D\).

If the two parent products have the same type, their unchanged
blocks agree. Indeed the sizes on the intersection are \(5,2\)
or \(4,3\). For parents of type \(4,2\) the unchanged block has
size five or three respectively. For parents of type \(3,3\)
it has size four. Consequently every vertex in \(A\setminus D\)
has a partner in \(D\setminus A\) retaining the same six labels.
They are endpoints of the edge defined by those labels. This
uses the unique edge leaving the respective facet. At a vertex
of \(A\cap D\) every edge remains in at least one of \(A,D\).
Thus \(A\cup D\) has no edge to its complement, contradicting
connectivity since \(B,C\) are disjoint from this union.

Both opposite pairs must therefore have different parent types.
The intersection of each pair has blocks of sizes \(4,3\), with
opposite choices of the unchanged block. Each six-subset of
\(I\) now occurs at one vertex from \(A\cup D\) and one from
\(B\cup C\). All seven labels must meet, since otherwise they
would be a minimal empty set of size seven. Their vertex is
distinct from the two already found on each six-subset, which
is impossible on an edge. This excludes the four-cycle. The
vertex formula now gives
\[
         v(X)=8+6\cdot3+4g_2+2g_3\ge8+18+12+2=40.
\]
For twelve or more facets the earlier \(g_1\ge4,g_2\ge2,g_3\ge1\)
already give at least 42. Thus the separate
[ten-facet exclusion for whole seven-chambers](compact_angular_prism_rigidity.md#separate-unreviewed-application-to-coxeter-seven-chambers),
if accepted, raises the minimum on those chambers to 40. A
general seven-face may still have fewer than eleven facets.

### One disjoint pair among twelve facets in dimension eight

An eight-face \(X\) with twelve facets and \(D(X)=1\) has
\(v(X)\ge68\). Use the [twelve-facet estimate](compact_angular_facet_transfer.md#an-eight-face-with-twelve-facets)
for \(v(X)\ge66\), the [structure of seven-faces with 32 vertices](compact_angular_small_facets.md#facet-sizes-in-a-seven-face-with-32-vertices)
and the [bound of four on edges entering a facet](compact_angular_groups.md#partition-the-directions).
This improvement does not use the prism classification.

Let \(Y,Z\) be the disjoint pair. Both have ten sides and an
even number of vertices at least 32. Suppose \(v(X)=66\) or 67.
If the two sizes are 32 and 34, zero or one vertex lies outside
the pair. With zero, edges leaving the two facets match their
vertices bijectively. With one, it sends four edges to each
facet and the remaining vertices match bijectively. Both cases
force equal sizes. Thus both sizes are 32 and the outside set
\(S\) has two or three vertices.

For \(p\in S\), write \(y_p,z_p\) for the numbers of edges to
\(Y,Z\). Each is at most four, and \(y_p+z_p\ge6\) by degree
eight, so \(|y_p-z_p|\le2\). The differences sum to zero since
the edges crossing directly between \(Y,Z\) match all remaining
vertices. As \(|S|\le3\), the sum on any subset of \(S\) has
absolute value at most two.

Fix one of the ten common side labels \(W\). Each directly matched
pair retains the same seven labels. An outside vertex missing \(W\)
cannot gain it on entering \(Y\) or \(Z\). Among the edges from
an outside vertex carrying \(W\) at most one releases \(W\).
Thus the difference \(v(Y\cap W)-v(Z\cap W)\) differs from
\(\sum_{p\in S\cap W}(y_p-z_p)\) by at most three. Its absolute
value is at most five.

Each of \(Y,Z\) has two disjoint sides of sizes 15 or 16, with
every other side of size at least 23. Since \(23-16>5\), the
small labels are the same in both facets. No outside vertex
can carry both, since at most two of its at least six edges
entering \(Y,Z\) can release one of them. The two small labels
therefore give a second disjoint pair in \(X\), a contradiction.

### Rows on a common support

Use the same nonnegative [walk weight](compact_angular_weighted.md)
on all counts inside any one supporting face. Write \(G_j\) for
the weighted \(g_j\)-sums in a fixed dimension and surplus and
\(V\) for the vertex sum. In dimension seven and surplus four
use \(G_2\ge3G_0,\ V\ge40G_0\). In dimension eight and surplus
four let \(D=6G_0-G_2\), let \(A\) count faces containing a
\(\Delta^4\times\Delta^3\) facet, and optionally let \(T_1\)
count faces with exactly one disjoint pair. The input
[prism argument for 64 and 65 vertices](compact_angular_prism_rigidity.md#the-one-remaining-vertex-in-an-eight-face)
gives at least 66 vertices off the product class. Use also the
existing minima 67 for no pair and 64 in the product class,
which necessarily has two pairs. These give
\[
             2V\ge134G_0-D-4A+3T_1 .
\]
Dropping \(3T_1\) gives a row on the existing counts alone.
The sharper one-pair bound applies before weighting even when
that indicator is unavailable.

## Incidence rows in the joint model

The [proposed extension](compact_angular_prism_rigidity.py) uses only
existing columns. It keeps the same incenter, every parent constraint
and all 26 free feature coefficients. Use the common normalization
of the [ordinary counts](compact_angular_links.md) and the same
weight \(w_J\) for every incidence inside \(P_J\), including
\(w_\varnothing=\delta\) for the whole chamber. No new choice of
support or normalization is made.

For each support dimension \(m\ge7\) use both seven-face inequalities
above at surplus four. For \(m\ge8\) also use the eight-face inequality
with \(3T_1\) dropped and set the [matching count](compact_angular_nine_links.md)
\(Q=0\). At dimension seven and surplus three, let \(C\) count
vertex incidences with [group sizes](compact_angular_groups.md)
\((3,3,1)\), and let \(U\) count quadrilateral incidences. Each prism
has one disjoint pair, the indicated partition at all 32 vertices,
and \(2\cdot6\cdot4+6^2\cdot2=120\) quadrilaterals by choosing
edges in two factors and a vertex in the third.

There are eight other facets of surplus three in each mark, one
at each path wall. Shorten one block of four to a block of three.
The only disjoint pair remains \(ab\). Restrict the vertex list
above to this wall. Among the 32 remaining vertices the eight
off \(h\) have groups of sizes \(4,3\). The twelve on \(h,a\)
have sizes \(3,3,1\), and the twelve on \(h,b\) have sizes
\(4,2,1\), exchanging \(a,b\) when the other path is shortened.
Indeed on \(h,a\) releasing \(h\) adds the omitted member of
the shortened block, while on \(h,b\) it adds the omitted member
of the other block. The other moves just change the choices on
the prism. Off \(h\) the two possible incoming walls correspond
to the blocks of sizes three and four.

Thus each such facet has \(g=(1,2,2,2)\). Indeed
\(32=8+6\cdot2+4\cdot2+2g_3\). Its \(h\)-vector is
\((1,3,5,7,7,5,3,1)\), giving
\(\sum_{i=0}^5\binom{7-i}{2}h_i=184\) polygons.
The groups count \( (8\cdot9+12\cdot6+12\cdot7)/3=76\)
triangles. A polygon retains five sides of this seven-face, so
has at most five edges. Its quadrilateral count \(q\) satisfies
\(3\cdot76+4q+5(184-76-q)=32\binom72\), giving \(q=96\).
Marks in each support are disjoint. Summing over the prism and
the eight path walls, with the common weight of that support, gives
\[
              3G_0-G_2\ge9L_m,\qquad C\ge128L_m,\qquad U\ge888L_m .
\]
Here \(L_m\) is the eight-face surplus-three count at the same
support. Neither \(R_m\) nor \(T_1\) needs a column.

For the following ordinary rows, use \(M_{r,T}\) for component
counts in retaining sets of size \(r\), and \(P_{r,T,D}\) for pairs
of distinct occurrences. In dimension nine put
\(N_j=M_{2,D_j}\), \(O_j=P_{3,A_1,D_j}\), with \(D_j\) the pair
of label \(j\). Write \(T_j\) for its attached sides. Then
\[
  T_3=2M_{3,A_3}+M_{3,B_3}+M_{3,H_3},\quad
  T_4=M_{3,B_3},\quad T_5=M_{3,H_3},\quad T_j=0\ (j\ge6).
\]
At labels \(j\ge4\) impose \(O_j+T_j\ge11N_j\). The vertex
count sums \(M_{9,T}\) over all types containing a bond of that
label, each occurring once per such bond. Impose a minimum of
\(40N_j\) on this sum. For every actual label \(j\ge6\) use its
same two shares \(6/j,1-6/j\) throughout and sum separately in
each of the two parent bins.

At label five split the vertex bound using the
[active ridge counts](compact_angular_active_loads.md#which-vertices-can-occur-on-an-active-ridge).
Here \(e_j\) counts active ridges and \(x_j\) their vertex incidences
with the pair as a whole component. Use
\[
  M_{9,H_3}+M_{9,H_4}+x_5\ge40e_5,\qquad
  M_{9,D_j}-x_j\ge40(N_j-e_j)\quad(j=3,5).
\]
Indeed every inactive ridge is Coxeter by perpendicular projection.
An active three has only the inherited ten-side minimum, giving
\(O_3+T_3\ge11N_3-e_3\).

In dimension ten use the [second descent](compact_angular_sections8.md#a-second-descent-inside-every-heavy-section)
for every \(D=B_3,H_3\). Write \(b_D(T)\) for the number of
connected triples of type \(D\) in \(T\). The only nonzero values
are one for \(B_3\) in \(B_k\) with \(k\ge3\), two for \(B_3\)
in \(F_4\), and one for \(H_3\) in \(H_3,H_4\). Count the sides
and vertices of these seven-chambers by the unique component
containing the triple. This yields
\[
 P_{4,A_1,D}+\sum_{|T|=4}b_D(T)M_{4,T}\ge11M_{3,D},\qquad
 \sum_{|T|\ge3}b_D(T)M_{10,T}\ge40M_{3,D}.
\]

The local eight-dimensional control reconstructs the prism from
its two disjoint 16-vertex ends in the 41-vertex example. It checks
the seven-face pairs, partitions and quadrilaterals directly.
The surplus-four classes are empty there. This control cannot
test the dimension-nine or dimension-ten section bounds, which
depend on the separate unreviewed seven-chamber argument.
