# Unfolding facets and counting perpendicular walls

These [proposed rows](compact_angular_sections8.py) use the
[ordinary incidence LP](compact_angular_links.md), pending review.
The first construction
drops dimension by one when a graph has a tree component. The second
uses every section cut out by a pair of label at least four. Neither
requires a list of vertex diagrams, a distance cutoff or a chosen
example in dimension eight.

For a compact Coxeter chamber \(P\) in dimension \(n=9,10\),
or in dimension eight for the control, let
\(S_r\) count faces of codimension \(r\), \(M_{r,D}\) the occurrences
of component \(D\) in their retaining diagrams and \(P_{r,D,U}\) the
ordered pairs of distinct occurrences. Use the common multiplier
\(\delta/\sum_p H_p^2\) and any parent conic scaling on every count,
including auxiliary counts, or suppress it throughout. Keep the
parent lift and all 26 free potentials. Write \(I_5\) for **label
five exactly**. Labels \(m\ge6\) use the two parent bins \(I_6,I_\infty\)
with shares \(6/m,1-6/m\). These are weights on the actual pair.
In particular \(I_6\) is not a count of label six alone.

## A graph on the facets

Join two facets when their common ridge has label three or five
and they occur together in at least one **connected** spherical
triple of walls in \(P\). Call such an edge active. Each edge is
counted once regardless of the number of triples witnessing it.
Labels at least seven, including odd ones, do not enter this graph.

**Claim.** Each tree component, including an isolated node, gives
a compact hyperbolic Coxeter chamber of dimension \(n-1\). Its
tiles are one copy of each facet in the component.

To prove this, glue the two tiles of each tree edge along their
common ridge by the original pointwise identification. Place the
first tile in a copy of \(\mathbb H^{n-1}\). At each step the
isometry on the common facet extends uniquely to a placement of
the next tile on the opposite side. We first compute the candidate
angles, then prove that this development embeds the entire gluing.

### The angles at a triple

An original codimension-three face has a positive definite triple
of normals by [simplicity](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).
If disconnected, three perpendicular normals give three angles
\(\pi/2\) in their respective tiles. For a single bond of label
\(m\), the isolated tile has angle \(\pi/m\). The two bonded tiles
have angles \(\pi/2,\pi/2\) and may join to angle \(\pi\) if their
bond is active elsewhere.

A connected triple is a path. A triangle of bonds would have
nonpositive quadratic form on the ones vector. For successive
cosines \(a,b\) we have \(a^2+b^2<1\), hence the labels in one
order are \(3,j\) with \(j=3,4,5\). Set \(a=1/2\),
\(b=\cos(\pi/j)\), \(d=1-a^2-b^2\). In path order let the tile
angles be \(\alpha,\beta,\gamma\). Orthogonal projection off
each of the three normals gives
\[
 \cos\alpha=\frac b{\sqrt{1-a^2}},\qquad
 \cos\beta=\frac{ab}{\sqrt{(1-a^2)(1-b^2)}},\qquad
 \cos\gamma=\frac a{\sqrt{1-b^2}}.
\]

* For \(A_3\) both bonds are active. Here \(\alpha=\gamma\),
  \(\cos\alpha=1/\sqrt3\) and \(\cos\beta=1/3=-\cos(2\alpha)\).
  The total is \(\pi\).
* For \(B_3\) the first bond alone is active.
  \(\cos\alpha=\sqrt{2/3}\), \(\cos\beta=1/\sqrt3\), so the two
  tiles give \(\pi/2\). The third tile has \(\gamma=\pi/4\).
* For \(H_3\) both bonds are active. Write \(b=\varphi/2\) with
  \(\varphi=(1+\sqrt5)/2\). Then \((a+b)\sqrt d=ab\) and
  \(ab>d\). Thus \(\sin(\alpha+\gamma)=\cos\beta\) and
  \(\cos(\alpha+\gamma)>0\). The total is \(\pi/2\).

The tiles joined locally at a triple form a connected component
of its active edges. This applies separately to distinct copies
of the same triple if its tiles are connected by a path elsewhere.
Every partial chain has total at most \(\pi\), strictly less if
one of its incident active seams has yet to be glued.

### Why the gluing stays convex and injective

Grow a connected subtree one tile at a time. Inductively the union
is a convex polytope with a boundary subdivided by its unglued
panels, where a panel is one original ridge in a tile. At the
relative interior of a side of such a panel, the angle is the
sum along the chain of tiles already joined at the corresponding
triple. This holds for the first tile. Gluing identifies the two
copies of a panel by their original labels, matching their sides
exactly, so the incident chains concatenate at each side.

The next panel in the old union belongs to an active edge going
out of the current subtree. At each of its sides the old chain
is incomplete, hence the angle is strictly less than \(\pi\).
The panel is consequently a **whole facet** of the convex union.
Indeed its hyperplane supports the union, and every side of
the panel has another supporting hyperplane cutting out the
corresponding half-space in it. Those half-spaces cut out exactly
the panel. On the new tile the same panel is a whole facet by
simplicity of \(P\).

The two closed pieces on opposite sides intersect exactly in this
common facet, including its entire boundary. Hence the abstract
gluing embeds, with no other identifications even at smaller faces.
Here is a direct convexity check in Klein coordinates. Take the
common hyperplane to be \(t=0\), with the old piece at \(t\le0\).
For each facet inequality \(u\ge0\) of the common panel the two
adjacent supporting inequalities have the forms \(u\ge A t\)
on the old piece and \(u\ge B t\) on the new one. The chain
angle at this side is at most \(\pi\), equivalently \(A\le B\)
by local convexity in a transverse plane. The Klein chart preserves
this convexity test. A segment between the pieces therefore
crosses \(t=0\) at a point with \(u\ge0\) for every such side.
It crosses in the common panel, so the entire segment belongs to
the union. This proves convexity in all codimensions and preserves
the stated boundary subdivision. The resulting continuous bijection
from the finite gluing of compact tiles onto its image is a
homeomorphism.

At completion every genuine ridge has a relative interior point
on an original triple away from all smaller cells. Its full chain
angle is one of the values just calculated, with angle \(\pi\)
giving a flat subdivision only. The union is compact and all
genuine dihedral angles are Coxeter angles. This proves the claim.

## Small chamber bounds used below

Write \(b_d\) for the following lower bounds on the number of
facets of a compact **Coxeter** chamber in dimension \(d\).
\[
       (b_4,b_5,b_6,b_7,b_8,b_9)=(5,7,9,10,11,14).
\]
The first is the simplex bound. A simplex in dimension at least
five would be a Lannér diagram
of order at least six, forbidden by the [rank bound and
projection argument](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).
A simple \(d\)-polytope with \(d+2\) facets is a product of two
simplices. Indeed the dual vertices have just one affine dependence.
Its coefficients are nonzero by simpliciality, and deleting two
vertices gives a facet exactly when the omitted coefficients have
opposite signs. To see this, the possible values of affine functions
on the vertices are precisely the vectors orthogonal to the
dependence. A zero coefficient would give a supporting function
positive only there. Thus the two sign classes specify the side
sets of the two factors, each of dimension at most four by the
same rank bound.

For \(d=8,7\) the only possibilities are respectively
\(\Delta^4\times\Delta^4,\Delta^4\times\Delta^3\), excluded by
the [small Gram calculations](compact_angular_surplus.md#two-small-gram-calculations)
and [incompatible pairs](compact_angular_surplus.md#the-incompatible-pairs).
In brief, on a Lannér block \(A\) let \(d_A(x)\) be the largest
inverse diagonal at \(x\) on any proper subset containing it,
and \(s_A(x)\) its pivot after eliminating the other nodes.
A cross bond of cosine \(\mu\) joining \(x,y\) has
\(\mu^2 d_A(x)d_B(y)<1\) by positive definiteness on proper
subsets of both blocks. On five nodes at most one endpoint can
have \(d_A<4\), and there \(s_A<-1\). Two five-node blocks then
have at most one bond, leaving a negative definite two-by-two
Schur complement. For a four-node block \(d_B\ge2\), and the
linked proof treats the possible endpoints and their negative
pivots. The [three-extra-facet argument](compact_angular_surplus.md#three-extra-facets)
excludes twelve facets in dimension nine. The
[whole-chamber estimates](compact_angular_disjoint_child.md#the-whole-chamber-and-the-two-published-inputs)
also exclude thirteen. The eight-dimensional facet bound uses
no classification of the eleven-facet case.

For \(d=6\) the two tetrahedral factors are excluded by
\(d_A,d_B\ge2\). It remains to exclude
\(\Delta^4\times\Delta^2\). Let \(A\) be the five-node block,
\(B\) the hyperbolic triangle. A cross bond must exist since
two orthogonal timelike spans are impossible. Its cosine is
\(1/2\) since \(d_A\ge8/5,\ d_B\ge4/3\). There is a unique
possible endpoint \(x\) in \(A\), and any endpoint \(y\) in
\(B\) has \(d_B(y)<5/2\), so both incident labels are at most
four. The triangle angles sum to less than \(\pi\). Indeed for
two angles \(p,q\) and third cosine \(w\), negativity of the
three-node determinant gives \(w+\cos p\cos q>\sin p\sin q\).
Two such endpoints would force all labels of the triangle
to be at most four. Then none could be two by hyperbolicity, and
the two endpoints with \(x\) would form a nonspherical triple
required to meet. Thus there is one cross bond.

If \(u,v\) are the incident cosines at \(y\) and \(w\) the
opposite cosine, then
\[
            -s_B(y)=\frac{u^2+v^2+2uvw}{1-w^2}-1>1/4.
\]
For incident labels \(2,3\) or \(2,4\), the opposite label is
at least seven or five respectively. Use
\(\cos^2(\pi/7)>4/5\), from \(\cos t\ge1-t^2/2,\ \pi<22/7\),
or \(\cos(\pi/5)>4/5\). For \(3,3\) the opposite label is at
least four. For \(3,4\) or \(4,4\) it is at least three. Direct
substitution gives the stated strict bound in each case. Since
\(s_A(x)<-1\), the two residual diagonals have product greater
than \(1/4\), the square of the only cross entry. This again
gives two negative directions, proving the bounds.
The same proof prohibits factors \(\Delta^4,\Delta^2\) in any
product of simplices equal to the whole chamber. Their side
sets are still ambient Lannér diagrams and every union of
proper subsets of those two sets still meets.

We also use the [nonright ridge bound](compact_angular_ridges.md#the-five-dimensional-starting-point)
and its [induction](compact_angular_ridges.md#all-higher-dimensions).
These give at least \(d\) nonright ridges in every compact nonobtuse
\(d\)-polytope for \(d\ge5\). The proof starts from acute polygon
corners in dimension five and passes to facets by the signs of
projected normals. It does not require the product exclusions or
any disjoint patches. Both the developed chambers and the sections
below satisfy the compactness and angle hypotheses.

### Vertex lower bounds in dimensions six through eight

For the next count let \(b\) be the actual number of facets
minus dimension, distinct from the lower bound \(b_d\) above.
The [face-vector inputs](compact_angular_links.md#the-same-count-in-each-face)
apply to every simple chamber and all its faces, since by the
missing-set argument the dual missing faces have dimension at most
four. We use symmetry of the \(h\)-vector, nonnegativity of the
\(g\)-vector and \(g_j\ge1\) for \(1\le j\le d/2,\ d-j\ge4\).
Also \(g_1=b-1\), and for \(d\ge7,\ b\ge3\) we have \(g_2\ge2\).
Indeed a dual missing facet is impossible. The cited classification
at \(g_2=1\) leaves a join of two simplex boundaries, with \(b=2\),
or a cycle joined to a simplex boundary with a missing face of
dimension \(d-2>4\). The facet bounds just proved give \(b\ge3\)
for compact **Coxeter** chambers in both dimensions seven and eight.
In particular \(g_1,g_2\ge2\) for each such chamber, including every
heavy section of these dimensions.

Let \(D\) count disjoint pairs of facets. The polar edge count and
the symmetric \(h\)-vector give
\[
     g_2=\binom b2-D,\qquad
     f_0=\sum_{j=0}^{\lfloor d/2\rfloor}(d+1-2j)g_j,\quad g_0=1 .
\]
The latter follows by summing all \(h_i\), since \(g_j\) contributes
to the indices \(j,\ldots,d-j\). We claim the lower bounds
\[
                         (v_6,v_7,v_8)=(20,32,41)
\]
on \(f_0\) of compact Coxeter chambers. For \(d=6\) the sum is at
least \(7+10+3=20\).

For \(d=7,8\) the bounds at \(b\ge4\) are respectively
\(8+18+8+2=36\) and \(9+21+10+3+1=44\). At \(b=3\) with all
facets meeting in pairs we have \(g_2=3\), giving respectively
\(8+12+12+2=34\) and \(9+14+15+3+1=42\).

At \(b=3\) suppose instead that two facets \(A,B\) are disjoint.
Each has dimension \(d-1\) and at most \(d+1\) facets. A simplex
is impossible by the missing-set bound. Hence both are products
of two simplices, each factor of dimension at most four. For
\(d=8\) both are \(\Delta^4\times\Delta^3\) with 20 vertices.
For \(d=7\) the possibilities are \(\Delta^4\times\Delta^2\)
with 15 vertices and \(\Delta^3\times\Delta^3\) with 16.

If all vertices lie in \(A\cup B\), the one edge leaving \(A\)
at each of its vertices pairs it with a vertex of \(B\), and
conversely. The two vertices have the same other \(d-1\)
incident facets. All \(d+1\) remaining facets meet both \(A,B\).
Thus the vertex-facet incidence matrix is exactly that of
\(\Delta^1\times A\), and it determines the face lattice by
intersections. For a whole chamber this contradicts the exclusion
of the two large factors in dimension eight. In dimension seven
equality at 30 would require \(\Delta^1\times\Delta^4\times\Delta^2\),
also excluded above. Since a simple seven-polytope has even vertex
count by summing degrees, we obtain 32 in dimension seven and 41
in dimension eight.

For a **proper eight-face** only use 40. Indeed it still has at
least eleven facets by the exclusion of two four-simplex factors
in a face. The \(g\)-bounds and the two disjoint facets argument
through \(20+20\) all apply. We make no prism exclusion for this
face. The arguments through dimension eight do not need a
classification of eleven-facet eight-polytopes.

### How disjoint facets constrain the next two dimensions

We now use the inherited [disjoint-pair estimates](compact_angular_product_counts.md#disjoint-pair-bounds)
and [marked facet bounds](compact_angular_disjoint_child.md#consequences-for-the-existing-counts).
For a face \(X\) write \(v(X)\) for its number of vertices and draw
an edge between each pair of disjoint facets. In a simple polytope
a facet meets each neighbor along exactly one of its own facets.
Its number of facets is therefore the order of this graph minus
one minus its degree.

First, a facet \(L\) of any face \(X\) contains at most \(4v(X)/5\)
vertices. From each of its vertices there is a unique edge of \(X\)
leaving \(L\). At the other end all edges entering \(L\) acquire
the same additional wall by simplicity, so there are at most four
by the [simplex group bound](compact_angular_groups.md#partition-the-directions).
Thus \(v(L)\le4(v(X)-v(L))\). In particular, if \(A\) is disjoint
from two facets \(B,C\) of a common parent, their union uses at least
\[
 v(A)+\max(v(B),v(C))+\tfrac15\min(v(B),v(C))                 \tag{*}
\]
vertices. If \(B,C\) are disjoint we can count all three in full.

There is a stronger count when edges leaving \(A\) almost always
end at distinct vertices. Write \(x,y,z\) for the vertex numbers
of \(A,B,C\), \(w=v(B\cap C)\) (zero for an empty intersection),
and \(t\) for the number outside all three. There are \(x\) edges
leaving \(A\). None ends on \(B\cap C\) since traversing one edge
adds just one incident facet. A vertex on exactly one of \(B,C\)
can receive at most one, along its unique edge leaving that facet.
If the \(t\) other vertices receive at most \(t+e\) edges, then
\[
 x\le y+z-2w+t+e,\qquad
 v=x+y+z-w+t\ge\max(2x+w-e,\ x+y+z-w).
\]
Consequently \(2v\ge3x+y+z-e\).

**Eight-faces with at least twelve facets have at least 60 vertices.**
A facet of dimension seven with nine sides is a product
\(\Delta^4\times\Delta^3\) of size 20. With at least ten sides
it has at least 30 vertices by the \(g\)-bounds and the two disjoint
facets argument above, without excluding a prism. With no disjoint
pair in the eight-face, \(g_2\ge6\) gives at least 64 vertices.
If there is a disjoint pair and no product facet, we have \(30+30\).

For a product facet \(A\) its degree is \(b-2\), and there
are at most \(b-3\) product facets including \(A\), by the
[product count](compact_angular_product_counts.md#eight-dimensional-parents).
Choose two nonproduct partners \(B,C\) disjoint from \(A\).
We can use \(e=3\). Indeed, an outside vertex receiving two
edges from \(A\) must be on eight of its nine side walls. The
two endpoints in \(A\) retain distinct seven-element subsets,
whose union has size eight by simplicity. In the
[forced path](compact_angular_four_three.md#the-forced-path)
notation the nine side walls are \(U,V,x_0\). Both
\(U\cup\{x_0\}\) and \(V\cup\{x_0\}\) are Lannér paths
of labels \(5,3,3,3\). Thus only \(U\cup V\) can occur.
Eight given sides determine at most one vertex in the eight-face,
and it receives at most four edges. This proves the allowance of three.

If \(y+z\ge62\), then \(2v\ge60+62-3=119\). Otherwise both
are 30 by parity. The equality case in the seven-dimensional
argument above forces each to be a prism over
\(\Delta^4\times\Delta^2\). Its facets have 15, 20 or 24 vertices.
Hence \(w\) is zero or one of these three numbers. For \(w\le20\)
we have \(v\ge80-w\ge60\). For \(w=24\) use \(v\ge40+24-3=61\).

**A nine-face has at least 88 vertices. If it has a disjoint
pair of facets it has at least 120.** Put \(m=9+b\) for its facet
count, so \(m\ge13\) by the [surplus bounds](compact_angular_surplus.md).
Without disjoint pairs every facet has \(m-1\ge12\) sides, whence
\(9v\ge13\cdot60\) and parity gives \(v\ge88\).
At \(m\ge14\) without disjoint pairs, \(g_2\ge10\) gives
\(v\ge10+32+60+4+2=108\).

Two disjoint facets of at least twelve sides already give 120.
Otherwise, in the presence of a disjoint pair, we need only treat
an eleven-sided facet \(A\). Such a facet is a mark by the
[eleven-facet theorem](compact_angular_eleven.md).
The [mark bounds](compact_angular_disjoint_child.md#counting-the-marked-facets)
give \(b\ge8\) and at most \(b-7\) marks. Of the \(b-3\) partners
disjoint from \(A\) at least five are therefore unmarked. Choose two
of those for \(B,C\). They each have at least 60 vertices.
Here \(e=0\). A vertex receiving two edges from \(A\) would
lie on nine original side walls of \(A\) by the same union argument.
Their normals are perpendicular to every retainer by the
[orthogonality of a mark](compact_angular_disjoint_child.md#the-eight-face).
The orthogonal complement has signature \((8,1)\), so cannot contain
nine normals with positive definite Gram. Hence
\(2v\ge3\cdot40+60+60=240\).

**A compact Coxeter chamber in dimension ten has at least 212
vertices.** The [whole-chamber inputs](compact_angular_disjoint_child.md#the-whole-chamber-and-the-two-published-inputs)
give a disjoint pair in both dimensions and at least sixteen facets
in dimension ten. In particular a compact Coxeter nine-chamber has
at least 120 vertices, also when obtained by development.

In the ten-chamber call a facet large if it has at least fourteen
facets of its own. It has at least 108 vertices by the preceding
nine-face bounds. A component consisting of one disjoint pair uses
at least \(2\cdot108\) vertices since both its endpoints are large.
If a large facet belongs to a larger nontrivial component, it
belongs to a path of two edges. By (*) this gives at least
\(108+88+88/5>212\) vertices. Otherwise every nonisolated node
has exactly thirteen facets and has degree at least two.

On these nodes meeting is transitive. Two facets both meeting a
third meet already inside that third facet, by the
[disjoint-pair bound](compact_angular_disjoint_child.md#consequences-for-the-existing-counts)
\(M(9,4)=0\). Hence the disjointness graph there is complete
multipartite. Three classes give at least 264 vertices. In two
classes each class has at least two members by the degree bound.
The union of two facets in one class uses at least
\(\lceil88+88/5\rceil=106\) vertices. The two unions are
disjoint, proving the lower bound.

The [implementation](compact_angular_sections8.py) uses \(S_n\ge v_n S_0\)
for the whole chamber. On each class of eight- or nine-faces
specified by surplus it sums the lower bounds using
\(\sum_j(d+1-2j)g_j\) for the vertex count. It does so both for
ordinary incidence and with the [common walk weight](compact_angular_weighted.md)
of a supporting face. These inequalities hold on each face before
any weighting. The class of surplus at least the dimension uses
the same bound for the whole range.

## Ordinary rows from the active graph

Let \(e\) count active edges and \(t\) tree components. Each
connected component with a cycle has at least as many edges as
vertices, so \(t\ge S_1-e\). Use each of the four linear prices
\[
 U=U_3+U_5,\qquad
 U_3\in\{M_{2,A_2},\,2M_{3,A_3}+M_{3,B_3}+M_{3,H_3}\},\qquad
 U_5\in\{M_{2,I_5},\,M_{3,H_3}\}.
\]
Each gives \(U\ge e\) by counting the possible witnessing triples
separately for the two labels. A least counterexample in dimension
ten cannot have a tree, since the developed chamber would have
dimension nine. Thus its rows are
\[
                              U-S_1\ge0.                       \tag{1}
\]
The row generator omits (1). An unrestricted search
in dimension ten must allow a tree developing into a compact
nine-chamber until dimension nine has been excluded separately.

Put \(a=n-1\). Each tree gives an \(a\)-chamber. At most
\(2(S_2-e)\) boundary panels are available for all such chambers
together, since both incidences of each active edge are either
glued or outside the trees. Every facet contains a boundary panel.
A nonright ridge can come only from the isolated tile of an
\(A_1+D\) triple with \(D\) a nonorthogonal pair, or from the
label-four tip of a \(B_3\) triple. Each such triple pays at
most once. Put \(\mathcal B=\{A_2,B_2,I_5,I_6,I_\infty\}\) and
\[
                      R=M_{3,B_3}+\sum_{D\in\mathcal B}P_{3,A_1,D}.
\]
From \(b_a t\le2(S_2-e)\) and \(at\le R\) we get
\[
     2S_2+(b_a-2)U-b_aS_1\ge0,\qquad R+aU-aS_1\ge0 .          \tag{2}
\]

### A vertex count for the same trees

At an original vertex \(p\), the tiles through it within one
component of the induced active graph share the same image of
\(p\) whenever that tree is developed. Each vertex of a developed
chamber is a tile vertex by convexity. We can upper bound the number
of surviving copies of \(p\) by summing the following charges over
the original spherical components.

| Component \(D\) | \(c_D\) |
|---|---:|
| \(A_1\) | 1 |
| \(A_2\), \(B_r\), \(F_4\), any \(I\) bin | 2 |
| \(A_r,\ r\ge3\) | 0 |
| \(D_r,E_r,H_3,H_4\) | 1 |

Indeed in rank at least three every simple or five bond in a
connected component lies in a connected triple there. Removing
the bonds of label four gives the indicated component counts except for
the zero on \(A_r\). For that path use its standard tangent cone
\(y_1\le\cdots\le y_{r+1},\ \sum y_j=0\). In each panel write
\(s\) for the tied adjacent entries and \(z_1,\ldots,z_{r-1}\)
for the remaining entries in order. The common metric has squared
norm \(2s^2+\sum z_i^2\). Adjacent panels agree pointwise on the
triple tie and put the tied pair on opposite sides of the
intervening entry. This is precisely the tangent development,
leaving other orthogonal components fixed. All insertion positions
occur. The union of the cones therefore contains the entire line
\(z_j=-2s/(r-1)\) with the other component coordinates zero.
The image of \(p\) is not a vertex. Counting all panels, even
those outside trees, now gives the unconditional rows
\[
                   \sum_D c_D M_{n,D}+v_a(U-S_1)\ge0 .        \tag{3}
\]

## A second descent inside every heavy section

Let \(J\) be a meeting pair of label \(m\ge4\). Its section \(Q\)
is a compact Coxeter chamber of dimension \(d=n-2\) by the
[two-normal projection](compact_angular_descent.md#passing-to-the-marked-faces).
Let \(o\) count its facets whose original wall is perpendicular
to both members of \(J\). The remaining facets are attached by
one simple bond to one end of \(J\). They occur only for \(m=4,5\).

For \(m=4\) a facet attached to \(J\) has only labels two and
four in \(Q\). For \(m=5\) its labels are two and ten.
These assertions include the case of two meeting attachments,
which requires \(m=4\) and opposite ends. Thus **each attached
facet \(A\) is itself Coxeter**. Indeed in \(Q\) every nonzero
contact to \(A\) is at least \(1/\sqrt2\), so two such neighbors
cannot meet together with it. With just one contact, projection
divides the other cosine by \(\sin(\pi/4)\) or \(\sin(\pi/10)\).
Only the former can give a positive result below one, necessarily
label four. With neither contact the angle is unchanged.

We will use the elementary fact that the complete wall system
of a compact chamber cannot split into two mutually orthogonal
nonempty sets. The normals span Lorentz space by taking the
walls at a vertex and one wall missing it. One summand in such
a splitting would be positive definite. Moving an interior
timelike point along its projection to that summand preserves
all strict inequalities until the light cone is reached, contrary
to compactness.

For \(m=4\), suppose \(o<b_{d-1}\). There must be attachments
since \(Q\) has at least \(b_d\) facets. Each attachment has
at least \(b_{d-1}\) neighbors, hence meets an opposite attachment.
The four original walls at such a pair of attachments give
\(F_4\). The common face has dimension \(d-2\) and is Coxeter
by the label-four pair in \(Q\). Every wall cutting this face
is perpendicular to all four original walls. Indeed a spherical
extension of \(F_4\) by a nonzero contact is impossible, since
the smallest inverse diagonal is four (the path \(3,4,3\))
and every contact is at least \(1/2\). Consequently \(o\ge b_{d-2}\).
If equality held, every one of the \(o\) walls would meet
each such pair and be perpendicular to it. Each attachment
belongs to some such pair. The perpendicular and attached
classes would split the normals of \(Q\) orthogonally, which
is impossible. Thus
\[
                     o\ge\min(b_{d-1},b_{d-2}+1).
\]

For \(m=5\) no two attachments meet. Thus \(o\ge b_{d-1}\)
if one exists, and \(o\ge b_d\) otherwise. When \(d=8\) we
can exclude \(o=10\). Every attachment \(A\) would meet all
ten perpendicular walls. If \(A\) meets one of them, \(B\),
at label ten in \(Q\), their six-dimensional section is Coxeter
and needs at least nine facets. These can only be the other
nine perpendicular walls. All nine are perpendicular to \(A,B\)
in \(Q\), by the label-ten projection test. Inside \(A\) this
makes its facet from \(B\) orthogonal to every other facet,
an impossible splitting. So all attachments meet every one
of the ten walls orthogonally in \(Q\), again impossible.
Here the projected label ten is a geometric statement inside
\(Q\), not an original \(I_5\) or \(I_6\) incidence.

### Linear rows

For \(D=B_2,I_5,I_6,I_\infty\) the preceding argument gives
\[
                    P_{3,D,A_1}-c(n,D) M_{2,D}\ge0,           \tag{4}
\]
with the following constants.

| \(n\) | \(B_2\) | \(I_5\) | \(I_6\) | \(I_\infty\) |
|---|---:|---:|---:|---:|
| 8 (control) | 6 | 7 | 9 | 9 |
| 9 | 8 | 9 | 10 | 10 |
| 10 | 10 | 11 | 11 | 11 |

Indeed a perpendicular facet extends \(J\) to exactly \(D+A_1\).
Labels at least six allow no attachment at all. Their two
weights multiply exactly the same geometric inequality.
For comparison the total facet count gives
\[
    P_{3,D,A_1}+\mathbf1_{D=B_2} M_{3,B_3}
       +\mathbf1_{D=I_5} M_{3,H_3}-b_d M_{2,D}\ge0,            \tag{5}
\]
since the two connected triples have one original heavy pair
each. The nonright ridge count specializes to
\[
 \sum_{U\in\mathcal B}P_{4,D,U}
 +\mathbf1_{D=B_2}(M_{4,B_4}+M_{4,F_4})
 +\mathbf1_{D=I_5} M_{4,H_4}-d M_{2,D}\ge0 .                 \tag{6}
\]
The two additional walls must lie in the same connected
component of the retaining rank-four diagram by the
[projected product test](compact_angular_ridges.md#linear-rows-on-the-ordinary-face-counts).
They either form a second pair or extend \(D\) to one connected
component. The listed types are all connected rank-four types
with a heavy bond. For two dihedral occurrences use their
ordinary independent label weights. No projected pair is
reclassified as an original pair.

Finally let \(j_D(T)\) count the bonds in \(T\) of class \(D\).
For label four these are the unique four bonds of \(B_r,F_4\).
For label five these are \(I_5,H_3,H_4\). Labels at least six
are isolated pairs in any spherical diagram containing them,
so the same bin weights apply at vertices. Counting the vertices
of each heavy section gives
\[
            \sum_T j_D(T)M_{n,T}-v_d M_{2,D}\ge0.             \tag{7}
\]
Equations (4)–(7) apply without any least-counterexample
assumption. The implementation skips (5) when (4) already implies
it, and checks that (6) is exactly the existing marked ridge row.

## Eight-dimensional control

The control uses the actual face lattice of the stored compact
eight-chamber, with seven-dimensional developments and
six-dimensional heavy sections. It constructs the active graph
from meeting triples. In a tree development it identifies two
boundary panels precisely along the flat chains computed above
and takes the resulting equivalence classes. These are the facets.
Indeed cells of the same facet connect across their sides, by
joining interior points in its relative interior along a path
avoiding the smaller cells. Conversely every flat chain lies in
one supporting plane.

The nonright triples give pairs of these classes. Repeated pairs
count once since two facets intersect in at most one ridge.
At an original vertex the copies in each tree are identified
along the active edges among the incident tiles, by the embedding
argument. A copy gives a vertex exactly when it belongs to seven
facet classes, by simplicity. The control compares these counts
with the bounds above. For each heavy section it uses the actual
Schur complement of the two-wall Gram, and compares the incidence
rows with direct counts of perpendicular facets, all facets,
nonright ridges and vertices. This checks the transfer on one
example. It cannot check the conditional exclusion of a tree
in a least ten-dimensional counterexample.
