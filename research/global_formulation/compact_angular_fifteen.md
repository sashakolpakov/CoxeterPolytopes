# Disjoint pairs at fifteen facets

**Proposal pending independent review.** Suppose \(P\) is a compact
hyperbolic Coxeter nine-chamber with fifteen facets. Its graph of
disjoint facets has at most five edges. If there are five, at least
two nodes have degree two. Every facet with thirteen sides has at
most four disjoint pairs of its own. These restrictions use no
classification of chambers with a prescribed number of sides.

For a simple polytope \(X\), let \(D(X)\) denote the number of
disjoint pairs of its facets. A *product* below means a seven-face
\(\Delta^4\times\Delta^3\), and a *prism* means a seven-face
\(\Delta^1\times\Delta^3\times\Delta^3\), both combinatorially.
We use the [absence of eight-faces with eleven sides](compact_angular_disjoint_child.md#consequences-for-the-existing-counts)
inside \(P\). In particular every node of its disjointness graph
has degree at most two. By [prism rigidity](compact_angular_prism_rigidity.md)
every prism would lie in such an eleven-sided eight-face, so there
are no prisms.

## Why a product would leave an ideal point

Use unit outward normals, identified with the corresponding walls.
Suppose there is a product. By the [forced path](compact_angular_product_counts.md#products-are-pairwise-disjoint)
its two retaining walls are \(E,R\). Its nine side labels are two
orthogonal \(H_4\) paths \(U,V\) numbered from their five-bonds
and one wall \(x\). The three additional bonds are
\(xu_4,xv_4,Rv_4\), all simple. The wall \(E\) is perpendicular
to all ten others. Set
\[
       \phi=(1+\sqrt5)/2,\qquad r=\sqrt\phi .
\]
In \(E\) take the two vertices \(Q\) on \(U,V\) and \(P_0\)
on the product omitting \(u_1,v_1\). They are the
[two selected vertices](compact_angular_product_counts.md#height-and-component-energy).
Their eight incident side walls form \(H_4+H_4\) and \(E_8\),
respectively. With hats denoting dual bases in the path spans, the
[two-block coordinates](compact_angular_mark_transfer.md#geometric-inputs-and-the-three-vertices)
give
\[
 \begin{aligned}
 -Q\cdot P_0&=\phi^6,&
 x&=\phi rQ-(\widehat u_4+\widehat v_4)/2,\\
 -Q\cdot R&=r,& -Q\cdot x&=\phi r,\\
 -P_0\cdot u_1&=r,& -P_0\cdot v_1&=\phi r .
 \end{aligned}
\]

As in the [whole nine-chamber argument](compact_angular_min_vertices.md#the-whole-nine-chamber),
the wall entering on releasing \(E\) at \(Y=Q,P_0\) has normal
\[
          c_Y=\kappa_Y Y-\sqrt{1+\kappa_Y^2}\,E,\qquad
          \kappa_Y>0 .
\]
Indeed the two spherical blocks at \(Q\), and the block at \(P_0\),
have no connected spherical extension, so the new normal is in
the plane of \(Y,E\). Its two indicated contacts are
\(\kappa_Y r,\kappa_Y\phi r\). The first is at least \(1/2\).
Consequently \(c_Q,c_{P_0},E\) are pairwise disjoint, since
\[
 c_Q\cdot c_{P_0}\le
  \kappa_Q\kappa_{P_0}(1+4\phi-\phi^6)\le-\phi .
\]
Each already has two disjoint partners. Both contacts are therefore
strictly below one. Since the first is below \(1/\phi<1/\sqrt2\),
it equals \(1/2\). Thus \(\kappa_Y=1/(2r)\) at both ends.

The twelve sides of \(E\) are \(R,U,V,x\) and two more walls.
Inside \(E\), \(R\) is disjoint from precisely those two further
sides, since the product has the nine stated labels. They exhaust
the [two-pair allowance for twelve sides](compact_angular_facet_transfer.md#an-eight-face-with-twelve-facets).
In particular each further wall \(T\) meets every member of \(U,V,x\)
on \(E\).

Consider the midpoint
\[
    X=(Q+P_0)/M,\qquad M=\sqrt{2+2\phi^6}=2\sqrt{4\phi+3},
    \qquad Z=\sqrt{4\phi+1}.
\]
The vector \(X-E\) is future null. It has nonpositive products
with \(E,R,U,V,x\) and with both \(c_Y\), since
\(-X\cdot Y=M/2>Z\). For either remaining \(T\) put
\(t=-T\cdot E,\ b_Y=-T\cdot c_Y\), all nonnegative. Then
\[
       -T\cdot X=\frac{2Zt+2r(b_Q+b_{P_0})}{M}.
\]
This is at least \(t\) if \(t=0\) or either \(b_Y\) is positive,
since any positive contact is at least \(1/2\), \(t<1\) and
\(M-2Z=4/(\sqrt{4\phi+3}+Z)<1<r\).

It remains to exclude \(t>0,\ b_Q=b_{P_0}=0\). In this case
\(-T\cdot Q=Zt\). Let \(p\) list the eight nonnegative contacts
of \(T\) with \(U,V\), and let \(C\) denote the inverse unit Gram
of \(H_4\). Decomposing \(T\) in the orthogonal spans of
\(Q,E,U,V\) gives
\[
             p^\top(C\oplus C)p=1+4\phi t^2 .
\]
Some \(p_i\ge1/2\). For each \(i\), meeting on \(E\) gives
\(p_i^2+t^2<1\), hence \(t\le\phi/2\) by the Coxeter labels.
The right side is at most \(2\phi^2\).
The [inverse diagonals](compact_angular_disjoint_child.md#three-vertices-and-a-midpoint)
at the first three nodes are all greater than \(8\phi^2\), while
the fourth is \(4\phi^2\). All entries are positive. Thus only
terminal contacts can occur. A single double bond would force
\(t=\phi/2\), violating \(p_i^2+t^2<1\). The remaining possibilities
are one simple contact with \(t=1/2\), or two with \(t=\phi/2\).
If \(j\) counts these simple contacts, the formula for \(x\) gives
\[
                   -T\cdot x=\phi r Zt-j\phi^2 .
\]
For \(j=1\) this is \(\phi^2/[2(rZ+2\phi)]\), strictly between
zero and \(1/2\). For \(j=2\) it is \(\phi^2(rZ/2-2)<0\).
Both follow from \(r^2 Z^2=4\phi^2+\phi<16\), and both are
impossible. Thus \(X-E\) satisfies all fifteen wall inequalities,
contradicting compactness. No product occurs.

## Thirteen sides in dimension eight

Let \(F\) be an eight-face with thirteen sides and no product
facet in any compact Coxeter chamber of dimension \(n=8,9,10\).
We first show \(D(F)\le5\), with equality requiring a prism.
Its disjointness graph has degree at most two, since each seven-face
has at least ten sides in the absence of products.
A degree-one node has eleven sides, allowing [at most three disjoint
pairs](compact_angular_prism_rigidity.md#eleven-facets-in-dimension-seven).
A degree-two node has ten sides, allowing at most one disjoint pair
by the [seven-face count](compact_angular_fourteen.md#three-disjoint-pairs-force-a-missing-set-or-intersecting-prisms).

In any facet the graph edges avoiding its disjoint neighbours survive
as disjoint pairs. If \(D(F)\ge5\), a degree-two node must have two
degree-two neighbours not joined to one another, since these neighbours
must cover at least four edges. A degree-one node cannot have a
degree-one mate and cannot be adjacent to a degree-two node either.
Thus the nontrivial components are cycles of length at least four.
The same covering argument gives \(D(F)\le5\). At equality there
is a single five-cycle, with eight isolated labels \(I\).

The meeting graph on the five distinguished facets is again a
five-cycle. Each such facet \(Y\) has ten sides, with its two
meeting neighbours giving its unique disjoint pair. It has exactly
32 vertices by the seven-face count above. Each intersection with
a meeting neighbour has eight sides labelled by \(I\). Its two
simplex blocks have sizes \(5,3\) or \(4,4\), giving 15 or 16 vertices.
Label the meeting-cycle edges by these sizes.

Two consecutive 16s would cover their common \(Y\), making it a
prism by [matching the leaving edges](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions).
Assume no prism occurs. The odd cycle then has two consecutive 15s.
Their triples of labels are disjoint. Indeed the two vertices of
their common \(Y\) outside the indicated sides have degree seven.
By the [size-32 argument](compact_angular_small_facets.md#facet-sizes-in-a-seven-face-with-32-vertices)
each has at most three edges to each side, releasing labels of its
triple. Thus both triples occur as disjoint sets of three releases.
The two complementary five-blocks in \(I\) therefore have just two
labels in common.

Now each of the five distinguished facets has a vertex off its two
meeting neighbours. These five vertices are distinct, and each
carries seven labels of \(I\). Its omitted label must belong to
both five-blocks, since each five-block is an ambient missing set
by the [five-wall rule](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).
Only two omissions are possible, and each seven-subset of \(I\)
defines at most an edge in \(F\). This allows at most four vertices,
a contradiction.

### A prism would force a triangle of disjoint pairs

Suppose \(D(F)=5\). The preceding argument gives a prism facet
\(Y\) of \(F\). By [prism rigidity](compact_angular_prism_rigidity.md#closing-the-eight-face)
\(Y\) is the central \(x\)-side of an eight-face \(M\) with eleven
sides, called a mark. In that argument \(x\) is denoted by \(h\).
In particular \(F\ne M\), which already excludes \(n=8\).

Let \(K\) be the \(n-7\) original retaining labels of \(Y\).
The retainers of \(M,F\) are respectively \(K-\{x\}\) and
\(K-\{z\}\) for distinct \(x,z\), by simplicity. They have a common
nine-dimensional parent \(T\) retaining \(K-\{x,z\}\). In dimension
nine this is the chamber, and in ten it is the facet of the one
remaining label. Thus \(F\) is the \(x\)-facet of \(T\) and \(M\)
its \(z\)-facet. Work with unit normals in the Lorentz span of \(T\).
The normal \(e\) of \(M\) is the normalized projection of \(z\).
The original normal \(x\) stays unchanged and is perpendicular to
\(e\), since every side of a mark is perpendicular to all its
retainers.

The [two selected vertices \(P_1,P_2\)](compact_angular_mark_transfer.md#geometric-inputs-and-the-three-vertices)
of \(M\) both lie on \(x\), with \(-P_1\cdot P_2=2\phi^6-1\).
The [nine-parent argument](compact_angular_disjoint_child.md#the-nine-dimensional-parent)
gives two further facets of \(T\) with projected unit normals
\[
     c_i=\kappa_i P_i-\sqrt{1+\kappa_i^2}\,e,\qquad
     \kappa_i\ge1/(2\sqrt\phi).
\]
They are disjoint from \(M\), and
\[
          c_1\cdot c_2
          \le\kappa_1\kappa_2(1+4\phi-\phi^6)\le-\phi .
\]
On the other hand \(c_i\cdot x=0\). In particular both of these
facets meet \(F\). Indeed their two-by-two Gram with \(x\) in
the projected space is the identity. In dimension ten this gives
a positive definite original Gram on adjoining the one retainer
of \(T\), by the Schur complement. The [original meeting test](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls)
therefore applies in both dimensions. No Coxeter assumption on
\(T\) is needed.

The restrictions to \(F\) of \(M\) and the two further facets are
three distinct pairwise disjoint sides, giving a triangle. This
contradicts the five-cycle already forced at equality. Thus
\(D(F)\le4\) for every thirteen-sided eight-face without a product.

## The disjoint pairs of the chamber

Write \(p=D(P)\). Degree-one nodes have thirteen sides, allowing
four disjoint pairs. Degree-two nodes have twelve sides, allowing
two. Suppose \(p\ge6\). At every degree-two node its neighbours
must cover at least four edges, forcing \(p=6\) and both neighbours
of degree two and nonadjacent. This precludes degree-one nodes
since two degree-one mates could cover only one edge from the
perspective of either one. The only possibility is a six-cycle
and isolated nodes. Opposite nodes of the cycle meet and have
four different disjoint neighbours. Their seven-face has at most
\(15-2-4=9\) sides, impossible without a product. Thus \(p\le5\).

Suppose \(p=5\) and the graph is a matching. In an endpoint facet
the four surviving pairs exhaust its allowance. Two ends from
different pairs therefore meet in a seven-face with exactly eleven
sides, where the three surviving pairs again exhaust the allowance.
Choosing an end from a third pair gives a six-face with nine sides
and the two remaining disjoint pairs. These counts follow by dropping
the chosen label and exactly its one mate at each step.

In the [Gale description](compact_angular_surplus.md#three-extra-facets)
of that six-face a missing pair forces \(k\le2\). If \(k=2\),
the two pairs require four singleton runs on a pentagon, leaving
a run of five. Its union with an adjacent run violates the five-wall
rule. Hence \(k=1\) and the blocks are \(2,2,5\). The five unpaired
labels form a single ambient Lannér diagram \(D\), independent of the
three choices. Every choice of one end from each of the five pairs
meets any four members of \(D\), by the product description.

Each pair must have a bond to \(D\), since their spans both contain
timelike vectors. All contacts must use the unique possible site of
\(D\) with [maximum proper inverse diagonal below four](compact_angular_surplus.md#two-small-gram-calculations).
Choose one contacting end per pair. These five ends meet together
with that site. The sum of squared contact cosines is at least
\(5/4\), contradicting positive definiteness even after erasing
all bonds between the ends. This excludes a matching of size five.
At \(p=5\) every degree-two node must have at least one degree-two
neighbour, since the neighbours have to cover at least three edges.
There are therefore at least two such nodes.

## Consequences for the LP counts

For a whole nine-chamber write \(G_j(d,b)\) for the sum of \(g_j\)
over \(d\)-faces with \(d+b\) sides, using one common nonnegative
ordinary weight. In particular \(g_2=\binom b2-D\).
On the original counts the argument gives
\[
 \begin{aligned}
     G_2(9,6)&\ge10G_0(9,6),\\
     2G_2(9,6)+G_0(8,4)&\ge22G_0(9,6).
 \end{aligned}
\]
Indeed when the chamber has fifteen facets the degree-two nodes
are precisely the facets with twelve sides. At every other facet
count the first row vanishes and the second has nonnegative slack.

For \(8\le m\le n\) sum the pointwise thirteen-side bound on all
eight-faces inside every supporting \(m\)-face with its common
nonnegative [walk weight](compact_angular_weighted.md). Include
the ordinary sum at \(m=n\). Use \(G_j^{(m)}(8,5)\) for these
sums and \(A_{m,5}\) for the equally weighted
[count of thirteen-sided eight-faces containing a product](compact_angular_min_vertices.md#linear-comparisons).
Then
\[
         G_2^{(m)}(8,5)+3A_{m,5}\ \ge\ 6G_0^{(m)}(8,5).
\]
Indeed \(g_2=10-D(F)\ge6\) without a product. Even with a product
\(g_2\ge3\). Otherwise Macaulay
would give \(g_3,g_4\le2\) from \(g_2\le2\), whence at most
\(37+10+6+2=55\) vertices, below the
[eight-face minimum of 64](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions).
The coefficient three pays once for each such eight-face, irrespective
of how many products it contains. The
[existing coordinate](compact_angular_min_vertices.py) is
\(\mathtt{eight\_with\_product\_}m\mathtt{\_5}\) without a walk
prefix. Only the two \(G\)-entries take the walk prefix when \(m<n\).
