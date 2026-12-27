# The extra wall of a four-simplex times a tetrahedron

These proposed rows strengthen the [surplus counts](compact_angular_surplus.md)
in the [ordinary](compact_angular_links.md) and
[weighted](compact_angular_weighted.md) LPs. They await independent
source review. They do not establish a dimension exclusion.

Consider any compact hyperbolic Coxeter chamber in dimension
\(n=8,9,10\), with no restriction on labels or lengths. Fix a
supporting \(m\)-face \(F\), \(7\le m\le n\), retaining the walls
\(J\). Work first with ordinary incidences inside \(F\). At a vertex
group the directions of \(F\) by the wall entering at the other end
of each edge. This restricts the [ambient groups](compact_angular_groups.md#partition-the-directions)
by deleting the directions in \(J\). Each group spans a simplex and
has size at most four. Two directions are in the same group precisely
when they span a triangle. We call a corner long if its polygon
has at least five sides.

## The two sets of sides

Let \(P_0\) be a seven-face of \(F\) combinatorially equivalent to
\(\Delta^4\times\Delta^3\).
Write \(K\supseteq J\) for the original walls retaining it, and \(A,B\)
for the five and four original side walls, respectively. Its twenty
vertices have the wall sets
\[
               p_{ij}=K\cup(A-i)\cup(B-j),\qquad i\in A,\ j\in B.
\]
We identify a vertex with its incident walls. All diagram calculations
use the original chamber. We will prove that a **unique** \(R\in K\)
extends \(B\) to a Lannér diagram \(U\), and that one more vertex
appears on releasing \(R\).

Recall the [small Gram comparisons](compact_angular_surplus.md#two-small-gram-calculations).
A meeting set has positive definite Gram and conversely. Every minimal
empty set in the chamber is Lannér of order at most five. In \(K\cup A\)
any such set must include \(A\), so \(A\) itself is Lannér. Likewise
for \(B\) we obtain either \(B\) itself or \(B\cup\{R\}\). The first
possibility contradicts the [five- and four-node comparison](compact_angular_surplus.md#the-incompatible-pairs),
since every union of proper subsets of \(A,B\) meets. Hence \(B\) is
spherical and we can fix one such \(R\).

For a Lannér diagram \(C\) write \(d_C(v)\) for the maximum inverse
diagonal at \(v\) over its proper subdiagrams containing \(v\).
Write \(s_C(v)\) for the Schur pivot on eliminating \(C-v\) from \(C\).
For five nodes every \(d_C(v)\ge8/5\). At most one node has \(d_C(v)<4\).
It is the far tip of a path with labels \(5,3,3,3\) or the node opposite
the double bond in a five-cycle with one double bond. In both cases
\(s_C(v)<-1\), as computed in the small Gram comparisons.

There is a bond from \(A\) to \(U\), since their spans cannot contain
orthogonal timelike vectors. All bonds from \(A\) to \(B\cup K\)
use the same node \(x\) of \(A\). Indeed each outside wall meets
every proper subset of \(A\), so an endpoint on \(A\) has
\(d_A(x)<4\) by the Schur complement and the minimum bond cosine \(1/2\).
More generally, take any set \(W\subseteq (U-b)\cup(K-\{R\})\) for
some \(b\in B\). Let \(u\) be the vector of bond cosines from \(x\)
to \(W\), using zero for orthogonality. The proper subset attaining
\(d_A(x)\) meets \(W\), whence
\[
                   d_A(x)u^\top G_W^{-1}u<1.                 \tag{1}
\]
All entries of the inverse are nonnegative. In particular a neighbor
of \(x\) in \(W\) has inverse diagonal strictly below \(5/2\).

There is just one neighbor \(y\) in \(U\). If there were two, \(y,z\),
we could put \(y,z,R\) and a connected triple through one of \(y,z\)
in at most four nodes of \(U\). Indeed if \(R\) equals either neighbor
take a triple through that neighbor. Otherwise two of the three
nodes are at distance at most two, since three disjoint closed
neighborhoods of size at least two cannot fit in five nodes. Extend
their short path to a connected triple if necessary. There is still
a \(b\in B\) to omit. The triple gives inverse diagonal at least
\(3/2\) at one neighbor, and the other has diagonal at least one.
Thus (1) would give \(1>(8/5)(3/2+1)/4=1\). The same argument with a
triple through \(y\) in \(U\), adjoining \(R\) and any \(w\in K-\{R\}\),
forbids a second contact at \(w\). The only cross bond is \(xy\).

If \(s_U(y)<-1\), eliminating \(A-x,U-y\) leaves a negative definite
two-by-two matrix, since \(s_A(x)<-1\) and the cross cosine is below
one. This is impossible in Lorentz signature. In particular \(d_U(y)\ge4\).
By (1) such a large inverse diagonal can only occur on deleting \(R\)
from \(U\), since all other single deletions retaining \(y\) give
diagonals below \(5/2\), and passing to a smaller subdiagram only
decreases a diagonal. Consequently \(y\in B\).

## The forced path

We give the remaining short diagram check. As in the small Gram
comparisons, if all bonds of \(U\) have labels three or four then
it is a five-cycle with one double bond. Number the cycle with
the double bond \(1,2\). The endpoints are excluded by their centered
triples with diagonal four. Every triple through \(y\) can be used
in (1) by adjoining \(R\) and omitting an unused member of \(B\).
For \(y=3\), deleting either 4 or 5 gives inverse diagonal four,
on \(F_4\) or \(B_4\), respectively. At least one deletion is
allowed. The case \(y=5\) follows by reflection. For \(y=4\) the
two deletion types give diagonals \(12/5\) and 2, contradicting
\(d_U(y)\ge4\).

Otherwise a bond of label at least five belongs to a connected
four-node proper subdiagram. This must be \(H_4\), so the label
is five. Every connected triple containing the five is \(H_3\),
with minimum inverse diagonal \((5+\sqrt5)/2>5/2\). Thus \(y\)
is at distance at least two from the nearer end of that bond.
At distance three the graph must be a path with labels \(5,3,3,t\)
ending at \(y\). If \(t\ge4\) the last triple has terminal diagonal
at least three, and if \(t=3\) the tip has \(d_U(y)=8/5\). Both are
impossible. At distance two the four nodes from the five through
\(y\) form \(H_4\). Its least inverse diagonal is \(6+2\sqrt5\),
so this set must be \(B\). Number it \(1,2,3,4=y\) starting at the five.

If \(R\) meets any of nodes \(1,2,3\) by a bond, then \(U-y\)
is connected and is again \(H_4\). The bond from \(y\) to 3 gives
\(s_U(y)\le1-(6+2\sqrt5)/4<-1\), already excluded. Thus \(R\)
attaches only to \(y\) and does so by a simple bond, by the centered
triple test at \(y\). We have proved
\[
       U=(1\ \overset{5}{-}\ 2\ -\ 3\ -\ 4\ -\ 5),
                \qquad y=4,\quad R=5.
\]
The unmarked bonds are simple. Deleting node 1 gives \(A_4\) with
diagonal \(12/5\) at \(y\), forcing \(d_A(x)<5/3\) by (1).
In particular \(A\) is also the path \(5,3,3,3\) with \(x\) its
far tip, since the eligible cycle node has centered diagonal two.
Both \(A-x\) and \(B\) are \(H_4\).

This also proves \(R\) is orthogonal to every other wall \(w\in K\).
Indeed a bond \(Rw\) would extend \(U-1\) to at least the simple
five-node path with \(y\) in its middle, giving diagonal at least
three in (1). Here and above inverse diagonals can be bounded
below by deleting bonds or lowering labels, by the nonnegative
series for the inverse Gram.

If another \(R'\) worked, it would attach at the same far end
\(y\) of \(B\). Then \(y\) would have neighbors \(3,x,R,R'\)
in a meeting set. The simple four-arm star already has zero
central pivot, a contradiction. This proves uniqueness.

## What happens at the vertices

The set \(B\cup(K-\{R\})\) is spherical. Otherwise a minimal empty
subset would contain all of \(B\) and at most one further node,
contrary to uniqueness. It is orthogonal to \(A-x\), so we get
the vertex
\[
                    q=(K-\{R\})\cup(A-x)\cup B .
\]
At \(p_{ij}\), releasing any of \(A-i\) acquires \(i\), and releasing
any of \(B-j\) acquires \(j\). The first group cannot grow. For the
second to grow we must release \(R\), since otherwise the new
vertex would contain \(U\). This works exactly at \(p_{xj}\),
with endpoint \(q\), because \(B\cup\{x\}\) is nonspherical by
the \(H_4\) diagonal at \(y\). Thus at the other sixteen vertices
the second group has size three even in the ambient chamber.

Call a pair of groups of sizes four and three in \(F\) good if
all twelve transverse corners are quadrilaterals. Such a pair
determines a unique product \(P_0\) in \(F\). Release those seven
directions and keep every other wall. The initial vertex, its
seven neighbors and the twelve fourth vertices have exactly the
displayed wall sets \(p_{ij}\), by the [quadrilateral test](compact_angular_gale.md#reading-off-the-groups-and-quadrilaterals).
They exhaust their degrees within this connected seven-face,
since every fixed row and column forms a clique. The wall sets
therefore give the full product. Conversely the product supplies
a good pair at every vertex where its groups in \(F\) have
sizes four and three.

Write \(P\) for the number of these products in \(F\). Of these
let \(I\) count those with \(R\notin J\), so \(q\) is in \(F\).
The other \(P-I\) keep \(R\). Each product contributes sixteen
good pairs at \(p_{ij}\) with \(i\ne x\). At its four vertices
\(p_{xj}\) it contributes a pair of fours if \(R\) is released,
and a good pair with a truncated second group if \(R\) is kept.

Each unordered pair of fours at a vertex receives at most one
such product. The two full groups determine their sets of five
sides, including their entering walls. The entering wall \(x\)
on the \(A\) side is the unique node with \(d_A<4\), whereas on
the \(U\) side the entering wall \(j\) differs from its unique
such node \(R\). This determines the order, \(R\), and the seven
directions to release.

For a product releasing \(R\) the sixteen polygons retaining
\((K-\{R\})\cup(A-\{x,i\})\cup(B-j)\), with \(i\ne x\), have
consecutive vertices \(q,p_{xj},p_{ij}\). At \(p_{xj}\) the two
directions belong to distinct groups. A fourth vertex completing
a quadrilateral would contain \(B\cup\{x\}\). Thus all sixteen
polygons are long. They give sixteen distinct long corners at
\(q\), four at each \(p_{xj}\), and one at each \(p_{ij}\) with
\(i\ne x\). At the latter vertex the long corner uses \(x,R\).
Consequently there is at most one good pair at any vertex.
Indeed two candidate pairs require dimension ten with groups
\(4,3,3\), in which case \(F\) is the chamber and \(R\) lies
in the other three, contradicting goodness of that pair.

At \(q\) the four directions in \(B\) form a group acquiring
\(R\). All its sixteen corners against \(A-x\) are long, so \(q\)
cannot support a good pair. Any such pair would have to use
the group \(B\), since \(m\le10\), and any other three must
meet \(A-x\). Also \(q\) cannot serve as a vertex \(p_{xj}\)
receiving two fours from a released product. Such a pair has
at least twelve transverse quadrilaterals from the product,
whereas a second four at \(q\) would meet \(A-x\) in at least
two directions and give at least eight long corners against \(B\).

At most two released products give the same \(q\). Its diagram
contains \(A-x,B\) as entire \(H_4\) components, since a spherical
connected extension of \(H_4\) is impossible. There is room for
only two such components. Given their order, the \(B\) directions
determine \(R\), and after releasing one of them at \(q\) a direction
of \(A-x\) determines \(x\). This recovers the product. Two products
at the same \(q\) therefore use different groups of four.

## Linear inequalities

In the supporting face let \(D\) count pairs of fours, \(V\) vertices
with a four and a three, \(G\) all pairs of a four and a three, and
\(L\) long corners. Let \(S_3,S_4\) count full ambient groups of the
indicated sizes surviving intact, and \(N\) ambient fours truncated
to threes. All group counts are taken at vertices. We have
\[
\begin{aligned}
 0\le I\le P,\qquad 4I&\le D,& 4(P-I)&\le N,\\
 20P-4I&\le V,&16P&\le S_3,\\
 20P+5I&\le S_4 .
\end{aligned}
\]
Indeed there are \(20P-4I\) distinct good vertices, of which
\(16P\) carry full threes. Count one four at each good vertex,
two at each of \(4I\) distinct receiving vertices and one per
released product at its \(q\).

For \(a=0,4\) the long corners satisfy
\[
                L\ \ge\ aD+V-20P+(44-9a/2)I .              \tag{2}
\]
Start by charging \(a\) at each pair of fours, using the
[four-long-corner bound](compact_angular_surplus.md#two-groups-of-four-at-a-vertex).
Charge one at each vertex counted by \(V\) without a good pair.
These two sets of vertices are disjoint. This gives
\(aD+V-20P+4I\). At the sixteen good vertices per released product
we can charge one more each, and at the four receiving vertices
we can charge another \(4-a\) each. Each extra vertex \(q\)
allows at least \((16-a)/2\) more per product. Indeed with two
products it was charged \(a\) and with one it was charged at
most \(\max(1,a)\). These three sets are disjoint, proving (2).
In dimension ten we also use
\[
                     L\ge4D+G-20P+10I .                    \tag{3}
\]
Charge each bad pair separately, which uses disjoint transverse
corners, and omit the additional sixteen charges at good vertices.
The extra vertex still allows six more per product since it was
charged at most four. Here \(I=P\).

All counts can be summed with the common nonnegative
[walk weight](compact_angular_walks.md#the-common-weights-on-subfaces)
of \(F\). If \(R\in J\) and \(|J|\ge2\), its orthogonality to
\(K-\{R\}\) makes \(J\) disconnected and the weight zero.
Consequently **\(I=P\) in every weighted slice except \(m=n-1\)**,
including the ordinary whole chamber. At \(m=7\) necessarily
\(I=0\), so the weighted product count vanishes for \(n\ge9\).
For \(n=8,m=7\) use \(S_3\ge16P,\ N\ge4P\).

The [row generator](compact_angular_four_three.py) uses the existing
seven-dimensional product column for \(P\) and the survivor columns
for \(S_3,S_4,N\). For \(m\ge8\) it sums the top-dimensional vertex
partitions over every surplus \(3\le b\le m\), including the pooled
class \(b=m\). The only smaller-surplus column is the already
excluded product \(44\) in dimension eight. Each partition contributes
its pairs to \(D,G\), its indicator to \(V\), and
\(\binom m2-\sum_{a\text{ in the partition}}\binom a2\) to \(L\)
before subtracting four per quadrilateral. For facets it eliminates
\(4I\) by comparing each upper bound to \(0,4P-N,20P- V\).
This adds no columns and preserves all parent rows. The control
reconstructs the required counts separately on the chamber and
each facet of the stored eight-dimensional example.
