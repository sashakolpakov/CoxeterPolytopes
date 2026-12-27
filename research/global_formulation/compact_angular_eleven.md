# An eight-face with eleven facets must have a disjoint pair

This is a proposed restriction on the [face counts](compact_angular_links.md),
pending independent review. It uses the original diagrams of compact
hyperbolic Coxeter chambers in dimensions eight through ten.

**Claim.** If an eight-face has eleven facets, two of them are disjoint.
Consequently the [eight-face calculation](compact_angular_disjoint_child.md#the-eight-face)
identifies its entire diagram and shows that its eleven side walls are
orthogonal to every original wall retaining it.

Let \(K\) be the original walls retaining the face, so \(|K|\le2\).
Identify each facet with its additional original wall. Assume every
pair of facets meets. We use the [Gale runs](compact_angular_surplus.md#three-extra-facets)
of the eleven facets. The minimal empty sets are exactly the unions
of \(k\) consecutive runs out of \(2k+1\), with \(1\le k\le5\).
Write \(AB\) for the union of runs or individual walls.

## Diagram tests

Every collection containing no minimal empty set meets together
with \(K\), hence is spherical. Each minimal empty set extends to
an ambient Lannér diagram by adjoining some subset of \(K\). In
particular a set of size five needs no extension, by the
[five-wall rule](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).
All diagrams below are ambient. No Coxeter property of the eight-face
is assumed.

We recall the [small Gram comparisons](compact_angular_surplus.md#two-small-gram-calculations).
Use unit normals and write \(d_A(x)\) for the largest inverse diagonal
at \(x\) on a proper subset of a Lannér diagram \(A\). Write \(s_A(x)\)
for the Schur pivot after eliminating \(A-x\). In a spherical diagram
we may lower labels or erase bonds when bounding an inverse diagonal
from below. If a bond joins two disjoint spherical subdiagrams in a meeting
set, the product of the two endpoint inverse diagonals must be
strictly below four. Indeed keep just this bond between them and
use its cosine at least \(1/2\). More generally the contribution
against a node from neighbors of inverse diagonals \(d_i\) in one
block is at least \(\sum_i d_i/4\), since every inverse entry is
nonnegative.

On a five-node Lannér diagram \(A\) every \(d_A(x)\ge8/5\).
At most one node has \(d_A(x)<4\). It is either the far tip of
the path \(5,3,3,3\), or the node opposite the double bond of a
five-cycle. Removing it leaves \(H_4\) or \(F_4\), respectively.
Neither of these admits a connected spherical extension. Thus any
single outside node meeting every proper subset of \(A\) can have
a bond to \(A\) only at this exceptional node.

Here are useful details about the shapes. A five-node Lannér diagram
is a cycle with one double bond, a path \(5,3,3,t\) for
\(t\in\{3,4,5\}\), or the fork obtained from the path
\(1,2,3,4\) of type \(H_4\) starting at the five by adding one
simple leaf at 3. Indeed a tree must contain a five by the
[tree test](compact_angular_omitted.md#two-elementary-diagram-facts),
and every connected four-node subset through that bond is \(H_4\).
This forces the path or fork shown. In a cycle a five would be
internal in a four-node path, and two doubles give an affine
subpath. A cycle of simple bonds is itself affine.

## Three simplex factors

For \(k=1\) the dimensions of the three factors are between two and
four, since there is no disjoint pair. They are \(4,2,2\) or \(3,3,2\).
Any proper subsets of the three side sets meet simultaneously with
all of \(K\).

**The product \(4,2,2\).** Call the sets \(A,B,C\), with \(|A|=5\).
Extend \(B,C\) minimally to Lannér diagrams \(B',C'\) using walls
in \(K\). There must be a bond from \(A\) to each of \(B',C'\),
since two timelike spans cannot be orthogonal. All bonds out of \(A\)
use its one exceptional node \(x\). If we can choose distinct targets
in \(B',C'\), keep each target and one neighbor in its respective
diagram. This uses at most two walls from each triple. Each target
has inverse diagonal at least \(4/3\) on the union, so these two
contacts together would cost at least
\[
                    (8/5)(4/3+4/3)/4>1 .
\]
Thus there is a single target \(y\in B'\cap C'\subseteq K\).

Choose a connected triple through \(y\) in each of \(B',C'\).
If they share only \(y\), the two triples give inverse diagonal
at least three there, since each contributes at least \(1/3\)
to the Schur elimination at \(y\). If they share a second wall
\(z\in K\) and \(y,z\) are nonadjacent, the two triples form a
nonspherical four-cycle. Otherwise extend the edge \(yz\) within
each diagram by two of its three ordinary nodes keeping connectivity.
Retain just a spanning tree on each extension containing \(yz\).
Eliminating the two new nodes contributes at least \(1/3\) in
total to the two diagonals, whether they form a path or two leaves.
If the combined contributions at \(y,z\) are \(u,v\), then
\(u+v\ge2/3\). The final pivot at \(y\) is at most
\[
                1-u-\frac{1}{4(1-v)}
                    \le\frac13+v-\frac{1}{4(1-v)}\le\frac13 .
\]
In all spherical cases the resulting diagonal at \(y\) is at least
three. Its product with \(d_A(x)\) is too large.

**The product \(3,3,2\).** Call the four-node sets \(B,C\) and
the triple \(D\). Extend \(B,C\) minimally to ambient Lannér
diagrams. Each extension is either unnecessary or adds one
retaining wall.

For a five-node extension with retainer \(y\), let \(\delta\) at
a node denote the maximum inverse diagonal on deleting one of the
four ordinary nodes other than the given node. It is at least
\(3/2\), since one can keep a connected triple through that node.
The possibilities with \(\delta<8/3\) are as follows.

* On the cycle only the node opposite the double can qualify.
  Its centered triple gives at least two. The endpoints of the
  double have diagonal at least four on a centered triple. At
  either remaining node two different deletions give at least
  four, as in the [forced-path calculation](compact_angular_four_three.md#the-forced-path).
* On a tree the far simple tip of \(5,3,3,3\) can qualify.
  Any node in an \(H_3\) has diagonal at least
  \((5+\sqrt5)/2\) on that triple. A terminal bond of label
  at least four at the far end gives diagonal at least three
  on the last triple.
* The only other possibility is node 4 of \(H_4\), with the
  remaining fifth node equal to \(y\), since deleting that node
  gives the large \(H_4\) diagonal. In the fork the pivot at 4
  is below \(-1\), since eliminating the other \(H_4\) subtracts
  one quarter of an inverse diagonal exceeding eight.
  On the path the final bond to \(y\) must
  be simple by the centered triple. Here \(\delta\ge12/5\)
  on deleting 1.

Except in the last path case all the listed pivots are below
\(-1\). Only the far simple tip can have \(\delta<2\).
There are at most two qualifying nodes, and two must be adjacent.

If both extensions are unnecessary the
[four-node comparison](compact_angular_surplus.md#the-incompatible-pairs)
applies. If just one is unnecessary, a cross bond requires
\(d<8/3\) on the four-node diagram and \(\delta<2\) on the other,
since \(d\ge2\) on the former. The latter endpoint is the far simple
tip. On the four-node side only an off-double node of a four-cycle
with one double qualifies. Indeed the other possibilities have
diagonal at least three by the triple tests in the small Gram
comparisons. The two possible nodes are adjacent so at most one
bond is possible. The two negative pivots have product
\((1+\sqrt5)(1+2\sqrt2)/8>1/4\), and the bond must be simple by the
diagonal bounds. This gives two negative directions.

Suppose \(B+y,C+y\) share their retainer. On each side the
largest inverse diagonal at \(y\) corresponds to a contribution
of at least \(3/8\) to its pivot. Both choices can be made
simultaneously. Thus neither diagonal can be at least four, and
no other neighbor of \(y\) in \(K\) or \(D\) is possible.
Extend \(D\) minimally to \(D'\), which therefore omits \(y\).
Every node other than \(y\) in \(B+y\) has inverse diagonal at
least three on some allowed subset, using also a neighbor of \(y\)
in \(C\) if needed. Indeed \(y\) is exceptional. On a cycle the
other nodes have the bounds above. On the path use the \(H_3\)
for nodes 1 through 3. At node 4 delete 1 and add a neighbor of
\(y\) in \(C\) to get at least the central diagonal of \(A_5\).
Any target in \(D'\) can keep one neighbor for diagonal at least
\(4/3\). Thus \(B+y\) and \(D'\) would be orthogonal, impossible.

Finally suppose \(B+y,C+z\) have distinct retainers. Cross
endpoints need \(\delta<8/3\) on both sides. Two cross bonds
would give a triangle or four-cycle on a meeting set by adjacency
of the two qualifying nodes. There must be one bond, and its
endpoints cannot both have pivot below \(-1\). Thus say \(B+y\)
is the path with \(y=5\) and endpoint 4 of diagonal at least
\(12/5\). Its target \(w\) in \(C+z\) has \(\delta<5/3\).
Neither 4 nor \(y\) can touch \(D\). At 4 a second target would
cost at least \((12/5)(3/2+1)/4>1\). A neighbor of \(y\)
would raise the diagonal at 4 to at least three. If \(w=z\)
then \(z\) cannot touch \(D\) either, since the allowed triple
at \(w\) together with that neighbor would give diagonal at
least \(1/(1-1/3-1/4)>5/3\). Therefore a minimal extension
\(D'\) omits \(y\) and also omits \(z\) if \(w=z\).
The first three nodes of \(B+y\) cannot touch \(D'\) by the
\(H_3\) bound against a target retaining one neighbor in \(D'\).
Again the two Lannér diagrams would be orthogonal.

## Two neighboring five-sets

We give a local observation used below. Suppose the only minimal
empty sets among six nodes are \(Xt,Xs\), with \(|X|=4\). Then
the diagram on these nodes is a tree and one of two things occurs.

* \(X=H_4\), and \(t,s\) are simple leaves attached at nodes
  3 or 4, with at most one at 3.
* \(X=A_4\), and \(t,s\) attach by fives at opposite ends.

Indeed two cycles sharing the four-node path would give a
four-cycle using \(t,s\) and the ends of the path. A cycle and a
tree would require a new five at a node of the cycle, giving a
nonspherical four-node star with both cycle neighbors. With two
trees any cycle must use both \(t,s\), hence all six vertices,
since any smaller such cycle would have to meet. A six-cycle
would have a five internal to a four-node path. Thus the union
is a tree and \(t,s\) are leaves.

If \(X\ne H_4\), both leaves attach by fives. Deleting such
a leaf leaves \(A_4,B_4\) or, in the fork, \(D_4\). Two fives
cannot attach at the same node since the resulting triple must
meet. In \(D_4\) they must attach to distinct tips. Omitting
the third tip then gives the nonspherical path \(5,3,3,5\)
on a meeting set. On a path only \(A_4\) allows both ends.
For \(H_4\) the shapes above give attachment
at 3 or 4. Two leaves at 3 give a nonspherical four-arm star
on deleting 1. Two at 4 must both be simple by the three-arm
star there. With one at each node a multiple bond at 4 gives
at least the affine fork on deleting 1. This proves the observation.

## Two runs at a time

For \(k=2\), adjacent weights sum to at most five and two ones
cannot be adjacent. A four has two neighboring ones and the
other weights must be two and three. Otherwise the number of
threes exceeds the number of ones by one, and threes cannot
be adjacent. Up to cyclic shifts and reversal the possibilities
are the following. A lower-case letter denotes a singleton.

* \(A(3),e,C(3),D(2),B(2)\). The disjoint five-sets \(AB,CD\)
  satisfy the [incompatible-pair test](compact_angular_surplus.md#the-incompatible-pairs).
* \(A(3),B(2),C(3),D(2),e\). Every individual member of \(A,D\)
  meets every proper subset of \(BC\). Yet \(AB\) and \(CD\)
  need bonds to \(B\) and \(C\), contradicting the unique
  exceptional node of \(BC\).
* \(A(3),B(2),C(2),D(2),E(2)\). Some node \(x\in B\) must
  touch \(C\) or \(K\), since otherwise \(BC\) would meet with
  \(K\). The target meets every proper subset of \(AB\), so
  \(AB-x\) is \(H_4\) or \(F_4\). Every individual node of
  \(E\) meets this diagram and so is orthogonal to \(A\),
  contradicting connectedness of \(EA\).
* \(a,D(4),b,U(2),V(3)\). Apply the six-node observation to
  \(aD,Db\). Each single node of \(UV\) or \(K\) meets every
  proper subset of either. In the \(A_4\) case all six nodes
  belong to \(H_4\) subdiagrams so no bond to \(UV\) is possible.
  In the \(H_4\) case \(D\) is orthogonal to \(UV\) and \(K\).
  Both \(a,b\) must touch \(UV\), hence both attach to node 4
  of \(D\), since attachment to 3 would place them in \(H_4\).
  Deleting 1 gives \(D_5\) with leaf inverse diagonals \(5/2\)
  at \(a,b\) and mutual entry \(3/2\). No targets of these two
  leaves can coexist with this fork in a meeting set. A common
  target costs at least two. Distinct targets have residual
  diagonals at most \(3/8\) and mutual entry at most \(-3/8\).
  Thus the two targets in \(UV\) must together be \(U\), since
  only \(bU\) obstructs a pair. Also no target in \(K\) is
  possible, by keeping the opposite target in \(U\). This
  leaves \(a\) orthogonal to \(K\cup V\), contradicting \(Va\).

## Consecutive five-sets

Consider nodes on which the only minimal empty sets are
\[
       S_i=R\cup\{v_i,\ldots,v_{i+q-1}\},
       \qquad 1\le i\le h,\quad |R|=5-q,\quad q\ge2.
\]
All the displayed \(v_j\) are distinct and outside \(R\). We
use \(h=3,4\). By the six-node observation each \(S_i\) is
a path or fork.

A fork is impossible if two successive shifts are available in
one direction. Write its nodes as the triple \(1,2,3\) starting
at the five, with tips \(s,t\) at 3. There are no other neighbors
of the triple among the nodes considered. For 1 and 2 this follows
from the \(H_4\) test on connected four-node sets through the five.
A third tip at 3 would yield three different missing five-sets
on just six nodes, whereas three of the \(S_i\) use at least seven.

In each shift the common four nodes are connected by the six-node
observation, so the deleted and added nodes are leaves of their
respective trees. The first shift adds a node \(z\) which must touch a tip, say
\(t\). Then \(1,2,3,t,z\) is nonspherical by the \(H_4\) test,
so this shift deletes \(s\). Indeed two displayed sets differing
in one node have adjacent indices, and \(z\) is new on this side.
In the second shift the added node \(w\) cannot touch \(t\), as
the four nodes \(1,2,3,t\) already have their two completions.
Since \(q\ge2\), the second shift retains \(z\). Thus it
must delete 1 and attach \(w\)
to \(z\). This gives the path \(2,3,t,z,w\) starting with two
simple bonds, so its last bond is five. The \(H_4\) on \(w,z,t,3\)
now has an extension by \(s\), making a missing five-set. But no
displayed set contains both \(s\) and \(w\).

If no fork occurs, an interior \(S_i\) cannot be a path.
Write it in order \(1,2,3,4,t\) starting with a five. There
can be no exterior contacts to \(1,2,3\), since one at 3 would
give a fork. Connectivity forces the two neighboring sets to
delete the two ends \(1,t\). Replacing \(t\) gives a second leaf
at 4, and both leaf bonds are simple by the six-node observation.
The node replacing 1 cannot touch 4, since the \(H_4\) already
has its two completions. The shared path after deleting 1 is
\(A_4\), so the new leaf attaches at \(t\) by a five. This gives a triple starting
at that five and ending at 4, with two extensions at 4, namely
3 and the second leaf. Again it yields a forbidden fork.

Thus \(h=4\) is impossible. For \(h=3,q=2\) only the middle
set can be a fork and it must be one. The first-shift argument
in both directions shows that its tips are \(v_2,v_3\), that
\(R\) is its \(H_3\), and that \(v_1v_2,v_3v_4\) are bonds.

## The remaining run lengths

Let \(d_i\) be five minus the weight of the \(k\) runs starting
at \(i\), and \(w_i\) the weight of run \(i\). Counting twice
in complementary blocks gives
\[
                \sum_i d_i=5-k,\qquad w_{i-1}=1+d_i+d_{i+k}.
\]
For \(k=5\) all runs are singletons, so eight consecutive nodes
give the impossible four-set sequence with \(q=5\). For \(k=4\)
there are two double runs separated by gaps of three and four
singletons. Either double run with three singletons on each side
gives that sequence with \(q=3\).

For \(k=3\) one deficit of two or two unit deficits at cyclic
distance one, two or three give the following four cases.

**\(D(3),a,b,E(3),c,d,e\).** Each triple run with the two
singletons on each side gives \(h=3,q=2\). Write \(D_3,E_3\)
for the fork centers. There is a cycle
\[
                      D_3,a,b,E_3,c,d,e,D_3 .
\]
The only minimal empty set within it is \(cde\), so a chord
is impossible, since at least one shorter cycle would omit
one of these three nodes. All bonds are simple. Indeed for
each of \(ab,cd,de\) a multiple bond would give at least the
affine fork with the near center, its other tip and its neighbor
in the triple. The respective supports are
\(\{D_2,D_3,e,a,b\},\{E_2,E_3,b,c,d\},\{D_2,D_3,a,e,d\}\).
None contains \(cde\) or an entire triple run.
The resulting simple cycle is affine, impossible in the chamber.

**\(U(2),a,b,V(2),W(2),c,Z(2)\).** Apply the six-node
observation to \(bVW,VWc\) and to \(cZU,ZUa\). Both shared
diagrams must be \(H_4\). Indeed if one were \(A_4\), the
five at \(c\) together with its neighbor on the other side
and the next node of the \(A_4\) would give a nonspherical
four-node path inside a meeting set. There is no cross bond
between the two \(H_4\)'s, as each meets any single node of
the other. Hence \(WcZ\) must connect through \(c\), forcing
\(W,Z\) to be adjacent pairs containing the attachment node
3 or 4 on their respective sides. All four bonds of this path
are simple, so it cannot be Lannér.

**\(a,U(2),b,V(2),c,W(2),Z(2)\).** Apply the observation to
\(cWZ,WZa\). In the \(A_4\) case all six nodes belong to
\(H_4\)'s, each of which meets any single node from \(U,V\).
Thus \(VcW\) cannot connect. In the \(H_4\) case \(WZ\) is
orthogonal to \(U,V\). The sets \(VcW,ZaU\) then force \(W,Z\)
to be connected pairs, each containing its attachment node 3
or 4. But the only partition into connected pairs in \(H_4\)
is \(\{1,2\},\{3,4\}\).

**\(D(3),a,b,U(2),V(2),c,d\).** The triple \(D\) with the
four singletons gives the middle fork above with tips \(a,d\)
and additional bonds \(ab,cd\). Apply the six-node observation
to \(bUV,UVc\). On deleting either member of \(U\) the remaining
nodes of \(bUV\) meet the simple fork on \(a,D_3,d,D_2\), whose
inverse diagonal at \(a\) is two. Thus both deletions must give
inverse diagonal strictly below two at \(b\). This rules out the
\(A_4\) case, since at least one deletion keeps the five at \(b\)
with diagonal \(1/(1-\cos^2(\pi/5))>2\).

For \(UV=H_4\) the two attachments are at 3 or 4. If \(b\)
attaches at 3, then deleting 1 from \(bUV\) gives diagonal
two at \(b\) on \(D_4\), and deleting 4 gives \(H_4\).
Thus \(U=\{2,3\}\). Similarly if \(c\) attaches at 3 then
\(V=\{2,3\}\). Join \(b,c\) by the path through their
attachment nodes, and close it by \(c,d,D_3,a,b\).
If the attachment is common, only one node of \(UV\) is used.
Otherwise the path uses 3 and 4, containing neither full pair
by the preceding restriction. In either case there is a cycle
in a meeting set. This finishes the proof.

## Consequences for the counts

Combine with the [disjoint-child argument](compact_angular_disjoint_child.md).
Every eight-face of surplus three contributes exactly one disjoint
pair. Thus \(g_2=2g_0\) on this class. In the recurrence for a
nine-face of surplus \(b\le7\), every child now has surplus at
least four. Restrict \(q\le b-4\), giving \(M(9,4)=0\).
For \(m=9,10\) the incidence inequality becomes
\[
       (m-8)(g_0)_{8,3}
             \le \sum_{b\ge8}(g_1-6g_0)_{9,b}.
\]
All statements hold before summing with the common nonnegative
weight of each supporting \(m\)-face. They do not by themselves
exclude chambers in dimension nine or ten.
