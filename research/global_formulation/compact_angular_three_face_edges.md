# Counting short paths on the edges of a three-face

**Proposed inequalities, pending independent review.** These apply to
every three-face of a compact hyperbolic Coxeter chamber, in particular
in dimensions nine and ten and in the dimension-eight control. They use
the [ordinary face series](compact_angular_face_series.md) and the
[group partitions](compact_angular_flag_groups.md). They require no new
measurements and leave all 26 feature prices free. This note gives a
derivation only. It reports no registered extension or dimension bound.

## What to count

Let \(F\) be a three-face with set \(R\) of \(n-3\) retaining walls.
Write \(f=f_2(F)\) for its number of facets, \(T,Q\) for the numbers of
triangles and quadrilaterals among them, and \(N=1\) if \(F\) is a
tetrahedron and zero otherwise. By simplicity each facet is cut out by
one further ambient wall. Call this its side label. An edge \(e\) of
\(F\) has two side labels \(a,b\), and its entire retaining diagram is
\(R\cup\{a,b\}\). Put
\[
 \ell_F(e)=\operatorname{dist}_{R\cup\{a,b\}}(a,b),\qquad
 B_k(F)=\#\{e:\ell_F(e)\le k\}.
\]
Here distance counts bonds regardless of their labels, and is infinite
between components. Write \(B(F)\) for the number with finite distance.
By the [projection formula](compact_angular_ridges.md#linear-rows-on-the-ordinary-face-counts)
this is the number of edges whose dihedral angles **in \(F\)** are
nonright. We use the ambient Coxeter classification only on the original
walls. The projected angles need not be Coxeter angles.

At a vertex of a facet \(P\) of \(F\), exactly one edge of \(F\) leaves
\(P\). Its two side labels are precisely the labels of the neighbors of
\(P\) along the two incident sides of \(P\). Define \(r_k(P)\) to count
the vertices at which this outgoing edge has distance at most \(k\).
Write \(r(P)\) for the finite-distance version. Then
\[
       \sum_{P\text{ facet of }F}r_k(P)=2B_k(F),\qquad
       \sum_{P\text{ facet of }F}r(P)=2B(F).                       \tag{1}
\]
At each endpoint of an edge there is exactly one facet through that
endpoint which does not contain the edge. This explains the factor two.

We will prove
\[
 \boxed{\quad B_1\ge N,\qquad 2B_2\ge T+2N,\qquad
  2B_3\ge 2T-2N,\qquad 4B_6\ge 3T+2Q .\quad}                     \tag{2}
\]
In the last inequality one can use \(B_7\) without the cutoff argument
below, or \(B\) without any cutoff.

## Missing sets and short paths

Say that a collection \(A\) of side labels meets if the original walls
\(R\cup A\) meet. This is equivalent to positive definiteness of their
Gram matrix. If the intersection in \(F\) is minimally empty, choose
any minimal empty subset \(L\) of the original walls \(R\cup A\).
It contains \(A\), since removing any one member of \(A\) leaves a
meeting set. By the [compact missing-set argument](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls),
\(L\) is a connected Lannér diagram of order at most five. It spans a
timelike vector, and every proper subset is spherical. In particular a
singular positive semidefinite diagram is excluded. A path in \(L\)
between two side labels with only retainers internally survives in the
edge diagram whenever those two facets meet.

Here are the path counts we will need.

* With three side labels there are two distinct such pairs at distance
  at most three, at least one of them at distance at most two. Take a
  spanning tree of \(L\). Each path avoiding the third label has at
  most two internal nodes. If one label separates the others, the two
  paths from it use at most four edges in total. Otherwise take the two
  shortest paths. The three lengths sum to at most eight, since each
  edge of the minimal subtree on the three labels is used twice. Thus
  the two shortest sum to at most five.
* With four side labels there are at least three distinct such pairs
  at distance at most two. Indeed, on splitting paths in a spanning
  tree at intermediate side labels the resulting pairs form a connected
  graph on the four labels. There is at most one internal retainer.
  At least one pair has a direct bond. Otherwise the only connected
  possibility is a star on a single retainer and four leaves. Every
  bond must be simple, since one label at least four and two more
  bonds give squared cosines summing to at least one on a proper
  three-leaf star. But four simple bonds give a singular star.
* Take two disjoint side sets \(A,A'\), each minimally empty in \(F\),
  with all cross-pairs meeting. Their chosen diagrams \(L,L'\) meet
  or have a joining bond, since two orthogonal timelike vectors are
  impossible. A shortest path in their induced union between the two
  side sets uses only retainers internally. For sizes two and three it
  has length at most six, since at most three plus two retainers occur.
  For sizes two and two the same count gives seven, reduced to six
  below.

## A triangle and a quadrilateral

At a triangular facet \(P\) its three neighboring facets meet pairwise.
If they meet jointly, their common vertex is off \(P\) by simplicity.
It is adjacent to the three vertices of \(P\) along the edges determined
by the pairs of neighboring facets. All four vertices then have their
three incident edges accounted for. Connectedness forces \(F\) to be a
tetrahedron. Otherwise the three neighbors form a minimally empty set.
The three-label argument gives \(r_2(P)\ge1,\ r_3(P)\ge2\).

At a quadrilateral facet \(P\) write \(a,b,c,d\) for its four
neighbors in cyclic order. Consecutive pairs meet. If neither opposite
pair meets, apply the two-set argument to \(\{a,c\},\{b,d\}\). The
cross-pair found gives \(r_6(P)\ge1\).

Suppose instead that \(a,c\) meet. If one of the triples \(a,c,b\)
or \(a,c,d\) fails to meet, that triple is minimally empty. At least
one of its two short pairs is consecutive, so \(r_3(P)\ge1\).
If both triples meet, their vertices are distinct by simplicity and
lie off \(P\). They are adjacent along the edge on \(a,c\). The first
is joined to the two corners on the \(b\)-side of \(P\), the second to
the two on the \(d\)-side. These adjacencies follow from the shared
facet pairs, each of which cuts out an edge. The six vertices already
have degree three. Thus \(F\) is a triangular prism. This case analysis
also covers the possibility that both opposite pairs meet.

## The two exceptions and the sum

In a tetrahedron the four side labels form a minimally empty set, so
\(B_1\ge1,\ B_2\ge3\). Here \(T=4,Q=0\), which proves all of (2).
In every other three-face the triangle counts and (1) give the second
and third inequalities in (2). In the absence of a prism the square
count also gives \(2B_6\ge2T+Q\).

In a triangular prism the three lateral facets are minimally empty
and the two bases are minimally empty. Every lateral facet meets both
bases. The three-label count gives two edges at distance at most three
between lateral facets. The two-set argument gives a third edge at
distance at most six between a base and a lateral facet. Thus
\(B_6\ge3\), paying \(3T+2Q=12\) since \(T=2,\ Q=3\). This proves
(2) without any classification of other three-faces.

As a consequence using just \(f\) and \(T\), simplicity and Euler give
\(f_1(F)=3f-6\) and
\[
  2T+Q=12-f+\sum_{P:\,|P|>5}(|P|-5),\qquad
  2B_6+\tfrac12T\ge12-f .                                      \tag{3}
\]
Here \(|P|\) is the number of sides. The inequality in (2) retains
the excess from long polygons.

## Why six suffices for opposite pairs

This step applies more generally whenever \(R\) is spherical, each
opposite pair fails to meet with \(R\), and each cross-pair meets
with \(R\). It therefore also applies to the
[short path at a quadrilateral](compact_angular_polygon_types.md).
For this step all contacts refer to the original unit normals.

Assume there is no cross path of length at most six. There must be
six different internal retainers in the union of the two chosen
minimal diagrams, so both are of order five and they are disjoint.
There is a joining bond. Each endpoint has distance at most three
from the nearer of the two marks in its own diagram, because a
shortest such path avoids the other mark. Equality is necessary
at both ends of every joining bond.

On one side let \(u\) be the endpoint and write \(u,v,w,a\) for a
shortest path to a mark. The fifth node is the other mark \(b\).
The edges \(uw,ua,ub,va,vb\) are forbidden by distance. Thus \(b\)
is joined to \(w\) or \(a\), and cannot be joined to both, since a
three-cycle is nonspherical on a proper subset. This gives a path
or a fork. In each case \(u\) is the unique node at distance three
from the nearer mark. The joining bond to \(u'\) on the other side
is therefore unique.

The path \(u',u,v,w,a\) is spherical. It uses only retainers and
one mark and is contained in a cross-pair diagram. By the connected
spherical classification in rank five a path of this size is
\(A_5\) or \(B_5\). Thus \(uv,vw\) are simple and \(wa\) has
label three or four. If \(b\) attaches at \(w\), the proper star
with center \(w\) and leaves \(v,a,b\) forces all three incident
bonds simple, giving the spherical \(D_5\) on the original five
nodes. Thus \(b\) attaches at \(a\).

If \(wa\) has label four, \(ab\) must have label three by the
proper triple \(w,a,b\). The path \(3,3,4,3\) has determinant
zero. Indeed for consecutive bond cosines \(c_i\) the leading
determinants satisfy \(D_0=D_1=1\) and
\(D_j=D_{j-1}-c_{j-1}^2D_{j-2}\). Here \(D_2,D_3,D_4,D_5\)
are \(3/4,1/2,1/8,0\). This contradicts indefiniteness. If \(wa\)
is simple, the proper triple permits only \(3,4,5\) on \(ab\).
The first two give spherical paths. Hence on each side the path
from the joining tip has labels \(3,3,3,5\).

Eliminate the last four nodes of each path, which form \(H_4\).
For \(\phi=(1+\sqrt5)/2\), the inverse diagonal at the neighbor
of \(u\) within this \(H_4\) is
\[
 \frac{3/4-\phi^2/4}{1/2-3\phi^2/16}=4(1+\phi).
\]
This follows from the same determinant recurrence on \(3,3,5\)
and on its terminal triple. Thus the remaining pivot at \(u\)
is \(1-\tfrac14\,4(1+\phi)=-\phi\). The other pivot is identical.
The only cross entry is the original joining product of magnitude
less than one, since its nodes are both in \(R\). The resulting
two-by-two matrix is negative definite, contradicting Lorentz
signature. This proves the cutoff.

## Linear rows by the complete retaining type

Let \(r=n-3\). Use every type \(U\) in
\(\texttt{series.indices}(r)\), including the empty tuple.
This is the multiset of nonsingleton components of \(R\), with
\(r-\sum_{D\in U}|D|\) implicit singletons. There is no restriction on
how many of its components come from a given family. Use the parent
ordinary multiplier at every rank. The same physical dihedral bond of
label \(m\ge6\) has tag \(6\) or \(\infty\) with probabilities \(6/m\)
and \(1-6/m\) on every incidence. All formulas hold at fixed tags
and therefore in expectation. A tag never changes distance, and a
surviving tagged bond keeps its tag.

Set \(C=\texttt{series.transfers}(n,\mathrm{False})\).
The face count is \(C[r,U,3]\) and the sum of \(f\) is \(C[r,U,2]\).
For each source type \(V\) of rank \(n-1\), its edge count is
\(C[n-1,V,1]\). Form the linear sum \(B_{k,U}\) as follows.

1. For each occurrence of an irreducible \(D\) in \(V\), take every
   unordered pair \(i,j\) in \(D\) at distance at most \(k\). Pairs
   in different components make no contribution.
2. Replace that occurrence of \(D\) by the nonsingleton components
   of \(D-\{i,j\}\). If the resulting multiset equals \(U\), add one
   copy of \(C[n-1,V,1]\) to \(B_{k,U}\). For a loop over distinct
   \(D\) multiply by the multiplicity of \(D\) in \(V\).

Indeed each unordered deletion determines a unique incident three-face
and each flag \(e\subset F\) arises once. There is no factor for the
two endpoints in this construction. That factor occurs in (1).

Write \(G_2=p_{U,(2,1)}\), \(G_3=p_{U,(3)}\), using
\(\texttt{fg.vertex}(r,U,A)\) from the flag groups. At each vertex
of \(F\), equal entering walls on a pair of directions are equivalent
to a triangular facet on those directions. Thus \(3T_U=G_2+3G_3\).
Three equal entering walls span a tetrahedron by the
[simplex argument](compact_angular_groups.md#partition-the-directions),
so \(4N_U=G_3\). Write \(Q_U\) for the existing
\(\texttt{fg.block}(\text{"quad"},r,U)\), which counts each
quadrilateral once per containing three-face.

With all terms at type \(U\), the four rows of (2) are
\[
\begin{aligned}
 4B_{1,U}&\ge G_3,\\
 12B_{2,U}&\ge 2G_2+9G_3,\\
 12B_{3,U}&\ge 4G_2+9G_3,\\
 4B_{6,U}&\ge G_2+3G_3+2Q_U .
\end{aligned}
\]
If the quadrilateral counts are unavailable, (3) instead gives
\[
  12B_{6,U}+G_2+3G_3+6 C[r,U,2]\ge72 C[r,U,3].
\]
The [partition substitution](compact_angular_partition_projection.md)
can also recover \(G_2,G_3,Q_U\) from the retained columns. All counts
use the same chamber and scale before aggregation.
