# An eight-face with eleven facets and a disjoint pair

Consider a compact hyperbolic Coxeter chamber in dimension nine or
ten. The following is a proposed restriction on the
[surplus counts](compact_angular_surplus.md) pending independent
review. It applies to every nine-face \(G\), including a facet
of a ten-dimensional chamber.

**Claim.** If a facet \(F\) of \(G\) has eleven facets of its own,
then \(G\) has at least **seventeen** facets. The
[eleven-facet lemma](compact_angular_eleven.md) proves that two of
the facets of \(F\) must be disjoint. We first give the argument
assuming this pair exists, independently of that lemma.

The first step identifies \(F\) from the original chamber walls.
The second step uses the [four points of the eight-dimensional
chamber](compact_projection.md#can-the-known-eight-dimensional-chamber-be-a-facet).
Here a tangent-space estimate at three of the points replaces the
auxiliary enumeration of possible covering walls. We use the Coxeter
property only on the original chamber.

## The eight-face

Let \(K\) be the \(n-8\) original walls retaining \(F\).
Each facet of \(F\) has a unique additional original wall.
We identify it with that wall. By the
[Gale argument for three extra facets](compact_angular_surplus.md#three-extra-facets)
the eleven sides are grouped into \(2k+1\) nonempty cyclic runs,
and the minimal empty sets in \(F\) consist of \(k\) consecutive
runs. Each has size at most five. A missing pair forces \(k\le2\).

For \(k=1\) the runs are the factors of a product of three simplices.
One factor is a segment and the others have dimensions four and
three by the bound on simplex size. Denote the respective side sets by
\(D,A,B\), of sizes two, five and four. Fix \(c\in D\).
The [extra-wall lemma](compact_angular_four_three.md#the-two-sets-of-sides)
applied to the product facet retaining \(K\cup\{c\}\) shows that
the ambient Lannér diagram \(A\) has just one bond to
\(B\cup K\cup\{c\}\), ending in \(B\). Apply this for both choices
of \(c\). Then \(A\) is orthogonal to \(K\cup D\), which contains
a minimal empty set. The two spans would contain orthogonal timelike
vectors, an impossibility.

For \(k=2\) two adjacent runs must be singletons. The two neighboring
runs have size at most four. If the remaining run has size \(s\),
its two neighbors have sizes at most \(5-s\). Thus
\(11\le 2+s+2(5-s)\), forcing \(s=1\) and equality. Denote the
runs by
\[
             a,\ b,\ U,\ x,\ V,\qquad |U|=|V|=4 .
\]
The minimal empty sets are \(ab,\ bU,\ Ux,\ xV,\ Va\), using
juxtaposition for union. In the facet retaining \(a\), the wall
\(b\) disappears and the minimal empty sets reduce to \(Ux,V\).
This is a product of a four-simplex and a tetrahedron, since
its facet intersections are exactly the unions of proper subsets
of those two sets. The same argument at \(b\) gives factors
\(Vx,U\).

In the first application of the extra-wall lemma the unique extra
wall for \(V\) is \(a\). Indeed \(Va\) is already an ambient
Lannér diagram, by the [five-wall rule](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).
At \(b\) the extra wall for \(U\) is \(b\). By the
[forced paths](compact_angular_four_three.md#the-forced-path),
\(U,V\) are each \(H_4\), and \(Ux,Vx,Ub,Va\) are paths
with labels \(5,3,3,3\). Deleting the tip opposite the five is
the only way to leave \(H_4\) in such a path. Consequently \(x\)
is this tip in both \(Ux,Vx\). Name the nodes of \(U,V\) by
\(u_1,\ldots,u_4\) and \(v_1,\ldots,v_4\), respectively, starting
at the five. The two applications show that

* \(U\) is orthogonal to \(V\), and \(x\) has simple bonds to
  \(u_4,v_4\) only.
* Apart from their mutual product, \(a,b\) have only the simple
  bonds \(av_4,bu_4\), respectively.
* Every side wall of \(F\) is orthogonal to **all** of \(K\).
  Indeed \(Ux\) and \(Vx\) have no bonds to \(K\). The extra
  wall in each application is orthogonal to the other retaining
  walls by the same lemma.

This proves the required orthogonality even when the two members of
\(K\) are not orthogonal to each other.

## Three vertices and a midpoint

Use unit outward normals throughout and the same letters for the
walls and normals. Put \(\phi=(1+\sqrt5)/2\) and \(r=\sqrt\phi\).
The positive definite span of \(K\) has rank \(n-8\). Its orthogonal
complement is the nine-dimensional Lorentz space of \(F\), containing
all eleven side normals. The walls \(U\cup V\) give a vertex \(Q\),
represented by its future unit vector. Let \(\widehat u_i,\widehat v_i\)
be the dual bases in the two orthogonal \(H_4\) spans.
For the unit Gram inverse \(C\) on either block,
\[
 C_{11}=8\phi^4,\qquad C_{14}=2\phi^5,\qquad C_{44}=4\phi^2.
\]
These follow by expanding along the path, whose determinant is
\(1/(16\phi^4)\). The two other diagonal entries are
\(12\phi^4\) and \(4\phi^4(3-\phi)\).

The eight normals and \(Q\) form a basis. Resolving the remaining
unit normals, with the sign fixed by their negative products with \(Q\),
gives
\[
 a=rQ-\widehat v_4/2,\quad b=rQ-\widehat u_4/2,\quad
 x=\phi rQ-(\widehat u_4+\widehat v_4)/2 .
\]
In particular \(a\cdot b=-\phi\). This is the Gram diagram of the
[eleven-wall Bugaenko example](../../data/known_examples/bugaenko_compact_h8.json)
in the order \(u_1,u_2,u_3,u_4,x,v_4,v_3,v_2,v_1,b,a\).
No classification of eight-dimensional Coxeter chambers is needed.

Two further vertices are
\[
 P=\phi^6 Q-\phi r\widehat u_1-r\widehat v_1,\qquad
 P'=\phi^6 Q-r\widehat u_1-\phi r\widehat v_1 .
\]
Indeed \(\phi^{12}-8\phi^5(\phi^2+1)=1\) gives the unit norms.
The only positive contacts \(-P\cdot w\) are
\(\phi r,r,\phi^4r\) at \(u_1,v_1,a\), respectively, with the
two blocks and \(a,b\) interchanged at \(P'\). This checks all
eleven facet inequalities. The eight incident normals at either
vertex form \(E_8\), a simple fork with arms of lengths \(1,2,4\).
At each of \(Q,P,P'\) the smallest positive contact is \(r\).

Every inverse diagonal of the incident Gram at these three vertices
is at least four. For \(Q\) use the displayed \(H_4\) entries.
For \(E_8\) the central inverse diagonal is
\(\big(1-(1/2+2/3+4/5)/2\big)^{-1}=60\).
On an arm of length \(l\), at distance \(j\) from the center,
the inverse diagonal by block inversion is
\[
 \frac{2j(l+1-j)}{l+1}+60\left(\frac{l+1-j}{l+1}\right)^2
 \ \ge\ \frac{2l}{l+1}+\frac{60}{(l+1)^2}\ \ge\ 4 .
\]

Write \(D=\operatorname{arcosh}(\phi^3)\). We have
\[
 -Q\cdot P=-Q\cdot P'=\phi^6,\qquad
 -P\cdot P'=\phi^{12}-16\phi^6=2\phi^6-1 .
\]
Thus \(M=(P+P')/(2\phi^3)\) is the midpoint of \(PP'\) and
belongs to the convex face \(F\). Each of the three vertices is
at distance \(D\) from \(M\), and their mutual distances exceed \(D\).

## The nine-dimensional parent

The walls retaining \(G\) form a subset \(K_0\subset K\) of size
\(n-9\). In the ten-dimensional Lorentz space perpendicular to \(K_0\),
let \(e\) be the normalized projection of the remaining member of
\(K\). It has positive square before normalization since \(K\)
is spherical. The normal \(e\) gives the facet \(F\) of \(G\).
The eleven side normals are unchanged and perpendicular to \(e\).

Every further facet of \(G\) is disjoint from \(F\) by simplicity.
Its outward unit normal \(c\) is the projection of an original unit
normal off \(K_0\), divided by its projected length \(\lambda\).
Here \(0<\lambda\le1\), since the original wall meets \(K_0\) and
the space removed is positive definite. For every side normal \(w\)
of \(F\), therefore,
\[
               -c\cdot w\in\{0\}\cup[1/2,\infty).
\]
This follows by dividing the original contact by \(\lambda\).
It is the only contact gap used on the extra facets. Projection
preserves nonpositive off-diagonal products. Indeed the Schur
complement subtracts an entrywise nonnegative matrix, since the
Gram inverse on \(K_0\) is entrywise nonnegative and both cross
blocks have nonpositive entries. Positive normalization preserves
the signs. No Coxeter property of \(G\) is required. By nonobtuseness
and compactness of \(G\), disjointness gives \(c\cdot e<-1\),
using the [positive definite and null Gram tests](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls)
on its projected normals. Thus
\[
      c=p-\sqrt{1+\kappa^2}\,e,\qquad
      p\perp e,\qquad p^2=-\kappa^2<0 .
\]
The vector \(p\) is future by its negative product with a point
in the relative interior of \(F\).

For every \(X\in F\) the ray \(X\cosh t-e\sinh t\), \(t\ge0\),
satisfies the inequalities of \(F\) and its eleven neighbors.
By compactness some further facet must cut it at finite distance.
Equivalently, for some \(c\) as above,
\[
                    -p\cdot X<\sqrt{1+\kappa^2}.               \tag{1}
\]
At any of \(X=Q,P,P'\), the projection of \(p\) to the tangent
space of \(F\) at \(X\) then has squared norm
\((p\cdot X)^2-\kappa^2<1\). But its squared norm is
\(v^\top C_X v\), where \(v\) lists the negative products with
the eight incident normals and \(C_X\) is their inverse Gram.
Its entries are nonnegative. A nonzero contact is at least
\(1/2\), and the corresponding inverse diagonal is at least four.
Thus all eight contacts vanish, so \(p=\kappa X\).

At each of these three vertices the least positive side contact
was \(r\). Hence \(\kappa r\ge1/2\). For a wall centered at \(X\),
condition (1) at a point \(Y\in F\) requires
\[
      \cosh d(X,Y)<\sqrt{1+1/\kappa^2}
             \le\sqrt{1+4\phi}<\phi^3.
\]
Thus three distinct walls \(c_Q,c_P,c_{P'}\) are needed at the
vertices, and a fourth is needed at \(M\). Together with \(F\)
and its eleven neighbors, this gives at least sixteen facets.

## Why sixteen does not suffice

The three walls just found are pairwise disjoint. For distinct
\(X,Y\in\{Q,P,P'\}\), use \(-X\cdot Y\ge\phi^6\) to get
\[
 c_X\cdot c_Y\le \kappa_X\kappa_Y(1+4\phi-\phi^6)
           \le \frac{1+4\phi-\phi^6}{4\phi}=-\phi .
\]
Also \(-c_P\cdot a=\kappa_P\phi^4r\ge\phi^4/2>1\),
so \(c_P\) is disjoint from \(a\).

Suppose \(G\) has sixteen facets. In any simple nine-face with
that many facets, a facet disjoint from \(j\) others has
\(15-j\) facets of its own. Every eight-face has surplus at least
three by the [exclusion of two four-simplex factors](compact_angular_surplus.md#the-incompatible-pairs).
Thus \(j\le4\). The facet at \(c_P\) is already disjoint from
\(F,c_Q,c_{P'},a\), so it has eleven facets and meets both
\(u_1,u_2\). The induced facets there are disjoint, since
\[
          -c_P\cdot u_1\ge\phi/2,\qquad -u_1\cdot u_2=\phi/2
\]
and the three normals cannot have positive definite Gram.
Indeed the sum of the two squared contacts exceeds one, and
the remaining product is nonpositive.

Apply the eight-face result above to this new eleven-facet face.
Each **original** wall retaining it is orthogonal to every one
of its side walls. In particular the original normal projecting
to \(c_P\) must be perpendicular to \(u_1\). Since \(u_1\) is
perpendicular to \(K_0\), projection preserves this zero,
contradicting the displayed strict contact. This proves the claim.

## Consequences for the existing counts

The [eleven-facet lemma](compact_angular_eleven.md) now rules out
the alternative of pairwise intersecting facets of \(F\).
In any nine-face of surplus \(b\le7\), each facet therefore has
surplus at least four. In the [missing-pair recurrence](compact_angular_surplus.md#a-bound-for-larger-numbers-of-facets)
restrict the maximum disjointness degree to \(q\le b-4\) for
these parents. In dimension ten use the resulting bounds for
the nine-dimensional facets. In particular \(M(9,4)=0\), and
\(M(10,5)\le1+M(9,4)=1\). For each exact surplus class of
either dimension impose \(g_2\ge(\binom b2-M(d,b))g_0\)
whenever this improves the previous bound.

## Counting the marked facets

Call an eight-face with eleven facets and a disjoint pair **marked**.
In a nine-face of surplus \(b\ge8\) the number \(N\) of marked
facets satisfies
\[
                              N\le b-7.                     \tag{2}
\]
A marked facet is perpendicular to every facet meeting it. Every
one of its eleven sides has a bond to another meeting side.
Thus none of those eleven neighbors can itself be marked, since
the side normals of a marked facet are unchanged on projection
to the nine-face. In particular two marks are disjoint.
For \(N\le1\) we are done.

Any two marked facets have at most eight common neighbors.
Their two normals span a Lorentz plane. Normals of common neighbors
lie in the eight-dimensional positive definite complement. Their
Gram is positive definite, since a singular positive semidefinite
Gram with nonpositive off-diagonals would contradict compactness
as above. Thus the union of the two neighbor sets has size at
least fourteen.

Suppose that at most fifteen facets are unmarked. Let \(A_i\) be
the unmarked facets disjoint from a marked facet \(F_i\). Then
\(|A_i|\le4\) and \(|A_i\cap A_j|\le1\) for distinct marks.
Apply the three-vertex construction to \(F_i\). Each of the three
pairwise disjoint facets \(c_Q,c_P,c_{P'}\) has positive contacts
with the corresponding triple of sides of \(F_i\)
\[
       \{a,b,x\},\qquad \{u_1,v_1,a\},\qquad \{u_1,v_1,b\}.
\]
If one of the three facets is a mark \(F_j\), its triple is
contained in \(A_j\) by orthogonality.

* If exactly one is marked, the other two belong to \(A_i\cap A_j\).
* If exactly two are marked, their sets of unmarked nonneighbors
  share the third facet and at least one member of their triples.
* If all three are marked, the last two triples share two members.

Thus all three are unmarked and belong to \(A_i\). Any other
mark \(F_j\) must meet at least two of them. It cannot meet both
\(c_P,c_{P'}\), since their product is strictly below
\(-\phi\) by the strict distance inequality at these two points.
The only disjoint pair in a marked facet has product \(-\phi\).

By symmetry \(F_j\) meets \(c_Q,c_P\), which are therefore its
disjoint pair. Within its diagram each member of the pair has
only one bond to the remaining nine nodes, and that bond is
simple. Thus \(F_j\) misses \(u_1,a,x\), using their contacts
of at least \(\phi/2,\phi^4/2,\phi/2\) with \(c_P,c_P,c_Q\),
respectively. These three and \(c_{P'}\) exhaust \(A_j\).
It follows that \(F_j\) meets \(v_1,v_2\). In its diagram \(v_1\)
is bonded to \(c_P\) and has a five-bond to \(v_2\). But the only
bonded neighbor of each member of the disjoint pair has solely
simple bonds. This contradiction proves (2).

### Disjointness in the whole chamber

In dimension ten suppose two marked eight-faces meet. If their
retaining pairs share a wall, they are meeting marks in a common
nine-face, already excluded. Otherwise the retaining pair \(L\)
of the second face gives two sides meeting in the first. For any
other side \(s\), the triple \(L\cup\{s\}\) meets in the first
face unless it contains \(ab\), by the five minimal empty sets
above. In the meeting case \(s\) is a side of the second face
and is perpendicular to both members of \(L\). Delete the one
possible exception from the graph of simple and five-bonds.
The graph remains connected since \(a,b\) are leaves. But no
edge leaves the proper nonempty subset \(L\), a contradiction.

## Using the LP coordinates

In each supporting \(m\)-face, \(8\le m\le n\), let
\(L_m=(3g_0-g_2)_{8,3}\) count the disjoint pairs in its
eight-faces of surplus three. Here \(g_2=\binom b2-\#\{\text{disjoint pairs}\}\)
for a face of surplus \(b\). Thus \(L_m\) counts the marks
exactly. By the eleven-facet lemma every member of the class is
marked, so \(L_m=(g_0)_{8,3}\). Apply the same [walk weight](compact_angular_weighted.md)
to all counts inside one supporting face. We use \(L_m\) also
for the resulting aggregate. At \(m=n\) the weight is the usual
squared centre norm. Suppress the common normalization throughout.

* The fixed face lattice determines every coordinate of the
  class of eight-faces of surplus three as a multiple of its
  count. Its \(h\)-vector is \((1,3,5,7,9,7,5,3,1)\), so
  \(g_2=g_3=g_4=2g_0\). Count quadrilaterals by counting the
  six-wall intersections with exactly four vertices. At each
  vertex delete one incident wall at a time and group the eight
  resulting edges by the new wall at their other endpoint.
  This gives the [group counts](compact_angular_links.md)
  directly from the five minimal empty sets.
* For \(m\ge9\), each mark has \(m-8\) nine-face parents.
  Equation (2) and the exclusion for smaller \(b\) give
  \[
       (m-8)L_m\le (g_0)_{9,8} + (g_1-6g_0)_{9,\ge9}.
  \]
  The last expression is linear even for unbounded surplus.
* No subface belongs to two marks. Therefore the number of
  \(j\)-faces is at least \(f_j(F)L_m\), even after weighting.
  To recover \(f_j(F)\), count the \((8-j)\)-subsets of the
  eleven sides avoiding the five minimal empty sets. For the
  ordinary counts the same argument works for each single
  component and ordered pair of components on such a subset.
  They remain separate components after adjoining the original
  retaining set of \(F\) by orthogonality.
* In the entire chamber let \(Z_F^2\) denote the squared height
  of a mark. Then \(W=\sum_m L_m=\sum_F Z_F^2\) by the walk
  identity, since the supporting face must contain \(F\).
  For any unit future points \(Y_i\) of the mark with positive
  weights \(t_i\), take their heights \(H_i\) at the same centre.
  Cauchy and the reverse Lorentz inequality give
  \[
           \sum_{i=1}^s H_i^2
      \ge -\frac{(\sum_i t_iY_i)^2}{\sum_i t_i^2} Z_F^2 .
  \]
  Using \(P,P'\) with equal weights gives \(2\phi^6 Z_F^2\). Their incident
  \(E_8\) components have total energy \(H_P^2+H_{P'}^2-2Z_F^2\),
  since their eight normals span the respective tangent spaces
  of the mark. Using \(Q,P,P'\) with weights \(3,4,4\) gives
  \((9+112\phi^6)Z_F^2/41>49Z_F^2\), since
  \(\phi^6=9+4\sqrt5>143/8\). At \(Q\) the two \(H_4\)
  components have energy \(H_Q^2-Z_F^2\). The combined
  \(E_8,H_4\) energies thus contribute at least \(46W\), and
  the \(E_8\) energies alone at least \(33W\). Add \(Z_F^2\)
  for each of the other 38 vertices to get total vertex weight
  at least \(87W\). Disjointness justifies all three sums.

### The whole chamber and the two published inputs

For the whole chamber alone, use two results of Felikson and
Tumarkin. [Theorem A on mutually intersecting facets](https://arxiv.org/pdf/math/0604248#page=2)
gives a disjoint pair in dimension above four. Their
[main theorem on a unique pair](https://arxiv.org/pdf/0706.3964#page=1)
excludes exactly one pair in dimension at least nine. Consequently
\(g_2\le\binom b2-2\) on each exact surplus class of the whole
chamber in dimensions nine and ten. These published inputs do
not apply to arbitrary faces.

At surplus four this contradicts \(M(9,4)=M(10,4)=0\).
At surplus five in dimension ten it contradicts \(M(10,5)\le1\).
Thus the whole chamber needs at least fourteen facets in
dimension nine and sixteen in dimension ten. The larger surpluses
remain open in this argument.

The [rows](compact_angular_disjoint_child.py) preserve all counts
and measures of the [parent model](compact_angular_ridges.md).
The same extension also counts [disjoint seven-dimensional
products](compact_angular_product_counts.md), compares [polygon
sectors](compact_angular_sectors.md) and uses [ascending edge
counts](compact_angular_signs.md) in every dimension of the chamber.
Independent review is pending.
