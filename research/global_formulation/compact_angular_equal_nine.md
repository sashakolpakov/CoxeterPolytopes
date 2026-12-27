# Excluding equality at 164 vertices in dimension nine

**Proposed refinement, pending independent review of this argument and
its inputs.** A compact hyperbolic Coxeter nine-chamber \(P\) has at
least **166 vertices**. This applies to the whole chamber, with no
upper bound on its facet count or labels. We make no such assertion
for a general nine-face of a ten-chamber.

Write \(V=v(P)\), where \(v\) counts vertices, and let \(m\) count
facets. The [fourteen-facet exclusion](compact_angular_fourteen.md#from-the-chamber-to-one-seven-face)
and the [two whole-chamber inputs](compact_angular_disjoint_child.md#the-whole-chamber-and-the-two-published-inputs)
give \(m\ge15\) and at least two disjoint pairs. The
[pair count](compact_angular_pair_union.md) gives \(V\ge164\).
Since the graph of \(P\) is nine-regular, it suffices to exclude
\(V=164\). Assume equality throughout.

## Removing the two exceptional faces

An eight-face with eleven sides is called a mark. If a mark occurs,
it belongs to a family of four pairwise disjoint facets by the
[three-vertex argument](compact_angular_disjoint_child.md#why-sixteen-does-not-suffice).
Every mark has [41 vertices](compact_angular_disjoint_child.md#using-the-lp-coordinates),
and every other facet has [at least 64](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions).
Here an eight-face has at least eleven sides by the
[two-factor exclusion](compact_angular_surplus.md#the-incompatible-pairs).
Thus all four facets would have to be marks and cover every vertex.

Every edge leaving a mark is perpendicular to it, since its retaining
walls are sides of the mark, all
[orthogonal to the mark's normal](compact_angular_disjoint_child.md#the-eight-face).
Two marks therefore admit at most one edge between them. Indeed
their two normals determine the Lorentz plane of the
[common perpendicular](compact_angular_perpendicular_pairs.md#one-pair-can-pay-for-only-one-edge).
The 41 edges leaving the first mark cannot all reach the other three.
This excludes marks.

If a seven-face of type \(\Delta^4\times\Delta^3\) occurs without
a mark, the [whole nine-chamber argument](compact_angular_min_vertices.md#the-whole-nine-chamber)
gives \(V\ge180\). Hence there is no such product. In particular,
every seven-face has at least ten sides by the
[two-simplex description](compact_angular_links.md#corners-and-groups).

## Counts used below

In any simple face we use the graph on its facets joining **disjoint**
pairs. Let \(D\) count its edges. A node of degree \(a\) in a graph
on \(s\) facets has \(s-1-a\) sides of its own. Their labels are the
other facets it meets. For a face of dimension \(d\) with \(d+b\)
sides use the [first-difference formulas](compact_angular_facet_transfer.md#summing-first-differences-over-facets)
\[
 g_1=b-1,\qquad g_2=\binom b2-D,\qquad
 v=\sum_{i=0}^{\lfloor d/2\rfloor}(d+1-2i)g_i,\qquad g_0=1 .
\]
The following lower bounds refer to arbitrary faces in this chamber.

* Every six-face has at least 15 vertices. It cannot be a simplex by
  the [five-wall rule](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).
  Thus \(g_1,g_2\ge1\) by the
  [face-vector inequalities](compact_angular_links.md#the-same-count-in-each-face),
  giving \(7+5+3=15\). With eight sides the two possible products
  have 15 or 16 vertices.
* A seven-face has [at least 32 vertices](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions).
  With eleven sides it has [at least 40](compact_angular_prism_rigidity.md#eleven-facets-in-dimension-seven)
  and \(g_2\ge3\). With twelve or more it has at least 42.
  With ten sides and a disjoint pair it has
  [exactly 32](compact_angular_fourteen.md#three-disjoint-pairs-force-a-missing-set-or-intersecting-prisms).
* An eight-face with twelve sides has
  [at least 66 vertices](compact_angular_prism_rigidity.md#the-one-remaining-vertex-in-an-eight-face),
  [at most two disjoint pairs](compact_angular_facet_transfer.md#an-eight-face-with-twelve-facets),
  and [at least 68 vertices if it has one pair](compact_angular_prism_rigidity.md#one-disjoint-pair-among-twelve-facets-in-dimension-eight).
  With thirteen or more sides it has
  [at least 78 vertices](compact_angular_pair_union.md#the-possible-sizes-of-the-facets).
  All eight-faces have \(g_3\ge2,\ g_4\ge1\).

Recall [two elementary edge counts](compact_angular_pair_union.md#two-counts-in-a-simple-face).
On a path \(B,A,C\) of two disjointness edges inside a face \(F\),
write \(x=v(A),\,y=v(B)\ge z=v(C),\,w=v(B\cap C)\). Then
\[
 w\le4z/5,\qquad
 4v(F)\ge5x+3(y+z)-2w\ge5x+3y+7z/5.                 \tag{1}
\]
Also, given disjoint facets \(X,Y\) of \(F\), any nonempty face \(Z\)
of \(F\) avoiding \(X\) and not contained in \(Y\) satisfies
\[
         5\,\#\{\text{vertices of }Z\text{ outside }X\cup Y\}
              \ge v(Z).                                      \tag{2}
\]
Indeed if \(Z\) meets \(Y\), every vertex of \(Z\cap Y\) sends one
edge of \(Z\) outside \(Y\), and the
[simplex group bound](compact_angular_groups.md#partition-the-directions)
allows at most four to arrive at any one vertex. We will use (2)
on two disjoint faces separately.

## A matching in the chamber

Suppose that the disjoint pairs of \(P\) form a matching. Let
\(X,Y\) be any pair. Each has \(s=m-2\ge13\) sides and at least
78 vertices, so at most eight vertices lie outside \(X\cup Y\).
Every other pair of \(P\) gives a pair in \(X\).

First suppose \(v(X)\le79\). An isolated edge of the disjointness
graph of \(X\) is impossible since its ends each have at least
eleven sides and 40 vertices. In each component with edges every
node thus lies on a path of length two. If any of the three sizes
on a path is at least 40, (1) gives
\[
             4v(X)\ge5\cdot32+3\cdot40+7\cdot32/5>316 .
\]
Hence every nonisolated node has ten sides and degree \(r=s-11\ge2\).
The ends of a path meet since three disjoint facets already cost
96 vertices. If their neighborhoods differ, the union of those
neighborhoods has at least \(r+1\) labels. Their intersection has
at most \(s-2-(r+1)=8\) sides and at most 16 vertices, so (1)
gives \(4v(X)\ge11\cdot32-2\cdot16=320\). Consequently the
two ends of every such path have identical neighborhoods. Each
component with edges is \(K_{r,r}\), since the neighborhoods of
the ends of an edge are disjoint and each member of either is
adjacent to exactly the other neighborhood.

Take a component containing a pair \(A_1B_1\) inherited from
\(P\). Pick another label \(A_2,B_2\) in each respective part.
The pairs \(A_1B_2,A_2B_1\) are disjoint in \(X\) but meet in
\(P\) by the matching hypothesis. Their two seven-faces in \(P\)
are disjoint because \(A_1,B_1\) are disjoint in \(P\). Both
avoid \(X\), and neither is contained in \(Y\) by simplicity,
since their two defining labels differ from \(Y\). By (2) they
require at least \(2\lceil32/5\rceil=14\) vertices outside
\(X\cup Y\), a contradiction.

Thus both ends of every pair have at least 80 vertices, leaving at
most four outside. Now (2) excludes even one additional pair in
either end, since \(32>5\cdot4\). Choose an end \(X\) with
\(v(X)\le82\). Its disjointness graph is a nonempty matching.
Each end of an edge there has \(s-2\) sides. If \(s\ge14\) the
two ends require at least \(2\cdot42\) vertices. Hence \(s=13\),
\(m=15\). The two ends have at least 40 vertices each. They have
even sizes by degree seven, so one end \(U\) has exactly 40.
There are at most two vertices of \(X\) outside this pair.

No additional pair arises inside \(U\), since it would give a
six-face of \(X\) of size at least \(15>5\cdot2\) in (2).
But \(U\) has eleven sides and
\(40=26+4g_2(U)+2g_3(U)\) with \(g_2(U)\ge3,\ g_3(U)\ge1\).
Thus \(g_2(U)=3\) and \(D(U)=3\). Restoring both pairs gives
a matching of size five in \(P\), contrary to the
[fifteen-facet exclusion](compact_angular_fifteen.md#the-disjoint-pairs-of-the-chamber).

## A component with two adjacent edges

On a path of length two in \(P\), a size of at least 78 gives
\[
             4V\ge5\cdot66+3\cdot78+7\cdot66/5>656 .
\]
Hence all members of this component have twelve sides and degree
\(r=m-13\ge2\). The ends \(B,C\) of the path meet. If their
neighborhoods differ, some neighbor of \(B\) meets \(C\). Inside
\(C\) this gives a seven-face disjoint from \(B\cap C\). Thus
\(w\le z-32\), giving \(4V\ge5x+3y+z+64\ge658\).
It follows as above that the component is \(K_{r,r}\).

We need the equality cases of the
[82-vertex union bound](compact_angular_pair_union.md#applying-the-counts-to-the-chamber).
Here are the details for the smallest facets. In a twelve-sided
eight-face \(X\), two disjoint pairs must use four different labels,
since a side disjoint from two others would have only nine sides.
If \(D(X)=2\), each of the four ends has ten sides, inherits the
other pair and has \(g_2=2\). The eight remaining sides each
inherit both pairs and have \(g_2\le4\). Hence the
[facet sum](compact_angular_facet_transfer.md#summing-first-differences-over-facets)
gives \(7\cdot4+3g_3(X)\le4\cdot2+8\cdot4=40\),
so \(g_3(X)\le4\).

If \(v(X)=66\), then \(D(X)=2\), since one pair requires 68
vertices and zero pairs give at least \(30+5\cdot6+3\cdot2+1=67\).
Thus \(66=50+3g_3+g_4\), and the Macaulay bounds for \(g_3\le3\)
force \(g_3=g_4=4\). The entries \(h_0,\ldots,h_3\) are
\(1,4,8,12\). Every facet has componentwise no larger entries by
[tilting its supporting functional](compact_angular_pair_union_ten.md#missing-sets-containing-a-given-facet).
Symmetry in dimension seven gives a maximum of 50 vertices.

Now take any two members of one part of \(K_{r,r}\), of sizes
\(x\le y\) and overlap \(w\). If \(x=66\), then \(w\le50\).
If \(x=67\), then \(w\le52\) by \(w\le4x/5\) and parity in
dimension seven. For \(x\ge68\) the union has size at least
\(\lceil6x/5\rceil\). In every case the union has at least
82 vertices. Since the opposite part has the same lower bound and
the two unions are disjoint, every two members of a part cover its
whole set of 82 vertices. The two parts cover the chamber's vertices.
Equality requires
\[
                    (x,y,w)=(66,66,50),(67,67,52),(68,68,54).
\]
If \(r\ge3\), each vertex carries at least \(r-1\ge2\) labels of
its part. An edge drops just one label, so no edge joins the two
parts, contrary to connectivity. We are left with \(r=2,\ m=15\).

## Facets with large overlap

Use the following form of the [blocker argument](compact_angular_pair_union_ten.md#missing-sets-containing-a-given-facet).
In a simple eight-face \(X\) fix a facet \(W\). For a set \(D\)
of other labels write \(X_D\) for their intersection in \(X\).
A blocker is a minimal \(D\) for which \(X_D\ne\varnothing\)
and \(X_D\cap W=\varnothing\). Its size is at most four since
\(D\cup\{W\}\) is minimally empty. Size one is allowed here.
By symmetry of \(h\) and pairing meeting sets with and without \(W\),
\[
 h_X(t)-h_W(t)=
 \sum_{X_D\ne\varnothing,\ X_D\cap W=\varnothing}
                  t^{|D|}(1-t)^{8-|D|}.
\]
In particular equality of entries through degree three is equivalent
to the absence of blockers of sizes one through three.

At a vertex \(p\) of \(X\) outside \(W\), the number \(k_p\)
of edges into \(W\) equals the size of the intersection of all
blockers among its eight labels. Indeed deleting a label allows
the other seven to meet \(W\) exactly when this deletes every
blocker. Each vertex of \(W\) sends one edge outside, so
\[
                 \sum_{p\notin W}(4-k_p)=4(x-w)-w.            \tag{3}
\]
Here \(x=v(X)\), \(w=v(W)\).

Let \(X,X'\) be the two members of one part, \(W=X\cap X'\).
For \(x=67,68\) the deficits (3) are respectively 8 and 2.
Any blocker of size at most three would force every vertex of
its face \(X_D\) to contribute at least one. This face has
dimension \(a\ge5\) and at least \(2a\ge10\) vertices by
\(g_1\ge1\) and the vertex formula. Thus the entries through
degree three agree.

At \(x=67\) these four entries would sum to \(w/2=26\).
Two pairs give at most \(1+4+8+12=25\). One pair is impossible.
Zero pairs give \(67=60+3g_3+g_4\), hence \(g_3=2\), and the
sum is \(1+4+10+12=27\).
At \(x=68\) positive deficit requires two distinct four-element
blockers \(M,N\) present at some vertex. If \(i=|M\cap N|\),
then \(X_{M\cup N}\) has dimension \(i\). Its at least \(i+1\)
vertices each contribute at least \(4-i\), exceeding the total
deficit of two for every \(0\le i\le3\).

## Why two 66-vertex facets cannot form a part

In either of \(X,X'\) the four paired sides have 32 vertices each.
The other eight have at most 50 each. Since
\[
                         8\cdot66=4\cdot32+8\cdot50,
\]
all eight have exactly 50, and attain the full first four
\(h\)-entries of their parent. Taking each in turn for \(W\) in
the blocker argument shows that no minimal empty triple or
four-set in this parent uses an unpaired label. None can consist
of paired labels alone, since three of the four contain a pair.

The eleven labels of \(P\) outside the two parts are exactly the
labels other than \(X'\) in the sides of \(X\), and conversely.
The common side \(W=X\cap X'\) has 50 vertices and is unpaired
in each. All eleven labels therefore occur in \(W\). A pair of
these labels is disjoint in \(X\) exactly when it is disjoint
in \(W\), since any new pair would be a minimal empty triple
with \(W\) in \(X\). This also holds in \(X'\). A minimal empty
five-set of these labels in either parent is
[already empty in the chamber](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).
There are no larger minimal empty sets. Thus **every subset of the
eleven labels meets in \(X\) exactly when it meets in \(X'\)**.

At a vertex of \(W\) every edge stays in \(X\cup X'\). A vertex
in \(X\setminus W\) carries eight of the eleven labels. These
same eight meet in \(X'\), giving another vertex on the edge
defined by the eight labels in \(P\). This is the other endpoint
of the unique edge leaving \(X\). The same holds with \(X,X'\)
interchanged. Again no edge goes to the opposite part, contradicting
connectivity. This excludes equality and proves the proposed bound.

The resulting ordinary LP row is \(f_0-166f_9\ge0\), valid
separately in every chamber surplus class \(b\ge6\), including
the pool. It uses the same common scale throughout. This note
does not change any registered LP or any reviewed dimension bound.
