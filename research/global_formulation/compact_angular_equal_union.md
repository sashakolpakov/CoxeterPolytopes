# Excluding equality in the two unions

**Proposal pending independent review.** A compact hyperbolic Coxeter
ten-chamber has at least **244 vertices**, subject to the geometric
inputs below. The equality case of the
[240-vertex comparison](compact_angular_pair_union_ten.md) would
require sixteen facets and four disjoint pairs forming a four-cycle.
In fact any two meeting facets with thirteen sides each cover at
least 122 vertices together. The improvements concern the whole
chamber and impose no upper cutoff on its number of facets.

Write \(v(F)\) for a vertex count and \(D(F)\) for the number of
disjoint pairs of facets of \(F\). Work in the face lattice of the
simple chamber, with each facet in a face labelled by its additional
original wall. No proper face is assumed to be Coxeter.

## Inputs and the reduction to small facets

Use the [whole-chamber inputs](compact_angular_disjoint_child.md#the-whole-chamber-and-the-two-published-inputs)
that there are \(m\ge16\) facets and at least two disjoint pairs.
Call a nine-face *small* if it has thirteen facets. The
[nine-face bounds](compact_angular_facet_transfer.md#nine-faces-and-the-overlap-of-two-small-facets)
and the [small-face count](compact_angular_nine_links.md) give
at least 96 vertices on a small face, and at least 120 on every
other nine-face, which has fourteen or more facets.

We first record that **a nine-face having a disjoint pair has at
least 126 vertices**. If every facet has at least twelve sides,
the disjoint pair gives \(2\cdot64\) by the
[eight-face minimum](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions).
Otherwise an eleven-sided facet \(A\) is a
[mark](compact_angular_eleven.md) with 41 vertices. By the
[mark count](compact_angular_disjoint_child.md#counting-the-marked-facets)
the nine-face has surplus \(b\ge8\) and at most \(b-7\) marks.
Of the \(b-3\) facets disjoint from \(A\), at least five are
unmarked. Choose two, \(B,C\). Each has at least 64 vertices.
As in the [edge count at a mark](compact_angular_sections8.md#how-disjoint-facets-constrain-the-next-two-dimensions),
no exterior vertex can send two edges into \(A\). Otherwise the
union of their retained side labels would be nine independent
spherical normals perpendicular to all retainers of \(A\), in a
space of signature \((8,1)\). Denote the three vertex counts by
\(x,y,z\), the overlap of \(B,C\) by \(w\), and the number outside
the union by \(t\). The \(x\) edges leaving \(A\) can reach at most
\(y+z-2w\) vertices in the union of \(B,C\), since they can enter
just one new facet. Thus \(x\le y+z-2w+t\). Combining \(t\ge0\)
and this estimate gives
\[
                 2v\ge3x+y+z\ge3\cdot41+2\cdot64=251.
\]
This proves the claim, including when products occur among the
seven-faces.

Join disjoint facets of the ten-chamber by edges. If a component
consists of a single edge, both ends meet both members of another
disjoint pair. They inherit a disjoint pair each and give at least
252 vertices. Otherwise each nonisolated node lies on a path of
two edges. With \(x\) the size of its middle facet and \(y\ge z\)
the sizes at the ends, the [disjoint-star count](compact_angular_pair_union.md#two-counts-in-a-simple-face)
gives
\[
                     4v(P)\ge5x+3y+7z/5 .
\]
If any one is not small, the right side is at least
\(5\cdot96+3\cdot120+7\cdot96/5>4\cdot243\).

It remains to consider a graph whose nonisolated nodes are all
small. The sides of a small facet meet pairwise, so meeting is
transitive among these nodes. The graph there is complete
multipartite. Three parts give 288 vertices. With two parts the
graph is \(K_{s,s}\), since each node misses \(s=m-14\ge2\)
facets. The two unions of the parts are disjoint.

Already the previous lower bound of 120 for the union of any two
members of a part would force, at \(v(P)=240\), that any two
members cover that entire part's vertex set. Thus every vertex
in the part belongs to at least \(s-1\) members. If \(s\ge3\),
every edge from it keeps at least one of those labels, so no
edge leaves the part. This contradicts connectivity. Equality
therefore requires \(s=2\), giving \(m=16\), \(D(P)=4\), surplus
six and \(g_2(P)=11\). We now exclude this case and sharpen the
bound for every \(s\).

## The small-face calculation

Let \(X\) be a small nine-face, \(x=v(X)\), and \(W\) a facet of
\(X\) with \(w=v(W)\). We prove
\[
 \begin{array}{c|ccc}
 x&96&98&100\\ \hline
 \text{upper bound on }w&70&74&78
 \end{array}                                                    \tag{1}
\]
using the [small-face identities](compact_angular_pair_union_ten.md#identities-for-a-small-face).
We recall the needed information. Write \(h\) for the coefficients
of \(\sum f_k(t-1)^k\), \(g_i=h_i-h_{i-1}\), \(h_{-1}=0\).
Put \(a=g_3(X),\,b=g_4(X)\). By symmetry the first half of
\(h(X)\) is
\[
             1,4,10,10+a,10+a+b,\qquad x=70+4a+2b.
\]
Here \(b\ge3\). Macaulay gives \(b\le a\) for \(a\le3\) and
\(b\le5\) for \(a=4\). Consequently the possible \((a,b)\) for
the three entries of (1) are respectively
\((4,5),(5,3)\), then \((5,4)\), then \((5,5),(6,3)\).

All thirteen facets \(Y\) of \(X\) have twelve sides. Set
\(D_Y=D(Y)\) and let \(A_Y=1\) if \(Y\) has a product facet
\(\Delta^4\times\Delta^3\), otherwise zero. The
[pair count](compact_angular_nine_links.md#the-pairs-seen-from-one-facet)
and [prism bounds](compact_angular_prism_rigidity.md#rows-on-a-common-support)
give
\[
 \begin{gathered}
  D_Y\in\{0,1,2\},\quad \sum D_Y=30-3a,\quad
  A_Y=1\ \Longrightarrow\ D_Y=2,\quad \sum A_Y\le2,\\
  v(Y)\ge67-D_Y/2-2A_Y,\qquad D_Y=1\ \Longrightarrow\ v(Y)\ge68.
 \end{gathered}                                                  \tag{2}
\]
In particular every facet has at least 66 vertices except for a
possible loss of two on each of at most two facets. We use also
\[
 \begin{aligned}
 v(Y)&=60-5D_Y+3g_3(Y)+g_4(Y),\qquad g_4(Y)\ge1,\\
 \sum_Y v(Y)&=9x,\qquad \sum_Y g_3(Y)=7a+4b .
 \end{aligned}                                                  \tag{3}
\]

### The exterior of a facet

For a set \(D\) of labels other than \(W\) let \(X_D\) denote their
intersection in \(X\). Call \(D\) a blocker if it is minimal with
\(X_D\ne\varnothing\) and \(X_D\cap W=\varnothing\). Its size is
two to four since all facets of \(X\) meet pairwise and
\(D\cup\{W\}\) is a [minimal missing set](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).
Every vertex or edge outside \(W\) belongs to a blocker face \(X_D\)
by taking a minimal subset of its labels. At an outside vertex \(p\)
the number \(k_p\) of edges entering \(W\) is the size of the
intersection of the blockers there. Indeed a release must break
every blocker and then the remaining eight labels meet \(W\).
All vertices of \(W\) have one edge leaving it. Thus
\[
        \sum_{p\notin W}(4-k_p)=4x-5w,\qquad w\le4x/5.          \tag{4}
\]
Any common label of all blockers gives another facet \(Z\) of
size \(w\). Its union with \(W\) covers every vertex, and the edges
leaving \(Z\) at vertices of \(Z\setminus W\) match those vertices
bijectively with \(W\setminus Z\) by reversing the edges.

By the [blocker identity](compact_angular_pair_union_ten.md#missing-sets-containing-a-given-facet)
\[
 h_X(t)-h_W(t)=
  \sum_{\substack{X_D\ne\varnothing\\X_D\cap W=\varnothing}}
                 t^{|D|}(1-t)^{9-|D|}.
                                                               \tag{5}
\]
The sets in this sum contain blockers. The leading coefficient in
ascending degree therefore counts the shortest blockers. In particular
the coefficient in degree two is \(D_W\), also directly by the
pairwise meeting property in \(X\). If the only blocker below size
four is a single triple \(C\), its supersets contribute
\(t^3 h_{X_C}(t)\) by simplicity and the same face-polynomial formula.
The remaining contribution in degree four counts the four-element
blockers.

A blocker of size two costs at least 40 in (4), and one of size
three costs at least 15. Indeed all vertices of its seven- or
six-face have \(k_p\le2\) or \(k_p\le3\) respectively. The
[first-difference bounds](compact_angular_links.md#the-same-count-in-each-face)
give at least \(20,15,10\) vertices in dimensions \(7,6,5\)
respectively, by taking the guaranteed positive differences to
be one and the remaining differences zero.

### The case \(x=96\)

Assume \(w\ge71\). By (4) there is no blocker of size two, hence
\(D_W=0\). From (2) the sum of the other twelve vertex counts
is at least
\[
          12\cdot67-(30-3a)/2-4 .
\]
This is \(791\) at \(a=4\), and \(792.5\) at \(a=5\).
The sum is at most \(864-71=793\). Every \(D_Y=1\) costs at least
\(1.5\) over the estimate. At \(a=5\) the odd sum of the \(D_Y\)
requires at least one, impossible. At \(a=4\) any positive number
of such facets would require at least two, again impossible.

Thus nine of the other facets have \(D_Y=2\), three have \(D_Y=0\),
and \(w\le73\). Each of the latter three has at most 69 vertices,
hence \(g_3(Y)\le2\) by (3). Also \(g_3(W)\le4\).
At \(D_Y=2,A_Y=0\) the two pairs use four different labels.
The [facet sum](compact_angular_pair_union_ten.md#a-small-face-with-96-vertices)
gives \(7\cdot4+3g_3(Y)\le4\cdot2+8\cdot4\), so \(g_3(Y)\le4\).
At \(A_Y=1\) the budget allows at most 66 vertices and at most
one such facet can reach 66, since each starts at 64. Then (3)
gives \(g_3(Y)\le4\) except for at most one facet with \(g_3(Y)=5\).
This gives \(\sum g_3(Y)\le4+3\cdot2+9\cdot4+1=47\), contradicting
\(7a+4b=48\).

### The case \(x=100\)

Assume \(w\ge79\), so \(w=79\) or \(80\) by (4). The deficit
is at most five, so all blockers have size four. The first four
entries of \(h(W)\) agree with those of \(h(X)\) by (5).
Symmetry gives \(h_4(W)=w-50-2a\), so the number of blockers is
\(75+a-w\le2\). There must be at least one.

One blocker would give four common labels. Two blockers require
\(a=6,w=79\), with positive deficit five. They must occur together
at some vertex. If the two sets share \(r\) labels then their
faces intersect in dimension \(1+r\), with at least \(2+r\)
vertices each costing \(4-r\) in (4). Thus
\((2+r)(4-r)\le5\), requiring \(r=3\). Either way at least
four facets including \(W\) have size \(w\), impossible since
\[
               9x\ge4\cdot79+9\cdot66-4=906 .
\]

### The case \(x=98\)

Assume \(w\ge75\). Now \(w\le78\), \(a=5,b=4\), and there is
no blocker of size two. At \(w=75\), (3) and Macaulay force
\(g_3(W)=4\), since \(3g_3(W)+g_4(W)=15\).
Thus \(h_3(W)=14,\ h_4(W)=17\). Equation (5) gives exactly one
triple blocker \(C\), and its supersets already contribute at least
two in degree four, since the six-face \(X_C\) has at least eight
facets. This exhausts \(h_4(X)-h_4(W)=19-17=2\). Hence at every
outside vertex \(k_p=3\), giving deficit \(98-75=23\), contrary
to (4) which gives 17.

For \(w\ge76\) the deficit is at most twelve. All blockers have
size four. Their number is \(79-w\) by (5), since
\(h_4(W)=w-60\). They have at most one common label, as three
facets of size at least 76 would give
\(9x\ge3\cdot76+10\cdot66-4=884>882\). This excludes one blocker.
Two blockers would have to overlap at some vertex since the deficit
is then seven. With \(r\le1\) common labels they would cost
\((2+r)(4-r)\ge8\), impossible.

We are left with \(w=76\) and three blockers \(D_1,D_2,D_3\).
Put \(r_{ij}=|D_i\cap D_j|\) and \(r=|D_1\cap D_2\cap D_3|\le1\).
Let \(u_{ij}\) count outside vertices carrying precisely blockers
\(i,j\), and \(t\) those carrying all three. There are 22 outside
vertices covered by the three five-faces, each with at least ten
vertices. With \(u=\sum_{i<j}u_{ij}\), this gives
\[
       u+2t\ge8,\qquad
       \sum_{i<j}(4-r_{ij})u_{ij}+(4-r)t=12 .                 \tag{6}
\]
Whenever \(u_{ij}+t>0\), the pair of faces intersects in dimension
\(1+r_{ij}\), so \(u_{ij}+t\ge2+r_{ij}\).

If all \(r_{ij}\le2\), the deficit in (6) is at least
\(2u+3t\ge16-t\). Thus \(t\ge4\), forcing \(t=4,u=0,r=1\).
Every pair of faces then has the same vertices as the triple
intersection. By simplicity the three pairwise unions of the label
sets coincide. Every label occurs at least twice, but after removing
the one common label the remaining nine occurrences cannot come
in pairs.

Otherwise take \(r_{12}=3\). The other two pair intersections of
labels have size \(r\) or \(r+1\), at most two. If \(t=0\) at
least two pairs of faces must intersect. Indeed the exterior
vertices form a connected graph by descending a generic linear
functional putting \(W\) highest, and each exterior edge lies in
a blocker face. Two intersecting pairs cost at least \(5+8>12\)
in (6).

For \(t>0\), the contribution of the first pair and the triple
alone is at least \(5+(3-r)t\), since \(u_{12}+t\ge5\).
If \(t\le r+1\), each other pair adds at least
\((3-r)(2+r-t)\), giving a total of at least 13 for \(r=0,1\).
If \(t\ge r+3\), already \(5+(3-r)t>12\).
Hence \(t=r+2\) and the first contribution is at least eleven.
The other two pairs can have no vertices of their own since each
costs at least two. Thus \(r_{13}=r_{23}=r\). The third blocker
avoids both labels in the symmetric difference of the first two.
Their total union has \(5+4-r\) labels, so the triple intersection
has dimension \(r\). A point or segment has only \(r+1\) vertices,
contradicting \(t=r+2\). This proves (1).

## Conclusion

For two meeting small facets let \(x\) be the smaller vertex count.
It is even by the degree sum in dimension nine. When \(x\le100\)
the table (1) gives union size at least \(2x-w\ge122\).
For \(x\ge102\) use \(w\le4x/5\), giving at least \(6x/5>122\).
Both parts of the complete bipartite graph therefore cover at least
122 vertices each. Together with the other graph cases this gives
\(v(P)\ge244\).

The corresponding proposed count is \(f_0\ge244 f_{10}\), including
the same lower bound separately in each whole-chamber surplus class
with its actual vertex sum. No claim about proper ten-faces,
an LP certificate or a dimension exclusion follows here.
