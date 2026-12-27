# Two pairs of facets in dimension ten

**Proposed bound, pending independent review.** A compact hyperbolic
Coxeter ten-chamber has at least **240 vertices**. The improvement over
the [earlier count](compact_angular_facet_transfer.md#the-whole-ten-chamber)
concerns the case of two families of small facets. In each family
the union of any two members contains at least 120 vertices.
We use only the combinatorics of the proper faces after applying the
indicated geometric inputs. We never assume they are Coxeter.

Write \(v(F)\) for a vertex count. Call a nine-face *small* if it has
thirteen facets. Each small face has at least
[96 vertices](compact_angular_nine_links.md). Its facets meet pairwise,
and each of them has twelve sides. All other nine-faces have
[at least fourteen facets and 120 vertices](compact_angular_facet_transfer.md#nine-faces-and-the-overlap-of-two-small-facets).

## Identities for a small face

For a simple \(d\)-polytope \(F\) write \(h_j(F)\) for the coefficient
of \(t^j\) in \(h_F(t)\), with
\[
 h_F(t)=\sum_{k=0}^d f_k(F)(t-1)^k,\qquad
 g_j(F)=h_j(F)-h_{j-1}(F),\qquad h_{-1}=0 .
\]
Use Dehn–Sommerville symmetry and the
[facet sum](compact_angular_facet_transfer.md#summing-first-differences-over-facets)
\[
 \sum_{Y\text{ facet of }F}g_j(Y)
     =(d-j+1)g_j(F)+(j+1)g_{j+1}(F).                       \tag{1}
\]
Indeed a \(k\)-face is in \(d-k\) facets, giving the sum of
their \(h\)-polynomials as \(d h_F-(t-1)h'_F\). Also
\(v(F)=h_F(1)=\sum_{j\le d/2}(d+1-2j)g_j(F)\).

Fix a small \(X\), let \(x=v(X)\) and put \(a=g_3(X), b=g_4(X)\).
Its first three differences are \(1,3,6\). Thus
\[
       x=70+4a+2b,\qquad b\ge3 .
\]
The last inequality follows from \(6b=\sum_Y g_4(Y)\ge13\)
by (1), since \(g_5(X)=0\) and every eight-face has
[positive fourth difference](compact_angular_links.md#the-same-count-in-each-face).
We use the Macaulay bounds \(g_4\le g_3\) when \(g_3\le3\)
and \(g_4\le5\) when \(g_3=4\).

For a facet \(Y\) of \(X\) let \(D_Y\) be the number of disjoint
pairs among the twelve sides of \(Y\). Put \(A_Y=1\) if one of
those sides is a product \(\Delta^4\times\Delta^3\), otherwise zero.
Use the [twelve-facet estimates](compact_angular_facet_transfer.md#an-eight-face-with-twelve-facets)
and the [product count](compact_angular_nine_links.md#the-pairs-seen-from-one-facet).
They give
\[
 g_2(Y)=6-D_Y,\qquad D_Y\le2,\qquad
 \sum_Y D_Y=30-3a,\qquad \sum_Y A_Y\le2 .
\]
The third identity follows from (1) with \(d=9,j=2\). A product
side misses two other sides in \(Y\), so \(A_Y=1\) implies \(D_Y=2\).
By the [prism and small-facet estimates](compact_angular_prism_rigidity.md#rows-on-a-common-support),
\[
          v(Y)\ge64,\qquad 2v(Y)\ge134-D_Y-4A_Y.             \tag{2}
\]

### Missing sets containing a given facet

Fix one facet \(W\) of \(X\), and let \(w=v(W)\). The other twelve
labels give the twelve sides of \(W\). For a set \(D\) of those
labels let \(X_D\) be the corresponding intersection in \(X\).
Then
\[
 h_X(t)-h_W(t)
    =\sum_{\substack{X_D\ne\varnothing\\X_D\cap W=\varnothing}}
         t^{|D|}(1-t)^{9-|D|}.                             \tag{3}
\]
Indeed by symmetry \(h_X(t)=t^9 h_X(1/t)\), a sum of the displayed
monomials over all meeting subsets of facet labels by simplicity.
For each \(D\) meeting \(W\) the two terms for \(D,D\cup\{W\}\)
combine to \(t^{|D|}(1-t)^{8-|D|}\), giving exactly \(h_W(t)\).
In particular the first nonzero coefficient of (3) counts the
shortest sets in the sum. Also \(h_j(W)\le h_j(X)\) for all \(j\).
For the latter inequality use a generic linear orientation of \(X\)
in which all vertices in \(W\) lie higher than the other vertices,
by a small tilt of a supporting functional. All outgoing edges from
a vertex in \(W\) then lie in \(W\). The number of vertices with
outdegree \(j\) is \(h_j\), by counting faces at their minima.

Call an inclusion-minimal \(D\) in (3) a *blocker*. Then \(D\cup\{W\}\)
is minimally empty in \(X\), so \(2\le |D|\le4\) by pairwise
meeting and the [five-wall bound](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).
For a vertex \(p\) outside \(W\) let \(k_p\) count edges into \(W\).
The nine labels at \(p\) contain at least one blocker. The edge
releasing a label enters \(W\) exactly when that label belongs to
every blocker at \(p\). Indeed the eight remaining labels meet \(W\)
precisely when none of the blockers survives, and their intersection
in \(X\) is the edge. Thus \(k_p\) is the size of the intersection
of the blockers at \(p\). Each vertex of \(W\) sends exactly one edge
outside, giving
\[
           \sum_{p\notin W}(4-k_p)=4(x-w)-w\ge0 .            \tag{4}
\]

## The largest possible overlaps

We claim \(w\le72\) if \(x=96\), and \(w\le76\) if \(x=98\).

### A small face with 96 vertices

Here \(2a+b=13\) and Macaulay gives \(a\ge4\). Summing (2)
over the twelve facets other than \(W\) yields
\[
 w=9x-\sum_{Y\ne W}v(Y)
    \le 864-12\cdot67+18/2+4=73 .
\]
Suppose equality holds. Then \(\sum D_Y=18\), \(D_W=0\),
\(a=4,\ b=5\), and every \(Y\ne W\) attains equality in (2).
In particular every \(D_Y\) is even. There are nine facets with
\(D_Y=2\) and three besides \(W\) with \(D_Y=0\).
These three have 67 vertices and \(g_3(Y)=2\), since
\(v(Y)=60+3g_3(Y)+g_4(Y)\) and Macaulay rules out \(g_3\le1\).
At \(W\), \(h_3(W)=10+g_3(W)\le h_3(X)=14\).

Each facet with \(D_Y=2\) has \(g_3(Y)\le4\). When \(A_Y=1\),
equality in (2) gives \(v(Y)=64\), and
\(64=50+3g_3(Y)+g_4(Y)\) suffices. Otherwise the two disjoint
pairs use four different labels, since a side missing two others
would have nine facets and would be a product. Each of the four ends
has ten facets and inherits the other pair, so has \(g_2\le2\).
The eight remaining sides have eleven facets and inherit both
pairs, giving \(g_2\le4\). By (1) with \(d=8,j=2\),
\[
             7\cdot4+3g_3(Y)\le4\cdot2+8\cdot4=40 .
\]
Consequently \(\sum_Y g_3(Y)\le3\cdot2+4+9\cdot4=46\).
But (1) with \(d=9,j=3\) gives \(7a+4b=48\), a contradiction.

### A small face with 98 vertices

Here \(2a+b=14\). Since \(b\ge3\) and \(a=4\) would require
\(b=6\), Macaulay gives \(a=5,b=4\). Therefore
\[
          h(X)=(1,4,10,15,19,19,15,10,4,1).
\]
Suppose \(w\ge77\). By (4) the only values are 77 and 78,
with total deficits 7 and 2 respectively. A blocker of size at
most three forces every vertex of \(X_D\) to contribute at least
one to the deficit. This face has dimension at least six and
therefore at least eight vertices, since a six-simplex would
violate the five-wall bound.
Thus every blocker has size four.

By (3) the first four entries of \(h(W)\) are \(1,4,10,15\),
so its middle entry \(h_4(W)\) equals \(w-60\). The number of
blockers is \(h_4(X)-h_4(W)=79-w\). One blocker would give
\(k_p=4\) everywhere outside \(W\), contrary to positive deficit.
Thus \(w=77\) with exactly two blockers \(M,N\).

Some outside vertex carries both, since otherwise the deficit
again vanishes. Put \(r=|M\cap N|\). Then \(X_{M\cup N}\) has
dimension \(1+r\) and at least \(2+r\) vertices, each contributing
\(4-r\). The inequality \((2+r)(4-r)\le7\) forces \(r=3\).
Every outside vertex therefore lies on each of the three facets
labelled by \(M\cap N\). For such a facet \(Z\), the union of
\(Z,W\) contains every vertex. Edges releasing \(Z\) from
\(Z\setminus W\) match those vertices bijectively to the vertices
of \(W\setminus Z\), since the reverse edge releases \(W\).
Thus \(v(Z)=w\). Now four facets with 77 vertices and nine with at
least 64 require \(9x\ge4\cdot77+9\cdot64=884\), whereas \(9x=882\).
This proves the claim.

## The chamber

Two meeting small facets of the chamber, with vertex counts \(x\le y\),
have at least 120 vertices in their union. Indeed these counts are
even by degree nine. If \(x=96\) or \(98\) the overlap bounds just
proved give \(2x-w\ge120\). For \(x\ge100\), (4) gives
\(w\le4x/5\) and the union has at least \(6x/5\) vertices.

Finish with the [disjointness graph](compact_angular_facet_transfer.md#the-whole-ten-chamber)
on the chamber facets. There are \(m\ge16\) facets and at least two
disjoint pairs. A component consisting of one edge gives two disjoint
facets with \(m-2\ge14\) sides each, hence at least
120 vertices apiece. Otherwise every nonisolated node occurs on a
path of two edges. Write \(x\) for the vertex count of its middle
facet and \(y\ge z\) for the counts at the ends. The
[edge count](compact_angular_min_vertices.md#an-eight-face-without-product-facets)
gives \(4v(P)\ge5x+3y+7z/5\). If any member is not small, the
right side is at least \(5\cdot96+3\cdot120+7\cdot96/5>960\).

In the remaining case all nonisolated nodes are small. Meeting
among them is transitive, since the sides of a small facet meet
pairwise. Hence the graph there is complete multipartite. Three
parts already give \(3\cdot96\) vertices. With two parts, each
contains at least two members, since a thirteen-sided facet misses
at least two other facets. Take the union of two members in each
part. The unions are disjoint and each has at least 120 vertices.
This proves the proposed bound without any upper cutoff on the
number of facets.
