# Edges at the two ends of a diameter

Let \(P\) be a compact hyperbolic Coxeter chamber and \(p,q\) two
vertices at its diameter \(\Delta\). The local arguments below need
only the indicated diagram at \(p\). For the final dimension-specific
counts we use the following explicit input from the
[diameter endpoint analysis](compact_angular_contact_balance.md#the-smaller-set-at-both-ends-of-a-diameter).
There is a choice of \(p,q\) with both diagrams in the corresponding list.

| Dimension | Permitted endpoint diagrams |
|---|---|
| 9 | \(B_9,D_9,B_8+A_1,D_8+A_1,E_8+A_1\) |
| 10 | \(D_{10},D_9+A_1\) |

The proof of the incidence inequalities is conditional on that input.
It does not transfer the list to maxima at arbitrary centers. All
counts below use the existing angular LP measurements. No new
variables, cutoff on labels or restrictions on the 26 feature prices
are needed. These are proposed consequences pending review.

## Three local facts

The chamber is simple. Indeed the unit outward normals at a point of
intersection have pairwise nonpositive inner products in its Euclidean
tangent space. A dependence of mixed signs would equate two vectors
with nonpositive mutual product, forcing both to vanish. A nonzero
nonnegative combination cannot vanish, by pairing it with an interior
point. At a vertex the incident normals therefore form a basis.

**Groups of directions.** Number the incident walls at \(p\) by
\(I\). Edge \(j\) leaves wall \(j\) and retains the others. Write
\(W_j\) for the single new wall at the other endpoint. If two
directions span a triangular face then \(W_j=W_k\), since the side
opposite \(p\) lies on both entering walls and a codimension-one
face of the polygon has only one additional wall.

At most four directions have the same entering wall \(W\).
Indeed the walls \(I\cup\{W\}\) have empty intersection, whereas
deleting any direction with entering wall \(W\) leaves an intersection
at the corresponding neighbor. Thus a minimal empty subset contains
\(W\) and every such direction. It has at most five members by the
standard Lannér bound for compact Coxeter chambers. For the link
between minimal empty intersections and this bound see the
[five-wall argument](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).

**A short side forces a triangle.** Let \(G\) be the incident Gram
matrix of unit normals at \(p\), \(C=G^{-1}\), and \(v_j\) the outgoing
unit tangent of edge \(j\). It is the negative of the normalized dual
of normal \(j\). Hence
\[
 k_{jk}=v_j\cdot v_k=\frac{C_{jk}}{\sqrt{C_{jj}C_{kk}}}\ge0 .
\]
The inequality follows from inverse positivity of a positive definite
matrix with nonpositive off-diagonals. It applies at every vertex,
so each two-face is a nonobtuse polygon.

Put \(r(k)=\operatorname{artanh} k\). On a polygon with at least four
sides, each side of length \(L\) incident to a corner of cosine \(k\)
has \(L>r(k)\). In fact, if the other corner has cosine \(u\), the
two neighboring sides of this side have disjoint supporting lines
with a positive common perpendicular. Projection onto either line
lands in its segment for points of the polygon, by the endpoint
angles, so a closest pair on these two segments gives the common
perpendicular. The negative product of the outward normals is
\(\sqrt{1-k^2}\sqrt{1-u^2}\cosh L-ku>1\). This follows by resolving
each normal along the side tangent and its perpendicular, as in the
[side calculation](compact_angular_corner_lengths.md#a-lower-bound-at-one-corner).
Thus \(L>r(k)+r(u)\). In particular, if \(L_j\le r(k_{jk})\),
then directions \(j,k\) have the same entering wall.

**Distance from the other endpoint.** Write
\(q=\cosh\Delta\,p+\sinh\Delta\,v\) with \(v\) a unit tangent at
\(p\). The other endpoint \(p_j\) of edge \(j\) is
\(\cosh L_j\,p+\sinh L_j\,v_j\). Since \(-q\cdot p_j\le\cosh\Delta\),
\[
  0<\tanh(L_j/2)\le \tanh\Delta\,(v\cdot v_j)< v\cdot v_j . \tag{1}
\]
Consequently the diameter pair cannot share all walls of any one
component at \(p\). Otherwise \(v\) is orthogonal to that component's
normal span and hence to its duals. In particular a reducible
endpoint cannot be adjacent to its diameter partner.

## The first two directions at a long end

Number \(B_m\) from the simple end towards the double bond, and
\(D_m\) from the long tip towards the fork with leaves \(m-1,m\).
In a Euclidean orthonormal basis \(e_a\), write \(w_j=e_1+\cdots+e_j\).
For \(B_m\) the unit simple normals are
\((e_j-e_{j+1})/\sqrt2\) for \(j<m\), and \(e_m\). In \(D_m\)
use the same differences and \((e_{m-1}+e_m)/\sqrt2\) at the last
node. The normalized duals are \(w_j/\sqrt j\) along the chain
through \(m\) for \(B_m\), through \(m-2\) for \(D_m\), and
\((w_{m-1}\pm e_m)/\sqrt m\) on the two \(D_m\) leaves. Their
negatives give the outgoing directions.

In particular the correlation with a chain node \(i\) is
\(\sqrt{j/i}\) on its left (\(j<i\)) and \(\sqrt{i/j}\) on its
right (\(j>i\)). On either fork leaf to its right the value is
\(\sqrt{i/m}\), regardless of the leaf's index. The two fork
leaves have mutual correlation \((m-2)/m\).

Suppose that \(q\) lies on the face obtained by releasing the first
\(a\) nodes, with \(1\le a\le3\). If there is a separate singleton,
release it as well. Then \(v\) is in the span of the corresponding
duals. In the large component this span is
\(\langle e_1,\ldots,e_a\rangle\), and a singleton contributes an
orthogonal summand. For a later chain node \(k\) put \(h=k\), and
for either fork leaf put \(h=m\). Projection and (1) imply
\[
                   L_k<2r\!\left(\sqrt{a/h}\right).             \tag{2}
\]
If \(j\) immediately precedes \(k\) along the chain, or \(j=m-2\)
and \(k\) is a fork leaf, their actual corner cosine is
\(\sqrt{j/h}\). Hence (2) forces a triangle on \(j,k\) whenever
\[
                       j(1+a/h)^2\ge4a .                       \tag{3}
\]
This is just the double-angle formula for the hyperbolic tangent.

* With \(a=1\), use the chain starting at node \(3\), continuing
  through both fork bonds in type \(D\). At \(j=3,h=4\) the left
  side of (3) is \(75/16>4\), and \(j\ge4\) suffices thereafter.
  For \(m\ge8\) at least five nodes are connected by these forced
  triangles. They all have the same entering wall, a contradiction.
* With \(a=2\) and \(m\ge9\), start at node \(5\). For chain bonds
  with \(j=5,6,7\), the left side is respectively
  \(80/9,486/49,175/16\), each greater than eight. At the fork
  with \(m=9\) it is \(7(11/9)^2>8\). All remaining bonds have
  \(j\ge8\). Thus every node from \(5\) onwards, including both
  fork leaves if present, belongs to one group. Again there are
  at least five.

In particular for an irreducible endpoint on the list the other
diameter endpoint is outside the **entire polygon** releasing
directions \(1,2\). For a \(B\) or \(D\) endpoint with a singleton
it is outside the polygon releasing the singleton and direction
\(1\). This is a statement about specific incident faces. It does
not assume that nonobtuse polytopes in general have no diameter edge.

## One more direction

We can also rule out the entire three-face releasing the first
three nodes at an irreducible endpoint, or the first two nodes and
the singleton at a \(B\) or \(D\) endpoint with a singleton.
This strengthening is independent of the edge count below.

For \(a=3\) start at \(j=6\). Along the chain the left side of
(3) for \(j=6,7,8\) is respectively
\(600/49,847/64,128/9\), all greater than twelve. At the fork
of \(D_9,D_{10}\) it is respectively \(7(4/3)^2,8(13/10)^2\),
again greater than twelve. In \(D_{10}\) this connects five
nodes, as required. In rank nine it connects the last four.
With \(a=2\) in rank nine we already have five. With \(a=2\)
in rank eight the chain calculation above and \(6(5/4)^2>8\)
at the fork connect the last four.

It remains to treat the last four directions in ranks \(m=8,9\)
with \(a=m-6\). Denote their diagram by \(G_0=B_4\) or \(D_4\).
If they share entering wall \(W\), the minimal empty subset
argument proves that \(G_0\cup\{W\}\) itself is Lannér. Write
\(\mu_i\) for the negative product of the unit normal of \(W\)
with the \(i\)-th normal. These numbers are nonnegative since
\(W\) meets every incident wall. The Schur complement requires
\[
           \mu_{G_0}^{\top} C_{G_0}\mu_{G_0}>1 ,
\]
where \(C_{G_0}\) is the inverse Gram of the four nodes.

If \(W\) has only one bond to the four nodes this is impossible.
In \(D_4\) the inverse diagonals are \(4\) at the center and
\(2\) at each leaf. Delete a fork leaf other than the attachment.
The remaining chain \(A_{m-1}\) together with \(W\) is spherical
because this deletion is one of the four directions. By the finite
classification, the bond has label at most four, and at an internal
node of that chain it must be simple. In particular a bond at the
center must be simple. This gives \(\mu_i^2(C_{G_0})_{ii}\le1\).
In \(B_4\) the diagonals in order are \(2,4,6,4\). Deleting the
double-bond tip leaves \(A_{m-1}\) as before, so a bond at either
of the first two nodes must be simple. At the third node it would
give a nonspherical four-node subsystem consisting of the last
three nodes and \(W\), since no finite trivalent diagram has a
double bond. At the last node only a simple bond is allowed, since
two successive bonds of label at least four are nonspherical.
These possibilities again fail the strict Schur comparison.

Two or more attachments give a cycle, which must use all five
nodes since every proper subset is spherical. This leaves only
\(B_4\) with \(W\) attached at the first and last nodes. Put
\(j=m-3\) and denote the unit normal of \(W\) by \(N\).
Decompose it as
\[
          N=s p+\beta v_j+z,\qquad z\perp p,v_j .
\]
Here \(\beta=(C\mu)_j/\sqrt{C_{jj}}\ge\sqrt{2j}/2\) by the first
attachment, since the full \(B_m\) diagonal is \(2j\). The retained
last three normals are perpendicular to both \(p\) and \(v_j\).
Their \(B_3\) inverse diagonal at the last node is three. Thus
\(\|z\|^2\ge3/4\) by the other attachment. Since \(N\cdot p_j=0\),
\[
 \frac{\beta^2}{\cosh^2 L_j}=\beta^2-s^2=1-\|z\|^2\le 1/4 .
\]
We obtain \(\cosh L_j\ge\sqrt{2j}>3\), whereas (2) gives
\(\cosh L_j<(j+a)/(j-a)\le3\). This completes the three-face
exclusion.

## The ordinary count and its exact lift

Let \(U=\mathtt{face\_units\_0}\) be one chamber's common ordinary
weight. Write \(M_{r,T}=\mathtt{face\_single}_{r,T}\) for the
ordinary sum of occurrences of \(T\) in rank \(r\) retaining sets.
An ordinary count below already includes \(U\). Define
\[
 \begin{array}{c|c|c}
 n & \mathcal I & \mathcal J\\ \hline
 9 & B_9,D_9 & B_8,D_8,E_8\\
 10& D_{10} & D_9
 \end{array}
\]
and put \(N_0=\sum_{T\in\mathcal I}M_{n,T}\),
\(N_1=\sum_{T\in\mathcal J}M_{n,T}\). Rank forces each occurrence
in \(N_0\) to be the entire diagram and each in \(N_1\) to be
accompanied by just one singleton.

At each irreducible vertex in these classes, deleting the first
node gives an edge retaining a member of \(\mathcal J\). No other
deletion does so. For a vertex in \(N_1\) exactly the singleton
deletion gives such an edge. Conversely every endpoint of any such
edge belongs to these classes. Indeed the connected spherical
extensions at ranks nine and ten are checked by deleting a node
from \(A_n,B_n,D_n\). Type \(A_n\) gives no member of \(\mathcal J\),
the long-tip deletion is unique in each permitted \(B_n,D_n\),
and \(E_8\) has no connected extension. A disconnected extension
adds a singleton. Thus
\[
                2\sum_{T\in\mathcal J} M_{n-1,T}=N_0+N_1 .
\]
The two chosen diameter endpoints supply distinct edges of this
kind, by the local exclusions. Consequently
\[
  \boxed{\displaystyle\sum_{T\in\mathcal J}M_{n-1,T}\ge2U},
  \qquad \boxed{N_0+N_1\ge4U}.                                 \tag{4}
\]
This strengthens the earlier \(2N_0+N_1\ge4U\).

The first row of (4) has coefficient \(+1\) on each corresponding
edge column and \(-2\) on the chamber unit. The second has
coefficient \(+1\) on the listed vertex columns and \(-4\) on that
unit. The [face marginal equations](compact_angular_links.py) identify
each of the vertex columns with the ordinary measurement used in the
[enclosing-ball rows](compact_angular_contact_balance.py), namely
\[
   \mathtt{copies}_{c,T}-\mathtt{energy}_{c,T}
              -\sum_V\mathtt{charge}_{c,V,T}.
\]
Here \(c=1\) or \(2\) is forced. Every coefficient in this change of
variables is integral. The edge identity also follows from the
rank-\((n-1)\) incidence count, since deleting one wall at each
vertex counts every edge twice.

## Other small collections

There are at least two edges retaining \(A_1+T\), where
\(T\in\mathcal K=\{B_7,D_7\}\) in nine dimensions and
\(\mathcal K=\{D_8\}\) in ten. At an irreducible endpoint use
direction \(2\), at a \(B\) or \(D\) with a singleton use direction
\(1\), and at \(E_8+A_1\) delete the tip of its arm of length two
to leave \(D_7+A_1\). The two selected edges are distinct as before.
Equivalently \(\sum_{T\in\mathcal K}M_{n-1,T}\ge2U\). This also
follows by counting the same choices once at each of the vertices
in \(N_0+N_1\), since each edge receives at most two choices.

In dimension ten the indicated two-faces and three-faces at the
chosen diameter endpoints retain \(D_8\) and \(D_7\), respectively.
They are distinct at each dimension because neither contains the
other diameter endpoint. This gives
\[
                    M_{8,D_8}\ge2U,\qquad M_{7,D_7}\ge2U .
\]

In dimension nine take \(r=7,6\) for the two cases. At endpoints
of type \(B\) and \(D\), with or without a singleton, the above
choices retain \(B_r,D_r\). At an \(E_8+A_1\) endpoint one can
retain \(D_r\) by releasing the singleton and shortening the arms
of lengths two and four of \(E_8\) to lengths one and \(r-3\).
If at most one endpoint is exceptional, the two chosen faces are
distinct by the exclusion at the other endpoint. If both are
exceptional there is at least one such \(D_r\) face. In addition
choose at each endpoint the face retaining \(D_{r-1}+A_1\), keeping
the singleton and shortening the long arm one step further. These
last two faces are distinct by (1). Thus
\[
             M_{r,B_r}+M_{r,D_r}+\tfrac12 M_{r,D_{r-1}}
                         \ge2U\qquad(r=7,6).
\]
Rank forces \(D_{r-1}\) to have a singleton partner. The counts
are taken before averaging or imposing the common LP normalization.
