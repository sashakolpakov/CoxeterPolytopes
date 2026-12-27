# A four-bond needs two other vertex types

**Proposed local obstruction in dimension nine, pending independent
review.** Let \(P\) be a compact hyperbolic Coxeter nine-chamber.
For each meeting pair \(J\) of label four, at least two vertices
of its ridge have ambient diagram outside
\[
                         B_9,\qquad B_8+A_1 .
\]
These are the only [marked types](compact_angular_short_corners.md#pick-a-set-of-edge-types)
in dimension nine containing a four-bond. Thus if every vertex is
marked, all meeting labels are two or three. No restrictions on
other labels or on the number of facets enter the local statement.

## Even polygons away from one vertex

Suppose a particular \(J\) has at most one exceptional vertex.
Write \(Q=P_J\) for its seven-dimensional ridge and choose \(o\)
to be the exception if present, or any vertex of \(Q\) otherwise.
At every other vertex, number the ambient \(B\)-path from the
light tip, with the double bond last. It contains \(J\) as its
last two nodes.

Take a physical suffix \(R\) of type \(B_r\) ending in \(J\),
with \(2\le r\le7\), starting with \(R=J\). Inside the face \(P_R\)
select those facets whose additional wall extends \(R\) to a
suffix \(B_{r+1}\). At every vertex of this face other than \(o\)
there is exactly one selected facet through the vertex. Indeed
in the ambient path there is a unique next node. This also holds
at \(r=2\), when the two ends of the double bond have not been
distinguished in advance.

Let \(Y\) be a polygon in \(P_R\) avoiding \(o\). Unless it lies
in a selected facet, the selected facets meet it in edges covering
its vertices exactly once. This uses simplicity, since at a vertex
a facet either contains the polygon or cuts out one of its two
incident edges. So \(Y\) is even. If \(Y\) lies in a selected
facet, extend \(R\) and repeat. Rank eight retains only an edge.
Consequently every polygon of \(Q\) avoiding \(o\) is even.

## Why the exchanged facets are disjoint

In the Klein model consider the complex of all faces of \(Q\)
that avoid \(o\). It is the union of the facets missing \(o\),
since each face is the intersection of its containing facets.
It is a closed ball of dimension six. Indeed radial projection
from \(o\) identifies it with a transverse section of the tangent
cone there. On each ray in the cone the last point in \(Q\) lies
on some facet missing \(o\), by compactness. The inequality
of that facet was strict at \(o\), so only this last point can
belong to the complex. Projection to the transverse section
is thus a continuous bijection from a compact set. The section
is a simplex by simplicity.

Give the seven incident facets at a first vertex in this complex
different colors. Transport the colors along its edges, keeping
the six common facets fixed and giving the new facet the color
of the dropped one. Around a polygon the five common colors
stay fixed and the two remaining colors alternate. Evenness
returns all colors unchanged. The complex is simply connected,
so the result is independent of path. Indeed attaching cells
of dimension at least three does not affect the fundamental
group, and the polygon boundaries give its relations on the
graph.

Each physical facet of \(Q\) receives a single color at all its
vertices other than \(o\). Within that facet the graph remains
connected on deleting \(o\), for example by following a generic
linear functional with maximum at \(o\) down to its unique minimum
if the facet contains \(o\). If two facets meet, their common
five-face has a vertex different from \(o\), so they have
different colors. Thus **on every edge avoiding \(o\), the two
exchanged facets are disjoint in \(Q\)**. This argument allows
the corresponding original walls to meet outside \(Q\).

## The projected paths

Use unit outward normals in \(Q\). The [two-wall projection](compact_angular_descent.md#passing-to-the-marked-faces)
gives a compact Coxeter chamber. At a vertex other than \(o\),
the wall attached to \(J\) has projected length \(1/\sqrt2\)
before normalization. In fact its only contact with \(J\) is
\(1/2\) at a node of inverse diagonal two. The remaining
incident walls are perpendicular to \(J\), so the next simple
bond becomes a four. Therefore the two possible diagrams in
\(Q\) are \(B_7\) and \(B_6+A_1\). In either diagram the last
node of the path is the **unique wall attached to \(J\)**.
This role belongs to the physical wall and persists wherever it
is retained at a vertex different from \(o\).

For the two ends of an edge avoiding \(o\), let \(G\) be the
unit Gram of the common walls in \(Q\), and let \(u,v\) be
the nonnegative contacts of the exchanged walls with them.
Write \(a,b\) for the inverse diagonals at the two exchanged
nodes in their respective full vertex diagrams in \(Q\).
The [projection formula](compact_angular_connected.md#three-lengths-at-a-time)
gives the length \(L\) by
\[
             \cosh L=\sqrt{ab}\,(\mu+u^\top G^{-1}v),
\]
where \(\mu\) is the negative product of the two exchanged
normals. Here \(\mu>1\). Otherwise a positive definite pair
would meet by projection of an interior point, or a singular
pair would give a feasible null vector by adding its normals.
Both tests use nonpositive off-diagonal products in \(Q\).

For \(B_s\), number from the light tip as before. The roots
\((e_i-e_{i+1})/\sqrt2\) for \(i<s\), then \(e_s\), realize
the Gram in an orthonormal basis. The inverse diagonal is
\(2i\) at \(i<s\), and \(s\) at the last node. For the outward
unit duals \(U_i\), the scaled vectors \(\sqrt i\,U_i\) are
the prefix sums \(e_1+\cdots+e_i\). In particular this gives
Gram entries \(\min(i,j)\).

The following lower bounds are used on edges avoiding \(o\).
Each terminating decimal denotes a rational number. The last
column is a lower bound for \(\sqrt i\,\tanh(L/2)\), obtained
by squaring and using \(\tanh^2(L/2)=(\cosh L-1)/(\cosh L+1)\).

| Diagram in \(Q\) | Release \(i\) | Lower bound for \(\cosh L\) | Threshold |
|---|---:|---:|---:|
| \(B_6+A_1\) | 1 | 3 | 0.707 |
| | 2 | 6 | 1.195 |
| | 5 | 16 | 2.100 |
| \(B_7\) | 2 | \(3\sqrt2\) | 1.110 |
| | 3 | 10 | 1.560 |
| | 5 | 16 | 2.100 |
| | 6 | 19 | 2.320 |

Here are all possibilities used in the table. The attached
wall remains at both ends in every row. In the following
deletions a path of length one in nodes is a singleton.

* From \(B_6+A_1\), deleting 1 leaves \(B_5+A_1\), so the
  reverse releases 1 in the same type or 2 in \(B_7\).
  These are also the two possibilities starting with the
  deletion of 2 in \(B_7\). Both new and old walls meet the
  same light tip of \(B_5\) by a simple bond, contributing
  \(2/4=1/2\) to the common product. Use \(a,b\ge2\)
  in the first row, and \(a=4,b\ge2\) in the fourth.
* From \(B_6+A_1\), deleting 2 leaves \(B_4+2A_1\).
  Only the same deletion is possible in reverse. The \(B_4\)
  contributes \(1/2\), even if the singleton used changes.
  Deleting 5 leaves \(A_4+2A_1\), again forcing the same
  deletion. The two double bonds use the same singleton,
  since one of these walls is the retained attachment. This
  contributes \(1/2\).
* From \(B_7\), deleting 3 or 5 leaves \(A_2+B_4\) or
  \(A_4+B_2\). Neither can arise from \(B_6+A_1\), since
  deleting its singleton would leave a connected path and
  any other deletion would retain a singleton. The reversal
  again uses the same position. Even on \(B_2\) the retained
  attachment fixes the orientation, giving the same \(1/2\)
  contribution. Deleting 6 leaves \(A_5+A_1\), with the
  singleton attached to \(J\). The only competing deletion
  in \(B_6+A_1\) would remove its attached wall, impossible.
  Hence the same double bond contribution \(1/2\) applies.

In all the cases with a path \(A_{i-1}\) and the same deletion
on both sides, both walls attach simply to an end of this
path. The inverse entry between opposite ends is \(2/i\),
by the simple path determinant or the sum-zero root model.
The same-end entry is at least as large. Thus for \(i\ge3\)
in the table there is a further contribution \(1/(2i)\),
giving \(\cosh L>3i+1\).

## The maximum and a single possible exception

Choose a vertex \(p\) of \(Q\) farthest from \(o\) and write
\(H=-o\cdot p\), \(X_i=-o\cdot U_i\). This choice is local to
the proof and does not change any measured height in the LP.
The other endpoint of the tested edge is
\(p\cosh L-U_i\sinh L\), so maximality implies
\[
             \sqrt i\, X_i/H\ge\sqrt i\,\tanh(L/2).
\]
If none of the tested edges goes to \(o\), use all thresholds
in the appropriate table. The tangent projection of \(-o/H\)
has squared norm \(1-H^{-2}<1\). Its prefix sums must be at
least the indicated thresholds.

To see the contradiction, join the successive threshold points
starting from \((0,0)\), and take the vector \(w\) of their slopes
on the successive unit intervals, zero after the last point.
The slopes are positive and decreasing before the final zero.
Summation by parts, weighting each prefix sum by the drop in
slope there, gives inner product with \(w\) at least
\(\|w\|^2\). But the two squared norms of \(w\) are respectively
\[
 \begin{aligned}
 &0.707^2+0.488^2+0.905^2/3>1,\\
 &1.110^2/2+0.450^2+0.540^2/2+0.220^2>1 .
 \end{aligned}
\]
This contradicts Cauchy.

If the tested edge at \(j\) goes to \(o\), the other tested
edges still avoid it, and
\[
               \sqrt i\, X_i/H
                 =\min(i,j)\tanh L_j/\sqrt j.
\]
In \(B_6+A_1\), \(j=1,2\) misses the threshold at 5 and
\(j=5\) misses it at 1. In \(B_7\), \(j=2,3\) misses the
threshold at 5 and \(j=5,6\) misses it at 2. This also
contradicts maximality and proves the assertion.

## Summing over physical bonds

In the [ordinary incidence notation](compact_angular_links.md#counts-after-deleting-walls)
the resulting row is
\[
       \boxed{\displaystyle
          \sum_{r=2}^7 M_{9,B_r}+M_{9,F_4}\ \ge\ 2M_{2,B_2}.}
\]
Each component on the left contains exactly one four-bond.
The full spherical list has no other components with a four
except \(B_8,B_9\), and those two necessarily give the
nonexceptional types in dimension nine. At a vertex with
several four-bonds each is paid once, exactly as in the sum
over the actual ridges. The common ordinary scale preserves
the inequality. This is a count on a whole nine-chamber.

## A continuation in dimensions nine and ten

Take the [marked vertices](compact_angular_paired_balance.md) given
by the following table, with all other vertices unmarked.

| Dimension | Marked diagrams |
|---:|---|
| 9 | \(B_9,\ B_8+A_1,\ D_9,\ D_8+A_1,\ E_8+A_1\) |
| 10 | \(D_{10},\ D_9+A_1\) |

We claim there are **at least two unmarked vertices** in a whole
compact Coxeter chamber in each dimension. Assume otherwise and
choose \(o\) to be the one unmarked vertex if it exists, any
vertex otherwise. In dimension nine the preceding result rules
out every four-bond. Every remaining label above three in either
dimension would have an entire ridge of unmarked vertices. Thus
all meeting labels are two or three. In this case the chamber
is [flag](README.md#why-the-remaining-chamber-is-flag).
Indeed a pairwise meeting set with empty intersection would
contain a simply laced Lannér diagram. A cycle would contain
a chordless affine cycle, and a tree on at most five nodes
is spherical or contains the affine four-arm star. Thus the
two exchanged walls on each edge are disjoint. Otherwise they
and all retaining walls would form a pairwise meeting set
of \(n+1\) walls. Again \(\mu>1\).

Maximize distance from \(o\) at a vertex \(p\). We give the
thresholds on all the indicated edges avoiding \(o\). Write
\(D=D_n,\ F=D_{n-1}+A_1\), and \(E=E_8+A_1\) in dimension
nine only. Number a \(D_s\) stem from its long tip 1 through
its fork \(s-2\). The roots in the path calculation above
through position \(s-1\) together with
\((e_{s-1}+e_s)/\sqrt2\) realize \(D_s\). Hence the same
prefix sums and diagonals \(2i\) apply through the fork.

| Diagram | Release \(i\) | Lower bound for \(\cosh L\) | Threshold for \(\sqrt i\,X_i/H\) |
|---|---:|---:|---:|
| \(D\) | 2 | \(3\sqrt2\) | 1.110 |
| \(D\) | 3 | 10 | 1.560 |
| \(D_9\) | 7 | 22 | 2.520 |
| \(D_{10}\) | 8 | 25 | 2.710 |
| \(F\) | 1 | 3 | 0.707 |
| \(F\) | 2 | 6 | 1.195 |
| \(D_8+A_1\) | 6 | 16 | 2.300 |
| \(D_9+A_1\) | 7 | \(37/2\) | 2.500 |

### Checking the reversals

For a stem deletion strictly before the fork in \(D_s\) the
residue is \(A_{i-1}+D_{s-i}\), with \(A_0\) empty and
\(D_3=A_3\). A short leaf leaves \(A_{s-1}\), and the fork
leaves \(A_{s-3}+2A_1\). For \(F\) keep the exterior singleton
except when deleting it, which leaves \(D_{n-1}\).

For possible reversals in \(E\), the arms of \(E_8\) have
lengths \(4,2,1\). Removing their tips gives \(E_7,D_7,A_7\)
respectively. The three internal nodes of the long arm in
order from the center leave \(A_4+A_3,\ D_5+A_2,\ E_6+A_1\).
Removing the internal node of the medium arm leaves \(A_6+A_1\).
The center leaves \(A_4+A_2+A_1\). In these cases keep one
further singleton. Removing the exterior singleton leaves \(E_8\).
For use below, the inverse diagonal at the center is
\[
             \left(1-\frac4{10}-\frac26-\frac14\right)^{-1}=60 .
\]
At distance \(j\) along an arm of length \(l\) the inverse diagonal
is \(2j(l+1-j)/(l+1)+60(1-j/(l+1))^2\), and the inverse entry
to the center is \(60(1-j/(l+1))\). These follow by eliminating
the three paths, or directly by the inverse of their path Grams.

* Position 2 of \(D\) and position 1 of \(F\) both leave
  \(D_{n-2}+A_1\). Between them the long tip of the retained
  fork contributes \(1/2\) as before. The additional reversal
  in rank nine at the medium tip of \(E_8\) has diagonal eight.
  The factor \(\sqrt{ab}\) alone there is at least
  \(\sqrt{4\cdot8}\) or \(\sqrt{2\cdot8}\) respectively.
* Position 3 of \(D\) leaves \(A_2+D_{n-3}\), forcing the
  same deletion. The two retained components contribute at
  least \(1/6+1/2\). Position 2 of \(F\) leaves
  \(D_{n-3}+2A_1\), again forcing the same deletion, and
  the common long tip contributes \(1/2\).
* The fork of \(D\), at \(i=n-2\), leaves \(A_{n-3}+2A_1\).
  The same deletion in reverse gives at least \(1/(2i)+1/2\)
  from the path and the two singletons. The cosine exceeds
  \(3i+1\). No deletion in \(F\) gives this residue. Indeed
  a stem deletion leaving just two components inside \(D_{n-1}\)
  with one a singleton must be at position 2, and the other
  component is then \(D_{n-3}\), not a path. In dimension nine
  there is also the reversal in \(E\) at the internal node of
  the medium arm. Its diagonal is 28 and it attaches to one
  of the two singletons, giving
  \(\cosh L>\sqrt{14\cdot28}(1+1/4)>22\).
* The fork of \(F\), at \(i=n-3\), leaves \(A_{n-4}+3A_1\).
  This forces the same deletion, since the center of \(E_8\)
  leaves two nonsingleton paths. The two attachments use
  two singletons each out of three, so at least one is shared.
  The common product is at least \(1/(2i)+1/4\).
  Hence \(\cosh L>5i/2+1\), giving 16 and \(37/2\).

When all tested edges avoid \(o\), the same summation by parts
gives the following squared norms from the thresholds, each
strictly above one and each using decreasing positive slopes.
\[
\begin{array}{c|l}
D_9 &1.110^2/2+0.450^2+0.960^2/4\\
D_{10} &1.110^2/2+0.450^2+1.150^2/5\\
D_8+A_1 &0.707^2+0.488^2+1.105^2/4\\
D_9+A_1 &0.707^2+0.488^2+1.305^2/5
\end{array}
\]
If one of the first two tests leads to \(o\), the prefix sum
at the fork is at most \(\sqrt3\), below its threshold. If the
fork leads to \(o\), the first tested prefix is at most
\(2/\sqrt7\) for \(D\) or \(1/\sqrt6\) for \(F\).
These also fall short.

### The exceptional path lengths

At \(E\) use positions \(0,3,4\) on the long arm of \(E_8\),
starting at the center. They leave \(A_4+A_2+2A_1\),
\(E_6+2A_1\) and \(E_7+A_1\), respectively. The above
deletions show that each forces the same deletion in reverse.

* At the center both ends attach to the two paths and the same
  or different singletons. The two paths alone give \(1/10+1/6\),
  so \(\cosh L>60(1+1/10+1/6)=76\).
* At position 3 each end attaches to a singleton and to the tip
  of one of the two length-two arms of \(E_6\). Allow a switch
  of both choices. The center of \(E_6\) has inverse diagonal
  \(1/(1-2/6-2/6-1/4)=12\), so the entry between the two tips
  is \(12/9=4/3\) and either diagonal is larger. The common
  product is therefore at least \(1/3\), giving
  \(\cosh L>12(1+1/3)=16\).
* At the long tip the extension of \(E_7\) to \(E_8\) is unique,
  since the arms of \(E_7\) have lengths \(3,2,1\). With inverse
  diagonal four the common product is \(1-1/4\), giving
  \(\cosh L>7\).

Use the unnormalized duals, scaling the three unit duals by
\(\sqrt{60},\sqrt{12},2\). Their Gram and the rational lower
thresholds for their inner products with the tangent projection
of \(-o/H\) are
\[
          K=\begin{pmatrix}60&24&12\\24&12&6\\12&6&4\end{pmatrix},
          \qquad b=(7.644,\ 3.253,\ 1.732)^\top .
\]
The entry six is \(2\cdot3/5+60\cdot(2/5)(1/5)\) by the
same path inversion. The squared thresholds are bounded by
\(4500/77,\ 180/17,\ 3\), respectively. Direct multiplication
gives \(K^{-1}b>0\) coordinatewise and
\[
  b^\top K^{-1}b
    =\frac{1.138^2+3.253^2+3\cdot0.211^2}{12}
    =\frac{12.010616}{12}>1 .
\]
Thus taking the linear combination of these duals with coefficients
\(K^{-1}b\) contradicts Cauchy if no tested edge leads to \(o\).
If the center edge leads there, the position 3 value is at most
\(24/\sqrt{60}<3.253\). If either other edge leads there, the
center value is at most \(\max(24/\sqrt{12},12/2)<7.644\).
This finishes the proof in both dimensions.

### Ordinary chamber rows

Use \(S_n\) for the full vertex count and \(S_0\) for the
chamber unit in the same scale. The two further proposed rows are
\[
 \begin{aligned}
 S_9-M_{9,B_9}-M_{9,B_8}-M_{9,D_9}-M_{9,D_8}-M_{9,E_8}
    &\ge 2S_0 &&(n=9),\\
 S_{10}-M_{10,D_{10}}-M_{10,D_9}
    &\ge 2S_0 &&(n=10).
 \end{aligned}
\]
The large components identify disjoint vertex classes since
their complement has rank zero or one. The proof uses a local
maximum only to establish these ordinary counts. It does not
assert that the maximizing vertices of an arbitrary chamber
are unmarked, and it does not exclude either dimension.
