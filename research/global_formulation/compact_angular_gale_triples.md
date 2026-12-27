# Three entering groups and the opposite corners of squares

**Untested proposal, pending independent review.** This is an incidence
argument for every \(d\)-face \(X\), \(d\ge3\), of a compact hyperbolic
Coxeter chamber. The final inequalities use the existing partition,
quadrilateral and face counts. No numerical check or improvement to a
dimension bound is claimed.

## Three omitted labels

Write \(R\) for the original walls retaining \(X\). Label each facet
of \(X\) by its one additional original wall. At a vertex choose
three directions releasing \(i,j,k\) and acquiring **distinct**
facets \(x,y,z\), respectively. Let \(J\) be the \(d\) old labels
together with \(x,y,z\). Call a triple \(abc\) represented if
\(R\cup(J-\{a,b,c\})\) is the wall set at a vertex. Put
\[
             N(ab)=\{u\in J:abu\text{ is represented}\}.
\]
For each fixed \(a\), the graph with edges \(bc\) for represented
\(abc\) is bipartite by the
[two-omission argument](compact_angular_gale_stars.md#the-graph-in-a-face)
on \(J-\{a\}\), or is empty.

The selected normals have two independent relations since a vertex
and any one omitted wall already give a basis of the ambient Lorentz
space. This permits a planar Gale diagram. Deleting \(a\) to obtain
the bipartite graph uses only one relation. We never assume that a
positive relation on three Gale rows suffices for an actual vertex
when other facets are omitted from the calculation.

For any unrepresented \(ijk\), choose a minimal empty subset \(K\)
of \(R\cup(J-\{i,j,k\})\). Such a subset exists by simplicity. Every
represented triple meets \(K\), so
\[
       N(ij)\cup N(ik)\cup N(jk)\ \subseteq K,\qquad |K|\le5.       \tag{1}
\]
The size bound is the [original-wall bound](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).

The four vertices initially known omit \(xyz,iyz,xjz,xyk\).
The polygon in directions \(i,j\) is a quadrilateral exactly when
\(ijz\) is represented, by the
[square test](compact_angular_gale_stars.md#one-path-per-corner).
At this opposite corner there are \(|N(ij)|-1\) directions in
**all of \(X\)** acquiring \(z\). Indeed every other member of
\(N(ij)\) gives a vertex exchanging one label for \(z\), and every
such exchange arises this way. Count zero when there is no such
direction.

Suppose the polygons on \(i,j\) and \(i,k\) are both squares.
The graph at fixed \(i\) contains the path \(j,z,y,k\). Hence
\(j,k\) have opposite colors, so \(N(ij),N(ik)\) are disjoint.
If \(ijk\) is unrepresented, (1) bounds the two opposite group
sizes in sum by **three**. If all three polygons are squares,
the same argument gives pairwise disjointness of the three sets.
Thus the three opposite group sizes sum to **at most two** unless
\(ijk\) is represented. In that exception all eight combinations
of exchanges occur. Each vertex already has its three edges in the
three-face spanned by the selected directions. By connectedness that
face is a combinatorial cube.

## Counting quadrilaterals within three-faces

An unordered triple of directions from distinct groups at a vertex
of \(X\) is a corner of a three-face with no incident triangle.
The equivalence follows from the
[entering-wall criterion](compact_angular_groups.md#partition-the-directions).
At such a corner write \(q\) for its number of incident squares.
For each such square look at the wall acquired by the third direction
and count its group size in \(X\) at the opposite square corner.
Let \(s\) be the number of these \(q\) tests giving size at least
two. Let \(T\) count all the triples, \(D=\sum q,\ S=\sum s\),
and \(C\) count the cubical three-faces of \(X\). Then
\[
           D\le 2T+8C,\qquad 3D+2S\le8T+56C.                     \tag{2}
\]

To see this, consider a noncubical three-face \(F\) and a vertex
\(p\) with \(q=3\). Name the vertices by binary strings indicating
which exchanges have occurred, so \(p=000\). We know the vertices
of weights zero, one and two, and \(111\) is absent. In the
following table all seven vertices count towards \(T\).

| Weight | Number | \(q\) | Upper bound for \(s\) |
|---|---:|---:|---:|
| 0 | 1 | 3 | 1 |
| 1 | 3 | 2 | 2 |
| 2 | 3 | 1 | 1 |

Indeed the facet of \(F\) through \(100,110,101\) cannot be a
triangle. The last two vertices share only one side label of \(F\)
and cannot be adjacent. Nor can it be a square, since the square
test at \(100\) would give \(111\). The other two facets opposite
the original three are long for the same reason. This proves the
claims on \(q\) and excludes triangles at all seven vertices.
The bound on \(s\) at \(p\) follows from (1).

The sets of seven vertices arising this way in a fixed \(F\) are
disjoint. A weight-one vertex recovers \(p\) across the edge common
to its two squares. A weight-two vertex recovers \(p\) opposite in
its unique square. The seven vertices have total \(q=12\) and
total \(3q+2s\le56\).

Any remaining corner counted by \(T\) has \(q\le2\). When \(q=2\),
choose \(i\) along the common edge of the two squares. If \(ijk\)
were represented, \(100\) would have a third square through
\(110,101,111\). The original corner would already be a weight-one
vertex in its set of seven. Hence \(ijk\) is absent. The two-group
bound from (1) gives \(s\le1\). Thus each remaining corner has
\(3q+2s\le8\). In a cube every corner has \(q=3,\ s\le3\), so
the excesses above two and eight respectively are at most one
and seven per corner. This proves (2), including the factors of
eight. Three-faces with no qualifying corner contribute zero.

## Projecting to the existing counts

Write \(d+b\) for the number of facets of \(X\), \(Y_A\) for its
number of vertices with partition \(A\), and \(Q\) for its number
of quadrilaterals. Treat equal parts as distinct occurrences. Then
\[
       T=\sum_A Y_A\sum_{\{a,c,e\}\subset A} ace .
\]
Choose one of the two rows of (2), so \((u,v)=(1,0)\) or \((3,2)\)
for the expression \(uD+vS\). Let \(0\le h\le4\) and define
\[
  \psi_h(0)=-h,\quad \psi_h(1)=\min(0,1-h),\quad
  \psi_h(t)=\min(t,h)\quad(2\le t\le4).
\]
For integer sizes \(x,y\in[0,4]\),
\[
 x\mathbf1_{y\ge2}+y\mathbf1_{x\ge2}
            \ \ge\ \psi_h(x)+\psi_h(y).                         \tag{3}
\]
For two large groups this follows by truncation. For two small
ones the right side is nonpositive. With just one large group
the other size is zero or one and its negative allowance gives
the bound. More generally one can use any five rational prices
satisfying these fifteen unordered comparisons.

At a square corner let \(a,c\) be the two groups along the square.
There are \(d-a-c\) choices of third direction from a different
group. At the opposite corner the same \(b-2\) labels outside the
retainers and the four sides of the square are omitted. For each
such label, let \(x,y\) be its group sizes at these two corners.
Its two contributions to \(S\) total the left side of (3).
Apply (3) to both opposite pairs of each square. A lower charge for
\(uD+vS\), after summing, is therefore the sum over square corners of
\[
  w_A(a,c)=u(d-a-c)+v\left((b-|A|)\psi_h(0)
                 +\sum_{t\in A-\{a,c\}}\psi_h(t)\right).
\]
Here the two selected parts are deleted once each. In particular
the negative allowance applies even to an omitted label reached
by no direction at one of the two corners.

There are \(4Q\) square corners. At partition \(A\), each pair of
parts gives \(ac\) corners of nontriangular polygons. Paying a
constant \(\theta\) on the squares, then charging possible losses
on all these polygon corners, gives the lower bound
\[
 B=4\theta Q-
   \sum_A Y_A\sum_{\{a,c\}\subset A}ac\,(\theta-w_A(a,c))_+
           \ \le\ uD+vS.                                       \tag{4}
\]
The distinct \(w_A(a,c)\) suffice as breakpoints for \(\theta\).

### A linear upper bound for the number of cubes

Let \(F_3=f_3(X)\), including \(X\) itself if \(d=3\). Let \(N\)
count its tetrahedral three-faces and \(H\) count triangle incidences
in its three-faces. Then
\[
 N=\frac14\sum_A Y_A\sum_{a\in A}\binom a3,\qquad
 H=\frac{d-2}{3}\sum_A Y_A\sum_{a\in A}\binom a2 .
\]
Indeed three directions from a single group span a tetrahedron,
and each triangle is in \(d-2\) three-faces. In a nontetrahedral
simple three-polytope two triangles cannot share a vertex. They
would share an edge, forcing all three directions there into one
group. Each three-face has at most \(b+3\) facets, since it retains
\(d-3\) walls of \(X\), and hence at most \(2b+2\) vertices by
Euler's formula. We may therefore use either of
\[
        C\le U=F_3-N,\qquad
        C\le U=F_3-N-\frac{H-4N}{\lfloor(2b+2)/3\rfloor}.
\]
For \(b>3\) another choice follows by counting vertices in the
three-faces. The cubes each have eight, and the tetrahedra four,
so
\[
   C\le U=\frac{(2b+2)(F_3-N)-\binom d3\sum_A Y_A+4N}{2b-6}.
\]

### Rows and scope

With any applicable upper bound \(U\), impose
\[
 \boxed{\quad B\le 2T+8U\quad\text{for }(u,v)=(1,0),\qquad
        B\le8T+56U\quad\text{for }(u,v)=(3,2).\quad}
\]
The second row has a refinement. In a cube the sum of opposite
tests \(s\) is the sum over its corners of the numbers of large
groups among the three selected groups at those corners. Indeed
passing to the opposite corner in the chosen square preserves
the third entering label of a cube and permutes the flags. Thus
the excess \(56U\) can be replaced, for \(r\in\{1,3,5,7\}\), by
\[
   8rU+\sum_A Y_A\sum_{\{a,c,e\}\subset A}
       ace\,\left(1+2(\mathbf1_{a\ge2}+\mathbf1_{c\ge2}
                                +\mathbf1_{e\ge2})-r\right)_+ .
\]
Only cubical corners need this excess, so including every triple
can only increase the allowance.

Use the [existing coordinates](compact_angular_links.md#corners-and-groups)
\(\texttt{face_groups}\) and \(\texttt{link_quads}\), and recover
\(F_3=\sum_j\binom j3 h_j\) from \(\texttt{link_g}\) by
\(h_j=\sum_{i=0}^{\min(j,d-j)}g_i\). Work first in each exact
surplus class \(3\le b<d\). Fewer than three omitted walls give
no triple of distinct entering groups and no cube. In the pooled
class \(b\ge d\) use \(U=F_3-N\) and the first row, which does
not involve \(b\) in its charges. For the second row in that
class take only prices with \(\psi(0)=0\), such as \(h=0\).
Do not replace the number of omitted walls by the pooling cutoff.

All inequalities hold for each individual face before summing.
Use the same common nonnegative multiplier on the subfaces of each
support in a [walk slice](compact_angular_weighted.md), as in the
[two-group rows](compact_angular_gale_stars.md#lp-row). No Coxeter
assumption is made on the selected face. There is no bound on the
number of original walls, the meeting labels or the distances, and
no restriction on the 26 feature prices. The incidence projection
discards which corners share a square or a cube. Its numerical
strength beyond the existing rows has not been tested.
