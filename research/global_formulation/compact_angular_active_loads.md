# Active ridges and the cost of a missing assignment

Work on the same compact Coxeter chamber as the
[joint face model](compact_angular_small_facets.md#joint-lift-and-rows)
in dimensions nine and ten, with dimension eight for control.
Use the same incenter, angles, label bins and walk weights. Keep
all parent rows and the 26 free feature prices. The
[additional measurements](compact_angular_active_loads.py)
make no assumption that a nine-dimensional chamber is impossible.
They use the vertex bounds from the
[small-facet argument](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions)
and the [nine-chamber count](compact_angular_min_vertices.md#the-whole-nine-chamber).
Independent review and separation remain open.

Use \(S_r,M_{r,T},P_{r,T,U}\) for the [ordinary counts](compact_angular_links.md)
of faces, component occurrences and ordered distinct occurrences at
codimension \(r\). Ordinary counts include \(\delta=-z^2\), and
all measurements have the common normalization of the angular LP,
suppressed below. Put \(a=n-1,\ d=n-2\).

## Assigning edges to facets

The [active graph](compact_angular_sections8.md#a-graph-on-the-facets)
has the chamber facets as nodes. Two are adjacent if their ridge has
label three or five and its pair of normals belongs to a connected
spherical triple of original walls. Count an edge only once even if
there are many such triples. The index \(m\) below means exactly
three or five. In particular an isolated dihedral of label at least
six is never used as a five.

Root each tree component at a facet minimizing
\(h_i=(-z\cdot n_i)^2\) there, with \(n_i\) the unit outward
normal. Direct each other node to its parent. In a component with a
cycle choose one simple cycle, orient it cyclically, and direct
every remaining node to a neighbor one step closer to the cycle.
There is now one assigned edge per nonroot node, and no edge is
used twice. Ties may be broken in any fixed order throughout the lift.

Let \(t\) count tree components, \(e_m\) active edges and \(a_m\)
assigned edges by label. Then
\[
  S_1=t+a_3+a_5,\qquad 0\le a_m\le e_m .
\]
Each missing assignment thus gives a whole compact Coxeter chamber
of dimension \(a\) by [tree development](compact_angular_sections8.md#why-the-gluing-stays-convex-and-injective).
Its minimum number of vertices \(v_a\) is 32, 41, 130 in ambient
dimensions eight, nine, ten respectively. The minimum facet count
\(b_a\) is 10, 11, 14. For the boundary panels and nonright ridges
retain the [two original counts](compact_angular_sections8.md#ordinary-rows-from-the-active-graph)
before eliminating \(t,e=e_3+e_5\). These give
\(2S_2\ge2e+b_a t\) and \(R\ge at\), with \(R\) as there.

## Which vertices can occur on an active ridge?

Write \(D_3=A_2,\ D_5=I_5,\ N_m=M_{2,D_m}\) and \(i_m=N_m-e_m\).
Among the sides of a ridge, call a side attached if its third
normal makes a connected triple with the pair. Write \(O_m\)
for the number of perpendicular sides and \(T_m\) for the
attached sides, counted over all ridges of label \(m\). Thus
\[
 O_m=P_{3,A_1,D_m},\qquad
 T_3=2M_{3,A_3}+M_{3,B_3}+M_{3,H_3},\qquad T_5=M_{3,H_3}.
\]
In particular \(T_m\ge e_m\). A ridge without attachments is a
compact Coxeter chamber. Its incident side normals are unchanged
on projection off the retaining pair. When \(n=10\), let \(\ell_m\)
count [marks](compact_angular_disjoint_child.md#the-eight-face)
on these retaining pairs. A mark has eleven sides, 41 vertices
and no attachments, hence \(\ell_m\le i_m\) and
\(\ell_3+\ell_5\le L_{10}\), the total number of marks.
Set \(\ell_m=0\) in the other dimensions.

At a vertex of a ridge of label \(m\), its retaining pair either
forms a component \(D_m\) or lies in a component of rank at least
three. Let \(x_m\) count the former incidences **on active ridges**.
For the latter define two sums over single components of rank at
least three at vertices. For each bond \(ij\) of label \(m\) in
the component count one in \(J_m\) and
\(\deg i+\deg j-2\) in \(K_m\). Multiply by \(M_{n,T}\) and
sum over component types \(T\). All these bonds are active, and
the second count is exactly the number of attached sides through the
vertex on this ridge, since the spherical diagram is a forest.
Thus \(J_m+x_m\) counts all vertex incidences on active ridges,
\(M_{n,D_m}-x_m\) those on inactive ridges. No isolated dihedral
occurrence has been counted as a connected triple.

Use the following minima on each active ridge. The entries in
each column are the number of sides \(s_m\), vertices \(v_m\)
and vertices on an attached side \(u_m\), respectively.

| Ambient dimension | Label three | Label five |
|---|---|---|
| 8 | \(8,15,10\) | \(9,20,10\) |
| 9 | \(10,32,15\) | \(10,32,20\) |
| 10 | \(12,64,32\) | \(12,64,32\) |

Here are the reasons for the entries.

* A five- or six-face is never a simplex. The minimum of 10
  vertices in dimension five follows from \(g_1\ge1\).
  A six-face with eight sides is a product of simplices of
  dimensions four and two or three and three, hence has at least
  15 vertices. With more sides use \(g_1\ge2\) and the
  [face-vector count](compact_angular_sections8.md#vertex-lower-bounds-in-dimensions-six-through-eight).
  A Coxeter six-chamber needs nine sides and 20 vertices.
* Every seven-face with nine sides is a product
  \(\Delta^4\times\Delta^3\). Its retaining set has an
  [isolated member](compact_angular_product_counts.md#products-are-pairwise-disjoint).
  Thus neither a bonded pair in dimension nine nor a connected
  triple in dimension ten can retain such a product. These
  seven-faces have at least ten sides and 32 vertices. Every
  unmarked eight-face has at least twelve sides and 64 vertices
  by the [small-facet bounds](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions).
* A ridge of label five is Coxeter. Any attached side coming
  from \(B_3\) or \(H_3\) is itself Coxeter by
  [descent inside the heavy pair](compact_angular_sections8.md#a-second-descent-inside-every-heavy-section).
  This applies to either odd bond in such a triple, since the
  triple cuts out the same face. For label five also use the
  lower bounds \(o=7,9,11\) on perpendicular sides in dimensions
  eight, nine and ten from that proof.

For unmarked inactive ridges the corresponding minima on sides
and vertices are \((b,v)=(9,20),(10,32),(12,64)\) in increasing
ambient dimension. We obtain
\[
\begin{aligned}
 O_m+T_m&\ge s_m e_m+b i_m-\ell_m,&
 O_5&\ge o e_5+b i_5-\ell_5,\\
 M_{n,D_m}-x_m&\ge v i_m-23\ell_m,&
 J_m+x_m&\ge v_m e_m,\\
 J_m&\ge u_m e_m,&
 K_m&\ge u_5 T_m-\mathbf1_{m=3}\,2(u_5-u_3)M_{3,A_3}.
\end{aligned}
\]
The last row counts all attached sides. For \(J_m\) choose just
one such side per active ridge to avoid repetitions. At most
\(2M_{3,A_3}\) choices for label three can use an \(A_3\), giving
also \(J_3\ge u_5 e_3-2(u_5-u_3)M_{3,A_3}\).

The [vertex charge](compact_angular_sections8.md#a-vertex-count-for-the-same-trees)
for a rank-two component was two. If its bond is active elsewhere,
its two tiles glue here and the two copies cannot survive as a
vertex. Indeed the two directions in the rank-two tangent factor
are perpendicular to the common seam inside their respective
tiles. In the development they give opposite rays through this
point. Outside tree components no copy is needed. This proves
\[
           \sum_T c_T M_{n,T}\ \ge\ v_a t+2x_3+2x_5.
\]

### Which eight-faces need the smaller bound?

In dimension ten an eight-face with at least thirteen sides and
no product has [at least 72 vertices](compact_angular_min_vertices.md#an-eight-face-without-product-facets).
Off the marks, the exceptional faces with an odd retaining pair
number at most
\[
 B=(g_0)_{8,4}-A_{10,4}+P_{10}-2L_{10}.
\]
The first difference counts twelve-sided faces with no product by
the [parent indicator](compact_angular_min_vertices.md#linear-comparisons).
In the second, \(P_{10}\) counts seven-dimensional products.
Each has three retaining walls, one of which is isolated. At most
one pair among them has any bond. It follows that each product can
be used by at most one eight-parent on a bonded pair. A product
in a mark has its [distinguished eight-parent](compact_angular_product_counts.md#the-extra-vertex-and-the-marks)
equal to that mark, and its other two retaining pairs both use the
isolated node. Thus no product of a mark is available to an unmarked
parent on a bonded pair. This proves the stated upper bound, even if
some parents contain several products.

With sums over \(m=3,5\), it follows that
\[
\begin{aligned}
 \sum_m(J_m+x_m)&\ge72e-8B,\\
 \sum_m(J_m+M_{n,D_m})&\ge72\sum_m N_m-31\sum_m\ell_m-8B .
\end{aligned}
\]
Here and throughout, references to odd pairs in these counts
mean only the two labels used in the active graph.

## The same assignments with wall heights

Take the one [incenter](compact_inradius_moments.md#using-one-centre-in-the-moment-system)
of the joint lift, so \(f_i=-z\cdot n_i>0\), \(h_i=f_i^2\),
\(\rho=1/232\) and \(h_i\ge\rho\delta\). Write \(r,p_3,p_5\)
for the sums of \(h_i\) on roots and on the source walls of the two
kinds of assigned edges. These sum to \(W_1\), where \(W_k\)
denotes the total [walk weight](compact_angular_walks.md) on
codimension \(k\). Let \(W_{k,j}\) denote that same sum multiplied
on each face by its number of \(j\)-faces. Use the nonnegative
differences \(r'=r-\rho t,\ p'_m=p_m-\rho a_m\).

Each developed facet contains at least one unglued panel of a
tile, and different facets use distinct panels. At an assigned
edge the source tile has one panel reserved for the edge.
Charging each tile by \(h_i-\rho\delta\), and using minimality of
the root height on its tree, gives
\[
 W_{1,d}-2\rho S_2\ge b_a r'+p'_3+p'_5 .
\]
At a chamber vertex reserve the source copy of each assigned edge
whose two ends are incident there. Within a tree, the induced
components of incident tiles are forests. Each has at least one
unreserved copy since the number of its edges is less than the
number of its nodes. All tiles in that component represent one
point. Thus every developed vertex can still use a distinct
unreserved copy of at least the root weight. This gives
\[
 W_{1,0}-n\rho S_n\ge v_a r'+v_3p'_3+v_5p'_5 .
\]
There is a second comparison using the original \(h_i\). In each
vertex component \(T\) of rank at least three, cut its label-four
bonds. All remaining bonds are active at this vertex. Each resulting
piece \(C\) permits at most one developed vertex, paid for by the
average of \(h_i\) over the piece. On \(A_j,\ j\ge3\), no vertex
survives by [tangent development](compact_angular_sections8.md#a-vertex-count-for-the-same-trees).
Hence \(W_{1,0}\ge v_a r+\sum_{p,T,i}\lambda_{T,i}h_i\).
Here \(\lambda=1\) on these \(A_j\), \(1-1/|C|\) on other pieces
of rank-at-least-three components, and zero on smaller components.
These diagonal wall moments are already measured at vertices.

### Pair and triple walk weights

For a pair with cosine \(c\), its weight is
\[
    w_{ij}=\frac{c^2(h_i+h_j)+2cf_i f_j}{1-c^2}.
\]
The contribution obtained by replacing all products by
\(\rho\delta\) is \(2c\rho\delta/(1-c)\). Use lower coefficients
\(2,24/5,67/8,12,12\) for labels \(3,4,5,I_6,I_\infty\) by
substituting the least cosine of each range. On labels at least six
both bins use 12 so this is valid for every split of their weight.
Let \(B_{2,j}\) be the sum of those coefficients over pairs in
the ordinary incidences with \(j\)-faces. It is computed by counting
bonds in each retaining component at rank \(n-j\). For \(j=d\)
this counts each pair once. The additional term on a chosen
source \(i\) is at least \((h_i-\rho\delta)/3\) at label three
and \(15(h_i-\rho\delta)/8\) at label five. No pair is chosen
twice. Consequently
\[
 W_{2,j}-\rho B_{2,j}
  \ \ge\ \tfrac13 b_{3,j}p'_3+\tfrac{15}{8} b_{5,j}p'_5,
 \qquad (b_{m,d},b_{m,d-1},b_{m,0})=(1,s_m,v_m).
\]
For \(n=10\) also use this inequality with \(p_m\) in place of
\(p'_m\) and with the subtraction on the left replaced by
\(1,11,41\) times the weighted mark count \(L_8\) respectively.
Indeed no assigned edge is a mark. These two subtractions are
made in separate rows.

Each assigned edge has a witnessing triple. In the matrix of
its walk weight, every entry is nonnegative. It sums walks
visiting all three nodes, so the entries are nondecreasing in
the two bond cosines. For the simple three-node path the diagonal
entries are \(1/6,1/3,1/6\), obtained by subtracting proper
supports from its inverse Gram. The sum of all entries is
\(10-3-2\cdot2=3\). With a five the triple is \(H_3\).
In order \(5,3\), put \(c=\cos(\pi/5)\), \(D=3/4-c^2\).
At the two ends of the five the diagonal entries are
\[
 \frac{3}{4D}-\frac{1}{1-c^2},\qquad
 \frac{1}{D}-\frac{1}{1-c^2}-\frac43+1 .
\]
Both exceed four by \(c^2=(3+\sqrt5)/8\).
Thus each connected triple pays \(3\rho\delta\), with at least
\((h_i-\rho\delta)/6\) extra for a chosen three and
\(4(h_i-\rho\delta)\) extra for a chosen five. Two edges may
choose the same triple, but their source nodes are distinct.
They consume different diagonal entries. The term \(3\rho\delta\)
is counted only once.

Let \(B_{3,j}\) be three times the ordinary number of connected
triple incidences with \(j\)-faces, obtained by summing
\(\binom{\deg i}2\) over the retaining forests and multiplying
by three. For \(j=n-3,0\) use \(b'_{m,j}=1,u_m\) respectively.
The preceding comparison gives
\[
 W_{3,j}-\rho B_{3,j}
       \ge \tfrac16 b'_{3,j}p'_3+4b'_{5,j}p'_5 .
\]
All support and orientation choices refer to the same walls.
No condition setting the tree count to zero has been used.

## Control

The eight-dimensional control reconstructs the active graph and
its [developments](compact_angular_sections8.md#eight-dimensional-control)
from the stored example. It orients the trees at the exact incenter,
recovers walk weights through rank three by subtracting all smaller
supports, and checks the rows in the quadratic field. Its graph
is a forest. The cycle assignment and the mark corrections in
dimension ten require the general proof above.
