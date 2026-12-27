# Count the incident and arriving sides together

Consider a face \(F\) of dimension \(d\) in a compact hyperbolic
Coxeter chamber. At a vertex \(p\) of \(F\) there are \(d\)
incident sides. Follow each of its edges and record the side
reached at the other end. If several directions reach the same
side they form a group. Count the reached sides **once each**
when forming the Gram matrix. For the height of such a side
there is a different multiplicity, forced by counting the same
group at every one of its vertices.

This [proposed LP extension](compact_angular_arrivals.py) applies
to dimensions nine and ten, with eight for control. All labels
are allowed. Use the same incenter, normalization, support weights
and 26 free feature prices as the parent. All previous observations
are retained. The [radial and endpoint contributions](compact_angular_radial_flux.md),
[short edge comparisons](compact_angular_brief_edges.md) and
[connected vertex tests](compact_angular_connected.md) use
the same exchanges, centre and polygon heights. No construction
assumes that an arbitrary face is Coxeter. The
geometric proof needs independent review.

## The correct multiplicity

Let \(W_F=-z_F^2\), where \(z_F\) is the orthogonal projection
of the common interior vector \(z\) to the Lorentz span of \(F\).
Use \(x=z_F/\sqrt{W_F}\). For a side \(Y\) of \(F\), put
\(a_Y^2=W_Y/W_F-1\), with \(a_Y\ge0\).
The original unit wall normal \(n_Y\) defining \(Y\) satisfies
\(0\le-x\cdot n_Y\le a_Y\), since its projection off the
retaining walls has length at most one. This is the
[side height formula](compact_angular_near_walls.md#restriction-to-one-face).

Write \(A=(r_1,\ldots,r_g)\) for the group sizes at \(p\),
so \(\sum r_i=d\). Each [group](compact_angular_groups.md)
of size \(r\) specifies an \(r\)-simplex with \(r+1\) side walls.
At each of its \(r+1\) vertices it is still a whole group in
\(F\). Exactly one of those walls is absent, and each is absent
once. Consequently we can replace the contribution of the
\(r\) incident sides by \(r/(r+1)\) times the contribution of
all \(r+1\) sides, after summing over vertices. If
\[
 L(p,F)=\sum_{\text{groups }J}
              \frac{r_J}{r_J+1}\sum_{Y\in J^+} a_Y^2
\]
where \(J^+\) includes the arriving side, then
\[
 \sum_{p\in F} W_F L(p,F)
     =\sum_{Y\text{ side of }F} f_0(Y)(W_Y-W_F).                  \tag{1}
\]
The \(d+g\) sides in the sum for \(L\) are distinct. The
averaging uses only one simplex at a time.

## A lower bound at each vertex

Mark an exchange if its two original walls are disjoint. A marked
group is a singleton since two edges reaching the same side
give a triangle. Let \(h\) denote the number of marks. We claim
\[
 L(p,F)\ \ge\ R(A,h)=
 \max\left\{0,\ \frac{h-1}{8},\
 \frac{\max(-1,2g-6)+(41/99)(g-h)+h}
      {\sum_{r\in A}(r+1)^2/r}\right\}.                            \tag{2}
\]

For the second entry sum the \(2h\) unit normals of the marked
pairs. Each pair spans a Lorentz plane, and the square of its
sum is negative. Two pairs cannot have every cross product zero
since they cannot span orthogonal Lorentz planes. A nonzero
product is at most \(-1/2\). Thus the negative square of the
whole sum is at least \(\binom h2\). Projection to the Euclidean
tangent space at \(x\) bounds this by the square of the sum of
their heights. Cauchy bounds the latter by \(4hL\), since every
marked pair has weight \(1/2\). For \(h=0\) this term is redundant.

For the last entry take all \(n\) original walls at \(p\) and
the \(g\) arriving walls. Their normals span the ambient space
since the old ones span \(p^\perp\) and any new one has nonzero
product with \(p\). The Gram has negative index one and nullity
\(g-1\). In its graph there is a unique component with negative
index, containing all arriving walls since the old Gram together
with any one arrival is indefinite. All other components are
positive definite. In particular all marked pairs are in this
component. Let \(G\) be its Gram, with \(v\) nodes and \(e\)
edges. Connectivity and the [nullity lemma](compact_angular_cycle_rank.md)
give \(e-v\ge\max(-1,2g-6)\), using just connectivity for \(g\le2\).

There are at least \(g\) edges of contact at least \(1/\sqrt2\).
Indeed removing one end of each leaves a simply laced diagram
and hence a positive definite Gram by the
[affine obstruction](compact_angular_sperner.md).
The positive index of \(G\) is \(v-g\). Each of the \(h\) marked
edges has contact greater than one. It follows that
\[
 -\mathbf1^\top G\mathbf1
  \ge e-v+(\sqrt2-1)(g-h)+h.
\]
As above this is bounded by the square of the sum of the heights.
The retaining walls have zero height at \(x\). Cauchy with the
weights in (1) gives an upper bound of
\(L\sum_{r\in A}(r+1)^2/r\). Using \(41/99<\sqrt2-1\)
completes (2).

## One row for each dimension

Use the [walk decomposition](compact_angular_weighted.md)
\(W_F=\sum_{P\supseteq F}w_P\). Let \(D_d=\sum_F W_F f_0(F)\)
over \(d\)-faces. The left side of the new inequality is the
sum of (1), namely \((n-d+1)D_{d-1}-dD_d\).

For each \(m\)-face \(P\) and its vertex \(p\) count \(w_P\) by
the group sizes \(A\) inside \(P\) and the number \(h\) of
marked exchanges. Denote these masses by \(C_{m,A,h}\), including
the ordinary weight \(-z^2\) for the entire chamber. Splitting
the existing pattern count is necessary only for patterns with
singletons. The sum of \(h C_{m,A,h}\) over all bins equals twice
the sum of \(W_E\) on marked edges. This last sum is already the
empty-subset weight of the two-wall core in the simplex table.
Indeed a marked edge can lie in no triangle, and its two opposite
walls themselves are the unique minimal empty subset containing
both.

At a vertex of \(P\) the \(d\)-faces \(F\subseteq P\) through
that vertex correspond to the \(d\)-subsets of its directions.
The new groups are the nonempty restrictions of the old ones.
A mark survives exactly when its direction is retained. Write
\(A|_T,h|_T\) for these data on a subset \(T\). No incidence
choice beyond the group sizes and the number of marked singletons
affects the sum. Thus (1) and (2) yield
\[
 (n-d+1)D_{d-1}-dD_d
 \ \ge\ \sum_{m\ge d,A,h} C_{m,A,h}
             \sum_{|T|=d} R(A|_T,h|_T).
\]
All sums use the parent normalization by total squared vertex
height. The computation uses binomial multiplicities for every
partition with parts of size at most four. It selects no vertex
forest or face diagram.

The dimension-eight control reconstructs the sides reached along
every edge from the vertex incidences. It checks each local price,
the equality of the two sums in (1) after aggregation at each
rank, the walk restriction counts, the disjoint marginal and every
LP row using the exact quadratic field.
