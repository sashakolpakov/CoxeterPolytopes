# Balancing the farthest vertices of one chamber

**Proposed comparisons for the compact problem, pending review.** The
enclosing ball is an auxiliary geometric construction. All LP observations
use the same original incenter vector \(y\) as the
[angular model](compact_angular_contact_moments.md), with
\(\delta=-y^2\) and \(H_p=-y\cdot p\) at a unit vertex \(p\).
Suppress the common conic multiplier divided by \(\sum_p H_p^2\).
All the resulting rows are homogeneous, use existing columns and
leave all 26 feature prices free. No numerical solve or exclusion
is claimed.

## Which vertices may be used

The geometric statements below apply to a compact convex hyperbolic
polytope. The following specializations use the proposed dimension-nine
and dimension-ten Coxeter reductions, including their inherited geometric
and computational premises. We distinguish two sets of vertex types.

| Dimension | Types in \(A_{\rm end}\) | Additional types in \(A_{\rm all}\) |
|---|---|---|
| 9 | \(B_9,D_9,B_8+A_1,D_8+A_1,E_8+A_1\) | \(E_7+A_2,\ E_7+I_2(7)\) |
| 10 | \(D_{10},D_9+A_1\) | None |

Here and below a type set also denotes all its occurrences among
the vertices. The relevant hypotheses are as follows.

* At a farthest vertex from any strictly interior center, the
  squared tangent energy \(E=\tanh^2 R\), where \(R\) is the distance
  from that center, is at least \(9/10\) or \(19/20\), respectively.
  See the [distance comparison](compact_walls/linear_program.md),
  [nine-dimensional inputs](README.md#distance-variables-in-the-compact-lp-and-sdp)
  and [ten-dimensional certificate](../../results/compact_distance_20261223/n10/wall95lp/soplex/original_check.json).
* Use the [rank reduction](compact_walls/linear_program.md#geometric-data).
  For the strict threshold \(10000/10000\), the earlier
  [nine-dimensional audit](../../results/compact_energy9audit7_20261223.json)
  and [ten-dimensional audit](../../results/compact_energy10audit9_20261223.json)
  leave the displayed \(A_{\rm all}\). These records use the unrestricted
  center. They retain the source archives, controls and run bindings for
  the covered cases. An uncovered type is a possibility in this argument,
  with no assertion of existence.
* Near a diameter endpoint the
  [later nine-dimensional audit](../../results/compact_energy9audit21_20261223.json)
  and [later ten-dimensional audit](../../results/compact_energy10audit22_20261223.json)
  leave \(A_{\rm end}\). In dimension nine the final exclusions of
  [the pair of label three](../../results/compact_cw194_20261223.json)
  and [the pair of label seven](../../results/compact_cw199_20261223.json)
  use the near-diameter option and prior \(9917/10000\).
  In dimension ten the analogous prior is \(9979/10000\).
  The [scope checker](../../scripts/check_compact_energy_scope.py)
  distinguishes this option from the all-center floor. The two
  nine-dimensional exclusions cannot be imported into the arbitrary
  center argument on the strength of these records.

These are dependencies of the specializations. A coverage audit checks
the stated scope and bindings. Rechecking the individual wall comparisons
requires their frozen sources. The geometric and source reviews remain
separate from the argument below.

## The enclosing ball and its supporting weights

Let \(P\) be the chamber. For any set \(A\) containing a farthest vertex
from every strictly interior point, the maximum distance to \(A\) equals
the maximum distance to \(P\) throughout \(P\), by continuity. The
maximum over \(P\) is attained at a vertex by convexity along geodesics.
Take the smallest ball enclosing \(A\). Its center \(z\) belongs to
the convex hull of \(A\). Otherwise nearest projection to that hull
shortens all distances by the hyperbolic cosine rule. Thus it also
encloses \(P\) with the smallest possible radius \(R\). This permits
the use of \(A=A_{\rm all}\) even when \(z\) lies on a proper face.

Put \(M=\cosh^2 R\), \(t=1/M\), \(E=1-t\), and \(Z=z/\sqrt M\),
with \(z^2=-1\). The all-center lower bound and continuity give
\(M\ge M_0\), with \(M_0=10,20\) in dimensions nine and ten.
There are distinct vertices \(p\in A\) on this sphere and positive
weights \(\lambda_p\) of sum one on at most \(n+1\) of them with
\[
 p=\sqrt M\,z+\sqrt{M-1}\,u_p,\qquad
 \sum_p\lambda_p u_p=0,\qquad
 \sum_p\lambda_p p=\sqrt M\,z,\qquad Z=t\sum_p\lambda_p p .          \tag{1}
\]
Here the \(u_p\) are unit vectors in \(z^\perp\). If the origin
were outside their convex hull, a separating direction would decrease
the distance to every active vertex for a small move of the center.
The other finitely many distances stay strictly smaller. Carathéodory's
theorem gives the stated support size. The triangle inequality applied
to each summand of the zero sum gives \(\lambda_p\le1/2\).
In all weighted sums use zero weight at other vertices.

By (1), Cauchy and the Lorentz reverse Cauchy inequality,
\[
 \sum_p\lambda_p H_p^2\ge
     \left(\sum_p\lambda_p H_p\right)^2
     = M(-z\cdot y)^2\ge M\delta .
\]
Consequently for **any** common floor \(H_p^2\ge B\delta\) on \(A\),
\[
       \sum_{p\in A}(H_p^2-B\delta)\ge 2(M_0-B)\delta .               \tag{2}
\]
This follows by replacing each \(\lambda_p\) by \(1/2\) only on
nonnegative summands. In particular \(B=0\) gives \(20\delta\)
in dimension nine on \(A_{\rm all}\), and \(40\delta\) in ten.
The strengthened version with a positive floor keeps the count of
every vertex in the selected classes.

## The smaller set at both ends of a diameter

Write \(d=\cosh\Delta\) for the diameter cosine. Squaring (1) gives
\[
 M\le\sum_p\lambda_p^2+d(1-\sum_p\lambda_p^2),\qquad
             d\ge\frac{(n+1)M_0-1}{n}.
\]
Thus \(d\ge11\) or \(219/10\), respectively. At centers sufficiently
close to any diameter endpoint the maximum energy exceeds the
[near-diameter prior](compact_walls/projections.md#choosing-one-centre-near-a-diameter-endpoint),
since \(1-1/d^2\) strictly exceeds the corresponding rational threshold.

We can choose two vertices \(p,q\) realizing the diameter so that
**each** is a limit of unique maxima from strictly interior centers
approaching the other. To see this choose a generic auxiliary interior
point \(y_0\) such that \(-y_0\cdot v\) is distinct over vertices.
Take \(p\) highest in this ordering among diameter endpoints and
\(q\) highest among all diameter neighbors of \(p\). The diameter
neighbors of \(q\) include \(p\), which is highest among them.
At a point obtained by normalizing \((1-\varepsilon)p+\varepsilon y_0\)
for sufficiently small positive \(\varepsilon\), the farthest vertex
is uniquely \(q\), by linearity and the strict gap to all nonties.
Interchange \(p,q\) for the reverse choice. In particular both
belong to \(A_{\rm end}\). Every closed estimate on a marked span
valid at the selected maxima passes to the corresponding limit.

For the original \(y\), the midpoint \((p+q)/\sqrt{2(d+1)}\)
is a unit future vector. Hence
\[
 \sum_{v\in A_{\rm end}}H_v^2\ge H_p^2+H_q^2
            \ge (H_p+H_q)^2/2\ge (d+1)\delta .                    \tag{3}
\]
This gives \(12\delta\) in nine and \(229\delta/10\) in ten.
The ten-dimensional all-center estimate is stronger.

There is a further count for \(A_{\rm end}\). Let \(N_0\) count
its irreducible vertices and \(N_1\) those with a singleton.
At either chosen endpoint a singleton has a
[pure opposite perpendicular to the large component](compact_small_side.md#a-singleton-beside-rank-eight-or-nine).
It is a property of the fixed edge at the selected vertex and
therefore persists at the limit. The other endpoint of this edge
has the same large component and another singleton, so it also
counts in \(N_1\). These pairs are disjoint because the singleton
at either end is unique.

The two diameter endpoints cannot be in the same such pair.
More generally they cannot share an entire component of either
incident diagram. For instance at \(p\) use \(x=p-q/d\).
If all the normals of a component contain \(q\), then \(x\)
is orthogonal to their span. The corresponding unit duals \(U_i\)
are in this span by block orthogonality. But along the edge from
\(p\) in direction \(-U_i\) of length \(L_i>0\), the endpoint
comparison at \(q\) gives \(x\cdot U_i\ge\tanh(L_i/2)>0\).
This proves
\[
                       2N_0+N_1\ge4.                              \tag{4}
\]

The [incenter contact floor](compact_angular_contact_floor.md) gives
\(f_i f_j\ge\delta/70\), with \(f_i=-y\cdot n_i\) on unit outward
normals. By inverse positivity a component \(T\) contributes at least
\(\delta c_T/70\) to \(H_p^2-\delta\), where
\(c_T=\mathbf 1^\top G_T^{-1}\mathbf 1\). For \(D_r\),
\(c_T=2\sum_{j=1}^{r-1}j^2\), and for \(B_r\),
\(c_T=\sum_{j=0}^{r-1}(1+\sqrt2 j)^2\), by solving for the vector
of unit products with the simple roots. In particular \(c_{D_8}=280\),
\(c_{D_9}=408\), \(c_{D_{10}}=570\), \(c_{D_4}=28\).
For \(E_7,E_8\) the sums are \(399,1240\). Indeed on each simply
laced arm of length \(a\) the solution of \(G_T v=\mathbf1\)
at depth \(i\) is \((1-i/(a+1))v_0+i(a+1-i)\), and the central
value solves \((2-\sum a/(a+1))v_0=|T|+1\). The arm lengths are
\((3,2,1)\) and \((4,2,1)\).

Thus in dimension nine the irreducible and singleton types in
\(A_{\rm end}\) have respective height-square floors
\(478\delta/70\) and \(351\delta/70\). Together with (4) this gives
\[
             \sum_{v\in A_{\rm end}} H_v^2\ge(478/35)\delta .        \tag{5}
\]
This strengthens (3) on the smaller set. In (2), \(B=351/70\)
is valid on \(A_{\rm all}\) in nine, including either \(E_7\)
case, and \(B=479/70\) works in ten.

The singleton pairs give a refinement of (3). Choose any such floor
\(B\), including zero. At an irreducible vertex charge
\(H_p^2-B\delta\). At a singleton vertex put \(e_p=f_{\rm sing}^2\)
and \(G_p=H_p^2-e_p\), and charge
\[
          e_p-\delta/70+\tfrac12(G_p+\delta/70-B\delta).
\]
For the floors above both terms are nonnegative, since
\(G_p\) contains \(\delta\) and the large component energy.
The two vertices in a pure opposite pair have the same \(G_p\).
Thus their charges sum to at least \(H_p^2-B\delta\) for either
choice of endpoint. The diameter endpoints use disjoint pairs or
individual irreducible vertices. Summing the charges on \(A_{\rm end}\)
therefore gives at least \((d+1-2B)\delta\), using the lower bound
on \(d\) for a fixed linear row. This counts the common energy only
once per pair. The singleton energy is the ordered charge from the
singleton to the large component.

## A lower bound on the part outside a branch

The same balance works after removing a different normal subspace
at each supporting vertex. Let \(L_p\subseteq p^\perp\) be a Euclidean
subspace, \(\Pi_p\) its Lorentz orthogonal projection and
\(x_p=p-Z\). Suppose that at the supports of (1)
\(\|\Pi_p x_p\|^2\ge b_p\ge b>0\). The bounds may depend on the type,
but the assignment of \(L_p,b_p\) must be defined on all of \(A\).
For \(M_0\ge2\) one has
\[
 \boxed{\displaystyle
  \sum_{p\in A}\frac{b}{b_p}\|\Pi_p y\|^2
             \ge 2\delta\left(\frac{bM_0^2}{M_0-1}-1\right).}        \tag{6}
\]

To prove this, put \(v_p=\Pi_p x_p/\|\Pi_p x_p\|^2\) on the
support. Its products with \(p,x_p\) are \(0,1\), respectively.
Thus \(-z\cdot v_p=\sqrt M\), and (1) gives the decomposition
\[
  v_p=\sqrt M\,z+\frac{M}{\sqrt{M-1}}u_p+w_p,\qquad
  w_p\perp z,u_p,\qquad
  \|w_p\|^2=\|v_p\|^2-\frac M{M-1}\le 1/b-\frac M{M-1}.
\]
The weighted vector \(v=\sum_p\lambda_p v_p\) consequently satisfies
\(-v^2\ge M^2/(M-1)-1/b\) by convexity of squared norm in \(z^\perp\).
The function \(M^2/(M-1)\) increases for \(M\ge2\). If the lower
bound with \(M_0\) is positive, \(v\) is future timelike and
\[
   \delta\left(\frac{M_0^2}{M_0-1}-\frac1b\right)
   \le(-v\cdot y)^2
   \le\sum_p\lambda_p(v_p\cdot y)^2
   \le\sum_p\lambda_p\frac{\|\Pi_p y\|^2}{b_p}.
\]
Otherwise the desired inequality is immediate. Apply
\(\lambda_p\le1/2\) as before. In (6) one may subtract \(B'\delta\)
from each left summand and \(2B'\delta\) from the right whenever
the summands all have that lower bound.

We can keep the different \(b_p\) in this argument. The norm estimate
then reads
\(-v^2\ge M^2/(M-1)-\sum_p\lambda_p/b_p\).
If this lower bound is nonpositive, the last sum by itself already
dominates \(M^2/(M-1)\). Otherwise apply the same two Cauchy
inequalities. In both cases
\[
  \sum_p\lambda_p\,\frac{\|\Pi_p y\|^2+\delta}{b_p}
               \ge \frac{M_0^2}{M_0-1}\delta .
\]
For every common lower bound \(F\delta\) on
\((b/b_p)(\|\Pi_p y\|^2+\delta)\) this gives
\[
 \sum_{p\in A}\left[\frac b{b_p}(\|\Pi_p y\|^2+\delta)-F\delta\right]
        \ge 2\left(\frac{bM_0^2}{M_0-1}-F\right)\delta .             \tag{7}
\]

For the following examples take \(L_p\) perpendicular inside
\(p^\perp\) to the indicated \(D_4\) normal span, or the whole
\(p^\perp\) if no branch is indicated. The branch consists of the
trivalent node and its three neighbors. Put
\[
        e_{D_4}(y)=f_{D_4}^{\top}G_{D_4}^{-1}f_{D_4},
        \qquad \|\Pi_p y\|^2=H_p^2-\delta-e_{D_4}(y),
\]
with zero subtraction for the whole space. The following inputs
concern the all-center tests only.

* In ten dimensions remove \(D_4\) on both types. The
  [six-face check](../../results/compact_cw177_20261223.json)
  and [scope audit](../../results/compact_energy10audit8_20261223.json)
  give \(b_p=b=439/500\) for \(D_{10}\) and \(D_9+A_1\).
  The right side of (6) is \(3322\delta/95\). One may take
  \(B'=381/70\).
* In nine dimensions remove \(D_4\) on \(D_8+A_1,E_8+A_1\)
  and the two \(E_7\) types. The
  [five-face check](../../results/compact_cw176_20261223.json)
  and [scope audit](../../results/compact_energy9audit7_20261223.json)
  give \(b_p=b=81/100\) for those types. Use the whole tangent
  space with \(b_p=9/10\) at \(B_9,D_9,B_8+A_1\).
  Thus these last three have factor \(9/10\) on the left, and
  the right side is \(16\delta\). One may take \(B'=253/70\).

The energy left after subtracting a principal inverse has nonnegative
coefficients by the block inverse formula. The floors \(B'\) therefore
follow from the same component sums, subtracting \(c_{D_4}=28\)
where applicable. In particular the eight-rank \(D\) plus singleton
has \(280+1-28=253\) and the nine-rank \(D\) plus singleton has
\(408+1-28=381\). In (7) take \(F=1+B'\). In dimension nine
the whole tangent spaces correspond to \(B_9,D_9,B_8+A_1\).
Their smallest component sum is \(c_{B_8}+1=289+56\sqrt2>359\).
Thus
\((9/10)(1+359/70)>1+253/70\). Compared with the shifted (6),
the new row subtracts an extra \(\delta/10\) at each whole-space
occurrence. In dimension ten the two shifted rows agree.

At a boundary center the marked projected
estimates follow by using vertices which are limits of strict-interior
maxima. Formally restrict \(A\) in the enclosing-ball construction
first to vertices attained as maxima from some strictly interior
point arbitrarily close to \(z\). For a direct justification, the
vertices which occur this way give the maximum throughout a relative
neighborhood of \(z\) in \(P\), by finiteness and continuity. If their
smallest enclosing ball had smaller radius, moving from \(z\) toward
its center in \(P\) would decrease that local maximum, a contradiction.
Thus (1) can be taken on these vertices. All additional summands in
(2) and (6) are nonnegative after the stated floor subtractions.

The analogous two-point form uses \(x_p=p-q/d,\ x_q=q-p/d\)
at the diameter pair instead. For a common projected lower bound
\(b_\Delta\) on these two vectors the midpoint normalization
multiplies each by \(d/(d+1)\). Use \(M=(d+1)/2\) and the weights
\(1/2,1/2\) in the proof of (6). The two projected squares then sum
to at least \(\delta[b_\Delta d^2/(d-1)-2]\). This does not use the
diameter prior on the other vertices.

## Rows in the original observations

Write \(c\) for the component count and \(T\) for the large component.
In these sets it occurs exactly once. The mass of a class is the
sum of \(H_p^2\) in its copies column. Its ordinary mass is the sum
of \(\delta\), recovered as copies minus energy minus the sum over
the other occurrences \(U\) of the ordered charges \((c,U,T)\), as
in the [rank table](compact_angular_rank_parts.md). To use only these
columns enlarge the two \(E_7\) classes in \(A_{\rm all}\) to every
rank-two partner, at \(c=2\). The extra summands stay nonnegative
by the same floors. No exclusion on an unbounded dihedral pool is
implied. On \(D_4\) use the original wall product columns, with
twice the inverse entry off the diagonal. The trivalent node and
its neighbors are intrinsic to the type, independently of numbering.
One copy of \(\delta\) is the rank-zero face count. Use that same
unit on the right of (2)–(7), multiplying (4) through by \(\delta\).

These are absolute mass lower bounds for selected classes. On an
outer LP boundary where the ordinary unit vanishes they need not
give a strict separation. There is no assumption that a positive
fraction of all vertices are maxima.

The [row generator](compact_angular_contact_balance.py) implements
(2) at the stated floor, (7), (4) and the paired version of (3) at
both zero and the stated floor. It uses the existing column names
without introducing a marked-vertex measure. Its dimension-eight
control takes all vertices, with weight \(1/c\) per component, and
the universal \(M_0=1\) in (2). It checks the recovered totals
against direct distances and the actual vertex count, and tests
the five relevant branch inverses against their submatrices. The
eight-dimensional control has no hypothesis restricting the
supporting vertices to the higher-dimensional types above.

## A direct constraint on one enclosing-ball maximum

The weights also give a row for a model centered at \(Z\).
Choose a supporting \(p\) with \(\lambda_p\ge1/(n+1)\).
Every original wall \(h=s p-v\), \(v\perp p\), has
\(-Z\cdot h\ge t\lambda_p s\) by (1), since every support lies
in its half-space. Equivalently
\[
               (n+1)x_p\cdot v\le(n+E)s .
\]
This uses one vertex and one center on all walls. It cannot be
inserted as a simultaneous comparison at a different maximum
selected near a diameter endpoint.

For another supporting point \(q\), let \(J=I_p\cap I_q\) be
their common retaining walls and put
\(e_J=f_J^\top G_J^{-1} f_J\) using \(f_i=-Z\cdot n_i\) here.
Projection to the common face places both vertices at distance
of hyperbolic cosine \(1/\sqrt{t+e_J}\) from the same projected
center. Hence \(\cosh d(p,q)\le2/(t+e_J)-1\). By (1),
\(\sum_q\lambda_q\cosh d(p,q)=1/t\), so
\[
             \sum_q\lambda_q\frac{e_{I_p\cap I_q}}
                                      {t+e_{I_p\cap I_q}}\le E/2 .
\]
This limits how much of the same normal span can recur. The common
set can be empty, which prevents an unconditional exclusion from
this comparison alone.
