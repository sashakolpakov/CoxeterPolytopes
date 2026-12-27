# Projecting conditional wall measures onto common directions

Fix a chamber in the [full compact scope](compact_wall_flow.md#which-chambers-enter).
Take one vertex maximizing \(F\) and the same normalized centre \(p-x\)
as in the [common LP](compact_wall_flow.md). We use only the original
upper bound \(F\le1\), the inherited diameter floor on \(E\), and the
[wall inequalities](compact_wall_transport.md#how-the-second-table-is-obtained).
The following cuts do not assign an energy price to any individual face.

## A conditional LP

Let \(A\) be any information already recorded about which opposites
occur, including distance intervals. Write \(m_A,\lambda_A,Q_A\) for
the integrals of \(1,f,ff^\top\) on that event. If \(j\) is still
open, put one variable on the intersection \(A\cap B\) for each
possible opposite \(B\) at \(j\). An actual chamber contributes to
exactly one such intersection. Consequently
\[
        (m_A,\lambda_A,Q_A)=
             \sum_{B\in P_j}(m_{AB},\lambda_{AB},Q_{AB}).
\]
This holds for every open \(j\). Labels referring to one wall always
use the same distance. On an interval boundary assign its value to
one containing interval for that wall. The pure point lift puts mass
one on every recorded event containing the actual data and zero
elsewhere. Averaging these lifts preserves the identities.

For a direction \(u\), suppose a lower estimate
\(u^\top\lambda_{AB}\ge l_{AB}(u)m_{AB}\) is available. Eliminating
the masses gives just one required row
\[
       u^\top\lambda_A\ \ge\
       \left(\max_j\min_{B\in P_j}l_{AB}(u)\right)m_A.
\]
The minimum uses every available wall with positive mass still
possible. A missing partition forces \(m_A=0\). Each wall on one
partition must have a compatible wall on every other uncovered
partition. Removing unsupported alternatives is another consequence
of the same equality one level deeper. The [implementation](compact_wall_consensus.cpp)
chooses a partition of smallest size when conditioning further.
This choice affects computation only. Stopping at a shallower level
keeps the unused alternatives.

## How one ball inequality gives many linear rows

Use \(x=\sum (Cf)_i n_i\). Every tested collection of chamber
points supplies linear rows \(D f\ge b\). A nonnegative integral
combination \(a^\top f\ge h>0\) excludes that event if
\(a^\top G a\le h^2\) by \(E<1\). Otherwise normalize its direction
\(V=\sum a_i n_i/\sqrt{a^\top G a}\) and set
\(t=h/\sqrt{a^\top G a}\). Thus \(x\cdot V\ge t\).
For a ray \(U=\sum u_i n_i\) put \(k=U\cdot V/\lVert U\rVert\).
When \(k\ge-t\), resolve along \(V\) and its orthogonal complement
to obtain
\[
     u^\top f\ge\lVert U\rVert
       \big(kt-\sqrt{(1-k^2)(1-t^2)}\big).
\]
Indeed the minimum over \(x\cdot V\in[t,1]\) occurs at \(t\) for
\(k\ge-t\). In the remaining range use \(-\lVert U\rVert\).
An uncertain direction may always use its box lower bound. Use either old coordinates or the identity
\(a^\top f=\sum_i (G a)_i d_i X_i\) for this bound. The
Gram direction of a previous dual solution may suggest further rays.
Every estimate is checked using the original outward bounds.
Both signs are allowed. In particular the differences of two edge
heights give extra information when the two directions almost agree.

## Projecting to the other endpoint

For one new wall \(w\) let \(w_S=w+\sum_{i\in S}r_i n_i\)
be its projection off the old subset \(S\). The [one-wall
calculation](compact_wall_flow.md#a-wall-and-the-points-it-certifies)
gives \(r_i\ge0\). Suppose \(T\subseteq S\) and
\(w_S^2=-A<0<B=w_T^2\). Then \(w_S\cdot w_T=-A\).
The normalized \(w_S\) is in the chamber. It also has an
orthogonal projection onto the face of \(w\) cut out by \(T\).
Before normalization take
\[
      Y=\frac{B w_S + A w_T}{A+B},\qquad
      Y^2=-\frac{AB}{A+B}.
\]
The products with \(w\) and the old normals in \(T\) vanish.
Products with every remaining old normal are nonpositive by
the inverse Gram construction. Those with every other original
wall are nonpositive by acuteness and the nonnegative coefficients.
All time coordinates are positive. Thus \(F(Y)\le\sqrt{AB/(A+B)}\).

This works with \(T\) empty, and with \(T\) obtained from
\(S\) by removing one closed direction. In particular one may
take \(S\) to omit a single direction \(j\) which the wall
does not close. In this case \(w_S=s p-A_j U_j\), the first
endpoint is on the edge, and deleting \(i\) from \(S\) gives
the other endpoint of the common perpendicular in the
two-face. No other side of the polygon needs to be specified.

## One pair formula

For two distinct actual opposites clear either no old normals or all
but one direction closed by each wall. Write the results as
\(c=s p-V,\ d=t p-W\), with
\(A=c^2>0,\ B=d^2>0,\ g=-c\cdot d\ge0\).
Clearing adds nonnegative multiples of old normals, using the inverse
Gram on the cleared set. In the second case each squared length must
be positive, since clearing all but its one closing direction already
gives a positive square. Set
\[
  D=AB-g^2,\quad a=Bs+gt,\quad b=At+gs,\quad
  h=as+bt,\quad Y=ac+bd .
\]
Then \(Y^2=Dh,\ c\cdot Y=Ds,\ d\cdot Y=Dt\).
For \(D>0\) the point \(Dp+Y\) has products zero with both selected
walls. Its square is \(-D(D+h)\), so
\[
                   x\cdot(aV+bW)\ \ge\
                          \frac{h}{1+\sqrt{D/(D+h)}}.
\]
For \(D<0\), \(Y\) itself is timelike with both products negative.
The two vectors \(gc+Ad\) and \(Bc+gd\) have one of the products
zero, the other \(D\), and squared lengths \(AD,BD\). Test both.
For an interval crossing zero one may use \(F(Y)\le\sqrt{|D|h}\)
on either branch, since \(\sqrt{D(D+h)}-D\le\sqrt{Dh}\) for \(D>0\).
The exact null case would give an ideal point.

In each construction every cleared normal has product zero,
so products with the two original walls equal the computed ones.
For every other original wall use acuteness and the nonnegative
combination of \(p\) and actual wall normals. All time coordinates
are positive. This verifies the auxiliary points against the whole
chamber. The [two-foot and intersection comparisons](compact_walls/projections.md#a-bound-that-keeps-the-direction-in-the-polygon)
also allow the lower estimate on the sum of the two edge heights
to use the least possible projected cosine.

The disjoint opening \(y\) uses the quadratic of the
[second table](compact_wall_transport.md#how-the-second-table-is-obtained).
For a specified contact its positive root is
\(r/(B+\sqrt{B^2+Ar})\) in that notation. Enclose it on both sides
whenever the denominator permits division. Orthogonal old supports
exclude a zero cosine. For all contacts past the finite cutoff, the
interval from zero through the root at the cutoff's first omitted
cosine suffices by monotonicity. The union of these intervals must
still be taken over every possible partner on each remaining edge.

## The same two-face inequality at every pair

The [polygon calculation](compact_polygon_heights.md) supplies an
additional group of rows. Use it even when both edges end on a
single new wall. For the two edges, clear the other old normals
\(S\) as above. At the new corner on edge \(i\), the side from
the old wall \(j\) is the projection of \(n_j\). Its length is
\(1/\sqrt{(G_{S\cup\{j\}}^{-1})_{jj}}\), by the Schur complement.
Take its negative product with the cleared new normal and divide
by both lengths for the cosine. Do the same on edge \(j\).
There are three corners for a common wall. For distinct walls
include a fourth. If the projected walls have unit negative
product strictly below one, this product is the fourth cosine.
If their product is strictly above one, allow two further
right angles in place of the unknown corners. If neither
strict comparison is certified use only four corners and the
right angle bound at the fourth.

For the resulting three to five corners choose positive
\(u_i\ge\tan(\theta_i/2)\). In this section these are half angle
tangents. Write \(e_j\) for their elementary symmetric functions.
The following numbers are the respective first roots in \(z^2\)
of \(\operatorname{Im}\prod_i(u_i+\mathrm i z)/z=0\):
\[
 e_2,\qquad \frac{e_3}{e_1},\qquad
           \frac{2 e_4}{e_2+\sqrt{e_2^2-4e_4}} .
\]
Indeed the sum of the arguments increases from zero through
\(\pi\), and these are the first positive roots of the indicated
linear or quadratic polynomials. Use a positive upper estimate
\(b\) for the root. In the four and five corner cases one may
always use 1 since \(u_i\le1\). With
\(w_i\) proportional to \(u_i/(u_i^2+b)\) and normalized to
sum to one, apply (1) and (2) of the polygon calculation with
parameters \(\sqrt b/u_i\). The result is
\[
 Z\le\sqrt b\Big(1-\sum_i w_i(1-H_i)\Big),\qquad
 P\ge1-b+b\sum_i w_i(1-H_i^2).
\]
For either neighbor with \(T_i\in[a,c]\), use zero or
\[
 1-H_i\ge \frac{a}{\sqrt{1-a^2}}
           \left(X_i-\frac{c}{1+\sqrt{1-c^2}}\right).
\]
In fact the left side is \(\sinh L_i(X_i-\tanh(L_i/2))\).
Also \(H_i\ge\operatorname{sech} L_i\ge\sqrt{1-c^2}\), so the
right side times \(1+\sqrt{1-c^2}\) bounds \(1-H_i^2\)
from below. Drop all unknown nonnegative terms.

In the first row use \(F(y)\le |y|Z\) for any linear
combination of the retained normals, by Cauchy. One choice
projects the previous tested direction onto these normals.
For the second row write the planar projection as
\(\alpha U_i+\beta U_j\). Its coefficients are nonnegative by
inverse positivity on the old complement, or by the block inverse formula. With \(k=U_i\cdot U_j\),
\(\alpha=(X_i-kX_j)/(1-k^2)\), and similarly for \(\beta\).
Thus \(P\le\alpha X_i^++\beta X_j^+\) using the two upper
bounds. Also \(X_i+X_j=(1+k)(\alpha+\beta)\ge(1+k)\sqrt P\).
Each comparison yields a linear row in the same old heights.

## Choosing directions and retaining the energy floor

The support formula above holds also for thresholds
\(-1<t\le0\). It is useful to test each sign of each old and
dual direction against a fresh nonnegative combination. For a
unit query \(u\) a convenient proposal uses the projection of
\(-\mu u\) onto the linear inequalities. With \(u\) given in
the old basis, this shifts the right sides to \(b+\mu DGu\).
Only nonnegative integer multipliers return from this calculation.
Recompute the lower bound using the **unshifted** right sides.
If the comparison fails, use the previous bounds.

For any removal order of the old normals, at the removal of \(i\)
from the remaining set \(S\) take the unit dual
\[
                  v_i=\sum_{j\in S}
           (G_S^{-1})_{ij} n_j/\sqrt{(G_S^{-1})_{ii}}.
\]
It is orthogonal to every subsequent vector. Thus the energy
is exactly \(\sum_i F(v_i)^2\). If the support calculation and
the old height intervals give \(l_i\le F(v_i)\le h_i\), every
permitted removal order gives one further linear row
\[
       \sum_i(l_i+h_i) F(v_i)\ \ge\ b_0+\sum_i l_i h_i ,
\]
where \(b_0\) here denotes the inherited floor for the energy
at the chosen vertex. This simply adds the secants of the
squares. In particular an interior point of the unit ball cannot
experience unrelated projections of its norm on different edges.

## Directions between the edges

An arbitrary nonnegative combination \(U=\sum_i a_i U_i\)
gives one more test. Write \(d=|U|>0,\ X=F(U)\) and let
the ray \(p-\rho U\) first meet a new wall \(sp-V\) at
\(\rho=1/B\). By compactness \(B>d\). For
\(H_i=V\cdot U_i/s\) we have \(B=\sum a_i H_i\).
Comparison of heights at the last point gives
\[
 X\ge B-\sqrt{B^2-d^2},\qquad
             B\ge\frac{d^2+X^2}{2X}.
\]
The expression on the right decreases up to \(X=d\).
When the wall closes any old direction, its entire interval is
in a recorded class. Compare \(B\) against the maximum over all
these classes, with \(H_i=1/T_i\) on a closed direction and
\(H_i\le T_i\) elsewhere.

A wall closing no direction is also possible. No bound on their
number is needed. In that case \(H_i\le T_i\le u_i\), with
\(u_i\) the current upper endpoint. For a proposed \(0<x<d\)
suppose \(X\le x\). Put \(\eta^2=|V|^2/s^2-1\). Cauchy's
inequality and the bound on \(B\) give
\[
             \eta\ge\frac{d^2-x^2}{2dx}.
\]
For \(D=\operatorname{diag}(\sqrt{C_{ii}})\), the vector
\(e=GD H\) records the products of \(V/s\) with old normals.
Each entry is either zero or at least \(\eta/2\). Set \(g=GD u\).
For each index \(i\), reaching zero requires a decrease
\(u_i-H_i\) of at least \((g_i)_+/D_{ii}\). Reaching the positive
range instead requires
\[
       \sum_{j\sim i}(-G_{ij})D_{jj}(u_j-H_j)
                    \ge (\eta/2-g_i)_+ .
\]
Thus in the upper bound \(B\le\sum a_i u_i\) one can subtract
\[
 \min\left\{\frac{a_i(g_i)_+}{D_{ii}},
       (\eta/2-g_i)_+\min_{j\sim i}\frac{a_j}{(-G_{ij})D_{jj}}\right\}
\]
at any index with neighbors. The corrections add on disjoint
closed neighborhoods. If even the upper bound for \(B\) falls
short of \((d^2+x^2)/(2x)\) on both types of walls then \(X>x\)
is forced. This is a linear row on the original heights.
The list of directions affects the strength only. Every wall
through the starting vertex has nonpositive product with
\(p-\rho U\), and every other original wall was covered by the
two alternatives at the first contact.

## Retention

Collect the union of all surviving conditional ranges before adding
a row to the parent. Two cells retained only on disjoint sets of
conditioning events cannot be used together. The initial cases
use the entire domain for each edge, including every finite label and
the unbounded disjoint interval. A partial dimension slice certifies
no complete dimension model. The two calibrated vertices of the
compact eight-dimensional chamber test the formulas without using
the ambient height cap in dimensions nine and ten. These controls
and the source review have distinct purposes.

The [compiler](compact_wall_consensus.py) intersects the new table
with the first table and uses the [same conditional inequalities](compact_wall_transport.md).
It retains every earlier constraint. The flag for a disjoint opening
and every closing set have the same meaning as before.
When recording the [six edge moments](compact_edge_measure.md),
it also retains each axis on which a surviving wall occurs.
The continuous variable then ranges over the whole interval for
the half tangent on that event. Taking an interval hull only
enlarges the permitted class.

## Using the same measurements again at the new vertex

For the [height comparison between a pair of opposites](compact_wall_pair_heights.md)
the two old normalization scales and the two transverse terms must be
those of the same two edges. The [edge measure](compact_edge_measure.md)
retains the identity of each opening and the common arc of possible
lengths. It also gives the height at the other endpoint as an
integrated linear observation. Apply the same [displacement
bound](compact_endpoint_reach.md) in every retained component at that
endpoint. The same integrated height must satisfy all these comparisons
at once. Each comparison uses the original heights and quadratic forms.
The compiler checks the inverse Gram entries against the common
component labelling before identifying the measures.
The [registration](../../scripts/run_compact_wall_consensus.py)
checks the positive controls and compares the reference with the
whole input before exact reduction.
