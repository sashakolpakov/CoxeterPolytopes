# Shared distances on compact faces

Use the [projection conventions](compact_projection.md) and
[normalized wall parameters](compact_wall_prices.md). The scope is
a compact Coxeter chamber of dimension 9 or 10. In particular all
distances refer to the same chamber. Let \(E=|x|^2\), \(z_0=p-x\),
\(F(Y)=-z_0\cdot Y\). Then \(F\le1\) throughout the chamber in
unit hyperboloid coordinates.

## A distance matrix for each heavy pair

For a spherical set of actual unit normals \(N\), write \(G\) for
their Gram matrix and \(d_f=F(f)\), \(f\in N\). These are positive
since \(z_0\) is interior up to normalization. Projection of \(z_0\)
onto the common face adds the normals with coefficients \(G^{-1}d\).
The coefficients are nonnegative, so every wall outside \(N\)
still has strictly negative product with the projection. Its
negative Lorentz square is
\[
                 w^2=1-E+d^tG^{-1}d.
\]
Suppose this face is Coxeter and the energy at a farthest vertex
of any such face, from any interior point, is at least \(b\).
Normalize the projection by \(w\). The maximum hyperbolic cosine
of distance to it in the face is at least \(1/\sqrt{1-b}\).
The same maximum equals \(\max F/w\) over the face. Consequently
\[
 d^tG^{-1}d\le E-b,\qquad
 \begin{pmatrix}E-b&d^t\\d&G\end{pmatrix}\succeq0.       \tag{1}
\]
This gives linear comparisons for every fixed direction of a
positive semidefinite block. We only need small blocks here.

Take two meeting walls with label at least four.
[Borcherds' theorem](https://web.ma.utexas.edu/users/allcock/research/doubling.pdf#page=8)
applies to their rank-two diagram. We use \(b=.505\) in dimension
seven and \(b=.595\) in dimension eight. Here is the full check
from the [individual prices](compact_distance_marginals.md#individual-rows).
They hold also in these smaller dimensions by the same local
proofs, with fewer possible exterior contacts. A single component
costs at least \(.660,.700\), respectively. For two, the sums
in order of increasing smaller rank are
\[
 (.505,.538,.607),\qquad (.660,.595,.746,.618).
\]
For three, a rank at least five suffices together with the lower
bound \(2-\sqrt3\) on the remaining pair. Two ranks at least
three also suffice. With just one rank three or four, that
rank and the two smaller ones must total seven or eight. The
case of two rank-two partners costs at least
\(.298+\sqrt3-\sqrt2\), leaving only ranks \(4,2,1\) in
dimension seven. For four components use \(3(2-\sqrt3)/2\)
besides any rank at least three. For four ranks two, use
two pairs at \(\sqrt3-\sqrt2\) each. For four with smaller
total rank in dimension seven the universal pair price twice
suffices. For five or more use \((2-\sqrt3)/2\) per component
on average.

For clarity the strengthened pair price used here for two
dihedrals needs no dimensional hypothesis. If one has cost at
least \(2-\sqrt3\), add the other's price \(.09\).
Otherwise both are low and the
[two low dihedral argument](compact_projection.md#two-low-rank-two-components)
applies. All the other estimates just used have scope in
dimensions seven and eight as well. In particular compactness
and the size bound on Lannér diagrams hold in both.

For a pair with contact \(h\), substitute the test vector
\((1,t)\) on the two normals into (1). A total cap \(E<e\)
implies
\[
               d_1+t d_2\le\sqrt{(e-b)(1+t^2-2ht)}.
\]
For an old wall \(n_j\) use \(d_j=x\cdot n_j\). For a wall written
\(sp-V\) at scale \(z\) in a connected component use
\(d=(s-x\cdot V)/z\). When the interval for the product of two
new normals also allows a dotted product \(h>1\), take \(t=1\).
On the dotted part the sum of the two unit normals is timelike.
Its products with the two normals are \(1-h<0\), and all others
pass by acuteness. Normalization gives
\(d_1+d_2\le\sqrt{2(h-1)}\). Take the larger of the two upper
bounds. Parallel pairs are impossible by compactness.

The [face block checker](../../scripts/compact_face_budget.py)
uses these rows in the [wall calculation](compact_wall_prices.md).
It gives at least \(.90\) in
[connected \(B_{10}\)](../../results/compact_face1_20261223.json)
and \(.85\) in [connected \(D_{10}, A_{10}, B_9,D_9\)](../../results/compact_face2_20261223.json).
The connected \(A_9\) estimate \(.90\) is retained from the
[previous calculation](../../results/compact_wall13_20261223.json).

## A dihedral and one other component

The ranks are \(2,r\) with \(r=7,8\). We prove \(E\ge.85\).
Otherwise the dihedral energy is below \(.19\) or \(.15\),
respectively, so its two axes have a common opposite. This wall
has no contact to the other component by the
[complete low list](compact_projection.md#small-components-with-a-common-opposite).
It is \(c=Hp-v\) with \(H>0\). Write \(t_j=\tanh L_j\)
in the dihedral and \(f_j=t_j^2\), so \(v\cdot U_j=H/t_j\).

A wall closing direction \(i\) in the other component is
\(sp-V-z\sqrt Q\,U_j\) at scale \(z\). It may have no contact
in the dihedral, in which case \(Q=0\). Otherwise the one
contact of label \(m\) at a node of the old dihedral of label
\(k\) has \(Q=\cos^2(\pi/m)/\sin^2(\pi/k)\).
Sphericity leaves
\((k,m)=(3,3),(3,4),(4,3),(3,5),(5,3)\).
For the product \(g\) with \(c\), taken with positive sign
for a negative product, we obtain
\[
                 s/z=\sqrt Q/t_j+g/H,\qquad
 z^2=\frac{D_i}{(s/z)^2+1-q-Q}.                         \tag{2}
\]
Here \(q\) is the retained native cost. If \(Q=0\), then
\(g>0\). Use the whole contact spectrum in (2), retaining
both choices of \(j\).

There is a comparison at each of the two other vertices
\(p_k=(p-t_k U_k)/\sqrt{1-f_k}\) of this triangle. All the old
normals of the large component are incident there. Retain all
incident normals except the \(i\)-th one in that component.
Projection of the new normal off the retained ones gives
\[
   \frac{s-z\sqrt Q\,K_{jk}t_k}{\sqrt{1-f_k}}p_k
             -\sqrt{D_i}\,U_i .
\]
Put \(a=(s-z\sqrt Q\,K_{jk}t_k)/\sqrt{D_i}\). It is positive
since the wall does not contain \(p_k\). Indeed the dihedral
triangle already supplies all the incident normals at this
vertex in addition to the old large component. Both signs of
the projected norm give a feasible displacement at the original
\(p\),
\[
       t_k U_k+u U_i,\qquad u=\min(a,(1-f_k)/a).
\]
For a spacelike projection, project \(p_k\) off that normal.
For a timelike projection take the normal itself. Both operations
use nonnegative combinations of the retained normals and the
new one. Their products with those walls are nonpositive and
all other walls pass by acuteness or feasibility of \(p_k\).
The null case would also be feasible and is excluded.

If the dihedral costs at most \(L\), we have
\[
      uX_i\ge 1-\sqrt{1-f_k-u^2}-\sqrt{Lf_k}.
\]
One can use any smaller nonnegative \(u\) in this inequality
by convexity along the segment from \(p_k\), keeping the same
\(t_k\). This explains the interval evaluation even when the
projection can have either sign. Use also \(x\cdot V <
s-z\sqrt Q J(t_j)\). The [triangle calculation](../../scripts/compact_low_side.py)
covers all the remaining intervals for [\(A_7\)](../../results/compact_low1_20261223.json)
and [the other seven types](../../results/compact_low2_20261223.json).

## Smaller ranks in the same energy range

Use sorted ranks as before and suppose the total is below \(.85\).
Every rank six costs at least \(.56\) by the
[new chain comparison](../../results/compact_wall25_20261223.json)
and the earlier prices for \(B_6,D_6,E_6\). In rank seven the
[chain alone](../../results/compact_wall26_20261223.json) now costs
at least \(.70\). These two chain comparisons allow every outside
configuration in dimension at most ten.

**Ranks three and one.** Their combined cost is at least \(.402\).
Otherwise take the pure selected wall of the rank-three component
from the [small component proof](compact_projection.md). The
singleton costs less than \(.104\). Its contact bound excludes
a contact to this component, as the outside cost would be at least
\(3/8\). If the pure wall has squared height \(h\) then the
singleton's squared height is at least \(1/(4h)\) by the product
gap. Its squared tangent is at least \(1/(1+4h)\). If \(f\) is
the largest squared tangent among the directions cut by that pure
wall, the pair therefore costs at least
\[
        \min(2\sqrt5-4,J(\sqrt{f+1/(1+4h)})^2).
\]
Use the first term alone if the argument of the square root is
at least one. This is the perpendicular-pair and pentagon estimate.
It suffices for every selected wall.

**A wall height on rank five.** In ranks \(4,5\) the rank-four
component costs less than \(.402\). It has a pure selected wall
of squared height below \(1.62\), as checked over all the low
data. In ranks \(2,2,5\) the dihedrals cost less than \(.402\)
together. They cannot both be low, so one costs less than
\(.402-(2-\sqrt3)<.135\). Every such dihedral has a pure common
wall of squared height below \(1.62\) by the same table as before.

In either situation each opposite wall of the rank-five component
has squared height at least \(.1543\). If it contacts the selected
component, its squared height exceeds that outside cost, at least
\(1/3\). Otherwise its product with the pure wall is the negative
product of heights, so its squared height is at least
\(1/(4\cdot1.62)>.1543\). Keeping this one constraint
[raises the lower bound](../../results/compact_height1_20261223.json)
to \(.541\) for \(A_5,D_5\) with the stated hypothesis.
The earlier \(B_5\) price suffices. Adding \(.309\) or
\(\sqrt3-\sqrt2\) gives a contradiction.

**Three components with two ranks three or four.**
The remaining triples to check here are \(2,3,4\), \(2,4,4\),
\(1,4,4\). Both large components cost less than \(.414\) by the
[previous pair prices](compact_distance_marginals.md#pair-rows).
Take their two pure selected walls \(A,B\).
For a third component of rank two its cost is at most
\(.85-.298-.309<2-\sqrt3\), so use its low table. The only
possible positive outside cost is \(3/8\) on the rank-three
component. Test the two wall products and pair prices. When
all three selected walls are pure use the
[joint projection test](compact_projection.md#three-components-of-rank-at-least-three).
In particular the last label-nine comparisons give energy above
\(.909\) and \(.858\).

With a singleton of squared height \(a\) and retained cost \(q\),
keep all intervals from the
[earlier singleton test](../../scripts/check_compact_four_small.py).
If \(u\) is the outside product with a pure selected wall of
squared height \(h\), then \(\sqrt{ah}-u\) is in the contact
spectrum. Use each individual and pair price, the half-sum of
the pair prices, and the joint projection test for three pure
walls. The [checker](../../scripts/check_compact_minor_ranks.py)
leaves only two copies of \(H_4\) with a pure singleton opposite.
Each selected wall has one simple bond at the end away from the
label five. It closes all four directions.

### The extra side forced by compactness

Number both copies of \(H_4\) from the five end. Release direction
one on each side, with orthogonal axes \(U,V\). Retain the other
old normals, of types \(A_3,A_3,A_1\). Let \(C\) be the inverse
\(H_4\) Gram matrix, \(R=\sqrt{C_{11}}\), and \(H\) the height
of either selected wall. Clearing retained normals from the two
selected walls gives \(Hp-YU, Hp-YV\), where
\[
                 u=5/8,\quad Y=\sqrt{H^2+u}.
\]
Indeed the removed squared norm is \(3/8\) at the end of \(A_3\).
The two sides are disjoint since \(2H^2/Y^2>1\). Starting at
the corner on the first axis and following the first of these
sides, compactness gives another corner with a new wall \(d\)
distinct from the second selected wall.

Write its projection as \(sp-XU-ZV\). The contact of \(d\)
with each retained \(A_3\) is zero or a single bond with weight
\(\beta\) at position \(j=1,2,3\), by sphericity. Record the
three numbers
\[
 w=\beta^2j(4-j)/2,\quad r=\cos(\pi/5)(4-j)\beta/2,\quad
 o=j\beta/4
\]
for each such contact, all zero when absent. These follow by
applying the inverse of \(A_3\). The weight has label at most
five since \(w<1\). Use subscripts 1 and 2 for the two copies.
Write \(b_S\) for the contact to the old singleton and \(b,b'\)
for the contacts on the two released old nodes. Put
\(q=w_1+w_2+b_S^2\). If \(g\) is the contact to the first selected
wall, put \(k=g+o_1\) and \(\Delta=u(1-q)-k^2\).
Sphericity at the new corner requires \(\Delta>0\), so
\(g=0,1/2,1/\sqrt2\). The projected products give
\[
 X=R(b+r_1),\quad s=(XY+k)/H,\quad
 Z^2=1-q+s^2-X^2,\quad b'=Z/R-r_2.
\]
Here \(Z>0\) as the corner is beyond the first axis. In fact the
second projected normal component cannot vanish, since then the
two spatial vectors would be parallel and their Gram determinant
could not be positive.

Let \(e\) be the lesser of \(.85-J(\sqrt{a/(1+a)})^2\)
and \(2(.85-.448)\). This bounds the sum of the energies on
the two \(H_4\)'s using respectively the singleton price and
the two rank-four and singleton prices. With \(L=(1+e)/(1-e)\),
the hyperbolic cosine to the new corner is less than \(L\)
by (1) of the [projection argument](compact_projection.md).
Projection onto the two new sides gives
\[
        1+\frac{H^2(1-q)+u s^2+2kHs}{\Delta}<L^2.
\]
In particular \(s<L\) and \(b<L/R\).
The three numbers
\[
          b',\qquad sH-ZY-o_2,\qquad s\sqrt a-b_S\sqrt{1+a}
\]
are contacts to actual walls. The last is positive for \(b_S=0\).
The [corner calculation](../../scripts/compact_terminal_side.py)
uses zero, the cosines through label nine and the closed remaining
finite-label interval up to one for \(b_S,b\), plus the bounded
dotted interval for \(b\). It checks all three product tests.
For both singleton intervals the [record](../../results/compact_minor3_20261223.json)
has 47 initial choices surviving the determinant enclosure and
no remaining interval. This is a proof using a side that must
exist in every compact chamber with these data. It assumes no
Coxeter property of the polygon.

## One remaining component of rank one

For ranks \(1,n-1\) in dimension nine or ten, the higher-rank
component costs at least \(.773\), with no restrictions on the
remaining rank. The four checks cover
[\(A_8\)](../../results/compact_wall29_20261223.json),
[\(B_8,D_8,E_8\)](../../results/compact_wall30_20261223.json),
[\(A_9\)](../../results/compact_wall27_20261223.json)
and [\(B_9,D_9\)](../../results/compact_wall28_20261223.json).
Consequently \(E<.85\) requires \(v^2=X_S^2<.077\) on the
singleton. Its opposite is pure. Use the
[common height and reciprocal inequalities](compact_wall_prices.md#a-common-distance-to-the-opposite-singleton)
with \(0<t\le 2v/(1+v^2)<.52\).
On a band \(a\le v\le b\), use the energy cap \(.85-a^2\) on
the higher-rank component and keep the same bounds for \(v,t\)
in every row.

There is a further angle comparison when the singleton is pure.
In the orthogonal polygon on \(S,i\) put \(X=X_i,\ z=\sqrt{1-v^2-X^2}\).
The two parts of the angle at \(p\) have tangents \(v/X,X/v\).
The sum of their two angles at the centre in the
[polygon argument](compact_wall_prices.md#radius-and-polygon-corners)
is \(\arctan(z/(vX))\) by the addition formula. With the two neighbours
included the inequality becomes
\[
  3\arctan\frac{z}{vX}+z\arcsin\frac{\beta}{\sqrt{1-q}}+
  \begin{cases}
   2\arctan\!\left(z\sqrt{(1+k)/(1-k)}\right)&\text{quadrilateral},\\
   4\arctan z&\text{at least five sides}
  \end{cases}
  \le 2\pi .
\]
Here \(k=g/\sqrt{1-q}\) is the contact after projection.
If \(k\ge1\) only the second branch needs testing. To bound
\(X\) from below, use the upper end of the interval for \(v\),
and lower bounds for the two contact terms. The left side
decreases as \(X\) or \(v\) increases. The
[interval test](../../scripts/compact_vertical_prices.py) uses
the same integer angle addition as for two directions in a
component. A change from a strictly negative imaginary part
to a strictly positive one proves that the sum exceeds \(2\pi\).
Both possible numbers of sides must be excluded whenever
the contact interval permits both.

### Preserving one distance in every comparison

For two distinct opposites use \(z_i,z_j\) in the
[wall coordinates](compact_wall_prices.md#covering-the-wall-distances).
Set \(c_i=1-q_i-Q_i>0\) in this paragraph and
\(s_i^2=D_i-c_i z_i^2\). If \(g\) is the actual contact plus
the product of the two unscaled outside spatial parts, then
\[
    s_i s_j=V_i\cdot V_j+g z_i z_j.
\]
In the singleton case the added term is \(\sqrt{Q_i Q_j}\).
With \(z_j\) fixed the right side is \(P+Lz_i\), where
\[
 P=C_{ij}+z_j F_{j,i},\qquad
 L=(1-\rho_j z_j)F_{i,j}
    +z_j\sum_{m\ne j}\beta_{jm}F_{i,m}+g z_j .
\]
The \(F_{i,m}\) are the old normal coefficients of \(F_i\).
Both \(P,L\) are nonnegative. The expression also increases
weakly with \(z_j\) at each actual \(z_i\), by symmetry.
An endpoint \(z_j\) above the admissible range may give a
negative first coefficient in \(L\). For an upper bound it is
safe to replace that coefficient by zero.

First enclose \(g\) using the current two intervals, intersect with
the contact spectrum plus the outside correction and take the hull.
Then the [two directed comparisons](../../scripts/compact_contact_strips.py)
reduce to bounding the nonnegative root in \(z_i\) of
\[
 (s_j^2 c_i+L^2)z_i^2+2PLz_i=s_j^2 D_i-P^2.
\]
For an upper bound take the lower endpoint of \(z_j\), an upper
bound for \(s_j^2\), lower \(c_i,P,L\) and upper \(D_i\).
For a lower bound reverse the choices. Use the comparison in
both orders. If a common opposite is possible, skip the
distinct-wall comparison. Unions of supports over the partners
in one direction and intersections over all other directions
preserve every possible actual choice.

For the [common singleton test](../../scripts/compact_radial_strips.py)
partition the full \(t\) interval into closed subintervals.
For fixed native and outside contacts and a possible contact
\(g_S\) with the singleton opposite, use
\[
          s_i t=z_i(\beta_i+g_S\sqrt{1-t^2}),\qquad
 z_i^2=\frac{D_i t^2}{c_i t^2+(\beta_i+g_S\sqrt{1-t^2})^2}.
\]
Here \(\beta_i\) denotes the contact with the old singleton.
In the first equation the left side increases in \(t\) and
decreases in \(z_i\), and the right side has the reverse
monotonicities. Thus the first equation bounds the possible
subintervals and the second one bounds \(z_i\) on the remaining
ones. In the unbounded contact interval take zero as the lower
bound on \(z_i\). The contact zero is impossible when
\(\beta_i=0\). An actual chamber requires a common subinterval
for every occupied direction. For the least remaining endpoint
\(l\) of the union use \(v\ge J(l)\) when bounding the total.
All subdivisions, contact restrictions and quadratic root
comparisons round outwards over the rationals.

The [direct test for \(A_9\)](../../results/compact_wall31_20261223.json)
uses the entire interval of \(t\). The
[\(D_9\) test](../../results/compact_strips1_20261223.json)
uses the two directed wall comparisons. The checks for
[\(B_9,A_8\)](../../results/compact_radial6_20261223.json),
[\(D_8\)](../../results/compact_radial4_20261223.json)
and [\(B_8,E_8\)](../../results/compact_radial5_20261223.json)
use both interval comparisons. Each begins at zero and covers
\(v\) through the cut \(v^2=.077\). This yields the price
\(.85\) for ranks \(1,n-1\).

## Two reasons to keep the same wall in each moment

The [distance variables](compact_distances.md#distance-variables)
include \(T_i=\tanh L_i,\ W_i=J(T_i)\) and the hyperbolic tangent
\(Z_i\) of the distance from \(p\) to the wall itself. On one
chamber let \(\delta\) be the indicator of distinct opposite
walls at \(i,j\). Write \(K=K_{ij}\) and
\(\rho=\sqrt{(1+K)/2}\). Then
\[
                Z_i+Z_j\le \rho(T_i+T_j)+2(1-\rho)\delta .      \tag{3}
\]
Indeed for a common wall \(sp-v\), \(Z_i=Z_j=Z\) and
\[
    Z(1/T_i+1/T_j)=(v/|v|)\cdot(U_i+U_j)\le 2\rho .
\]
The arithmetic mean of the two positive \(T\)'s dominates their
harmonic mean. For different walls (3) follows from
\(Z_i\le T_i\le1\) and the same at \(j\). A rational upper
bound for \(\rho\) between its exact value and one works in
both arguments.

For \(0\le q<1\), put
\[
  B_q(t)=2(1-q^2)J(t)+4q^3-(1+q^2)^2t .
\]
This is a convex function with minimum zero at \(2q/(1+q^2)\).
One can see convexity by inverting the increasing concave
function \(2w/(1+w^2)\) on \([0,1]\), then differentiating at
\(w=q\). For distinct walls the
[two-direction argument](compact_projection.md#releasing-two-directions)
gives \(T_iT_j\ge K\), since the two projected height ratios
are bounded above by \(T_i,T_j\). Thus if
\(2q/(1+q^2)<r\le\sqrt K\), then
\[
              B_q(T_i)+B_q(T_j)\ge 2 B_q(r)\delta .             \tag{4}
\]
For a common opposite use just nonnegativity. After summation
both (3) and (4) are linear in the existing moments, since
\(J(T_i)=W_i\) before taking expectations. The checker uses
\(q=0,1/4,1/2\) and rounds the nonnegative improvement down.

These constraints detect a specific loss in the earlier model.
Its [sorted rank point](../../results/compact_distance_20261223/n9/marginalsdp/reference.json)
has \(T_i=Z_i=4/5,\ W_i=1/2\) and
\(\delta=3/4\) on every pair of a connected \(B_n\).
In (3) this would require \(8/5\le (8/5)\rho+(3/2)(1-\rho)\)
with \(\rho<1\). Geometrically, equality of edge and wall
distances makes the edge perpendicular to the wall. Two
different directions cannot both be perpendicular to one wall
from the same point. Independently, (4) with \(q=1/2\) fails
on bonds with \(K>16/25\).

## Collecting the comparisons in the LP and SDP

The [face model](compact_face_model.py) retains every row and block
of the [sorted rank model](compact_distance_marginals.md).
Its marked chamber, corner counts and rank events are unchanged.
All 26 original corner potentials remain free. The new price rows
are the following pointwise consequences, integrated over each
event with the indicated ranks. Positions of equal rank are still
counted with multiplicity.

* Use \(.56\) at rank six, \(.773\) at rank \(n-1\), and \(.85\)
  at rank \(n\). Retain the special connected \(A_9\) price.
  Use \(.70\) for \(A_7\) and \(.90\) for connected \(B_{10}\)
  in the type marginals.
* Use \(.402\) for a singleton and rank three and \(.85\) for
  ranks four and five. For two components of ranks \(r,n-r\)
  use \(.85\) when \(r=1\) or 2.
* The same total price holds in ranks \(1,4,4\), \(2,3,4\),
  \(2,4,4\) and \(2,2,5\) by the small-rank arguments above.

In addition, for every old bond of label at least four take
the expectation of (1), summed over occurrences of its component
\(D\). Write \(m\) for the old count, \(e_D\) for its energy
sum, \(a,c\) for the two sums of normalized distances to the walls,
and \(g\) for the sum of contact weights. Using the old ordered
pair energy totals \(V\) gives the block
\[
 \begin{pmatrix}
 e_D+\sum_F V_{FD}-bm & a & c\\
 a &m&-g\\ c&-g&m
 \end{pmatrix}\succeq0.
\]
Here the first term and the pair sum include one whole chamber
energy per marked copy of \(D\), even with repeated types.
There is one such bond in each \(B,F,H\) or pooled dihedral
component and none in the other types. This includes the single
bond of \(B_2\). Use the actual spectrum for the data map and
outward rational bounds for its first moment.

When the diagram is fixed, the old distance vector is
\(B\operatorname{diag}(\sqrt{C_{ii}})X\), by duality. The
entrywise rational inequalities follow by inverse positivity
and \(X_i\ge0\). Require the upper enclosure of each old
normal coordinate to be nonnegative, including in types
with only simple bonds. For the dihedral pool let \(h\in[\cos(\pi/5),1)\)
be the contact weight. Pointwise
\[
   a=\frac{X_1-hX_2}{\sqrt{1-h^2}},\qquad
   X_1-X_2\le a\le X_1
\]
before taking the sum, and likewise for \(c\). The upper bound
uses \(X_2\ge hX_1\). The closed upper endpoint of the contact
interval permits the infinite tail. In the LP use the quadratic
forms of the displayed block in directions \((1,-tu,-tv)\)
for \(t=1,2\) and \((u,v)=(1,0),(0,1),(1,1),(2,1),(1,2)\).
The SDP keeps them and the full blocks. For pairs involving
new walls the calculation used (1) locally before averaging.

In either dimension add the individual, pair and triple prices
on each rank event using disjoint positions. Half the sum of
the three pair prices is another admissible comparison for a
triple. The maximum of these bounds on each event is at least
\(.85\). The rank equations and total mass one therefore give
\(\sum e_D\ge.85\) on the original matrices.
The [registration checker](../../scripts/run_compact_face_model.py)
expands the exact multipliers and tests a matching rational
assignment to the full system. These results concern the
relaxations. The required geometric contradiction would need
the threshold one, and the geometric inputs require independent
source review.
