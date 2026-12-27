# Polygon strips from heavy Coxeter sections

**Proposed comparison awaiting review.** Work in one compact hyperbolic
Coxeter chamber of dimension \(n=9,10\), or \(n=8\) for control.
Keep the one interior vector \(z\), its heights \(H(x)=-z\cdot x\)
and the common scale of the [angular model](compact_angular_model.md).
For each polygon \(Y\) put \(W_Y=-z_Y^2\), projecting onto its Lorentz
span. We compare the number and height of certain incidences to
three polygon integrals
\[
 \int_Y 1,\qquad \int_Y H^2,\qquad \int_Y(H^2-W_Y).
\]
Suppress the area element. The last two comparisons can charge
positive height mass even in the limit of zero ordinary mass.

At a vertex \(p\) select every occurrence \(T\) of one of the
following components. For a node \(i\) of \(T\) put
\(a_i=(G_T^{-1})_{ii}\), with unit outward wall normals, and
\(X_i=H(U_i)>0\) for the outward unit dual. Write
\(\phi=(1+\sqrt5)/2\). Choose radii \(R_i\) as follows.

| Component \(T\) | Node \(i\) | \(C_i=\cosh R_i\) |
|---|---|---:|
| \(I_2(m),\ m\ge6\) | either | \(8/7\) |
| \(H_4\) | any | \(\phi\) |
| \(F_4\) | interior | \(\phi\) |
| \(F_4\) | terminal | \(\sqrt{3/2}\) |

The first row charges the heavy retaining pair itself. The last
three charge the two extra nodes that give the exceptional
attachments to a heavy pair, counting the full component once
per occurrence. These components have no connected spherical
extension. In particular each persists along every edge through
\(p\) that releases a node \(j\notin T\).

## One strip along a whole side

Let \(E\) be an edge retaining a component \(T\) in the table.
Drop \(i\in T\) from its retaining walls to obtain the polygon \(Y\).
One mark on \(Y\) consists of this side \(E\) and its released node
\(i\). The node is the additional wall defining \(E\) in \(Y\), so
determines the component unambiguously. Both endpoint angles in
\(Y\) are right, since at either end the other released wall is
orthogonal to \(T\). Thus \(Y\) has at least four sides.

For \(y\in E\) the entire strip
\[
           x=y\cosh t-U_i\sinh t,\qquad 0<t<R_i
\]
lies inside \(Y\). The direction \(-U_i\) is perpendicular to all
walls of \(E\) except \(i\), and points into that wall. For all
other original walls use the
[normal distance argument](compact_angular_normal_tubes.md#uniform-distance-from-other-walls).
If an outside unit normal \(h\) has no contact with \(T\), its
inequality persists. Otherwise let \(u_k=-h\cdot n_k\) for \(k\in T\)
and \(b=u^\top G_T^{-1}u\). We need \(b\ge C_i^2\), since then
\(-y\cdot h\ge\sqrt{b-1}\) and \(-U_i\cdot h\le\sqrt b\).
The cited proof gives \(b\ge\phi^2\) for both rank-four types.
For a pair of label \(m\) use \(a_i=\csc^2(\pi/m)\) and
\(b\ge a_i/4\). At \(m=6\) a sole simple contact is affine,
so \(b\ge2\). For \(m\ge7\) use \(\sin(\pi/7)<7/16\), for instance
by the degree-five upper Taylor polynomial at \(22/49\) and
monotonicity of sine. This gives \(b\ge(8/7)^2\).

## Multiplicity and the old exceptional sectors

At any point of one polygon there are at most **two** of these
open strips. Moreover all the
[exceptional corner sectors](compact_angular_sector_variance.md#a-second-packing-including-triangles)
on the polygon are disjoint from the strips, with the original
sector cosines \(\phi\) for \(H_4,F_4\) and \(\sqrt2\) for \(E_8\).
Those sectors are pairwise interior-disjoint by the cited argument.
We prove both new assertions.

First consider two distinct physical wall sets with a common node,
one giving a strip and the other a strip or a corner sector.
The face on each wall set contains the base of its strip or
the vertex of its sector. For two exceptional sets of ranks four
or eight their separation follows from the
[shared-node estimate](compact_angular_normal_tubes.md#why-the-sectors-do-not-intersect).
The same wall set cannot occur twice, since one strip releases
one node and a sector releases two from that set at the fixed
polygon. For two dihedral sets with a shared node, write
\(\alpha,\beta\) for their angles. At a point on the first face
the distance to the second has squared hyperbolic sine at least
\[
         \csc^2\beta\,(\cos^2\beta\,\csc^2\alpha-1)
            =\cot^2\alpha\cot^2\beta-1 .
\]
Indeed use the contact of the second unshared wall with the
common node in the estimate on \(b\), then project off the
second pair. Its distance cosine is therefore at least three.
For a dihedral of angle \(\alpha\) sharing a node with an
exceptional set, use the latter's inverse diagonal at least four.
The same proof starting at the exceptional face gives squared
distance sine at least
\(\csc^2\alpha(4\cos^2\alpha-1)\ge8\).
In both cases this suffices because
\(\cosh(\operatorname{arcosh}(8/7)+\operatorname{arcosh}\phi)<3\).

Now consider disjoint physical sets. On projecting off the walls
of \(Y\), the side wall \(i\) has projected length \(1/\sqrt{a_i}\).
Two different strip walls \(i,j\) have projected unit product
\(\sqrt{a_i a_j}\,n_i\cdot n_j\), since their retained parts are
disjoint full components of the retaining diagram. The radii satisfy
\[
                   2C_i^2-1\ \le\ a_i/2 .
\]
For the dihedral this uses \(a_i\ge4\), for \(H_4\) the minimum
\(4\phi^2\), and for \(F_4\) the diagonals \(4,12,12,4\).
By Cauchy on \((\cosh R_i,\sinh R_i)\) and its counterpart at \(j\),
\(\cosh(R_i+R_j)\le\sqrt{a_i a_j}/2\).
Thus any nonzero original contact separates the two supporting
lines by at least the sum of the radii. Strips that overlap must
have mutually perpendicular supporting lines. Three such lines
are impossible in a Lorentz space of signature \((2,1)\).

For the remaining case let the other set \(V\) give a corner sector
at \(p\) of radius \(R\). All the incident normals at \(p\) outside
\(V\) are retained on \(Y\). Among these only the nodes in
\(T-\{i\}\) can touch \(i\). They contribute \(1-1/a_i\) to the
inverse Gram form of the contacts of \(i\) at \(p\). Since the
whole form equals \(1+(p\cdot n_i)^2\), the contact with \(V\)
is nonzero. Its contribution is at least \(\cosh^2 R\) by the
normal distance argument. The distance \(D\) from \(p\) to the
strip's supporting line therefore satisfies
\[
        \cosh^2 D=1+a_i(p\cdot n_i)^2\ge a_i\cosh^2 R .
\]
For the tabulated radii \(\exp R_i\le\sqrt{a_i}\). This follows
also from \((\cosh R_i+\sinh R_i)^2\le2(2C_i^2-1)\).
Hence \(D\ge R_i+R\), as desired.

## Quantities available at every vertex

Put \(d=n-|T|\), \(t_j=\tanh L_j\) with \(L_j\) the full length
of the edge releasing \(j\). Define
\[
 b_T=\begin{cases}
       (n-2)/2-2(|T|-2)/3,& n=9,10,\\
       n/2-2|T|/3,& n=8 .
     \end{cases}
\]
Then at each vertex carrying \(T\)
\[
       \sum_{j\notin T} t_j\ge b_T,\qquad
       \sum_{j\notin T} L_j\ge l_T=d\operatorname{atanh}(b_T/d).
                                                               \tag{1}
\]
Indeed delete the heavy pair of \(T\) when \(n\ge9\). The result
is a [Coxeter section](compact_angular_descent.md#passing-to-the-marked-faces)
of dimension \(n-2\ge7\). Its incident edges are precisely the
remaining original edges. The [clipped mean](compact_angular_mean.md)
charges at least \((n-2)/2\), of which the other \(|T|-2\) directions
can take at most \(2/3\) each. In the control apply the mean only
on the whole chamber. Jensen gives the second estimate.

Let \(s_i=\sinh R_i\), \(q_i=\exp(-R_i)=C_i-s_i\), and
\[
       K_i=(1-q_i)/2+(1-q_i^3)/6,\qquad
       A_i=s_i+s_i^3/3,\quad B_i=(C_i^3-1)/3,\quad D_i=s_i^3/3.
\]
Here \(K_i\) integrates \(e^{-2t}\cosh t\) on \([0,R_i]\).
The three other constants integrate \(\cosh^2 t,\cosh t\sinh t\)
and \(\sinh^2 t\), respectively, with density \(\cosh t\).
For each node choose \(0\le h_i\le A_i-B_i^2/D_i\) and put
\(k_i=D_i-B_i^2/(A_i-h_i)\ge0\). The interval has positive
length by strict Cauchy.

The following table gives lower payments per vertex occurrence
of \(T\), summed over \(i\in T\). Each includes the factor one
half for counting each edge at its two ends. It does not yet
divide for overlapping strips.

| Polygon density \(f\) | Strip payment \(P_f(p,T)\) |
|---|---|
| \(1\) | \(\frac12 l_T\sum_i s_i\) |
| \(H^2\) | \(\frac12 b_T H_p^2\sum_i K_i\) |
| \(H^2-W_Y\) | \(\frac12 \sum_i (l_T h_i X_i^2+b_T k_i H_p^2)\) |

To verify them the strip area element is \(\cosh t\,dt\,ds_E\)
by orthogonality. On its base
\[
 \int_E H^2\,ds_E
  =\tfrac12\tanh L_j(H_p^2+H_{p'}^2)
     +\tfrac12 W_E(L_j-\tanh L_j) ,
\]
where \(p,p'\) are the endpoints and \(W_E\) is the squared
height of the projection onto the edge. This follows by integrating
\(W_E\cosh^2 u\) in signed distance from the foot. The last term
is nonnegative. In the strip \(H(x)=H(y)\cosh t-X_i\sinh t\)
and \(W_Y=W_E-X_i^2\), so \(H(x)\ge e^{-t}H(y)\). Moreover
\[
 H(x)^2-W_Y
     =H(y)^2-W_E+(X_i\cosh t-H(y)\sinh t)^2.
\]
Discard the nonnegative first difference. Integrating the square
gives at least \(h_i X_i^2+k_i H(y)^2\) by completing the square.
Summing over edges and using (1) gives all three payments.

## Linear rows

For any of the three densities let \(Q_f\) be the sum of the
corresponding lower payments on the old exceptional sectors.
Use every corner with both released nodes in one component
\(H_4,F_4,E_8\). At angle \(\theta\) and sector radius \(R\)
the following choices suffice.

* For unit density take \(\theta(\cosh R-1)\).
* For \(H^2\) take
  \(\theta H_p^2[(1-e^{-R})/2-(1-e^{-3R})/6]\), by the same
  estimate \(H(x)\ge e^{-t}H_p\) with area density \(\sinh t\).
* For \(H^2-W_Y\) take either of the
  [variance prices](compact_angular_sector_variance.md#bounds-retaining-the-heights)
  with the factor \(1/(2\pi)\) removed. Zero is also valid.

We obtain the simultaneous comparison
\[
 \boxed{\displaystyle
       \sum_Y\int_Y f \ \ge\
            Q_f+\tfrac12\sum_p\sum_T P_f(p,T) .}               \tag{2}
\]
The factor \(1/2\) here pays for possible overlap of two strips.
There is no loss on the old sectors. With \(Q_f=0\) one can
omit all triangles on the left. For the strip term one can use
any subfamily of the node choices in the table, with the sums
over \(i\) restricted accordingly.

The unit-density form has a sharper version on the
[ordinary volume columns](compact_angular_divergence.md#normalization-and-linear-rows).
For a chosen family of strip nodes let \(N\) be the multiset of
components retaining \(Y\), including singletons. A possible strip
requires the component multiset of \(T-i\) as a submultiset of
\(N\). Put \(c(N)=0\) if none fits, \(2\) if two fit disjointly,
and \(1\) otherwise, allowing the same list twice. Indeed two
overlapping strips have disjoint physical wall sets by separation.
Thus
\[
             \sum_Y c(N)\operatorname{area}(Y)
                      \ \ge\ \sum_{p,T}P_1(p,T).               \tag{3}
\]
For example, keeping only the terminal release opposite the five
in \(H_4\) gives \(c(N)=\min(2,N_{H_3})\). The resulting right
side is \(\sqrt\phi\,l_{H_4}/2\) times the number of vertex
occurrences of \(H_4\). Likewise for both \(F_4\) terminals use
\(\min(2,N_{B_3})\) and price \(l_{F_4}/\sqrt2\).
For all dihedral marks use \(\min(2,N_{A_1})\) and price
\(\sqrt{15}\,l_{I_2}/7\). These equations charge occurrences
with multiplicity even when a vertex has two of the same type.
One may instead group by the number of retaining components,
maximizing \(c(N)\) at that number. This last version works for
either height density as well.

For clarity on the normalization, use the common multiplier of
the angular LP, also multiplying the ordinary rows by
\(\delta=-z^2\). The ordinary left side uses \(2\pi\) times the
normalized polygon volume, with the indicated type multipliers.
The right side uses the [ordinary face series](compact_angular_face_series.md)
for vertex occurrences. Sum both tags of each label at least
six. No tagged label occurs inside either rank-four component.
All angular costs in \(Q_f\) use just single components, with
their fixed pair angles and the usual height forms.

For the other two left sides use the
[polygon flux identity](compact_angular_polygon_flux.md#a-third-moment-on-the-boundary-circle).
With \(L_p\) its unnormalized corner flux, and
\(Z=\sum_Y W_Y\operatorname{area}(Y)\) on the chosen polygon class,
the two integrals summed over the class are respectively
\[
                (\sum L_p+ Z)/3,\qquad (\sum L_p-2 Z)/3 .
\]
Use the upper flux and the upper or lower enclosure of \(Z\) according
to its sign. The latter is \(2\pi\) times the sum of
\(W_Y(\beta_p-\tau_p)\), with exterior fraction \(\beta_p\) and
turn fraction \(\tau_p\) in the size measurements. The classes
needed here use just polygon size and number of retaining components.
On the right use the existing sums of \(H_p^2,X_i^2\) on \(H_4,F_4\).

### The angular pool beginning at five

The height measurements combine \(I_2(5)\) with the larger labels.
For a pooled occurrence put \(e=f_T^\top G_T^{-1}f_T\) and
\(x=X_1^2+X_2^2\). Then
\[
        B=(100x-181e)/19
        \ \le\ \mathbf1_{m\ge6}\,e
        \ \le\ \mathbf1_{m\ge6}\,H_p^2 .
\]
Indeed \(x=2e-f_1^2-f_2^2\le(1+\cos(\pi/m))e\) by the largest
inverse eigenvalue. At five the cosine is below \(81/100\).
Also \(x\ge e\) by inverse positivity and the explicit inverse
on a pair. Hence for both equal node prices one may replace
\(\mathbf1_{m\ge6}x\) and \(\mathbf1_{m\ge6}H_p^2\) by \(B\),
or omit the pooled charge. Use separate inequalities for those
choices, permitting the stronger one at each component count.
Round the nonnegative prices down **before** making the
substitution, since the surrogate \(B\) may have either sign.
For instance \(\operatorname{atanh}(u)\) can be rounded down by
truncating its positive odd series. These rows do not require a
new dihedral split, an upper cutoff or an independent center.

## A shorter strip when the far endpoint can have an attachment

We now include \(T=B_r\) for \(r\ge2\), \(I_2(5)\) and \(H_3\).
Together with the whole-side construction this covers every
component with a heavy bond and an exterior direction. In particular
the whole angular pool beginning at five can be charged directly.
It suffices that \(T\) is a whole component at the starting vertex
\(p\). It is then a component of the edge diagram on releasing
\(j\notin T\), even if it ceases to be a whole component at the
other endpoint \(p'\).

Use \(\rho=\operatorname{atanh}(1/13)\) on the first half of
the side \(E\), measured from \(p\). If both endpoints qualify,
the two halves have disjoint interiors in the strip coordinates.
For larger dihedral labels it is a subset of the previous strip.
Unlike the whole-side case, triangles must be included.

### Two gaps in squared contacts

For a spherical set \(D\) of \(k\) nodes let \(b=u^\top G_D^{-1}u\)
for the contacts of an outside wall. Then
\[
 \begin{aligned}
 b>1/4&\implies b\ge1/3,\\
 b>1/2&\implies b\ge7/12,\\
 b<1/2&\implies b\le k/(2(k+1)).
 \end{aligned}                                                \tag{4}
\]
These follow by induction from the empty diagram. Every positive
contact is at least \(1/2\). With at least two contacts the cost
is at least \(1/2\). To exceed it, either there are more than two,
a contact is at least \(1/\sqrt2\), or one contacted node is
nonisolated. In the last case its diagonal is at least \(4/3\),
giving the lower bound \(1/4+1/3\). For a sole contact at least
\(1/\sqrt2\) equality at \(1/2\) is possible, but a larger label
or a nonisolated node gives at least \(7/12\).
For a sole simple contact at \(i\) write
\(b=1/(4(1-b'))\) with \(b'\) the corresponding cost of \(i\)
on \(D-i\). Any positive \(b'\) is at least \(1/4\). The
comparison of \(b\) with \(1/2\) has the same sign as that of
\(b'\) with \(1/2\). The other two assertions now follow by
substitution of the inductive bounds.

Let \(T\) be one of the added types and let \(h\) touch \(T\).
On a spherical set \(D\) containing \(T\) as a component the
contact cost splits as \(b=b_T'+b_{D-T}'\). For the first cost
the only possibilities below \(5/4\) are
\[
              1/2,\qquad (5+\sqrt5)/10,\qquad
              3/4,\qquad (5+\sqrt5)/8 .
\]
Indeed, on \(B_r\) numbered toward the double bond, the inverse
diagonals are \(2i\) for \(i<r\), and \(r\) at the last node,
by eliminating the path from both ends. On \(I_2(5)\) both are
\(4(5+\sqrt5)/10\). On \(H_3\) in path order from the five
they are \(3\phi^2,4\phi^2,4-\phi^{-2}\) by cofactors.
A simple contact costs the diagonal divided by four. Cost
one on \(T\) alone is excluded by a singular positive semidefinite
Gram. The only way two positive contacts could cost less than
\(5/4\) by the diagonals alone is on \(B_2\), where the mixed
term raises the cost to at least \(1+1/\sqrt2\). A single
contact of label at least four costs at least \(5/4\) except
for the excluded equality at one.
Consequently
\[
      b>1\implies b-1\ge1/18,\qquad
      b<1,\ |D-T|\le7\implies 1-b\ge1/40 .                    \tag{5}
\]
At cost \(1/2\) the gaps follow from (4) on \(D-T\) since \(|D-T|\le7\)
in the second one. At \((5+\sqrt5)/10\) the remaining cost is
either at least \(1/3\) or at most \(1/4\). At \(3/4\)
the alternatives are at least \(1/3\) or zero. At
\((5+\sqrt5)/8\) they are at least \(1/4\) or zero.
Equality \(b=1\) is impossible by compactness,
since adjoining \(h\) would give a positive semidefinite
singular Gram.

### Every wall along the half-strip

For an original wall \(h\) outside the edge diagram consider its
cost \(b\) on the \(n-1\) retaining walls of \(E\). Only walls
touching \(T\) need consideration. If \(b>1\), the normal
distance argument with the entire edge diagram gives
\(-y\cdot h\ge\sqrt{b-1}\) for \(y\in E\) and
\(-U_i\cdot h\le\sqrt b\). This suffices since
\((b-1)/b\ge1/19\).

Otherwise the enlarged diagram is spherical, so \(h\) meets
the edge. Since \(T\) is a whole component at \(p\), this
additional wall gives \(p'\). Its projection onto the edge
line has squared length \(\ell^2=1-b\ge1/40\). Hence
\(-y\cdot h=\ell\sinh d(p',y)\). At \(p\), use instead the
cost on the whole vertex diagram. It equals \(1+(p\cdot h)^2\)
and \(p\) misses \(h\), so \((-p\cdot h)^2\ge1/18\).
For every \(y\) on the first half,
\[
 (-y\cdot h)^2\ge\ell^2\sinh^2(L_j/2)
       \ge\frac{1/18}{2(1+\sqrt{1+1/(18\ell^2)})}
       >1/169 .
\]
Here \(-U_i\cdot h\le\sqrt b<1\). Thus the entire indicated
half-strip is inside \(Y\) in this case too.

### Overlap with the earlier regions

Two nonadjacent marked sides cannot have overlapping strips.
Indeed the additional wall of either side touches the retained
component of the other. Otherwise their projected normals would
be orthogonal, which [forces adjacency](compact_angular_sector_variance.md#the-original-walls-and-the-polygon).
On two short strips the squared distance sine between their
bases is at least \(1/18>\sinh^2(2\rho)\) by (5), since the
opposite side wall misses the edge. For a whole strip of radius
\(R\) and a half-strip on side wall \(i\), the distance sine
is at least \(\sqrt{a_i}\sinh R\). Indeed the whole-strip
estimate gives height at least \(\sinh R\) on \(i\), and the
projected side normal has length \(1/\sqrt{a_i}\). Now
\(a_i\ge2\) and \(\coth R\le8/\sqrt{15}\), so this exceeds
\(\sinh(R+\rho)\). The case of two whole strips was proved
above. Thus overlapping strips lie on pairwise adjacent sides.
Even a triangle has at most two marked sides as each must
have a right endpoint.

For (3) we also need that overlapping strips use disjoint wall
sets. Suppose the components of two adjacent sides have a common
node. Their union lies in one spherical component at the common
vertex. Each contains a heavy bond, necessarily the same bond.
The two different side walls must both lie outside this bond.
Deleting either leaves the other connected to the bond. In a
spherical component with a terminal heavy bond this is impossible
by the path order. Thus the common component is \(F_4\) and
the side walls are its two terminals. Both strips must start
at the opposite ends of their sides since the common vertex
extends both \(B_3\)'s. Both lengths are at least
\(R=\operatorname{arcosh}\phi\) by the old sector inclusion at
this vertex. The angle there is \(\pi/4\) by the inverse entry
\(2\sqrt2\) and the two diagonals four. For two base points
at distances at least \(R/2\) from this vertex, the cosine
law bounds the distance cosine below by
\(1+(1-1/\sqrt2)(\phi-1)/2>\cosh(2\rho)\). Thus these strips
do not overlap.

For an exceptional sector on a disjoint wall set the earlier
argument works since \(e^\rho<\sqrt2\). If the two sets
intersect and the side wall \(i\) is outside the sector
component \(V\), it touches \(V\). Indeed \(T-i\) consists
of whole components of the polygon diagram, and \(i\) is
adjacent to each, while \(V\) contains every such component
it meets. At the sector vertex the height on \(i\) is at
least the hyperbolic sine of the sector radius by the
normal distance argument. As above, multiplying by
\(\sqrt{a_i}\) suffices for separation.

If \(i\) belongs to \(V\), it is one of the two released nodes
of that sector. The vertex lies on \(E\) and \(V\) contains
the whole of \(T\), by connectedness. It must be \(p'\)
since \(T\) was a full component at \(p\). The length of \(E\) is
at least the original sector radius \(R\), by the sector
inclusion along that boundary direction. Every point of the
half-strip is at distance at least \(L_j/2\) from \(p'\), by
orthogonal projection to the side. Thus in this joint use
reduce the radius of any sector releasing at most one heavy
endpoint in \(H_4,F_4\) to \(R/2\). A sector releasing both
heavy endpoints has neither one retained, so cannot contain
the bond of a side mark. \(E_8\) has no such pair. No other
reduction is needed.

### Extra payments without a label split

For the added types with \(d>0\), replace \(b_T\) by its positive
part before defining \(l_T\). When \(d=0\) take both to be zero.
Use the table of payments at \(R_i=\rho\) for these components,
replacing \(b_T/2\) by \(2b_T/5\) in both height terms.
All terms with \(l_T/2\) stay unchanged because the base
length is exactly \(L_j/2\). For the height payment integrate
from its own endpoint only. Along the side
\[
 \int_{E/2} H^2\,ds_E\ \ge\
     \tfrac12(1-e^{-L_j})H_p^2\ \ge\ \tfrac25\tanh L_j\,H_p^2 .
\]
The last step follows from
\((1+x^2)/(1+x)\ge4/5\) for \(x=e^{-L_j}\).
The two estimates (1) remain true since each heavy pair
still retains a Coxeter section.

Use these half-strip rates on all \(B_r,H_3\) and the pooled
\(I_2\) populations to charge their copies and axis sums directly.
Use the full strip rates on \(F_4,H_4\). For the unit density,
the two ordinary tags for labels at least six allow their
previous larger rate. In the height comparisons one may also
add the nonnegative increase at those labels by using the
surrogate \(B\) only on the difference of prices. Use \(h_i=0\)
for this purpose. Then \(k_i\) increases with the radius since
it minimizes the integral of
\((u\cosh t-\sinh t)^2\cosh t\) over constant \(u\).
All radii in the sector payments must follow the rule just
given, and all polygon sizes are included. In (3) use the
same component lists of \(T-i\).

Even when \(b_T=0\) there is an alternative on the two
height rows. In the term with \(b_T H_p^2\) substitute
\(\sum_{j\notin T}X_j^2\), since the foot on each edge
lies in its segment and \(X_j/H_p\le\tanh L_j\). This sum is
the [ordered forward measurement](compact_angular_retentions.md#two-observations-on-each-ordered-pair)
on every component outside \(T\) with \(T\) second, including
distinct occurrences of the same type. This substitution can
be chosen separately by component type and count at the
starting vertex of a half-strip.

The comparison has no exterior direction to charge at a
one-component vertex. It gives no dimension exclusion by itself.
No implementation, control execution, LP certificate or change
of reviewed bound is claimed.
