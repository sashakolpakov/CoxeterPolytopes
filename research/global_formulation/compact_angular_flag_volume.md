# A lower volume bound along complete flags

Use the common interior vector and the [divergence notation](compact_angular_divergence.md)
of a compact hyperbolic Coxeter chamber. The geometric inequality works
in every dimension. For the ordinary LP in dimensions nine and ten and
its control in dimension eight, the [face series](compact_angular_face_series.md)
gives the required volumes in even dimensions. The proposed lower bound
uses the same [ordinary wall moments](compact_angular_transport_moments.md)
as the polygon comparison.

## One divergence at every step

Let \(H(p)=-\langle z,p\rangle\), \(B=\log H\) and
\(\eta_F=-\langle z_F,z_F\rangle/H^2\), using the Lorentz projection of
the one vector \(z\) onto the span of \(F\). On an \(m\)-face \(F\)
we have \(|\nabla_F B|^2=1-\eta_F\) and \(\Delta_F B=m-1+\eta_F\).
For any \(a\ge0\),
\[
 \operatorname{div}_F(H^{-a}\nabla_F B)
       = H^{-a}\big(m-1-a+(a+1)\eta_F\big)\le m H^{-a}.
\]
On each facet \(T\) of \(F\) the unit outward conormal \(\nu_{FT}\)
is constant in the Lorentz space. Put
\(b_{FT}=-\langle z,\nu_{FT}\rangle\). It is positive because
projecting the additional wall normal off the walls retaining \(F\)
adds a nonnegative combination of those normals before normalization.
This follows from inverse positivity and the original wall signs.
The divergence theorem gives
\[
       m\int_F H^{-a}\ \ge\ \sum_{T\prec F} b_{FT}\int_T H^{-a-1}.
\]
Starting at a \(d\)-face with \(a=0\), increase \(a\) by one on
each descent. All multiplying coefficients are positive. Integration
on a point is evaluation, so
\[
 d!\operatorname{vol}_d(F)\ \ge\
 \sum_{p\in\operatorname{Vert}F}
 \ \sum_{F=F_d\succ F_{d-1}\succ\cdots\succ F_0=p}
       \prod_{m=1}^d \frac{b_{F_m F_{m-1}}}{H(p)} .                \tag{1}
\]
The conormals on each flag are orthonormal at \(p\). Their normalized
height components have squared sum \(1-\eta_F(p)\). In particular
the same vertex height occurs throughout (1). For \(d=2\) the two
orders at a corner give exactly \(L_{ij}\) in the
[polygon estimate](compact_angular_planar.md), which also keeps
the smaller first integral \(\int_F(1+\eta_F)\).

## Computing useful coefficients

Keep only flags whose \(d\) released walls all belong to one
irreducible component \(T\) at the vertex. Write \(f_h=-\langle
z,n_h\rangle\) for the heights of the original unit wall normals.
Start at the vertex and traverse a flag in reverse. When \(J\subseteq
T\) remains and \(i\in J\) is deleted, the factor before division
by \(H(p)\) is
\[
   g_{J,i}(f)=\sum_{h\in J}
        \frac{(C_J)_{ih}}{\sqrt{(C_J)_{ii}}}f_h,\qquad
   C_J=(G_{JJ})^{-1}.
\]
Indeed the corresponding unit dual is perpendicular to all the
remaining walls except \(i\) and points out across \(i\). All
exterior components persist and are orthogonal to this calculation.
Inverse positivity gives nonnegative coefficients even when \(J\)
splits.

Initialize \(P_T=1\) and all other \(P_J=0\). Process sets in
decreasing order of size, stopping after \(d\) deletions. For each
\(i\in J\) add
\[
       \frac{P_J g_{J,i}}{|T|-|J|+1}\quad\text{to }P_{J-\{i\}} .
\]
By simplicity every order is a flag. The denominator product is
\(d!\), so \(P_J(f/H(p))\) already includes the divisor in (1).
For each retaining type \(D\) inside \(T\) sum these polynomials
over the final sets \(J\) of type \(D\).

For \(d=2k\) keep the coefficients \(c_{TD,ij}\) of
\((f_i f_j)^k\) for \(i\le j\), counting each monomial once.
For a diagonal coefficient set all but one variable to zero.
For a mixed coefficient set all but two to zero and retain only
exponents at most \(k\) in each variable. This takes at most
\(2^{|T|}\) subsets per pair, without a list of ordered flags.
Rounding the nonnegative coefficients of \(g\) down preserves
every lower bound.

## Convex comparisons and linear prices

Use the common ordinary multiplier \(\gamma=\delta/\sum_p H(p)^2\)
with any overall scaling. Let \(m_T\) count occurrences with weight
\(\gamma\), \(Q_{T,ij}=\gamma\sum f_i f_j/H(p)^2\), and
\(V_d(S)=2\gamma\sum_{F\text{ of type }S}\operatorname{vol}_d(F)/\omega_d\).
When the outside rank \(n-|T|\) is zero or one, the target type
\(S\) is \(D\) with that many additional singletons. Charge it
\[
 \frac{2}{\omega_d}\sum_{i\le j}c_{TD,ij}
    \frac{Q_{T,ij}^k}{m_T^{k-1}} .                              \tag{2}
\]
The sum of all applicable charges is at most \(V_d(S)\) by (1)
and Jensen's inequality on the occurrences. At zero mass take
the contribution to be zero, as all these moments then vanish.
The perspective in (2) is convex. A linear version replaces
each quotient by
\[
           k t^{k-1} Q_{T,ij}-(k-1)t^k m_T,\qquad t\ge0 .
\]
This follows from the tangent to \(x^k\) at \(t\). Any finite
selection of rational \(t\)'s gives LP rows. For rational arithmetic
use lower bounds on the nonnegative prices including
\(2/\omega_{2k}=(2k-1)!!/(2\pi)^k\) **before** taking the tangent.

For arbitrary outside rank use the total \(\sum_S V_d(S)\) and
include (2) for all \(T,D\). More generally put any nonnegative
prices \(\beta_S\) on the target types and use
\(\sum_S\beta_S V_d(S)\). Multiply each charge (2) by the minimum
of \(\beta_{D+A}\) over outside component types \(A\) of the
available rank, where \(+\) combines multisets. For example a
price selecting types containing a specified submultiset is one
whenever \(D\) already contains it. This uses only the component
schema. It also works with the dihedral tags of the face series,
using the minimum over all tags before averaging. In dimensions
\(d=4,6,8,10\) through the ambient dimension, a contributing
\(T\) has rank at least \(d\), so no unbounded dihedral can be
the measured component. For \(d=2\) use the separate polygon
comparison with its dihedral correction.

## A consequence for zero volume mass

For fixed \(T\) of rank at least \(d\), each diagonal coefficient
\(\sum_D c_{TD,ii}\) is strictly positive before rounding.
Delete \(d-1\) leaves other than \(i\), preserving a connected
component containing \(i\), then delete \(i\). Every factor has
a positive coefficient on \(f_i\) by connectedness. Consequently
the exact convex total-volume inequality at zero \(V_d\) forces
all those diagonal moments to vanish. The ordinary pair-square
bounds then kill the off-diagonal moments too. A fixed finite
collection of positive tangent points alone need not force this
conclusion near zero. The flag argument leaves components of rank
below \(d\) uncharged and does not itself exclude positive ordinary
mass in dimension nine or ten.

## Rational implementation

The [row generator](compact_angular_flag_volume.py) keeps the
actual powers up to \(k=\lfloor |T|/2\rfloor\). With
\(x=f_i f_j/H^2\), write \(F_a=\gamma\sum x^a\) on the
occurrences of \(T\), so that \(F_0=m_T\) and \(F_1=Q_{T,ij}\).
For \(i=j\) we have \(x\le 1/C_{ii}\). For \(i\ne j\) the two
diagonal terms and the mixed term in \(f^\top C f\le H^2\)
give \(x\le1/(2\sqrt{C_{ii}C_{jj}}+2C_{ij})\). Here \(C=G_T^{-1}\).
Take an upper enclosure \(u\) of the appropriate bound. Require
\[
 F_a\le uF_{a-1},\qquad
 F_a-2tF_{a-1}+t^2F_{a-2}\ge0,\quad 2\le a\le k .
\]
The second row sums \(x^{a-2}(x-t)^2\). For any one \(t\),
multiplying these rows by \((k-a+1)t^{k-a}\) and adding gives the
tangent in (2). The generator uses \(t=u/j\) for
\(j=1,2,4,8,32,128,1024\). For mixed powers twice the sum is
bounded by the two diagonal sums since
\((f_i^a-f_j^a)^2\ge0\). The higher powers are shared moments.
No rank equalities or assumptions on independence enter.

For a current node set \(J\) and \(i\in J\) let \(w\) be the
nonnegative contacts of \(i\) with \(J-\{i\}\). Define
\(z_i=1,\ z_{-i}=C_{J-\{i\}}w,\ h=1-w^\top z_{-i}\).
The inverse row is \(z/h\) and the unit dual row is
\(z/\sqrt h\). Positive definiteness gives \(h>0\).
Starting with singletons, round the contacts, inverse entries
and \(z\) down to multiples of \(1/G\), \(G=10^{10}\).
This gives an upper bound \(H_*/G^2\) for \(h\). If \(Z/G\)
is the lower vector, the two rows in integer units are bounded
below by
\[
 \left\lfloor ZG^2/H_*\right\rfloor,\qquad
 \left\lfloor\sqrt{(ZG)^2/H_*}\right\rfloor .
\]
All terms are nonnegative. Sum the products of the latter
integers over the deletion orders before dividing by
\(d!\,G^d\). Use an upper bound on \(\pi\) for the volume
normalization. The resulting charges use \(F_k\) directly.

The total charge uses the empty mark. For a fixed multiset
of marks the number of its placements in the remaining part
of \(T\) is a lower bound on its number in the full retaining
type. Count placements with multiplicity on both sides. The
separate comparisons for a single full type keep only terms
with outside rank at most one. Tags on large dihedral factors
are pooled in these comparisons. The control uses the actual
even-dimensional volumes and original chamber wall heights at
two interior centres. For every rank-four irreducible it also
inverts the rational lower-contact Gram on every nonempty
subset and expands the products in all 24 orders, checking the
coefficients used by the recurrence. Independent geometric
review is pending.
