# A planar comparison for marked polygons

This proposed refinement of the [retained polar comparison](compact_angular_retained_polar.md)
uses the original [angular model](compact_angular_model.md) in dimensions
nine and ten and applies to the control in eight. It keeps the same
interior vector \(z\), normalization and columns throughout. The argument
needs only convexity of the polygon and the original vertex Gram data.

## One maximum per marked polygon

At a unit vertex \(v\) write \(I\) for the incident walls with unit
outward normals \(n_i\). Put \(\delta=-z^2,\ H=-z\cdot v,\ f_i=-z\cdot n_i\).
For \(L\subseteq I\) let \(C_L\) be the inverse Gram of those walls,
padded by zeros on the other indices, and \(e_L=f^\top C_L f\), with
\(e_\varnothing=0\). Thus \(H^2=\delta+e_I\). Release an unordered pair
\(i,j\) to obtain a polygon with retaining set \(S=I\setminus\{i,j\}\).
Set
\[
 W=\delta+e_S,\qquad R=H^2-W,\qquad
 k=\frac{(C_I)_{ij}}{\sqrt{(C_I)_{ii}(C_I)_{jj}}}.
\]
The inward edges are negatives of the unit duals, so \(k\) is the cosine
of their angle. Also \(R\ge0\) is the squared length of the projection of
\(z\) onto the tangent plane of the polygon at \(v\).

Mark one connected component \(J\) of \(S\) of type \(T\). For either
\(\lambda=0\) or \(1\) the weight \(w=\lambda\delta+e_J\) is constant
on this marked polygon and \(0<w\le W\). Let \(G^\lambda_{r,T}\) sum
these weights once per marked polygon at rank \(r=n-2\). Repeated
components give separate marks. Use the same common factor divided by
\(\sum_v H_v^2\) on every sum below.

Let \(P'\) be the probability of a maximum at this corner for an
isotropic Gaussian linear functional in the Klein chart at \(z\).
On the tangent plane the pulled back functional has covariance
proportional to \(I_2-uu^\top\), with \(u\) the tangential projection
of \(z/H\), by the [chart derivative](compact_angular_retained_polar.md#a-cap-estimate).
Thus a standard planar Gaussian has its axial coordinate multiplied by
\(\sqrt{x}\), where \(x=1-\|u\|^2=W/H^2\). At angle \(\phi\) to this axis
the resulting density relative to uniform direction is
\(\sqrt{x}/(\cos^2\phi+x\sin^2\phi)\). Any axis works when \(x=1\).

The maximizing cone and its negative have combined probability \(2P'\).
Each is an arc of half-width \(\psi=(\pi-\arccos k)/2\). The density is
least near the two poles, so the two axial arcs of this width minimize
the integral among sets of this total length. Their preimages have
half-width \(\arctan(\sqrt{x}\tan\psi)\). Since \(x\ge(1+R/w)^{-1}\),
for any \(0<\tau\le\tan\psi=\sqrt{(1+k)/(1-k)}\) we obtain
\[
 2P'\ge F_\tau(R/w),\qquad
 F_\tau(s)=\frac2\pi\arctan\frac{\tau}{\sqrt{1+s}} .
\]
Here \(b=-F_\tau'(s)=\tau/[\pi\sqrt{1+s}(1+s+\tau^2)]\) decreases
on \(s\ge0\), proving convexity. At any such \(s\) take \(a=F_\tau(s)+sb\).
Tangency gives \(2P'w\ge aw-bR\). Almost surely the functional has
exactly one maximum on each polygon. Consequently
\[
 2G^\lambda_{r,T}\ \ge\
 \sum_{\text{marked corner incidences}} (a w-bR).                 \tag{1}
\]

## Summing the right side on existing columns

Fix the vertex component count \(c\) and the original component \(D\)
containing \(J\). Suppress \(c\) in subscripts. Write \(m=n-|D|\) and
\(N_D(J)=\lambda d_D+\sum_D e_J\), summing over occurrences of \(D\)
with the indicated node indices. Use
\[
 Q_{DU}=\mathtt{charge}_{D,U},\qquad
 P_{DU}=\mathtt{ordinary\_pair}_{D,U},\qquad
 A_{UD}=\mathtt{retained\_forward}_{U,D}.
\]
These sum \(e_D,\delta,\sum_{i\in U}X_i^2\), respectively, over ordered
pairs of distinct occurrences \(D,U\), where
\(X_i^2=e_I-e_{I\setminus\{i\}}\) by orthogonal projection.
Use the [shared ordinary key](compact_angular_census.md#counting-the-components)
for \(P_{DU}=P_{UD}\) and the [first occurrence](compact_angular_retentions.md#two-observations-on-each-ordered-pair)
for the axes in \(A_{UD}\). Equal types still count both orders.
Sum over all supported partners \(U\). Then
\[
 d_D=\mathtt{copies}_D-\mathtt{energy}_D-\sum_U Q_{UD}
\]
is the sum of \(\delta\) over occurrences of \(D\).

**Both releases in \(D\).** For each unordered pair \(i,j\) in \(D\)
and every component \(J\) of type \(T\) left in \(L=D\setminus\{i,j\}\),
include
\[
 a N_D(J)-b\sum_D f^\top(C_D-C_L)f .
\]
Use \(k\) from \(C_D\). Evaluate the quadratic forms on the original
wall products, doubling off-diagonal entries. A rank-two \(D\) leaves
no mark here.

**One release outside \(D\).** For each \(i\in D\) and each component
\(J\) of type \(T\) in \(D\setminus\{i\}\), use one tangent with
\(0<\tau\le1\) for all \(m\) outside choices. The two releases lie in
orthogonal components, so \(k=0\) and \(R=X_i^2+X_j^2\). Include
\[
 m a N_D(J)-b\left(m\,\mathtt{axis}_{D,i}+\sum_U A_{UD}\right).
\]
For a pooled dihedral \(D\), the surviving singleton energy sums to
\(\mathtt{energy}_D-\mathtt{axis}_{D,i}\) at every actual label.

**Both releases outside \(D\).** Here \(J=D\) must have type \(T\)
after pooling. For \(m\ge2\) choose common prices \(a_0,b_0\) at
\(0<\tau\le1\) for pairs in distinct outside components, fixed for \(n,c,D\)
in this row. For pairs within one outside component \(U\) choose
\(a_{ij},b_{ij}\) using its own dual cosines. Include
\[
 \binom m2 a_0 N_D(D)
 +\sum_U\left[
 \left(\sum_{i<j\in U}a_{ij}-\binom{|U|}2a_0\right)
 (Q_{DU}+\lambda P_{DU})
 -b_0(m-|U|)A_{UD}-\ell_U Q_{UD}\right].                       \tag{2}
\]
The first term prices all outside pairs. The correction replaces that
price precisely on pairs internal to \(U\). Each axis in \(U\) has
\(m-|U|\) partners outside both \(D\) and \(U\). This counts each of
the two squared axes of a cross pair once.

For the internal loss in (2) take
\[
 \ell_U\ \ge\
 \max_{h,l\in U}
 \frac{\big[\sum_{i<j\in U} b_{ij}
 (C_U-C_{U\setminus\{i,j\}})\big]_{hl}}{(C_U)_{hl}} .
\]
The inverse of a connected spherical Gram is strictly positive by
the geometric series for the inverse of \(I-B\), \(B\ge0\) irreducible
of spectral radius below one. Restricting the series to walks within
a subset shows the padded inverse differences are entrywise nonnegative.
Since \(f\ge0\), this bounds the internal sum of \(b_{ij}R\) by
\(\ell_U e_U\). A singleton has \(\ell_U=0\). For the entire dihedral
pool of labels at least five the one pair has \(k\ge\cos(\pi/5)\)
and \(R=e_U\), so use the corresponding lower angle parameter and
\(\ell_U=b_{12}\). A label-five pair within \(H_3,H_4\) uses its
actual induced Gram for its energy.

Every marked corner determines a unique supplying occurrence \(D\)
and exactly one of these three cases. This proves coverage without
any restriction on the other components or the polygon size.

## Rational enclosures

Use the [existing face capacity](compact_angular_retained_polar.md#existing-columns)
with its ordinary face counts multiplied by \(\lambda\). The diagonal
orbit and corrected bond term there cover the full dihedral pool.
Round this capacity upward and the energy in \(N_D(J)\) downward.
Use upper bounds on inverse differences and positive lower denominators
in the loss ratio. The simpler \(\ell_U=\sum_{i<j} b_{ij}\) always works
since \(R\le e_U\) for internal releases.

The [generator](compact_angular_polygon_polar.py) takes
\(s\in\{0,1/16,1/4,1,4\}\). For a lower bound \(k_0\) on \(k\)
round \(\sqrt{(1+k_0)/((1-k_0)(1+s))}\) down to a multiple
\(u\) of \(10^{-12}\). For this tangent fix \(\tau=u\sqrt{1+s}\).
Then \(F_\tau(s)=2\arctan(u)/\pi\) and
\(\pi b=u/((1+s)(1+u^2))\). With the certified enclosures of
\(\pi\) and arctangent in the [angular calculation](compact_angular_dual.md),
use \(a=\underline F_\tau(s)+s\underline b\) rounded down and use
\(\overline b\) for the loss. Form the signed correction in (2) exactly
with the **same** rounded \(a_0\) as the first term. This preserves
the cancellation on each internal pair even when the correction is
negative. All these choices weaken (1) in the valid direction.
