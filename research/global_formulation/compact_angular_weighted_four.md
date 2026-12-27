# Four-face volumes measured from the common center

This [proposed comparison](compact_angular_weighted_four.py) applies to every
compact hyperbolic Coxeter chamber in dimension nine or ten, with the same
construction in dimension eight for the example check. All original
measurements, constraints and 26 free feature prices remain. The comparison
requires no new variables and awaits independent review.

Take the one interior vector \(z\) pointing to the incenter and write
\(\delta=-z^2\), \(H(x)=-z\cdot x\) for a unit hyperbolic point \(x\).
Use the same denominator \(\sum_p H(p)^2\) over vertices throughout.
We omit it and the common scale factor. Zero scaling satisfies all the
homogeneous comparisons. For a face \(F\) with retaining set \(S\) write
\[
 W_F=-z_F^2=\delta+f_S^\top G_S^{-1}f_S,\qquad
 \eta_F(x)=W_F/H(x)^2,\qquad f_i=-z\cdot n_i ,
\]
where \(G_S\) is the Gram matrix of the unit outward wall normals and
\(z_F\) is the projection onto the span of \(F\). In particular
\(W_p=H(p)^2\). Thus summing the vertex weights always gives the full
normalized mass, even when the sum of the constant weights \(\delta\)
is small. The projection of \(z\) lies strictly inside every face after
normalization. Indeed subtracting its components in the normal space
adds a nonnegative combination of the retaining normals by inverse
positivity. Every other original wall product remains strictly negative.

Let \(V_F,E_F,J_F\) denote integrals of \(1,\eta_F,\eta_F^2\) multiplied
by \(2/\omega_d\), where \(\omega_d\) is the area of the unit \(d\)-sphere
and \(d=\dim F\). The parent [radial rows](compact_angular_radial_flux.md)
aggregate these integrals times \(\delta\) by the retaining type. Put
\(\widetilde V_4=\sum_{\dim F=4} W_F V_F\). The same weights on incidence
numbers give \(C_j=\sum_{\dim F=4} W_F f_j(F)\). These are exactly
[the walk counts](compact_angular_near_walls.md) in `near.count(n,4,j)`.
A walk supported on a face of dimension \(m\) contributes once per chain
from a \(j\)-face to an intermediate four-face, hence with multiplicity
\(\binom{m-j}{4-j}\) per \(j\)-face by simplicity. The empty walk has
weight \(\delta\).

## An exact identity

For a polygon \(G\) in a four-face \(F\), or a vertex \(p\) in a
polygon, let \(k\) be the inner product of the two inward unit duals
of the released walls. Write \(\rho=2\arcsin(k)/\pi\).
For four walls released at \(p\) let \(\kappa_{p,F}\) be the expectation
of the product of the four signs of their duals tested against the same
standard Gaussian. These duals use the original retaining Gram inverse.
They span the directions in the larger face perpendicular to the smaller
one. The exterior angle fraction is the probability that all tests are
negative, since the normal cone is polar to the cone of inward directions.
The planar wedge gives the two-sign expectation \(\rho\). Expanding
the sign indicators and using central symmetry gives fractions
\((1+\rho)/4\) and \((1+\sum\rho+\kappa)/16\) respectively.

The [exterior angle identity](compact_angular_contraction.md) gives
\[
 1=\sum_{p\subset F}\beta(p,F)-\sum_{G\subset F} V_G\beta(G,F)+V_F,
 \qquad \sum_{p\subset G}(1+\rho_{p,G})=4(1+V_G).
\]
Each vertex of a four-face meets six of its polygons. Substituting
the second equality in the first, multiplying by \(16W_F\) and summing gives
\[
 16\widetilde V_4=16C_4+5C_0-4C_2-K_{04}+4K_{22},\qquad
 K_{04}=\sum_{p\subset F}W_F\kappa_{p,F},\qquad
 K_{22}=\sum_{G\subset F} W_F V_G\rho_{G,F}.                         \tag{1}
\]
Use the [quartet upper bound](compact_angular_quartet_charge.md) for
\(K_{04}\). At \(G\) let \(r=n-2\), let \(c\) count retaining components,
and let \(R_S=\sum_{T\subset S}R(T)\) sum the component prices with
multiplicity. The [pair comparison](compact_angular_pair_charge.md)
bounds the sum of the \(\rho\)'s below by \(R_S\) and the contribution
of the nonconstant part of \(W_F\) below by \(b_c(W_G-\delta)\).
Here \(b_c\) is the minimum residual energy price over all component
partitions with these \(r,c\). Thus
\[
 K_{22}\ge\sum_G V_G[b_c W_G+(R_S-b_c)\delta].                         \tag{2}
\]
These bounds allow arbitrarily large dihedral labels. The separate
retaining types in the [volume calculation](compact_angular_face_series.md)
are preserved, pooling labels from five on only when applying the coarser
prices. No face is assumed Coxeter.

## One upper bound from all incident polygons

Write \(B=\log H\). By the [face divergence identities](compact_angular_divergence.md),
\(|\nabla_F B|^2=1-\eta_F\) and \(\Delta_F B=3+\eta_F\) on a four-face.
Thus \(\operatorname{div}_F(\eta_F\nabla_F B)=\eta_F+3\eta_F^2\).
At a facet \(T\) of \(F\), its outward derivative \(a=\partial_\nu B\)
is positive and \(\eta_T=\eta_F+a^2\). On \(T\) the divergences of
\(a\nabla_T B\) and \(a^3\nabla_T B\) equal \(a(1+2\eta_T)\) and
\(a^3(-1+4\eta_T)\le3a^3\). Subtract two thirds of the latter from
the former. The result is at least \(a(1+2\eta_F)\). Integrating first
on the facets and then on \(F\) bounds \(3\int_F(1+\eta_F+2\eta_F^2)\)
above by the sum of the boundary fluxes on the polygons.

For a pair of inward unit duals \(u_i,u_j\) at \(G\), write
\(x=z\cdot u_i/\sqrt{W_G}\), \(y=z\cdot u_j/\sqrt{W_G}\),
\(k=u_i\cdot u_j\), \(s=\sqrt{1-k^2}\). Set
\[
 A=(x-ky)/s,\quad D=(y-kx)/s,\quad
 q=1-W_F/W_G=(x^2+y^2-2kxy)/s^2,\quad L=Ay+Dx .
\]
Indeed the lost height is the squared projection on this two-plane.
The two successive outward derivatives on the first flag are
\(A\sqrt{\eta_G},y\sqrt{\eta_G}\), and on the other they are
\(D\sqrt{\eta_G},x\sqrt{\eta_G}\). All are positive. We have
\(A^2+y^2=D^2+x^2=q<1\) and \(L\le s q\) by \((x-y)^2\ge0\).
Using \(\omega_4/\omega_2=2\pi/3\) gives
\[
 2\pi(V_F+E_F+2J_F)\le
 \sum_{G\subset F}\left[L E_G-\tfrac23(A^3y+D^3x)J_G\right].          \tag{3}
\]
Each summand is nonnegative since \(J_G\le E_G\).

For any retaining type let \(m_F=1+\sum_T a_T\) with the
[contact energy floors](compact_angular_contact_moments.md) over all its
components, including isolated nodes. Then \(W_F\ge m_F\delta\).
Choose \(\lambda_F\) uniformly by one of the rules \(0,1,m_F\).
Let \(\lambda_G\) be the minimum over all incident four-faces, computed
by deleting every pair from the retaining set of \(G\). Then
\[
 0\le W_F-\lambda_F\delta\le (1-q)(W_G-\lambda_G\delta).
\]
Multiply (3) by the left weight and use the right weight on the fluxes.

Put \(\alpha=\arccos k\). In the two-plane write
\((x,D)=\sqrt q(\cos t,\sin t)\), so that
\((y,A)=\sqrt q(\cos(\alpha-t),\sin(\alpha-t))\).
The positive conormal heights give \(0<t<\alpha\).
For \(d=2t-\alpha\), the double-angle formulas give
\[
 L=qs\cos d,\qquad A^3 y+D^3 x
 =q^2s(\cos d-k\cos(2d))/2\ge(1-k)qL/2 .
\]
Here \(|d|<\alpha\le\pi/2\) implies \(\cos(2d)\le\cos d\).
For \(E_G>0\), put \(\ell=(1-k)J_G/(3E_G)\le1/3\)
and \(t=q-1/2\). Since \(q^2(1-q)\ge1/8+t/4-t^2\),
\[
 q(1-q)(1-\ell q)\le \tfrac14-\ell/8+
                  \ell^2/(64(1-\ell))\le\tfrac14-15\ell/128 .
\]
Thus the bracket in (3) times \(1-q\) is at most
\(s[E_G/4-5(1-k)J_G/128]\), also at zero energy.
As a function of \(J_G/E_G\in[0,1]\) this is affine. At the
right endpoint its coefficient in units of \(E_G\) is
\(s(27+5k)/128\). The numerator decreases for \(k\ge1/2\).
For arbitrary \(k\) it is at most
\((1-k^2/2)(27+5k)\le27+25/54<28\).

Write \(N=\binom r2\). At least \(r-c\) pairs are bonded, with
\(k\ge1/2\) because eliminating the remaining walls by Schur complement
only decreases the off-diagonal entry and the diagonal entries of
their Gram matrix. At least \(N-\binom{r-c+1}2\) pairs are in different
components by concentrating all excess rank in one component. Select
\(a=r-c\) bonds and \(h=N-\binom{r-c+1}2\) such right angles.
Using the endpoint bounds for these and for the other pairs gives
an upper bound \(B_c E_G-D_c J_G\) with
\[
 B_c=[N-a(1-\sqrt3/2)]/4,\qquad
 D_c=[5h+4(N-h-a)]/128+5\sqrt3\,a/512 .
\]
Round \(B_c\) up and \(D_c\) down. When \(c=r\), take instead
\(B_c=Nu(1-u),\ D_c=B_c u/3\), where \(u=2/r\).
Indeed \(\sum x_i^2\le1\) by orthogonality
and the projection formula. Thus \(\sum L=\sum_{i<j}2x_i x_j\le r-1\).
Since \(k=0\) and \(L\le q\), each term is at most
\(L(1-L)(E_G-LJ_G/3)\). This polynomial is concave on \([0,1]\)
and increasing on \([0,1/3]\), as differentiation using
\(0\le J_G\le E_G\) shows. Its average is bounded by its value at
\(u\) because the mean of \(L\) is at most \(u\le1/3\).
Summing (3) now gives
\[
 2\pi\left[\widetilde V_4+
  \delta\sum_F((m_F-\lambda_F)(E_F+2J_F)-\lambda_F V_F)\right]
 \le \sum_G(W_G-\lambda_G\delta)(B_c E_G-D_c J_G).                    \tag{4}
\]

## Reading the polygon integrals from turns

For each corner use the two perpendicular feet from the projected
center on its sides. These lie in the sides by the original wall
test above, since projection to nested spans composes. The two
right triangles form a sector with angle \(2\pi\theta\) at the center.
Its normalized area is \(\beta-\theta\) by angle defect, where
\(\beta=(1+\rho_{p,G})/4\). The rays to the feet are perpendicular
to their sides in the centered Klein disk, so \(\theta\) is precisely
the [turn fraction](compact_angular_sizes.md) measured in the parent.

Along each radial direction let \(X\) be the hyperbolic cosine of
the distance to the boundary. The radial integrals for area and
energy are \(X-1\) and \(1-1/X\) since \(\eta_G=\operatorname{sech}^2 R\)
at radius \(R\). Integrate \(1/X\ge 2y-y^2X\) over the sector with
angle measure divided by \(2\pi\). Its energy is at most
\[
 (1-2y)\theta+y^2\beta .                                              \tag{5}
\]
The parameter \(y\) can depend on whether the polygon has three, four
or more sides. At \(y=1\) the expression is the exact area. Multiplying
by \(W_G\), summing by component count and using \(W_G\ge m_G\delta\)
gives the sector rows against the corresponding ordinary volumes
or energies.

For the \(W_G\) part of (4) we can integrate the combined flux directly.
The radial integral of \(\eta_G^2\) is \((1-X^{-3})/3\). Thus we need
an upper bound on \(g(X)=B_c(1-1/X)-D_c(1-X^{-3})/3\).
Since \(B_c>2D_c\ge0\), we have \(g''(X)=-2B_c/X^3+4D_c/X^5\le0\)
for \(X\ge1\). Take the tangent at \(X=1/y\), with \(0<y\le1\).
The integrals of \(X\) and \(1\) over the angular sector are
\(\beta\) and \(\theta\) respectively. Keep the ordinary integrals
in the term with \(-\lambda_G\delta\).

Multiply (4) by \(8/\pi\), increasing this factor on the nonnegative
right side by outward rounding. Substitute (1), the quartet upper
bound, (2) and the flux tangent. With rounded factor \(P\), the coefficients of
\(W_G\beta,W_G\theta\) on the resulting upper side are respectively
\[
 P(B_c y^2-D_c y^4)-4b_c,\qquad
 P[B_c(1-2y)-D_c(1-4y^3)/3]+4b_c .
\]
Enclose \(\beta\) above or below according to the sign of its combined
coefficient. This uses exactly the size and turn columns. The component
count in each key is that of the polygon, obtained by deleting the
two released nodes from the vertex forest. This proves the transfer
rows for all original chambers.

## Control

The eight-dimensional check reconstructs the squared heights, walk
incidences, retaining volumes, pair and quartet comparisons and all
1,148 polygon corners. It uses the adverse endpoint of each turn
interval for each row. It tests the volume-matched radial mixtures
from the parent and separately counts rows that pass for **every**
radial distribution with those volumes. For the latter test replacing
\(E,J\) by \(V,V\) minimizes their contribution because the integrand
is decreasing on \(0\le\eta\le1\). A mixture check alone does not
evaluate the actual radial integrals. These controls give no dimension
exclusion by themselves.
