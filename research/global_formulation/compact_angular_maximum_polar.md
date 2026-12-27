# Pricing all vertices against the possible distance maxima

This proposed comparison uses the [all-center classification](compact_angular_contact_balance.md#which-vertices-may-be-used)
and the [incenter floor](compact_angular_contact_floor.md) for compact
Coxeter chambers of dimension \(n=9,10\). The LP measurements always
refer to one original incenter \(o\), with \(y=\sqrt\delta\,o\),
\(H_q=-y\cdot q\) and \(f_i=-y\cdot n_i\). Suppress the common conic
normalization. The argument uses an auxiliary family of centers but
introduces no separate measurements at them. The geometric inputs
and this comparison await review.

## One budget for the entire support function

Use the [paired classes](compact_angular_paired_balance.md#which-vertices-pair)
\(A\) with their disjoint edges \(e=pp'\). In dimension nine also
take the set \(B\) of all vertices with two components including
\(E_7\). In ten put \(B=\varnothing\). For any future vector \(Y\)
centered in the chamber,
\[
 \max_q(-Y\cdot q)=\max_{p\in A\cup B}(-Y\cdot p).
\]
Continuity includes boundary centers. For each pair let \(W_e\)
be the squared projection height of \(y\) onto its edge line. Put
\[
 L=\sum_{p\in A\cup B} H_p^2-\sum_e W_e,\qquad
 N=|A|/2+|B|,\quad \rho=1/70,\quad 0<t_0\le1/\sqrt{71}.
\]
For \(0\le t\le t_0\) choose \(\eta\) uniformly on the unit sphere
of \(o^\perp\), and \(Y=y-\sqrt\delta\,t\eta\). The inball contains
all these centers. Define
\[
 m(t)=\rho(1-t/t_0)^2,\qquad
 b(t)=1-t^2+c\,m(t),\qquad c=281\ (n=9),\quad 409\ (n=10).
\]
Indeed the moving wall heights are at least
\(f_i-t\sqrt{\delta+f_i^2}\ge(1-t/t_0)f_i\). Hence every squared
height on \(A\cup B\) is at least \(b(t)\delta\) by the inverse sums
in the paired balance. Every squared axial height is at least
\(m(t)\delta\). The sum of the two squared endpoint heights minus
the moving edge projection height is at least either endpoint
height squared plus \(m(t)\delta\). Thus we can reserve \(b(t)\delta\)
in every group except the winning one and \(m(t)\delta\) in every pair.

For a face retained by \(k\) normals the mean squared projection
height is
\[
       (1+t^2/n)W-(n-k+1)t^2\delta/n,\qquad
       W=\delta+f^\top G^{-1}f .
\]
Indeed the mean product of the moving wall heights is
\((1+t^2/n)f_i f_j+(t^2/n)\delta G_{ij}\). For each pair the two
vertex corrections exactly cancel the edge correction. Consequently
\[
 \mathbb E_\eta\max_q(-Y\cdot q)^2\ \le\
 \mathcal L(t)=(1+t^2/n)L-\delta\left[
       |B|t^2/n+(N-1)b(t)+|A|m(t)/2\right].                  \tag{1}
\]
Here \(L\) uses copies and the edge projection from copies minus
the long-tip axis or the ordered singleton charge. The ordinary
counts already include \(\delta\) in the original columns.

## Allocating the same budget to the Klein normal cones

Write \(q=(H_q/\sqrt\delta)(o+v_q)\) and \(u=\delta/H_q^2\),
so that \(\|v_q\|=\sqrt{1-u}\). Give direction \(\eta\) to the
vertex \(q\) maximizing \(\eta\cdot v_q\) in the Klein chart.
There is one winner almost surely. On its cone put \(s=\eta\cdot v_q\).
The chart contains the ball of radius \(t_0\), so \(s\ge t_0\).
This choice gives a lower estimate for the moving distance maximum,
\[
                   \max_p(-Y\cdot p)^2\ge H_q^2(1+ts)^2 .
\]
More generally the maximum is at least the sum with any nonnegative
allocation of total weight one in that direction.

Put \(b=(n-1)/2\). In the hyperbolic tangent sphere at \(q\), let
\(x\) be the cosine to the outward radial direction. The pullback
of chart functionals scales the axial coordinate by \(\sqrt u\)
relative to transverse coordinates. Thus, with \(k=\sqrt{1-u}\,x\),
\[
        s=k/\sqrt{u+k^2},\qquad
        d\Pr_{\rm chart}=u^b(u+k^2)^{-n/2}\,d\Pr_{\rm tangent}.
\]
This is the [orientation density](compact_angular_higher_signs.md#how-the-orientation-changes).
The intrinsic cone fraction \(P_q\) is the product over all
component degrees of \((d-1)/d\) by the
[polar formula](compact_angular_polar_cost.md#a-factor-for-each-spherical-component).

Among sets of this measure satisfying \(s\ge t_0\), the weighted
integral is smallest on the outward cap. Indeed the integrand
\(u^b(u+k^2)^{-n/2}(1+ts)^2\) decreases with \(k\) there. The sign
of its logarithmic derivative is the sign of
\(2t(1-s^2)-ns(1+ts)\le0\), since \(s\ge t\). The cap lies inside
the allowed region since the actual cone does. We may also take
any smaller cap of fraction \(P\le P_q\).

Let \(x_P\) be its lower cosine, and let \(d\mu_n(v)\) denote the
first-coordinate law of a uniform unit vector in dimension \(n\).
Its density on \((-1,1)\) is proportional to
\((1-v^2)^{(n-3)/2}\). Transforming the cap back to chart coordinates
gives the comparison
\[
 \boxed{\quad
 \mathcal L(t)\ge\sum_q H_q^2\,\Phi(P_q,u_q,t),\qquad
 \Phi(P,u,t)=
 \int_{x_P/\sqrt{u+(1-u)x_P^2}}^1
                (1+t\sqrt{1-u}\,v)^2\,d\mu_n(v).\quad}        \tag{2}
\]
This cap estimate is sharp for the rearrangement with prescribed
cone measure. No assertion of equality on chamber cones is needed.

## Prices on the existing inverse moments

Within a [rank partition](compact_angular_contact_moments.md#inverse-heights)
choose \(P\le P_q\), \(u\le U\le1\). One may use the product of
minimum polar fractions at the indicated ranks and the reciprocal
of the partition height floor. Label five supplies the lower fraction
in the unbounded dihedral pool. Put
\[
 C\ge(2P)^{-1/b}-1,\qquad
 h\le\max\left(t_0,\frac{\sqrt{1-U}\,x_P}
                              {\sqrt{U+(1-U)x_P^2}}\right),\quad h\ge0 .
\]
The [cap comparison](compact_angular_polar_cost.md#a-direction-estimate-independent-of-the-centre)
gives \(\Phi(P,u,t)\ge (1+th)^2[u/(C+u)]^b/2\).
For any \(a>0\), the tangent to \(v^{b-1}\) at \(a\) gives
\[
 \frac{u^{b-1}}{(C+u)^b}\ge
 \frac{(b-1)a^{b-2}u-(b-2)a^{b-1}(C+u)}{(C+U)^2}.
\]
First bound the two extra factors of \(C+u\) by \(C+U\), then
apply the tangent at \(v=u/(C+u)\). Thus each partition contributes
at least
\[
 \frac{(1+th)^2}{2(C+U)^2}
 \left[(b-1)a^{b-2}Z-(b-2)a^{b-1}(C D+Z)\right]              \tag{3}
\]
to the right of (2), with \(D=\sum_q\delta,\ Z=\sum_q\delta u_q\).
Alternatively mark one occurrence, use its own polar factor and
height floor, and average the prices over the occurrences of the
partition. Each vertex then has total multiplicity one. The
corresponding marked \(D,Z\) already exist. For fully rational
coefficients use \(t_0=7/59\), \(h=t_0\), an upward rational bound
on \(C\) checked by integer powers, and rational squares \(a\).
The tangent may vary by class. Both (1) and (3) are quadratic in
the common \(t\). Each rational choice in the interval gives an LP
row with no products of separate observations.

## A limitation of the support argument

Even compact Coxeter polygons can have all their distance maxima
on four simply laced vertices carrying a vanishing fraction of
the mass. Take four identical sectors, each with one \(\pi/3\)
corner and \(m\ge1\) right corners. Use unit normals
\((s,\sqrt{1+s^2}\,\omega_i)\) with cyclic unit directions and
successive gaps \(2\arcsin(\cos(\theta/2)/\sqrt{1+s^2})\) for
the desired angle \(\theta\). The sum per sector decreases from
above \(\pi/2\) to zero, so choose \(s>0\) to give exactly
\(\pi/2\). In Klein coordinates these lines are tangent to a
concentric circle of radius \(s/\sqrt{1+s^2}\). Every consecutive
intersection is inside the disk, and the normal products give the
prescribed angles. The origin is an incenter. Indeed every direction
is within half the largest gap of a normal, and the cosine of that
half-gap exceeds \(s/\sqrt{1+s^2}\). At positive distance \(r\)
from the origin the corresponding wall height is then less than
\(s(\cosh r-\sinh r)<s\).

The right and special corner heights at this incenter are
\(H_0=\sqrt{1+2s^2}\) and \(H_1=\sqrt{1+4s^2}\) by the two-wall
inverse formula. The four special vertices are spaced by right
angles about the origin. For every future timelike vector
\((a,v)\), their largest height is at least
\(aH_1+\sqrt2s\|v\|\), strictly above the upper bound
\(aH_0+\sqrt2s\|v\|\) for all the other vertices. Yet the fraction
of squared height at these four vertices is
\(H_1^2/(H_1^2+mH_0^2)\to0\). The same holds for the energy and
inverse-height fractions. Also \(s\to\infty\), so the ordinary
fraction tends to zero. Thus support domination and an inradius
floor alone do not give a dimension-independent positive mass
fraction. This example makes no claim about the prescribed diagrams
in dimensions nine and ten. In particular (3) can vanish with
the ordinary mass and supplies no strict exclusion by itself.
