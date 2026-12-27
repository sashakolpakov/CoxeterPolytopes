# Radial moments on both sides of a ridge

These [proposed LP rows](compact_angular_radial_flux.py) apply to
every compact hyperbolic Coxeter chamber of dimension nine or ten.
Dimension eight supplies a control. Use the same incenter, ordinary
normalization, label tags, projected normals, energy allocations
and 26 free feature prices as in the [volume comparison](compact_angular_divergence.md).
Every even face now supplies one more integral. It helps to bound
both what its ridges supply and what the face can supply to larger
faces. Independent review is pending.

## One assignment for the nine families

Start with the [inball and rank model](compact_angular_contact_moments.md).
Given a chamber in either dimension, choose its incenter once and
use the same vector \(z\) in all projections. Denote the common
positive mass scale by \(a\), and put \(M=\sum_p H_p^2\) and
\(\gamma=a(-z^2)/M\). The optional zero scaling is allowed in
the homogeneous inequalities. Keep every original observation.

* At vertices and edges use the
  [inverse heights at both ends](compact_angular_inverse_slots.md)
  with scale \(a/M\). Use the [common retaining walls](compact_angular_shared_charge.md)
  to charge each length against products of heights measured at
  the same ends. The [Gaussian moment comparison](compact_angular_polar_variance.md)
  uses the original orientation probability on each maximizing cone.
  None of these comparisons chooses a new point at the opposite end.
* Count [nonorthogonal pairs and triples](compact_angular_cycle_rank.md)
  within each facet surplus class with weight \(\gamma\).
  For the [nearby sides](compact_angular_near_walls.md) and the
  [consequence of Gram nullity](compact_angular_cycle_energy.md)
  use the original walk weights. Together they count each face
  with its own squared projection height times \(a/M\).
* For volumes use [contraction](compact_angular_contraction.md),
  [the common centre on incident faces](compact_angular_contraction_shared.md)
  and the second radial moment below. The deformed chambers enter
  only the proofs of inequalities on the initial measurements.
  Use one assignment of tags to the actual bonds throughout a flag,
  then take expectations. In particular the same volume and energy on
  a face are used in all three families, and every allocation in the
  original divergence proof dominating the first flux still works.

The new coordinates record the inverse sums, the ordinary counts
by surplus and the second radial integrals. The other six families
only impose rows. This describes the extension of the actual
chamber assignment. Auxiliary regression witnesses for individual
families need not agree with one another.

## A ball comparison

On a face \(F\) of even dimension \(d\ge2\) use the projected
centre \(o_F=z_F/\sqrt{-z_F^2}\). It lies in the relative interior.
Projection adds nonnegative multiples of the retaining normals,
so every other original wall inequality remains strict.
Set \(H=-z\cdot p\), \(B=\log H\), and
\[
 \eta=\frac{-z_F^2}{H^2}=\operatorname{sech}^2 d(o_F,p).
\]
Use \(V,E,J\) for the integrals of \(1,\eta,\eta^2\) on \(F\).
The same letters with a retaining type indicate sums multiplied
by \(2\gamma/\omega_d\) with the common ordinary multiplier
\(\gamma\). In particular \(V,E\) are the parent columns.
The new column \(J\) is between zero and \(E\).

For \(u\ge1\) write \(y=u^{-2}\) and define
\[
 M_i(u)=\frac{d}{2^d}\binom d{d/2}
         \int_1^u x^{-2i}(x^2-1)^{d/2-1}\,dx,\qquad i=0,1,2 .
\]
These are the normalized ball integrals by polar coordinates
with \(x=\cosh r\). Their evaluations are rational at rational
\(u\) since all powers are even. Integrating the positive part
of \(\eta^2-y\eta\) on the full span gives the type inequality
\[
 J\le y E + (M_2(u)-yM_1(u))N,
\]
where \(N\) is the ordinary face count in the same class.

For the opposite direction take
\[
 b=\frac{M_2-y M_1}{M_1-y M_0}\quad(u>1),\qquad b=1\quad(u=1).
\]
Then
\[
                 J\ge (b+y)E-byV.                               \tag{1}
\]
For \(u>1\), \(b\) is a weighted mean of \(x^{-2}\) on
\(1\le x\le u\), with extra factor \(x^{-2}-y\).
Thus \(y<b<1\). On any ray from \(o_F\) integrate
\((x^{-2}-y)(x^{-2}-b)\) against the nonnegative radial
density up to the endpoint of \(F\). As the endpoint increases
from one in the \(x\) coordinate, this integral first increases,
then decreases to zero at \(u\) by the formula for \(b\), then
increases again. Every ray cuts out an interval by convexity,
so integration over the directions proves (1). At \(u=1\) the
integrand is a square. In particular the lines use more than
the nonnegativity of the variance. They control the full radial
segments in a convex face, including segments of different lengths.

Use the grid \(u=1,17/16,9/8,5/4,3/2,2,3,4\).
The ball identity
\((d-3)M_1+3M_2=y((d-1)M_0+M_1)\) follows from the boundary
integrals below with constant boundary value \(y\), and gives
an additional exact check of the coefficients.

## The demand of a face

For even \(d\ge4\) let \(c=d-3\). On a facet \(T\) of \(F\)
put \(a=\partial_\nu B\), with the unit conormal pointing out
of \(F\). The [two divergence identities](compact_angular_divergence.md#two-stronger-demands-on-the-same-allocation)
give, before normalization,
\[
 \int_{\partial F}a=(d-1)V+E,\qquad
 \int_{\partial F}a\eta=cE+3J.
\]
The second identity follows by taking the divergence of
\(\eta\nabla_F B\). On \(T\) the radial coordinate is
\(\eta_T=\eta+a^2\le1\). The flux used in the parent has
\[
 \operatorname{div}_T\left(\frac{ca}{c+2a^2}\nabla_T B\right)
 =ca+\frac{2ca\eta}{c+2a^2}
       +\frac{4ca^3(1-\eta_T)}{(c+2a^2)^2}
 \ \ge\ ca+2a\,g(\eta),\qquad
 g(v)=\frac{cv}{c+2-2v}.
\]
Use the tangent to the convex \(g\) at \(y=u^{-2}\).
Write \(p=c(c+2)/(c+2-2y)^2\) and \(A=c-4cy^2/(c+2-2y)^2\).
After integration on all facets and summation in a target
class \(U\), the incoming flux \(L_U=\sum_S\ell_{S,U}\) satisfies
\[
 L_U\ge \frac{2\pi}{d-1}
 \left[A((d-1)V+E)+2p(cE+3J)\right].                            \tag{2}
\]
This keeps the exact boundary integral even if \(A\) is negative.
The second inequality of the
[parent comparison (9)](compact_angular_divergence.md#two-stronger-demands-on-the-same-allocation)
before its square estimate also gives, with \(\lambda=c/(d-1)\),
\[
  (1-\lambda) Z_U+\lambda L_U
    \ge\frac{2\pi}{d-1}\left[c(d-1)V+3cE+6J\right].               \tag{3}
\]
Here \(Z_U\) is the same upper allocation on the first flux.
Replace \(\pi\) by \(314159/100000\) on each entire right side.
When a bracket is negative the resulting inequality follows
directly from nonnegativity of the left side.

## The supply of a ridge

At a ridge \(G\) of \(F\) use the
[parent notation](compact_angular_divergence.md#the-two-contributions-at-a-ridge)
for \(x_i,x_j,a,b,k\). In this paragraph \(b\) is the second
outward derivative. Put \(\rho=\eta_G\). Then
\[
 L=a x_j+b x_i,\qquad
 L'=\frac{ca x_j}{c+2a^2}+\frac{cb x_i}{c+2b^2}.
\]
The projection of \(-\nabla B\) to the two released axes has
squared norm at most \(\rho\), giving
\((x_i+x_j)^2\le2(1+k)\rho\) and
\(L\le\sqrt{1-k^2}\rho\). The latter follows as in the
first flux bound, scaling the projected vector to unit length.
All derivatives are nonnegative. Put \(X=x_i+x_j>0\).
The function \(v^3/(c+2v^2)\) is convex on \([0,1]\) since
its second derivative is \(2cv(3c-2v^2)/(c+2v^2)^3\).
Apply Jensen with weights \(x_j/X,x_i/X\) to \(L-L'\). Thus
\[
 L'\le\frac{cL}{c+2L^2/X^2}
   \le\sqrt{(1+k)\rho}\,\frac{cw}{c+w^2},
 \qquad w=\frac{L}{\sqrt{(1+k)\rho}}\in[0,1].
\]
The last rational function of \(w\) is concave on this interval.
At \(t=i/4\), \(1\le i\le4\), write
\(v=t^2/c,\ \alpha=(1-v)/(1+v)^2,\ \beta=tv/(1+v)^2\).
Its tangent gives \(L'\le\alpha L+2\beta\sqrt{1+k}\sqrt\rho\).
For \(h=1/2,1\), the square identity
\[
 h+\rho/h-2\sqrt\rho
   =\frac{(\rho-h^2)^2}{h(\sqrt\rho+h)^2}
   \ge\frac{(\rho-h^2)^2}{h(1+h)^2}
\]
retains the second moment of the source.

Fix the source type \(S\) and target \(U\). Write
\(C_{SU}\) for an upper bound on the sum of \(\sqrt{1+k}\)
over all pairs at \(S\) producing \(U\), and \(Z_{SU}\) for
the parent allocation on that channel, so \(Z_U=\sum_S Z_{SU}\).
Integration and summation give
\[
 \ell_{S,U}\le \alpha Z_{SU}
   +\beta C_{SU}\left[hV+E/h-
               \frac{J-2h^2E+h^4V}{h(1+h)^2}\right] .            \tag{4}
\]
Here \(V,E,J\) belong to the source in dimension \(d-2\).
The bracket is nonnegative by the square identity. All pair
constants are bounded upwards, using \(k\le1\) for both tags
of a dihedral label at least six. The rows hold first for any
fixed assignment of the parent tags with the actual geometry.
Averaging them preserves the shared fluxes and allocation and
uses each type's own second moment in every occurrence.
No upper bound on the labels or distances is needed.

## Control

The eight-dimensional calculation reconstructs the actual volume
sums from the unshifted internal angles and checks the old and new
flux inequalities on a common rational auxiliary assignment.
For each occupied class, mix two ball radii bracketing the observed
mean volume, using the same mixture for all three radial moments.
Split each source energy equally between the axes. For each channel
take the least of the upper bounds from both families. The check
tests the lower demands as well. This controls the algebra on the
example. It does not evaluate the chamber's actual radial integrals
or establish a dimension bound.
