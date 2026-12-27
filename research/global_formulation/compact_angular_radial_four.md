# Retaining the radial factors at a polygon

Use the same compact chamber, incenter, face incidences and
normalization as in the [weighted four-face comparison](compact_angular_weighted_four.md).
The [additional rows](compact_angular_radial_four.py) apply in dimensions
nine and ten, with the same proof in the eight-dimensional control.
They leave the previous rows and all feature prices intact. This
proposed comparison uses no assumption that a proper face is Coxeter.

Write \(F\supset T\supset G\) for a four-face, a facet of that face
and a polygonal ridge. As before let \(H(x)=-z\cdot x\), \(B=\log H\),
\(W_F=-z_F^2\) for the projection onto the span of \(F\), and
\(\eta_F=W_F/H^2\). Write \(V_F,E_F,J_F\) for the integrals on \(F\)
of \(1,\eta_F,\eta_F^2\) with multiplier \(2/\omega_4\).
Use the same convention in each other dimension with its own sphere
area. All three radial functions on the flag use one \(H\).

## Two applications of the divergence theorem

Put \(f(u)=(1-u/4)/3\). By the
[height identities](compact_angular_divergence.md), on \(F\) we have
\[
 \operatorname{div}_F(f(\eta_F)\nabla_F B)
 = f(\eta_F)(3+\eta_F)-2f'(\eta_F)\eta_F(1-\eta_F)
 = 1+\tfrac14(\eta_F-\eta_F^2).
\]
At \(T\) let \(a>0\) be the outward derivative of \(B\) in \(F\).
The boundary integrand is \(af(\eta_F)\). On \(T\),
\(\nabla_Ta=-a\nabla_T B\) and
\(\operatorname{div}_T(a\nabla_T B)=a(1+2\eta_T)\).
Both \(f(\eta_F)\) and \(1/(1+2\eta_T)\) are positive and
nondecreasing in the direction \(\nabla_T B\), since
\(\nabla_T\eta_F=-2\eta_F\nabla_T B\) and likewise for \(\eta_T\).
Consequently
\[
 \operatorname{div}_T\!\left(\frac{a f(\eta_F)}{1+2\eta_T}
                         \nabla_T B\right)\ge a f(\eta_F).
\]
Integrate first on \(F\), then on each \(T\).

On \(G\) put \(y=\eta_G\), \(t=W_F/W_G\), and \(s=\sin\alpha\)
for the sine of the dihedral angle of \(F\) there. In both flags
\(\eta_F=ty\) and \(\eta_T\ge ty\). The products of successive
outward derivatives are positive and sum to \(yL\) with
\(L\le s(1-t)\) by the two-plane calculation in the
[original comparison](compact_angular_weighted_four.md#one-upper-bound-from-all-incident-polygons).
Thus \(2\pi[V_F+(E_F-J_F)/4]\) is at most the sum of the
normalized polygon integrals of
\[
                 s y(1-t)\frac{1-ty/4}{1+2ty}.
\]
Indeed \(\omega_4/\omega_2=2\pi/3\), which cancels the denominator
three in \(f\) after multiplying by \(2\pi\).

## Weighting the flags

Let \(\delta=-z^2\) and use the same lower bounds \(W_F\ge m_F\delta\)
as in the original comparison. Choose \(\lambda_F=0,1,m_F\) in turn,
using one rule throughout. Put \(\lambda_G=\min_{F\supset G}\lambda_F\).
Then
\[
 0\le W_F-\lambda_F\delta\le t(W_G-\lambda_G\delta).
\]
Multiply the volume demand by the left weight and the polygon
bound by the right one. The coefficient of \(sy(W_G-\lambda_G\delta)\)
on one flag pair is now
\[
             t(1-t)\frac{1-ty/4}{1+2ty}.
\]
For fixed \(0\le t\le1\) this is convex in \(0\le y\le1\).
At zero it is at most \(1/4\). At one it is at most \(1/8\), since
\[
  1-6t+10t^2-2t^3=\frac1{27}+(t-1/3)^2(26/3-2t)>0 .
\]
The chord therefore gives the upper bound \((1-y/2)/4\).

If the retaining set of \(G\) has rank \(r=n-2\) and \(c\) components,
put \(N=\binom r2\). There are \(r-c\) direct bonds. For each,
the dual cosine is at least \(1/2\) by Schur complementation.
Thus take
\[
    B_c=\big[N-(r-c)(1-\sqrt3/2)\big]/4,\qquad D_c=B_c/2 .
\]
Rounding \(B_c\) upwards and then taking half that value is valid
because \(E_G-J_G/2\ge0\).

When \(c=r\) a joint calculation improves \(B_c\). Write \(x_i\)
for the normalized dual heights as in the original comparison.
The axes are orthogonal, so \(\sum_i x_i^2\le1\). For each pair,
\(q=1-t=x_i^2+x_j^2\) and the mean of \(q\) is at most \(u=2/r\).
At \(y=0\) the coefficient is \(q(1-q)\). At \(y=1\) it is
\[
               q/4-\frac{q^3}{4(3-2q)}\le q/4 .
\]
By concavity at zero and the mean bound at one, the respective
averages are at most \(u(1-u)\) and \(u/4\). The latter is at most
\(u(1-u)/2\) since \(u\le1/3\). Interpolating again gives
\(B_c=Nu(1-u)\), \(D_c=B_c/2\).

## The resulting rows

Since \(E_F-J_F\ge0\), use the lower bound
\((m_F-\lambda_F)\delta\) on its weight. With
\(\widetilde V_4=\sum_F W_F V_F\), summation gives
\[
 2\pi\left[\widetilde V_4+
   \delta\sum_F\left(\frac{m_F-\lambda_F}{4}(E_F-J_F)
                         -\lambda_F V_F\right)\right]
 \le\sum_G(W_G-\lambda_G\delta)(B_c E_G-D_c J_G).
\]
The original exterior-angle identity, quartet upper price and
pair lower price apply to \(\widetilde V_4\) without change.
Use the same polygon sector tangents. Indeed their radial function
\[
 g(X)=B_c(1-X^{-1})-D_c(1-X^{-3})/3
\]
has second derivative \(-2B_c(X^2-1)/X^5\le0\) for \(X\ge1\).
The same signed endpoint choice for the exterior angle and
upward rounding of \(8/\pi\) are therefore valid. The generator
uses the existing volume, energy, second moment and turn columns.
At \(\lambda_F=m_F\) the four-face correction vanishes, while
the improved polygon coefficient still applies. At the other
two choices the earlier and new comparisons can both be retained.

For a check allowing arbitrary radial distributions, the least
contribution of \(-4(m_F-\lambda_F)(E_F-J_F)\) at fixed volume
is bounded below by \(-(m_F-\lambda_F)V_F\), attained in this
relaxation at \(\eta_F=1/2\). On the polygons \(B_c\eta_G-D_c\eta_G^2\)
is increasing, so the analogous adverse value is at \(\eta_G=1\).
The geometric comparisons themselves make no prescribed choice
of radial distribution.
