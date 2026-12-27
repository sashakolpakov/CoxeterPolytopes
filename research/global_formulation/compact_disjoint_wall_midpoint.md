# A uniform gap for disjoint Coxeter walls in dimension nine

Let \(P\) be a compact Coxeter nine-polytope of diameter \(\Delta\), and set \(r=1/\cosh\Delta\). For any two outward unit facet normals \(N,W\) with \(a=-N\cdot W>1\), and **any** \(q\in P\), the following estimates hold:
\[
 0\le -r q\cdot(N+W)\le 51(a-1),\qquad
 (1-r)(a-1)\ge \frac{1-1/\sqrt2}{8}\,r .
\]
They include the case in which both feet of the common perpendicular are vertices. The [earlier foot comparison](compact_walls/README.md#a-gap-at-both-feet) supplies a transverse sector in each foot plane. Using the midpoint gives a common sector with a uniform angular width across all possible links.

## The midpoint and its transverse sector

Write \(s=\sqrt{2(a-1)}\), \(z=(N+W)/s\), and \(V=\langle N,W\rangle^\perp\). The plane spanned by the normals is Lorentzian and \(V\) is Euclidean of dimension eight. The vector \(z\) is a future unit vector since a strict interior point has negative product with \(N+W\). Its products with \(N,W\) are both \(-(a-1)/s\). The remaining wall products are nonpositive by acuteness, so \(z\in P\). The common perpendicular interchanges its two feet under the reflection that interchanges \(N,W\) in their plane. Thus \(z\) is its midpoint.

Let \(J\) consist of the other normals perpendicular to both \(N,W\). Every remaining unit wall \(T\) has a positive contact of at least \(1/2\) with one of them, giving \(-z\cdot T\ge1/(2s)\). The distance from \(z\) to the supporting hyperplane of \(T\) is consequently at least \(\rho=\operatorname{arsinh}(1/(2s))\). For every unit \(u\in V\) with \(u\cdot J\le0\), the point \(Y_u=z\cosh\rho+u\sinh\rho\) satisfies **every** original wall. The ball estimate treats \(T\), while the products with \(N,W,J\) have the required sign directly.

The normals in \(J\) are independent. Indeed the projection of a strict interior point to \(V\) has negative product with all of them. A linear dependence with coefficients of one sign contradicts this strict inequality. In a mixed dependence, the positive sum equals the sum over the negative part with its signs changed. The square of that common vector is nonpositive because the two supports are disjoint and distinct wall products are nonpositive. A zero vector with coefficients strictly positive on the first support again contradicts the interior inequality. The Gram of \(J\) is therefore positive definite. Its diagram is a spherical Coxeter diagram.

If its rank is smaller than eight, there are two admissible antipodal directions orthogonal to all of \(J\). At full rank with a reducible diagram, choose inward unit duals from distinct components. They are orthogonal. For a connected diagram, the finite Coxeter classification gives \(A_8,B_8,D_8,E_8\). In the first three the two extreme chain ends, or the long end and a spin end in \(D_8\), have product \(1/8,1/\sqrt8,1/\sqrt8\), respectively. The longest and middle arm tips of \(E_8\) have product \(1/\sqrt2\). The squared products are obtained from the ratio \(C_{ij}^2/(C_{ii}C_{jj})\) in the inverse root Gram and are invariant under positive root rescaling. This covers two-dimensional components with unbounded labels as well, since they occur in a reducible diagram. [Rank-eight Gram formulas](compact_transverse_ideal_directions.md#a-hand-bound-covering-every-rank-eight-complement)

Choose the indicated \(u,v\) and let \(c_0=u\cdot v\). Then
\[
 \cosh\Delta\ \ge\ -Y_u\cdot Y_v
 =1+(1-c_0)\sinh^2\rho
 \ge 1+\frac{1-1/\sqrt2}{8(a-1)}.
\]
This proves the second estimate. A rational lower bound for its constant is \(b=7/192\), since \(1/\sqrt2<17/24\).

## Height at the same pair of mirrors

In each transverse cone one can choose a convex combination of unit admissible directions with norm at most \(47/51\). For the antipodal case use their mean, and for a reducible diagram or \(A_8,B_8,D_8\) again use the two-ray mean. For \(E_8\) use weights \(4/9,4/9,1/9\) at the long, middle, and short arm tips. In that order the three distinct products are \(1/\sqrt2,3/4,5/\sqrt{32}\). Upper bounds \(17/24,3/4,8/9\) give a squared mean norm at most \(619/729 < (47/51)^2\).

Let \(F(X)=-r q\cdot X\) and \(H=F(z)\). The Euclidean norm of the restriction of \(F\) to \(V\subset z^\perp\) is at most \(\sqrt{H^2-r^2}\le H\). At least one of the displayed directions has \(F(u)\ge-(47/51)H\), by applying \(F\) to their weighted mean. As \(Y_u\in P\), we obtain
\[
 1\ge F(Y_u)\ge H(\cosh\rho-\tfrac{47}{51}\sinh\rho)
 \ge H\tfrac4{51}\sinh\rho .
\]
Multiplying by \(s\) gives \(F(N+W)\le(51/2)s^2=51(a-1)\). This argument uses the diameter and the Coxeter angle gap at all actual facets. It does not require a chosen endpoint type.

## Quadratic inequalities on the original endpoint occupation

In the [shared diameter Gram](compact_diameter_pair.md), let \(Z=-r N\cdot W\) for an old wall at either endpoint, paired with an old wall at the other, and set \(A=Z-r\). Shared walls have \(A=-2r\); finite contacts have \(A\le0\). An ultraparallel pair has \(A\ge\psi(r)=br^2/(1-r)\). The direct conditional inequality \((1-r)A\ge br^2\) applies on this latter branch.

For \(0<t<1\), define
\[
 \ell_t(r)=\frac{bt((2-t)r-t)}{(1-t)^2},\qquad
 \lambda_t=\frac{bt}{2(1-t)^2}.
\]
The following quadratic on the existing observations holds on **every** branch:
\[
 A^2-\ell_t(r) A+\lambda_t^2(r-t)^2\ge0.
\]
On a dotted bond \(\ell_t\) is a supporting tangent to the convex function \(\psi\), hence \(A\ge\ell_t\). On the other branches \(A\le0\). If \(\ell_t\ge0\) this suffices. If \(\ell_t<0\) then \(r<t\) and \(-\ell_t\le2\lambda_t(t-r)\), so completing the square gives the claimed inequality. At \(r=t\) it becomes exactly \(A(A-\psi(t))\). Integrating with respect to the actual pair measure is a linear inequality on its old moments.

There is a second coupling to each one of the two old heights \(h=f_i,g_j\). Choosing \(q\) to be the endpoint on the other wall gives \(F(N+W)=h\). Thus on a dotted pair \(A\ge rh/51\). On every branch \(A^2-rhA/51\ge0\). For every real \(t\) and \(\eta>0\), use \(0\le h\le1\) and Young's inequality to obtain the quadratic row
\[
 (1+\eta)A^2-\frac t{51}hA+\frac{(r-t)^2}{4\eta\,51^2}\ge0 .
\]
Both heights use the same diameter pair and the same \(Z\). The affine conic rows follow by integration. For concentrated reciprocal radius \(r=t\), \(\eta\) can be arbitrarily small. No wall-type selector is needed in either family.

The [reproduction worker](../../scripts/check_compact_disjoint_wall_midpoint.py) verifies the rank-eight entries, controls the inequalities directly on Bugaenko's eight-polytope and prices the two families on the registered original pair coordinates when available. The archived points test a relaxation. The inequalities themselves provide necessary conditions for every hypothetical compact nine-polytope.
