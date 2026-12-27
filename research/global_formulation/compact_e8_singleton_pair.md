# Four singleton walls at the two diameter endpoints

Let \(p,q\) realize the diameter \(\Delta\) of a compact Coxeter nine-chamber. Suppose both links are \(E_8+A_1\). At \(p\), let \(n\) be the outward unit singleton normal, \(p'\) the other vertex on its inward edge, and \(n'\) the outward normal of the new wall at \(p'\). Both end walls are perpendicular to the eight retained walls. With \(L_p=d(p,p')\), the two-dimensional Lorentz plane orthogonal to those eight walls gives

\[
 p'=\cosh L_p\,p-\sinh L_p\,n,\qquad
 n'=\sinh L_p\,p-\cosh L_p\,n .
\]

At \(q\) use \(e,e',q',L_q\) in the same roles. Write \(r=\operatorname{sech}\Delta\), \(w_p=\tanh(L_p/2)\) and \(x_p=-r q\cdot n\), and interchange ends for \(w_q,x_q\). The inherited estimates give \(0<r\le R=1/11\) and \(1/52<w_p\le x_p\le21/50\), with the same inequalities at \(q\). The comparison with \(p'\) uses its actual distance to \(q\). [Reciprocal diameter](compact_diameter_reciprocal.md) · [Singleton plane](compact_e8_opening_rows.md) · [Height cap](compact_half_edge_support.md) · [Positive time floor](compact_e8_bounded_star.md)

## Crossings and coincidences

Form the two-by-two table of negative Lorentz products with rows \(n,n'\) and columns \(e,e'\), and denote the sum of its four entries by \(S\). The displayed formulas imply \(n+n'=w_p(p+p')\) and \(e+e'=w_q(q+q')\). Thus

\[
 0<S=w_pw_q\sum_{a\in\{p,p'\},\ b\in\{q,q'\}}\cosh d(a,b)
       \le \frac{4w_pw_q}{r}.
\]

Distinct walls have nonnegative table entries, each positive entry being at least \(1/2\) by the Coxeter angle spectrum. Coincident walls contribute \(-1\). An old–old coincidence \(n=e\) would give \(x_p=0\). A double coincidence would therefore exchange the old and opposite walls. The end hyperplanes are ultraparallel with unique common perpendicular, so their feet would satisfy \(p=q'\) and \(q=p'\). Then the diameter direction at \(p\) is perpendicular to every \(E_8\) edge direction. Comparison to the other vertex on any such edge requires the axial component to be at least its strictly positive half-edge tangent. This rules out the double coincidence.

The remaining possibilities are four distinct walls, a single old–opposite coincidence in either direction, or a single opposite–opposite coincidence. In any one-coincidence table two entries are \(\cosh L_p,\cosh L_q\), one is \(-1\) and the fourth is nonnegative. It follows that \(S\ge1\). With four distinct walls the positive sum contains at least one entry of size \(1/2\). Hence \(S\ge1/2\) in every case.

Suppose \(S<1\). All walls are distinct and exactly one entry is positive. A wall \(T\) orthogonal to both \(n,n'\) is in the Euclidean span of the eight retained normals at \(p\). If distinct from all eight, it has nonpositive scalar product with each of them. The inverse positive-definite Coxeter Gram is entrywise nonnegative, so \(T\) is a nonzero linear combination of the normals with coefficients all nonpositive. Its scalar product with a strict interior point would be positive, contradicting its outward orientation. Thus \(T\) is one of these eight actual walls. The old remote singleton \(e\) cannot be such a wall, since \(x_q=-r p\cdot e>0\). The column of \(e\) must have a positive entry. Interchanging ends shows that the row of \(n\) must also have a positive entry. The sole positive entry is therefore the old–old pair, and the preceding argument applied to the zero row and column puts \(n'\) through \(q\) and \(e'\) through \(p\). Taking the product of \(n'\) with \(rq\) gives \(x_p=\tanh L_p\). Likewise \(x_q=\tanh L_q\). In particular, at each end

\[
 x-w = w\,\frac{1-w^2}{1+w^2}\ \ge\ \frac{2059}{2941}w .
\]

## Pair inequalities

Write \(s=w_p+w_q\) and \(g=x_p-w_p+x_q-w_q\). Since \(s^2\ge 4w_pw_q\ge rS\), the uniform \(r\le1/11\) gives \(s\ge\sqrt{11/2}\,r\) in all cases. If \(S\ge1\), this strengthens to \(s\ge\sqrt{11}\,r\). If \(S<1\), both ends contribute the gap estimated above. Rounding down in the two cases gives the unconditional pair comparisons

\[
 s\ \ge\ \tfrac{234}{100}r,\qquad
 s+\tfrac35 g\ \ge\ \tfrac{331}{100}r.
\]

These inequalities use both singleton edges from the same chamber. The four distances in their derivation are all bounded by this chamber's diameter.

## Projection to existing scalar coordinates

For either pair \((M,K)=(0,234/100),(3/5,331/100)\), write \(W_M=(1-M)W_{A_1,0}+M X_{A_1,0}\). This is the endpoint marginal of \(w+M(x-w)\) at an \(E_8+A_1\) endpoint, with zero contribution from \(D_9\). Denote the pair of two \(E_8+A_1\) endpoints by \(EE\). The joint diameter coordinates satisfy \(2W_M\ge K\int_{EE}r\) by equal random weighting of the two orientations and positivity in mixed pairs.

Let \(D=1-\sum_T E_T=\int r^2\), \(N_D=N_{D_9}\), and

\[
 D_E=N_{A_1}-E_{A_1}-E_{E_8},\qquad D_D=N_{D_9}-E_{D_9}.
\]

The last two forms are the type-resolved endpoint marginals of \(r^2\), since the squared norm of the actual diameter vector is \(1-r^2\). The mass outside \(EE\) is at most \(2N_D\), which gives the first scalar row below. For the second, put \(A=K/(2R)\), \(c=(1/52)/R^2\). On \(EE\), \(W_M\) contributes at least \(A r^2\) per unit mass. On a mixed pair it contributes at least \(1/104\ge c r^2/2\), while \(D_E=D_D=r^2/2\) per unit mass. A \(D_9,D_9\) pair contributes \(W_M=D_E=0,D_D=r^2\), and \(A>c\). The two rows for either \(M\) are therefore

\[
 2R W_M-K(D-2R^2 N_D)\ge0,\qquad
 W_M-A D_E+(A-c)D_D\ge0 .
\]

The [compiler](compact_e8_singleton_pair.py) scales the first row by 12100 to clear denominators. The [pricing checker](../../scripts/check_compact_e8_singleton_pair.py) evaluates both forms at the exact original-coordinate LP optimum of its selected model. These are necessary conditions for compact nine-chambers. Their arithmetic evaluation on a point establishes separation only for rows with negative slack.
