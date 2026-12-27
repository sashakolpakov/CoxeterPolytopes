# Weighted height moments at both types of diameter endpoint

Use the mutually exposed pair of [diameter endpoints](compact_diameter_pair.md).
At either endpoint write \(A\) for the unit Gram of the incident outward
normals, \(C=A^{-1}\), \(f_i=-r\,q\cdot n_i\) and \(r=1/\cosh\Delta\).
The joint lift gives \(f\geq0\), \(r\leq1/11\) and
\(f^\top C f=1-r^2\). The original flow mass, heights and height products
of each type are precisely the contributions of that type after averaging
over the two orientations. No part of the construction uses a facet count
or a finite-label cutoff.

For both types use the affine nonnegative weight
\[
 L=\sum_i b_i f_i-9958/10000,\qquad b_i\geq\sqrt{C_{ii}}.
\]
Indeed, the triangle inequality in the \(C\)-norm gives
\(\sum_i b_i f_i\geq\sqrt{1-r^2}\geq\sqrt{120/121}>9958/10000\).
The coefficients \(b_i\) round the square roots upward to a grid of
\(10^{-7}\).

The remaining weights use the initial segment of an actual edge at the
same endpoint. For axis \(j\), put \(V_j=\sum_i C_{ji}n_i\), \(d=C_{jj}\).
Given rational \(u>0\) with \(du^2<1\), set
\[
 c=\frac{1+du^2}{1-du^2},\qquad s=\frac{2u}{1-du^2}.
\]
Then \(cp-sV_j\) is a unit future point at squared time \(ds^2/c^2\).
If that time is less than the squared hyperbolic tangent of the edge
length, this point is on the closed edge. Its distance to \(q\) is at
most \(\Delta\), so \(L=1-c+s(Cf)_j\geq0\).
For \(D_9\) take the first two axes in flow order. Their respective
squared-time floors are \(1/2\) and \(64/79\);
use \(u=2928/10000\) and \(313/1000\).
[Two opening times](compact_d9_opening_rows.md)

For \(E_8+A_1\), every one of the eight \(E_8\) axes has squared-time
floor \(1/\varphi\). The rational \(309/500\) is strictly smaller since
\((309/500)^2+309/500<1\). On each axis choose the largest
multiple \(u\) of \(10^{-4}\) satisfying \(du^2<1\) and
\(ds^2/c^2<309/500\). The singleton contributes through the
orthant weight. [Eight opening times](compact_e8_opening_rows.md)

For any weight above define \(a=\int L\) and \(y=\int Lf\) on the full
marked occupation of this type. Nonnegativity and the triangle inequality
give \(\|y\|_C\leq\int L\|f\|_C\leq a\). Thus
\[
 \begin{pmatrix}a&y^\top\\y&aA\end{pmatrix}\succeq0.
\]
This includes zero mass and zero weighted mass. All entries are affine
in the existing moments. The twelve matrices cover both types and
every listed edge on all such marked chambers. Since the retained
one-endpoint input occurs in the [endpoint union](compact_diameter_retained_union.md),
its independently verified reduced model permits a smaller search for
dual multipliers. Each retained diagonal and each exact rational test
vector against a new matrix is a necessary linear inequality.
Zero multipliers on the other cones preserve the implication of an
exact contradiction. A point passing these linear tests establishes
feasibility only for the rows actually checked.
