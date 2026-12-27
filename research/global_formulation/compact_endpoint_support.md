# One edge direction and its complementary face

Take the selected chamber and diameter pair of the [Bessel parent](compact_endpoint_bessel.md). At each \(D_9\) diameter endpoint \(p\), use the unit inward second long-stem edge tangent \(d\) and \(F=rq-p\). Write \(x=F\cdot d=(C f)_1/2\) with zero-based indices. The inverse wall Gram \(C\) has \(C_{11}=4\). The second edge exists for at least the time with squared hyperbolic tangent \(64/79\). For \(k=1567/2500\), the rational inequality \(4k^2/(1+k^2)^2<64/79\) therefore puts the point at distance \(2\operatorname{artanh}k\) from \(p\) on the actual second edge. Comparing its distance to \(q\) with the diameter yields \(x\ge k\), and the unit length of \(d\) gives \(x^2\le1-r^2<1\). [Opening floor](compact_d9_opening_rows.md) · [Diameter comparison](compact_bessel_support.md)

Thus the expectation of \((x-k)(1-x)TT^\top\) is positive semidefinite for \(T=(1,r,a,b,x,y)\). Every matrix entry uses already registered moments through degree four. The mixed cell uses its \(D_9\) endpoint and the equal-type cell averages the two orientations.

Let \(z\) be the squared norm of the projection of \(F\) onto the walls retaining this edge. These are the eight walls other than wall 1, corresponding to subset mask 509 in the [face registry](compact_diameter_transverse_mark.md). Their span is exactly \(d^\perp\) inside \(p^\perp\). With \(u=r^2\), Pythagoras gives \(x^2=1-u-z\) pointwise. Squaring this identity and multiplying it by \(u\) give
\[
 \langle x^4\rangle=\langle(1-u-z)^2\rangle,\qquad
 \langle r^2x^2\rangle=\langle u-u^2-uz\rangle .
\]
The two registries also give \(\langle r^4\rangle=\langle u^2\rangle\). Each equality refers to the same oriented occupation before averaging. The original subset registry contains products of \(z\) with \(1,u,W,z\); a cubic formula from \(x(1-u-z)\) would additionally need a recorded \(xz\) product.

These conditions apply at every covered diameter endpoint for every number of facets and every transverse-vertex link. The [registrar](../../scripts/register_compact_endpoint_support.py) tests the normalization on both orientations of the compact eight-dimensional diameter using its genuine edge neighbors. The eight-dimensional diameter comparison uses each edge's own half-length. The rational lower cutoff for dimension nine is checked against its exact \(64/79\) input.

The same child includes both certified endpoint-envelope inequalities for each of the nine wall heights and each of the nine unnormalized dual heights at these two endpoint cells. For a variable supported on \([l,h]\) and a nonnegative pivot \(c\), the polynomial \((t-l)(t-c)^2(t+l+2c)\) is nonnegative throughout that interval. The upper version uses \((h-t)(t-c)^2(t+h+2c)\). Each cubic coefficient vanishes. Their expectations therefore use the existing moments of degrees zero, one, two and four. These 72 scalar cones use their original \(C_{ii}\) normalization; the Bessel identities above use the unit direction. [Marginal support and fourth moments](compact_axial_fourth_envelope.md)
