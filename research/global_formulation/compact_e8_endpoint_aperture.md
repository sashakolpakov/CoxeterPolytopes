# Angular concentration at both possible diameter endpoint types

Let \(F\) be the nonzero tangent projection of the remote diameter endpoint scaled by \(r=\operatorname{sech}\Delta\). At either allowed endpoint type there is a fixed tangent unit vector \(e\), depending only on the numbered link, with \((e\cdot F)^2>\|F\|^2/2\). The \(D_9\) chamber gives the stronger constant \(18/29\). [Nine-generator proof](compact_d9_axial_aperture.md)

For \(E_8+A_1\), denote the eight inward duals of the simple \(E_8\) normals by \(g_i\), with Gram matrix \(C\). The [exact checker](../../scripts/check_compact_endpoint_angular_apertures.py) takes a positive rational combination of the \(g_i\) and verifies that its normalization \(v\) has scalar product at least \(5/6\) with each normalized generator. Consequently \(v\cdot x\ge5\|x\|/6\) for every \(x\) in their nonnegative span.

Write \(s\) for the singleton component of \(F/\|F\|\). The diameter comparison at an actual \(E_8\) edge gives an axial component greater than \(1/\sqrt5\); indeed the squared edge time exceeds \(3/5\). Since \(\|F\|<1\), the \(E_8\) part of \(F/\|F\|\) has norm at least \(1/\sqrt5\). Thus \(0\le s\le2/\sqrt5\). Let \(h\) be the inward singleton unit vector and set \(e=(\sqrt3 v+h)/2\). Then

\[
 e\cdot F/\|F\|\ge (5\sqrt3/12)\sqrt{1-s^2}+s/2\ge 5\sqrt3/12.
\]

The last function is concave and its two endpoint values are \(5\sqrt3/12\) and \((1+5\sqrt3/12)/\sqrt5\). Squaring gives the endpoint constant \(25/48\). [Compact endpoint edge bounds](compact_e8_bounded_star.md)

Every vector perpendicular to the diameter tangent has squared projection onto this same \(e\) at most \(23/48\) of its squared norm at \(E_8+A_1\), and at most \(11/29\) at \(D_9\). This precludes a proposed conditional covariance proportional to \(FF^\top\) for a positive-energy perpendicular displacement, for any distribution of the original directions at either endpoint type. A genuine perpendicular covariance can satisfy both bounds.
