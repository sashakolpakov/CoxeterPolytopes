# A distribution-independent restriction on the transverse direction at a \(D_9\) vertex

At any finite \(D_9\) vertex choose orthonormal tangent coordinates in which the inward Weyl chamber is \(x_1\ge\cdots\ge x_8\ge|x_9|\). There is one fixed unit direction \(e\), determined by this numbered frame, for which every nonzero tangent vector \(F\) pointing into the chamber satisfies

\[
 (e\cdot F)^2\ge\frac{18}{29}\|F\|^2.
\]

Take \(w=(12,5,4,3,3,3,2,4,0)\), with squared norm 232, and \(e=w/\sqrt{232}\). The first seven extreme rays have initial strings of 1's of lengths 1 through 7 and zero entries thereafter. The last two have eight 1's followed by \(\pm1\). The products of \(w\) with these nine rays are \(12,17,21,24,27,30,32,36,36\). Each is at least 12 times the length of its ray, by squaring integers. Every vector in the chamber is a nonnegative combination of these rays, so the triangle inequality gives \(w\cdot F\ge12\|F\|\). The vector \(w\) is a test direction in tangent space and need not point into the chamber.

For a diameter with tangent \(F\) at this endpoint, take the part \(L\) of the tangent vector toward any other chamber point that is perpendicular to \(F\). Then

\[
 (e\cdot L)^2\le\frac{11}{29}\|L\|^2.
\]

Indeed \(e\)'s orthogonal projection to \(F^\perp\) has squared norm at most \(1-18/29\). These inequalities hold on every sample, including for variable diameter and endpoint-to-mark distances. If a proposed covariance assigns the perpendicular residual the conditional second moment \(s^2 FF^\top/\|F\|^2\), it assigns at least \((18/29)\mathbb E[s^2]\) to this direction. The pointwise upper bound allows at most \((11/29)\mathbb E[s^2]\). This rules out the covariance prescription for any distribution of inward directions with positive residual energy, including ones with entirely different endpoint and wall data. The same argument permits an isotropic residual in \(F^\perp\). The registered Bessel block uses the second physical edge as its test direction; the inequalities above give a separate geometric consequence for the whole \(D_9\) chamber. [Registered endpoint comparison](compact_endpoint_bessel.md)
