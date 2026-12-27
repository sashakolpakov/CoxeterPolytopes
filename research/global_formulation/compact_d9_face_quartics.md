# One fourth-moment tensor for every D9 endpoint projection

At the \(D_9\) end of the parent diameter frame write \(f\in\mathbb R^9\) for its wall heights, \(G\) for the spherical Gram matrix and \(u=r^2\) for the squared reciprocal diameter cosine. For a nonempty subset of old walls define the rational homogeneous quadratic
\[
 z_S(f)=f_S^T G_S^{-1} f_S.
\]
The parent records \(\mathbb E[z_S^2]\), \(\mathbb E[z_S]\), and \(\mathbb E[u z_S]\) for each of its 511 nonempty subsets. The full quadratic \(z_\Sigma\) equals \(1-u\) at each observation. It follows that the 1,022 observations
\[
 \left(\mathbb E[z_S^2],\quad\mathbb E[z_S]-\mathbb E[u z_S]\right)_{S}
\]
are all linear evaluations of the single 495-entry symmetric tensor \(\mathbb E[f^{\otimes4}]\). In the mixed endpoint cell use the \(D_9\) side; the equal-type cell uses its exchange-averaged numbering. No assumption about marks, closing-wall labels, diameter, or facet number enters these equalities. [Original projections and face moments](compact_diameter_transverse_mark.md)

The exact checker uses one column per polynomial, first all squares and then all products \(z_\Sigma z_S\), in increasing order of the nine-bit mask within each group. Rows index degree-four monomials according to combinations with replacement of indices 0 through 8. Exact row reduction gives a set of independent columns and expresses each remaining column over the rationals in that basis. Direct multiplication with the original basis columns recovers the entire original matrix. Thus one obtains *all* linear relations among the 1,022 fourth-order observations in these two lists. The leading 511 columns give the rank of the squares alone. Existence of a real tensor in this linear image is necessary; realizing it as the fourth moments of a positive measure on the supported sphere requires additional conditions. The receipt records all coefficients needed to reproduce the equalities.

There is a short identity for the seventh-edge correction. Removing node 6 in zero-based indexing leaves the three mutually orthogonal components with masks \(63,128,256\). Projections onto unions of these components add. Expanding the square of their sum gives
\[
 z_{447}^2=z_{191}^2+z_{319}^2+z_{384}^2-z_{63}^2-z_{128}^2-z_{256}^2 .
\]
Every actual lift satisfies its expectation, regardless of \(r\). The 52-atom common construction supplies the same fourth tensor on all faces. A subsequent repair that changes \(z_{447}^2\) alone among these seven entries fails the identity. [Individual marginal construction](compact_interval_endpoint_primal.md)

The optional tensor repair chooses a rational change in the 495 coordinates. It fixes all original sphere contractions and the target values of the nine singleton and nine complementary face fourth moments. An exact linear fit selects the smallest weighted Euclidean change in the candidate's monomial coordinates. A failed lower bound on a face square supplies another interpolation condition at that boundary. Each candidate must satisfy both its squared-mean lower bound and the original tube inequality for every mask. A passing candidate receives a separate full replay against the frozen scientific parent. These are linear-consistency and relaxation checks. This interpolation does not assert the existence of an atomic chamber law for such a tensor.
