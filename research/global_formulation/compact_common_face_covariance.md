# Four common facets constrain the endpoint height moments

Fix the two diameter endpoints \(p,q\) and one vertex \(v\) farthest from their complete line as in the [transverse lift](compact_diameter_transverse_mark.md). Consider the cell where both endpoint links have diagram \(D_9\). Number the nine facets at each vertex using the parent conventions. The two numberings can differ even on a shared facet.

Suppose four pairwise orthogonal facets at \(v\) also contain \(p,q\). At \(p\) they correspond to some independent four-element set \(S\) in the \(D_9\) tree. For its incident unit normals \(n_j\) put \(f_j=-r q\cdot n_j\), where \(r=1/\cosh d(p,q)\). Thus \(f_j=0\) on \(S\). The vector \(z_f=(1,f_0,\ldots,f_8)\) is supported on the constant coordinate and the five remaining coordinates. Reversing the roles of the endpoints gives the same assertion for \(z_g\), possibly with a different independent four-set.

The [rational certificate](../../results/compact_endpoint_face_patterns_20261226.json) supplies a symmetric matrix \(P\) of order ten under the key `0,2,4,5`. For each of the 19 independent four-sets, the complementary principal submatrix including the constant coordinate is positive semidefinite. The check uses the coefficients of \(\det(tI+P_{S^c})\), with the constant index included in the compression. The eigenvalues are real. Nonnegative coefficients and a positive leading coefficient rule out a positive root, hence a negative eigenvalue. The compressed forms therefore give \(z_f^TPz_f,z_g^TPz_g\ge0\) for every such configuration. The same matrix works for all possible ways of identifying the common facets at each endpoint.

## An inequality for every marked chamber

For each four-set \(I\) in the marked frame, set \(r_0=1/10000\), \(K=1+\sum_{i,j}|P_{ij}|\) and
\[
 B_I=4(r-r_0)^2/r_0^2+
 36\sum_{i\in I}(l_i^2+m_i^2)/r_0^2+
 4\sum_{i<j\in I} C_{ij}^2.
\]
Here \(l_i,m_i\) are the scaled heights of the marked wall at the two endpoints, and \(C_{ij}\) is minus the marked wall Gram entry. For every chamber in this cell,
\[
 \tfrac12(z_f^TPz_f+z_g^TPz_g)+K B_I\ \ge\ 0 .
\]
Indeed, \(B_I<1\) implies \(r>r_0/2\), all eight marked heights are below \(r_0/6<7r/20\), and all six interfacet magnitudes are below \(1/2\). The [external-wall height gap at a \(D_9\) vertex](compact_diameter_pair.md#heights-of-external-walls) makes all four walls incident at each endpoint. The Coxeter angle spectrum makes the four mutually orthogonal. Hence the compression argument applies. If \(B_I\ge1\), all coordinates of \(z_f,z_g\) belong to \([0,1]\), so either quadratic form is at least \(-\sum|P_{ij}|\). This proves the inequality also in that case. Everything is quadratic in existing coordinates. Taking expectations yields 126 affine scalar rows, with zero contribution from the other diameter cells. The proof applies to any number of chamber facets and any spherical marked link.

The three [parent witnesses](../../results/compact_three_frame_incidence_20261226.json) have identical endpoint moment matrices and \(B_{\{0,2,4,5\}}=0\) in expectation. Their common exact endpoint price is negative. Linearity therefore excludes their entire convex hull. The same computation obtains a second certificate for the induced five-node diagram on indices \(0,1,2,4,5\), with 31 embeddings, for the two witnesses sharing all five facets. The four-facet certificate alone suffices for the hull. A perturbation which frees the four marked walls at the endpoints can leave this face of moment space. [Rational perturbation](compact_rotated_d6_mark.md)
