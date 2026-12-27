# Two endpoint frames and their partial transpose

Fix an actual diameter pair in a compact chamber covered by the
[diameter model](compact_diameter_pair.md). In one endpoint cell put
\(T=A^{-1/2}ZB^{-1/2}\), \(u=A^{-1/2}f\), \(v=B^{-1/2}g\).
The projection identities give \(Tv=u\), \(T^{\mathsf T}u=v\),
\(\|u\|^2=\|v\|^2=1-r^2\) and
\(TT^{\mathsf T}=r^2I+uu^{\mathsf T}\), where \(r=\operatorname{sech}\Delta\).
In orthonormal bases starting with the normalized vectors \(u,v\),
\(T\) is the direct sum of 1 and \(r\) times an orthogonal matrix.

For \(\sigma=\pm1\), put \(d_\sigma=r(1+\sigma r)\) and
\(C_\sigma=(1+\sigma r)Z-fg^{\mathsf T}\).
In the same bases, \((1+\sigma r)T-uv^{\mathsf T}\) has longitudinal
entry \(\sigma d_\sigma\) and transverse block \(d_\sigma\) times an
orthogonal matrix. Because \(0<r<1\), dividing by \(d_\sigma\) gives an
orthogonal matrix. Congruence by the two frame square roots and
integration over the cell give
\[
 \begin{pmatrix}
   \mathbb E[d_\sigma] A & \mathbb E[C_\sigma]\\
   \mathbb E[C_\sigma]^{\mathsf T} & \mathbb E[d_\sigma] B
 \end{pmatrix}\succeq0 .
\]

A third inequality uses the same second moments. Index rows by \((i,j)\)
and columns by \((k,l)\), and form
\[
 H_{ij,kl}=\mathbb E[Z_{il}Z_{kj}]+\mathbb E[r]A_{ik}B_{jl}.
\]
Then \(H\succeq0\). Indeed the partial transpose of the rank-one matrix
on the entries of \(T\) transforms by orthogonal congruence under the
two changes to singular-vector bases. With \(T\) diagonal its singleton
blocks are \(s_i^2\), and each unordered index pair contributes the two
eigenvalues \(\pm s_i s_j\). Since the singular values are
\(1,r,\ldots,r\), the smallest eigenvalue is \(-r\).
Adding \(rI\), applying congruence by \(A^{1/2}\otimes B^{1/2}\), and
integrating gives \(H\). All expectations include the cell mass.

The [exact test](../../scripts/check_compact_diameter_frame_transport.py)
uses the registered moment indices and the [rational point for the facet-count model](../../results/compact_distance_20261223/n9/facetcountlinks1sdp/primal1/result.json).
The two orientations of Bugaenko's eight-dimensional diameter pair
give ranks 8, 8 and 57 as controls for the three matrices.

At the original dimension-nine point, all nine matrices are positive
semidefinite in exact arithmetic. Their orders in each cell are 18, 18
and 81. Since the same point already satisfies the registered equations
and cones, these inequalities together with that model cannot certify
infeasibility.
[Original point verification](../../results/compact_distance_20261223/n9/facetcountlinks1sdp/primal1/result.json) · [Additional matrix tests](../../results/compact_diameter_frame_transport_20261225.json)
