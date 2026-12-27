# Four exterior facets active on the sixteen endpoint axes

Suppose exactly four distinct original facets close the sixteen specified rays at the two ends of an \(E_8\) edge in a compact nine-dimensional chamber. Other original facets may truncate interior directions between the rays. Write \(K=E_8\), \(C=G_K^{-1}\) for its inverse unit Gram, \(s_0,s_1\) for the perpendicular endpoint walls and \(h=\cosh L>1\) for their common edge length parameter.

## Exact endpoint partitions

For an exterior facet \(w\) let \(\beta_w=(-w\cdot n_i)_{i\in K}\), \(b_e=-w\cdot s_e\), and \(D_w=\beta_w^{\mathsf T}C\beta_w-1\). A direction \(j\) at end \(e\) closes at \(w\) if and only if \((K-j)+s_e+w\) is spherical. The forward implication is the finite vertex link. Conversely a spherical subset gives a face of the acute-angled chamber, and here it has rank nine. Its vertex is on the edge defined by \((K-j)+s_e\) and differs from its known endpoint on \(n_j\). The other endpoint of that edge is unique. In particular the masks partition the eight directions at each end. The two masks of the same wall are nested: by taking the Schur complement over \(K-j\) and the perpendicular singleton, membership is equivalent to

\[
 b_e^2+\beta_{w,K-j}^{\mathsf T}G_{K-j}^{-1}\beta_{w,K-j}<1.
\]

The [previous exact cover](../../results/compact_e8_exterior_cover_20261225.json) lists every possible unrestricted deletion mask \(J\) of size at least two. Its analysis of dotted and high bonds covers all orders. If the union of the two endpoint masks of one wall contains at least two axes, that wall has no dotted bond to \(K\). Every ordinary bond of order at least six must be at a leaf \(i\). Deleting its neighbor \(j\) must isolate the dihedral pair \(i,w\), so \(w\) may touch only \(i,j\). A second available deletion must remove \(i\), at which time the old \(j\) still has neighbors. Its contact with \(w\) has order at most five. These complete the high-order templates. For the bounded old labels the checker rebuilds only extensions with a potentially spherical deletion of each node in a previously available mask of size at least two. Erasing other contacts weakens the finite diagram test and gives a complete prefilter. The old receipt also bounds the possible nonorthogonal-end masks. Additional assignments retained by the relaxed tests can only enlarge the search.

The checker treats an end bond of order 2 through 6 individually, the full tail of orders \(m\ge7\) by the diagram symbol 7 and a weight interval \([9/10,1]\), and a dotted end bond by \([1,\infty)\). Sphericity for the high tail means precisely an isolated dihedral component. A facet whose combined masks use just one axis is allowed all its possible appearances at one or both ends and its metric data are dropped. Every allowed four-way partition uses at least [three active walls at each end](compact_e8_two_closers.md). The algorithm selects the owner of the least uncovered bit at each step, so it can check partitions up to interchanging the two ends.

## Local determinants with one edge length

The Gram determinant divided by the determinant of its retained nonsingular principal block is the determinant of its Schur complement. Here the two disjoint endpoint walls are perpendicular to \(K\), and their normals span its complementary Lorentz plane. At end \(e\) the projection of \(w\) to that plane has components \(-b_e\) along \(s_e\) and \(+\sqrt{D_w+b_e^2}\) along its future unit endpoint. Applying the local determinant identity to two exterior walls at the same endpoint yields

\[
 g_{uv}=\beta_u^{\mathsf T}C\beta_v+b_{u,e}b_{v,e}
            -\sqrt{(D_u+b_{u,e}^2)(D_v+b_{v,e}^2)} .
\]

Both endpoints must give the same original Coxeter Gram entry for each pair of distinct exterior facets. The actual feet of the timelike projections lie on the common edge. Resolving the two heights along that edge gives

\[
 h=\frac{b_0b_1+\sqrt{(D_w+b_0^2)(D_w+b_1^2)}}{D_w},
 \qquad
 b_e=\sqrt{(D_w+b_{1-e}^2)(h^2-1)}-h b_{1-e}.
\]

These are the [two-end Lorentz determinant identities](compact_e8_two_end.md). The first expression increases in the two nonnegative \(b\)'s and decreases in \(D\), by the hyperbolic addition formula with \(\sinh(x_e)=b_e/\sqrt D\). The second increases in \(D,h\) and decreases in \(b_{1-e}\) for \(h>1\). The checker intersects the four common length enclosures, tightens the actual end contact intervals at that common length, then intersects the two enclosures for \(g_{uv}\) with \(\{0,-1/2,-1/\sqrt2,-(1+\sqrt5)/4,-\sqrt3/2\}\cup(-\infty,-9/10]\). Endpoint weights can be unbounded at an inactive end. Its test is skipped whenever these identities give no finite upper bound. Every operation uses outward-rounded rational arithmetic on a fixed dyadic grid. Complete disjointness is sufficient to rule out a candidate.

The [checker](../../scripts/check_compact_e8_four_closers.py) processes all partitions once for arbitrary \(h\) and again under \(h\le13/12\). It records one surviving assignment per partition and all partitions it excludes. A surviving partition meets the tests at their stated resolution and relaxation. Further tests would be required to prove that exact labels and a common Gram matrix realizing it exist. The H8 control uses the two finite-label exterior facets at the saved \(E_8\) vertices, whose actual mutual product is zero. The known forbidden two-closer pair is checked separately.
