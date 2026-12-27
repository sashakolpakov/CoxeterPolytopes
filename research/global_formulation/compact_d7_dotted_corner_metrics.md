# Common exterior products at the four marked \(D_7\) corners

Use the [four-corner partition](compact_d7_dotted_corner_owners.md) in the two-dotted-pair quadrilateral with fifteen original facets. The [marked opening](compact_d7_polygon_return.md) gives \(1<\chi=-n_1\cdot w_1\le8/7\). This calculation applies to three fixed return classes: \(v\) attaches at the old long tip and is perpendicular to both endwalls, or \(v\perp K,n_1\) and has label two or three to \(w_1\). The existing mask test gives respectively 75, 117 and 90 partitions among at most four exterior owners.

At a vertex let \(R\) be the nine incident normals, \(C_R=G_R^{-1}\), and \(\alpha_U=-G_{R,U}\) for an exterior normal \(U\). The orthogonal complement of \(R\) is the timelike line through its vertex. Each exterior normal pairs strictly negatively with that same vertex. Thus, with \(D_{R,U}=\alpha_U^{\mathsf T}C_R\alpha_U-1>0\), for every pair of distinct exterior normals one has
\[
     U\cdot V=\alpha_U^{\mathsf T}C_R\alpha_V
                   -\sqrt{D_{R,U}D_{R,V}} .
\]
The same equation holds when one exterior normal is replaced by the omitted pure endwall. The four physical \(U\cdot V\) computations must have a common value in the Coxeter spectrum. The product with the omitted endwall is also already constrained by the single side-label choice for \(U\). Its only unknown contact with the vertex frame is \(\chi\) to the retained endwall. These tests work at every corner where the inputs have finite enclosures. A corner with an unbounded input for either exterior is skipped for that pair. The other omitted side \(n_2\) or \(v\) has the unbounded mutual dotted contact and is omitted from this comparison.

In the two classes with \(v\perp n_1,w_1\), write \(C=G_K^{-1}\), \(\beta=-G_{K,U}\), \(\delta=-G_{K,v}\), \(d=-U\cdot v\), and \(\rho^2=1-\delta^{\mathsf T}C\delta\), equal to \(1\) or \(1/2\). The unit projection of \(v\) off \(K\) is perpendicular to the endwall plane. The projection of \(U\) on that plane therefore has square \(-D'\), where
\[
 D'=\beta^{\mathsf T}C\beta-1+
            (d+\beta^{\mathsf T}C\delta)^2/\rho^2.
\]
For the physical end contacts \(a=-n_1\cdot U,b=-w_1\cdot U\), the inverse of the two-end Gram gives \(D'(\chi^2-1)=a^2+2\chi ab+b^2\). The positive root is \(\chi=(ab+\sqrt{(D'+a^2)(D'+b^2)})/D'\). It increases with the contacts and decreases with \(D'>0\). Every such enclosure uses the same \(\chi\), including when another facet is selected later. If \(d\) is unbounded or the lower endpoint of \(D'\) is zero, this refinement is skipped.

The [checker](../../scripts/check_compact_d7_dotted_corner_metrics.py) reconstructs every multi-axis spatial and side-label choice, recovers the original mask and partition counts, and tests the resulting candidates with the rational vertex inverses. All nonzero bonds inside these vertex frames are simple. Contact intervals are outward-rounded at denominator \(2^{42}\); the symbol for order at least six covers \([\sqrt3/2,1]\), and a dotted contact covers \([1,\infty)\). Each projected squared timelike length may use zero as a lower interval endpoint. A bound with no positive upper endpoint cannot describe an actual exterior normal at this vertex. For the Gram spectrum the same high-order interval is a permitted relaxation. The pure Lambert quadrilateral at \(\chi=9/8\) gives an independent control: at its \(n_1,n_2\) corner the products of the omitted \(w_1,v\) computed from the two profiles enclose their actual value zero. [Control Gram](compact_d7_lambert.md)

Single-axis owners retain their unrestricted mask allowance without metric tests. Wall pairs with all four comparisons skipped also remain eligible. The checker supports partition-index slices and a per-partition assignment cap. It distinguishes a completed exclusion, a surviving relaxed assignment, and a partition interrupted by that cap. The last status does not imply exclusion. Consequences for full branches require every partition to have completed.
