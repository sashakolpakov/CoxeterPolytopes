# Simultaneous tangent Grams and the endpoint witness

For a fixed dimension-nine chamber use the endpoint and transverse notation of the [three-frame model](compact_diameter_transverse_mark.md). Orthogonally project all vectors
\[
 rn_1,\ldots,rn_9,\quad re_1,\ldots,re_9,\quad-rp,-rq
\]
to the Euclidean tangent space \(v^\perp\). Their Gram has the following diagonal wall blocks, wall cross block and two remaining columns:
\[
 r^2 A+hh^T,\qquad r^2B+kk^T,\qquad -rZ+hk^T,
 \qquad
 \begin{pmatrix}-ah & rf-bh\\ rg-ak &-bk\end{pmatrix}.
\]
The final \(2\)-by-\(2\) block has diagonal \(a^2-r^2,b^2-r^2\) and off-diagonal \(ab-r\). Each entry uses existing first and second moments. The full averaged matrix must be positive semidefinite.

For each \(w=p+q\) and \(w=p-q\), form the Lorentz reflection \(R_w(x)=x-2(x\cdot w)w/(w\cdot w)\). For \(p+q\) the reflection takes \(q\) to \(-p\); for \(p-q\) it takes \(q\) to \(p\). In both cases every reflected normal \(R_w(e_j)\) therefore lies in \(p^\perp\). Take the joint Gram of \((n_i,R_w(e_j))\) in that Euclidean space and multiply by the positive \(r(1\pm r)\), using the upper sign for \(p+q\). This gives two further positive semidefinite matrices per endpoint cell,
\[
 \begin{pmatrix}
 (r\pm r^2)A & fg^T-(1\pm r)Z\\
 gf^T-(1\pm r)Z^T &(r\pm r^2)B
 \end{pmatrix}.
\]
They use only moments already present in the two-end parent. They do not require a comparison with higher dimensions.

The [pricing script](../../scripts/price_compact_transverse_ambient_gram.py) also tests the incidence inequalities \((Z_{ij}+r)a\ge r(h_i-k_j)\) and \((Z_{ij}+r)b\ge r(k_j-h_i)\). On a shared wall both sides are zero. Otherwise \(Z_{ij}\ge0\), while \(0\le h_i\le a\) and \(0\le k_j\le b\). The parent's [external-height estimates](compact_diameter_pair.md#heights-of-external-walls) apply to each of the nine marked normals at each endpoint. At \(D_9\) they give \(l_i^2-(7/20)r l_i\ge0\). At \(E_8+A_1\), at most one of the distinct external walls can have height in \((0,r/2)\), so \(r^2/16+\sum_{i\in S}(l_i^2-r l_i/2)\ge0\) for every subset \(S\). Use \(m\) at the opposite endpoint.

## A finite random-frame realization for all the parent pair moments

The chosen [sphere-supported endpoint point](../../results/compact_distance_20261223/n9/radialSphere1sdp/sphereSupported1/result.json) uses the 52-atom height law and fixed \(r=1/10000\). It records exact verification of all 10,201 entries of the pair moment matrix. One can realize these particular pair moments on actual Lorentz normal frames. Let \(E=1-r^2\), use the given hyperbolic endpoints at that separation, and sample independent height vectors \(F,G\) from the stored law. Each has \(F^TA^{-1}F=E\), so an orthogonal choice of spherical wall frame realizes its scalar products with the axial unit tangent. The transverse components of these normals in \(\operatorname{span}(p,q)^\perp\) have Gram \(A-FF^T/E\) at one end and \(B-GG^T/E\) at the other. This follows by subtracting each rank-one axial projection.

In orthonormal transverse bases choose the relative isometry \(O\) by choosing a uniform cyclic shift of eight coordinates and eight independent signs. Then \(\mathbb E O_{ij}=0\) and \(\mathbb E O_{ij}O_{kl}=\delta_{ik}\delta_{jl}/8\). Different rows have independent signs, and equal rows have one nonzero entry with uniform column. The shared Lorentz line contributes \(F_iG_j/E\) to \(Z_{ij}\). The transverse contribution has conditional mean zero and conditional covariance
\[
 \frac{r^2}{8}(A_{ik}-F_iF_k/E)(B_{jl}-G_jG_l/E)
\]
between index pairs \((i,j)\) and \((k,l)\). Averaging over the independent height draws exactly gives the first and second pair moments constructed in [the completion routine](../../scripts/complete_compact_diameter_pair.py) and [checked from the stored atoms](../../scripts/check_compact_radial_supported_primal.py). In particular all quadratic inequalities valid merely for pairs of Lorentz frames with these axial heights hold on this moment point. This construction does not impose inter-frame Coxeter angles or a common compact intersection of the half-spaces. Those conditions can distinguish the point, even though the frame realization accounts for its unconditioned moments.
