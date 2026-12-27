# Fixed subsegments at opposite diameter endpoints

Fix the diameter pair in the [joint endpoint occupation](compact_diameter_pair.md). Use its two surviving frame types and the associated [half-edge lower bounds](compact_half_edge_support.md). Every fixed-nine chamber in that scope supplies the same chosen vertices \(p,q\), the two arrays of incident normals, and their common cross Gram. The reverse of an equal-type pair uses the exchange identification of the registered occupation. A mixed pair uses its original ordering.

Let \(n_a,e_b\) be the outward unit normals. Write \(C,D\) for the inverse spherical Gram matrices. The inward unit tangent along edge \(i\) at \(p\) is \(-V_i/\sqrt{C_{ii}}\), where \(V_i=\sum_a C_{ia} n_a\). Indeed \(V_i\cdot n_a=\delta_{ia}\), and \(V_i^2=C_{ii}\). Define \(U_j\) in the same way at \(q\).

Let \(w_i\) be the certified lower bound for \(\tanh(L_i/2)\) at the left endpoint. Choose the greatest multiple \(k_i\) of \(10^{-6}\) with \(k_i\sqrt{C_{ii}}\le w_i\) and \(k_i\ge0\). Put
\[
 c_i=\frac{1+C_{ii}k_i^2}{1-C_{ii}k_i^2},\qquad
 s_i=\frac{2k_i}{1-C_{ii}k_i^2},\qquad P_i=c_i p-s_iV_i .
\]
These coefficients satisfy \(c_i^2-C_{ii}s_i^2=1\). The hyperbolic time of \(P_i\) has half-tangent \(k_i\sqrt{C_{ii}}\), so \(P_i\) belongs to the actual edge segment. At the other end use the corresponding \(h_j,v_j\) and \(Q_j=h_jq-v_jU_j\). The \(D_9\) nine directions and the eight directions in the \(E_8\) component have positive floors in the half-edge support table. At the singleton use the [two-ray bound](compact_e8_bounded_star.md), which gives \(\tanh L>1/26\) and hence \(\tanh(L/2)>1/52\).

Write \(r=1/\cosh d(p,q)\), \(f_a=-r q\cdot n_a\), \(g_b=-r p\cdot e_b\) and \(Z_{ab}=-r n_a\cdot e_b\). Direct expansion gives the following common observation for each of the 81 pairs:
\[
 K_{ij}=-rP_i\cdot Q_j
 =c_i h_j-h_j s_i(Cf)_i-c_i v_j(Dg)_j+s_i v_j(CZD)_{ij}.
\]
Both points lie in the chamber. Their hyperbolic distance is between zero and the selected diameter, hence \(r\le K_{ij}\le1\). Integration gives two affine rows per pair on the original first moments. Integrating \((K_{ij}-r)(1-K_{ij})\ge0\) also uses the original second moments. All three rows homogenize with the same cell mass and allow a zero-mass cell.

All 162 slacks at an event are nonnegative at once. Thus the integrals of products of any two slacks are nonnegative, including when they refer to different edge pairs. Given any slack \(L\), the event vector \((r,C^{1/2}f)\) has Euclidean norm one. The integrated vector weighted by \(L\) has norm at most \(\int L\). The same inequality at the other end uses \(D,g\). These two conditions are second-order cones on moments of degree at most two.

The earlier [interior-edge pricing](../../scripts/check_compact_diameter_interior_edge_probes.py) paired only the first two fixed directions at \(D_9\). The [two-face test](../../scripts/check_compact_d9_compulsory_face_probe.py) added an interior face point. The [two-star test](../../scripts/check_compact_two_edge_stars.py) also used points conditional on shared closing walls for a specific old \(D_9,D_9\) assignment. The all-direction comparison here uses the registered occupation in each of the three unordered type cells. It covers all 81 positive-length pairs in each cell.

The [reproduction worker](../../scripts/check_compact_opposite_edge_probes.py) prices exact archive matrices, including the interval-product row. Its full-products option also prices the other slack products and the two weighted norms. The eight-dimensional control verifies the diameter of the real fixture against all 820 vertex pairs. It constructs the 16 probes at its two \(E_8\) ends, tests every original facet inequality and the unit norms, and compares all 64 expanded cross-Gram expressions with the corresponding direct Lorentz products. The dimension-nine bounds on other frame types use the inherited sources above.
