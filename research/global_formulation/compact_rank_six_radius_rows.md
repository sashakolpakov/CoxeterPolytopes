# Original-coordinate radius comparisons for all numbered \(B_6+3A_1\) and \(E_6+3A_1\) links

For either spherical link the [rank-six calculation](../../results/compact_close_line_rank_six_types_20261226.json) gives \(\sinh^2R<90\) at a vertex farthest from the complete diameter line. In the [registered marked coordinates](compact_all_label_radius.md), put \(A=90r(1-u)-rW\). On a matching vertex, \(A>0\). On every marked vertex \(A\ge-2\) by the universal diameter identity. Each numbered inequality below uses only original first and second marked moments after averaging.

For \(E_6+3A_1\), let \(t_e=1/2\) on the five required bonds, zero on the remaining pairs. The comparison is
\[
 A + 200\sum_e(C_e-t_e)^2\ \ge0 .
\]
If there is a discrepancy, some \(|C_e-t_e|>1/5\), since the first finite magnitudes after zero and \(1/2\) are \(\sqrt{1/2}\) and \(\cos(\pi/5)\). Thus every nonmatching chamber satisfies the inequality and a true match incurs zero penalty.

For \(B_6+3A_1\), let \(d\) denote the distinguished terminal bond of order four, and let \(t_e=1/2\) at the four simple bonds, zero at the remaining ordinary pairs. The following expression has rational coefficients:
\[
 A + 200\sum_{e\ne d}(C_e-t_e)^2 + 4(1-2C_d^2)\ \ge0 .
\]
If the ordinary pairs all match, removing the terminal vertex leaves \(A_5+3A_1\). The inverse Gram diagonal at the chain endpoint is \(5/3\). The Schur complement for the terminal node therefore requires \(C_d^2<3/5\). Since \(\cos^2(\pi/5)>3/5\), the only admissible costs are \(0,1/4,1/2\). The final term then equals \(4,2,0\), respectively. It vanishes exactly on the \(B_6\) match. If one ordinary pair differs, the sum of squares contributes more than 8, while \(4(1-2C_d^2)>-4\) by sphericity. Thus the total penalty is nonnegative everywhere and at least two on a mismatch.

For a cell of mass \(m>0\) with deterministic \(D_6+3A_1\) Gram data each ordinary discrepancy costs \(50m\). There are \(9!/3!/2=30{,}240\) labelled \(E_6\) diagrams and \(9!/3!=60{,}480\) labelled \(B_6\) diagrams. For \(E_6\) the two length-two arms can be exchanged, while the distinguished double bond fixes the orientation of the \(B_6\) path. The [pricing worker](../../scripts/price_compact_rank_six_radii_at_d6.py) generates every injection, verifies these orbit multiplicities and recovers the \(D_6\) tree and zero variances from the saved moment coordinates. It checks the minimum using all labelled diagrams, then prices the actual minimizing pattern directly in the original moments. The resulting minimum penalties are \(100m\) for \(E_6\) and \(54m\) for \(B_6\). Each of the two zero-mass cells has zero radius term and zero first and second Gram moments. These supplementary prices test the \(272{,}160\) individual inequalities at the specified point.
