# A joint length constraint on three actual singleton neighbours

At a marked \(D_6+3A_1\) vertex use the numbered spherical Gram and common tangent projection of the [three-pair comparison](compact_transverse_singleton_neighbours.md). At least one of the three actual singleton edges has \(\sinh L_i\ge1/2\). To prove this, assume all three are shorter. For two *different* nonincident facet normals \(w=dv+u,w'=ev+u'\), write \(c,c'\) for their nonnegative contact vectors against the incident walls and \(D\) for the inverse incident Gram. If \(c^TDc'>0\), it is at least \(1/4\), since positive Coxeter contacts are at least \(1/2\) and every nonzero entry of this particular \(D\) is at least one. Then \(de\ge c^TDc'\ge1/4\) by the chamber wall sign. If the overlap is zero, \(-w\cdot w'=de>0\), so \(de\ge1/2\). Each closing-wall height is at most the hyperbolic sine of the length of the edge reaching it. Thus no two of our three short edges can have different entering walls.

Write \(w=dv+u\) for their common entering wall. On each isolated axis \(c_i=u\cdot d_i>0\) and \(d=c_i\tanh L_i\). The assumed three inequalities \(\sinh L_i<1/2\) give \(c_i^2>5d^2\) on all three axes. Hence \(15d^2<\sum c_i^2\le1+d^2\), so \(d^2<1/14\). A positive \(D_6\) contact contributes at least \(1/2\) and the three singleton contacts contribute at least \(3/4\), already more than \(1+1/14\). If only the three singleton contacts occur, their squared sum likewise cannot be in \((1,1+1/14)\). Three simple contacts give \(3/4\); two simple and one order-four contact give 1. Beyond these alternatives either two contact squares are at least \(1/2\), or one is at least \(\cos^2(\pi/5)>13/20\). The sum then exceeds \(1+1/14\). This covers unbounded finite orders and dotted entries. The contradiction proves the joint edge-length constraint.

Write \(T_i=X_i+Y_i,D_i=X_i-Y_i\), and let \(t=(1-r_0)/2\). For each distinguished singleton \(j\) set \(\mu_j=2t/9,\rho_j=1/10\); on the two other singleton axes use \(\mu_i=4t/9,\rho_i=3/250\). The following inequality holds for every marked link and every compact dimension-nine chamber:
\[
 \sum_{i=6}^8\left[(T_i-\mu_i)^2/\rho_i^2+400D_i^2\right]
 +10^8[(a-a_0)^2+(b-a_0)^2+(r-r_0)^2]
 +100\sum_{k<l}(C_{kl}-C^*_{kl})^2\ \ge 1 .
\]
If the left side is less than one, the Gram gaps identify the full marked diagram, and \(|D_i|<1/20\), \(0\le T_i<\mu_i+\rho_i\), and the three center coordinates lie within \(1/10000\) of their centers. Substitute into the common cap. With \(a_\pm=a_0\pm1/10000,r_+=r_0+1/10000\), the numerator is at most \(2a_+T_i\); the denominator is at least \(A+BT_i^2\), where
\[
 A=2a_-^2-2r_+a_+^2-(1+r_+)(1/20)^2/2,\qquad B=(1-r_+)/2.
\]
Here \(2X_iY_i-r(X_i^2+Y_i^2)=[(1-r)T_i^2-(1+r)D_i^2]/2\). The quotient \(2a_+s/(A+Bs^2)\) increases on the entire interval, by the rational check \(A>B(\mu_i+\rho_i)^2\). Even at its upper end its square is below \(1/5\). All three actual edges would therefore have \(\sinh L_i<1/2\), a contradiction. Integration over each endpoint cell supplies rows using the existing moments. All three choices of distinguished singleton are included.

The [balanced eight-atom assignment](../../results/compact_distance_20261223/n9/transverseSingletons1sdp/balancedFrame1/result.json) violates the row distinguished by axis 6 in the active cell. Its \(T_i\) have variances \(r_0(1-r_0)(8/9,5/9,5/9)\), with the same three variances for \(D_i\). The computed slack is strictly negative after integrating. This rejects its complete degree-two moment vector.

A competing completion keeps the same eight signed orientations, with \(7t/11\) as the common singleton length and \(3t/11\) as the height on the central \(D_6\) wall. The common squared energy stays \(t^2\) since \(7^2+8\cdot3^2=11^2\). Its two larger singleton directions each permit \(\sinh L\ge1/2\) on every atom; all three permit the smaller pair threshold and all earlier fork bounds are kept. This completion concerns the SDP and its tested edge caps.

## Every outgoing edge at the same maximum

This child also keeps a common lower bound on each individual edge, including at links with just one or two components. At a transverse maximum in dimension nine, a pure short edge leaves eight other directions. The [two-cap and orthogonal-long-edge estimates](compact_short_edge_collar.md#eight-remaining-directions-at-a-maximum-in-dimension-nine) and their [complete spherical Gram records](../../results/compact_short_edge_collar_grams_20261226.json) bound its length for every possible rank-eight complement. All nonexceptional edges have \(\tanh L\ge21/100\). Take the smallest certified line-maximum floor over that finite table and round down to a multiple of \(10^{-6}\), calling the result \(\kappa\). Therefore every axis in each cell satisfies
\[
 2(bX_i+aY_i)\ \ge\ \kappa rW.
\]
Here \(rW=r(1-r^2)\sinh^2d(v,pq)\). The inequality follows from the same neighbouring-vertex cap and \((G^{-1})_{ii}\ge1\). The worker checks the global minimum against every table row and records both exact values. Unbounded finite dihedral orders remain represented in the table.

On the numbered \(D_6+3A_1\) event there are four orthogonal components. In that case a pure short edge would force three mutually orthogonal directions with \(\sinh L>2\) in the three other components. Their three individual squared-direction costs exceed \(3/8\) each and violate the joint unit-vector budget. Thus every axis satisfies the stronger \(21/100\) tangent floor. Without any fixed-link assumption, a second set of rows is
\[
 2(bX_i+aY_i)+42\sum_{k<l}(C_{kl}-C^*_{kl})^2\ \ge\ (21/100)rW .
\]
On another numbered Gram at least one entry differs by at least \(1/10\), so the penalty is at least \(42/100\). The radius identity gives \(rW=2ab-r(a^2+b^2)-r(1-r^2)\le2\), and the remaining left-hand terms are nonnegative. These two nine-axis families contribute 54 rows over the three cells in addition to the nine triple-edge comparisons.
