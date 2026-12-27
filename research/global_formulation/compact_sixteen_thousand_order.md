# A finite cutoff of 15,999 on the second-largest released order

The [joint support catalogue](../../results/compact_bounded_diameter_stars_20261226.json) and [certified limiting minors](../../results/compact_two_released_order_cutoff_20261226.json) imply a tighter bound with the same data. Suppose two finite released orders are both at least \(m=16000\).

The notation and compulsory ridge direction are from [the bounded star](compact_e8_bounded_star.md). Since the released contact \(\gamma\) exceeds \(0.99\), \(h^2=\beta^TC\beta-1 \ge0.99^2 C_{ii}-1\). Thus \(h>.97\) at \(D_9\) and \(h>1.7\) at \(E_8\). The estimates for \(U_i=(n_i+w_i)/h_i-p\) give

\[
 \|U_i-x\|\le \sqrt{2\pi/(mh_i)}+
 \frac{(\pi/m)^2}{2h_i}+\frac{(\pi/m)^2}{2h_i^2}
 <\begin{cases}.021&D_9,\\ .016&E_8.\end{cases}
\]

In the two types write \(u=.021,.016\) and \(H^2=56,240\), respectively. Then \(2u^2<1/(2H^2)\) forces all four cross contacts to vanish, and \(2u<1/(2H)\) forces equal supports on the remaining old nodes. The direction error \(\|e_i-x\|\le u\) is also less than \(1/\sqrt{\max C_{ii}}-1/9\) in either frame. The proof bounding all retained orders by 3054 still applies. The \(E_8\) cutoff on perpendicular-to-singleton incoming mirrors is below 13600, so the high-order \(E_8\) cases still have nonright singleton contact. Consequently exactly the same two-covector list is a necessary superset, including its original retained-label sweep.

For \(\gamma\) between its actual value and one, \(\|U_i\|<\sqrt2,\ \|v_i\|/h_i<\sqrt{10}\) with \(v_i\) the spatial part of \(w_i\). Differentiating \(U_i=(v_i+n_i)/h_i\) gives \(\|U_i'\|\le24(1+\sqrt{20})<132\). Thus the [coincident-limit argument](compact_single_unbounded_released_order.md) excludes these rows already for \(m=16000\).

The remaining rows in \(D_9\) are on the fork pair 7,8, with \(h_i h_j<18\) and \(h_i,h_j>1.8\). In \(E_8\) they are on the pair 5,7 with inverse diagonals 28 and 16, so \(h_i h_j<85\) and \(h_i,h_j>3.8\). These bounds hold also at the limiting released cosines. The distinct-limit separation from a minor in the original checker used \(h_i h_j<240\), so each saved positive lower bound may be multiplied by \(240/18\) or \(240/85\), respectively. On the other hand, if both actual orders exceed \(m-1\), the exact four-zero identity and the derivative estimate give

\[
 \|U_i(1)-U_j(1)\| \le \frac{\sqrt{20}}{m\,\min(h_i,h_j)}+\frac{1320}{m^2}.
\]

For every distinct limiting row the verified lower bound exceeds this upper bound. This excludes a pair of orders at least 16000 in both endpoint types. The computation strengthens a necessary restriction on the entire compact nine-dimensional family under its marked-endpoint reduction. A single branch with an unbounded finite released order remains.
