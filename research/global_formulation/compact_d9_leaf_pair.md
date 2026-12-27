# Two pure leaf closers under the prefix bounds

Use the [order-four prism](compact_d9_prism.md) and the
[two-foot notation](compact_d9_pure_leaf_chord.md) for two **pure disjoint**
leaf openings. No part of the smaller parameter band from that note
is assumed here. Put \(a=1/y_8,\ b=1/y_9,\ f=\sqrt{4.5-y_8^2}\),
\(g=\sqrt{4.5-y_9^2}\). Thus \(h_8=af,\ h_9=bg\). Use
\(d=ab(fg-3.5)=-T_8\cdot T_9\), and keep \(F=-rq\cdot{}\) and
\(H=rq-p\) throughout. These are restrictions at the selected endpoint.

## Simultaneous support for all the tests

The [section and ambient checks](../../results/compact_nine_prism_20261227/result.json)
give \(E_2\ge.59,\ E_5\ge.91\) where \(E_k=\sum_{i=1}^k H_i^2\).
Here the first bound is weak after passage to the diameter limit.
Use the three blocks \(12,345,6789\), the numbers \(b_j=.59,.32,.09\)
respectively and any \(0<r_1\le r_2\le r_3\). Then
\[
 c\cdot H\le\frac12\sum_j\left(r_j b_j+
                            \|c_{\text{block }j}\|^2/r_j\right).
\]
Indeed the weighted sum of the three actual squared norms is at
most the weighted sum of the three \(b_j\) by summation by parts.
Apply Young's inequality in each block. The checker chooses increasing
positive prices using the successive maxima of the suggested norm
ratios and \(10^{-6}\). For \(v=(e_1+\cdots+e_8)/\sqrt8\) this gives
\[
 H\cdot v\le(\sqrt{1.18}+\sqrt{.96}+\sqrt{.27})/\sqrt8<.915.
\]
In the [smaller band](compact_d9_pure_leaf_chord.md) this already
eliminates a perpendicular bridge with no stem contact. It would
have height \(F(U)>6.60(1-1.0114\cdot.915-.00046)>.42\).
Thus in that band the only remaining attachment is simple at 1.

## The two feet

The sum \(F(T_8)+F(T_9)\) must be at most .84. For a finite
contact above \(1/\sqrt2\), the projected seven-face gives the
stronger bound \(\sqrt{2(1-d)/5}<.35\). The two walls cannot
coincide by their different contacts on the old leaves. If \(d>1\)
the midpoint \((T_8+T_9)/\sqrt{2(d-1)}\) belongs to the chamber
by acuteness and its products against both walls. Its height is
at most one. If an interval straddles 1, both comparisons must
succeed before the checker discards it. Parallel walls are excluded
by compactness.

For the remaining comparisons require \(d>1\). Write \(D=d^2-1\)
and use the actual feet \(E_8,E_9\) and the unit vector
\(U=\kappa(p+xv+ze_9)\) in the plane of the leaves as defined in
the two-foot argument. The checker requires \(x^2+z^2>1\) and
\(P_i=-U\cdot n_i>0\) for both leaves.

If there is no additional wall perpendicular to both \(T_i\),
every other wall except the seven stems has height at either foot
at least \(L=1/(2\sqrt D)\). This follows from the two positive
coefficients of the foot and the gap from zero to \(1/2\) in the
contact spectrum. Here the two \(T_i\) themselves are treated
separately. For any such wall of height \(h\ge L\) the component
along \(U\) is at most \(\sqrt{1+h^2}\). Thus
\(\sqrt{1+L^2}E_i+LU\) satisfies that wall. It satisfies both
\(T_i\) and the stems since they annihilate \(U\).
The mean of the two heights must be at most one.

## When a wall contains the common perpendicular

The only possible wall \(J\) has the stem attachments listed
before the spectral test in the two-foot argument. In the general
band we test all of them afresh. Use \(j\) for the attachment
position and \(\beta\) for its cosine, with \(j=\beta=0\)
for no attachment. Write
\[
 A=\sqrt{1-\beta^2j(8-j)/4},\quad
 J=AU+\sqrt2\beta\left(\sum_{i=1}^j e_i-\frac{j}{8}\sum_{i=1}^8e_i\right).
\]
Test the spectrum of \(A P_i-j\beta/8\) at each leaf and the
upper bound .42 on \(F(J)\). If the unattached option still
survives, this test stops without exclusion.

For a surviving attachment release \(n_7\) at the two feet.
The common unit inward tangent is
\[
 V_0=(e_1+\cdots+e_7-7e_8)/\sqrt{56},\quad
 B=j\beta/\sqrt{28},\qquad V=(AV_0-BU)/\sqrt{A^2+B^2}.
\]
Indeed \(J\cdot V_0=B\), the first six stems annihilate \(V\)
and \(n_7\cdot V<0\). In the two-ray comparison the residual
space is spanned by \(J,n_1,\ldots,n_6\), a common spherical
set. Both endpoints impose
\[
 F(E_i)\le \tau_i X+\sqrt{1-\tau_i^2},\qquad X=rq\cdot V\le1 .
\]
The upper bound on \(X\) follows by projection into \(E_i^\perp\).
The right hand side decreases beyond .708. Thus a lower bound
\(t>.708\) for the larger tangent suffices if the support bound
proves \(F(E_i)-tX>\sqrt{1-t^2}\) for both feet.

For distinct closers use \(t=1/\sqrt d\). For a shared closer
touching both end walls with positive contacts use
\(t=\sqrt{(d+1)/(4d-2)}\). These are precisely the two product
estimates from the [ray calculation](compact_d9_pure_leaf_chord.md#two-rays-at-the-feet).
With a shared closer and one zero contact, let the nonzero one
be \(m\), and let \(b_0\) be the squared residual. Both contacts
cannot vanish, since the closer misses the feet. The larger tangent
is \(d/\sqrt{1+D(1-b_0)/m^2}\). If \(m\ge1/\sqrt2\) the ratio
is at most 2. If \(b_0>0\), then \(b_0\ge1/4\) by inverse positivity.
For a simple bond at 1 or 6 the retained block is \(A_7\), giving
\(b_0\ge7/16\). Use the common ratio bound 3, or \(9/4\) for
these two simple attachments.

Finally when \(m=1/2,\ b_0=0\), the closer is
\(E_i/(2\sqrt D)+\sqrt{1+1/(4D)}V\), where \(T_i\) has zero
contact with it. Neither old leaf is that closer as it would
retain a dotted contact at one foot. The two old leaf contacts
are tested in both orientations, using
\[
 V\cdot n_i=(A\sqrt7/4+B P_i)/\sqrt{A^2+B^2}.
\]

The [checker](../../scripts/check_compact_d9_leaf_pair.py) uses
outward Arb enclosures. An unresolved comparison, including any
contact in the tail above order 20, keeps the branch. A grid cell
is covered only if every alternative fails or all four closed
children are covered. The proof is invariant under exchanging
the two leaves and negating the last coordinate. This justifies
reflection of the upper triangle. Zero entries report unresolved
cells. The full argument still awaits independent author review.
