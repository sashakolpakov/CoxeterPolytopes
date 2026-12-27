# Using the prism comparisons in the order-four search

Use the [same first two openings](compact_d9_sections.md) at the
selected farthest \(D_9\) vertex. In the [orthonormal frame](compact_high_second_hub.md)
write \(x=rq_{\rm far}-p\) at the limiting diameter pair. All
computations below also hold on the defining sequence of interior
centres sufficiently near \(q_{\rm far}\). The strict upper bound
\(X_2<.917\) persists by continuity. The marked height and face
inequalities refer to that single normalized centre.

Put \(q=1+\sqrt2,\ h=\sqrt{q^2-1/2},\ t=q/(\sqrt2 h)\),
\(s=\sqrt{1-t^2}\), \(a=2+\sqrt2,\ b=\sqrt{a^2-1}\),
\(c=\sqrt{3+\sqrt2}/2,\ w=1/(2\sqrt q)\).
For the old inward unit edge directions \(d_i\) write
\(X_i=x\cdot d_i,\ f_1=F(n_1)\). The four vertex heights are
\[
 F(z_0)=a-bX_2,\quad F(z_1)=c F(z_0)-w f_1,\qquad
 F(Z)=(2\sqrt2+3)/\sqrt2-h\sqrt3 X_3,\quad
 F(Y)=sF(Z)+t F(W_1),\quad F(W_1)=(t-X_1)/s .
\]
These follow from the [short edge](compact_d9_four_d8.md) and
[opposite edge](compact_d9_four_opposite.md) formulas. The latter
gives \(Y=sZ+tW_1\) by eliminating \(U\).

For each original direction \(i=4,\ldots,9\) set \(\ell=i\) on
the stem and \(\ell=9\) at either leaf. Let \(P_i=\sqrt{\ell}X_i\).
The common \(D_6\) unit duals use coordinates 4 through 9. For
the \(D_8\) duals the first orthonormal basis vector is
\(-bp-a d_2\) followed by \(e_3,\ldots,e_9\). Indeed this first
vector has square one, is perpendicular to \(z_0,n_1\), and
the difference of \(e_3\) and this vector divided by \(\sqrt2\)
equals \(W_2\). Both spin signs agree with those of \(D_9\).
Thus the two values of minus the functional on these directions are
\[
 X^{(6)}_i=\frac{P_i-\sqrt3 X_3}{\sqrt{\ell-3}},\qquad
 X^{(8)}_i=\frac{b+P_i-(a+\sqrt2)X_2}{\sqrt{\ell-1}} .
\]
For each \(D_8\) axis the [input rows](compact_d9_prism.inc)
use the two individual endpoint tests, the product test and the
[common bound on the mean](compact_d9_four_envelope.md).
The squared tangents and products are rounded down to millionths,
and the losses up. On each \(D_6\) axis use the mean bound and the
point of hyperbolic sine \(27/20\) from \(Y\). At \(Z\) the same
point is guaranteed on axes 6 and 7 by the
[short-edge argument](compact_d9_four_face.md).

For the \(B_5\) face test let \(B\) be the previously established
floor on \(\sum_{j=1}^5 x_j^2\) in this region. Each displayed
lower bound on a direction uses a positive coefficient on \(P_i\).
For \(i=6,7\) replace it by its upper bound
\(\sqrt5 X_5+\sqrt{(i-5)(1-B)}\) by Cauchy. Average the two spin
rows first to remove the signed ninth coordinate. Their coefficients
and bounds coincide by the fork symmetry checked on input, so
the same replacement with \(i=8\) applies to this mean. Writing
it twice is harmless. The other variables use only coordinates
in the projected face. These substitutions do not require \(x\)
itself to lie in the face.

The [driver](../../scripts/check_compact_d9_prism.py) uses a temporary
copy of the archived translation unit. It inserts only the additional
rows after initialization of the original lifted rows, leaving the
original worker inputs intact. The new rules apply only to the
specified order-four branch. They are necessary geometric comparisons
in the wall search. The global SDP input is unchanged. A stopped
search credits no region. Independent geometric review is pending.
