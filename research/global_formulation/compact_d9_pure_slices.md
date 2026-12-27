# The pure disjoint second opening

Take the [selected diameter pair](compact_nine_energy_attempt.md) with
the first two entering walls \(W_1,W_2\) pure and disjoint from their
respective released walls. This describes one branch of a \(D_9\)
endpoint. There is no restriction on the other seven closers.

Use the [first-pair calculation](compact_second_pair.md) and the
[pure simple-pair exclusion](compact_d9_pure_simple.md). Then
\(W_1\perp W_2\). Write \(C=\cosh L_2\) and \(t=\tanh L_1\).
With \(W_1=(tp+e_1)/\sqrt{1-t^2}\) and
\(W_2=\sqrt{C^2-1}\,p+C(e_1+e_2)/\sqrt2\), taking the product gives
\(t^2=C^2/(2(C^2-1))\). The two original dotted parameters satisfy
\[
 y_2=\frac{2}{C},\qquad
 y_1^2=2(1-t^2)=1-\frac{y_2^2}{4-y_2^2},\qquad
 (20/61)^2<y_2^2\le 60/79 .
\]
The range uses \(C<6.1\) and the [second time floor](compact_d9_opening_rows.md).
The right side for \(y_1^2\) decreases in \(y_2^2\).
Divide the latter range at \(1/4,25/64,9/16\).
The [worker](../../scripts/check_compact_nine_singleton_slices.py)
uses the closed intervals and the reversed endpoints for the first
parameter. Both are rounded outwards to multiples of \(1/16384\).
A stopped interval remains open. The projection and contact
arguments still require independent author review.
