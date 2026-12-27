# A gap in the contact of the two pure leaf walls

Suppose both leaf openings are pure and disjoint in the order-four
branch, so \(a,b>1\). Use the
[same notation and support inequality](compact_d9_leaf_pair.md).
Then their contact satisfies
\[
 d=-T_8\cdot T_9=\frac12 \qquad\text{or}\qquad
                   1.136<d<2.53 .
\]
The argument uses just the two prefix estimates, the height caps,
the ridge projection and the midpoint. It applies to all real
opening parameters in this branch. It awaits independent review.

Put \(A=a+b,\ B=a-b\), and \(L=F(T_8)+F(T_9)\).
We have \(d>0\) because \(f,g>\sqrt{3.5}\). Also \(d\le ab-1\)
by squaring \(h_8 h_9\le 4.5ab-1\), and consequently
\(A\ge2\sqrt{d+1}\). Directly from \(h_8 h_9=d+3.5ab\),
\[
 h_8+h_9=\sqrt{4A^2+B^2/2+2(d-1)} .
\]
The spatial part of the sum of the two walls has coefficients
\(A/\sqrt2\) on the first eight coordinates and \(B/\sqrt2\)
on the last, up to orientation. Its product with \(H\) is at most
\[
 \frac A{\sqrt2}\left(\sqrt{1.18}+\sqrt{.96}+
                       .3\sqrt{3+(B/A)^2}\right)
 <1.829A+\frac{.3}{2\sqrt6}\frac{B^2}{A}.
\]
Indeed the three block norm ratios to \(\sqrt{.59},\sqrt{.32},.3\)
are increasing, so the weighted support estimate applies at these
three reference values. The last bound uses the tangent of the
square root at three. The time component is at most \(\sqrt5 A\)
by \(d\le A^2/4-1,\ |B|\le A\). Hence adding \(B^2/2\) inside
its radical increases it by at least \(B^2/(4\sqrt5 A)\).
This more than compensates for the last spatial term when \(B\ne0\).
We obtain
\[
 L>\sqrt{4A^2+2(d-1)}-1.829A
 \ \ge\ \sqrt{18d+14}-3.658\sqrt{d+1}=:G(d).
\]
The first expression increases for \(A\ge2\sqrt{d+1}\) because
\(4/\sqrt{4.5}>1.829\). Also \(G\) increases for positive \(d\)
by \(9/\sqrt{18}>1.829\).

For a finite bond of order at least four, \(d\ge1/\sqrt2>.707\).
Then \(G(.707)>.38\) contradicts
\(L\le\sqrt{2(1-d)/5}<.35\). This uses the actual
[seven-dimensional ridge](compact_high_second_hub.md#notation-and-two-bounds)
of the two multiple-bond walls. Compactness excludes parallelism.

For \(d>1\) the midpoint gives \(G(d)<\sqrt{2(d-1)}\).
Dividing by \(2\sqrt{d+1}\) yields
\[
 \sqrt{4+u^2}<1.829+u,\qquad u=\sqrt{(d-1)/(2(d+1))}.
\]
Thus \(u>(4-1.829^2)/3.658\), which gives \(d>1.136\).
Finally \(G(2.53)>.84\), contradicting the two wall caps if
\(d\ge2.53\).

The two possibilities separate in the reciprocal parameters.
For the disjoint case \(y_8y_9<1/2.136\), so at least one
parameter is below .685. In the simple case one parameter is
at least \(\sqrt{2/3}\). To see this, \(d\) increases separately
in \(a,b\), since \(h_i/a_i>\sqrt{3.5}\) and \(dh_i/da_i>\sqrt{4.5}\).
On the diagonal \(d=a^2-1\). In particular the whole closed
square \([.685,.816]^2\) is excluded without a grid.
