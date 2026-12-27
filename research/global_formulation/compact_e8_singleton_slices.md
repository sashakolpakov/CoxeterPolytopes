# The singleton in two mixed long-tip openings

Choose the same diameter endpoint, opposite endpoint and functional
as in the [marked height comparison](compact_surviving_openings.md).
Write \(W\) for the long-tip closer at \(E_8+A_1\), and \(n,n'\)
for the two singleton walls. Take order five, or order eight on the
remaining interval \(y=\operatorname{sech}K\ge15155/16384\).
Here \(K\) is the singleton length. This is a conditional geometric
reduction awaiting independent author review.

The [mask classification](compact_e8_first_masks.md) leaves two
possibilities for a mixed wall. If attached to the retained \(E_7\),
it has just a simple bond at the old neighbour, and \(W\perp n\).
For that case the [two-end comparison](compact_e8_two_end.md)
gives \(u=-W\cdot n'\ge c_5\), with \(c_j=\cos(\pi/j)\), so
\[
 y^2\le\frac{D}{D+c_5^2},\qquad D=(2c_m+3/2)^2-1/4 .
\]
No further assumption on \(u\) is needed.

Otherwise \(W\perp E_7\), \(b=-W\cdot n>0\).
Set \(d=4c_m^2-1\). The same two-end identities give
\[
 K=\operatorname{arsinh}(b/\sqrt d)+\operatorname{arsinh}(u/\sqrt d),
 \qquad u=\sqrt{d+b^2}\sinh K-b\cosh K .
\]
For \(m=8\), \(d=1+\sqrt2\) and \(d\sinh^2 K<1/2\).
Since both positive contacts are at least \(1/2\) and
\(d\sinh^2K=b^2+u^2+2bu\cosh K\), only \(b=1/2,u=0\) remains.

For \(m=5\), \(d=(1+\sqrt5)/2\). At the selected endpoint
\(\tanh(K/2)\le F(n)\le21/50\). For \(b\ge c_4\) the
[multiple-bond ridge estimate](compact_walls/diameter_walls.md)
gives \(F(n)\le\sqrt{(1-b^2)/5}\), using the seven-dimensional
floor \(4/5\). The contact \(b\) is finite by the retained vertex.
If \(b\ge c_5\), then \(F(n)<.263\), so
\[
 b\le\sqrt d\sinh K\le\frac{2(.263)\sqrt d}{1-(.263)^2}<c_5 .
\]
For \(b=c_4\) use \(H=.317\), and for \(b=1/2\) use \(H=.42\).
The expression for \(u\) increases with \(K\), giving
\[
 u\le\frac{2H\sqrt{d+b^2}-(1+H^2)b}{1-H^2}.
\]
This is below \(1/2\) in the first case and below \(c_4\) in the second.
The entire perpendicular mixed case at order five therefore has only
the following possible singleton lengths.

| \(b\) | \(u\) | \(y^2\) |
|---|---|---|
| \(1/2\) | \(0\) | \(d/(d+1/4)\) |
| \(1/\sqrt2\) | \(0\) | \(d/(d+1/2)\) |
| \(1/2\) | \(1/2\) | \((d/(d+1/2))^2\) |

The [checker](../../scripts/check_compact_nine_singleton_slices.py)
uses rational brackets and closed dyadic slices. It does not require
that the second end of the singleton edge maximize the functional.
