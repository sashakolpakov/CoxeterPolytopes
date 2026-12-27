## A pure label eight at the long tip of \(E_8\)

At the \(E_8+A_1\) vertex use the numbering of the [height comparison](../compact_height_certificates.md#the-e_8a_1-case).
Suppose \(W_1\) has sole contact \(\gamma_1=\cos(\pi/8)\) at the long
tip \(n_1\) and \(y_9\ge15155/16384\). The singleton edge has length
\(L\) with \(y_9=\operatorname{sech} L\), both end walls perpendicular
to \(E_8\). The squared \(E_8\) projection of \(W_1\) is
\(k=4\gamma_1^2=2+\sqrt2\). Since \(W_1\perp n_9\), its projected
foot lies at the original endpoint. Its contact with the other end
\(w_9\) is \(g=\sqrt{k-1}\sinh L\). The indicated lower bound on
\(y_9\) gives \(0<g<1/\sqrt2\), hence \(g=1/2\). In particular
\[
       y_9^2=\frac{k-1}{k-1+1/4}
             =\frac{4(1+\sqrt2)}{5+4\sqrt2}.
\]
The [calculation](condition.hpp) intersects the actual reciprocal
parameter with an outward enclosure of this value's square root.
All other first-wall alternatives remain eligible outside this branch.

Here another necessary wall must be disjoint from **both** \(n_2\)
and \(n_9\). Retain the last six nodes of \(E_8\), which form \(E_6\),
together with \(n_1,W_1\). This is spherical of rank eight, with
an endpoint at \(n_9\). Let \(d\) be the wall at its other endpoint.
The order-eight pair permits no spherical attachment, so
\(d\perp n_1,W_1\). Its contacts with \(E_6\) are either empty or
one simple bond at a tip of a two-node arm, extending to \(E_7\).
Put \(B=0,\ c=0\) in the first case. In the second put \(B=2/3\),
and take \(c=2/3\) for the same attachment as \(n_2\), or \(c=1/3\)
for the other tip. These are the appropriate entries of the \(E_6\)
inverse, divided by four: its two tip diagonals are \(8/3\), their
mutual entry \(4/3\). Set \(\gamma=-d\cdot n_2,\ v=\gamma+c\),
\(b=-d\cdot n_9,\ s=-d\cdot p\), with \(p\) the original maximum.

The squared \(E_7\) projection of \(d\) is \(3v^2+B\) by adding
\(n_2\) to \(E_6\). Its coordinate along the unit dual of \(n_1\)
in \(E_8\) has magnitude \(3v\), since \(d\perp n_1\) and \(n_1\)
attaches to \(n_2\) by a simple bond. Thus \(s^2=12v^2+B+b^2-1\).
The equation \(d\perp W_1\) gives \(s\sqrt{k-1}=3\sqrt{k}\,v\).
In particular \(v>0\). Writing \(h=9/(k-1)-3\) yields
\[
 b^2=1-B+hv^2,\qquad
 -d\cdot w_9=\alpha v-\delta b,\quad
 \alpha=\frac{3\sqrt{k}}{2(k-1)},\qquad
 \delta=\sqrt{\frac{k-3/4}{k-1}} .
\]
The second equation uses \(w_9=\sinh(L)p-\cosh(L)n_9\).
If \(\gamma\le1\), then \(v\le5/3\), whence \(b/v\ge\sqrt{h+3/25}\).
It follows that \(0\le-d\cdot w_9\le (5/3)\max(0,\alpha-\delta\sqrt{h+3/25})<1/2\).
The contact must be zero. Squaring gives
\(v^2=(k-3/4)(1-B)/(3(k-3))\). For \(B=0\) this exceeds one, yet
\(v=\gamma\). For \(B=2/3\) it gives \(5/6<v<9/10\). Subtracting
\(c\) puts \(\gamma\) either strictly between zero and \(1/2\) or
strictly between \(1/2\) and \(1/\sqrt2\). Both are gaps in the spectrum.
Thus \(\gamma>1\). Also \(b>1\), directly from its square when \(B=0\),
and from \(v>4/3,\ h>3/8\) otherwise.

Consequently \(d\) cannot close any original edge at \(p\): at least
one of \(n_2,n_9\) is retained at any such replacement. To use this test
on a proposed original opposite, the code verifies perpendicularity
to \(n_1,W_1\) and a positive last \(E_6\) pivot. Such a wall
would meet the retained eight normals and must be the other endpoint
wall just considered. The [control](example.hpp) checks the contact
gap and the two numerical second-end comparisons by outward arithmetic.
For the length formula it uses the actual perpendicular edge of the
eight-dimensional example with its own squared costs and measured
wall contacts. Neither the surviving length nor the disjoint second
end implies a full family exclusion. Independent review is pending.
