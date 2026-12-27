# An edge inequality from distances to one projection

Let \(H\) and \(J\) be the two vertex heights and \(X,Y\)
the heights of the unit duals at the ends of an edge. Write
\(z=H^2-X^2=J^2-Y^2\), \(x=X^2/H^2,\ y=Y^2/J^2\).
The distances to the same projected centre add up to the
length of the edge. Hence
\[
   z L=H^2 g(x)+J^2 g(y),\qquad
   g(x)=(1-x)\operatorname{artanh}\sqrt{x}.
\]
Here \(0\le x,y<1\). The function \(g\) is concave since
\(g'(x)=1/(2\sqrt{x})-\operatorname{artanh}\sqrt{x}\) is
decreasing. Its tangent at \(s^2\), \(0<s<1\), gives
\[
             H^2 g(x)\le
      z\,\operatorname{artanh}s+(X^2/s-sH^2)/2 .              \tag{1}
\]
This is linear in the existing observations. The same equation
holds for the other end with a possibly different parameter.

## Disjoint exchanges

Let \(c_i\) and \(c_j\) be the diagonal entries of the inverse
incident Gram at the two exchanged nodes. If the walls are
disjoint, then \(\cosh L\ge\sqrt{c_i c_j}\) by projection.
The function \(u\mapsto\operatorname{arcosh}(\exp u)\) is
increasing and concave on \([0,\infty)\), since its derivative
is \((1-\exp(-2u))^{-1/2}\). Thus
\[
           L\ge B(c_i)+B(c_j),\qquad
           B(c)=\tfrac12\operatorname{arcosh}c .             \tag{2}
\]
In a flag polytope the exchanged walls are disjoint. Equations
(1) and (2) give a nonpositive sum over all incidences of
\[
         (B(c_i)-\operatorname{artanh}s)(H^2-X^2)
                   +sH^2/2-X^2/(2s).                       \tag{3}
\]
The two ends can be weighted by any common nonnegative weight.
The parameter in the tangent may depend even on the individual
height. The inequality precedes averaging.

## Allowing the exchanged walls to meet

Use the [marked minimal intersection](compact_angular_groups.md)
chosen once for the simplex containing the edge. Let \(a,b\)
be lower bounds for \(c_i,c_j\) obtained from that core. Write
\(q\) for a lower bound on the negative product of the two
exchanged normals after projection off the other normals, before
normalization. Then
\[
             \cosh L\ge q\sqrt{c_i c_j}.
\]
If \(q\ge1\), one can add \(\log q\) to the right of (2).
Indeed the derivative of \(\operatorname{arcosh}(\exp u)\)
is at least one. Otherwise let \(l=q\sqrt{ab}\ge1\).
Replacing \(c_i,c_j\) in the concavity argument by
\(lc_i/a,lc_j/b\) gives a correction
\[
   L\ge B(c_i)+B(c_j)+D(l,a)+D(l,b),
   \quad D(l,a)=
   \begin{cases}
       B(l)-B(a), & l\le a,\\
       \tfrac12\log(l/a),& l\ge a.
   \end{cases}                                               \tag{4}
\]
In the first case concavity makes the loss largest at the
smallest admissible argument. In the second case the lower
bound on the derivative applies. Any lower bound on \(l\)
at least one may be used. A second choice uses \(a,q^2b\) or
\(q^2a,b\) as the two initial arguments if both are at least
one. Use the larger certified correction among valid choices.

This extra term is multiplied by the **common** \(z\), a
coordinate of the simplex group. Consequently even when both
exchanged walls meet, no match between a prescribed vertex
and a specific endpoint type is needed. The projection data
of the entire simplex are used together. When checking a
restricted flag statement the correction can be dropped.

For exact arithmetic use
\(\operatorname{arcosh} c=\log(c+\sqrt{c^2-1})\) and
\(2\operatorname{artanh}s=\log((1+s)/(1-s))\).
Rescale the rational logarithm argument into \([1,2)\) by
powers of two. The odd series in \((x-1)/(x+1)\), with
a geometric tail bound, gives rational enclosures. The
diagonal and contact weight enclosures in the minimal diagrams
are taken before multiplying by the positive heights.

## Linear program

Record a nonnegative variable for the sum of \(H^2g(x)\)
on each class of oriented axes. Use (1) as upper bounds.
Another such bound is \(H^2/2\) since
\(\operatorname{artanh}t\le t/\sqrt{1-t^2}\) by comparing
derivatives, and \(t\sqrt{1-t^2}\le1/2\).
At fixed retained component count in the flag case use (2).
For arbitrary labels sum (4) over the chamber with the same
simplex weights as in the [group model](compact_angular_groups.md).
For the regression one can always increase a measured variable
to the least of its permitted upper bounds. It has a positive
sign in the comparison with the edge length.
