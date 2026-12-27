# Physical support of the two second-edge projections

Use the [endpoint Bessel coordinates](compact_endpoint_bessel.md). On the
unit tangent to the second edge of a \(D_9\) diameter endpoint, write \(x,y\)
for the projections of \(F=rq-p\) and \(H=rv-ap\). Their squared lengths
are \(E=1-r^2,N=a^2-r^2\), with inner product \(K=a-rb\).
For the priced assignment \(r,a,b\) are deterministic. These formulas
are pointwise under any putative chamber representation of its moments.

Choose \(L\) with \(\tanh(L/2)=1567/2500\). The inequality
\(\tanh^2 L\le64/79\) follows by rational multiplication. The [fixed
second-edge length floor](compact_d9_opening_rows.md) ensures that
\(X=\cosh L\,p+\sinh L\,d\) belongs to the original chamber. Comparison
with \(q\) gives \(x\ge(\cosh L-1)/\sinh L\). Comparison with \(v\) gives
\(1-a\cosh L+y\sinh L\ge0\). All chamber points have mutual distances
at most the vertex diameter by convexity of metric balls. The original
wall halfspaces and the nonnegative inverse \(D_9\) matrix give \(y\ge0\).
The two tangent length bounds also give \(x\le1,\ y\le a\).

Project perpendicular to the line \(pq\). The squared length of the
perpendicular part of \(d\) is \(1-x^2/E\). Thus the tube containing
both \(v\) and \(X\) gives \(W\ge\sinh^2 L(E-x^2)\).
The perpendicular projection of \(v\) is \((H-KF/E)/r\). Taking its
inner product with the perpendicular projection of \(X\), Cauchy gives
\(\left|y-(K/E)x\right|\le rW/(E\sinh L)\). Together with
\(E-x^2\ge0,\ N-y^2\ge0\) and the tangent Gram determinant, these
inequalities give seven linear and four quadratic nonnegative factors
for this deterministic-scalar point.

The checker forms every product of these factors of degree at most four.
For products of degree at most two it tests the full moment matrix
weighted by the product on \(1,x,y\), including every principal minor.
All entries are linear combinations of the frozen Bessel moments. In
particular the weight
\((x-1567/2500)(1-x)\) tests the lower endpoint using the first four
moments of \(x\). A negative minor would exclude all chamber
representations of these supplied moments, independently of the selected
radial atoms. The use of fixed \(r,a,b,W\) is specific to the tested point.
