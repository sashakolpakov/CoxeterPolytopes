# Both ends of the short \(D_8\) edge at order four

Assume the [selected diameter pair](compact_diameter_pair.md) in dimension
nine with the [order-four shared second wall](compact_d9_shared_opening_atoms.md)
at its \(D_9\) end. Use one-based stem numbering. Write \(W_1,W_2\)
for the first two entering walls at \(p\). The [first opening and
product identity](compact_d9_opening_rows.md) give \(W_1\) pure
disjoint, \(W_2\perp n_1\), \(W_1\perp W_2\). The only old contacts
of \(W_2\) are \(1/\sqrt2\) at \(n_2\) and \(1/2\) at \(n_3\).
This argument gives conditional inequalities for the same original
distance functional. It awaits independent review.

## The adjacent vertices

Retain the eight walls \(S=(W_2,n_3,\ldots,n_9)\), of type \(D_8\).
The two singleton walls \(a=n_1,b=W_1\) are perpendicular to \(S\).
Each nine-set is spherical. Projecting a strict interior point off
these normals adds a nonnegative combination of them by inverse
positivity. All other inequalities remain strict by acuteness. The
normalized projections therefore give the endpoints \(z_0,z_1\)
of the edge retaining \(S\), respectively. In particular \(z_0\)
is the original second neighbor of \(p\).

Write \(q=1+\sqrt2\), \(K=d(z_0,z_1)\). The second length satisfies
\(\cosh L_2=\sqrt2 q\), the first satisfies
\(\tanh L_1\tanh L_2=1/\sqrt2\), and the first disjoint parameter
has square \(2(1-\tanh^2 L_1)\). Hence
\[
 c=\cosh K=-a\cdot b=\sqrt{3+\sqrt2}/2,\qquad
 s=\sinh K=1/(2\sqrt q),\qquad y=1/c .
\]
Thus \(z_1=c z_0-s a\) and \(b=s z_0-c a\).

Let \(C\) be the inverse unit Gram of \(S\) in its displayed order.
Write \(\gamma\) for the nonnegative contacts of another wall \(T\)
with \(S\), and \(\alpha=-a\cdot T,\ \beta=-b\cdot T\). It is
understood that \(T\) differs from every wall in \(S,a,b\). Its
component in the orthogonal plane of \(S\) equals
\[
 P_0 z_0-\alpha a=P_1 z_1-\beta b,\quad
 P_0=(c\alpha+\beta)/s,\qquad P_1=(\alpha+c\beta)/s .
\]
The contacts cannot both vanish since \(P_0>0\). In particular
\[
 Q=\gamma^\mathsf T C\gamma
  =1+4q(\alpha^2+\beta^2+2c\alpha\beta)>1 .
\]
For the old wall \(n_2\) the two contacts are \(1/2,0\), the only
nonzero entries of its column on \(S\) are \(1/\sqrt2,1/2\) in
positions one and two, and \(P_1=\sqrt q\). Taking the product
at \(z_1\) gives, whenever \(T\ne n_2\),
\[
 -n_2\cdot T=2q(\alpha+c\beta)-q\gamma_1
   -(q+1)\left(\gamma_2+\cdots+\gamma_6+
                         (\gamma_7+\gamma_8)/2\right).
\]
Both this contact and the released contact below must be zero,
a finite cosine \(\cos(\pi/j)\) with \(j\ge3\), or greater than one.

## Edges leaving the common face

For direction \(i\) of \(S\) let \(d_i\) be the inward unit dual.
It is the same tangent at both ends. Let \(t_0,t_1\) be the hyperbolic
tangents of the two edge lengths in this direction. Put
\[
 D=C-C_{\cdot i} C_{i\cdot}/C_{ii},\quad
 A=(C\gamma)_i/\sqrt{C_{ii}},\quad
 B=\gamma^\mathsf T D\gamma,\qquad A^2=Q-B.
\]
If \(T\) closes this direction at \(z_j\), then \(A=T\cdot d_i>0\)
and \(t_j=P_j/A\) by incidence. With \((u_0,u_1)=(\alpha,\beta)\),
\[
 B+u_j^2<1,\qquad
 t_j^2=\frac{Q-1+u_j^2}{Q-B}\ge1-\frac1Q .
\]
For both \(i=1,2\), \(n_2\) is this closer at both ends. Replacing
the first direction gives \(D_9\) or \(D_8+A_1\). Replacing the second
gives \(B_3+D_6\) or \(B_2+A_1+D_6\). The same spherical projection
argument supplies the actual vertices. Here \(A^2=q^2/2\) on either
axis, so \(t_0^2=\sqrt2-1/2,\ t_1^2=2\sqrt2-2\).

For \(i\ge3\), neither closer is \(n_2\), since the replacement
would retain the indefinite triangle \(n_2,W_2,n_3\).
If the two closers differ then \(t_0t_1\ge y\). Indeed their
\(S\) projections have product at least \(A A'\) by nonnegativity
of \(D\). Their plane projections are future timelike of norms
\(\sqrt{Q-1},\sqrt{Q'-1}\), directed to points of the segment by
their two nonnegative end contacts. Acuteness of the distinct
walls gives \(AA'\le c\sqrt{Q-1}\sqrt{Q'-1}\le cP_0 P'_1\).
This is the [two-end comparison](compact_e8_two_end.md) with
the \(D_8\) metric.

## Complete low-product test

The remaining comparisons are needed only when \(t_0t_1<y\).
On its complement \(t_j>y\) individually. In the low-product
case the same \(T\) closes both directions, so
\(B+\max(\alpha^2,\beta^2)<1\). Both end contacts are finite.
Furthermore \(1-1/Q\le t_0t_1<y\), hence
\[
       \alpha^2+\beta^2+2c\alpha\beta < 1+c .
\]
If both contacts are positive each has order at most seven, since
even \(1/2,\cos(\pi/8)\) exceed this bound.

On retained indices \(D\) is the inverse Gram after deletion,
with diagonal at least one and nonnegative entries. Every nonzero
retained contact contributes at least \(1/4\) to \(B\), and
\(B<3/4\). There are at most two. When there is any such contact,
each retained and each positive singleton contact has order at most
five by the strict pivot. With no retained contact the single
positive singleton label can be unbounded.

The [checker](../../scripts/check_compact_d9_four_d8.py) treats
all these possibilities. It determines the released value from
\[
 \gamma_i=\frac{\sqrt{C_{ii}(Q-B)}-
                   \sum_{j\ne i} C_{ij}\gamma_j}{C_{ii}} .
\]
Every order from 257 on is enclosed by the closed cosine interval
\([\cos(\pi/257),1]\) on the single-contact branch. A spectral
comparison that overlaps a cosine or reaches the high tail keeps
the case. All real balls round outwards. Lower bounds are rounded
down to multiples of \(10^{-9}\). Surviving cases are outer
possibilities only. On each axis the output takes minima over these
cases and the generic bounds \(y^2\) for individual squares and
\(y\) for the product. No entry is a feasibility claim.

## Linear comparisons at the original centre

Let \(F\) be the original normalized functional with \(F\le1\) on
the chamber. Put \(X=-F(d_i)\) and \(F_j=F(z_j)\). For \(0<T\le t_j\),
\[
 X\ge\frac{F_j-\sqrt{1-t_j^2}}{t_j}
  \ge\frac{F_j-\sqrt{1-T^2}}{T}
\]
by evaluating at the actual adjacent vertex and using \(F_j\le1\).
For a simultaneous lower bound \(t_0t_1\ge p_0>1/\sqrt2\), put
\(a_j=1/t_j\). Then \(1\le a_j\le1/p_0\) and \(a_0 a_1\le1/p_0\).
The function \(x\mapsto\sqrt{\exp(2x)-1}\) is concave on
\([0,\log\sqrt2]\), as its second derivative in the interior has
the sign of \(\exp(2x)-2\). Addition of the two endpoint
comparisons and Jensen's inequality at \(\log a_0,\log a_1\) give
\[
       2X\ge F_0+F_1-2\sqrt{1/p_0-1}.
\]
These inequalities refer to the same \(F\), with no maximality
assumption on either neighboring vertex.
