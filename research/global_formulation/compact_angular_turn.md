# The two edges of a corner

At a vertex \(p\) let \(i,j\) be the two outgoing edges of
a polygon, \(k\) the cosine of its interior angle at \(p\),
and \(t_i=\tanh L_i,\ t_j=\tanh L_j\) for the full edge lengths.
If the polygon has at least four sides then
\[
                     t_i t_j\ \ge\ k .                         \tag{1}
\]
This is a simultaneous condition on two different axes. It
requires no bound on the number of sides and uses no cutoff on
the distances.

To see this, let \(C\) be the inverse of the Gram matrix of all
walls through \(p\). The entries are nonnegative. For every
index \(a\), deleting that row and column in the Gram and
inverting leaves \(C_{bc}-C_{ba}C_{ac}/C_{aa}\) at \(b,c\ne a\).
It follows, also when indices agree, that
\[
         C_{bc}\ge\frac{C_{bi} C_{ij} C_{jc}}{C_{ii} C_{jj}} .
\]
Let \(u,v\) be the negatives of the products of the two entering
unit normals with the old normals. Write \(\gamma,\eta>0\)
for the negatives of their products with \(p\). The new normals
are distinct, by the [simplex partition](compact_angular_groups.md).
Their product is \(u^\top C v-\gamma\eta\le0\).
On the edge releasing \(i\) the entering normal vanishes at
the other vertex, so \(t_i=\gamma\sqrt{C_{ii}}/(Cu)_i\).
Similarly \(t_j=\eta\sqrt{C_{jj}}/(Cv)_j\).
Multiplying the entry inequality by \(u_bv_c\) proves (1)
since \(k=C_{ij}/\sqrt{C_{ii}C_{jj}}\).

## An upper support for each edge variable

Use one interior point and the [heights of the two endpoints](compact_angular_length.md).
Let \(H\) be the first vertex height, \(X,Y\) the two heights
in the oriented edge directions, and set
\[
 r=X^2/H^2,\quad s=Y^2/H^2,\quad x=\sqrt r,\quad
 y=\sqrt{s/(1-r+s)} .
\]
The second vertex height squared is \(H^2(1-r+s)\).
The two distances to the same projected point on the edge add
to \(L\), so
\[
      f(r,s)=\tanh L=\frac{x+y}{1+xy}.
\]
This function is jointly concave on \(0\le r<1,\ s\ge0\).
Here are the details. On the interior write
\(L=\operatorname{artanh}x+\operatorname{artanh}y\). Then
\[
       L_r=(1/x+y)/(2(1-r)),\qquad L_s=y/(2s).
\]
Put \(D=\operatorname{diag}(1-r,s)\).
The matrix \(-4D(\nabla^2 f)D/(1-f^2)\) has entries
\[
  \begin{pmatrix}A&C\\ C&B\end{pmatrix},\quad
  C=y(1+y^2+2y/x),\quad B=y(1+y^2+2fy),\quad
  A=C+(1-x^2)(1+2xy)/x^3 .
\]
Indeed \(\nabla^2 f=(1-f^2)(\nabla^2 L-2f\nabla L\nabla L^\top)\).
Also \(C-B=2y^2(1-x^2)/(x(1+xy))\) and \(B\ge xC\),
the latter since \(1-f=(1-x)(1-y)/(1+xy)\) and
\(1+y^2\ge 2y(1-y)\). Consequently
\[
 AB-C^2=\frac{1-x^2}{x^3}
 \left((1+2xy)B-\frac{2x^2y^2}{1+xy} C\right)\ge0 .
\]
Continuity gives the boundary cases.

At any rational \(x,y\in(0,1)\) take
\(r=x^2,\ s=(1-r)y^2/(1-y^2)\). The tangent coefficients
\(b=f_r,\ c=f_s,\ a=f-br-cs\) are rational.
For any actual incidence
\[
                H^2\tanh L\ \le\ aH^2+bX^2+cY^2 .             \tag{2}
\]
Each coefficient may be rounded up. On each class of oriented
axes use one variable for the integral on the left, and one for
the integral of \(Y^2\). At fixed number of components of the
retained walls the total of the latter agrees with that of \(X^2\),
by reversal. This equality does not impose separate symmetry on
the two endpoint types.

## The triangle contribution

For an internal pair, the only possible positive part of
\[
             H^2(2\sqrt{k}-t_i-t_j)                           \tag{3}
\]
comes from a triangle, by (1). Each such triangle belongs to
just one group simplex. At a vertex of it, take lower bounds
\(k_0,b_0,c_0\) on its three cosines from the marked minimal
intersection. These use the same projection as the
[angle comparison](compact_angular_model.md).
For \(k\in[u,v]\subseteq[k_0,1]\) the hyperbolic cosine law
for angles gives the two length bounds
\[
 \cosh L_i\ge \frac{b_0+u c_0}{\sqrt{(1-u^2)(1-c_0^2)}},
 \qquad
 \cosh L_j\ge \frac{c_0+u b_0}{\sqrt{(1-u^2)(1-b_0^2)}}.
\]
The bounds hold in either order, which is immaterial for
the sum. Take at least one for both hyperbolic cosines. Subtract
the resulting lower bounds for the two tangents from \(2\sqrt v\)
and bound the positive part from above. Use the largest result
over a rational cover of \([k_0,1]\). Multiplying by the vertex
weight of the group gives an upper bound on (3) at this corner.

Sum the positive parts globally and also over classes of pairs
distinguished by their bond label. The label, including absence
of a bond, is known in the marked core. Pooled dihedral pairs
use one class for all labels at least five. When the pair belongs
to different components its cosine vanishes and the contribution
is zero. In the LP a nonnegative variable majorizes the aggregate
of (3) with a lower bound on \(\sqrt k\) on each internal pair.
It is bounded in the sum by the triangle charges just computed.
The actual lift uses the sum of the positive parts. The local
regression may use the least permitted value once the edge
variables have been increased to the least upper bounds in (2).
Such a change can only decrease the charge required on the right.
