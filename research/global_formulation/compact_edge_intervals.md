# Heights between the two tangents

Consider the original maximum with the [edge notation](compact_edge_squares.md).
On each edge there is just one interval
\[
                      w\le X\le t.
\]
This interval must hold simultaneously on the whole frame.
The following tests involve only quantities already measured
in the [common model](compact_wall_flow.md) and the [edge
model](compact_edge_squares.md). Each test is valid before
any averaging, including at \(t=w=1\) in the closure.

## One interval

Use nonnegative \(c\), and arbitrary \(a,q\). Add the three
nonnegative terms
\[
       4c(t-X)(X-w)+(2cX-t-w+a)^2+
                       \operatorname{sech}L\,(w-q)^2 .
\]
All mixed terms involving \(X\) cancel. In the old integrals of
\(1,X,t,w,(1-\operatorname{sech}L)/2,t^2,X^2\), denoted
by \(m,X,T,W,Y,A,S\), respectively, the result is just
\[
 4c(c-1)S + A+(6-8c)Y + 2a(2cX-T-W)
       +a^2m-2q(T-W)+q^2(m-2Y)\ge0.                  \tag{1}
\]
For fixed \(c\), all of (1) is the positive semidefiniteness
of a three by three matrix. Taking three fixed scalars gives
one LP inequality. In particular \(c=1/2\) gives the constant
term \(A+2Y-S\). The only simplifications are
\(tw=1-\operatorname{sech}L\) and the [circle
identities](compact_edge_squares.md).

## The same interval on two or more edges

For each edge \(i\) choose \(0\le u_i<1\), and set
\[
  d_i=\frac{(1+u_i^2)^2}{2(1-u_i^2)},\qquad
  e_i=\frac{2u_i^3}{1-u_i^2},\qquad v_i=(1+d_i)t_i .
\]
Here \(d_i,e_i\) are only the slope and negative intercept of
the tangent at half tangent \(u_i\). Convexity of the inverse
of the increasing concave map \(u\mapsto2u/(1+u^2)\)
implies \(w_i\ge d_i t_i-e_i\).
Thus the sum
\[
                     \sum_i(t_i-X_i)(X_i-d_i t_i+e_i)
\]
is nonnegative. The mixed part is \(\sum_i X_i v_i\).
Take any family of real linear forms \(L_h\) satisfying
\(\sum_h L_h^\top L_h=I\) and add the nonnegative expression
\[
   \sum_h\frac{(2c_h L_h(X)-L_h(v)+a_h)^2}{4c_h},
          \qquad c_h>0 .
\]
Again all products between heights and lengths cancel. In
particular a sum and a difference on a pair, each divided
by \(\sqrt2\), give two independent scale choices. Absorb
the denominator into the shift \(a_h\) and divide the square
by \(8c_h\). The remaining terms are linear in the old
observations of \(X_iX_j,t_it_j,X_i,t_i,1\). In particular,
the two height products must come from the **same** matrix
of normal heights, just as the length products must come
from the same matrix of lengths.

For any proposed solution one can choose a shift to make
each square have zero proposed mean inside. If the proposed
variances are positive, the best scale for this family is
\(\tfrac12\sqrt{\operatorname{Var}(L_h(v))/
                     \operatorname{Var}(L_h(X))}\).
The variance comparison only suggests parameters. The linear
inequality follows from the squares at any rational choices
of these scalars, with no assumption of a representing
distribution or of optimality.

## Incidence and rounding

Use the [same scope and reference](compact_polygon_heights.md#a-single-lift-and-its-rounding).
In a component of a frame the coefficients of each \(X_i\) in
the nonnegative normal heights are nonnegative. Enclose each
product coefficient by outward rational bounds, and add
the contributions of all occurrences of that component.
For an upper bound on \(X_iX_j\), the LP permits the difference
between the original count and the total occurrences to have
value one per missing unit. For a lower bound use zero.
These counts agree on every actual lift. When collecting the
coefficient of a product in a row required to be nonnegative,
use its upper estimate for a positive coefficient and its lower
estimate for a negative coefficient. This only weakens the row.
The dual potentials, component schemas and all wall incidence
counts are unchanged.
