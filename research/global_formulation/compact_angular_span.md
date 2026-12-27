# An edge and an opposite corner

The inequalities below hold for every compact nonobtuse hyperbolic
polygon with \(m\ge5\) sides. They do not require the polygon to be
Coxeter. Each polygon supplies rows on the existing [three corner
measurements](compact_angular_sizes.md), with no additional columns.

## A distance comparison

Take a side \(pq\) of length \(L\) and a vertex \(r\) adjacent to
neither endpoint and distinct from them. Let \(D\) be the distance
of \(r\) from the line of \(pq\). For each corner write
\(k=\cos\theta,\ \chi=\cot(\theta/2),\ \tau=\cot\theta\), using its
plane angle \(\theta\). We claim
\[
 \sinh D\sinh L\ \ge\
    \chi_r(1+\cosh L)+\cosh D\,(\tau_p+\tau_q).                 \tag{1}
\]
In particular \(\sinh D\tanh(L/2)\ge\chi_r\).

Use Lorentz coordinates of signature \((-++)\) with foot
\((1,0,0)\), side line \(e(s)=(\cosh s,\sinh s,0)\),
\(p=e(-t), q=e(L-t)\), and \(r=(\cosh D,0,\sinh D)\).
Write \(w=L-t\). At \(r\) the two outward unit normals have form
\[
      a(\sinh D,0,\cosh D)+b(0,1,0).
\]
Both have \(a>0\). In fact the base normal \((0,0,-1)\)
has product \(-a\cosh D\) with either one. Both sides at \(r\)
are disjoint from the base line by the nonobtuse
[projection argument](compact_angular_disks.md).

The other normals at \(p,q\) are
\(-\sin\theta_p\,e'(-t)+k_p(0,0,1)\) and
\(\sin\theta_q\,e'(w)+k_q(0,0,1)\). Taking their nonpositive
products with the normals at \(r\) bounds both ratios by
\[
 -\sinh D\tanh t+\tau_p\cosh D\operatorname{sech}t
       \ \le\ b/a\ \le\
  \sinh D\tanh w-\tau_q\cosh D\operatorname{sech}w .
\]
Since their mutual product is \(-k_r\le0\), the ratios have
opposite signs. Thus \(t,w>0\). Call the ratios \(-x,y\). Then
\[
 k_r=\frac{xy-1}{\sqrt{(1+x^2)(1+y^2)}}\le\frac{xy-1}{xy+1},
 \qquad xy\ge\chi_r^2.
\]
This proves the additional comparison
\(\sinh^2D\tanh t\tanh w\ge\chi_r^2\).
For (1) bound \(2\chi_r\le x+y\) by the difference of the
ratio bounds and multiply by \(\cosh t\cosh w\).
Use \(2\cosh t\cosh w\ge1+\cosh L\).
In a regular right pentagon (1) is an equality.

## Eliminating the lengths

Project the common interior point to the polygon. Write \(z>0\)
for its squared projection height, \(e\) for the squared edge
height and \(m_i\) for each squared vertex height. Set
\[
 R=e/z,\quad U=((m_p+m_q)/2-e)/z,\quad
 Y=(m_r-z)/z,\quad A=1-1/R.
\]
Within the polygon the projected point has distance \(a\) from
the base line and distance \(b\) from \(r\). Then
\(R=\cosh^2a,\ Y=\sinh^2 b,\ D\le a+b\).
Measuring the two endpoint distances along the line from the
foot of the projected point and using convexity of \(\sinh^2\)
gives \(U/R\ge\sinh^2(L/2)>0\).

Divide (1) by \(\chi_r\sqrt R\sinh L\). Its left side is at most
\((\sqrt Y+\sqrt{A(1+Y)})/\chi_r\). The first term on the right
is at least \(\sqrt{1/R+1/U}\). For the second one use
\(\cosh D\ge\sinh D\ge\chi_r\coth(L/2)\), which gives the
factor \(1/(2\sqrt R\sinh^2(L/2))\ge1/(2U)\). Therefore
\[
 \frac{\sqrt Y+\sqrt{A(1+Y)}}{\chi_r}
      \ \ge\ \sqrt{1/R+1/U}+\frac{\tau_p+\tau_q}{2U}.          \tag{2}
\]

## A linear comparison at every retained rank

Fix \(g>0\) and \(w_0\ge0\). The left side in (2) is at most
\[
       \frac{Y}{2s_r}+\frac{s_r+g(1+Y)}{2\chi_r^2}
                       +\frac{1-1/R}{2g}
\]
for any \(s_r>0\), by two applications of the arithmetic and
geometric mean inequality. This coefficient may be chosen by
corner class. On the right, for \(u,v\ge0,\ u^2+v^2\le1\), use
\[
 \sqrt{1/R+1/U}\ge u/\sqrt R+v/\sqrt U,
 \qquad
 \frac{\tau_p+\tau_q}{2U}\ge
         w_0(\sqrt{\tau_p}+\sqrt{\tau_q})-w_0^2U .
\]
The latter follows on adding \(w_0^2U\) and completing a square.
Take a tangent upper bound to \(1-1/R\) and tangent lower bounds
to the reciprocal square roots. For example the lower bound at
\(a^2\) is \(3/(2a)-R/(2a^3)\).

Sum over all admissible pairs of a side and an opposite corner
and divide by \(m-4\). Each vertex and each edge is now counted
once, and the two endpoint terms count each vertex twice.
Consequently in the sum we may use the following expressions
at each corner, in terms of the three measurements \(z,b,c\),
\[
   zR=z+b/2,\qquad zU=b/2+c,\qquad zY=b+c .
\]
Indeed the first averages the two incident squared edge heights
and the second subtracts their average from the vertex height.
These substitutions are for the sum, after the linear estimates.
Multiplication by \(z\) and summation over polygons at fixed
retained component count yield the rows of the [implementation](compact_angular_span.py).
Taking a lower estimate of \(k\) throughout increases \(\chi^{-2}\)
and decreases \(\tau\). The final coefficients of the nonnegative
\(z,b,c\) are rounded upward on the upper bound minus the lower.

The [control](../../scripts/check_compact_angular_span.py) reconstructs
the line distances directly from the unnormalized vertex rays of the
eight-dimensional chamber. It checks the product and midpoint inequalities
by signs in the quadratic field and one square root extension. It also
checks the linear rows at individual polygons, on the aggregated lift,
and at the regular right pentagon. No optimization or geometric bound
is certified by this control.
