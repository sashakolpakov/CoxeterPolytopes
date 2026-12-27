# Two wall heights and their contact

Use the [common chamber lift](compact_wall_flow.md#which-chambers-enter)
in dimensions nine and ten. Put \(h=11/20\). The
[facet](compact_marked_wall.md) and [simple ridge](compact_walls/simple_pair.md)
bounds are the only additional geometric inputs here, both pending
review. The argument can also use just the facet bound with the
weaker coefficient \(1/10\) in place of \(3/10\) below.

## A gap in the sum of two heights

Let \(g=-c_i\cdot c_j\) for unit walls and let \(f_i=F(c_i)\),
\(f_j=F(c_j)\). If \(0<g\le 11/8\), then
\[
                   (h-f_i)+(h-f_j)\ \ge\ 3/10 .
\]
For \(g=1/2\) the ridge estimate gives \(f_i+f_j\le\sqrt{49/80}\).
For \(1/\sqrt2\le g<1\) take a vertex of the intersection.
The unit tangent in the direction of \(c_i+c_j\) there has
height at most one. Thus \(f_i+f_j\le\sqrt{2(1-g)}\). The same
argument gives one for a simple bond if the ridge estimate is
omitted. There are no other positive possibilities below one.
When \(g>1\) use the two timelike points \(c_i+gc_j\) and
\(gc_i+c_j\). Each has product zero with one normal, negative
product with the other and nonpositive products with every
other original wall. Both are future directed since they have
negative product with an interior point. Adding the two height
inequalities gives
\[
        f_i+f_j\le 2\sqrt{(g-1)/(g+1)}\le\sqrt{12/19}.
\]
Equality \(g=1\) would give the feasible ideal ray \(c_i+c_j\).
The measured eight-dimensional test uses \(h=1\) and only the
elementary bounds in this paragraph.

## A linear inequality in the old moments

Use the [two edge normalizations](compact_opposite_products.md).
For two axes of the same component let \(k=U_i\cdot U_j\)
and take any \(M>0\) with \(M^2\ge1-k\). Set
\[
 \Delta=t_i t_j-k-B_{ij}-B_{ji}-R_i\cdot R_j
              = g\ell_i\ell_j,\qquad
 D_i=\ell_i(h-f_i)=h\ell_i-t_i+X_i+x_0\cdot R_i ,
\]
where \(x_0\) is the spatial part of the fixed centre.
For \(s=13/20,\ d=3/10,\ s<u\le2s,\ su\le1\), take
positive \(a,b\) satisfying
\[
  2b(u-s)^2\ge a(1-s^2),\qquad
  4(b+a/2)\{du-a(1-u^2)\}\ge(au+d)^2+(au)^2.
\]
Then the following holds even if the two edges end on the same wall.
\[
 \boxed{\quad M(D_i+D_j)+b\big((r_i-uM)^2+(r_j-uM)^2\big)
                         \ge a\Delta,\qquad r_i=\operatorname{sech} L_i .\quad}
\]
If \(g\le0\), the right side is nonpositive. Otherwise the
[shadow inequality](compact_opposite_products.md) gives
\(\Delta\le t_i t_j-k\). With \(x=r_i/M,\ y=r_j/M\) this implies
\[
          gxy\le \Delta/M^2\le 1-(x^2+y^2)/2 .
\]
Here \(\ell_i\ge r_i\) and \(2t_it_j\le t_i^2+t_j^2\).

If \(g\le11/8\), assume \(x\le y\). The height gap gives
\((D_i+D_j)/M\ge dx\). It suffices to show
\[
        dx+b\{(x-u)^2+(y-u)^2\}\ge a(1-(x^2+y^2)/2).
\]
The minimum of the difference over the entire plane is
\(du-a(1-u^2)-((au+d)^2+(au)^2)/(4b+2a)\), by completing
two squares. This explains the second condition.

If \(g>11/8\), put \(z=(x+y)/2,\ v=(x-y)/2\). Then
\((1+g)z^2\le1+(g-1)v^2\), so \(z^2\le s^2+v^2\).
When \(z\le s\), the quotient \((u-z)^2/(1-z^2)\) is
nonincreasing up to \(s\). The first condition gives
\(2b(u-z)^2\ge a(1-z^2)\).
When \(z>s\), we have \(z-s\le v^2/(2s)\) and \(u-s\le s\).
Consequently \((u-z)^2+v^2\ge(u-s)^2\). In both cases
\[
       2b\big((u-z)^2+v^2\big)\ge a(1-z^2-v^2).
\]
This proves the asserted row for every opening, with no upper bound on a
disjoint distance.

The [implementation](compact_wall_pair_heights.py) uses \(r_i=1-2Y_i\)
and \(r_i^2=1-t_i^2\) pointwise. It takes the upper correlation
in the subtraction defining \(\Delta\) and a lower correlation
when choosing \(M\). Each coefficient triple is checked over
the rationals. The calibration term, when needed, is a nonnegative
multiple of \(1-\sum m_{\rm frame}\), which vanishes on every
actual lift. The controls evaluate all the rows on the 1,148
corners of the measured chamber with both choices of centre.
