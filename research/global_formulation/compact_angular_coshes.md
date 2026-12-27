# The product of the two edge coshes at a corner

These proposed comparisons concern compact hyperbolic Coxeter chambers
in dimensions nine and ten, and the eight-dimensional control. They use
all meeting labels and all edge lengths. They add no variables and
preserve every earlier row. Geometric review and a global certificate
are separate requirements.

## Two edges and their common corner

Fix a polygon with at least four sides. At one corner let \(k\) be its
interior cosine, \(L_i,L_j\) the incident lengths and \(k_i,k_j\)
the cosines at the two neighbors. Put \(s_i=\sqrt{1-k_i^2}\),
\(s_j=\sqrt{1-k_j^2}\), \(a=k_i+k_j\). All cosines are in \([0,1)\).
For a quadrilateral put \(q\) equal to the opposite cosine. Otherwise
put \(q=1\). The [two new side normals](compact_angular_speed.md#proof-in-the-plane)
give
\[
 s_i s_j(\sinh L_i\sinh L_j-k\cosh L_i\cosh L_j)
                         \ge q+a+k k_i k_j .
\]
Indeed the two sides beyond the neighbors meet at the opposite
corner of a quadrilateral. For a longer polygon their supporting
lines are disjoint, by the projection and compactness argument
in that calculation. Using \(\cosh(L_i-L_j)\ge1\) gives
\[
 (1-k)\cosh L_i\cosh L_j\ge 1+\frac{q+a}{s_i s_j},\qquad
 s_i s_j\le 1-\frac{k_i^2+k_j^2}{2}\le 1-\frac{a^2}{4}.       \tag{1}
\]
This applies to the polygon inside the chamber without assuming
that the polygon is itself Coxeter.

Use the same interior centre and the same normalization as in the
[angular model](compact_angular_model.md). Write \(m=H^2\) for the
squared vertex height and \(h_i=m-X_i^2\) for the squared edge height.
At the other endpoint of this edge the squared height is
\(h_i+Y_i^2\). In the [speed table](compact_angular_speed.md#common-incidences)
the reverse observation at this corner is \(y=Y_i^2+Y_j^2\).
The two distances to the perpendicular foot add to the edge length.
The addition formula and two arithmetic and geometric mean bounds give
\[
 h_i\cosh L_i=\sqrt{m(h_i+Y_i^2)}+X_iY_i
       \le \tfrac12(m+h_i+Y_i^2+X_i^2+Y_i^2)=m+Y_i^2.
\]
Adding the two inequalities gives
\[
           2m+y\ge 2\sqrt{h_i h_j}\sqrt{\cosh L_i\cosh L_j}.   \tag{2}
\]

## Two lower bounds from the existing size columns

Write \(z,b,c,D\) for the [corner observations](compact_angular_unequal.md#what-one-corner-sees),
using the actual width \(D\) in every class. Thus \(m=z+b+c\)
and \(z\) is the common squared height of the polygon. Let \(p\)
be the product of the hyperbolic sines of the two side distances
from the projected centre, and \(t\) their squared difference.
Then \(b=z(2p+t)\) and
\[
 \frac Dz=\frac{1-k+2p}{1+k}+\frac{kt}{(1+k)^2}.
\]
Since the two squared edge heights are \(z\) times the squared
hyperbolic cosines of those distances,
\[
  2\sqrt{h_i h_j}
    =2z\sqrt{(1+p)^2+t}\ge 2z(1+p)
    =(1+k^2)z+(1+k)^2D-kb .
\]
For a class with \(0\le l\le k\le h\le1\), \(l<1\), use either
\[
              B=2z,\qquad B=(1+l^2)z+(1+l)^2D-hb .           \tag{3}
\]
Both are lower bounds on \(2\sqrt{h_i h_j}\). We also have
\(2\sqrt{h_i h_j}\ge2z\) independently of which bound is used.
In particular, if the length factor in (2) is at least \(A+E\)
with \(A,E\ge0\), then \(2m+y\ge AB+2zE\), even if the second
expression in (3) is negative.

## Five or more sides

Set
\[
        f(a)=\sqrt{1+\frac{1+a}{1-a^2/4}},\qquad 0\le a<2.
\]
By (1) the length factor in (2) is at least \(f(a)/\sqrt{1-k}\).
This function of \(a\) is increasing and convex. Indeed, writing
\(g(x)=f(2x)\), differentiation gives
\[
    (1-x^2)^4 g(x)^3g''(x)=1+12x+14x^2+2x^3(1-x^2)>0 .
\]
Thus \(f(k_i+k_j)-f(0)\ge f(k_i)-f(0)+f(k_j)-f(0)\), by
monotonicity of the derivative. With \(f(0)=\sqrt2\), we get
a local inequality at every corner and a second one on summation,
\[
\begin{aligned}
  2m+y &\ge \sqrt{2/(1-l)}\,B,\\
  \sum(2m+y)&\ge\sum\left[\sqrt{2/(1-l)}\,B+
                                      4z(f(l)-\sqrt2)\right].
\end{aligned}
\]
The extra factor \(1/\sqrt{1-k}\) on the nonnegative difference
was bounded below by one. Every cosine appears twice as a neighbor
and the \(z\)'s of the polygon coincide. This gives the coefficient
four. The tangent at zero yields the simpler bonus \(\sqrt2\,lz\).

## Four sides

For the local row let \(d\) be a lower bound on the sum of all four
cosines. We use the [quadrilateral estimates](compact_angular_speed.md#an-improvement-on-quadrilaterals)
\(d=1/8\) in general and \(d=1/2\) if some consecutive side walls
have an ambient bond. In (1) we have \(q+a\ge(d-k)_+\), so the
length factor is at least
\[
       A_d(l)=\sqrt{\frac{1+(d-l)_+}{1-l}} .
\]
The quotient is increasing on either side of \(d\). Thus
\[
 2m+y\ge A_{1/8}(l) B
        + 2\big(A_{1/2}(l)-A_{1/8}(l)\big)z_{\rm bonded}.
\]
Here \(z_{\rm bonded}\) equals \(z\) if the polygon has such a
bond and zero otherwise. For a corner with an ambient bond its
own cosine is at least \(1/2\), so both factors agree after
tightening \(l\) to at least \(1/2\). All other keys already
have the column `face_bonded` for this share.

For the summed row keep the sum \(u=q+a\) of the other three
cosines. Since \(u\le 1+a\),
\[
 \frac{1}{s_i s_j}\ge 1+\frac{a^2}{4}\ge \frac45+\frac{4u}{25}.
\]
For the last inequality the difference is at least
\((a/2-4/25)^2+9/625\). Hence \(1+u/(s_i s_j)\ge(1+2u/5)^2\).
Using (1) and (2) and counting each cosine three times gives
\[
     \sum(2m+y)\ge
        \sum\left[\frac{B}{\sqrt{1-l}}+\frac{12}{5}lz\right].
\]

## Rounding and control

The [generator](compact_angular_coshes.py) uses each of (3)
separately. It applies the local rows within every size key.
It sums the neighbor comparisons by size and number of retaining
components, both fixed around a polygon. Size five pools all
longer polygons. Each key keeps both cosine endpoints over
all its contributing components, including upper endpoint one
for the unbounded dihedral class. No term divides by \(1-h\).

Each coefficient on the right is rounded down separately on
nonnegative columns. The coefficient of \(b\) in the width
comparison uses an **upper** square-root endpoint before
negation. Differences of square roots use the lower endpoint
of the first and upper endpoint of the second, clipped at zero
only for differences proved nonnegative.

The eight-dimensional control uses one actual centre and computes
the two reverse squares from the neighboring vertex heights and
the common edge heights. It checks the cosine intervals, quadrilateral
thresholds and common polygon heights. It evaluates the rows
in \(\mathbb Q(\sqrt5)\) with an upper enclosure of each width.
For \(k>0\) it uses the decreasing expression
\((1-k)(z+c/k)/(1+k)\) at a positive lower endpoint of the
measured cosine. At a right angle it uses \(z+2X_iX_j\) with an
upper endpoint for the product. These substitutions make the
tested inequalities stronger. They only concern this control.
