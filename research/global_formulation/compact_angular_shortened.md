# Two weighted comparisons for shortened sides

These proposed [rows](compact_angular_shortened.py) apply to every
quadrilateral and longer two-face in the compact angular model in
dimensions nine and ten, with the same lift in dimension eight for
control. They keep the original interior centre, all normalizations
and all 26 feature prices. No bound on the number of sides or on the
labels is used. Geometric review and a global certificate remain separate.

## Two sides at a corner

Use the [corner length calculation](compact_angular_corner_lengths.md).
At each corner take the lower endpoint \(k\) of its interior cosine
class, and write \(s=\sqrt{1-k^2}\), \(r(k)=\operatorname{artanh} k\).
Let \(w\) be the lower cosine at the opposite corner of a quadrilateral,
and \(w=1\) for a longer polygon. The two outgoing sides have lengths
\(L_i\) and far endpoint cosines bounded below by \(u_i\). Put
\[
 D_i=L_i-r(u_i),\qquad T_i=D_i-r(k).
\]
Then \(T_i>0\) and
\[
 \sinh D_1\sinh D_2-k\cosh D_1\cosh D_2\ge w.                 \tag{1}
\]
Indeed with the true cosines, the left side is the negative inner
product after replacing both far cosines by zero at fixed remainders
in the factorization of the corner length calculation. When the
original inner product is at most \(-1\), the factor determining the
sign is unchanged and the new negative inner product is at least one.
Otherwise this replacement increases the negative inner product.
Decreasing the near cosine weakens (1). Decreasing the far cosines
increases the two \(D_i\), which preserves (1) since
\(\tanh D_j>k\ge k\tanh D_i\) throughout.

Set \(x_i=\exp T_i\), \(U=x_1x_2\), \(d=(1-k)/(1+k)\).
Multiplying (1) by \(2(1+d)\) gives
\[
 2(1+d)w\le U+d^2/U-x_1/x_2-x_2/x_1
        =4\sinh T_1\sinh T_2-(1-d^2)/U .
\]
Thus
\[
 \sinh T_1\sinh T_2\ge \frac{w}{1+k},\qquad
 \frac{T_1+T_2}{2}\ge
 f(k,w)=\log\frac{\sqrt{1+w}+\sqrt{k+w}}{\sqrt{1+k}} .      \tag{2}
\]
The second inequality follows by using \(x_1/x_2+x_2/x_1\ge2\) and
solving the resulting quadratic in \(U>1\).

## The product of the two side distances

Write \(M=H^2=z+b+c\) for the squared vertex height, \(z\) for the
common squared polygon height and \(e_i=M-X_i^2\) for the squared
height on side \(i\). In the [size observations](compact_angular_unequal.md)
we have \(e_1+e_2=2z+b\) and \(X_1^2+X_2^2=b+2c\). Define
\[
 P=\sqrt{(e_1-z)(e_2-z)}.
\]
Each \(e_i\ge z\) by projection. Applying convexity of \(\sinh\) to
the terms of weight \(z\), then the arithmetic and geometric mean
inequality to the two remaining terms, gives
\[
 \sum_{i=1}^2 e_i\sinh T_i\ \ge\
 2z\sinh f(k,w)+2P\sqrt{w/(1+k)}.                           \tag{3}
\]
In particular, on polygons with at least five sides subtract
\(P/\sqrt{1+k}\) from the left side of the linear row (3) of the
[corner length calculation](compact_angular_corner_lengths.md).
This is valid for every choice of its tangents. Indeed its two
endpoint upper estimates bound \(e\sinh T\) once per unoriented
side. Summing half of (3) over corners counts every side exactly
once. The product term in this argument vanishes at the available
uniform opposite bound \(w=0\) for quadrilaterals.

## A Cauchy inequality with the endpoint radii retained

Let \(a_i=\operatorname{sech} D_i\). Dividing (1) by the product
of the two coshes gives
\[
 k\le\sqrt{(1-a_1^2)(1-a_2^2)}-wa_1a_2
 \le 1-\tfrac12(a_1^2+a_2^2)-wa_1a_2
 \le 1-\tfrac14(1+w)(a_1+a_2)^2.
\]
Since \(\sqrt{e_1e_2}\ge z+P\), Cauchy's inequality yields
\[
 \sum_i e_i\cosh D_i\ \ge\
 \frac{(\sqrt{e_1}+\sqrt{e_2})^2}{a_1+a_2}
 \ \ge\ \tfrac12(4z+b+2P)\sqrt{\frac{1+w}{1-k}} .           \tag{4}
\]

For a side with endpoints \(p,q\) put \(r_p=r(k_p)\),
\(r_q=r(k_q)\) and \(T=L-r_p-r_q\). Monotonicity of the increments
of \(\cosh\) gives
\[
 \cosh L\ge\cosh(T+r_p)+\cosh(T+r_q)-\cosh T.
\]
Multiply by the common \(e\) and sum over both orientations of
every side. The two positive sums agree by reversal. At the near
endpoint \(\cosh T=s\cosh D-k\sinh T\). Consequently
\[
 \sum_{p,i}e_i\cosh L_i\ge
 \sum_{p,i}e_i\big[(2-s)\cosh D_i+k\sinh T_i\big].          \tag{5}
\]
This step retains the two distinct endpoint radii. Simply replacing
the far radius by the near one in the addition formula would give an
upper estimate in place of the required lower estimate.

For an upper estimate, let \(a,a'\) be the distances along a side
from its perpendicular foot to the two endpoints. Projection lands
on the segment as in the [two-end calculation](compact_angular_coshes.md).
We have \(L=a+a'\), \(X^2=e\sinh^2 a\) and
\(\cosh L\le(\cosh(2a)+\cosh(2a'))/2\).
Summing over both orientations bounds the left side of (5) above by
\(\sum_{p,i}(e_i+2X_i^2)=\sum_p(2z+3b+4c)\).
Inserting (3) and (4) into (5) proves
\[
 \sum_p (2z+3b+4c)\ge
 \sum_p\left[
 A(k,w)(4z+b+2P)+2kz\sinh f(k,w)+2kP\sqrt{w/(1+k)}
 \right],\qquad
 A(k,w)=\frac{2-s}{2}\sqrt{\frac{1+w}{1-k}} .                \tag{6}
\]

On a quadrilateral use \(w=0\) on the right and add
\(2z(\sqrt{1+k}-1)\) at each corner. Indeed \(f\) increases with
\(w\) and \(A(k,0)\ge1/2\). The term in \(4z\) alone therefore
leaves at least \(2z(\sqrt{1+w}-1)\) beyond its value at zero.
Opposition permutes the four corners and preserves \(z\).

## Exact linear rows

The true interior cosine \(K\) lies in the
[class interval](compact_angular_coshes.py) \([k,h]\).
At a right angle the recorded width is \(z+2P\). In a positive
cosine class the side observations give \(2P=(1/K-K)c-Kb\).
We use both the zero lower bound there and, in a second row,
\((1/h-h)c-hb\) when \(h<1\). The pooled class with \(h=1\)
retains zero. These are lower bounds even if a linear expression
is negative.

All prices of the nonnegative quantities in the lower estimates are
first rounded down with rational square root enclosures. In particular
we lower bound \(\exp f\) by the larger of one and the quotient of
its lower numerator by its upper denominator. Only after rounding
the price of \(2P\) down do we substitute a signed lower bound on
\(2P\). All final coefficients of the upper estimate minus the
lower estimate are rounded up on nonnegative columns. We sum by
size class and number of retaining components, both constant along
each polygon. All expressions are homogeneous in the observations,
including when the ordinary mass vanishes in the relaxation. They
give necessary inequalities without establishing strict separation.

The module uses the [shared control](compact_angular_flux_control.py)
on the eight-dimensional chamber. It needs only the squared heights,
the two side observations and the enclosed widths at right angles.
The control takes the endpoint of each width interval adverse to
the tested inequality.
