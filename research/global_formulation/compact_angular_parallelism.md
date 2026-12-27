# The two angles of parallelism at a corner

The [generator](compact_angular_parallelism.py) uses the three
[size measurements](compact_angular_sizes.md) of each corner. The argument
applies to every compact Coxeter chamber of dimension nine or ten and to
the control in dimension eight. Keep the same incenter, all incidence
data, all 26 free feature prices and all rows of the parent. The new
comparisons are homogeneous in the same normalization. They cover all
labels and side lengths. The proof awaits independent review.

## Looking toward the two next sides

In a polygon with at least four sides, fix a corner \(p\) and let \(k\)
be its interior cosine. Write \(r(k)=\operatorname{artanh} k\).
From each side length \(L_i\) subtract the radius at the far end \(q_i\)
only. The result \(D_i=L_i-r(k_{q_i})\) is positive. Define
\[
 \Pi(D)=2\arctan e^{-D},\qquad \beta_i=\Pi(D_i).
\]
This is the angle under which the forward ideal endpoint of the
next side is seen from \(p\), measured from the current side.
Indeed the perpendicular at \(D_i\) shares this endpoint, by the
[side calculation](compact_angular_corner_lengths.md). In particular
\(\cos\beta_i=\tanh D_i,\ \sin\beta_i=\operatorname{sech}D_i\).

Put \(w=1\) for a polygon of at least five sides and let \(w\)
be the opposite cosine for a quadrilateral. In the notation of the
same calculation the value of the negative normal product with both
neighboring cosines set to zero at fixed \(D_1,D_2\) is
\[
 q_{00}=\sinh D_1\sinh D_2-k\cosh D_1\cosh D_2\ge w .
\]
For a quadrilateral this follows from the negative sign of the first
factor in the product formula for \(q-1\). For a longer polygon that
factor is positive and remains so on setting both cosines to zero.
Consequently
\[
 k\le\cos\beta_1\cos\beta_2-w\sin\beta_1\sin\beta_2
 \le \tfrac12(1-w)+\tfrac12(1+w)\cos(\beta_1+\beta_2).
\]
As both angles are less than \(\pi/2\), this proves
\[
 \beta_1+\beta_2\le Q(k,w)=2\arcsin\sqrt{\frac{1-k}{1+w}}.       \tag{1}
\]
For \(w=1\) the right side is the interior angle itself. This proof
uses only nonobtuseness and the supporting lines of the polygon.

## How the opposite angle disappears

Use the same squared height \(M=H_p^2\) at both outgoing sides.
Let \(z\) be the squared projection height of the polygon. Thus
\(M-z=b+c\ge0\). For a quadrilateral bound the part weighted by
\(M-z\) with \(Q(k,0)\). In the part weighted by \(z\) we can use
\(Q(k,k)\) after summing opposite pairs. Indeed
\[
 \partial_w Q(k,w)=-\frac{\sqrt{1-k}}{(1+w)\sqrt{k+w}}
\]
is increasing in \(k\). Integrating over a square gives
\(Q(k,w)+Q(w,k)\le Q(k,k)+Q(w,w)\), also at zero by continuity.
Both \(Q(k,k)\) and \(Q(k,0)\) decrease in \(k\). We may use the
lower class cosine \(\ell\) in each. For longer polygons use
\(Q(\ell,1)\) on the entire weight.

## How the other endpoint disappears

For one orientation of a side put \(a\) equal to the distance to
the common perpendicular foot from \(p\) and \(a'\) the distance from
the far end. The side projection has squared height
\(e=M-X^2=M\operatorname{sech}^2 a\), where \(X\) is the height on
the unit edge direction up to sign. The same positive \(e\) occurs
at the far endpoint. The [projection argument](compact_angular_sectors.md)
puts the foot on the side, so \(a+a'=L\).

Choose a common \(0<\mu\le1\) for the entire polygon. Put
\(t=X^2/M=\tanh^2a\), \(u=\mu(1-t)\) and \(A=\operatorname{arcosh}(1/u)\).
The angle \(\Pi\) has derivative \(-\operatorname{sech}D\) and is
convex for \(D\ge0\). The tangent at \(A\) gives
\[
 M\beta\ge M\arcsin u+\mu e(A-a-a'+r(k_q)).
\]
The equality of the two side weights allows two changes in this sum.
Over all oriented sides we can replace \(a+a'\) by \(2a\) and
\(r(k_q)\) by \(r(k_p)\). Hence the total is bounded below by the sum
of \(M g_\mu(t)+\mu e r(k_p)\), where
\[
 g_\mu(t)=\arcsin u+u\big(\operatorname{arcosh}(1/u)
                                      -2\operatorname{artanh}\sqrt t\big).
\]
The cancellation of the derivatives of the first two terms gives
\[
 \frac{g_\mu''(t)}{\mu}
 =\frac1{1-t}\left(\frac1{\sqrt t}-
          \frac1{\sqrt{1-\mu^2(1-t)^2}}\right)+\frac1{2t^{3/2}}>0
 \quad(0<t<1),
\]
since \(1-\mu^2(1-t)^2\ge 2t-t^2\ge t\).
For \(0<s<1\), use the tangent at \(s^2\), valid also at zero
by continuity. With \(u_s=\mu(1-s^2)\) its contribution including
the radius is at least
\[
 C M+K e+B X^2,\qquad
 C=\arcsin u_s+\mu s,\quad B=-\mu/s,\quad
 K=\mu\big(\operatorname{arcosh}(1/u_s)-2\operatorname{artanh}s+r(\ell)\big).
\]
The parameter \(s\) can vary by class because only \(\mu\) was used
to change endpoints.

## The linear comparison

Use \(Q_*=Q(\ell,\ell), Q_0=Q(\ell,0)\) for quadrilaterals and
\(Q_*=Q_0=Q(\ell,1)\) otherwise. The two side weights at a corner
sum to \(2z+b\) and the two directional squares sum to \(b+2c\).
Subtract the lower estimate from the upper estimate and sum over
all corners at a fixed polygon size class and number of retaining
components. Each polygon is included in full. The result is
\[
 \sum\big[(Q_*-2C-2K)z+(Q_0-2C-K-B)b+(Q_0-2C-2B)c\big]\ge0.
\]
The generator uses outward rational bounds for the logarithms,
square roots and arctangents. It rounds the coefficients up on
nonnegative measurements. The adaptive tangent uses the side
length \(r(\ell)+\operatorname{arcosh}\sqrt{(1+w)/(1-\ell)}\)
with \(w=\ell\) or 1 to choose a rational \(s\). No geometric
equality at this length is assumed. The separate control evaluates
all rows on the compact example using its measured projections.
