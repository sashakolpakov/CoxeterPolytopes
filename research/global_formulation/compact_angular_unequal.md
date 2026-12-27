# Two different distances to the sides of a polygon

Use the [angular LP](compact_angular_model.md) and its
[polygon sizes](compact_angular_sizes.md) in dimension nine or ten.
Project the same interior centre to every polygon. This construction
applies to all meeting labels and all edge lengths. It uses only the
existing columns and keeps all 26 feature potentials free. The
eight-dimensional chamber supplies a control. Geometric review is pending.

## What one corner sees

Let \(z=Z^2>0\) be the squared projection height on the polygon,
\(\Delta\) the angle at the projected centre between the two
perpendiculars to the sides, and \(k\in[0,1)\) the cosine of the
interior angle at this corner. If \(a_1,a_2\) are the hyperbolic
sines of the distances to the sides, put
\[
 p=a_1a_2,\qquad t=(a_1-a_2)^2,\qquad B=a_1^2+a_2^2=2p+t.
\]
All nonnegative \(p,t\) are allowed for the estimates below. The
[angle formula](compact_angular_perspective.md) and the two-height
inverse Gram calculation give
\[
 \cos\Delta=\frac{p-k}{\sqrt{(1+p)^2+t}},\qquad
 b=z B,\qquad c=z\frac{k^2B+2kp}{1-k^2}.
\]
At a vertex with squared height \(m=H^2\) releasing \(i,j\),
\(b=2(m-z)-X_i^2-X_j^2\) and \(c=X_i^2+X_j^2-m+z\).
Also
\[
 w=(X_i-X_j)^2=z\,\frac{1-k}{1+k}\,t,\qquad
 D=\frac{(1-k)m-w}{1+k}
   =z\left(\frac{1-k+2p}{1+k}+\frac{kt}{(1+k)^2}\right).
\]
For \(k>0\) this last expression equals
\((1-k)(z+c/k)/(1+k)\).

## The two boundary cases determine all linear turn bounds

Fix \(0<k<1\). To prove
\[
            \frac{\Delta}{2\pi}\ \ge\ A-Pp-Tt,\qquad P,T\ge0,
                                                               \tag{1}
\]
it suffices to check \(t=0\) and \(p=0\). Indeed change coordinates to
\(u=p-k,\ s=(1+k)(1-k+2p)+t>0\). In these affine coordinates
\(\Delta=\pi/2-\arctan(u/\sqrt s)\). Its Hessian has determinant
\[
           -\frac{3u^2+s}{4s(u^2+s)^3}<0 .
\]
Adding an affine function preserves this sign, so there is no interior
minimum. For \(P,T>0\) the left side of (1) minus the right side tends
to infinity at infinity. When a slope vanishes, increase both slopes
by \(\epsilon>0\), apply the argument and let \(\epsilon\) decrease to
zero.

On the two axes the left sides and their negative derivatives are
\[
\begin{array}{c|cc}
 & \Delta/(2\pi)& -\text{derivative}\\ \hline
 t=0 & \arctan U/\pi & U/(2\pi(1+p))\\[2pt]
 p=0 & 1/4+\arctan V/(2\pi) & V/(4\pi(1+t))
\end{array}
\qquad
U=\sqrt{\frac{1+k}{1-k+2p}},\qquad V=\frac{k}{\sqrt{1+t-k^2}}.
\]
Both functions are convex because the displayed derivative magnitudes
decrease. Take one tangent on each axis, use its slope and take the
smaller of the two intercepts. If the first intercept is at most
\(1/4\), the constant \(1/4\) on the second axis suffices. The
[generator](compact_angular_unequal.py) takes first-axis contacts at
\(p=1/16,k,k+1/2\). A rational search for a matching second intercept
only selects the tangent. Each chosen line uses the outward square-root
and [arctangent bounds](compact_angular_dual.md).

For an interval with positive lower cosine \(l\), first prove (1)
at \(l\). At fixed \(p,t\) the angle increases with \(k\), so the
same lower estimate works at the true \(k\). Increase \(P\) to
\(2T\) if necessary and put \(J=P-2T\ge0\). The identity for \(c\)
gives
\[
          zp\le zp_l=\frac{1-l^2}{2l}c-\frac{l}2 b.
\]
Consequently the angle column on these observations is at least
\[
             A z+(Jl/2-T)b-\frac{J(1-l^2)}{2l}c .             \tag{2}
\]
The three coefficients are rounded down before substituting the
vertex formulas. Apply (2) both within a component and in each
positive-cosine size class, with the same normalization as the
respective parent column. The angular lift uses the actual integral
of \(z\Delta/(2\pi)\) on each class.

For each key of the size table, the sum of its three angle columns
equals the sum on all original corner classes with that key. A
within-component pair uses its retained component count, label,
path distance and cosine interval. A pair in distinct components
uses the unordered degrees and the right-angle key. These are the
same assignments already used for \(z,b,c\). Each corner occurs
exactly once on either side.

## Equalities on the same observations

The same partition applies to the **actual** \(D\). Consequently,
for each size key the three `size_width` columns sum to the total
of the corresponding `direction_in` observations for a key inside
a component. For a right-angle key the sum instead uses
\(D=z+2X_iX_j\). In the [original model](compact_angular_model.py)
the `projection_out` column already counts the unordered corners.
The `dot_out` column counts the product once for unequal degrees
and twice for equal degrees. Its coefficient in the equality is
therefore two for different degrees and one for equal degrees.
These identities impose no approximation on \(D\).

The function `reverse_targets(n)` names the following scalar rows
of the parent model. Their exact coefficients can be read directly
from the stored scalar blocks. On the geometric lift each row is
zero.

* In [the size table](compact_angular_sizes.py), `size_cost_r_j`
  is the sum of \(z-jz\Delta/(2\pi)\) over corners with \(r\)
  retaining components in size class \(j\). For \(j=3,4\) these
  polygons have exactly \(j\) corners and each has a common \(z\).
  Summing their turns gives the equality. The class \(j=5\) also
  includes larger polygons and keeps its one-sided bound.
* In [the weighted table](compact_angular_weighted.py),
  `walk_angular` is the sum of \(z\) once per polygon minus
  the sum of the original angle observations. Indeed the
  [walk decomposition](compact_angular_weighted.md) of \(z\)
  counts the polygon in each supporting face with that face's
  weight. All the turns of a polygon add to \(2\pi\).
* `walk_long` subtracts from this same once-per-polygon total
  the triangle and quadrilateral weights and the sum of
  `size_angle_5` over all keys. The latter is exactly the turn
  measure restricted to polygons with at least five corners.
  This equality also follows by summing the angle consistency
  equations and the preceding equalities.

The original regressions sometimes fill individual columns with
endpoints of inequalities. The geometric lift in all these equations
uses the actual values of the common observations.

## Exact loss in the cotangent bound at given difference

Put \(\nu=\sqrt{(1+p)^2+t}-1-p\). Then \(t=\nu(2+2p+\nu)\).
For \(t>0\), subtract \(\cot^2(\Delta/2)=(1-k+2p+\nu)/(1+k+\nu)\)
from \(D/z\) and divide by \(t\). The result is
\[
       \frac{k}{(1+k)^2}+
       \frac{2(p-k)}{(1+k)(1+k+\nu)(2+2p+\nu)} .
\]
For fixed \(t\), this is least at \(p=0\). Indeed the second
denominator increases with \(p\), since
\((1+k+\nu)(2+2p+\nu)=(1+k)(2+2p+\nu)+t\). For \(p\ge k\)
the second term is already nonnegative. The case \(t=0\) has
zero loss. Thus with \(s=w/z\) and \(u=\sqrt{1+s(1+k)/(1-k)}\),
\[
 \frac{D}{z}-\cot^2(\Delta/2)
   \ \ge\ g_k(s)=\frac{ks}{1-k^2}
              -\frac{2k(u-1)}{(1+k)(u+k)} .
\]
This is sharp for each \(s\) on the closed quadrant. The derivative
\[
     g'_k(s)=\frac{k}{1-k^2}
            \left(1-\frac{(1+k)^2}{u(u+k)^2}\right)
\]
is nonnegative and increasing in both \(s\) and \(k\). For the latter
use
\[
     \frac{u+k}{1+k}
        =1+\frac{s}{1-k+\sqrt{(1-k)^2+s(1-k^2)}} .
\]
Since \(g_k(0)=0\), a lower cosine \(l\le k\) suffices in \(g\).
Taking its tangent where \(u=r>1\) gives
\[
 z\cot^2(\Delta/2)\le D-Lw+Nz,\quad
 L=\frac{l}{1-l^2}\left(1-\frac{(1+l)^2}{r(r+l)^2}\right),\quad
 N=\frac{l(r-1)^2(2r+1+l)}{(1+l)r(r+l)^2}.                    \tag{3}
\]
The within-component rows with upper cosine \(h<1\) use
\(w\ge(1-h)m-(1+h)D\). In the existing tangent
\(z\Delta/(2\pi)\ge a z-b_0 z\cot^2(\Delta/2)\), \(b_0\ge0\),
insert (3) and this lower estimate of \(w\). Here \(r=17/16,5/4\)
and the tangent parameter is the rounded square root of
\((r+l)/(r-l)\). These choices are independent of the chamber.

## Summing the width comparison by size

For the size columns we only know the sums of \(z,b,c\) on each
class. Keep the parent width observations at their original values.
For \(l>0\), set
\[
   D_l=\frac{1-l}{1+l}(z+c/l),\qquad
   w_l=(1-l)b-\frac{(1-l)^2}l c .
\]
We have \(D\le D_l\). To use \(w_l\) as well, keep \(B=b/z\)
fixed. First suppose \(p_l\le B/2\). Consider the auxiliary corner
with cosine \(l\), product \(p_l\) and difference \(B-2p_l\).
Its turn is at most the true turn since
\((p-k)/\sqrt{1+B+p^2}\) increases with \(p\) and decreases with
\(k\). Its two observations in (3) are exactly \(D_l,w_l\).
If \(p_l>B/2\), then \(w_l<0\), so already
\(z\cot^2(\Delta/2)\le D\le D_l\le D_l-Lw_l+Nz\). This proves
the upper estimate \(D_l-Lw_l+Nz\) in both cases. For \(k=0\)
use \(z+b\) by \(2p\le B\).

Sum these upper estimates at a fixed number of retaining components,
separately on triangles, quadrilaterals and polygons of at least five
sides. For an \(m\)-gon all \(z\)'s are equal and the turns sum to
\(2\pi\). Convexity of \(\cot^2 x\) on \((0,\pi/2)\) gives a lower
bound \(mz\cot^2(\pi/m)\) for the sum being estimated. Thus use the
respective multipliers \(1/3,1,1+2/\sqrt5\) on the sum of the \(z\)'s.
Apply the comparison for \(r=17/16,5/4,2\), with the five-side
multiplier rounded down and the three upper coefficients rounded up.
The large dihedral pool only needs its lower cosine. No upper bound
on the number of sides or on a label is used.

## Control

The measured check uses the same centre on all 1,148 corners. It
encloses \(k,p,B\) directly from the squared quantities in
\(\mathbb Q(\sqrt5)\) and encloses each turn using
\[
 \frac{\Delta}{2\pi}=\frac14+\frac1{2\pi}
       \arctan\frac{k-p}{\sqrt{1-k^2+B+2kp}} .
\]
It checks that each polygon's interval sum contains one. The
lower endpoints for the angle and \(D\) make the tested local
inequalities stronger. The check assigns the same lower endpoint to
each incidence in both tables and verifies both cancellations exactly.
For the reverse rows it also chooses one common rational angle
fraction per incidence in its enclosure, distributing the gap above
the lower endpoints up to a total of one per polygon. It checks
the cancellations for those fractions with the measured \(z\)
once per polygon. The summed width inequalities use the exact
measured \(z,b,c\). This checks the array on one chamber and supplies
no dimension exclusion.
