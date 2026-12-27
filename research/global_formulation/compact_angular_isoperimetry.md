# A speed bound from the area and perimeter of a polygon

Take a compact hyperbolic Coxeter chamber of dimension nine or ten,
or the eight-dimensional chamber for the control. Keep the parent
[speed measurements](compact_angular_speed.md), the [size and angle
classes](compact_angular_sizes.md) and the same [incenter](compact_inradius_moments.md).
The comparison holds for any interior centre used consistently. It
adds one homogeneous inequality per number of retaining components,
with no new variables. It leaves all 26 feature prices free.

## The comparison

Let \(P\) be a polygon of \(m\ge5\) sides. Take a future timelike
representative \(z\) of the centre, set \(H_p=-\langle z,p\rangle\)
at each unit vertex \(p\), and write \(W=-\langle z_P,z_P\rangle\)
for the squared height of the projection to the span of \(P\).
For a side \(e\), write \(L_e\) for its length. At a corner \(p\)
the intrinsic interior angle is \(\alpha_p\) with cosine \(k_p\).
Use radians. Define
\[
 \phi=\frac{1+\sqrt5}{2},\qquad L_0=\operatorname{arcosh}\phi,
 \qquad L_\infty=2\operatorname{arcosh}\sqrt2 .
\]
With the positive constants \(A,B\) derived below, we have
\[
\begin{split}
 \sum_{p\in P} H_p^2\!\sum_{e\ni p,\ e\subset P}\tanh^2L_e
 \ \ge\ W\bigg[&
       \left(1+\frac3{\sqrt5}\right)m
       +\bigl(4\pi A+10B(L_\infty-L_0)\bigr)(m/5-1)\\
       &+2(A+\sqrt2 B)\sum_{p\in P}\arcsin k_p\bigg] .
\end{split}                                                     \tag{1}
\]
The regular right pentagon with its centre at the projected point
attains equality. No assumption that \(P\) itself is Coxeter is used.

## Area of the triangles from the projected centre

For any face, projection off its retaining outward normals adds
to \(z\) a nonnegative combination of them. Indeed the coefficient
vector is \(G^{-1}f\), where \(G\) is their positive definite Gram
matrix with nonpositive off-diagonal entries and \(f\) is the vector
of their negative products with \(z\). Inverse positivity follows
by scaling \(G\) to unit diagonal and expanding the inverse in
powers of \(I-G\). This nonnegative symmetric matrix has spectral
radius equal to its largest eigenvalue, which is less than one
by positive definiteness of \(G\). The other wall inequalities remain
strict since distinct original outward normals have nonpositive
products. The projected vector has negative square
\(\langle z,z\rangle-f^\top G^{-1}f\), and is future pointing by
its product with \(z\). Normalization puts it in the relative
interior of the face. Nested projections agree. In particular the
projected point \(o=z_P/\sqrt W\) is inside \(P\) and its perpendicular
foot on each side line is on the side. Also \(0\le k_p<1\) by inverse
positivity of the vertex Gram and independence of the two edge
directions.

We use the elementary triangle area formula. With a vertex at the
origin of the Poincaré disk, the oriented area of the triangle with
other vertices \(a,b\) in this order is
\(-2\arg(1-\overline a b)\). Indeed the area form has primitive
\(\omega=2\operatorname{Im}(\overline w\,dw)/(1-|w|^2)\), zero on
radial segments. Under \(w\mapsto(w-a)/(1-\overline a w)\) the
pullback of \(\omega\) is \(\omega+2\,d\arg(1-\overline a w)\).
This map sends the side from \(a\) to \(b\) to a radial segment.
Integration proves the formula. A point at distance \(s\) from the
origin has modulus \(\tanh(s/2)\).

For a side with endpoints \(p,q\), let \(L=L_e\), \(d\) be its
distance from \(o\), and \(r,s\) be the distances from its foot to
\(p,q\). Then \(r+s=L\). Put
\[
 D=\sinh d,\quad u(L)=\tanh(L/4),\quad
 v(D)=\frac{D}{1+\sqrt{1+D^2}}=\tanh(d/2),\quad
 a(L,D)=4\arctan(u(L)v(D)).
\]
Split \(opq\) at the foot. Its two right triangles have areas
\(2\arctan(v(D)\tanh(r/2))\) and the same expression with \(s\).
Concavity in the nonnegative distance gives
\(\operatorname{area}(opq)\le a(L,D)\).
Also \(H_p=\sqrt W\cosh d\cosh r\), and similarly for \(q\).
By convexity of \(\cosh^2 r\),
\[
 \frac{H_p^2+H_q^2}{2W}\tanh^2 L
 \ \ge\ (1+D^2) f(L),\qquad
 f(L)=\cosh^2(L/2)\tanh^2 L .                              \tag{2}
\]

## A supporting plane at the regular right pentagon

The right triangle from the centre of the regular right pentagon
to a vertex and a side midpoint has angles \(\pi/5,\pi/4,\pi/2\).
The angle cosine law gives \(\cosh(L_0/2)=\phi/\sqrt2\) and
\(\cosh d_0=\cos(\pi/4)/\sin(\pi/5)\). Thus \(D_0^2=1/\sqrt5\)
for \(D_0=\sinh d_0\). Evaluating at \((L_0,D_0)\), indicated
by a subscript zero, gives \(a_0=\pi/10\) by the area defect,
\(f_0=\phi/2\) and \(f'_0=3/(2\sqrt\phi)\). Set
\[
 R=\sqrt{1+D_0^2},\qquad T_0=\sqrt{(\phi+1)/2},\qquad
 S_0=\sqrt{(\phi-1)/2}.
\]
The derivatives of \(a\) give the following constants
\[
 A=\frac{2D_0 f_0}{a_D(L_0,D_0)}
   =\frac{D_0 f_0 R(T_0R+1)}{S_0},\qquad
 B=R^2 f'_0-A a_L(L_0,D_0)
   =R^2 f'_0-\frac{D_0^2 f_0 R}{S_0}.
\]
Both are positive. For example \(R^2>7/5,\ f'_0>3/4\),
\(D_0^2<9/20,\ f_0<13/16,\ R<5/4,\ S_0>1/2\).
We claim that for all \(D\ge0,\ L>0\),
\[
 (1+D^2)f(L)\ge
 R^2 f_0+A\big(a(L,D)-\pi/10\big)+B(L-L_0).                \tag{3}
\]

Take the upper tangent of \(\arctan\) at \(t_0=u_0v_0\), and
then of \(v\) at \(D_0\). The latter function is concave since
\(v'(D)=1/(\sqrt{1+D^2}(1+\sqrt{1+D^2}))\) decreases. Write
\(\alpha=v'_0,\ \beta=v_0-\alpha D_0\ge0,\ c=4A/(1+t_0^2)\).
Then \(Aa\le K+c u(\alpha D+\beta)\), with
\(K=Aa_0-c t_0\). Completing the square in \(D\) gives
\[
 (1+D^2)f-Aa\ \ge\
 g(L)=f-c\beta u-\Lambda j-K,\qquad
 \Lambda=(c\alpha/2)^2=\frac{D_0^2 f_0^2}{u_0^2},\quad
 j=\frac{u^2}{f}.
\]
Equality holds at \((L_0,D_0)\) because \(c\alpha u_0=2D_0 f_0\).
In particular \(g'(L_0)=B\) by tangency. Also \(\Lambda<5\)
from the preceding bounds and \(u_0^2=(T_0-1)/(T_0+1)>1/16\).

Here are two derivative checks for convexity of \(g\). First, with
\(s=\cosh L-1\),
\[
 4\cosh^4 L\, (f''-1/4)=2s^5+9s^4+14s^3-12s+7>0
\]
since \(14s^3-12s+7\ge7-8\sqrt{2/7}\). Second, with
\(T=\cosh(L/2)\), \(j=(2-T^{-2})^2/(4(T+1)^2)\).
Differentiating with respect to \(L\) gives, for \(x=T-1\),
\[
\begin{split}
 64T^6(T+1)^3(3/64-j'')={}&
 228x+1818x^2+2875x^3+1816x^4+577x^5\\
 &+218x^6+125x^7+36x^8+3x^9 .
\end{split}
\]
As \(u\) is concave, \(g''\ge1/4-5(3/64)>0\).
The lower tangent to \(g\) now gives (3).

## The perimeter used in (3)

We give the perimeter argument for completeness. Among convex
polygons with at most \(m\) sides and perimeter at most a fixed
\(p>0\), the regular \(m\)-gon of perimeter \(p\) maximizes area.
To see this, fix a vertex by an isometry and take a maximizing
sequence. The vertices remain in a compact ball. In the limit
the convex hull has at most \(m\) sides, area equal to the limiting
area and perimeter at most \(p\). Indeed in a Klein disk take the
limit of the cyclic list of vertices, discarding repeated points
and collinear subdivisions. Positive area is attainable, so the
maximizing hull has interior.

At a vertex let \(e_1,e_2\) be the unit edge tangents pointing to
the neighbors, \(a_1,a_2\) their side lengths and \(\nu_1,\nu_2\)
the outward unit conormals. The two gradients, with the other
vertices fixed, are
\[
 \nabla\operatorname{perimeter}=-(e_1+e_2),\qquad
 \nabla\operatorname{area}
      =\tanh(a_1/2)\nu_1+\tanh(a_2/2)\nu_2 .
\]
The first formula is the distance derivative. For the second,
move the vertex at unit speed. Each swept triangle has signed
first variation \(\tanh(a_i/2)\) times the outward component
of the velocity, by the disk formula with the old vertex at the
origin and the moving point of modulus \(\tanh(\epsilon/2)\).
Thus the perimeter constraint is active, since otherwise a small
outward displacement increases area. If there are fewer than \(m\)
vertices, insert a midpoint of an edge and displace it outward
by \(\epsilon\). The new triangle adds positive first-order area
and only \(O(\epsilon^2)\) perimeter. Recover the extra length
by moving an old vertex off that edge inward by \(O(\epsilon^2)\),
possible since its perimeter gradient is nonzero. Convexity is
preserved for sufficiently small \(\epsilon\), contradicting maximality.

All \(m\) vertices are now strict corners. Stationarity under the
one perimeter constraint makes the area gradient a common multiple
of the perimeter gradient at every vertex. For interior angle
\(\alpha\), \(\nu_1+\nu_2=-\tan(\alpha/2)(e_1+e_2)\).
Independence of the conormals gives \(a_1=a_2\), and the common
multiple is \(\tanh(a_1/2)\tan(\alpha/2)\). Thus all sides and
all angles agree. The orientation-preserving isometry carrying one oriented side to the
next carries each vertex to its successor by the identical turns
and lengths. It is a rotation of order \(m\), giving the regular
polygon.

For the regular polygon with interior angle \(\alpha\), the side
length is
\[
 \ell_m(\alpha)=2\operatorname{arcosh}
             \left(\frac{\cos(\pi/m)}{\sin(\alpha/2)}\right)
\]
by the angle cosine law. Its area increases with side length.
The preceding maximum and the area defect show that \(P\)
has perimeter at least \(m\ell_m(\bar\alpha)\) for
\(\bar\alpha=\sum_p\alpha_p/m\). For \(0<\alpha\le\pi/2\),
\[
 -\ell'_m(\alpha)
  =\frac{\cot(\alpha/2)}
          {\sqrt{1-\sin^2(\alpha/2)/\cos^2(\pi/m)}}
  \ge\frac1{\sin(\alpha/2)}\ge\sqrt2 .
\]
Also \(2\operatorname{arcosh}(\sqrt2\cos x)\) is concave on
\([0,\pi/5]\) by composition of increasing concave
\(\operatorname{arcosh}\) with a concave function. Its chord
at \(x=\pi/m\) bounds \(\ell_m(\pi/2)\) from below. Consequently
\[
 \sum_e (L_e-L_0)\ge
    (m-5)(L_\infty-L_0)+\sqrt2\sum_p\arcsin k_p .             \tag{4}
\]

The triangles from \(o\) partition \(P\). By the area defect,
\(\operatorname{area}(P)-m\pi/10=2\pi(m/5-1)+\sum_p\arcsin k_p\).
Adding (2) and (3) over the sides, using (4) and
\(2R^2 f_0=1+3/\sqrt5\), proves (1).

## Linear form and exact control

For fixed retaining component count \(r\), sum (1) over polygons
of size at least five with that count. The left side is the sum
of the `face_speed` columns of size class five. Write \(C\) for
the sum of `size_z` and \(P_*\) for the sum of `size_angle` in
these same classes. Each polygon contributes \(mW\) to \(C\)
and \(W\) to \(P_*\) by the full turn at the projected point.
Thus the surplus multiplies \(C/5-P_*\ge0\). The cosine charge
uses each individual `size_z` with the lower cosine of its key.
For a direct bond use at least \(1/2\), since projection off
the retaining walls decreases the product of the two normals
before normalization and reduces their lengths. Pairs from
distinct components have lower cosine zero. The unbounded dihedral
pool uses the same lower endpoint as in the size table. The
inequality holds before averaging any labels. The common divisor
\(\sum_p H_p^2\) of the parent model cancels throughout.

The [generator](compact_angular_isoperimetry.py) rounds all three
nonnegative multipliers down to multiples of \(10^{-9}\), using
the same surplus price on \(C/5\) and \(P_*\). It uses lower
square-root bounds in positive factors of \(A,B\), upper bounds
in their denominators, and the opposite choices on the subtracted
term of \(B\). For \(L_\infty-L_0=\log(X/Y)\) use
\(X=3+2\sqrt2,\ Y=\phi+\sqrt\phi\). Round \(X\) down and \(Y\)
up, then take the first ten positive terms of
\(2\sum_{i\ge0}q^{2i+1}/(2i+1)\) at \(q=(X-Y)/(X+Y)\).
Use the [rational bounds](compact_angular_dual.md) on \(\pi\)
and on \(\arctan(k/\sqrt{1-k^2})\), rounding the product for each
cosine key down again.

The control reconstructs the exact incenter of the stored
eight-dimensional example and checks all wall signs. It reads the
two actual endpoints of each edge, computes \(\tanh^2 L\) from
their Lorentz products and checks each cosine lower endpoint
against the full inverse vertex Gram. For every long polygon it
computes \(W\) from the retaining walls and evaluates every row
in \(\mathbb Q(\sqrt5)\). The coefficient of `size_angle` must be
constant around each polygon, so its contribution uses exactly
one copy of \(W\) times that coefficient. This tests the inequality
separately on every contributing polygon. No dimension exclusion
or improvement of an optimization result is asserted.
