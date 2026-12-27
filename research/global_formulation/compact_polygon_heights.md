# One inequality for every polygon

Let \(F\) be a positive linear height on the chamber with
\(F\le1\) on its unit points. Write \(F(v)=-z_0\cdot v\), where
\(z_0\) is future timelike and its normalization is **interior**.
Put \(\delta=-z_0^2>0\). All calculations use this same functional.
For any two-face, let \(S\) be the set of retained walls, \(G_S\)
their Gram and \(f_S=(F(n))_{n\in S}\). Put
\[
 Z^2=\delta+f_S^\top G_S^{-1}f_S.
\]
Indeed the projection of \(z_0\) onto the Lorentz span of the
polygon adds the nonnegative combination \(G_S^{-1}f_S\) of
retained normals. Its square is \(-Z^2\). After normalization it
lies at a point \(O\) interior to the polygon by acuteness against
every remaining wall. The polygon is nonobtuse. Projecting its
side normals off \(S\) adds nonnegative combinations of those
normals, so distinct projected sides have nonpositive products.

At a corner \(v\) write \(H_v=F(v)\),
\(k_v=\cos\theta_v\) and \(r_v=\sqrt{(1+k_v)/(1-k_v)}\).
In particular \(Z\le H_v\le1\) and \(r_v\ge1\).
For a collection of corners and positive numbers \(u_v\)
satisfying \(\sum_v\arctan u_v\ge\pi\), put
\(a_v=u_v/(1+u_v^2)\). Then
\[
 \boxed{\quad Z\sum_v a_v\le
         \sum_v a_v u_v\,H_v/r_v .\quad}                 \tag{1}
\]
The collection may be any subset of the corners. In particular,
only a lower bound for the number of sides is needed.
One may also replace \(H_v\) by an upper estimate and \(r_v\)
by a positive lower estimate on the right.

To prove this, join \(O\) to the corners and drop perpendiculars
to the sides. Their feet are on the sides by the same projection
argument as above. The radial segment at a corner splits its
interior angle as \(s+t=\theta_v\). The corresponding two angles
at \(O\) are \(f(s),f(t)\), with
\[
 f(s)=\arctan\big((Z/H_v)\cot s\big).
\]
This follows from the hyperbolic right triangle cosine rule and
\(\cosh d(O,v)=H_v/Z\). The function is convex for
\(0\le s\le\pi/2\), since for \(w=Z/H_v\le1\) its derivative
is \(-w/(\sin^2 s+w^2\cos^2 s)\). Sum the angles at \(O\)
and use the midpoint of each split to get
\[
             \sum_v\arctan(Zr_v/H_v)\le\pi .
\]
The function \(x\mapsto\arctan(1/x)\) is convex for \(x>0\).
Its tangent at \(1/u_v\), evaluated at \(x=H_v/(Zr_v)\), is
\(\arctan u_v+a_v(1-u_v x)\). Sum the tangent inequalities
and multiply by \(Z\). This proves (1).

For \(m\ge3\) known corners even the equal choice
\(u_v=\tan(\pi/m)\) gives a row. Unequal choices let us
account for the actual angles at the known vertices. One may
check an angle budget without trigonometric evaluation, for example
by a strictly negative imaginary part of
\(\prod_v(1+\mathrm{i}u_v)\).
If that part is zero, the sum of strictly positive angles is a
positive integer multiple of \(\pi\), which also suffices.

## A conic constraint and a scalar row

For \(A=\sum_v a_v\), put \(b_v=a_v u_v/(A r_v)\).
With \(B=\sum b_v H_v\), (1) says
\[
 \begin{pmatrix}
 B&\sqrt{\delta}& f_S^\top\\
 \sqrt{\delta}&B&0\\
 f_S&0&B G_S
 \end{pmatrix}\succeq0 .
\]
This follows immediately by the Schur complement. Normalizing
\(z_0\) *before* bounding the heights sets the square root to one
and gives the same homogeneous constraint with rescaled heights.
With second moments one can instead square the scalar inequality,
or apply Cauchy with weights \(a_v/A\) to obtain
\[
              Z^2\le\frac1A\sum_v a_v (u_v H_v/r_v)^2 .             \tag{2}
\]
Each term has to refer to the same polygon before averaging.
One must use the actual angular data or bounds valid on the
event supporting the row. No independence of the corners is used.

## An edge product with no angle variables

Return to the marked vertex \(p\) with \(H_p=1\).
Use any two edges \(i,j\) and their actual unit dual directions
\(U_i,U_j\). Write
\[
 k=U_i\cdot U_j,\quad t_i=\tanh L_i,\quad
 s=t_i t_j,\quad r=\sqrt{(1+k)/(1-k)},\qquad
 \sigma=\frac{r+1}{3r+1}.
\]
Let \(P\) be the squared norm of the projection of \(x\) onto
the two directions. Orthogonal decomposition gives \(Z^2=1-P\).
When the two edges have different closing walls,
\[
 \boxed{P\ \ge\ 2-4\sigma+
                    \sigma^2\,\frac{s-k}{1-k}.}              \tag{3}
\]
In particular, no upper cutoff for finite labels, edge lengths
or disjoint distances occurs in this constraint. It uses the
same product of the lengths as the [opposite-wall
test](compact_opposite_products.md).

Put \(b=(r+3)/(3r+1)=4\sigma-1\) and \(v=\sqrt b\).
Use \(u_p=rv\) and three further corners with \(u=v\).
There are at least four corners because the closing walls are
different. The choice satisfies
\(\arctan(rv)+3\arctan v=\pi\), by the imaginary part identity
and \(0<\arctan(rv)+3\arctan v<2\pi\). Define
\(D_e=1-H_e^2(1-k_e)/(1+k_e)\) at each of the other
three corners. As \(r(1+b)/(1+r^2 b)=4r/(r+1)^2\), (2) gives
\[
              P\ \ge\ 1-b+\sigma^2\sum_{e}D_e .            \tag{4}
\]

### Five or more sides

In this case \(P\ge1-b+\sigma^2\). Indeed the corner
inequality gives \(A(z)=\arctan(rz)+4\arctan z\le\pi\)
at \(z=Z\). At \(z^2=b-\sigma^2\) the imaginary part
of \((1+\mathrm{i}rz)(1+\mathrm{i}z)^4\), divided by \(z\), is
\[
 (r+4)-(6r+4)z^2+rz^4
   =-\frac{(r+1)^2(23r^3+66r^2+31r+4)}{(3r+1)^4}<0.
\]
Thus \(A(z)>\pi\) there. Monotonicity gives \(Z^2<b-\sigma^2\),
and \(s\le1\) proves (3).

### Four sides

Use the [edge normalization](compact_edge_squares.md) and set
\(B=R_i\cdot U_j,\ B'=R_j\cdot U_i,\ D=1-k^2\).
The shadow bounds give \(0\le B,B'\le s-k\).
In the plane the spatial part of the first scaled closing wall
is
\[
 V_i=U_i+B(U_j-kU_i)/D,\qquad
 \ell_i^2=1-t_i^2+B^2/D
\]
where \(\ell_i\) denotes the length of the **projected** normal.
Use the reverse definitions for \(V_j,\ell_j\). At the
adjacent corner the cosine is \(g_i=B/(\ell_i\sqrt D)\).
Indeed the remaining original side has unit normal
\((U_j-kU_i)/\sqrt D\) in the plane. We obtain
\[
 D_i\ge\frac{2g_i}{1+g_i}
      =\frac{2B}{B+\sqrt{D(1-t_i^2)+B^2}}
      \ge\frac{B}{1-k}.
\]
For the last step use \(t_i\ge k+B\). The square root is
then at most \(D-kB\), so the denominator is at most
\(D+(1-k)B\le2(1-k)\).

At the fourth corner the cosine is
\[
       g=\frac{s-k-B-B'+kBB'/D}{\ell_i\ell_j}.
\]
The numerator comes from \(s-V_i\cdot V_j\). By AM–GM,
\[
 \ell_i\ell_j\le1-s+\frac{B^2+(B')^2}{2D}
       \le1-s+(s-k)^2/D\le1-k .
\]
Consequently \(D_{\rm last}\ge g\ge(s-k-B-B')/(1-k)\).
Adding the two adjacent estimates gives
\(\sum D_e\ge(s-k)/(1-k)\), as required.

### Also keeping the endpoint heights

For a neighbor \(i\), set \(X_i=F(U_i)\),
\(w_i=\tanh(L_i/2)\), and \(h_i=\operatorname{sech} L_i\).
In the edge plane,
\[
 H_i^2=1-X_i^2+\left((t_i-X_i)/h_i\right)^2
       \le1-X_i^2+w_i^2.
\]
The last bound uses \(w_i\le X_i\le t_i\).
For every rational \(q\) the circle identities and
\(h_i(w_i-q)^2\ge0\) therefore give
\[
 D_i\ge X_i^2- (1-h_i)+2q(t_i-w_i)-q^2h_i.              \tag{5}
\]
Equation (4) with (5) at one or both neighbors works for any
number of sides at least four, dropping the fourth nonnegative
deficit. This row can be imposed for every \(q\) by a matrix
of order two when the other parameter is fixed.

## Keep both ends of the two sides through the maximum

There is a second choice of coefficients in (3).
The [shared-side comparison](compact_wall_prices.md#radius-and-polygon-corners)
keeps the angular split at \(p\) for the contributions from
its two neighbors. Write
\[
 L_r(z)=2\arctan(rz)+\arctan(z/r)+\arctan z .
\]
If there are four sides the comparison gives
\[
 L_r(Z)+(Z/2)(g_i+g_j+g)\le\pi .
\]
Indeed \(-f'(s)\ge Z\). Increasing any of the other three
angles to a right angle saves at least \(Z\) times its angle
deficit in the full angle sum. Each deficit satisfies
\(\arcsin g\ge g\). For five or more sides
\(L_r(Z)+\arctan Z\le\pi\).

In the first case \(g_i\ge B/(1-k^2)\) by the same square
root bound as above, with the analogous estimate at \(j\).
The fourth corner satisfies \(g\ge(s-k-B-B')/(1-k^2)\)
by the projected length estimate and \(g\ge0\).
Set \(q=(s-k)/(1-k)\) and \(a=1/(2(1+k))\).
Thus in either case
\[
               L_r(Z)+q\arctan(a Z)\le\pi .
\]
Here \(0\le q\le1\). Let \(z_0,z_1\) solve
\(L_r(z_0)=L_r(z_1)+\arctan(a z_1)=\pi\).
These roots exist and \(0<z_1\le z_0\le1\). By concavity
of \(L_r\), at \(z=(1-q)z_0+q z_1\) its value is at least
\(\pi-q\arctan(a z_1)\). Monotonicity gives
\(Z\le z\). After squaring and using convexity of the square,
\[
              P\ge(1-z_0^2)+(z_0^2-z_1^2)q .               \tag{6}
\]
Thus the row in the old moments has exactly the same form
as (3). To round safely, decrease \(r,a\) and increase both
roots. On \(0\le z\le1\), \(L_r(z)\) increases with \(r\ge1\)
by differentiation. For rational \(r,a\), the imaginary part
of \((1+\mathrm i rz)^2(1+\mathrm i z/r)(1+\mathrm i z)
(1+\mathrm i az)\), divided by \(z\), is quadratic in \(z^2\).
The root without the last factor satisfies
\[
 z_0^2=(2r+1+1/r)/(r^2+r+2).
\]
The imaginary part test at the rounded upper bound for the
second root requires an outward sign. One can always omit its
gain and set both squared bounds equal.

## The diameter of the three known corners

The following row includes triangles. The two neighbors of
\(p\) are at distance at most \(2\operatorname{arcosh}(1/Z)\)
from one another, by the triangle inequality at \(O\).
Taking their Lorentz product gives
\[
 \frac{2}{1-P}-1\ge\frac{1-ks}
                {\sqrt{(1-t_i^2)(1-t_j^2)}}\ge
                 \frac{1-ks}{1-s}.
\]
For the second comparison use \((t_i-t_j)^2\ge0\).
Thus
\[
           P\ge\frac{(1-k)s}{2-(1+k)s}.
\]
With \(c=(1-k)/(1+k)\) the matrix
\[
 \begin{pmatrix}
 P+c &2c\\ 2c&2c(2-(1+k)s)
 \end{pmatrix}
\]
is positive semidefinite. Testing on \((1,-u)\) gives an LP
row for any fixed \(u\). Increasing \(k\) in the original fraction
only decreases it.

## Charging for the contact of the other two sides

The comparison can also use proximity of the observed lengths.
The argument below first uses exact coefficients and then gives
the direction of rounding.

For distinct closing walls let \(\gamma\) be the negative
product of their projected unit normals in the polygon. For
\(0\le g\le1\), let \(I_g\) indicate that these are distinct
and \(\gamma\ge g\). A shared closing wall has \(I_g=0\).
If \(\gamma<1\), the two projected sides meet in a vertex
of the polygon. Project \(p\) off both of them. The coefficients
added are nonnegative and every other wall passes by acuteness.
Conversely the two sides of a quadrilateral meet. If
\(\gamma\ge1\), there must therefore be at least five sides.

Let \(r\) be as in (3). On \(I_g=1\) we have \(P\ge b(g)\).
For \(g<1\), write \(l=\sqrt{(1+g)/(1-g)}\) and take
\[
 b(g)=1-\max\left\{\frac{2r+1/r+l}{r+(r^2+2)l},z_5^2\right\},
 \qquad
 2\arctan(rz_5)+\arctan(z_5/r)+2\arctan z_5=\pi.
\]
Use \(b(1)=1-z_5^2\). Indeed, in the four-sided case keep the
fourth cosine in the shared-side comparison. On putting \(P=1-Z^2\)
the inequality on the sum of arctangents gives the first
fraction as an upper bound for \(Z^2\), by its imaginary part.
The five-sided comparison applies to every larger polygon.
The function \(b(g)\) is nondecreasing. A common lower bound
on distinct walls is also available from the
[two-direction comparison](compact_projection.md#releasing-two-directions),
namely \(k/(1+\sqrt{1-k^2})\).

Put \(h=(k+g)/(1+g)\) and
\(\lambda=(1+g/(2(1+k)))/(1+g)\). Then
\[
         s-h-\lambda(B+B')\le I_g(s-h).
\]
For distinct walls with \(\gamma<g\), use
\(s-k-B-B'\le g\ell_i\ell_j\) and
\(\ell_i\ell_j\le1-s+(B+B')/(2(1+k))\) from the proof of
(3). For a triangle the two normalizations of its third side
give \(B+B'\ge2(1-k)\), which suffices since \(s\le1\).

Choose any \(0<\rho<1\) and any real \(u\) with
\(A=u^2/(1-\rho)-h>0\). By completing a square,
\[
 s\le V^2\le\frac{(V-u)^2}{\rho}+\frac{u^2}{1-\rho},
 \qquad V=(t_i+t_j)/2.
\]
Consequently the following expression in the old moments is a
lower estimate for \(I_g\):
\[
         \frac{s-h-\lambda(B+B')-(V-u)^2/\rho}{A}.          \tag{7}
\]
For a rounded row, increase \(k\) in \(h\) and decrease
\(k\) in \(\lambda\). This increases both subtractions on
the left of the indicator inequality. On the event itself use
that same increased \(h\) on both sides. Thus (7) holds with
the increased \(h\) also in \(A\), provided \(A>0\).

For \(g\le1/2\) another such expression uses
\[
  \Delta=s-k-B-B'-R_i\cdot R_j
\]
in place of \(s-h-\lambda(B+B')\), and \(h=k\) in \(A\).
Indeed if \(\Delta>0\) the original closing walls are distinct
and their unit cosine is at least \(1/2\). Projection only
increases their negative product and reduces their normalizing
lengths. Also \(\Delta\le s-k\) for distinct walls by inverse
positivity. A common wall has negative \(\Delta\).
To lower bound \(\Delta\) use the upper endpoint of \(k\).

Order any list of thresholds increasingly. Multiply each
increment of the best lower price so far by the corresponding
indicator. Add these terms to the initial distinct-wall bound.
This is a pointwise lower bound on \(P\), because the events
are nested. Replacing any indicator with zero or with one of
the lower estimates above preserves the bound. In particular,
any such choice at the level of the integrated moments gives a
universal LP inequality. There is no assumption of a two-point
length distribution.

## A single lift and its rounding

The [implementation](compact_polygon_heights.py) uses
[all incident frames](compact_wall_flow.md#which-chambers-enter)
in each dimension. Use the same mark and the same mass of
each closing wall as before. For a pair of directions the sum
of the masses of the walls closing both is exactly the mass
of triangles, since the edges of a polygon have a single
other endpoint and the chamber is simple. More explicitly, a
wall containing both endpoints cuts the line segment between
them as a side of this two-face. Conversely, in a triangle that
side lies on one additional wall.

On the common height matrix the projection has the expression
\[
 P=\begin{pmatrix}(Cf)_i&(Cf)_j\end{pmatrix}
   \begin{pmatrix}C_{ii}&C_{ij}\\C_{ij}&C_{jj}\end{pmatrix}^{-1}
   \binom{(Cf)_i}{(Cf)_j},\qquad C=G^{-1}.
\]
The coefficient matrix is also \(C-G_S^{-1}\), where the
retained inverse is extended by zero. It is entrywise nonnegative
by the block inverse formula. The calculation rounds the numerator
coefficients upward, the positive determinant downward, and uses
\(P\le1\) if positivity is lost in an interval. All underlying
height products are nonnegative. For \(X_i^2\) in (5) use lower
coefficients in \((Cf)_i^2/C_{ii}\).

On each frame, use \(s\ge t_i+t_j-1\) in (3) and (6).
When integrating over occurrences of a component, keep the
actual product from the original distance matrix. For total mass
\(m\), triangular mass \(\tau\) and \(d=m-\tau\), use
\[
          \int_{\rm distinct}\frac{s-k}{1-k}
            \ \ge\
               \frac{\int s-\tau-Kd}{1-K}
\]
for an upper bound \(K<1\) on the correlation. Indeed the
quotient decreases as \(k\) increases and \(s\le1\) on the
omitted triangles. A missing upper gap from one permits the
lower bound zero for this integral. Use a lower correlation in
\(2-4\sigma\), but a lower bound on \(\sigma^2\) must use
the **upper** correlation. The right sides in (5) sum to at
most two on a triangle. Subtract \(2\tau\) in this test.
After this subtraction the row for all real \(q_i,q_j\)
is a matrix of order three, by testing on \((1,-q_i,-q_j)\)
and taking limits for the remaining vectors.

In an actual lift the component occurrence count \(m\) is
\(N\) of the original marginal. The code subtracts \(N-m\)
from the old length product to accommodate the inherited
zero-deficit reference. This leaves all actual comparisons
unchanged. The same occurrence contributes its own old
first and second moments at every use. Different incident
types are summed only after the pointwise comparisons.

For the controls, group the 41 measured vertices in dimension
eight by their six retained walls, yielding the full polygons.
At each of the two measured maxima test (1) and (2) on every
polygon. The two inequalities use upper bounds on the left
and lower bounds on the right from calculations in
\(\mathbb Q(\sqrt5)\) with rational square root enclosures.
Separately test all the LP or SDP forms through the marked
vertex, using rounded measured data and checking the projected
moment against the retained inverse. These checks do not
replace independent review.

The same model also uses the [edge interval squares](compact_edge_intervals.md)
on each edge and on sums and differences of two edges.
The rational solution of the parent SDP suggests coefficients
for the LP and the SDP together. Every such choice gives a valid
inequality before evaluating it at a candidate. The controls
include the direct square expansions with measured edge data.

Finally the [upper bounds from a closing wall](compact_contact_budget.md)
use the disjoint mass of each opening and its own length moments.
These comparisons also introduce no new variables.
