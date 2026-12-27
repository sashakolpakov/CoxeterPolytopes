# The angle as a convex function of the two side distances

Take the [projection of a fixed interior centre](compact_all_vertices.md)
to a polygon. Write \(z>0\) for its squared height, \(e_1,e_2\)
for the squared heights of the projections onto the two sides at
a corner, and \(k\) for the cosine of the interior angle there.
Then \(0\le k<1\). The feet on the sides and the polygon centre
are all in the corresponding relative interiors. Join the centre
to the two feet and write \(\Delta\) for the angle between these
segments. Set
\[
               x=(e_1-z)/z,\qquad y=(e_2-z)/z.
\]
These are the squared hyperbolic sines of the two perpendicular
distances within the polygon. The unit side normals have product
\(-k\) and the negatives of their products with the unit centre
are \(\sqrt{x}\) and \(\sqrt{y}\). Projecting these normals into
the tangent plane at the centre gives
\[
             D_k(x,y)=\Delta
                =\arccos\frac{\sqrt{xy}-k}{\sqrt{(1+x)(1+y)}} .
\]

## Convexity

The function \(D_k\) is jointly convex on the nonnegative quadrant.
For \(x,y>0\) put \(U=1-k^2+x+y+2k\sqrt{xy}\).
Differentiation gives
\[
 (D_k)_x=-\frac{\sqrt{y/x}+k}{2(1+x)\sqrt U},\qquad
 (D_k)_{xy}=-\frac{1-k^2}{4\sqrt{xy}\,U^{3/2}} .
\]
The derivative of \(\sqrt{y/x}\) alone in the first expression
already gives
\[
              (D_k)_{xx}\ge
                 \frac{\sqrt y}{4x^{3/2}(1+x)\sqrt U}.
\]
The other terms are positive. Interchange \(x,y\) for the other
diagonal entry. Their product dominates the square of the mixed
derivative since
\[
 U\ \ge\ (1-k^2)(1+x+y)
    \ \ge\ (1-k^2)\sqrt{(1+x)(1+y)} .
\]
The Hessian is therefore positive semidefinite. Continuity
includes both axes. Also \(D_k\) increases with \(k\).

## Linear constraints

Use any lower bound \(k_0\) for \(k\). Fix \(r,s>0\),
write \(D=D_{k_0}\), and evaluate
\[
 p=-D_x(r^2,s^2)/2,\qquad q=-D_y(r^2,s^2)/2,\qquad
 a=D(r^2,s^2)/2+p r^2+q s^2 .
\]
The tangent inequality is
\[
      \boxed{\quad z\,\Delta/2\ \ge\
                          a z-p(e_1-z)-q(e_2-z).\quad}           \tag{1}
\]
All three observations multiplied by \(a,p,q\) on the right
are nonnegative. Hence one may decrease \(a\) and increase
\(p,q\) before averaging. A polygon contributes exactly
\(\pi z\) to the sum of the left sides. The parameters may
differ from one corner to the next. The whole construction
uses squared heights on vertices, edges and polygons. There
is no mixed height moment between two different components.

Within a component \(T\) write \(C\) for its inverse Gram,
\(C_0\) for the inverse after deleting \(i,j\), extended by
zeros, and \(v_i=C_{i,*}/\sqrt{C_{ii}}\). Then
\[
 z=H^2-f_T^\top(C-C_0)f_T,\qquad
 e_1=H^2-(v_i f_T)^2,\quad e_2=H^2-(v_j f_T)^2.
\]
Subtract \(\pi h z\) for any of the [polygon charges](compact_angular_flag.md).
Taking \(\gamma=a-\pi h\), the result in (1) is
\[
        \gamma (H^2-f_T^\top C f_T)+f_T^\top B f_T,\qquad
 B=(\gamma+p+q)C_0-(p+q)C
                        +p v_i^\top v_i+q v_j^\top v_j.        \tag{2}
\]
For a cross pair, \(k=0\), \(z=H^2-X_i^2-X_j^2\), and
\(e_1-z=X_j^2,\ e_2-z=X_i^2\). In units of \(H^2\), the
lower bound is the affine function
\[
             \gamma-(\gamma+q)X_i^2/H^2
                    -(\gamma+p)X_j^2/H^2 .                    \tag{3}
\]
All the identities refer to one actual corner before averaging.

For rational evaluation one may use
\(D(r^2,s^2)/2=\pi/4+\tfrac12\arctan((k_0-rs)/\sqrt U)\).
The square root is bracketed outwards and the arctangent is
increasing. The [arctangent computation](compact_angular_dual.md)
uses only rational numbers. This establishes the directions of
rounding in (1), including when \(k_0-rs\) is negative.

## Sums of squared heights

For any subset \(J\) of the nodes of \(T\), let
\(N_J=\sum_{i\in J}v_i^\top v_i\). To bound
\(\sum_{i\in J} X_i^2/e_T\) from below take the smallest
entrywise ratio \((N_J)_{ab}/C_{ab}\). All entries of \(C\)
are positive and all wall heights are nonnegative. An upper
bound is the largest eigenvalue of the Gram of the unit duals
in \(J\). Indeed the relevant linear map has these duals as
its rows in orthonormal coordinates. For any strictly positive
vector \(u\) and any entrywise upper bound \(K\) on that Gram,
\(\max_i (Ku)_i/u_i\) bounds the eigenvalue from above by the
weighted maximum norm. The recorded iterations merely propose
\(u\). Projection also gives the upper bound \(|J|\).
In the dihedral pool the lower bound for both axes together
is \(1+k_0^2\), by squaring the two-by-two unit dual Gram and
comparing entries with \(1+k_0^2\) times that Gram.

The estimates use all nodes and each class of nodes of a
particular degree. For the ordered cross observation
\(\sum X_i^2\) at degrees \(a,b\), sum the bounds for degree
\(a\) in the first component multiplied by the number of
degree \(b\) nodes in the second, times the conditional energy
of the first component. This is valid for each ordered pair
of distinct occurrences before averaging.

## Model scope and controls

This extension adds (1), the spectral bounds and the
[distance inequalities](compact_angular_length.md) to the
[whole angular model](compact_angular_model.md). In dimensions
9 and 10 the parent includes all the [simplex constraints](compact_angular_groups.md).
Dimensions 11 and 12 use the simply laced scope and the
[walk count](compact_angular_walks.md). The regression uses
all measured incidences in dimension eight and a regular
right-angled test in dimension four, including the matrix
extension. For each angular variable the regression takes the
maximum of the lower supports and zero. The upper sums are
then checked in the original equations and cones. These controls
and the rank recurrence have separate roles. No dimension
exclusion follows from the controls.
