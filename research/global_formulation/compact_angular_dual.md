# A linear test from the angles at the projected centres

This is a test of the [polygon inequalities](compact_all_vertices.md)
and [alternating corner counts](compact_alternating.md). Take a
compact chamber, fix any interior centre, and write \(H\) for its
linear height at a vertex. The same functional gives the wall
heights \(f_i\), the dual heights \(X_i\), and the shared squared
height \(Z^2\) of a polygon. At each corner set
\[
       D=\frac{(1-k)H^2-(X_i-X_j)^2}{1+k}.
\]
For \(u>0\) put \(a(u)=\arctan u+u/(2(1+u^2))\),
\(b(u)=u^3/(2(1+u^2))\). Write \(\Delta\) for the angle between
the perpendiculars from the projected centre to the two sides.
The common inequality is
\[
         Z^2\,\frac{\Delta}{2}\ \ge\ a(u) Z^2-b(u)D.           \tag{1}
\]
Indeed \(D\ge Z^2\cot^2(\Delta/2)\). The function
\(\arctan(1/\sqrt t)\) is decreasing and convex on \(t>0\).
Use its tangent at \(t=1/u^2\) with \(t=D/Z^2\). The parameter
may be chosen separately for each incidence.

## Converting a local inequality to a global test

Suppose numbers \(h_{ij}\) satisfy \(\sum h_{ij}\ge1\) on each
polygon. Let \(S\) be the retained walls of the polygon and take
any weight \(w(S)\ge0\). Then
\[
 \sum_{p}\sum_{i<j} w(S)
    \left[(a(u_{ij})-\pi h_{ij}) Z^2-b(u_{ij})D\right]\le0.    \tag{2}
\]
Here \(Z^2\) and \(w(S)\) are constant on each polygon, and its
angles \(\Delta\) sum to \(2\pi\).

For example, if the chamber is flag and all vertex diagrams are
connected, every quadrilateral has at least two ambient bonds.
Thus \(h_{ij}=(1+e_{ij}/2)/5\) works, where \(e_{ij}\) is the
indicator of a bond between the two released nodes. The alternating
count supplies the necessary correction for disconnected diagrams.
The test below first evaluates the connected contribution. A
connected vertex alone does not imply these hypotheses on the rest
of the chamber.

Write \(I\) for the incident diagram, \(C\) for its inverse Gram,
\(C_S\) for the inverse on \(S\) extended by zeros, and
\(v_i=C_{i,*}/\sqrt{C_{ii}}\). Put \(\delta=-z^2>0\). Then
\[
  H^2=\delta+f^\top C f,\qquad
  Z^2=\delta+f^\top C_S f,\qquad X_i=v_i f .
\]
With \(w(S)=s^{c(S)}\), divide the contribution of each vertex
by \(s^{c(I)}\). For \(W_{ij}=s^{d_i+d_j-2-e_{ij}}\) define
\[
 \begin{split}
 A&=\sum_{i<j} W_{ij}\left(a(u_{ij})-\pi h_{ij}
                    -b(u_{ij})\frac{1-k}{1+k}\right),\\
 B&=\sum_{i<j} W_{ij}\left[
   (a(u_{ij})-\pi h_{ij})C_S-b(u_{ij})\frac{1-k}{1+k} C
    +\frac{b(u_{ij})}{1+k}(v_i-v_j)^\top(v_i-v_j)\right].
 \end{split}
\]
The contribution is \(A\delta+f^\top B f\). It suffices to have
\(A>0\) and \(B\succeq0\) at every possible vertex. Since the
entries of \(f\) are positive, both coefficients can be decreased
entrywise before this check. This is a dual certificate in the
second moments of the same heights. Failure for a choice of
parameters gives no obstruction.

## Exact arithmetic

For each irreducible component of rank 9 through 12 use the
classification \(A,B,D\). Enclose the off-diagonal entry of the
\(B\) Gram by rounding \(\sqrt{1/2}\) in both directions. Enclose
the two inverses by inverse positivity and monotonicity of their
nonnegative walk series. For the deleted inverse one can instead
subtract the two-by-two Schur complement with outward bounds.
For the dual rows and the normalized product, divide lower
numerators by upper denominators and vice versa. Use all four
products for entries with uncertain sign. The checker rounds the
final lower coefficients down again to a common grid before an
exact rational congruence test.

The tangent at any positive rational works. Proposals computed
from test vectors affect the choice of tangent only. The
arctangent bounds use its alternating series on \([0,1/2]\),
reduction by \(\pi/4\) on \([1/2,1]\), and reflection by
\(\pi/2\) above one. For the constant \(\pi\) use
\(16\arctan(1/5)-4\arctan(1/239)\), by the tangent addition
formula and range. No choice of the centre in any hypothetical
chamber is imposed by these numerical proposals.
