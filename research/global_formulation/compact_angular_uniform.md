# Uniform compact flag certificate

This is a second way to check the two exceptional ranks of
the [compact descent](README.md#why-only-two-unrestricted-dimensions-remain).
It uses two global weights in dimensions eleven and twelve
and the two counting weights in all higher dimensions.
It assumes all meeting labels are two and three. It cannot
be applied directly to the unrestricted problems in nine and ten.

## Geometry and the two global sums

A compact chamber in this scope is flag. Its polygons have
at least four sides. If a polygon has four sides at least
one corner has a bond between its two released walls, by
the Lorentz signature argument in the descent. Thus the
following prices at the corners sum to at least one per polygon,
where \(e=1\) for a bond and \(e=0\) otherwise,
\[
                       h=(1+e)/5 .
\]
Project one interior point to each polygon. In the notation
of the [angle formula](compact_angular_perspective.md),
write \(Z^2\) for its squared projection height and
\(\Delta\) for the turn from one side foot to the next.
The turns sum to \(2\pi\), and the polygon has a single \(Z^2\).
Consequently the sum over all vertices and all their corners of
\[
                     Z^2(\Delta/2-\pi h)
\]
is nonpositive.

The two exchanged walls of an edge are disjoint by flagness.
Write \(c_i\) for the inverse Gram diagonal of the released
wall, \(H\) for the vertex height, and \(X_i\) for the height
in the unit edge direction. Put \(B(c)=\tfrac12\operatorname{arcosh}c\).
The sum of
\[
 E_i=(H^2-X_i^2)\left(B(c_i)-\operatorname{artanh}(X_i/H)\right)
\]
over all edge ends is nonpositive. Indeed the two squared
edge heights agree, the two distances add up to the edge
length, and the two lower bounds \(B\) sum to at most that
length by [the edge estimate](compact_angular_length.md).

Use coefficient **one** on the first sum and **one half** on
the second. For each vertex let \(V\) denote its contribution.
The contradiction is \(\sum V\le0\) and \(V>0\) at every
vertex. Only the supporting planes used to bound a particular
\(V\) from below may depend on the vertex.

## Verifying the lower bound

Write \(\delta=-z^2>0\) for the squared norm of the centre
with reversed sign. Within each spherical component apply
the same [linear angular supports](compact_angular_joint.md)
and [tangent to the length function](compact_angular_length.md).
Since \(H^2=\delta+\sum f_T^\top C_T f_T\), it remains to
check a positive coefficient of \(\delta\) and nonnegativity
of a quadratic in the wall heights. Here \(C_T\) is the
inverse Gram of component \(T\). Let \(r\) be the greatest
rank of an incident component.

* For \(r\le6\) use the [single cross term](compact_angular_schur.md).
  All pairs from different components have right angle.
  After using a common tangent on those pairs the only
  nonseparable term is a negative square. Check its Schur
  complement by the [rank recurrence](compact_angular_rank_bins.md).
* For \(r\ge7\) use the [leading component](compact_angular_leader.md).
  Apply the linear angular supports also across components,
  separating out one occurrence of greatest rank. The
  quadratic then splits into one matrix per component.
  Lower bound the total constant on each occurrence by
  minimizing over the remaining rank and count.

For a fixed component count \(c\), the possible values of \(r\)
satisfy \(cr\ge n,\ r+c\le n+1\). These inequalities are
also sufficient for distributing the remaining rank. Take
all \(A_r\), all \(D_r\) for \(r\ge4\), and \(E_r\)
for \(6\le r\le8\). The [checker](../../scripts/check_compact_angular_uniform.py)
reconstructs the scope, takes proposed supporting parameters
from two separate computations, and repeats the inequalities
using rational bounds and integer pivots. It tests the same
two weights in both dimensions, without using any of the
reported success flags as a premise. The coefficient of
\(\delta\) stays strictly positive. Negative rounding errors
in the final quadratic matrices are allowed because all
the wall heights are nonnegative.

## The unbounded range

For \(n\ge13\) count all quadrilaterals instead. By the
[flag count](README.md#why-only-two-unrestricted-dimensions-remain)
their number per vertex \(x\) satisfies
\(x\le n-1,\ 8x>n(n-6)+5(n\bmod2)\).
Using the multipliers \(8,1\) on these rows gives a strictly
negative value for one of the two expressions
\[
  \begin{array}{ll}
  4s^2+24s & n=13+2s,\\
  4s^2+28s+8 & n=14+2s .
  \end{array}
\]
Both expressions are nonnegative for \(s\ge0\).
The checker recomputes the two polynomial identities from
the binomial and forest counts. In particular the odd
case at thirteen uses the strict inequality.

This check concerns arithmetic conditional on the stated geometry.
It leaves the two unrestricted dimensions and independent review open.
