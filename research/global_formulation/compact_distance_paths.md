# Paths for the remaining rank and a two-direction comparison

Use the full [conditional model](compact_distance_coupling.md), with
the same marked farthest vertex, the same 26 corner equalities, and the
same unbounded range of labels and distances. These additions apply to
all compact chambers in either fixed dimension \(n=9,10\).

## Keeping ranks integral before averaging

Suppose the distinguished short component has rank \(s\), including
\(s=0\) when none exists. Order the other components arbitrarily. Their
partial rank totals make a path from 0 to \(R=n-s\). Use the mass
of traversals of each arc \(j\to j+r\) as a nonnegative variable.
Use conservation at intermediate nodes, source and sink mass equal to
the state mass, and equate total use of arcs of length \(r\) to the
conditional number of rank-\(r\) components. Every actual choice of
order works. Conversely a nonnegative flow is a mixture of such rank
paths by successive path subtraction. Only the rank marginal has this
interpretation.

For example, when \(n=9\) and \(s=2\), the residual rank is seven.
A mass-one state cannot have \(7/4\) components of rank four, even
though the rank equation alone allows this.

## A reciprocal lower bound

Let the short component be a singleton. Write \(v=x\cdot U_S\)
and \(t=\tanh L_S\). Then \(v^2<.077\) and
\[
 v\le t\le T(v)=\frac{2v}{1+v^2}<.52.
\]
For every direction \(i\) on a nonsingleton component, we claim
\[
 X_i \ge \sqrt{1+3T(v)^2}-\sqrt3\,T(v).                 \tag{1}
\]
Write \(f=\tanh^2 L_i\). Recall the [projection comparisons](compact_projection.md).
The singleton wall cannot contact this component. If the other wall
contacts the singleton, the shadow estimate gives \(s_i t\ge1/2\)
and the retained contact costs at least \(1/4\). Hence
\(f\ge1/(1+3t^2)\). If \(t^2+f\ge1\), the same estimate follows
from \(t^2<2/3\). In either case \(X_i\ge J(\sqrt f)\) proves (1),
where \(J(u)=u/(1+\sqrt{1-u^2})\).

In the remaining case the projections are along perpendicular axes.
The product of the two wall heights is at least \(1/2\) by the
[short component argument](compact_distance_coupling.md). Thus
\(f\ge(1-t^2)/(1+3t^2)\). The displacement
\(t U_S+\sqrt f\,U_i\) is feasible by (3) of the projection argument,
including its checks of all original walls. Consequently
\[
 X_i\ge\frac{1-vt-\sqrt{1-t^2-f}}{\sqrt f}
     \ge\frac{1-vt}{\sqrt{1-t^2}}\sqrt{1+3t^2}-\sqrt3\,t .
\]
For the second inequality the middle expression increases with \(f\).
Indeed \(v\ge J(t)\) gives \(1-vt\le\sqrt{1-t^2}\), so
\((1-vt)\sqrt{1-t^2-f}\le1-t^2\).

With \(v\) fixed, the last expression decreases up to \(t=T(v)\).
The prefactor of \(\sqrt{1+3t^2}\) is at most one, and its derivative is
\((t-v)/(1-t^2)^{3/2}\) with \(t-v\le t/2\). The derivative of the
entire expression is therefore bounded above by
\[
 .26\,\frac{1.346}{.854^3}+1.16-\sqrt3<0 .
\]
Here \(3t/\sqrt{1+3t^2}\le 1.16\). At \(T(v)\) the prefactor is
one, which proves the claim.

## Linear supports and the SDP

Use \(z_D\) for the sum of \(v\) with one copy per partner of type
\(D\) in this state. Count the marked singleton projection once as
well. The sum of \(r_D z_D\) equals \(n-1\) times this last total.
All remainders use the unmarked count as cap. The square moment
\(v_D\) of the conditional model is exactly the corresponding sum
of \(v^2\). Thus
\(\left(\begin{smallmatrix}v_D&z_D\\z_D&m_D\end{smallmatrix}\right)\)
is positive semidefinite.

At a rational \(z\in(0,.28)\) take the upper tangent
\(\ell v+c\) to the concave \(T(v)\). Use \(R_3\ge\sqrt3\).
The new block before averaging is
\[
 \begin{pmatrix}X_i&1\\1&X_i+2R_3(\ell v+c)\end{pmatrix}\succeq0 .
\]
Its determinant condition follows from (1). The LP takes its
quadratic form on \((1,-q)\), divided by \(1+q^2\), for a rational
\(q>0\). The scalar model also takes \(v^2\ge2zv-z^2\) and one
quadratic form of the conditional direction Gram matrix on \((1,-a y)\)
for a nonnegative weight vector \(y\) of sum one. All choices of
support parameters in the stated ranges work. The implementation
places them near the intersection with the component energy floor.

## Direct dual check

Obtain a certified price \(b_D\) for \(e_D+r_D v_D/(n-s)\) per
conditional component as in the parent. For the empty state omit
\(v_D\). Write \(b_r=\min_{r_D=r} b_D\). Set \(V(0)=0\) and
\[
 V(j)=\min_{1\le r\le j}\bigl(V(j-r)+b_r\bigr).
\]
Then \(b_r\ge V(j+r)-V(j)\) on every arc. The sum along a path
bounds the energy below by \(V(n-s)\) including the distinguished
component. Take the minimum over states. The checker expands this
telescoping sum on the original arrays and verifies each cone weight
and the final coefficient identity over the rationals. Feasible points
in the resulting outer model need not describe chambers.
