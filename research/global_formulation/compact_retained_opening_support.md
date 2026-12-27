# Retained spherical extensions and half-edge lengths in dimension nine

Use the original strict centre, marked farthest vertex and complete opposite
partitions of the [surviving opening model](compact_surviving_openings.md).
For each allowed vertex the nearby vertex obtained by moving along an edge
retains eight of its old walls. The new wall has to extend those eight
normals to a positive definite spherical system. The
[retained-opening comparisons](compact_e8_opening_rows.md) use these
extensions and the actual opposite on the singleton edge to constrain the
transverse part of the new wall.

The [finite long-tip openings](compact_e8_first_masks.md) at \(E_8+A_1\)
close either the first edge alone or the first two edges. A disjoint
opening closes the first edge alone. The other first-edge group
occupations and all their conditional height integrals vanish. The two
finite groups give separate lower bounds on the singleton-edge length.

At a \(D_9\) vertex the pure first opposite gives an edge retaining
\(D_8\). The [projection and extension comparisons](compact_d9_retained.md)
measure each other opposite against these same eight original walls.
The first axial component which was removed from the \(D_8\) projection
is known in the parent's existing transverse coordinates. Keeping that
component yields inequalities on the remaining eight opening times and
wall norms.

Along the same edges the [half-edge support comparisons](compact_half_edge_support.md)
use \(w=\tanh(L/2)\). For instance, at the singleton of \(E_8+A_1\) its old
unit normal equals the axial direction. Writing \(f\) for the height of this
normal at the chosen centre gives \(w\le f\le21/50\). In the original
parent coordinates \(T=2w/(1+w^2)\) and \(Y=w^2/(1+w^2)\).
Consequently
\[
       (21/50)Y-W+T/2
         =\int(21/50-w)\frac{w^2}{1+w^2}\,d\mu\ \ge0.
\]
The corresponding matrix inequalities integrate squares against
nonnegative measures supported in the same interval. The frame mass is
zero on every event to which a given comparison does not apply. This
retains the original chamber family, equations, cones and all free
feature potentials.

There is a direct two-edge condition as well. Let \(s\) be the singleton
edge tangent and \(t_i\) the tangent of an \(E_8\) edge. The wall projection
and short-edge estimate give \(t_i^2\ge(1-s^2)/(1+3s^2)\).
Equivalently, the positive diagonal entries \(1+3t_i^2\) and \(1+3s^2\)
have product at least four. Put these entries on the diagonal of a
two-by-two matrix with both off-diagonal entries equal to two. Integrating
the matrix gives one positive semidefinite block for each of the eight
directions. The pointwise determinant is
\(3[(1+3s^2)t_i^2+s^2-1]\). These eight blocks use the original
time-square moments and \(E_8+A_1\) occupation throughout.
