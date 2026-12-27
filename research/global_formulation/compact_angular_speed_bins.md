# Counting short edges with the same length at both ends

## One lift for every compact chamber in the given dimension

Work at rank nine or ten, with the known eight-dimensional chamber
as control. Begin with the [partition and incidence equations](compact_angular_flag_groups.md)
and their polygon and [flag volume bounds](compact_angular_flag_volume.md).
Make one choice of a largest inscribed ball and use its centre
throughout the old and new height measurements. The [inradius
inequality](compact_inradius_moments.md) applies to every original
wall. Keep the [endpoint matrices](compact_angular_face_moments.md),
[walk counts by size](compact_angular_walk_capacity.md) and
[corner simplex bounds](compact_angular_ears.md) at their original
scales. The following comparison relates these same vertex groups
and wall heights to edge lengths. It keeps all parent equations,
cones, the original objective and all 26 free feature prices.
The complete finite component schemas apply, with the full
dihedral tail in the original pool or the original angle tags
as appropriate. No restriction on disjoint distances is needed.

## A simultaneous length constraint

Write \(t=\tanh L\) for an edge of full length \(L\). Use intervals
with left endpoints
\[
     0,\quad 1/5,\quad 28/100,\quad 413/1000,\quad 1/2,\quad 9/10
\]
and last right endpoint one. Include the left endpoint only. The
[common minimal intersection test](compact_angular_ears.md#using-all-directions-at-once)
checks the first four ordered bounds in thousandths as
\((200,280,413,500)\) when there is no edge below \(1/5\).
If an edge falls below \(1/5\), it releases an isolated node
and all the other edges have \(t>9/10\). Consequently at a vertex,
writing \(N_a\) for the number with \(t<a\), one has
\[
 N_{.28}\le1,\qquad N_{.413}+N_{.2}\le2,\qquad
 N_{.5}+2N_{.2}\le3,\qquad N_{.9}+(n-1)N_{.2}\le n .
\]
All directions below \(1/2\) acquire the same wall. Thus
\(N_{.5}\le\min(3,s)\) for maximum group size \(s\).
These are pointwise inequalities. Sum them at fixed component
count with either the ordinary vertex weight or the squared
height weight. Use the last group comparison only with the
ordinary weight, whose partition counts are available.

## Sharing the length across an edge

Orient an edge from \(p\) to \(p'\). Group by interval, number
\(c\) of incident components at \(p\), and degree \(a\) of
the released node. The number of retaining components is
\(r=c-1+a\), unchanged by reversal. For this cell use sums of
\[
        (D,M,X,Y,W)=(\delta,H_p^2,X_i^2,X_{i'}^2,H_p^2t^2)
\]
divided by the common total squared height. Here \(X_i,X_{i'}\)
are the dual direction heights at the two ends. In every term
\[
       Z^2=M-X=H_{p'}^2-Y
\]
is the squared height of the projection onto the edge.
The sum over intervals at each \((c,a)\) recovers the
[ordinary census](compact_angular_census.md), old occurrence
masses, axes, reverse axes and [squared speed moments](compact_angular_speed.md).
At each \((r,\text{interval})\) the sums of \(X\) and \(Y\)
agree. The additional ordinary mass can use the same partition
of edges because the bin is intrinsic to the edge.

Take \(b\le t<u\). In addition to
\(b^2 M\le W\le u^2M\), \(X\le W\) and the old linear
upper tangents for \(W\), impose
\[
 \left(\frac1{\sqrt{1-b^2}}-1\right) Z^2
       \le X+Y,\qquad
 (1-u^2)(X+Y)\le u^2 Z^2,\qquad
 Z^2\ge (1+(n-1)/232)D .
\]
For the first two comparisons write \(s,s'\ge0\) for the two
distances to the projected point. Their sum is \(L\), because
the projection satisfies both endpoint half-spaces. This follows
by projecting off the spherical retaining walls, using inverse
positivity and the original wall inequalities. Then
\((X+Y)/Z^2=\sinh^2 s+\sinh^2 s'\) lies between
\(2\sinh^2(L/2)\) and \(\sinh^2 L\) by convexity. Round the
first coefficient down. The final comparison uses the incenter
floor at each of the \(n-1\) retaining walls and inverse diagonal
entries at least one. The departing direction also has
\(X\ge D/232\), since its height is
\((C f)_i/\sqrt{C_{ii}}\ge f_i\) by inverse positivity.

To bound each prefix of intervals, retain the original endpoint
marks whose [individual speed floor](compact_angular_ears.md#using-all-directions-at-once)
is strictly below its right endpoint. For \(t<1/5\) keep only
isolated nodes as well. Their full nonnegative totals dominate
the prefix observations. Such inequalities hold simultaneously
for every true edge, with no assumption about a best matching
of the labels at opposite ends.

All slice constraints are homogeneous. The exact control uses
the original root field, determines interval membership by
comparing squared speeds and computes the projection height
directly from the seven common walls. No division by the number
of vertices or assumption on the size of a chamber enters the test.

## Consequences at the two ends

The incenter bound on \(X\) also holds for \(Y\). The elementary
inequality \(\cosh L-1\ge t^2/2\) and the upper bound by
\(\sinh^2 L\) give
\[
      W-u^2 X\le 2(X+Y),\qquad
      (1-u^2)(X+Y)\le W-b^2 X.
\]
Indeed \(t^2Z^2=W-t^2 X\). For a single unoriented edge put
\(C=\cosh L\) and \(\lambda=(X+Y)/Z^2\). Then
\[
   \frac{W+W_{\rm rev}}{X+Y}
       =t^2(1+2/\lambda),\qquad C-1\le\lambda\le C^2-1 .
\]
The ratio lies between \(2-t^2\) and \((1+1/C)^2\).
Summing over both orientations at each fixed retaining
component count and interval gives
\[
       (2-u^2)\sum X\le\sum W
         \le (1+\sqrt{1-b^2})^2\sum X .
\]
Use a rational upper enclosure for the radical.
