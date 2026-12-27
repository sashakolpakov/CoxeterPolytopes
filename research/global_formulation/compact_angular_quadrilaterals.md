# Opposite pairs and edge capacities

Keep the [first and second moments](compact_angular_moments.md)
and the [ordinary counts](compact_angular_census.md). Consider
a quadrilateral in which every pair of successive side walls
is orthogonal before projection. Call such a quadrilateral
unbonded. Write \(z\) for the squared height of the polygon
and \(z_e\) for the squared height of an edge, both with
the common normalization.

## How many corners have positive cosine?

There is at least one. For each number of retaining components
let \(S\) count the unbonded quadrilaterals and let \(P\) count
their corners of positive cosine. Let \(L\) count the ones with
only one such corner, namely the Lambert quadrilaterals. Then
\[
            0\le L\le S,\qquad 2(S-L)\le P-L\le4(S-L).
\]
Use this inequality with both polygon weights and ordinary
weights. For the latter use a part of the ordinary quadrilateral
count in each corner class. Each part and its complement are
bounded above by the corresponding polygon weights. This works
because the latter include the ordinary weights. In particular
the given unbonded polygon weights in the
[length comparison](compact_angular_speed.md) supply a total
of \(4S\) at each retaining component count.

Place the Lambert count at its unique positive corner. Use
only the types passing the [opposite distance test](compact_angular_lambert.md).
For that corner the path has length at most seven. Bound the
possible total in each class by the available polygon heights of
these marked pairs. The lower bound on the sum of cosines in
the same test can replace the constant \(1/8\) in the length
comparison. It is at most \(1/2\), so the improvement for a
quadrilateral with a bond can still be used.

## The charge for both opposite pairs

In every unbonded quadrilateral at least one pair \(i,h\)
of opposite ambient walls meets. Indeed two disjoint pairs
would span two orthogonal subspaces with timelike vectors.
For each meeting pair charge \(z_e\) to both orientations
of each of the two edges exchanging \(i,h\). If both pairs
meet this charges at least \(8z\).

If the other pair \(j,w\) is disjoint, let the distance between
their supporting lines in the polygon be \(b\). At least one
of \(j,w\) meets some retaining wall at a nonright angle,
since otherwise every corner would be right in the polygon.
Clearing the retaining walls leaves a vector of squared length
at most \(1-1/4\) for this side, and at most one for the other.
Their negative product increases or stays unchanged. Thus
\(\cosh b\ge2/\sqrt3\). The distances \(u,v\) of the projected
centre from the two lines satisfy \(u+v\ge b\) by the triangle
inequality. The two edge weights are \(z\cosh^2 u,z\cosh^2 v\).
Consequently the charge on the four orientations is at least
\[
         2z(\cosh^2u+\cosh^2v)
           \ge 2z(1+\cosh b)\ge (2+4/\sqrt3)z .
\]
This lower bound therefore holds in both cases.

## What a single oriented edge can pay

At an edge releasing \(i\) from a component \(T\), a second
direction \(j\) must differ from \(i\) and be orthogonal to it.
Exclude also every remaining mark of the same group, which
makes a triangle instead, and every retaining wall visibly
bonded to the entering wall \(h\). These last exclusions are
read from the marked minimal intersection. Use the union of
the excluded sets, counting a direction only once. The number
left times \(z_e\) bounds the available charge.

Every positive corner on an unbonded quadrilateral touches an
edge with a meeting pair. For this charge also require \(j\)
to belong to \(T\). Any excluded mark connected to \(i\) in
the marked diagram after removal of \(h\) is certainly in \(T\),
so it may be removed from this smaller count. The eligible
directions times \(z_e\ge z\) pay for the positive corners.

Finally let \(B\) be any set of opposite labels, including
the entire disjoint class as one possible symbol. At the
positive corner of each Lambert quadrilateral charge one
copy of \(z\) for each of its two opposite labels in \(B\).
The minimum over all possible label pairs in the corner
class is a valid lower price. A marked root \(i\) with
exchange label in \(B\) can pay only for directions \(j\)
in its own component that pass the opposite distance test
with this first label. This gives further incidence inequalities
by summing over the same edge variables. Every set of prices
works separately. The 26 feature coefficients remain free.
