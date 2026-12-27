# A minimum slack approach to dimension 21

**Research status.** The independent argument below covers part of the
tail \(n\ge22\). A general disconnected finite mark is still open.
The [earlier replay](extremal_lp.md) uses the supplied authors'
additional geometry and branch calculations. No such calculation or
dimension theorem is an input here. The starting idea of comparing
vertices comes from Part III of the supplied Guo–Kolpakov–Zheng paper.
The standard geometric inputs are unit Lorentz normals, the Coxeter
angle spectrum, the finite and ideal vertex descriptions and the
spherical and affine classifications.

## Geometry first

Center the Klein ball at one interior point \(z\). Normalize the
vertex rays \(q\), including the ideal ones, by \(-z\cdot q=1\).
In the matrix with entries \(-q\cdot f\), one column per unit outward
wall normal, mark the **smallest positive entry**. It is a wall
missing a vertex. Write \(F(w)\) for that entry times \(-z\cdot w\).
Every vertex in every face then satisfies the same comparison
\[
           F(w)\le -w\cdot f\qquad(f\text{ misses }w).
\]
This holds on any positive representative of its ray. Keep \(z\)
and the marked entry fixed, even when moving to another face.

At a cusp the link is a product of Euclidean simplices. Compare just
two opposite choices of link vertices. Their squared separation is a
sum over the factors. This gives a scalar contradiction, including
the exceptional \(E_8\) factors, by three elementary tangent bounds.
The [two-sample proof](nearest_wall.md) works for the whole tail.

At a finite mark center new coordinates at the unit vertex \(p\).
Write \(z=E(p-x)\), \(x\perp p\). The old center is inside the
ball, so \(\|x\|^2=1-E^{-2}<1\). Put \(A=F(p)\), the least
negative pairing in magnitude among walls missing \(p\).
Every actual vertex \(p-w\) in this chart gives
\[
             A(1-x\cdot w)\le -(p-w)\cdot f
\]
for each missing wall. A small upper bound on the right forces
\(x\) to point towards \(w\). Several directions can require more
squared norm than the ball allows.

The geometric issue is **which vertices must exist together**.
For example, two edges span a polygon. If no wall can meet both
of their other endpoints, the polygon must have a vertex off both
axes. At that vertex both omitted wall slacks bound the very same
\(F\). The [polygon proof](nearest_polygon.md) uses this even at
nearby vertices and when a neighboring endpoint is ideal. It never
assumes that the polygon itself is Coxeter.

## A row from an entire face

At any finite vertex, retain some incident walls and release the
others. The released slacks are coordinates on a face. Each positive
coordinate at a vertex of that face is at least the value of \(F\)
there. Hence an upper bound on the sum of their squares gives an
upper bound on a weighted sum of the coordinates. The linear bound
extends to the entire face by convexity. In the other direction,
one can exhibit a point in the face by testing it against every
original wall, using the gap between zero and the first positive
Coxeter contact.

The [diagonal argument](nearest_diagonal.md) gives the picture with
orthogonal axes. The [inverse Gram version](nearest_face.md) works
for arbitrary directions among the incident edges. For a union of
components of total rank \(k>6\), the [rank calculation](nearest_rank.md)
eliminates the auxiliary LP. At a finite unit vertex \(q\), if
\(\sigma_I\) is the norm of \(F\) restricted to the selected spans,
the resulting row is
\[
                   F(q)-\sigma_I\le\sqrt{3/(k-3)} .
\]
There is a stronger [interval test](nearest_interval.md). Choose
one vertex maximizing the weighted sum \(L\). The guaranteed point
and the unit ball bound give \(L_0\le L\le L_1\). If the comparison
at that same vertex gives \(1\ge F(q)L-aL^2\), concavity leaves
only the two endpoints to check. A uniform \(a\) gives the single
upper bound \(\max_{i=0,1}(1/L_i+aL_i)\) on \(F(q)\).

## A small LP after the geometry

For each connected component \(T\) of the incident diagram let
\(e_T=m\|x_T\|^2\) with common positive mass \(m\), and put
\(s=m/E^2\). For a fixed geometric alternative collect lower bounds
\(x\cdot U_i\ge a_i\) on directions supported in a set \(I\) of
components. With fixed nonnegative multipliers \(\lambda_i\), expand
the squared distance to \(\sum_i\lambda_i U_i\) on their span of
components. This gives a constant
\[
 b_I=2\sum_i\lambda_i a_i
       -\sum_{i,j}\lambda_i\lambda_j U_i\cdot U_j.
\]
Uniform lower bounds on this expression suffice. The resulting LP
has one equality and one kind of inequality, apart from nonnegativity.
\[
         \sum_T e_T+s=m,\qquad \sum_{T\in I}e_T\ge b_I m .
\]
For example the rank constraint at the mark gives
\(b_I=(1-\sqrt{3/(k-3)}/A)_+^2\). On a range of gaps use
a common positive lower bound for \(A\).

For the actual lift choose \(m=E^2\), so \(s=1\). A certificate
assigns nonnegative weights \(\eta_I\) to the rows with
\[
         \sum_{I\ni T}\eta_I\le1\quad\text{for every }T,
         \qquad\sum_I\eta_I b_I\ge1 .
\]
Adding the weighted rows gives \(\sum e_T\ge m\), contradicting
\(s=1\). This is fractional packing. When the supports are disjoint
one simply adds. For overlapping supports one must count how often
each component is used. For nine nested prefixes on a single
component the [explicit multipliers](nearest_polygon.md#nine-linear-constraints)
give a single row of value \(1001699/1000000\).

For a mixture, split mass and slack only at alternative cases and
keep the same mass on simultaneous rows. An actual polytope supplies
its original Gram data and common incidence counts, all scaled by
that mass. All 26 original feature potentials remain free, with zero
multipliers in these deductions. These are analytic inequalities
with a separate tail scope. No frozen production model has changed.

## Coverage and the gap

| Geometric condition | Deduction |
|---|---|
| Ideal mark | [Excluded by the two samples](nearest_wall.md#why-the-minimum-cannot-occur-at-a-cusp) |
| Connected finite mark | [Excluded by the direction inequalities](nearest_connected.md) |
| Disconnected and \(A\ge4/3\) | [Excluded by one price per component](nearest_wall.md#separate-the-diagram-by-one-energy-budget) |
| \(A<4/3\) and the minimizing wall has squared projection above one on a large component | [Excluded for ranks at least 21 and for \(B,D\) from rank 15](nearest_projection.md) |
| \(B_l+A_1\) or \(D_l+A_1\), \(l\ge21\), squared projection exactly one on the large factor | [Excluded using a forced cusp](nearest_projection.md) |
| \(0<A\le1/100\) | [The minimizing wall is ultraparallel to an isolated wall. No \(B_l\) with \(l\ge21\) or \(D_l\) with \(l\ge24\) can occur](nearest_gap.md) |
| Same small gap, isolated walls with at most one rank-two component | [All isolated](nearest_diagonal.md) and [one arbitrary dihedral component](nearest_face.md#one-arbitrary-dihedral-component-and-isolated-walls) are excluded |

The missing step is a uniform source of sufficiently strong rows
for the remaining disconnected marks with \(0<A<4/3\).
Even \(B_{21}+A_1\) with zero contact on the large component
and \(1/100<A<4/3\) has no complete exclusion here. The table
does not imply that the remaining formal data are realizable.

## Why weakening the geometry loses the proof

The [earlier feature balance](extremal_vertex_transfer.md) pairs a
formal \(D_{22}\) with 70 triangles and 21 residual corners from
different supports. The feature totals agree, so tuning those
coefficients alone cannot separate it. The [solver history](extremal_lp.md#what-failed-previously)
distinguishes exact feasible relaxations from undecided larger models.

The same loss can happen at a single mark. The [orthogonal example](nearest_mixed.md)
passes all 231 polygons through it. The 1,330 triples of the last 21
directions each receive weight \(1/190\). They use each of those axes
once and force \(2527/2500>1\). The [narrow example](nearest_obstruction.md)
passes the indicated local comparisons even on 840 formal rays.
The [nine-prefix argument](nearest_polygon.md) excludes it by requiring
actual polygons at adjacent vertices. Both examples have infinite
volume. They locate missing conditions in particular projections.

There is also a [common point for all the separate face bounds](nearest_residual.md)
at \(A=3/8\). Symmetry reduces the 184,549,332 nonempty subsets at
44 corners to 21 sufficient comparisons. Yet a single 16-dimensional
face [violates the interval test](nearest_interval.md#one-face-suffices-in-the-example).
It requires \(F(q)>57/100\) and \(F(q)\le113/200\).
This is a concrete instance where separately bounding two quantities
discards the dependence needed for a contradiction.

## Exact arithmetic

Each row links an independent bounded arithmetic run. The written
geometric arguments still require source review. No receipt establishes
a global dimension bound.

| Arithmetic | Checker | Receipt |
|---|---|---|
| Cusp, connected constants, component prices | [Source](../../scripts/check_nearest_wall.py) | [Run](../../results/extremal_nearest_wall_20261221.json) |
| Mixed directions | [Source](../../scripts/check_nearest_mixed.py) | [Run](../../results/extremal_nearest_mixed_20261221.json) |
| Projection and forced cusp | [Source](../../scripts/check_nearest_projection.py) | [Run](../../results/extremal_nearest_projection_20261221.json) |
| Narrow family and nine prefix rows | [Source](../../scripts/check_nearest_obstruction.py) | [Run](../../results/extremal_nearest_obstruction_20261221.json) |
| Contact gap and long components | [Source](../../scripts/check_nearest_gap.py) | [Run](../../results/extremal_nearest_gap_20261221.json) |
| Orthogonal face and ideal edge | [Source](../../scripts/check_nearest_diagonal.py) | [Run](../../results/extremal_nearest_diagonal_20261221.json) |
| Face bound and dihedral component | [Source](../../scripts/check_nearest_face.py) | [Run](../../results/extremal_nearest_face_20261221.json) |
| Uniform rank row | [Source](../../scripts/check_nearest_rank.py) | [Run](../../results/extremal_nearest_rank_20261221.json) |
| Separate face comparisons | [Source](../../scripts/check_nearest_residual.py) | [Run](../../results/extremal_nearest_residual_20261221.json) |
| Two endpoints on the same face | [Source](../../scripts/check_nearest_interval.py) | [Run](../../results/extremal_nearest_interval_20261221.json) |
