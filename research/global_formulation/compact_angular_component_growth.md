# Counting the faces perpendicular to a fixed set of walls

**Proposed comparisons for the compact LP, pending review.** They use
only existing ordinary incidence counts. They apply to every compact
Coxeter chamber in dimensions nine and ten, with dimension eight as a
control. The geometric argument has no upper dimension or facet cutoff.
No new choice of centre enters the measurements.

## One count on a selected set of facets

Let \(X\) be any \(d\)-face. Select an arbitrary subset of its facets
and let \(N_j\) be the number of meeting sets of \(j\) distinct selected
facets. For \(1\le j<d\),
\[
                  jN_{j+1}\le(D_d-j+1)N_j.                 \tag{1}
\]
Here \(D_d\) bounds how many later facets meet a given one, in the
order by decreasing distance to one fixed interior point of \(X\).
To see the bound, [project the later normals](compact_angular_pooled_growth.md#a-bounded-number-of-later-neighbours)
onto the given facet and take their spatial unit directions about the
projected point. Their pairwise inner products are less than \(3/4\)
in dimension \(d-1\). Disjoint balls of radius \(1/(2\sqrt2)\) about
them give \(D_d=4^{d-1}-1\). The generator uses the smaller
[certified constants](compact_angular_pooled_growth.md#smaller-integer-constants).
Only the signs of the projected wall products are required, so the
angles of \(X\) need not be Coxeter angles.

For (1) delete any member other than the first of a meeting
\((j+1)\)-set. Given the result, the deleted member is a later
neighbour of the first, and \(j-1\) later neighbours are already
present. This proves (1), even if very few facets were selected.

One may first fix \(k\) of the selected facets through the meeting,
where \(0\le k<j\). Inside their common face the remaining selected
facets that cut it are still distinct, by simplicity. Apply (1)
there and sum over all such choices. This gives
\[
 (j-k)\binom{j+1}k N_{j+1}
 \le (D_{d-k}-j+k+1)\binom jk N_j .                         \tag{2}
\]
For \(d-k=3,\ j-k=1\), use the planar bound \(N_2\le3N_1\)
instead. This counts edges in an induced subgraph of the polar
three-polytope. For the comparison between triples and pairs use
\(D_3=5\) in (1) by repeatedly taking a vertex of degree at most
five in the remaining planar graph. In dimension
two the facet graph is a cycle and \(N_2\le N_1\).

## One pair of columns in each row

Mark any multiset \(T\) of **whole connected components** of the
retaining diagram, of total rank \(t\). Let \(M_{r,T}\) count such
marks at codimension \(r\). Use the same multiplicity convention at
each rank, including the ordered count when two identical components
are requested. All dihedral labels in a pooled type remain in the
pool.

Fix the actual walls of one mark. Their intersection is an
\((n-t)\)-face. Select just those facets supplied by walls orthogonal
to every marked wall. A meeting set of \(j\) selected facets gives
a codimension \(t+j\) face in the original chamber on which the
marked components survive unchanged. Conversely every occurrence
counted by \(M_{t+j,T}\) arises exactly this way. Thus (2) holds
with \(d=n-t,\ N_j=M_{t+j,T}\), after summing over marks.

The [implementation](compact_angular_component_growth.py) takes the
least upper price from (2) and the two small-dimensional rules.
It uses all available single and pair columns and the higher
[component moments](compact_angular_face_series.md). The argument
also applies to \(T=\varnothing\). No height or distance coefficient
is inferred from the choice of the local ordering. Multiply by the
common nonnegative ordinary weight and retain all other constraints
and all 26 free feature prices.

## Why the choice of facets matters

For the [saved dimension-nine count solutions](../../results/compact_distance_20261223/n9/gale2lp/edgecount1/points.json)
take \(T=B_2\) and \(j=1\). For each ridge of label four, count only
its facets whose walls are perpendicular to both walls of the ridge.
The number of meeting pairs among them is at most \(D_7\) times
their number. Thus
\[
                M_{4,B_2}\le D_7 M_{3,B_2}.
\]
Both the positive optimum and the direction with zero chamber count
have \(M_{3,B_2}=0\) and \(M_{4,B_2}>0\). The same row excludes every
nonzero nonnegative combination of these two points, regardless of
how omitted columns are filled. A bound by a fixed number of facets
per ridge would have no such geometric justification.

For the [earlier dimension-ten direction](../../results/compact_distance_20261223/n10/ball1lp/diamprice1/points.json)
the corresponding comparison uses \(T=A_2,\ j=2\).
Here \(M_{4,A_2}=0<M_{5,A_2}\). These are tests of particular
projections. They leave open the existence of other solutions and
both dimension exclusions.

## Joint extension of the registered Gale models

Use the [same full lift](compact_angular_pair_union.md#joint-extension-and-checks)
for every hypothetical compact chamber in the respective fixed
dimension, without any restrictions on the number of facets,
the Coxeter labels or the distances of disjoint walls. Retain
every parent equation, inequality and column. Add the inequalities
above together with the [integer estimates](compact_angular_integer_growth.md),
[growth estimates](compact_angular_pooled_growth.md),
[endpoint prices](compact_angular_perpendicular_prices.md) and
[disjoint-face estimates](compact_angular_face_stresses.md).
Each comparison holds either on the original ordinary counts or
before summation at the common nonnegative weight of its indicated
support. None requires a new orientation or centre shared between
different faces. The statements for the whole chamber are only
applied there. The proof keeps the previous rank conditions and the
same 26 free coefficients. The geometric inputs await independent
review.
