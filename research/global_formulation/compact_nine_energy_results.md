# Returning to the dimension-ten test in dimension nine

The [historical reconstruction and rank rows](compact_nine_energy_attempt.md)
explain the change from the finite-volume section LP to the compact proof.
The [audited ledger](../../results/compact_nine_coverage_ledger_20261226.json)
records one entry for each of the 31 possible types of a selected maximum,
including the sources for the 29 inherited exclusions and the marked
height calculation with 3,694 cases. This is a replay of the archived
coverage records. It does not rerun those 29 wall searches.

## The two unfinished rank rows

The following comparisons are conditional on the marked reductions and
still require independent author review. Each concerns a selected diameter
endpoint with the same remote vertex in every comparison.

* At \(D_9\) the second closer, if simply attached at the retained
  long tip, is perpendicular to the first and has released contact
  \(g<13/4\). If disjoint it also has \(g>1013/1000\).
  The [diagonal argument](compact_d9_simple_second.md) and
  [midpoint argument](compact_d9_long_disjoint.md) have separate
  [diagonal](../../results/compact9_simple_second_20261226.json)
  and [midpoint](../../results/compact9_long_disjoint_20261226.json)
  arithmetic checks. The first draft failed at a rounded simple-leaf
  cap of 1.50. The length bound gives 1.475. In the second draft the
  rounded upper corner \((1.24,1.39)\) failed. Retaining the actual
  hub bound and taking 1.385 gives an upper contact below .496.
* At \(E_8+A_1\) a pure order-eight long tip forces a disjoint middle
  opening on the remaining singleton interval. A further comparison
  gives \(\beta^\mathsf TC\beta>5+4\sqrt2\) on every exterior wall
  other than the long-tip closer and the two singleton ends.
  See the [middle-tip proof](compact_e8_eight_middle.md),
  [angle check](../../results/compact_e8_eight_middle_20261226.json),
  [exterior-wall proof](compact_e8_eight_gap.md) and
  [gap check](../../results/compact9_e8_eight_gap_20261226.json).
  Only the middle-opening exclusion enters the regional tests.

## What the wall runs covered

The [first sweep](../../results/compact_nine_residual_regions_20261226/result.json)
used ten seconds per region on the fourteen regions in the
[partition](compact_nine_energy_attempt.md#regions-tested-at-the-selected-diameter-pair).
The [longer sweep](../../results/compact_nine_residual_long_20261227/result.json)
allowed ninety seconds on seven unfinished regions. Both use the
[archived worker](../../scripts/check_compact_nine_residual_regions.py)
and the same sectional floors. The supporting watchdog records are
[the first batch](../../results/compact9_rp_regions1_20261226.json)
and [the longer batch](../../results/compact9_rp_regions2_20261227.json).

### Second opening at \(D_9\)

At each finite order the first edge is fixed by perpendicularity.
The table gives closed outward brackets for \(16384y_1\). A completed
run covers every remaining wall choice on that branch, conditional on
the [fork-leaf exclusion](compact_fork_leaf_circuit.md) and the other
inherited reductions. No assumption about an exceptional triangle
is needed. The order-nine calculation therefore covers even the
triangle left by the [angular proof](compact_order_nine_branch.md).

| Order | First edge bracket | Last run | Nodes | Accepted exact prices |
|---:|---|---|---:|---:|
| 9 | 15849–15850 | [Covered](../../results/compact_nine_residual_regions_20261226/D9_order_9.stdout) | 3 | 18,546 |
| 8 | 15836–15837 | [Covered](../../results/compact_nine_residual_regions_20261226/D9_order_8.stdout) | 9 | 49,521 |
| 7 | 15816–15817 | [Covered](../../results/compact_nine_residual_long_20261227/D9_order_7.stdout) | 35 | 165,454 |
| 5 | 15726–15727 | [Covered](../../results/compact_nine_residual_long_20261227/D9_order_5.stdout) | 39 | 162,728 |
| 4 | 15596–15597 | [Time limit](../../results/compact_nine_residual_long_20261227/D9_order_4.stdout) | 2,756 | 384,700 |

The worker can reject a partial assignment before it assigns every
wall. For example, the order-nine log lists one root, three nodes,
zero full assignments and final status REGION_COVERED. A zero count
of open boxes with status STOPPED gives no such conclusion. Order
four reached 17,391 boxes. These are partial searches under a time
limit and supply no examples of polytopes.

The [disjoint long attachment](../../results/compact_nine_residual_long_20261227/D9_disjoint_attached.stdout)
completed with 1,165 nodes and 256,383 accepted exact prices.
This uses the two new bounds on \(g\) and the perpendicularity
proof. The [pure disjoint case](../../results/compact_nine_residual_long_20261227/D9_disjoint_pure.stdout)
stopped in the same batch. The later [pure-pair argument](compact_d9_pure_simple.md)
excludes a simple bond between the first two entering walls. In particular,
the projection onto four walls of type \(H_4\) avoids the need to extend
the earlier acuteness estimate beyond its valid leaf range. The
[arithmetic check](../../results/compact9_pure_simple_20261227.json)
includes ten pairs of leaf choices on 4,096 closed intervals each.

### A common identity and three rational rows

Now \(W_1\perp W_2\) on **every remaining fork branch**.
The [first-pair identity](compact_d9_opening_rows.md) gives
\[
              t_1t_2=1/\sqrt2,\qquad t_i=\tanh L_i .
\]
Thus in the original notation \(\mathrm{time\_product\_D9\_0\_1}
=N_{D9}/\sqrt2\). The previous upper bound allowed an extra term
proportional to the disjoint mass. The [four smaller intervals](compact_d9_pure_slices.md)
use this identity before any averaging.

Only order four can remain when the second wall touches the retained
diagram. Then it also closes axis three. Indeed deleting old node 3
and adding \(W_2\) gives \(B_3+D_6\) with positive definite Gram.
Projection of a strict interior point off these nine normals preserves
the other inequalities by inverse positivity. The two edges thus
end on the same wall \(W_2\). In the pure disjoint case it closes
only axis two. In the [tilted marginal](compact_d9_tilted_second_support.md)
write \(B_j\) for the left entries, \(V=\int |R_1|^2\) in zero-based
indexing and \(M_{k,d}\) for the mass of mask \(k\) and dotted flag \(d\).
The remaining data obey
\[
       M_{2,0}=0,\qquad B_0=M_{6,0},\qquad
       V-2B_2+\tfrac12 M_{6,0}=0 .
\]
In fact, on the tilted event \(A=1+\sqrt2\), so
\(h=1/(\sqrt2 A)=1-1/\sqrt2\) satisfies \(h^2-2h+1/2=0\).
The residual has square \(h^2\), and the pure event contributes zero
to all three terms. These are consequences of the later regional work.
They are kept separate from the registered solver input.

The [first pure interval](../../results/compact_nine_singleton_slices_20261227/pure_D9_1.stdout)
is covered, so \(y_2>1/2\) and \(\cosh L_2<4\) there for all
surviving pure openings. At order four \(\cosh L_2=2+\sqrt2<4\)
as well. Uniformly on the remaining \(D_9\) data this gives
\[
              t_2^2<15/16,\qquad t_1^2>8/15 .
\]
The other three intervals stopped. In particular the pure disjoint
contact \(g=\cosh L_2/2\) is confined to
\(\sqrt{79/60}\le g<2\) by the earlier second-axis floor.

### Singleton openings at \(E_8+A_1\)

The [singleton calculation](compact_e8_singleton_slices.md) separates
the attached and perpendicular mixed branches for long-tip orders
five and eight. In the perpendicular order-five case the pair
\((b,u)\) of contacts with the singleton end walls is one of
\((1/2,0),(1/\sqrt2,0),(1/2,1/2)\). The
[\(H_3\) and middle-tip argument](compact_e8_five_middle.md)
eliminates the last pair and requires a disjoint middle opening
on the first. On the remaining perpendicular mixed order-eight case,
any finite middle opening must attach at component node 5 with
order at least 5 or at component node 7 with order at least 20,
where these orders refer to the released wall. The attachment itself
is simple. See the [rational check](../../results/compact9_e8_five_middle_20261227.json).

The [\((1/2,0)\) case](../../results/compact_nine_singleton_slices_20261227/perpendicular_5_3_2.stdout)
and [\((1/\sqrt2,0)\) case](../../results/compact_nine_singleton_slices_20261227/perpendicular_5_4_2.stdout)
both completed in two nodes. Their closed brackets for
\(16384\operatorname{sech}K\) are respectively 15248–15249 and
14320–14321. Together with the \(H_3\) argument and the earlier
exclusion of the pure five, this excludes **every order-five opening
perpendicular to the retained \(E_7\)**. Orders four and five thus
both require the simple attachment at the neighbor of the long tip.

This gives a smaller scalar upper bound on the long-tip squared
scale. On the perpendicular branch a finite opening now has order at
least seven. Order six is impossible since the path from \(W\) via
the old tip to its neighbor has labels six and three and is affine.
Thus \(\ell^2\le1/(4\cos^2(\pi/7))<.309\), including the
disjoint range, and \(R_4\cdot U_3=0\). On the attached branch
use [the same formulas](compact_wall_scale_results.md#what-survives-a-change-in-the-mean-scales)
with \(h\le3-2\sqrt2<.1716\). Then
\(4h^2+(32/25)\sqrt3 h/2<.309\). In stored indices the new row is
\[
 N_{E8}-B+V_{E8,4}+\tfrac{32}{25}H_{E8,4,3}
             \ \le\ \tfrac{309}{1000}N_{E8}.
\]
Here \(B\) is the second moment of the long-tip time. This row
also follows from work completed after the SDPA run.

## A short test of the previous interpolation

The [new lift](compact_residual_projection.md) retains every parent row
and the 26 free potentials. It adds four identities, seven scalar
inequalities and sixteen two-by-two matrix inequalities with no new
variables. It uses the conditional diameter support \(D\le2/375\).
The smaller parent has no inverse first moment to complete.

The [exact prices](../../results/compact_distance_20261223/n9/residualProjection1sdp/local_lifts.json)
give two ways to separate the entire five-anchor hull of the
[linear repair](compact_wall_scale_results.md).

1. The earlier hub and long-tip slacks sum to less than \(-1/10000\)
   at each anchor.
2. A shorter comparison uses only the sign of the product of two
   successive fork residuals and the exceptional middle-tip inequality.
   In the stored zero-based numbering its aggregate slack is
   \[
      -\int R_{D9,1}\cdot R_{D9,2}
      +\frac{N_{E8}}4-\int\bigl(\ell_{E8,6}^2+
                     \tfrac{187}{100}R_{E8,6}\cdot U_{E8,5}\bigr).
   \]
   The first term is below \(-.05\) on both fork anchors. The other
   terms sum to less than \(-.13\) on each exceptional anchor. Each
   absent type contributes zero. Thus the sum is below \(-1/20\)
   on the entire hull. Here the integrated squared scale is the linear
   form \(N-B+V\) in time and normal products.

Both comparisons survive changes of the mean scales and radius. All
sixteen new matrix inequalities pass at all five anchors. The scalar
comparisons alone remove that family. Other assignments remain possible
as far as this test goes.

## SDPA and exact verification

The [registration](../../results/compact_distance_20261223/n9/residualProjection1sdp/registration/result.json)
has 17,349 variables, 12,379 equations and 133,035 cones. The
[fixed point](../../results/compact_distance_20261223/n9/residualProjection1sdp/warm1/fixed_point_audit.json),
[exact reduction replay](../../results/compact_distance_20261223/n9/residualProjection1sdp/verified1/result.json)
and [conditioned preflight](../../results/compact_distance_20261223/n9/residualProjection1sdp/ready1/solver_ready.json)
leave 1,838 free coordinates and 27,954 cones before the auxiliary margin.
[SDPA](../../results/compact_distance_20261223/n9/residualProjection1sdp/native1/result.json)
stopped numerically at iteration 31 with phase pFEAS and a gap of
about \(2.61\cdot10^{-8}\).

The [independent point check](../../scripts/check_compact_residual_projection_native.py)
reads the saved decimal vector as rationals, substitutes back into the
original input and also runs 98 projection controls. The
[result](../../results/compact_distance_20261223/n9/residualProjection1sdp/literal1/result.json)
has zero equation failures, 32 negative scalars and 127 matrices failing
exact positivity. The worst scalar is the inherited row
\(\mathrm{residual\_basis\_D9\_1\_4}\) at about
\(-2.45305\cdot10^{-9}\). The new rows all pass at this point.
The point is rejected. Feasibility of this relaxation is undecided.
