# Compact dimension nine, the order-four opening at \(D_9\)

**The order-four second opening is excluded.** Together with the
[previous exclusions](compact_nine_remaining_results.md), this removes
every finite second opening at a \(D_9\) end of the
[selected diameter pair](compact_diameter_pair.md). Each comparison
uses the same maximizing vertex and the same original normalized
centre for its orientation. The [audit](../../results/compact_nine_prism_results_20261227.json)
joins all twelve terminal regions with no gap. The result depends on
the inherited geometric and computational inputs. Independent author
review is pending. The accepted bounds and registered SDP inputs are unchanged.

## What remains of the dimension-ten strategy

The [31-type ledger](compact_nine_energy_attempt.md) still has **29
complete types**. In [dimension ten](compact_ten_height_review.md)
each of the three rank patterns had complete coverage, so their energy
inequalities summed to \(E\ge1\), contradicting \(E<1\). In nine the
\((0,2,7)\) row is complete. The other two rows now depend on these cases.

* For \((0,0,9)\) only \(D_9\) remains. The first two entering walls
  are each disjoint from their released wall and perpendicular to every
  wall retained on their edge. **They are perpendicular to each other.**
  Their two lengths depend on just one real parameter. In the
  [pure case formulas](compact_d9_pure_slices.md), \(t_i=\tanh L_i\)
  and \(y_i=1/g_i\) with \(g_i=-W_i\cdot n_i\). The previous
  [interval exclusion](../../results/compact_nine_singleton_slices_20261227/pure_D9_1.stdout)
  removes \(y_2\le1/2\). Thus
  \[
  \boxed{\quad \tfrac12<y_2\le\sqrt{60/79},\qquad
     y_1^2=1-\frac{y_2^2}{4-y_2^2},\qquad t_1t_2=1/\sqrt2 .\quad}
  \]
  Equivalently \(\sqrt{79/60}\le g_2<2\). This describes the first
  two openings only. The other seven still have to be controlled.
* For \((0,1,8)\) only \(E_8+A_1\) remains. The [singleton edge and
  long tip](#the-other-endpoint-type) satisfy new restrictions, with
  the disjoint long opening still possible in the tests.

Neither remaining case asserts the existence of a polytope.

## Consequence for every endpoint mixture

In the [last registered coordinates](compact_nine_remaining.md) the
shared finite mass \(M\) must vanish. On the only surviving \(D_9\)
branch the second wall has zero transverse component. Thus
\[
       M=B_0=B_2=V=0 .
\]
These vanish pointwise, so the equations survive averaging with any
weight on either type. In any positive semidefinite block with \(V\)
on the diagonal the corresponding row and column vanish by the
two-by-two principal minors. The removed mass is the coordinate
`flow_D9_wall_6_0_mass` and \(V\) is `normal_product_D9_1_1`.

The [diagnostic](../../scripts/check_compact_nine_order_four_mass.py)
reconstructed the saved SDPA decimals by the original substitutions.
The [exact values](../../results/compact_nine_order_four_mass_20261227.json)
give \(M=32861628208130661/400000000000000000\), about **8.22% of
total mass** or **13.11% of the \(D_9\) mass**. This shows the size
of the change at that particular point. The [original check](../../results/compact_distance_20261223/n9/remainingOpenings1sdp/literal1/result.json)
had already rejected it. The diagnostic gives no infeasibility
certificate for the SDP.

## What one comparison can do for both types

Both surviving types and the order-four case admit a [single edge comparison](compact_nine_common_edge.md)
on a rank-eight system. The comparison keeps the actual distinction
between a common closer and two different closers. For different
closers the simplified lower bounds have one sharp threshold
\(m(h-\rho)<a\), where \(a=\sinh(K/2)\), \(h=\cosh(K/2)\),
\(m\) is the norm budget from the two-plane projection and
\(\rho\) is the distance from zero to the convex hull of the
tested unit directions. The [exact check](../../results/compact_nine_common_edge_20261227.json)
encloses this distance over **all nonnegative weights**, to within
\(10^{-9}\) in each system.

| System and directions | \(\rho\) to eight decimals | Consequence of the simplified test |
|---|---:|---|
| \(D_8\), six directions beyond the known shared wall | .87688594 | At the actual order-four length, the inequalities admit a vector for every \(0<m\le1\). |
| \(A_1+D_7\), all seven \(D_7\) directions | .80299238 | The same holds for \(y_2\ge.763\). |
| \(E_8\), all directions | .92003473 | The same holds for \(\tanh K\ge.166\). |

In particular reweighting just those lower bounds cannot by itself
close dimension nine. The witness concerns only \(X_i\ge hm-a\)
and the strict norm constraint. It imposes neither the other rows
of the relaxation nor realization as a chamber.

Conversely, for **\(\tanh K\le.162810078\)** in the exceptional
system at least one of the three tips must have a common closer
at both ends. The upper-bound witness for \(\rho\) is supported
just on those tips. If all three had different closers, apply
the weighted inequality on that support and use \(m\ge1/\cosh K\)
to get the contradiction. This leaves all choices of the other
five directions free. The estimates above do not claim a sharp
transition for realizable chambers.

## Geometry at order four

The second entering wall has order four at \(n_2\) and a simple
bond at \(n_3\). It closes both edges. This fixes two pairs of
vertices. In each pair the corresponding outgoing edges have a common
initial vector in the ambient Lorentz space.

* For different closers, the [chord construction](compact_d9_four_chord.md)
  gives a point satisfying every original halfspace.
* For a common closer, the [short edge](compact_d9_four_d8.md) allows
  a classification by the retained contacts and the two end contacts.
  The [sector at the third neighbour](compact_d9_four_face.md)
  and the [opposite sector](compact_d9_four_opposite.md) give
  corresponding bounds on six further directions.
* The [combined inequalities](compact_d9_four_envelope.md) apply
  before choosing between the alternatives. The [coordinate formulas](compact_d9_prism.md)
  give 45 rows at the original vertex. The [first-three-coordinate
  estimate](compact_d9_four_radius.md) adds 19 more from two projections.

The arithmetic records cover the [first sector](../../results/compact9_four_face_20261227.json),
[second sector](../../results/compact9_four_opposite_20261227.json)
and [short-edge cases](../../results/compact9_d9_four_d8_20261227.json).
The short-edge calculation rounds bounds outwards and retains every
unresolved cosine comparison.

## The complete cover

Write \(E_k=\sum_{i=1}^k x_i^2\) in the orthonormal coordinates.
For a disjoint opening write \(y_i=1/(g_i+\rho_i)\), where \(g_i\)
is the contact magnitude with the released wall and \(\rho_i\) is
the inverse-Gram correction from retained contacts. This correction
vanishes for a pure opening.

The [section and ambient checks](../../results/compact_nine_prism_20261227/result.json)
use the [specialized projection](compact_d9_sections.md) of the
first two walls. At the second axis a general transfer of arbitrary
openings is unavailable. Both walls in this branch are perpendicular
to the deleted \(D_4\) by their actual columns. The original
five-dimensional floor .89 increases to .91 in `B5_9100`.

Three ambient exclusions suffice before splitting the two leaves.
The same run excludes `4F1`, forcing opening 4 to be disjoint.
The [radius run](../../results/compact_nine_radius_20261227/result.json)
then excludes `4F0,8F1` and `4F0,9F1`. Here `F1` means finite
and `F0` means disjoint. All remaining tests therefore have the
prefix `4F0,8F0,9F0`.

On each disjoint leaf `P1` denotes a pure opening and `P0` one
with at least one additional contact. Three branches cover all
possibilities with additional contacts. These are `8P0,9P0`,
`8P0,9P1` and `8P1,9P0`. Both orders are tested in the worker's
fixed orientation, without inferring any exclusion by symmetry.

For `8P1,9P1` split **each** \(y_i\in(0,1)\) using the closed cover
\[
 I=[0,39/64],\qquad J=[39/64,11/16],\qquad K=[11/16,1].
\]
The [worker](compact_walls/stratum.hpp) uses cuts at \(9984/16384\)
and \(11264/16384\). Both sides include equality. Each entry gives
the batch with a completed exclusion.

| \(y_8\) versus \(y_9\) | \(I\) | \(J\) | \(K\) |
|---|---|---|---|
| \(I\) | Partition | Partition | Partition |
| \(J\) | Partition | Completion | Partition |
| \(K\) | Partition | Partition | Partition |

The [partition](../../results/compact_nine_leaf_partition_20261227/result.json)
finished ten of the twelve regions. The [completion](../../results/compact_nine_leaf_completion_20261227/result.json)
repeated the two stopped regions with exactly the same hypotheses.
The branch with additional contacts on both leaves closed at 107
nodes and 144,508 exact prices. The central square \(J^2\) closed
at 3,095 nodes, 14,101 boxes and 362,224 exact prices.

Thus **16 completed checks** suffice for this part of the proof,
one section, three preliminary ambient checks and twelve terminal
regions. The [audit script](../../scripts/check_compact_nine_prism_results.py)
checks the sources, commands, recorded worker inputs, hashes, log
summaries and [watchdog records](../../results/compact9_rp_prismaudit1_20261227.json).
It reconstructs the temporary sources and joins the terminal regions
as a binary tree. The [result](../../results/compact_nine_prism_results_20261227.json)
reports `order_four.full_cover_by_this_tree` and `pure_leaf_cover`
both true with `unresolved` empty. The audit reconciled 59 logs.
It did not repeat every worker calculation or independently verify
the geometric premises.

The worker drivers are the [regional search](../../scripts/check_compact_nine_residual_regions.py),
[section transfer](../../scripts/check_compact_d9_sections.py),
[prism comparisons](../../scripts/check_compact_d9_prism.py) and
[radius comparisons](../../scripts/check_compact_d9_four_radius.py).
To recheck the archived records from the repository root use fresh
output and ledger names.

```sh
/Users/sasha/.venvs/global/bin/python -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact9_prism_review_new_run.json -- \
  scripts/check_compact_nine_prism_results.py --out results/compact_nine_prism_review_new.json \
  --arithmetic facefour oppfour shortfour e8tip e8chord \
  --workers four1 prism1 radius1 isolated1 wide1 partition1 completion1
```

## Additional checks outside the covering tree

The [long original search](../../results/compact_nine_order_four_20261227/result.json)
stopped after 148,629 boxes. It contributes no exclusion. The following
additional restrictions and the grid below are unnecessary for the
cover. The [projection at the third neighbour](compact_d9_pure_leaf_chord.md#bounds-in-the-plane-of-the-two-leaves)
used for the radius rows holds before either leaf is specified.

The [radius run](../../results/compact_nine_radius_20261227/result.json)
and the [hub run](../../results/compact_nine_isolated_20261227/result.json)
use this floor. The following regions have complete records.

| Region | Necessary conclusion on the order-four branch |
|---|---|
| 4F0,7F0,7C81,7C91 | A disjoint hub closer cannot attach to both leaves. |
| 4F0,4Y120000 | \(y_4<12000/16384=375/512\). |
| 2T59001 and 4F0,2T76000 | \(E_2>.59\) and the energy after coordinate 2 exceeds .24. |
| B5_9100 and 4F0,5T98000 | \(E_5\ge.91\) and the energy after coordinate 5 exceeds .02. |

These energy statements hold for the chosen strict interior centres.
Use weak limits at the endpoint. For example, the upper branch at 7600
tests complementary energy at most .24. The two sides exhaust all
actual centres since total energy is less than one. The fourth opening
bound concerns \(y_4\) including the correction.

### Two pure leaf parameters

For two pure leaf openings put \(d=-T_8\cdot T_9\). The [joint
height argument](compact_d9_leaf_contact.md) leaves only \(d=1/2\)
or \(1.136<d<2.53\). It excludes \([.685,.816]^2\) directly.
The [two-foot comparison](compact_d9_leaf_pair.md) gives a separate
[grid of exclusions](../../results/compact_nine_leaf_grid_20261227.json).
It covers 21,219 of 30,625 closed cells on \([.55,.90]^2\).
The count refers only to this grid. Zero entries receive no credit.

On \([.639,.641]^2\) the [perpendicular construction](compact_d9_pure_leaf_chord.md)
and [two edge comparisons](compact_d9_leaf_shared.md) force a shared
hub closer and one isolated value of the common leaf parameter.
The [arithmetic check](../../results/compact_nine_leaf_shared_20261227.json)
places each leaf parameter in \([10469,10503]/16384\) and the hub
parameter in \([10250,10300]/16384\). In the latter conversion the
two simple bonds give \(\rho_7=(7/2+7/2)/14=1/2\).
The isolated configuration, the whole containing square without
the hub assumptions and the entire disjoint two-contact hub branch
each have a separate completed check. The [wider tests](../../results/compact_nine_wide_20261227/result.json)
also cover both leaf parameters in \([10158,11142]/16384\),
containing \([.62,.68]\).

## The other endpoint type

At \(E_8+A_1\) the [finite long-tip proof](compact_e8_long_order_cap.md)
gives an [order cap of 99](../../results/compact_e8_long_order_cap_20261227.json).
With a simple bond to the old neighbour it gives 23, and for a
pure finite opening it gives 28. Disjoint openings remain eligible.

The useful new singleton estimate concerns the **disjoint** case.
Put \(s=\tanh K\). The [singleton comparison](compact_e8_singleton_chord.md)
and [arithmetic record](../../results/compact_e8_singleton_chord_20261227.json)
give \(s>2/25\) in every case. For finite openings the older
[two-end calculation](compact_e8_first_masks.md) already gives the
stronger \(s^2\ge1/13\) on mask 1 and \(s^2\ge1/49\) on mask 3.
Thus \(s\le.09\) requires a disjoint long opening, and in that range
the [three common tip closers](compact_e8_short_triple.md) are pairwise
disjoint by a further hand argument.

In particular, let \(A,B,C\) be the masses of finite mask 1, finite
mask 3 and disjoint mask 1 respectively in the [original partition](compact_e8_first_masks.py).
They sum to \(N_{E_8}\). Summing the pointwise estimates over the
same endpoint measure gives one scalar inequality
\[
 \boxed{\displaystyle \int_{E_8+A_1} s^2\ \ge\
            \frac{A}{13}+\frac{B}{49}+\frac{4C}{625}.}
\]
The left side is `time_product_A1_0_0` and the last mass is
`flow_E8_1_wall_1_1_mass`. All terms vanish when this type is absent.
The \(C\) term strengthens the old mask inequality. This is a
consequence for a future model. No new SDPA run is claimed.
