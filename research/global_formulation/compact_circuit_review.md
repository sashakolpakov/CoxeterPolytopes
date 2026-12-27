# Circuits at the ends of a diameter in compact dimension nine

## Conclusion and scope

A [selected pair of diameter endpoints](compact_diameter_pair.md)
has two links, each of type \(D_9\) or \(E_8+A_1\), under the
[inherited height and rank reductions](compact_surviving_openings.md).
The comparisons below use the **same remote vertex** on all edges
and faces through one endpoint. They are independent of the number
of other facets. They exclude entire geometric cases as well as
both saved pure assignments. They leave the following possibilities.

| Link | Remaining necessary data |
|---|---|
| \(D_9\), finite second opening | The new wall attaches simply at the long end of the retained \(D_7\). The bond to the released wall has order \(4,5,7,8\) or \(9\). Order nine requires an actual triangle at every maximizing ridge vertex. |
| \(D_9\), disjoint second opening | The new wall is perpendicular to the retained diagram or attaches simply at the long end. Its product magnitude with the released wall exceeds \(1.001\). |
| \(E_8+A_1\) | The long-tip opening has finite order at most 119 or disjoint product magnitude greater than \(1.000025\). The singleton length \(K\) satisfies \(\tanh K>.077\), and \(X_4>.8\) or \(X_9>.11\). |

None of these rows certifies existence. In particular, excluding the
fork attachments leaves both a continuous family of possible disjoint
contacts and the finite orders in the first row. Two \(E_8+A_1\)
ends give zero \(D_9\) mass in the selected pair, regardless of the
links elsewhere in the chamber. That case remains open for small
positive deficit. No accepted dimension bound has been updated.

### The two ends together

Write \(D=\operatorname{sech}^2\Delta\) for the diameter deficit.
The following deductions retain both incident diagrams as sets of
physical walls. They apply to a selected diameter pair with no
restriction on the total number of facets.

| Ends | Consequence |
|---|---|
| [Two \(E_8+A_1\) ends](compact_pair_deficit.md) | \(\cosh^2\Delta>375/2\) |
| [One of each type](compact_mixed_overlap.md) | \(\cosh^2\Delta>375/2\) |
| [Two \(D_9\) ends](compact_d9_overlap.md) | If \(\cosh^2\Delta\le375/2\), at least five walls are common to the two vertices. |

Thus \(D\ge2/375\) requires **two \(D_9\) ends sharing at least
five walls**. The first two proofs use the large height forced by
a heavy contact and a shared neighbor of the same wall. When only
one wall of each \(E_8\) differs and both deletions give \(D_7\),
the feet of three disjoint pairs give the stronger lower bound
\(\cosh^2\Delta>197\). In the last row, acuteness against the
other end's first entering wall implies at most one missing height
below 1.72. Five or more missing nodes would then cost too much
in the inverse Gram quadratic form.

## Which circuits can be used

* The [Vinberg face criterion and the missing-face description](https://arxiv.org/pdf/math/0604248#page=9)
  apply to the actual walls. For pairwise meeting facets with a missing
  triple, the three angles sum to less than \(\pi\). For two disjoint
  pairs the timelike sums of their normals yield a joint lower bound
  on the cross contacts. The [direct proofs](compact_tip_circuits.md#which-circuit-conditions-survive)
  specify the incidence hypotheses. A general cycle of four vertices
  in the adjacency graph supplies no such pair of nonfaces.
* At two adjacent vertices the retained normals have the same Gram
  matrix. The replacement must be spherical. Conversely, a spherical
  replacement by an actual new wall gives the other endpoint by
  projection of a strict interior point. This forces certain walls to
  close two edges, including the last double-bond case in the
  [fork calculation](compact_fork_pair.md#retained-contacts-at-leaf-j).
* For a polygon with two disjoint successor sides, the next two
  sides on the path away from the original vertex are distinct for
  six or more sides. The [two-path proof](compact_polygon_successors.md)
  gives a product bound on both step tangents, strengthened from seven
  sides on. A pentagon can have just one joining wall. The polygon
  calculations use the actual projected normals. A general face need
  not inherit Coxeter angles.
* The [mutually intersecting case](https://arxiv.org/abs/math/0604248)
  and [unique disjoint pair case](https://arxiv.org/abs/0706.3964)
  of Felikson and Tumarkin do not cover an arbitrary number of
  disjoint pairs. The new arguments keep other facets unrestricted.
  The existing [mixed missing-face tests](compact_lanner_count_and_bridge.md)
  and [small facet exclusion](compact_fifteen_exclusion.md) have
  separate scopes.

## How the exclusions fit together

At \(D_9\), number from 1 along the stem. Edges 7, 8 and 9 are the
hub and two leaves. Write \(H=rq-p,\ r=\operatorname{sech}\Delta\)
and \(X_i=H\cdot d_i\) for the unit inward edge directions at \(p\).

1. The [hub dichotomy](compact_hub_circuit.md) and
   [single-leaf bound](compact_fork_leaf_circuit.md) exclude a
   second attachment at either leaf for contact magnitude up to
   \(1.02\).
2. The [high second-axis comparison](compact_high_second_hub.md)
   gives \(X_2<.917\) on **all** second openings. The
   [two-leaf comparison](compact_fork_pair.md) excludes the rest of
   the fork branch for \(\tanh(L_2/2)\le.917\). This covers every
   remaining fork attachment since \(\tanh(L_2/2)\le X_2\).
3. The [first two entering walls](compact_second_pair.md) meet at
   \(\pi/2\) or \(\pi/3\). Finite second orders above 12 fail.
   Displacing a whole seven-dimensional ridge along its inward
   [normal bisector](compact_hub_ridge.md) also excludes 11 and 12.
4. At a [maximizing vertex of the ridge](compact_vertex_ridge.md)
   at most one wall can obstruct a longer displacement. The resulting
   projection bound excludes order 10. At order nine the same comparison
   leaves just a wall perpendicular to the other seven incident walls
   with contacts \(0,1/2\) on the pair. They bound a
   [triangle with angles \(\pi/2,\pi/3,\pi/9\)](compact_order_nine_branch.md).
5. In that triangle case the [seven ridge edges](compact_exceptional_ridge_edges.md)
   admit at most one short exception. The [component estimates](compact_exceptional_ridge_components.md)
   and the [mixed two-face at \(H_4\)](compact_exceptional_h4_corner.md)
   give a choice of maximizing ridge vertex where the other seven
   normals are connected or form a rank-six component and an isolated
   singleton with the exceptional edge. This last refinement uses
   the inherited small-rank selection estimates.

At \(E_8+A_1\) the tips have component indices 4, 6 and 7. Use
\(X_9\) for the height at the singleton wall.

1. The [finite singleton-contact analysis](compact_long_tip_circuits.md)
   and [simultaneous long and middle tips](compact_tip_circuits.md)
   exclude the full closed interval from \(\cos(\pi/120)\) to
   \(1+1/40000\) for the long-tip contact. The middle contact covers
   the entire permitted finite spectrum and disjoint interval.
2. Suppose \(X_4\le .8,\ X_9\le .11\). The
   [polygon retained by \(E_7\)](compact_e7_side_packing.md) has
   a single exterior side. At its two corners follow the edges
   leaving the polygon in the three-face retained by \(E_6\).
   If both entering walls are [perpendicular to \(E_6\)](compact_e6_side_height.md),
   [the same wall closes both edges](compact_e6_two_corners.md),
   forcing a cube. Its [three contact patterns](compact_e6_cube_contacts.md)
   all fail the [displacement from the top](compact_e6_cube_exclusion.md).
   The smallest lower estimate at the top is above .7696, against
   an upper estimate below .7633.
3. If at least one entering wall [attaches to \(E_6\)](compact_e6_attachments.md),
   the joint test of their contacts, heights and actual adjacent
   vertices leaves no interval. This completes the exclusion of
   that entire region. Neither conclusion requires the three-face
   to inherit Coxeter angles.
4. The [two-end comparison](compact_tip_lengths.md) uses the
   spherical replacement at the opposite singleton end when its
   contact is simple and the retained squared norm is below \(3/4\).
   It gives the singleton lower bound above. Every incident edge at
   either diameter endpoint satisfies \(\sinh L<330\). The
   [stronger ridge comparison](compact_vertex_ridge.md#retained-bonds-at-both-endpoint-types)
   bounds finite bonds retained at the neighboring vertex by order
   51 in the \(E_8+A_1\) case and 22 in the \(D_9\) case. The
   singleton bound on the \(E_8\) side is 17.

## Effect on the stored SDP

With the [original coordinates](compact_axis_residual_budget.md),
the long-tip comparison reads
\[
 \texttt{normal_product_E8_4_4}
 \le 2\,\texttt{centre_transverse_E8_4}
        +\tfrac35\,\texttt{transverse_E8_4_3}.
\]
The [exact maximizing point](../../results/compact_distance_20261223/n9/axisBudget1sdp/pureE8Cap1/result.json)
and [strictly sub-ceiling point](../../results/compact_distance_20261223/n9/axisBudget1sdp/pureE8Fit1/result.json)
have the same slack
\[
 -\frac{117837734673762119190420964760059}
        {2447637331675143059831047491420160}.
\]
Their whole segment is excluded. The revised singleton terms on
axes 1 through 7 also have negative slack at both points.

In addition, the two endpoint results imply linear tests on the
original coordinates. Put \(\kappa=2/375,\ \eta=10000/1212201\).
Let \(m=N_{D_9}\) be the endpoint mass, and let \(t\) denote the
variable `strict_cosh_squared_radius`. The probability of two \(D_9\)
ends is at most \(m\) under the [uniform pair lift](compact_diameter_pair.md).
Therefore
\[
 D\le\kappa+(\eta-\kappa)m,\qquad
 t\ge\kappa^{-1}-(\kappa^{-1}-\eta^{-1})m .
\]
Indeed on the event of two \(D_9\) ends use \(D\le\eta\) and
\(t=1/D\), and elsewhere use \(D<\kappa\). Both inequalities
survive averaging. The [point check](compact_pair_deficit.md)
already separates both points using the weaker two-\(E_8\) test
alone, which has the same right sides at their mass \(m=0\).
Their common \(t\) is below 130. Every **pure** \(E_8+A_1\)
assignment reaching the old ceiling would violate the new deficit
bound. Positive deficit below \(2/375\) remains possible in this test.

The original SDP maximum remains \(10000/1212201\). These tests
evaluate necessary inequalities on the original rational points.
They do not determine the optimum after adding the inequalities,
exclude all optimizers, or resolve the 237,293-cone model. No new
model or solver launch is involved.

## Arithmetic and reproduction

The final records below bind the inputs of the corresponding
checker versions. The checks use rational point evaluations and
outward real balls. The geometric classifications, inherited radius
and height estimates and their scope require independent author
review. Resource receipts document execution separately.

| Worker | Arithmetic record | Resource record |
|---|---|---|
| [Simultaneous tips and stored points](../../scripts/check_compact_tip_circuits.py) | [5](../../results/compact_tip_circuits5_20261226.json) | [run 5](../../results/compact_tip_circuits_run5_20261226.json) |
| [Single fork leaf](../../scripts/check_compact_fork_leaf_circuit.py) | [1](../../results/compact_fork_leaf_circuit1_20261226.json) | [run 1](../../results/compact_fork_leaf_circuit_run1_20261226.json) |
| [Both leaves, hub and entering pair](../../scripts/check_compact_fork_pair.py) | [8](../../results/compact_fork_pair8_20261226.json) | [run 8](../../results/compact_fork_pair_run8_20261226.json) |
| [Ridge bisector](../../scripts/check_compact_hub_ridge.py) | [4](../../results/compact_hub_ridge4_20261226.json) | [run 4](../../results/compact_hub_ridge_run4_20261226.json) |
| [Polygon constants and lengths](../../scripts/check_compact_tip_lengths.py) | [2](../../results/compact_tip_lengths2_20261226.json) | [run 2](../../results/compact_tip_lengths_run2_20261226.json) |
| [Displacement at a ridge vertex](../../scripts/check_compact_vertex_ridge.py) | [2](../../results/compact_vertex_ridge2_20261226.json) | [run 2](../../results/compact_vertex_ridge_run2_20261226.json) |
| [Order-nine alternative](../../scripts/check_compact_order_nine_branch.py) | [1](../../results/compact_order_nine_branch1_20261226.json) | [run 1](../../results/compact_order_nine_branch_run1_20261226.json) |
| [Two \(E_8\) ends and exact prices](../../scripts/check_compact_pair_deficit.py) | [2](../../results/compact_pair_deficit2_20261226.json) | [run 2](../../results/compact_pair_deficit_run2_20261226.json) |
| [Mixed diameter pair](../../scripts/check_compact_mixed_overlap.py) | [2](../../results/compact_mixed_overlap2_20261226.json) | [run 2](../../results/compact_mixed_overlap_run2_20261226.json) |
| [Perpendicular continuations](../../scripts/check_compact_e6_corners.py) | [1](../../results/compact_e6_corners1_20261226.json) | [run 1](../../results/compact_e6_corners_run1_20261226.json) |
| [Cube displacement and attached walls](../../scripts/check_compact_e6_attachments.py) | [3](../../results/compact_e6_attachments3_20261226.json) | [run 3](../../results/compact_e6_attachments_run3_20261226.json) |
| [Two \(D_9\) ends and triangular ridge](../../scripts/check_compact_d9_circuits.py) | [2](../../results/compact_d9_circuits2_20261226.json) | [run 2](../../results/compact_d9_circuits_run2_20261226.json) |

For a replay, invoke one worker at a time from the repository root
with fresh ledger and output names. For example

~~~sh
python3 -B scripts/run_bounded_scientific_5gb_20261122.py --parent-lock \
  --ledger results/compact_hub_ridge_replay_run.json -- \
  scripts/check_compact_hub_ridge.py --out results/compact_hub_ridge_replay.json
~~~

Earlier exploratory records are preserved. In particular the
order-ten disjoint-hub calculation in the exploratory ridge runs
had unresolved intervals. The bisector proof covers just orders
11 and 12. The later maximizing-vertex proof covers 10 separately.
The fork half-time exclusion in the third arithmetic record refers
specifically to an attachment at a short leaf. The first attached-wall
check left an unresolved high-order interval. The final version
separates orders through 40 and covers the entire remaining tail.
The first pair-deficit record used the wrong second tip of a shared
\(E_6\). The corrected proof and second pair and mixed records use
tips 2 and 6.
