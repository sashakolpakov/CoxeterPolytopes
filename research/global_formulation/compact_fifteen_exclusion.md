# Excluding fifteen facets in compact dimension nine

**Research result, conditional on the project’s geometric inputs.**
A compact hyperbolic Coxeter nine-polytope cannot have exactly fifteen
facets under the marked-vertex coverage, facet-incidence estimates and
section classifications cited below. With the earlier exclusions through
fourteen facets, the remaining nine-dimensional problem starts at
sixteen facets. The bound on the dimension itself remains open.

Assume a fifteen-facet chamber exists. Choose the strict interior centre
near a diameter endpoint and a farthest vertex supplied by the
[geometric lift and 29-type comparison](compact_nine_strict.md).
This gives a marked vertex of type \(E_8+A_1\) or \(D_9\); the
assertion is only about the chosen vertex. Use the same original facet
at every corner where it occurs. The following alternatives exhaust
this chamber.

| Actual configuration | Reduction | Final exact exclusion |
|---|---|---|
| Any \(E_8\) edge | Eight retaining facets and two endwalls leave five exterior facets. Spherical links and the common edge length force all five to close edges. The eleven-facet seven-dimensional classification restricts the long tip to one shared finite label-five wall or two dotted openings. | The shared finite, shared dotted, and distinct dotted cases give 60, 3 and 0 possible partitions. The common edge length and common Gram products exclude all of them. [Proof](compact_e8_five_closers.md) · [Five-facet calculation](compact_e8_five_fifteen.md) · [Result](../../results/compact_e8_five_fifteen_20261225.json) |
| Marked \(D_9\), finite second opening | The seven retained \(D_7\) facets cut out a quadrilateral with four exterior facets. An order \(m\ge6\) forces an \(E_8\) edge in the eleven-facet seven-section. At \(m=4,5\) the seven-section has exactly twelve facets and contains a \(D_6\) edge of prescribed length. | At either length the four available exterior facets cannot close all twelve endpoint directions. [Large orders](compact_d7_finite_return.md) · [Orders four and five](compact_d6_fixed_ends.md) · [Result](../../results/compact_d6_fixed_ends_20261225.json) |
| Marked \(D_9\), dotted second opening | Releasing one of the seven \(D_7\) walls at any of the four corners gives 28 edges whose other endpoints must be supplied by the four exterior facets. The marked return is perpendicular to \(n_1\), and the four spherical links leave three possibilities for its remaining bonds. | The attached return and the two perpendicular returns give 75, 117 and 90 partitions. Every partition lacks a necessary closing facet with admissible metric data. [Coverage](compact_d7_dotted_corner_owners.md) · [Metric test](compact_d7_dotted_corner_metrics.md) · [Attached](../../results/compact_d7_dotted_metric_attached_2_20261225.json) · [Perpendicular, end label two](../../results/compact_d7_dotted_metric_pure_2_20261225.json) · [Perpendicular, end label three](../../results/compact_d7_dotted_metric_pure_3_20261225.json) |

The polygon count in both \(D_9\) rows follows directly at fifteen
facets. Write \(s\ge4\) for its sides and \(k\) for the facets missing
it. By simplicity \(15=7+s+k\). The [two-wall
test](compact_d7_exterior_pair_gap.md) gives \(k\ge3\).
By the [two-foot argument](compact_d7_three_exterior.md), \(k=3\)
would require a quadrilateral and hence only fourteen facets. Thus
\(s=k=4\). The [marked opening ledger](compact_d9_opening_rows.md)
and the [fifteen-facet incidence bounds](compact_angular_fifteen.md)
supply the remaining original-wall hypotheses. The earlier
[exclusion through fourteen facets](compact_angular_fourteen.md)
is needed for the lower bound of sixteen on all chamber facet counts.

## The determinant enforcing a common wall

For any of the nine-wall spherical corner frames \(R\), let
\(C_R=G_R^{-1}\), \(a=-G_{R,u}\) and \(b=-G_{R,v}\) for two
original walls outside that corner. Both residual components point in
the same timelike direction. Consequently
\[
 g_{uv}=a^\mathsf TC_R b-
     \sqrt{(a^\mathsf TC_R a-1)(b^\mathsf TC_R b-1)}.
\]
The value must agree with the label on that physical wall pair
wherever the pair occurs. In particular one can take \(v\) to be the
omitted endwall at each corner and compare the computed product to
its assigned Coxeter label. On the saved dotted runs the one-wall tests
already leave at least one required pattern without a candidate in
each partition. No search cap was reached. The unrestricted
high labels, dotted distances and unused facets are treated by the
coverage arguments cited in the table.

The local-determinant approach and the classification of the
seven-section come from two different parts of Felikson and Tumarkin’s
work. Their eleven-facet classification is applied only to dimension
seven. [Local determinants, Propositions 1.1–1.3](https://arxiv.org/pdf/math/0510238#page=3)
· [Theorem 3 and Figure 7](https://arxiv.org/pdf/math/0510238#page=26)
· [Few-dotted-pair counts, Lemmas 3.6–3.7](https://arxiv.org/pdf/0906.4111#page=12)

The [combined result checker](../../scripts/check_compact_fifteen_exclusion.py)
checks the source bindings and terminal branch coverage of the saved
calculations. The geometric lift and the earlier reductions are separate
premises. This is an exclusion by exact local calculations on a fixed
facet count. The registered dimension-nine SDP still has its previously
verified feasible point.
