# Global Coxeter LP/SDP research

The [current LP manuscript, §3](../../arxiv/linear_programming_dimension_bounds/main.pdf#page=4)
uses [simultaneous projections at a vertex of maximum height](section_results.md)
for the sharp bound of 21. The [symmetric LP](../../arxiv/linear_programming_dimension_bounds/main.pdf#page=53)
uses the same weights on both sides. Independent author review is pending.
Earlier incidence models below use the
[3 December source](https://github.com/sashakolpakov/CoxeterPolytopes/blob/4bf50d7630336a1908c29257bb24455668eb835b/arxiv/linear_programming_dimension_bounds/main.tex).
To reproduce a historical run that reads the article by path, use its
recorded checkout and verify the source digest before replay.

This is the global necessary-data relaxation for a hypothetical finite-volume
Coxeter polytope. The [mathematical specification](../../notes/lp/global_formulation.md)
contains the actual-polytope lift; the [source notes](../../notes/lp/global_sources.md)
record the literature and hypotheses. The accepted 57/17/15 bounds are unchanged.
Independent geometric review remains pending for the research formulation.

The scaled dimension-ten LP is exactly infeasible. The working geometric
proof excludes a compact ten-polytope by choosing one interior centre
near a diameter endpoint in each hypothetical chamber. The earlier
\(19/20\) estimate for every interior centre gives
\(\cosh\Delta\ge219/10\), guaranteeing a choice with \(E>9979/10000\).
For that centre and one fixed farthest vertex the comparisons cover
all 30 remaining types and force \(E\ge1\). Finite distance gives
\(E<1\). An independent expansion of the scaled rows gives \(0\ge1\).
The inherited rank and radius estimates and the geometric rules in the
19 archived checker versions still await independent author review.
[Review of the argument](compact_ten_height_review.md) · [Geometric cases](compact_height_certificates.md#dimension-ten) · [Exact arithmetic check](../../results/compact_ten_height_source_review_20261225.json)

### Repeating the energy-one argument in dimension nine

**Compact dimension nine is open.** As of 27 December the
[ledger](../../results/compact_nine_coverage_ledger_20261226.json) covers
29 of 31 types under the inherited assumptions. For a quick route through
the proof, read the [three rank inequalities](compact_nine_energy_attempt.md#the-three-rank-rows),
the [choice of diameter endpoints](compact_diameter_pair.md) and the
[two outstanding cases](compact_nine_pure_results.md#what-the-proof-needs).
The rank pattern \((0,2,7)\) has all 24 types covered. The other two
patterns each lack one type.

| Where help is needed | Current geometry | Next proof step |
|---|---|---|
| **Priority** · \(D_9\), ranks \((0,0,9)\) | The [order-four proof](compact_nine_prism_results.md#the-complete-cover) closes the last finite second opening. Each new wall is disjoint from its released wall and perpendicular to all retained walls. The two new walls are perpendicular to each other. | Use the [one-parameter formulas](compact_d9_pure_slices.md) to couple the other seven directions for every \(\sqrt{79/60}\le g_2<2\), where \(g_2=-W_2\cdot n_2\). Keep one original centre and check every chamber wall for any auxiliary point. |
| \(E_8+A_1\), ranks \((0,1,8)\) | The [singleton and long-tip estimates](compact_nine_prism_results.md#the-other-endpoint-type) give \(\tanh K>2/25\) for the singleton edge. The finite long-tip order is at most 99. Disjoint openings remain possible. | Combine the [two ends of the singleton edge](compact_nine_common_edge.md) and all three tips before averaging, including the disjoint long opening. |

For a diameter \(\Delta\), let \(E=\tanh^2\Delta\) and \(D=1-E\).
The comparison needed in each case is \(E\ge1\). Alternatively a joint
argument could bound the sum of both types' integrated deficits by zero.
The [earlier regional tests](compact_nine_energy_results.md) and
[follow-up solve](compact_nine_remaining_results.md) precede the
[order-four audit](../../results/compact_nine_prism_results_20261227.json).
The audit reconciles the recorded runs. Independent author review of
the geometry and implementation is pending.

#### How to test a proposed improvement

The [current model](compact_nine_pure_openings.md) keeps both orientations
of the same diameter. Exact reduction leaves 1,778 variables and 27,188
cones. SDPA stopped at iteration 39. The [original-coordinate check](../../results/compact_distance_20261223/n9/pureOpenings1sdp/literal1/result.json)
rejects that point. **The full SDP remains undecided.**

For the linear test, inspect the [limit assignment](../../results/compact_distance_20261223/n9/pureOpenings1sdp/linearInterval1/limit.json)
at \(D=0\) and the [maximizer](../../results/compact_distance_20261223/n9/pureOpenings1sdp/linear1/witness.json)
at \(2/375\). Both put all mass on \(D_9\). Give the maximizer weight
\(375D/2\), give the limit the remaining weight and reset \(t=1/D\).
The [interval check](../../results/compact_distance_20261223/n9/pureOpenings1sdp/linearInterval1/result.json)
and [proof](compact_nine_pure_results.md#the-entire-strict-interval)
cover every \(0<D<2/375\) for all equations, scalar rows, matrix diagonals
and both radius matrices. This rules out reweighting these linear rows,
lowering the positive deficit ceiling or adding only rows that vanish
at unit \(D_9\) mass. Other off-diagonal conditions remain available.

A proposed geometric comparison should apply to every chamber in its
stated domain. Test its effect on this family and identify any surviving
interval. Separating these assignments alone cannot exclude a chamber.
For a changed model follow the [constraint workflow](CONSTRAINT_WORKFLOW.md)
through exact replay, conditioning and solver preflight. The
[reproduction guide](../../repro/lp_dimension_bounds/README.md#scope-of-the-december-research-files)
identifies the published models and witnesses. The research history below
also cites local files by their original paths. Many older checkpoints
and verification logs are absent from Git. The [bulk data manifest](../../repro/PUBLIC_DATA.md)
describes a separate release that has yet to be uploaded.

### Circuit tests at the two diameter endpoints in dimension nine

Under the cited geometric reductions every hypothetical compact
nine-polytope satisfies **\(D=\operatorname{sech}^2\Delta<2/375\)**.
The [two \(E_8\) frames](compact_pair_deficit.md) and
[mixed endpoints](compact_mixed_overlap.md) give this bound when
either end is exceptional. For [two \(D_9\) frames](compact_d9_overlap.md)
the remaining common-wall cases have 5,904 identifications.
The [two-frame calculation](compact_common_frames.md) excludes 5,893
and the [refined comparisons](compact_common_frames_refined.md) exclude
the last eleven. See the [proof and exact records](compact_circuit_pair_results.md).
Independent author review remains open.

The [simultaneous wall comparisons](compact_tip_circuits.md) exclude
both saved pure \(E_8+A_1\) assignments of the 132,991-cone model,
including its exact maximizer. The new long-tip inequality has the
same negative slack on their entire segment. The original optimum
is unchanged. The [circuit proof map and replay records](compact_circuit_review.md)
identify the surviving cases and the inherited inputs.

* At a \(D_9\) end, the [two fork leaves](compact_fork_pair.md)
  and the [hub](compact_high_second_hub.md) rule out every attachment
  of the second entering wall to either short leaf, including disjoint
  openings. The [first two entering walls](compact_second_pair.md) meet
  at \(\pi/2\) or \(\pi/3\). A [finite second opening](compact_hub_ridge.md)
  must attach at the long tip. The
  [maximizing ridge vertex](compact_vertex_ridge.md) reduces the
  orders to \(4,5,7,8,9\). The last requires a
  [triangle of angles \(\pi/2,\pi/3,\pi/9\)](compact_order_nine_branch.md)
  and a [restricted seven-wall link](compact_exceptional_h4_corner.md).
* At an \(E_8+A_1\) end the [complete polygon retained by \(E_7\)](compact_e7_side_packing.md)
  would be a quadrilateral if \(X_4\le.8,\ X_9\le.11\).
  Following two further edges into the retained \(E_6\) three-face
  excludes both the [cube](compact_e6_cube_exclusion.md) and the
  [attached-wall alternatives](compact_e6_attachments.md). Hence
  \(X_4>.8\) or \(X_9>.11\). The
  [two-end edge comparison](compact_tip_lengths.md) gives \(\tanh K>.077\)
  for the singleton, and \(\sinh L<330\) on all eighteen incident
  edges for every combination of endpoint types.

These are necessary conditions under the cited reductions. Compact
dimension nine and independent author review remain open.

### The SDP at fixed compact dimension nine

The [133,002-cone extension](compact_circuit_pair_results.md#the-model-actually-sent-to-sdpa)
has exact maximum deficit
\((1-m)(2/375)+m(10000/1212201)\) at every fixed \(D_9\) mass
\(m\in[0,1]\). The [pure endpoint assignments](compact_circuit_pair_results.md#exact-endpoint-assignments)
attain both ends of this line. The new common-wall bound for actual
pairs excludes the whole line. **Every \(0<D\le2/375\) and every \(0\le m\le1\)
remain feasible with \(t=1/D\)** by [exact interpolation](compact_circuit_interpolation.md).
The [mixed example](../../results/compact9_circuit_interpolation1_20261226.json)
has \(D=1/1000,\ m=1/2,\ t=1000\). These are necessary endpoint data only.

A further [wall-scale comparison](compact_wall_scale_difference.md) excludes
**the entire saved interpolation family** under the marked endpoint
reductions. Write \(A\) for the integral of the wall scale minus
\(\operatorname{sech}L\) and \(V\) for the integral of the squared
transverse norm on the same edge. At the \(E_8\) long tip and the
second \(D_9\) edge, respectively, the required combined slack is
\[
 S=\tfrac54 A_{E8,4}-V_{E8,4}+A_{D9,1}-V_{D9,1}\ge0 .
\]
The [exact maximum over the five saved anchors](../../results/compact9_wall_scale_difference_20261226.json)
is approximately \(-0.0106691\), attained at the pure \(D_9\) cap.
Thus \(S<-1/100\) throughout their convex hull, even after replacing
the radius. This comparison awaits independent author review.
[Recorded command](../../results/compact9_wall_scale_difference_run_20261226.json)

The [133,012-cone child](compact_wall_scale_results.md) adds ten
wall-scale inequalities. **The exact maximum at fixed mass with free
radius and the family with \(t=1/D\) both survive.** A linear change
to just eight mean scales repairs the five anchors. Two further
[hand-derived comparisons](compact_wall_scale_results.md#what-survives-a-change-in-the-mean-scales)
exclude the repaired hull independently of all mean scales and the
radius under the cited geometric assumptions. Those comparisons
are outside the frozen models and await verification and review.

The [larger joint-moment model](compact_circuit_pair_results.md#joint-moments-in-the-larger-model)
remains undecided. Its last pure \(E_8+A_1\) candidate violates
258 of its original scalar inequalities in exact arithmetic. The
[three recovery checkpoints](../../results/compact9_wall_scale_checkpoints_20261226.json)
also violate the additional wall-scale comparison on **all eight**
\(E_8\) axes. The first two runs saved identical candidate arrays.
The latest gives \(S\approx-0.185945\). On the shared coordinates,
even the convex hull of all three candidates together with the five
interpolation anchors has \(S<-1/100\). Repairing only the omitted
joint moments cannot restore this geometric inequality.
[Checkpoint reconstruction](../../scripts/check_compact_wall_scale_checkpoints.py) ·
[Recorded command](../../results/compact9_wall_scale_checkpoints_run_20261226.json)

The separate [237,303-cone joint child](compact_joint_wall_scale_model.md)
adds the same ten rows to the 237,293-cone parent. The
[pure exceptional refit](../../results/compact_distance_20261223/n9/jointWallScale1sdp/pureE8Refit1/result.json)
passes those ten rows and fails 267 inherited scalar inequalities.
The [audit of the joint refit](compact_wall_scale_results.md#audit-of-the-joint-refit)
also distinguishes the first two diameter moments from the inverse
moments supplied by the older interval completion. Feasibility is open.

The 132,991-cone model has exact maximum diameter deficit \(D=10000/1212201\). The inherited Jung row supplies the upper certificate. A pure \(E_8+A_1\) rational point attains it on the original SDP. The same point passes all 64 adjacent-edge comparisons and five paired-singleton comparisons, and its eight mean speeds and 28 distinct-pair products have a common probability distribution on the 256 corners of the speed box. Its full moment vector violates the later long-tip comparison above. [Exact LP upper certificate](../../results/compact_distance_20261223/n9/axisBudget1sdp/globalDeficitDiagonals1/global/original_check.json) · [Attaining point and double original-input check](../../results/compact_distance_20261223/n9/axisBudget1sdp/pureE8Cap1/result.json) · [Additional tests on the same maximizer](../../results/compact_axis_budget_e8_cap_20261226.json)

The 132,991-cone model couples the long, middle and short \(E_8\) tip replacements to the singleton edge, constrains the complete tilted second-edge spectrum in \(D_9\), and bounds each of the seventeen directional transverse squares using the contacts of the same closing wall. The earlier pure \(E_8+A_1\) assignment violates both the long- and short-tip bounds and all eight \(E_8\) directional rows. A new pure \(E_8+A_1\) assignment passes all **132,991 original cones and 12,375 equations**. Its positive squared reciprocal-diameter moment is \(2051689652293088395168947646107991/250638062763534649326699263121424384\). Thus these simultaneous interactions exclude the former endpoint data and still permit positive diameter deficit. [Neighbouring vertex links](compact_e8_tip_residual_ratio.md) · [Directional inequalities and geometric controls](compact_axis_residual_budget.md) · [Exact prices on the two former points](../../results/compact_axis_residual_budget_20261226.json) · [Reoptimized rational point and original-input check](../../results/compact_distance_20261223/n9/axisBudget1sdp/pureE8Fit1/result.json)

The freely varying model with all 392 conditional interval matrices has an exactly feasible pure \(E_8+A_1\) assignment. All 2,400 angular entries for the other endpoint types and both shared-wall label masses are zero. The point has strictly positive reciprocal-diameter moment and passes the 12,375 original equations and 132,967 original cones, including all 392 zero matrices. This isolates the all-\(E_8+A_1\) endpoint case as an obstruction to any exclusion using further restrictions that vanish with the \(D_9\) mass. [Registered model](../../results/compact_distance_20261223/n9/conditionalBox1sdp/result.json) · [Pure-endpoint construction](compact_pure_e8_section.md) · [Exact feasibility and replay](../../results/compact_distance_20261223/n9/conditionalBox1sdp/pureE8Section1/result.json)

The rational point for the shared-wall model violates 85 fourth-moment interval tests on the conditional edge laws. For instance, write \(w_i=\tanh(L_i/2)\) and use one-based edge numbering. On the class where the two pure opposite walls at edges one and three meet at a right angle, \((w_1-0.414218)(0.485331-w_1)(2w_3-1)^2\) is nonnegative. Dividing it by \((1+w_1^2)^2(1+w_3^2)^2\) lets the original 25 moments evaluate its integral exactly. The proposed assignment gives a negative rational number. The complete test includes every angular class, both interval factors and the two shared-wall contributions where their lengths are known. [Definitions and uniform lift](compact_conditional_edge_pair_intervals.md) · [All 392 exact tests and separating rows](../../results/compact_conditional_edge_pair_intervals_20261226.json)

When a single wall closes the second and third edges at a marked \(D_9\) endpoint, its Coxeter label determines both lengths. The compulsory contribution to the third-edge squared-speed moment excludes the previous 132,507-cone witness for every assignment of the missing moments. Restoring the same label masses to all 33 matrices that measure this event and freely reoptimizing gives another rational point, with \(\operatorname{sech}^2\Delta\) represented by \(48616176807772145/18446744073709551616\). It passes all 12,375 original equations, all 132,575 cones and two additional joint tests on three edge lengths. The existence of a compact nine-dimensional chamber remains open. [Certificate excluding the previous point](../../results/compact_distance_20261223/n9/contactJung1sdp/fixedScalarFibre1/original_check.json) · [Shared-wall lift](compact_shared_wall_projection.md) · [New point verification](../../results/compact_distance_20261223/n9/sharedWallProjection1sdp/angleRepair1/result.json) · [Three-edge moment checks](../../results/compact_shared_three_edge_cliques_20261226.json)

The complete projection onto the scalar variables and the finite-radius variable is exactly feasible for the selected Gram tests. A mixed-endpoint rational point with \(1-\sum E_T=25162934853309159/9223372036854775808\) passes all 132,507 original cones. A single \(E_8\) edge inequality excludes the segment joining the earlier scalar extremizers. The larger 237,293-cone model also measures joint coordinates outside this projection. [Uniform projection and covered submatrices](compact_scalar_gram_projection.md) · [Exact mixed point and replay](../../results/compact_distance_20261223/n9/scalarGramProjection1sdp/coneDistanceCheck1/result.json) · [Original scalar segment obstruction](../../results/compact_strict_scalar_gram_20261226.json) · [Full-model two-sided recovery](../../results/compact_distance_20261223/n9/contactJung1sdp/pairedRecovery1/result.json)

Across the three possible combinations of diameter endpoints, each chamber supplies two distinct pairs of disjoint facets. If \(d_p,d_q\) are the distances in the two pairs and \(r=\operatorname{sech}\Delta\), then \(\tanh d_p\tanh d_q\ge r/2\). The four feet used for this comparison belong to the original chamber. For two \(E_8+A_1\) endpoints the distances are the actual singleton-edge lengths. For \(D_9\) they are the perpendicular distances between the first two disjoint walls. A separate argument with the supporting vertices of the smallest enclosing ball yields \(\cosh\Delta>1101/100\) under the inherited all-center reductions. [Two-pair proof and controls](compact_two_dotted_pairs.md) · [Coincidence cases](compact_two_endpoint_pairs_review.md) · [Original-coordinate rows](compact_double_singleton.md) · [Ten-contact bound](compact_jung_contact_gap.md) · [Ten-contact arithmetic](../../results/compact_jung_contact_gap_20261226.json)

Two registered inequalities separate every convex mixture of the 50 archived assignments. One acts on the second \(D_9\) edge and the other on an \(E_8\) edge. Reoptimizing the scalar component and flow constraints gives the exact positive maximum \(570371657/68719476736\) for \(1-\sum E_T\). The new optimizer has only \(E_8+A_1\) endpoints. Eighteen of the 128 comparisons between pairs of edge directions fail at this optimizer. This identifies an obstruction among edges of the surviving frame that persists when the \(D_9\) mass is zero. [Convex-hull certificate](../../results/compact_edge_archive_hull_20261226.json) · [Exact scalar primal and dual](../../results/compact_distance_20261223/n9/edgeDominance1lp/soplex/original_check.json) · [Mixed edge comparisons](compact_mixed_axial_dominance.md) · [Exact evaluations](../../results/compact_mixed_axial_lp_20261226.json)

A geometric comparison across a seven-dimensional ridge and three triangular two-faces bounds the second finite bond at any marked \(D_9\) endpoint by \(m\le95\). The estimate uses the inherited seven-dimensional radius bound. Using the diameter comparison alone gives \(m\le1599\). Both bounds include the long-tip and fork attachments and allow arbitrary facet counts. [Derivation](compact_d9_second_order_cutoff.md) · [Exact cutoff check](../../results/compact_d9_second_order_cutoff_20261226.json)

The latest edge comparison acts on the original endpoint data. For a diameter endpoint and its neighbor on an edge of length \(L\), let \(x\) be the scaled diameter projection on the unit edge direction and \(w=\tanh(L/2)\). Diametrality implies \(w\le x\) at every occurrence. In the previous feasible point the means pass this test, but on the second \(D_9\) edge the measured times force \(\mathbb E[w^2]>0.5988\), while \(\mathbb E[x^2]<0.5939\). No choice of joint distribution can repair these two marginals. A direct linear inequality using only existing coordinates also separates them. The fixed-nine registration includes 126 edge comparisons and 1,092 simultaneous face identities. All 50 individually checked archive assignments fail at least one edge comparison. On the finite opening where the second wall closes only its own edge, the conditional axial mean also lies below the geometrically allowed half-edge time. [Edge inequality](compact_edge_axial_rows.md) · [Exact prices](../../results/compact_d9_edge_axial_dominance_20261226.json) · [Conditional opening](compact_d9_finite_unshared_axis.md) · [Registration](../../results/compact_distance_20261223/n9/edgeDominance1sdp/registration/result.json)

At a \(D_9\) diameter endpoint every four numbered facets at the transverse maximizing vertex must meet simultaneous restrictions on their six mutual Gram products and four distances from the endpoint. In the archived time-dependent family the four orthogonal facets numbered 0, 2, 4 and 5 have the same positive height. Every time allowed by the radius comparison puts these heights in the range excluded by the four-wall computation. Independently, two perpendicular tangent directions at the endpoint cannot use more than the full squared projection of a single unit edge direction. The old assignments use approximately 1.187680 of that unit budget. A different rational assignment with unequal wall heights and a perpendicular residual passes all 237,056 cones in the resulting model. [Four-wall calculation](compact_quartet_row_lift.md) · [Common tangent comparison](compact_endpoint_bessel.md) · [Exact primal replay](../../results/compact_isotropic_endpoint_primal_20261226.json)

The same 52 axial directions also supply true squared projections onto all 511 nonempty wall subsets at each endpoint. They pass 53,144 comparisons with the prescribed tube radius. Their moments violate the physical interval for the second edge, and the first, second and fourth moments of the seventh edge violate its sharp fourth-moment lower bound. Both tests are independent of the particular atomic representation of the supplied moments. [Atomwise projection replay](../../results/compact_isotropic_face_atoms_20261226.json) · [Second-edge localizer](../../results/compact_bessel_support_20261226.json) · [Fourth-moment proof and intervals](compact_axial_fourth_envelope.md) · [Exact seventh-edge separation](../../results/compact_axial_envelope_rows_20261226.json)

Compatibility between a \(D_6\) closing wall and the three singleton closing walls improves the bound to \(\sinh^2 R<302\) for a transverse maximizing vertex of type \(D_6+3A_1\). If the three singleton edges use little energy, their closing walls must form a directed three-cycle. Its heights are fixed, which eliminates 23 of the 43 shared-wall candidates on \(D_6\). At 302 the bounds for both alternatives exceed the squared norm of the same tangent vector. The three-cycle estimate stops at 301. The \(B_6+3A_1\) and \(E_6+3A_1\) calculations give \(\sinh^2 R<90\). [Joint comparison](compact_d6_singleton_cycle_coupling.md) · [Rechecked boundary](../../results/compact_d6_singleton_cycle_boundary_20261226.json) · [Other rank-six components](compact_close_line_rank_six_types.md)

The registered dimension-nine model encodes the 302 bound in all three endpoint cells and every one of the 30,240 wall numberings. It retains all 26 original feature coordinates. At its original marked distance the changed-energy point violates a labelled inequality, and even the first smaller-distance assignment violates the 302 bound. Two rational points, at \(\sinh^2 R=4000023/20002\) and \(210607/180018\), satisfy all 16,151 equations and 233,896 cones. The smaller-radius point also satisfies all 272,160 supplementary \(B_6\) and \(E_6\) inequalities. Its marked diagram is \(D_6+3A_1\); \(\cosh\Delta=10000\) and \(\sinh^2 R\approx1.170\). A dimension-nine exclusion and a compact example both remain open. [All-numbering construction](compact_all_label_radius.md) · [Stronger model](compact_tight_all_label_radius.md) · [Small-radius point](../../results/compact_distance_20261223/n9/tightAllLabelRadius1sdp/smallRadius1/result.json) · [Supplementary row checks](../../results/compact_rank_six_radius_prices_20261226.json)

At \(\sinh^2 R\ge90\), further simultaneous tests exclude the high-singleton-energy case and the case with a single directed contact. In the three-cycle case, 16 native shared-wall candidates remain. Even the assignment with no shared entering wall on any adjacent pair of \(D_6\) edges passes this particular component-energy estimate at 300. The complete 302 bound continues to use the two-case certificate above. [Full native contact and edge profiles](compact_d6_three_owner_profiles.md) · [Branch margins and weakest assignments](../../results/compact_d6_three_owner_profiles_20261226.json)

The six \(D_6\) edge comparisons and three singleton comparisons impose a bound on the radius of a marked vertex from the diameter line. At radius \(R\), a single tangent vector of squared norm \(1+1/\sinh^2 R\) must meet all nine comparisons. For \(\sinh^2 R\ge589\) the \(D_6\) component would cost at least \(.5773501\) and the singleton component more than \(.4243489\). Their sum exceeds the available norm. The bound applies to every numbering of a \(D_6+3A_1\) transverse maximum and arbitrary facet count. [Radius proof](compact_d6_singleton_radius.md) · [Exact energy comparison](../../results/compact_d6_singleton_radius_20261226.json) · [Source review](compact_d6_singleton_radius_review.md)

The intermediate models successively exclude the earlier singleton orientation, its nearly equal-coordinate repair, and all singleton orientations at fixed central \(D_6\) data. Changing the \(D_6\) energy gives an exact point on the model with 194,584 cones. The radius calculation also excludes that point at its original marked distance. [Cross-component constraint](compact_cross_component_collar.md) · [Nearly equal singleton coordinates](compact_balanced_singleton_collar.md) · [Full orientation family](compact_singleton_rotation_sphere.md) · [Changed-energy point](../../results/compact_distance_20261223/n9/singletonRotationSphere1sdp/changedEnergy1/result.json)

For the explicit thirteen-wall chamber the originally proposed line fails the lower bound on two \(D_6\) edges. Further closing-wall comparisons through all ten vertices of its compact three-face exclude additional lines. A finite catalogue covers the possible walls through height \(8/5\); different rational lines pass the tested comparisons in each of the two surviving alternatives. These are tests of the partial chamber. [Two incompatible edge caps](compact_positive_face_d6_closure.md) · [Full wall catalogue in the height range](compact_three_face_low_wall_catalogue.md) · [Order-eight tip present](../../results/compact_three_face_wall_catalogue_low_20261226.json) · [Order-eight tip absent](../../results/compact_three_face_wall_catalogue_high_20261226.json)

All nine first edges at either selected diameter endpoint have uniformly bounded length. In the \(D_9\) case each satisfies \(\sinh L<16384\). For \(E_8+A_1\) the bounds are 5408 on the component and 10 on the singleton. In particular the dotted mirror distances at these two vertices cannot escape to infinity. The chamber diameter may exceed all these edge lengths. [Full proof](compact_both_endpoint_length_bounds.md) · [Exact directional comparisons](../../results/compact_d9_all_axis_neighborhoods_20261226.json)

The earlier fixed-nine model with 52,634 variables, 16,148 equations and 194,524 cone constraints has an exact rational feasible point. Nine inequalities use the actual closing walls of three edges. Another 126 use the fact that four common orthogonal facets must occupy four independent nodes in each diameter-endpoint diagram. One rational quadratic form on the 19 possible supports excludes the entire convex hull of three earlier points. Six further inequalities exclude a whole family obtained by rotating one earlier marked frame. That model also uses three simultaneous-neighbour inequalities and the 18 endpoint length bounds. [Shared-facet proof](compact_common_face_covariance.md) · [Full rotation comparison](compact_full_rotation_neighborhood.md) · [Joint three-edge and endpoint constraints](compact_unified_endpoint_time.md) · [Original-coordinate feasibility check](../../results/compact_distance_20261223/n9/unifiedEndpointTimes1sdp/centralO3Interior1/result.json)

At a vertex farthest from any complete geodesic, at most three isolated edge directions can have closing walls perpendicular to their edges. The proof covers arbitrary lengths, arbitrary remaining spherical components and any facet count. Its independent replay checks all 1,618 ordered length boxes and 507 rational matrix certificates for the four-axis cover. The last box forces three equal long edges, one short edge and a further comparison point in their orthogonal complement. [Four-edge theorem](compact_at_most_three_pure_axes.md) · [Complete verification-only replay](../../results/compact_four_pure_axis_cover_20261226.json)

The rational point in the model above has marked spherical type \(D_6+3A_1\). This diagram has only three isolated directions. A separate thirteen-mirror configuration in \(\mathbb H^9\) closes all three perpendicular singleton edges and bounds their entire three-dimensional face. That face has ten vertices. One geodesic puts all nine other vertices strictly closer to it than the marked vertex. The other six edge directions, those of \(D_6\), remain unbounded in this arrangement, and the two points defining its geodesic are interior points. Thus these three closures and their whole face can satisfy the common-line test simultaneously. [Explicit mirrors and comparison points](compact_positive_singleton_face_line.md) · [Exact ten-vertex check](../../results/compact_positive_singleton_face_line_20261226.json)

At either selected diameter endpoint, at most one finite Coxeter order between an edge's released wall and its entering wall can reach 16,000. Two such edges would force the same remote endpoint direction close to both of their ridge directions. Their mutual Gram products and the finite list of remaining wall contacts exclude that possibility. [Cutoff proof](compact_sixteen_thousand_order.md) · [Exact verification](../../results/compact_sixteen_thousand_order_20261226.json)

For an individual released order of at least 16,000, the direction to its compulsory ridge gives 18 simultaneous height intervals on the remote endpoint. The first-wall profile test leaves 60 of 138 candidate profiles at \(D_9\) and 270 of 287 at \(E_8+A_1\). The additional simultaneous ridge and incidence comparisons leave 45 assignments of the retained orders at \(D_9\) and 153 at \(E_8+A_1\). These counts concern the exceptional wall; each of its released orders may still range over an infinite set. [Single-ridge comparison](compact_single_ridge_profiles.md) · [Retained-order bounds](compact_single_ridge_retained_labels.md) · [Verified remaining assignments](../../results/compact_single_ridge_retained_labels_20261226.json)

Six compulsory vertices now give a certificate against every possible diameter line at one marked \(D_6+3A_1\) vertex. For their tangent-space Klein vectors \(x_j\), rational weights give \(A=\sum\lambda_jx_jx_j^\top\preceq I\) and \(b=\sum\lambda_j x_j\). A transverse maximum would require \(\operatorname{tr}A-1-b^\top(I+A)^{-1}b\le0\). Verified outward bounds put that difference above \(0.033\). The six finite vertices persist under every compatible completion retaining their supporting mirrors. This excludes that fifteen-wall arrangement at the transverse maximum, independently of all endpoint moment choices. [Local SDP and certificate](compact_fifteen_wall_sdp.md) · [Common-line proof](compact_stencil_actual_line.md) · [Verified weights and pivots](../../results/compact_stencil_actual_line_20261226.json)

The model using actual neighbours of one vertex farthest from the diameter line has an exact rational point on all 16,148 equations and 194,362 cone constraints (52,634 variables). The two diameter endpoints and the line are fixed through every comparison. An entering wall and the eight retained walls must form a spherical link at the other end of the edge. This cuts the earlier shared-wall point with slack \(-11/36\). At the three orthogonal singleton directions of a \(D_6+3A_1\) link at least one edge must have \(\sinh L\ge1/2\). The corresponding inequality cuts a later point with slack \(-125633/900000\). Redistributing the marked tangent vectors gives the full feasible point. [Adjacent-link proof](compact_transverse_neighbour_cut.md) · [Three-neighbour proof](compact_transverse_singleton_triple.md) · [Registration and old slacks](../../results/compact_distance_20261223/n9/threeSingletons1sdp/result.json) · [Exact replay](../../results/compact_distance_20261223/n9/threeSingletons1sdp/balanced2/result.json)

At any compact vertex, an edge with \(\tanh L<21/100\) is the unique edge shorter than that threshold. Its closing wall forces \(\sinh L\sinh L_j\ge1/2\) on every other incident edge. At the transverse maximum the other eight directions must also satisfy the comparisons toward the two ideal endpoints of the same line. All 214 rank-eight complements, including the unbounded dihedral family, give \(\tanh L>0.019112\) on every edge there. In 203 complements the floor is \(21/100\). The weakest certified floor occurs for the isolated axis of \(E_8+A_1\). [Compact simplex calculation](compact_universal_short_edges.md) · [Simultaneous edge inequalities](compact_short_edge_matching.md) · [Two ideal directions](compact_transverse_ideal_directions.md) · [Exact Gram bounds](../../results/compact_short_edge_collar_grams_20261226.json)

A second rational point on the same model admits three simultaneous closing mirrors in the three singleton directions. In each of eight exact marked configurations the resulting twelve-wall intersection has three genuine edges with spherical links at their endpoints. The three new walls meet pairwise at angles \(\pi/3,\pi/3,\pi/4\). The pair meeting at \(\pi/4\) forces the fourth corner of a two-face in every completion retaining these mirrors. Its squared hyperbolic sine of distance to the diameter line exceeds the marked vertex's value by more than 1,100 in all eight configurations. At these exact first and second moments, the two specified walls can occur together with mass less than \(3/400\) in any distribution obeying the transverse maximum. [Local geometry and full-model replay](../../results/compact_distance_20261223/n9/threeSingletons1sdp/newSingletonWalls1/result.json) · [Compulsory corner](compact_singleton_wall_diagonal.md) · [Incidence bound](compact_diagonal_pair_mass.md)

With sixteen actual walls a further rational point passes every original SDP constraint and the transverse comparisons with all eight finite neighbours at the marked vertex. The sixteen walls have 25 finite vertices in total. Fourteen of them exceed the marked transverse distance in at least one of its eight marked configurations. Adding compatible walls preserves each compulsory finite vertex, so the indicated mark and wall configuration cannot occur together at a transverse maximum. [All vertex supports and signed comparisons](../../results/compact_seven_cap_star_20261226.json) · [Exact SDP point](../../results/compact_distance_20261223/n9/threeSingletons1sdp/twoNodeMark601/result.json)

A rational point satisfies all 16,148 equations and 192,565 cone constraints
of the model with both a transverse maximum and a common label for a wall
closing the second and third edges at a \(D_9\) diameter endpoint. The scope
is \(d=9\) with arbitrary facet count. All 26 feature potentials are free.
The same transverse vertex supplies 3,066 comparisons across the three
endpoint-type cells. [Actual-polytope lift](compact_diameter_transverse_mark.md)
and [registered fixed-nine model](../../results/compact_distance_20261223/n9/sharedWall1sdp/result.json).

The shared-wall condition excludes the previous point. At its fixed edge
data the wall mass must exceed \(0.15670\) and be below \(0.13361\), even
with 180 wall-mass and conditional-height coordinates free. Changing 61
edge moments permits the original shared mass, with all of it assigned to
label four. The repaired point also satisfies the 33 algebraic matrix
inequalities before rational rounding. The calculation gives no
dimension-nine exclusion or chamber construction.
[Separation proof](compact_shared_wall_cut_review.md),
[fixed-data mass obstruction](../../results/compact_distance_20261223/n9/sharedWall1sdp/massRepair1/result.json),
[full literal replay](../../results/compact_distance_20261223/n9/sharedWall1sdp/literal1/result.json)
and [algebraic matrix checks](../../results/compact_nine_repaired_wall_atoms_20261226.json).

### Construction routes in dimension nine

An eighteen-wall construction closes all nine edges at its initial vertex and contains a compact three-face with ten vertices. The checker verifies all 153 pairwise wall relations and exhibits a surviving ideal direction in the nine-dimensional chamber. There are 501 ultraideal vertices in its projective description. Twelve of their polar mirrors are compatible with the original walls, and the same ideal direction survives every one. [Construction and exact checks](../../results/compact_eighteen_wall_d6_face_20261226.json) · [Complete polar-mirror test](../../results/compact_eighteen_wall_polars_20261226.json)

| Search | Geometric test |
| --- | --- |
| [One mirror closing several edges](compact_nine_ball_cover_constructions.md) | Prescribe its pairings on the two edge supports, solve for its unit normal, and check the proposed mirror against every retained wall. |
| [A closed collection of finite vertices](compact_finite_pool_cycle.md) | Select compatible mirrors and spherical nine-wall vertices. Every eight-wall edge in a nonempty selected collection must occur twice. This certifies compactness for an actual mirror pool. |
| [Face cuts of a compact mixed-volume polytope](compact_nine_type_cones.md) | A missing face must carry a Lannér diagram and each vertex must keep a spherical link. The [guided cut search](compact_nine_heavy_guided_cuts.md) also tests whether the union of four disjoint missing faces forces two negative directions. |
| [Algebraic surfaces and their divisors](compact_nine_surface_nef_sections.md) | Use [sections of a rational elliptic surface](compact_nine_elliptic_surface_shells.md) to give explicit mirrors in signature \((1,9)\), or slice a [rank-eleven K3 nef cone](compact_nine_k3_divisor_sections.md). Check the ideal boundary and the intrinsic dihedral angles of the full intersection. |
| [Coble surfaces](compact_nine_coble_surfaces.md) | The explicit compact section on a nodal surface has 12 facets. Its minimal nonface of order nine excludes every Coxeter realization of its face lattice. The ample-divisor construction preserving the two prescribed \(E_8+A_1\) vertices always gives a forbidden angle. Unnodal Coble surfaces admit no compact Coxeter nine-dimensional hyperplane section. |
| [Constructing chambers from the diameter SDP](compact_radial_pair_shapes.md) | Realize two endpoint height vectors as actual mirrors. Close edges at the two ends and test compactness by a finite subdivision of a compact middle section. |
| [Comparisons transverse to a diameter](compact_transverse_extrema.md) | Choose eight transverse vertices in one Klein chart. The same nonnegative weights on the actual walls at each selected vertex must support the entire chamber and recover prescribed values at the other seven vertices and both diameter ends. |
| [Vertex links at a transverse maximum](compact_transverse_orthogonal_edges.md) | The shared comparison excludes the all-right nine-dimensional link at any facet count. [Tests using all mutual distances](compact_tube_two_centres.md) apply to the remaining links. |
| [Closed neighborhoods and global enclosure](compact_transverse_closed_stars.md) | Infinite-volume chambers can have sixteen fully closed neighborhoods at transverse maxima of their finite vertices. [Wall caps on a finite sphere](compact_diameter_sphere_cover.md) test enclosure using the full set of walls and their spherical intersections. |
| [Second edges at the same maximum](compact_second_edge_floors.md) | A retained wall forces a minimum length on a second edge. Six directions in the calibrated \(D_9\) corner and one in \(E_8+A_1\) then leave the original tube. [Compatible second mirrors](compact_second_edge_caps.md) and [the compact polyhedra forced by the retained walls](compact_star_compulsory_hulls.md) give explicit controls. |
| [Seven orthogonal edges and a dihedral angle](compact_transverse_small_dihedral_links.md) | At a transverse maximum the link \(A_1^7+I_2(m)\) is excluded for every \(m\ge4\). [Two restrictions for the remaining label three](compact_transverse_simple_dihedral_subcase.md). |
| [Reflected one-cusped Conway chambers](compact_conway_transverse_strip.md) | The 21-cell chamber has 184 finite vertices and two \(E_8+A_1\) transverse maxima, each twelve edges from the cusp. Its seven-simplex faces obstruct compact Coxeter realization. |

At the certified SDP distance, the geometric construction gives a 52-facet Coxeter chamber with 64 finite vertices and all nine edges closed at each marked end. A deformed chamber has Bugaenko's compact eight-polytope as a middle section and closes both normal directions over all 164 base edges. Two further mirrors centred in a five-dimensional face cut the surviving pair of ideal rays. The 28,355-wall chamber still reaches infinity over the normalized sum of three other base vertices. The compact twenty-vertex hull of a separate pair of closed corners has 1,782 forbidden dihedral angles. [Shapes and coordinate files](compact_radial_pair_shapes.md#shapes-obtained-from-the-atoms)

Conversely, every hypothetical compact Coxeter nine-polytope gives an isometric real section of the full nef cone of a blow-up of a K3 surface. One may assign a smooth irreducible curve to each facet and recover the entire face incidence by intersections of these curves at marked points. If \(R_{ij}\) counts the vertices shared by distinct facets \(i,j\) and \(R_{ii}=0\), the Hodge-index constraint on the curves and the section reduces to \(bI-R-G\succeq0\) at unit scale. The common negative self-intersection \(-b\) can be made arbitrarily negative. Requiring all nine facet curves at a vertex to have self-intersection at least \(-64\) gives an exact contradiction: the 36 pairs each contain at least eight marked intersection points, and the sum of the nine curves must have negative square. [Construction, all-curve nefness proof and surface certificate](compact_surface_marked_curve.md) · [Exact controls on Bugaenko's eight-polytope and a nine-dimensional box](../../results/compact_surface_marked_curve_20261226.json) · [Further nef-divisor moment tests](compact_divisor_radial_moments.md)

On the rational elliptic surface, 44 new mirrors fit simultaneously and close 89 of the original unfinished edges. The resulting 70-wall Coxeter chamber in \(\mathbb H^9\) has 122 finite vertices, 189 finite edges and 720 edges with only one finite endpoint. A separate ideal-ray certificate rules out all positive scales along 532 proposed pairs of directions for the original ten walls. [Chamber coordinates and edge census](../../results/compact_nine_simultaneous_divisor_chamber_20261226.json) · [All-scale obstruction](../../results/compact_nine_divisor_scale_continuum_20261226.json)

The 22-wall K3 nef cone for \(U\oplus D_4(-1)^2\oplus A_1(-1)\) has no real hyperplane section that is a compact Coxeter nine-polytope. The 104 remaining transverse cases are infeasible. For sections inheriting a finite vertex, 5,825 of 7,243 support orbits force a cusp and the other 1,418 violate necessary spherical-link constraints. Each supporting facet also contains a cusp. A separate argument for the 90-wall parent uses the project's diameter-endpoint restriction: a required rank-eight root Gram modulo two would be a submatrix of a matrix of binary rank four. [Geometric reduction and census](compact_nine_k3_divisor_sections.md) · [Transverse cases](../../results/compact_nine_k3_flat_poles_20261226.json) · [Last six inherited cases](../../results/compact_nine_k3_inherited_faces_resumed_20261226.json) · [Projection and binary rank obstruction](compact_nine_k3_endpoint_mod_two.md)

For the construction over Bugaenko's \(P_8\), one ideal ray survives every admissible mirror centered on a vertex or edge of that facet. A compact completion retaining this facet must have a mirror cutting that ray whose center lies in a face of dimension at least two. The compact-first search found a 35-facet type with 8,102 vertices, but its missing faces still contain 141 forbidden four-block configurations. [Ideal-ray certificate](../../results/compact_nine_all_edge_centers_20261226.json) · [Compact-first face cuts](../../results/compact_nine_four_block_guided_cuts_20261226.json)

For the global SDP, averaging future vectors with a nonnegative weight gives three order-eleven matrices from interior points on diameter-endpoint edges. Two fail at the preceding certified rational point. Twelve more matrices use both surviving endpoint types. Rational linear tests on those matrices exclude the convex hull of the six saved \(D_9\) height profiles and the convex hull of the four saved \(E_8+A_1\) profiles. The model retains the original constraints and all 26 free potentials. [Geometric derivation](compact_nine_surface_nef_sections.md#a-hodge-index-inequality-that-cuts-the-previous-sdp-point) · [Both endpoint types](compact_endpoint_weighted_heights.md) · [Registration](../../results/compact_distance_20261223/n9/endpointWeights1sdp/registration/result.json) · [Exact tests on the saved profiles](../../results/compact_distance_20261223/n9/endpointWeights1sdp/phase1/archived_hulls.exact.json)

Both extensions are feasible in exact arithmetic. Changing the covariance of the endpoint heights gives a \(D_9,D_9\) assignment at \(r=1/10{,}000\) for all three new edge matrices. Changing it a second time gives a rational assignment for the full twelve-matrix extension. The latter has 32,402 variables, 12,940 equalities and 182,533 cone constraints. Its feasibility rules out an infeasibility certificate for this registered input. [Three-matrix witness](../../results/compact_distance_20261223/n9/probeHodge1sdp/covariance1/result.json) · [Twelve-matrix witness and exact checks](../../results/compact_distance_20261223/n9/endpointWeights1sdp/covarianceRepair1/result.json)

Using the sharper orthant weight at both ends adds six more matrices. The resulting dimension-nine SDP is exactly feasible on all 182,539 cone constraints and 12,940 equations. A further covariance adjustment by \(1/64\) supplies a single rational point. It also satisfies 36,812 products of affine factors and all 922 weighted Lorentz inequalities for every real test direction in the corresponding ellipsoid. Consequently these additional inequalities still allow dimension nine in the relaxation. [Six-matrix extension](compact_joint_adaptive_orthant.md) · [Exact primal assignment](../../results/compact_distance_20261223/n9/jointOrthant1sdp/primal1/original_point.exact.json) · [Product checks](../../results/compact_distance_20261223/n9/endpointWeights1sdp/jointSearch1/joint_pricing.json) · [Certificates for all real directions](../../results/compact_nine_all_lorentz_directions_20261226.json)

The divisor evaluations at a \(D_9\) endpoint also lie on a sphere whose radius is determined by the diameter. A quadratic inequality valid on all 511 nonempty coordinate supports cuts the old point by more than \(0.00019970\); an independent rational reconstruction checks the bound at every stationary point. Both fork labelings in every \(D_9\) slot add six scalar rows. A new rational assignment passes the enlarged SDP, with 182,545 cones, 12,940 equations and 32,402 original variables. [Surface inequality](compact_d9_radial_sphere_cut.md) · [Independent verification](../../results/compact_divisor_spherical_faces_review_20261226.json) · [New primal point](../../results/compact_distance_20261223/n9/radialSphere1sdp/primal1/original_point.exact.json) · [Full replay](../../results/compact_distance_20261223/n9/radialSphere1sdp/literal1/result.json)

The dimension-nine construction search gives explicit mirrors, finite
vertices and exact tests of the whole halfspace intersection. A
seventeen-wall chamber has nine finite neighbours at its initial
\(D_9\) vertex. A separate construction with 37 walls has 92 finite
vertices and still reaches the ideal boundary.
[Construction, diagrams and compactness checks](compact_nine_construction.md)

Direct face descent from Conway's 25-dimensional chamber, Borcherds'
21-dimensional chamber and Vinberg's nonarithmetic 18-dimensional
chamber gives no compact Coxeter nine-face.
All 11,636 compact nine-face orbits in the Borcherds chamber have an
irrational dihedral angle. No two of those compact pieces form a Coxeter
chamber when joined along one whole facet. Their face lattices also
exclude a compact Coxeter realization with a different metric. In
Conway's chamber the census restricts the sixteen supporting walls to
unions of paths. Tests at all 284 finite vertex representatives leave
three markings after checking 263 Leech mirrors. Each of the three
describes the same finite-volume Coxeter nine-face, with 12 facets,
24 finite vertices and one cusp.
[Face census, angle witnesses and Conway descent](compact_nine_ambient_faces.md)

The parallel mirrors of this nine-face can be moved after deleting
one wall. At infinitely many parameters they meet at a Coxeter angle
in an infinite-volume chamber. A twelve-wall deformation closes the
cusp while preserving 62 of the original 63 meeting angles.
[Moving the cusp mirrors](conway_parallel_mirror_motion.md) · [Compact sample and exact vertex check](../../results/conway_single_angle_mirror_motion_20261225.json)

Deleting wall 6 gives a different motion. The former parallel mirrors
meet at \(\pi/6\). Four added mirrors give their common ridge the complete
diagram of Bugaenko's compact \(P_7\), and two more complete a facet
isometric to Bugaenko's compact \(P_8\). The resulting seventeen-wall
Coxeter chamber still has an unbounded edge.
[Construction and ideal endpoint](conway_bugaenko_ridge_and_facet.md) · [Seventeen-wall coordinate verification](../../results/conway_nine_bugaenko_facet_20261225.json)

Adjoining the five reflected walls gives a second compact \(P_7\)
ridge. An explicit 60-wall extension cuts off a nonvertex ideal direction
and gives finite endpoints to the normal edges at all 41 vertices of
the \(P_8\) facet. The ideal direction above the midpoint of vertices
0 and 1 still survives.
[Covering test and computed normals](../../results/conway_nine_bugaenko_oblique_cap_20261225.json)

Two alternative constructions cover whole regions above \(P_8\). A 41-wall chamber closes all vertex directions and covers four tetrahedral faces. A different system covers all 164 edges and a pair of triangles in the interior of one two-face. Explicit ideal rays survive in both chambers. The base side walls of any Coxeter chamber with this \(P_8\) facet must meet it perpendicularly, so the outer covering mirrors can also be designed from scratch.
[Mirrors, angles and covered regions](compact_nine_ball_cover_constructions.md) · [Edge strips](conway_nine_intersecting_edge_chains.md)

A finite set of actual mirrors can be searched for a compact chamber by looking for a closed mod-two cycle of compatible finite vertices. The test recovers Bugaenko's eight-polytope. In a nine-dimensional pool of 83 competing mirrors all 227 possible vertex coefficients vanish after three rounds of parity constraints.
[Positive compactness criterion and mirror generation from open edges](compact_finite_pool_cycle.md)

The dimension-nine construction search also uses compact projective polytopes obtained from mixed volumes, and simple face lattices tested before choosing a metric. The dodecagon associahedron fails an exact count of required nonright dihedral angles. A separate search tested multiwedges over polygons and the dodecahedron.
[Compact shape chambers](compact_nine_type_cones.md) · [Associahedron and transportation polytopes](compact_nine_associahedron_and_transport.md) · [Multiwedges](compact_nine_multiwedges.md)

In the nine-dimensional facet-count SDP, the rational point with
\(\operatorname{sech}\Delta=1/10000\) survives two frame-transport
inequalities and a partial-transpose inequality in each of the three
endpoint cells. The nine additional matrices are positive semidefinite
at the same point.
[Necessary inequalities](compact_diameter_frame_transport.md) · [Exact matrix test](../../results/compact_diameter_frame_transport_20261225.json)

In dimension nine the two-endpoint wall-contact test adds 594 inequalities.
The preceding rational point violates 14. A second point with type \(D_9\)
at both ends satisfies all 12,935 original equations and 181,107 cone
constraints with energy \(586763503109547555471/589540494693264472000<1\).
The point assigns positive mass to two distinct values of \(r=\operatorname{sech}\Delta\).
A single chamber has one diameter \(\Delta\). This proves feasibility of
the contact SDP. The compact upper bound of eight remains open in this
investigation. [Contact inequalities](compact_diameter_contacts.md) · [Rejected point](../../results/compact_distance_20261223/n9/diametercontact1sdp/old_point_cut.json) · [Exact feasible point and verification](../../results/compact_distance_20261223/n9/diametercontact1sdp/d9point1/result.json)

The independent reduction replay and the post-conditioning audit passed.
The native SDPA process received signal 9 before writing a solution. The
exact feasibility result above uses the rational assignment in original
coordinates. [Solver preflight](../../results/compact_distance_20261223/n9/diametercontact1sdp/ready/solver_ready.json) · [Native run](../../results/compact_distance_20261223/n9/diametercontact1sdp/sdpa1/result.json)

The separate all-vertices LP resumed its basis and completed 12,703 more
simplex iterations. It reached the 590-second solver limit. None of the
three proposed sets of dual multipliers passed the exact check.
[All-vertices LP result](../../results/compact_distance_20261223/n9/gale3lp/full4/result.json)

In the earlier LP projection onto selected facet and vertex counts, imposing
the sixteen-facet minimum removes the preceding optimum point. A different
rational point attains the same objective, and an exact dual gives the
matching upper bound of \(1/164\). This calculation covers the selected
projection only.
[LP rows and scope](compact_sixteen_count_reoptimization.md) · [Primal and dual verification](../../results/compact_fifteen_count_lp_20261225/result.json)

### Spherical links, Gale complements and shared wall labels

McLeod's SAT proof assigns one label to each physical wall pair across
all faces and missing faces. The full Gale configuration and the Gram
matrix must describe the same faces. An exact check compares the two
predicates on all 1,024 wall subsets of the six-dimensional ten-facet
chamber and all 2,048 subsets of Bugaenko's eight-dimensional chamber.
Two Lannér diagrams on distinct walls can have a nonsingular union.
[McLeod's clauses and their scope](compact_mcleod_constraints.md) · [Gale and Gram checks](../../results/compact_vinberggale_examples_20261225.json) · [A Gram example where the full Gale test fails](compact_vinberg_gale_rank.md)

For the dimension-nine diameter model, the Schur complements for the
eight walls retaining an edge constrain which ninth wall can complete
its spherical vertex. In the registered extension the old rational
point satisfies all 1,080 rows enforcing these bounds. It violates 106
of the 324 inequalities from matching one physical facet throughout a
four-node path in the spherical link. A separate Boolean search yields
a three-term inequality on the old moment coordinates and checks its
strictly negative rational value. A rational dual also excludes every
symmetric fixed-marginal coupling of the specified residual factors
with the donor's original height moments and energy.
[Edge determinants](compact_diameter_spherical_edge_capacity.md) · [Registered extension and separation](../../results/compact_distance_20261223/n9/vinberglinks1sdp/result.json) · [Boolean search](../../results/compact_distance_20261223/n9/diametercontact1sdp/satlink1/result.json) · [Restricted dual](../../results/compact_distance_20261223/n9/vinberglinks1sdp/transport1/result.json)

A rational assignment of type \(D_9,D_9\) satisfies all 12,935 original
equations and 182,511 cone constraints of this extension at the single
value \(r=1/10{,}000\) and energy \(1-10^{-8}\). It therefore settles
feasibility of this SDP even with a fixed reciprocal diameter. The
\(82\)-by-\(82\) moment matrix for \((1,Z_{ij}-r)\) is positive
semidefinite. Its 116 negative entries exclude a representation of this
point supported entirely on observations with all 81 cross pairs
ultraparallel. Facets from the two endpoints can also meet or coincide.
The independent reduction replay and the post-conditioning audit passed
for this extension.
[Exact original-coordinate check](../../results/compact_distance_20261223/n9/vinberglinks1sdp/constant2/result.json) · [Verified reduction](../../results/compact_distance_20261223/n9/vinberglinks1sdp/verified/result.json) · [Solver preflight](../../results/compact_distance_20261223/n9/vinberglinks1sdp/ready/solver_ready.json)

The two-endpoint SDP remains exactly feasible after imposing the sixteen-facet
minimum, matching angular data for shared walls, and adding three determinant
constraints on pairs of walls at each end of the diameter. Two of the shared-wall
inequalities exclude the preceding point. A new rational assignment of type
\(D_9,D_9\) satisfies all 12,940 equations and 182,518 cone constraints with
\(r=1/10{,}000\) and \(E=99{,}999{,}999/100{,}000{,}000<1\).
Its facet-count moment is 18. Both constraints on this coordinate give lower
bounds, so a sufficiently large count always extends an otherwise feasible
assignment. The full check covers all 32,402 coordinates of the registered
input. The compact upper bound of eight remains open.
[Geometric constraints](compact_nine_facet_count_sdp.md) · [Registered model](../../results/compact_distance_20261223/n9/facetcountlinks1sdp/registration/result.json) · [Exact feasible point verification](../../results/compact_distance_20261223/n9/facetcountlinks1sdp/primal1/result.json)

The earlier point from the 12,935-equation model passes the separate common shared-facet test with all
shared weights zero. Each of the 81 single-pair marginals admits an
orthogonal/disjoint decomposition. These are marginal assignments.
The return-polygon radius inequality is also positive semidefinite
on this point and on the earlier two-radius point.
[Shared labels and single-pair decompositions](../../results/compact_common_shared_matching_data_20261225.json) · [Two-point radius check](../../results/compact_d7_return_radius_20261225.json)

Full-chamber Gale duality supplies a signed dependence on at most eleven
original walls at each proper missing face in dimension nine. At the
\(E_8+A_1\) singleton, every exterior wall outside the ten walls of the
edge supplies such a circuit. At \(D_9\), the seven walls of \(D_7\) cut
out a polygon. Its cyclic order determines the sign of the Schur complement
for the two actual closing walls at the long tip and its neighbor. It
also determines that sign for every remaining side of the same polygon.
The spherical extensions of \(D_7\) give the projected lengths and the
allowed consecutive side types. These arguments allow further facets
outside both endpoint frames.
[Proof for both vertex types](compact_missing_face_circuits.md) · [Return polygon and diameter inequality](compact_d7_polygon_return.md)

For every returning side \(v\), the two nonconsecutive polygon sides
\(n_2,v\) lie in a second minimal nonface with at most three members
of \(D_7\). A circuit for that nonface forces another physical facet
outside the eleven walls of the first circuit, with nonzero contact
to \(D_7\). The complete polygon also leaves at least six directions
that require truncation by facets disjoint from the polygon. Each
such facet has one set of seven Coxeter labels, which determines which
of the directions it can truncate.
[Second circuit and label table](compact_return_supports.md) · [Escape directions](compact_d7_polygon_completion.md) · [Finite label and cover test](compact_d7_exterior_cover.md)

For either set of required directions, two exterior facets would have to
use the same assignments up to fork symmetry. One would have a five-bond
at the long tip. The other would have a three- and a four-bond at the
two leaves. Evaluating the two original normals at a common point of
the polygon forces their contact into the open gap between zero and
one half. Hence at least three distinct facets are disjoint from the
distinguished \(m\)-sided polygon at a surviving \(D_9\) endpoint.
This gives at least \(m+10\) original facets in total under the marked
opening hypotheses. Even with arbitrarily many facets, a tip-five wall
cannot close direction four at the common anchor while a wall with
fork labels three and four closes direction five there. The two
indicators therefore sum to at most one on each such observation.
[Complete two-wall cover](../../results/compact_d7_exterior_cover_20261225.json) · [Gram and spherical-link exclusions](compact_d7_exterior_pair_gap.md) · [Exact forbidden contact interval](../../results/compact_d7_exterior_pair_gap_20261225.json)

At an \(E_8+A_1\) vertex, follow the same \(E_8\) axis from both ends
of the singleton edge of length \(L\). If two distinct original facets
close it, their edge times obey \(t_i t'_i\ge\operatorname{sech}L\),
where each time is the hyperbolic tangent of its own edge length.
For \(\operatorname{sech}L\ge12/13\), a finite long-tip opening that
attaches to the retained \(E_7\) forces a dotted opening at the other
end. A finite long-tip opening perpendicular to \(E_7\) is shared.
The check on the actual eight-dimensional edge measures six shared
closers and one distinct pair, attaining equality.
[Two-end proof](compact_e8_two_end.md) · [Exact control](../../results/compact_e8_two_end_20261225.json)

Across the sixteen directions obtained by releasing each of the eight
\(E_8\) walls at each end, at least four distinct original exterior
facets must actually close edges, and each end uses at least three.
The calculation checks all 65,536
bounded label assignments and includes the large-label and dotted
possibilities through the spherical deletion test. It gives a four-wall
cover of the resulting discrete constraints. Its four facets are ruled
out by the common edge length calculation below.
[Complete domain and geometric lift](compact_e8_exterior_cover.md) · [Exact two-end cover](../../results/compact_e8_exterior_cover_20261225.json) · [Two-closer Gram exclusion](compact_e8_two_closers.md) · [Exact sign check](../../results/compact_e8_two_closers_20261225.json)

#### Local determinants at the smallest remaining facet counts

**The fifteen-facet class in dimension nine is excluded under the
geometric inputs.** The two possible marked vertex types are
\(E_8+A_1\) and \(D_9\). The local calculations below exclude both,
including every ordinary order and the dotted openings. The combined
checker verified all terminal branches and the bindings of 68 input
files. Together with the earlier exclusions through fourteen facets,
any remaining nine-dimensional chamber must have at least sixteen
facets. Independent geometric review remains pending.
[Combined proof](compact_fifteen_exclusion.md) · [Exact branch verification](../../results/compact_fifteen_exclusion_20261225.json)

For disjoint original missing faces of orders at least three and four,
the union must contain a third, mixed missing face. This gives a linear
inequality on the indicators of labelled missing faces. If two Lannér
blocks have a single cross bond, its squared weight is at least the
product of their two rooted local determinants. Both conditions apply
irrespective of the total facet count.
[Labelled inequalities and examples](compact_lanner_count_and_bridge.md) · [Felikson–Tumarkin, Propositions 1.2 and 3.1](https://arxiv.org/pdf/math/0510238)

Across the two ends of an \(E_8\) edge, **at least five distinct facets**
close the sixteen edges. With four, the exact spherical deletions give five
partitions up to exchanging the ends. In every partition a long-arm wall
and a middle-arm wall require incompatible values for \(\cosh L\) of the
same edge. At fifteen facets all five exterior facets are used. Either a
single wall would close the long tip at both ends with label five and be
perpendicular to the retained \(E_7\), or both long-tip openings would be
dotted. The finite-label restriction uses Felikson and Tumarkin's unique
eleven-facet seven-polytope. Its diagram contains neither \(E_6+A_1\)
nor a bond of order ten.
[Five partitions and their length contradictions](compact_e8_five_closers.md) · [Exact four-facet check](../../results/compact_e8_four_closers_20261225.json) · [Seven-section proof](compact_e8_fifteen_facets.md) · [Diagram and projection check](../../results/compact_e8_fifteen_facets_20261225.json)

**The exact five-facet test excludes all three alternatives.**
Up to reversing the ends there are 60 partitions for one shared finite
five-wall, three for one shared dotted wall, and zero for distinct
dotted walls. None of the 63 partitions admits both a common edge
length and mutually compatible original wall products. Across the two
nonempty cases the code records 517 length rejections and 34 mutual
product rejections, all before the dotted-degree and missed-section
budgets were needed in the metric search. Thus a compact nine-polytope
containing an \(E_8\) edge would need **at least sixteen facets**
under the stated geometric inputs. Every spherical copy of \(E_8\)
in dimension nine defines such an edge.
[Five-facet coverage and local determinants](compact_e8_five_fifteen.md) · [Exact branch counts](../../results/compact_e8_five_fifteen_20261225.json)

At the marked \(D_9\) endpoint, three facets disjoint from the retained
\(D_7\) polygon force a quadrilateral with a \(D_8\) attachment of
label four or five. Such a chamber has exactly fourteen facets. Combining
this with the [proposed fourteen-facet exclusion](compact_angular_fourteen.md)
gives at least four facets disjoint from the polygon. At fifteen facets
the polygon must therefore be a quadrilateral with precisely four
disjoint exterior facets. Its return side is either perpendicular
to \(D_7\) or attached by a simple bond to its long tip. Attachment
at either fork leaf would give the excluded \(E_8\) edge.
[Two-foot argument](compact_d7_three_exterior.md) · [Exceptional quadrilateral](compact_d7_three_exterior_end_links.md) · [First exact check](../../results/compact_d7_three_exterior_20261225.json) · [Exceptional end links](../../results/compact_d7_three_end_links_20261225.json)

For a **finite** second opening in this quadrilateral the return must
attach to the long tip. Label \(m\ge6\) would force the unique
eleven-facet Coxeter seven-polytope as the section on \(I_2(m)\).
At the escaped hub direction its diagram forces the original \(D_7\)
to extend to \(E_8\), an impossibility at fifteen facets. For either
remaining label \(m=4,5\), the section has exactly twelve facets.
All four exterior facets cut it, each perpendicular to both retaining
walls or joined by a simple bond to just one of them.
[Finite-return proof](compact_d7_finite_return.md) · [Exact diagram and section check](../../results/compact_d7_finite_return_20261225.json)

**The two prescribed edge lengths also exclude labels four and five.**
In the twelve-facet seven-dimensional section the six \(D_6\) walls
retain an edge with two perpendicular endwalls and four further
facets. Its length follows from the marked Lambert quadrilateral.
At the length for label four, 98 possible closing-wall assignments
remain after the one-wall tests; at label five, 96 remain. For each
length they give 40 distinct patterns of closed directions. At neither
length can four facets partition the twelve endpoint directions, even
when single-axis walls have unrestricted metric data. Thus every
fifteen-facet marked \(D_9\) case must have a **dotted second opening**.
[Two edge lengths and complete cover](compact_d6_fixed_ends.md) · [Exact exclusion](../../results/compact_d6_fixed_ends_20261225.json)

For any fifteen-facet chamber subject to the proposed dotted-degree
bounds, the eleven-wall subsets supply the following minimum numbers
of zero determinants. The last column counts subsets containing a
specified dotted pair and no other dotted pair. The four or more
quadratics for each pair must have a common root equal to its one
physical distance weight. Their three-row coefficient minors vanish.

| Dotted pairs | Angle-only minors | One-distance minors per specified dotted pair |
|---:|---:|---:|
| 2 | 265 | 220 |
| 3 | 84 | 55 |
| 4 | 16 | 19 |
| 5 | 12 | 4 |

[Derivation and sign of the root](compact_fifteen_local_determinants.md) · [Graph counts and known-example checks](../../results/compact_fifteen_determinants_20261225.json)

Every actual nine-wall vertex \(R\) belongs to an ordinary eleven-wall
set even at five dotted pairs. Moreover, **any** exterior wall \(u\)
ordinary to \(R\) can be included in this set. Indeed if there are
\(k\) exterior walls ordinary to \(R\), failure for the specified \(u\)
would use one dotted edge to each of the other \(k-1\) and at least
\(6-k\) more from the other exterior walls to \(R\). Equality at five
leaves every dotted edge incident to a degree-one vertex. This contradicts
the [necessary adjacent degree-two pair](compact_angular_fifteen.md#disjoint-pairs-of-the-chamber).
The ten walls \(R+u\) then form a nonsingular Lorentz basis with only
ordinary angles. The Gram on the other five original walls equals its
reconstruction from that basis, giving five diagonal and ten mixed
identities with common labels. The graph checker verified the existence
of the eleven-set on 22,750 candidate vertex sets, and the reconstruction
on 22 and 19 distinct bases in the compact six- and eight-dimensional
controls. These constraints are on individual labelled chambers.
[Proof and rank identity](compact_fifteen_vertex_extension.md) · [Exact verification](../../results/compact_fifteen_vertex_extension_20261225.json) · [Felikson–Tumarkin's published four-pair range here](https://arxiv.org/pdf/0906.4111#page=12)

In the fifteen-facet \(D_7\) quadrilateral, suppose the second pair of
opposite side walls \(n_2,v\) is dotted in the original diagram. The
other opposite pair \(n_1,w_1\) is already dotted. At each corner both
omitted side walls are therefore dotted to its nine-wall vertex.
Its two ordinary extensions must come from the four exterior facets.
At most two of those four can have a dotted bond to \(D_7\). If exactly
two do, the remaining two must meet one another and all eleven walls
consisting of \(D_7\) and the four sides, by applying the extension
rule at all four corners.

In this dotted branch, releasing any one of the seven \(D_7\)
walls at each of the four corners gives 28 edges whose opposite
facet must be among the four exterior walls. The shared spherical
link tests exclude a simple bond from an attached return to \(w_1\)
and every bond of order four or more from a perpendicular return to
\(w_1\). The marked opening already requires \(n_1\perp v\).
There are 75 remaining partitions for the attached return with
\(w_1\perp v\), 117 for the perpendicular return with \(w_1\perp v\),
and 90 for the perpendicular return with a simple bond to \(w_1\).
These are partitions of 28 edge incidences under the link tests.
[Four-corner argument](compact_d7_dotted_corner_owners.md) · [Attached return counts](../../results/compact_d7_dotted_four_attached_20261225.json) · [Perpendicular return counts](../../results/compact_d7_dotted_four_pure_20261225.json)

The subsequent metric test excludes all 282 partitions. At each
corner it computes the product of a proposed closing wall with the
opposite endwall and compares it with the label already assigned to
that pair. In the two classes with \(v\perp n_1,w_1\) it also
enforces the interval for the common endwall distance. Each
partition has a required pattern for which every candidate wall
fails the individual tests. All three runs finished without reaching
a search cap.
[Metric proof](compact_d7_dotted_corner_metrics.md) · [75 attached returns](../../results/compact_d7_dotted_metric_attached_2_20261225.json) · [117 perpendicular returns with end label two](../../results/compact_d7_dotted_metric_pure_2_20261225.json) · [90 perpendicular returns with end label three](../../results/compact_d7_dotted_metric_pure_3_20261225.json)

The signed-circuit checker found 28 witnesses for all nine proper
missing faces in the six-dimensional example, and ten for all five
in the eight-dimensional example. The signed Schur tests compare
the two arcs on actual polygon faces. An explicit eleven-wall
configuration in dimension nine illustrates where the compactness
argument enters. All four corners of its retained polygon have
spherical links and the Gram has inertia \((9,1,1)\). The other
edges can run to infinity. The full-chamber missing-face test forces
additional wall support there.
[Missing-face checks](../../results/compact_missing_face_circuits_data_20261225.json) · [Polygon checks](../../results/compact_polygon_return_schur_data_20261225.json) · [Eleven-wall example and all principal minors](../../results/compact_d7_lambert_20261225.json)

The [execution manifest](experiments.json) distinguishes actual execution,
exact verification and numerical solver status. Historical failures are retained
there as compact records, rather than as current search instructions.

## Compact dimension work

### Why only two unrestricted dimensions remain

The uniform part gives a reduction of the compact problem to
two fixed dimensions. Take a compact chamber of least dimension
\(n>8\), if there is one. For \(n\ge11\), the first step
eliminates every label at least four between meeting walls.
The count below then works in the entire range \(n\ge13\).
One angular comparison handles 11 and 12.

#### Why the dimension drops by two

First, **any two distinct outward unit wall normals have nonpositive
inner product**. Let \(F\) have normal \(f\). For \(p\) in the chamber,
\(q=p-(p\cdot f)f\) is future timelike. For each facet adjacent to
\(F\), its normal \(g\) satisfies \(f\cdot g\le0\) by the dihedral
angle condition, so \(q\cdot g\le0\). Those half-spaces cut out
\(F\) in its supporting hyperplane, since each facet of \(F\)
comes from an adjacent facet of the chamber. Thus the normalization
of \(q\) belongs to \(F\). Now take \(p\) in the relative interior
of any other facet with normal \(b\). Then \(p\cdot f<0\) and
\(0\ge q\cdot b=-(p\cdot f)(f\cdot b)\), as required.

At a point of the chamber the incident normals lie in its
Euclidean tangent space and have pairwise nonpositive inner
products. Their Gram is positive definite. Otherwise a nonzero
kernel vector could be replaced by its absolute values, since
this can only decrease its quadratic form. The resulting
nonnegative linear combination of the normals would vanish,
contradicting its negative product with an interior point.
In particular the chamber is simple.

Here is the special case of
[Borcherds' theorem, Allcock §2](https://web.ma.utexas.edu/users/allcock/research/doubling.pdf#page=8)
needed in the argument. Use outward unit normals and write
\(c=\cos(\pi/m)\), \(d=1-c^2\) for two meeting walls of label
\(m\ge4\). Their face is compact of dimension \(n-2\).
A wall cutting out a facet of this face has a contact
vector \((x,y)\), the negatives of its normal's inner products
with the two given normals. The
three normals have positive definite Gram. Eliminating the pair gives
\[
             x^2+2cxy+y^2<d\le\tfrac12 .
\]
Each positive contact is \(1/2\) or at least \(1/\sqrt2\).
Thus the contact vector is zero, or it has one entry \(1/2\)
and the other zero. In the second case \(m=4\) or \(5\).
Call a wall with a nonzero contact attached. Its projected normal has
length \(\lambda=\sqrt{1-1/(4d)}\).

Consider two facets meeting in the face. Their projected
cosine is less than one. If neither is attached the label
is unchanged. With just one attached divide the original
cosine by \(\lambda\). The only positive possibility is
\(1/(2\lambda)\), which is \(\cos(\pi/4)\) for \(m=4\)
and \(\cos(\pi/10)\) for \(m=5\). If both attach to the
same member of the pair the cosine is at least
\(1/(4d-1)\ge1\), which is impossible. For attachments at
different ends the lower bound is \(c/(4d-1)\). This allows
only \(m=4\) and two originally orthogonal walls, giving
\(\cos(\pi/4)\). These formulas follow by multiplying the
two contact vectors through the inverse Gram
\(\left(\begin{smallmatrix}1&c\\c&1\end{smallmatrix}\right)/d\)
and adding the result to the original cosine before normalizing.

The face is therefore itself a compact Coxeter chamber.
If \(n\ge11\) its dimension is still above eight, contradicting
minimality. This explains both the threshold eleven and the
need for separate base cases in nine and ten.

#### Why the remaining chamber is flag

A set of pairwise meeting facets now has Gram \(I-A/2\),
where \(A\) is the adjacency matrix of its simple bonds.
No principal submatrix can have a positive null vector.
Indeed the corresponding positive sum of normals would be future
lightlike, by its product with an interior point, and would have
nonpositive product with every original wall. Its ray would
contradict compactness.

A shortest cycle, a star with four leaves, and a path joining
two trivalent nodes with two leaves appended at each end all
give such a vector. Use ones on a cycle, or twos on the path
and ones on the leaves, allowing a path with a single vertex.
After excluding cycles these trees occur as induced subgraphs
whenever the relevant branch points occur. The remaining
connected graphs are paths and single forks. The path on
\(k\) nodes has Gram determinant \((k+1)/2^k\) by expansion
from its end. For a fork with arm lengths \(a-1,b-1,c-1\),
\(2\le a\le b\le c\), the central Schur complement is
\[
              \tfrac12(1/a+1/b+1/c-1).
\]
A nonpositive value allows truncation to \((3,3,3)\),
\((2,4,4)\) or \((2,3,6)\). Each gives a null vector positive
on the centre and decreasing linearly to zero one step past
the leaves. Thus the Gram is positive definite. The possible
forks are precisely \((2,2,c)\) and \((2,3,c)\) for
\(c=3,4,5\) in the second family. This also supplies the
\(A,D,E\) list used in the angular calculation.

Project an interior point off the span of these normals.
The projection adds a nonnegative combination of them by
inverse positivity. It is timelike and still satisfies all the
other wall inequalities. After normalization it is in every
chosen facet. This proves flagness, including the assertion
that the only way two wall facets can fail to meet is a
disjoint pair of supporting hyperplanes. Indeed, for two
intersecting hyperplanes the same positive definite projection
works, and a parallel pair would give a null vector.

#### The two rows that cover infinitely many ranks

Here is the whole count at \(n\ge13\), following
[Alexandrov §4](https://arxiv.org/pdf/2203.07248#page=19).
Let \(v,f,q\) count vertices, two-faces and quadrilaterals.
There are no triangular faces by flagness. The four side walls
of any quadrilateral have two disjoint opposite pairs. If all
four adjacent pairs were orthogonal, the two opposite pairs
would span orthogonal subspaces each containing a timelike
vector. This contradicts Lorentz signature. Charge one
nonorthogonal pair at its corner. At any vertex the two walls
determine a unique two-face by simplicity, and the spherical
diagram is a forest. Thus \(q\le(n-1)v\).

For the other inequality,
orient edges by a generic affine functional in the Klein model.
If a vertex has \(k\) outgoing edges, it contributes
\(\binom k2+\binom{n-k}2\) polygon minima and maxima.
Every polygon has one of each. Minimizing the two binomials
at the middle index or indices gives
\(8f>[n(n-2)+(n\bmod2)]v\). The inequality is strict because
the top and bottom vertices have \(k=0,n\).
Counting corners gives \(\binom n2 v\ge 5f-q\).

This is a uniform LP certificate. Put
\(D_n=n(n-6)+5(n\bmod2)\) and \(x=q/v\).
Every chamber in this scope has a strictly positive feasible
\(\rho\) in the two rows
\[
                n-1-x\ge0,\qquad 8x-D_n-\rho\ge0 .
\]
The same two multipliers \(8,1\) eliminate \(x\) at every rank.
For every integer \(n\ge13\) the indicator of even \(n\)
is at most \(n-13\). Thus one calculation covers the whole tail,
\[
 0<\rho\le 8(n-1)-D_n
      =5\,\mathbf1_{\{n\ {\rm even}\}}-(n-1)(n-13)
      \le -(n-6)(n-13)\le0 .
\]
The strict lower bound is essential at 13.
At 11 and 12 the two rows allow gaps of 20 and 16 respectively.
These are the only two ranks after descent where the two rows
alone allow a positive gap.

For dimensions eleven and twelve use a [common angular certificate](compact_angular_uniform.md).
Write \(e=1\) at a corner if its released walls share a bond
and zero otherwise. Charge \((1+e)/5\) per corner. This gives
at least one per polygon. Use the sum of the angular excesses
over these charges, plus **one half** of the edge length
comparison. The result is nonpositive when summed over the
chamber. At each vertex, however, it is strictly positive by
[the exact matrix check](../../results/compact_agunif1_data_20261223.json).
Both dimensions use the same weights. The [LP certificates](#exact-angular-certificates-in-dimensions-eleven-and-twelve)
give a second verification from original rows.

#### One angular comparison from dimension eleven on

The [same two weights](compact_angular_tail.md) also work
throughout the tail. There is one choice of centre, one turn
between two consecutive side feet at each corner and one
distance to the foot at each end of an edge. The sum of the
turn terms is nonpositive by the full turn about each projected
centre. The sum of the length terms is nonpositive by addition
of the two distances along an edge. At a vertex add the
turn terms and **half** the length terms, using the corner
price \((1+e)/5\) as before. Write \(V\) for this sum divided
by the squared vertex height. It suffices that every \(V>0\).

* In dimensions 11 through 31 use [one matrix test](compact_angular_profile.md)
  for each component. At 11 and 12 use all \(A,D,E\)
  components. Starting at 13 only paths are needed, since a
  fork contains \(D_4\), whose four walls cut out a compact
  Coxeter face of dimension \(n-4>8\). Distinguish one occurrence
  of largest rank. Minimize the available constant over the
  remaining rank, keeping the number of other components and
  their largest rank when needed. In a [tie at rank four](compact_angular_ties.md)
  give \(D_4\) priority over \(A_4\). No second occurrence
  needs to be distinguished. This closes the
  [two open cases](../../results/compact_agprofile2_data_20261223.json)
  in dimension 11. The [full check](../../results/compact_agties1_data_20261223.json)
  reconstructs the rank coverage and verifies all 570 supports,
  including 70 at 11 and 71 at 12.
* For \(n\ge32\) the [pointwise count](compact_angular_tail.md#counting-turns-inside-a-vertex)
  uses the signs of the edges in a random linear direction.
  The walk expansion of the polygon heights turns the count into
  a bound using only the mean remaining rank \(s\). The turn terms
  give at least \(\pi s(s-14)/40\). If \(r\) is the largest
  path rank then \(s\ge n-(r+1)/2\). The length terms with their
  factor \(1/2\) cost at most \((n-r)/4+3\mathcal H_n/8\),
  with \(\mathcal H_n\) the harmonic number. Setting
  \(u=n-32,\ k=n-r\) gives
  \[
     V\ge\frac9{160}+\frac{801}{1280}u+\frac{31}{80}k
                    +\frac3{160}(u+k)^2>0 .
  \]

The [checker for ties](../../scripts/check_compact_angular_ties.py)
replays the finite ranks and checks the polynomial for the remaining
tail. A [separate check](../../scripts/check_compact_angular_gap.py)
combines the [two small ranks](../../results/compact_agunif1_data_20261223.json)
with a [refinement from rank 13](../../results/compact_aggap1_data_20261223.json).
The weights multiplying the two
geometric sums are independent of dimension. The choices of
supporting planes only establish the local sign. In the matrix
test the entrywise lower bound is positive definite. This implies
positivity of the original quadratic on nonzero nonnegative
vectors, which is all the argument uses. For the shortest
proof one can stop the angular calculation at 12 and use the
two-row count above for all larger ranks.

The reduction concerns the dimension of a **least counterexample** to
the upper bound of eight. The subsequent dimension-ten argument leaves
dimension nine as the remaining case for that proof. If a nine-dimensional
example exists, descent to such a chamber is possible and the same
minimality argument gives no upper bound of nine.
[Dimension-ten argument](compact_ten_height_review.md) · [An eleven-dimensional chamber could descend to nine](compact_eleven.md)

### The scalar certificate

In dimension nine or ten choose an interior point \(z\) and
a farthest vertex \(p\). Normalize \(z\) to \(p-x\), with
\(x\perp p\), so \(E=|x|^2<1\). Every feasible displacement
\(y\) in Klein coordinates gives the same inequality
\[
              x\cdot y\ \ge\ 1-\sqrt{1-|y|^2}.
\]
Indeed \((p-y)/\sqrt{1-|y|^2}\) is no farther from \(z\)
than \(p\). With several such points and nonnegative weights
\(\lambda_j\), Cauchy gives the single test
\[
 \left(\sum_j\lambda_j(1-\sqrt{1-|y_j|^2})\right)^2
             \le E\left|\sum_j\lambda_j y_j\right|^2 .
\]
This is the Gram inequality on the original vector and the
chosen directions. Keeping the same \(x\) matters when the
directions or their lengths vary.

The component spaces are orthogonal. Sort their ranks into a
triple \(R\), padding with zeros, using the
[component reduction](compact_projection.md). In the LP let
\(m_R\) be the mass of this event and \(s_R\) the sum of the
component energies on it. For a single vertex one mass is one
and all others vanish. Any verified local price \(b_R\) gives
\(s_R\ge b_R m_R\), preserved by averaging. The whole final
addition is
\[
 \sum_R s_R-b =
 \sum_R(s_R-b_R m_R)+\sum_R(b_R-b)m_R,\qquad
 b=\min_R b_R,\quad \sum_Rm_R=1 .
\]
One can omit zero-mass events. This displays the last step of
the dual proof. The work is to prove the prices, or to couple
the events more tightly. The [nine-dimensional](../../results/compact_distance_20261223/n9/terminallp/lower.json)
and [ten-dimensional](../../results/compact_distance_20261223/n10/terminallp/lower.json)
certificates expand each term in original rows. The full
models retain the other constraints and all 26 free potentials.

### One centre for every edge

Each outgoing edge ends on a new wall. If two edges end on the
same wall, asking either edge for the wall's height must give the
same answer. The [common LP](compact_wall_flow.md) records a wall
once, with the set of edges it closes. For **each** edge, summing
the alternatives must give the same total mass, centre and second
moments. The test covers all 31 incident types in dimension nine
and all 30 in dimension ten. It uses no additional price for a
chosen contact pattern from the [individual comparisons](#the-strict-test-at-one).

These experiments fix a centre close to a diameter endpoint.
The lower bounds \(b\) in the table already follow from the
[choice of centre](#choosing-the-centre-once). They differ from
the earlier bounds valid at every interior centre.

| Dimension | Variables | Equations | Inequalities | Exact minimum of \(E\) in the first common LP | Positive mass in the saved solution |
|---|---:|---:|---:|---|---|
| 9 | 17,323 | 3,319 | 80,093 | [\(68149105079/2^{36}\)](../../results/compact_distance_20261223/n9/flow1lp/soplex/original_check.json) | \(D_7+A_2,\ D_7+B_2\) |
| 10 | 20,298 | 3,903 | 95,618 | [\(34287582917/2^{35}\)](../../results/compact_distance_20261223/n10/flow1lp/soplex/original_check.json) | \(D_{10}\) |

Both minima equal \(b\). The LP has left room for an impossible
variance. For any one frame and any linear combination \(H\) of
the heights, let \(c_a\) be a proposed value given the wall \(a\)
on one edge. Then
\[
                 \sum_a\int_a (H-c_a)^2\ \ge\ 0 .
\]
This is linear in the moments for fixed coefficients. Requiring
it for all coefficients is one positive semidefinite constraint
per edge. The [rational checks in dimension nine](../../results/compact_covflow1n9x1_data_20261223.json)
and [dimension ten](../../results/compact_covflow1n10x1_data_20261223.json)
give a negative value for the saved solutions, even with a single
constant on the frame. The [conditional square and product rules](compact_wall_transport.md)
show how to insert these inequalities before solving again.
The conditional square tests separate both displayed solutions.
They leave other optima. In dimension nine the [new LP solution](../../results/compact_distance_20261223/n9/trans1lp/soplex/original_check.json)
uses \(B_8+A_1\). On the isolated edge it still admits a negative
variance,
\[
              137/1920-(257/960)^2=-289/921600.
\]
The [complete matrix test](../../results/compact_prcovtrans1sdpn9x1_data_20261223.json)
admits a different rational optimum, with all mass on \(A_9\).
In dimension ten the [corresponding LP test](../../results/compact_prcovtrans1lpn10x1_data_20261223.json)
also admits an optimum supported on a single chain.

Here is the mechanism. Let \(f\) be the vector of mean old heights in
the chain and let \(d_i\) be the positive rational approximations to
\(\sqrt{C_{ii}}\) used in the check. Set
\[
       D=\left(\sum d_i f_i\right)\operatorname{diag}(f_i/d_i),
       \qquad Q=(1-\theta)ff^\top+\theta D .
\]
Cauchy gives \(D\succeq ff^\top\). Taking a single class of
mass one on each edge leaves every conditional covariance block
positive semidefinite when \(0\le\theta\le1\). Choose \(\theta\)
so \(\operatorname{tr}(CQ)=b\). The [checker](../../scripts/check_compact_flow_covariance_witness.py)
also verifies the inherited inequalities, the objective and a matching
lower certificate in the original variables.

The missing comparison involves the length and height of the
**same** edge. With \(w=\tanh(L/2),\ t=\tanh L,\ r=\operatorname{sech}L\)
and \(x=F(U)\), integrate
\[
                 r(w-q)^2+(x-w)(2-x-w)\ge0 .
\]
It is linear in the existing moments. The [two matrix forms](compact_edge_squares.md)
give this row for every \(q\) and a companion lower estimate.
At \(q=1/2\) alone this cuts the two chain solutions on their first
and last two edges. The [dimension-nine](../../results/compact_prsqedge1lpn9x1_data_20261223.json)
and [dimension-ten](../../results/compact_prsqedge1lpn10x1_data_20261223.json)
checks then show that both LP minima are still \(b\). Multiply the
old mean heights and their products with the transverse vectors
by a rational approximation from below to
\(\sqrt{b/(f^\top C f)}\), and choose \(\theta\) afresh.
The [extension check](../../scripts/check_compact_edge_extension.py)
uses the unmodified edge lengths and tests every original row.
For the SDP, this enlargement of the means fails the Gram test
that includes the transverse vectors. Multiplication by \(103/100\)
instead gives a complete rational solution in both
[dimension nine](../../results/compact_prsqedge1sdpn9x1_data_20261223.json)
and [dimension ten](../../results/compact_prsqedge1sdpn10x1_data_20261223.json).
The [inherited lower certificates](compact_wall_flow.md#which-chambers-enter)
match these energies. In particular even the full edge matrices
still admit the starting values. These moment vectors give no
realization of a chamber.

### How two walls constrain the same edge data

Take the two outgoing unit directions \(U_i,U_j\) with
\(K=U_i\cdot U_j\). Write the spatial parts of the normalized
closing walls as \(U_i+R_i\) and \(U_j+R_j\), with the residual
perpendicular to its own direction. Put \(B=R_i\cdot U_j\)
and \(B'=R_j\cdot U_i\). Project both residuals off these
two directions. The remainders have nonnegative product by
inverse positivity on the other incident walls. Hence
\[
        R_i\cdot R_j\ge-\frac{K}{1-K^2}BB'.
\]
The [linear inequalities](compact_opposite_products.md)
combine this projection with the gap in the allowed contacts
and the two edge variances. They add no variables. In the
eight-dimensional control the projection tests cover all 1,148
pairs at the 41 vertices, including 396 common closing walls.
The control has no negative residual product, so a separate
exact two-dimensional test checks that sign.

The first and last edges of the chain violate the new rows in
both dimensions. Increasing their single residual product to zero
restores the same optimum in the LP in [dimension nine](../../results/compact_prpppair1lpn9x1_data_20261223.json)
and [dimension ten](../../results/compact_prpppair1lpn10x1_data_20261223.json).
The same change works in the SDP in [dimension nine](../../results/compact_prpppair1sdpn9x1_data_20261223.json)
and [dimension ten](../../results/compact_prpppair1sdpn10x1_data_20261223.json).
The [checker](../../scripts/check_compact_opposite_extension.py)
evaluates the whole modified point and the matching lower certificate
on the original model. None of the individual edge lengths changes.

### Can the recovered lengths occur together?

Each measurement on one edge must allow a contact with every
other closing wall. The [interval comparison](compact_contact_spectrum.md)
uses the old moments to bound how often each length can lie
outside a test interval. It also bounds the mass of multiple
contacts using the excess in a single inequality
\[
   \ell_i-\operatorname{sech} L_i
   \ge\sum_{D_{ij}<4}\big(2-\sqrt{4-D_{ij}}\big)b_{ij}.
\]
Here \(b_{ij}=R_i\cdot n_j\) and \(D_{ij}\) is the diagonal of
the inverse Gram after deleting \(i\). The remaining choices
require at most one simple contact. Their pairwise angles give a
finite check with the entire omitted finite-label and disjoint
range retained. The [generator](../../scripts/run_compact_contact_spectrum.py)
finds separating rows at all eight consecutive pairs of \(A_9\)
and all nine consecutive pairs of \(A_{10}\). The two measured
\(E_8\) links have opposite orderings of the arms. After correcting
the second ordering the regressions exercise both.

These rows are sensitive to the length distribution. Increasing
the mean half tangent on every axis by the same quantity, less
than \(3.5\cdot10^{-10}\), restores an optimum in the LP in
[dimension nine](../../results/compact_prspspec1lpn9x2_data_20261223.json)
and [dimension ten](../../results/compact_prspspec1lpn10x2_data_20261223.json).
The half-angle matrices block this particular change. In the SDP
in [dimension nine](../../results/compact_prspspec1sdpn9x2_data_20261223.json)
and [dimension ten](../../results/compact_prspspec1sdpn10x2_data_20261223.json)
one can instead increase every mean wall scale by just under
\(0.002068\). The [rational checks](../../scripts/check_compact_spectrum_extension.py)
include all the original cones and a matching dual lower bound.
This still leaves positive deficit in both dimensions.

### How the two endpoints enter the same LP

On a two-face let \(O\) be the projection of the fixed centre.
Normalize the linear height by its maximum on the whole chamber.
Write \(H_v\) for the height at each corner \(v\) and \(Z\)
for the height at \(O\). If \(\theta_v\) is the interior angle,
the angles at \(O\) give
\[
       \sum_v\arctan\!\left(\frac{Z}{H_v}\cot(\theta_v/2)\right)\le\pi .
\]
The [tangent calculation](compact_polygon_heights.md) gives a
linear inequality on the corner heights or, by squaring and
Cauchy, on the original second moments. The two neighboring
corners also give a diameter estimate without knowing how many
corners remain. The [two-edge squares](compact_edge_intervals.md)
and the [contact bounds](compact_contact_budget.md) use the
same two edge lengths throughout.

The [builder](../../scripts/run_compact_polygon_heights.py) adds
7,336 scalar rows to the LP in dimension nine and 8,539 in
dimension ten. The exact registration checks cover the
[31 incident types](../../results/compact_distance_20261223/n9/poly1lp/local_lifts.json)
and [30 incident types](../../results/compact_distance_20261223/n10/poly1lp/local_lifts.json).
Changing only the means of the half tangents still works.
In [dimension nine](../../results/compact_prpypoly1lpn9x1_data_20261223.json)
the shift is below \(8.47\cdot10^{-9}\). In
[dimension ten](../../results/compact_prpypoly1lpn10x1_data_20261223.json)
it is below \(8.14\cdot10^{-9}\). The [checks](../../scripts/check_compact_polygon_extension.py)
are rational assignments in the original arrays together with a
matching lower bound. Both optima equal the respective starting
estimates from the diameter. These assignments exhibit the loss
from averaging lengths before fixing their contacts.

The SDP rules out this change on its own. Here is a different
way to keep the same objective. Start with the earlier two nodes
on each edge and replace each node \(u\) by \(u\pm1/512\).
For the half tangent \(w\) set \(t=2w/(1+w^2)\) and
\(r=(1-w^2)/(1+w^2)\). Choose the four weights to keep
\(1,t,r,t^2\) unchanged in mean. This gives four rational
linear equations. Check nonnegativity and recalculate the
remaining moments on those nodes.

For the off-diagonal time products replace each covariance
\(C_{ij}\) by \(\rho C_{ij}\) for a common \(0\le\rho\le1\).
The covariance matrix remains positive semidefinite by convexity
with its diagonal. The conditional mean proposed for the other
tangent is
\[
      \overline t_j+
      \frac{\rho C_{ij}}{C_{ii}}(t_i-\overline t_i).
\]
The [checker](../../scripts/check_compact_length_variation.py)
also permits adjustments preserving its two required mixed
moments. Only the final rational assignments are used. The earlier
four-node trial with unchanged covariances failed the neighbor
matrices on all consecutive pairs in both directions. With
\(\rho=0.9349615792\) in
[dimension nine](../../results/compact_prcvpoly1sdpn9x1_data_20261223.json)
and \(\rho=0.9304482927\) in
[dimension ten](../../results/compact_prcvpoly1sdpn10x1_data_20261223.json)
the full original SDPs again attain the diameter estimates exactly.
The witness also changes the centre moments. This construction
proves feasibility of the relaxation. It makes no assertion
that these conditional laws come from one geometric configuration.

### What remains free after specifying the edge lengths

The [full interval comparisons](compact_wall_consensus.md)
and [conditional length measures](compact_edge_measure.md) treat
the closing wall, the length and the two endpoint heights as
observations on a single edge. The [endpoint test](compact_endpoint_reach.md)
also uses the same new height for every retained subset of
directions. In [dimension nine](../../results/compact_distance_20261223/n9/cone1lp/local_lifts.json)
these comparisons use 3,187 classes of contacts. The
[registration](../../results/compact_distance_20261223/n9/cone1lp/registration/result.json)
retains the parent and the full 26-dimensional feature interface.
The local geometric checks include both marked maxima in dimension
eight.

The [first attempted extension](../../results/compact_prcecone1lpn9x1_data_20261223.json)
of the four-node solution failed. At one end of the chain the
two shorter lengths are outside the interval allowed by the
tilted wall. In the [successful split](../../scripts/check_compact_conditional_split.py)
only the two longer lengths carry this contact. Its two weights
are fixed by the first two moments of its scale. The mean height
of the edge direction can differ between the two events. To keep
the combined height and second moment fixed, move an amount \(d\)
of the integrated height from an event of mass \(p\) to its
complement. The conditional means move by \(-d/p\) and
\(d/(1-p)\). Starting with equal means, their contribution to
the variance increases by \(d^2/(p(1-p))\). The saved assignment
pays this from the old variance.

The [rational assignment](../../results/compact_prcscone1lpn9x1_data_20261223.json)
passes all 4,989 equations and 372,342 scalar inequalities in
the frozen LP. It attains the inherited energy lower bound
\(68149105079/2^{36}\). It leaves open whether the contacts on
different edges can be chosen together. This direct check is
independent of numerical preparation. The [first reduction](../../results/compact_cone1n9lpprep_failure_20261223.json)
reached the time limit. A [column permutation](../../results/compact_distance_20261223/n9/perm1lp/result.json)
restores the original matrix exactly when undone. The
[permuted reduction](../../results/compact_perm1n9lpprep_failure_20261223.json)
also reached the time limit. Its incomplete matrix is preserved
as a gzip archive beside the [byte recovery record](../../results/compact_distance_20261223/n9/perm1lp/pass1/archived.json).
The compression changed only the storage of this unused intermediate.

### A common comparison over the entire chamber

A polygon also allows a [height comparison at every corner](compact_all_vertices.md).
Use the same interior centre throughout the chamber. Its projection
to a polygon has height \(Z\), independent of the vertex. At a
corner \(p\) let \(H_p\) be its height, \(X_i,X_j\) the heights on
the unit edge duals, and \(k_{ij}\) the cosine of the plane angle.
For \(m\) corners the inequality is
\[
 \sum_{p}
   \frac{(1-k_{ij})H_p^2-(X_i-X_j)^2}{1+k_{ij}}
                  \ge m\cot^2(\pi/m)\,Z^2 .
\]
This follows by bounding the squared cotangent of the half angle
at the projected centre. The single formula recovers the bound
four for compact right-angled chambers. The [control](../../results/compact_allv1_data_20261223.json)
uses four centres in the same compact chamber of dimension eight
and checks all 164 edges and 316 polygons. It also tests the
constraints from exchanging a wall at a face that maximizes
the projection height at its rank.

For a quadrilateral [counting bonds at alternating corners](compact_alternating.md)
forces a second charge when just one adjacent pair of side
walls has an ambient bond. For arbitrary labels some relevant
bonds occur between walls at opposite ends of an edge. The
[control](../../results/compact_qalt1_data_20261223.json) sees
48 quadrilaterals with exactly one ambient bond and 120 with
none. On 46 triangles and 10 quadrilaterals the stated count of
heavy bonds would fail without the exchanges. These checks
give no compact exclusion in dimensions nine or ten.

### An angular LP on the whole chamber

The [angular model](compact_angular_model.md) uses one centre \(z\)
and one common squared height on each polygon. Use the normalization
\[
        \sigma=\frac{-\langle z,z\rangle\,\# V}{\sum_{p}H_p^2}.
\]
Here \(H_p=-\langle z,p\rangle\). Every chamber has \(\sigma>0\),
so a maximum of zero would give an obstruction. This measure
differs from the one at a vertex of maximum height used above.
The two objective values have different meanings.

The [controls](../../results/compact_angctrl1_data_20261223.json)
include the full compact example in dimension eight. All 1,148
corner incidences satisfy the 436 equations, 17,791 inequalities
and 111 larger positive semidefinite blocks in the quadratic field.
The [weighted count](compact_angular_walks.md) decomposes the
common squared heights into nonnegative contributions from
containing faces and applies the elementary face count inside each.
It gives an additional row. Its [control](../../results/compact_dscount1_data_20261223.json)
checks 826 component contributions and the weighted counts of
vertices, edges and polygons.

| Dimension and scope | Variables | Equalities | Scalar inequalities | Maximum of \(\sigma\) |
|---|---:|---:|---:|---|
| [9, all labels](../../results/compact_distance_20261223/n9/ang1lp/result.json) | 6,500 | 561 | 26,762 | [0.904754…](../../results/compact_distance_20261223/n9/ang1lp/soplex/original_check.json) |

The [rational solution and multipliers](../../results/compact_distance_20261223/n9/ang1lp/soplex/result.json)
check against every original row. This LP accepts positive mass
and cannot exclude dimension nine.

For the flag case the [local quadratic check](compact_angular_dual.md)
with the prescribed dual-height tangents and unit polygon weights
[passes](../../results/compact_pinch1_data_20261223.json)
for all connected spherical types of ranks 9 through 12.
Its charge requires the flag property and connectivity at every
vertex. The first [rank recurrence](compact_angular_flag.md)
for arbitrary components with meeting labels two and three
[does not certify any of those dimensions](../../results/compact_flagcert1_data_20261223.json).
A positive local calculation for the connected terms cannot by
itself be used for the whole chamber.

### One simplex for each group of edges

At a vertex group edges ending on the same new wall.
They span a [simplex](compact_angular_groups.md) of dimension
at most four. In the [example in dimension eight](../../results/compact_grpctrl1_data_20261223.json)
this partitions the edges into ten four-dimensional simplexes,
eight tetrahedra and sixteen single edges. It accounts for the
132 triangles as well.

Let \(T\) be the weighted triangle count and \(R\) the weighted
number of oriented heavy exchanges. For total vertex mass one
in dimension nine, the groups give \(9T+4R\le48\).
The [previous optimum](../../results/compact_distance_20261223/n9/grp1lp/separation.json)
has \(T=4\), \(R\) about 7.510, and would need 66.039
after rounding. The same point also fails 10 within-component
and 13 cross-component Gram tests. The
[registered extension](../../results/compact_distance_20261223/n9/grp1lp/registration/result.json)
retains all 561 equations and 26,762 scalar inequalities.
With the simplex and walk constraints there are 8,335 variables,
565 equations and 31,494 inequalities. The
[exact maximum](../../results/compact_distance_20261223/n9/grp1lp/soplex/original_check.json)
decreases to 0.792906 after rounding. This remains a positive
value in the relaxation.

The [direct angle calculation](compact_angular_perspective.md)
uses the two squared hyperbolic sines of the distances to the
sides. Its convexity gives linear constraints on the common
polygon and edge heights. A [second comparison](compact_angular_length.md)
uses the sum of distances along each edge. The
[controls](../../results/compact_arcctrl2_data_20261223.json)
cover regular right-angled data in dimension four and 34,292
scalar or matrix blocks in the measured compact example.
The [first control run](../../results/compact_arcctrl1_failure_20261223.json)
stopped at a missing import in the four-dimensional test.

### Scope of the flag experiments

In dimension eleven the [original angular model](../../results/compact_distance_20261223/n11/ang1lp/result.json)
is restricted to meeting labels two and three.
[SoPlex](../../results/compact_distance_20261223/n11/ang1lp/soplex/result.json)
reached its time limit. The two HiGHS proposals, with
[a sum objective](../../results/compact_distance_20261223/n11/ang1lp/dense1/result.json)
and with the [original objective](../../results/compact_distance_20261223/n11/ang1lp/dense2/result.json),
give no exact certificate.
The [rank recurrence with one energy budget](compact_angular_energy.md)
accounts for the joint energy across all components.
The [first prices](../../results/compact_agener1_data_20261223.json)
do not give a positive bound for all ranks.

### Exact angular certificates in dimensions eleven and twelve

By the least-counterexample reduction only components of types
\(A,D,E\) occur in these two dimensions and there are no triangles.
Use one interior point. Project it to all edges and polygons.
At an edge, the distances from the two endpoints to the projection
add to the edge length. In a polygon, the rays from the projection
to the perpendicular feet divide one full turn. These observations give the
[distance](compact_angular_length.md) and
[angle](compact_angular_perspective.md) inequalities. At a vertex
the heights of the incident walls determine all the projections
at once. The [angular LP](compact_angular_model.md) retains their
quadratic products and the counts of components meeting along
each edge or polygon. The [weighted polygon count](compact_angular_walks.md)
uses the same weights.

Every chamber gives nonnegative variables \(x\) with a
strictly positive coordinate
\(\sigma=\delta\,\#V/\sum_p H_p^2\).
Write \(g_i(x)\ge0\) and \(e_j(x)=0\) for the original rows.
In both dimensions the complete rational certificate has the form
\[
       -\sigma=\sum_i y_i g_i(x)+\sum_j z_j e_j(x),\qquad y_i\ge0 .
\]
This is impossible when \(\sigma>0\). The zero vector itself is
feasible, so the verified maximum is exactly zero.

| Dimension | Columns | Inequalities | Equations | Full proof | Original checks |
|---:|---:|---:|---:|---|---|
| [11](../../results/compact_distance_20261223/n11/arc1lp/registration/result.json) | 7,838 | 56,082 | 534 | [Rational multipliers](../../results/compact_distance_20261223/n11/arc1lp/dense2/exact.json) | [Exact optimum](../../results/compact_distance_20261223/n11/arc1lp/dense2/result.json) |
| [12](../../results/compact_distance_20261223/n12/arc1lp/registration/result.json) | 10,707 | 76,192 | 638 | [Rational multipliers](../../results/compact_distance_20261223/n12/arc1lp/dense1/exact.json) | [Exact optimum](../../results/compact_distance_20261223/n12/arc1lp/dense1/result.json) |

A shorter verification uses only integer multiples of rows.
In each case their sum has zero constant and nonpositive
coefficients in every column. Its coefficient of \(\sigma\)
is strictly negative, giving the same contradiction. In the files
below each pair is a zero-based row number and an integer multiplier
in the indicated list of inequalities or equations. The
[checker](../../scripts/check_compact_angular_bound.py) verifies
the explicit nonnegative unit row for each column, signs of the
multipliers and exact sums of rational coefficients. Its replay
needs only the original LP, its registered inputs and the integer list.

| Dimension | Inequalities used | Equations used | Coefficient of \(\sigma\) | Separate replay |
|---:|---:|---:|---:|---|
| [11](../../results/compact_arc1n11slim1_data_20261223.json) | 6,145 | 407 | \(-1{,}763{,}846\) | [7,838 columns](../../results/compact_arc1n11slim2_data_20261223.json) |
| [12](../../results/compact_arc1n12slim1_data_20261223.json) | 8,326 | 502 | \(-444{,}680\) | [10,707 columns](../../results/compact_arc1n12slim2_data_20261223.json) |

The [first numerical zero in dimension eleven](../../results/compact_distance_20261223/n11/arc1lp/dense1/result.json)
left a positive coefficient. To obtain slack in the coefficient
checks, [the proposal driver](../../scripts/solve_compact_angular_support.py)
gave each column unit weight. It then corrected the coefficients
with the nonnegativity rows, recovering the original objective.
The [joint recurrence](compact_angular_joint.md) with the
[first choices of prices](../../results/compact_agjoint1_data_20261223.json)
was insufficient on disconnected diagrams. The LP can also match
the marginals across edges and around polygons. Independent
geometric review remains pending.

### Further tests in dimension nine

The [labelled incidence test](compact_angular_incidence.md)
uses the complete labelled subdiagrams of the minimal empty
intersection at a vertex. In the
[measured check](../../results/compact_agmark1_data_20261223.json)
all 573 rows hold in dimension eight. The old simplex optimizer
fails 180, with the largest deficit on label-five incidences.
The [polar comparison](compact_angular_polar.md) uses a single
inverse Gram matrix to relate heights of subfaces. The
[two-edge comparison](compact_angular_turn.md) uses
\(\tanh L_i\tanh L_j\ge\cos\theta_{ij}\) when the two edges
do not bound a triangle. The
[combined eight-dimensional check](../../results/compact_polarctrl1_data_20261223.json)
covers 447 equations, 46,418 scalar inequalities and 111 larger
positive semidefinite blocks.

The [first angle and distance trial](../../results/compact_distance_20261223/n9/arc1lp/dense1/proposal.json)
gave about 0.76357 numerically. The
[cold rational solve](../../results/compact_distance_20261223/n9/arc1lp/soplex/result.json)
timed out without either vector. The
[registered extension](../../results/compact_distance_20261223/n9/pol1lp/registration/result.json)
has 10,601 variables, 573 equations and 64,769 inequalities.
Its [first HiGHS run](../../results/compact_distance_20261223/n9/pol1lp/dense1/proposal.json)
also reached the time limit, with no feasibility decision.

At a maximal simplex, the intersection of all minimal empty sets
of supporting and retaining walls is exactly the set of sides.
Otherwise one of the retaining walls can be released to reach
one more vertex, contrary to maximality. The
[intersection calculation](compact_angular_intersection.md)
tests this using pairs of obstructions on at most eight nodes.
In [each unrestricted dimension](../../results/compact_agint1_data_20261223.json)
it forces zero mass on 153 of the 313 marked configurations.
The [component comparison](compact_angular_extension.md)
checks whether a component at one edge can be present at all
the necessary vertices. All 328 measured edges
[have compatible matches](../../results/compact_agext1_data_20261223.json).
Surviving possibilities are necessary data only.

### One measurement for every occurrence

The [first exact upper bound after the polar and two-edge tests](../../results/compact_distance_20261223/n9/pol1lp/upper1/result.json)
is \(33893872727/50000000000\). It is the upper end of a
verified interval starting at zero. The
[numerical point](../../results/compact_distance_20261223/n9/pol1lp/upper1/proposal.json)
near \(0.67748\) has no exact feasibility certificate.

The [edge table](compact_angular_matching.md) identifies the
three measured squares at the two endpoints in the vertex and
simplex descriptions. Its [regression](../../results/compact_matctrl1_data_20261223.json)
checks 328 orientations, using 92 nonzero cells of the table.
The [polygon partition](compact_angular_sizes.md) then gives
separate sums for triangles, quadrilaterals and longer polygons.
They draw from the same available corner weights. The
[measured test](../../results/compact_sizecontrol1_data_20261223.json)
uses 316 polygons with 1,148 corners. Both extensions
retain every parent row, as checked at registration for the
[edge table](../../results/compact_distance_20261223/n9/mat1lp/registration/result.json)
and [polygon partition](../../results/compact_distance_20261223/n9/size1lp/registration/result.json).

For any maximal simplex of dimension at least two, all the
side normals can be projected off the retaining walls once.
Two connected deletions determine the common matrix up to
[one missing entry](compact_angular_completion.md).
The [complete domain calculation](../../results/compact_agfin1_data_20261223.json)
recovers all 18 such simplexes in the known eight-dimensional
chamber. It leaves 1,036 possible marked completions in dimension
nine and 1,187 in dimension ten. For each, the
[side-height matrix](compact_angular_covariance.md) has order
at most five. It determines the weights at every subface by
linear formulas. The [interval check](../../results/compact_agcov1_data_20261223.json)
recovers all 430 measured weights. A nonnegative excess retains
the entire unbounded label range where an upper endpoint becomes
singular.

### What goes wrong when the two ends are independent

The [polygon size LP](../../results/compact_distance_20261223/n9/size1lp/upper1/result.json)
has the verified interval \(0\le\max\sigma\le29378043/50000000\)
in dimension nine. The upper end \(0.58756086\) comes from
rational multipliers checked on the original rows. The numerical
proposal near \(0.58710\) is useful for diagnosing missing constraints.
The [separate penalty trial](../../results/compact_distance_20261223/n9/size1lp/rapid1/result.json)
reached the time limit without a certificate.

Take an edge on no triangle. After releasing a retaining wall
\(r\), one sees the edge in a polygon of at least four sides.
The two lines crossing its ends are disjoint. If \(k_r,l_r\)
are the two corner cosines, this gives
\(L>\operatorname{artanh}k_r+\operatorname{artanh}l_r\).
The [paired calculation](compact_angular_strips.md) applies
this test to every retaining wall. Both ends must give the same
length and the same retained components.

For example, suppose the leaving wall is isolated, the entering
one has label five with it, and the component of the entering
wall is a simple chain. Deleting a neighbor of its marked node
leaves an end segment with \(s\) nodes, including the mark.
Its inverse diagonal at the mark is \(2s/(s+1)\).
The two exchanged walls must still be disjoint after projection
off these reduced retaining walls. Thus
\[
                 \frac{3+\sqrt5}{8}\frac{2s}{s+1}>1.
\]
The inequality first holds at \(s=4\). Each side of the mark must
have at least three nodes. If the mark is terminal, deleting its
only neighbor already fails the test.

For each set of possible reverse types take the total demand
from all types that must use it. This is at most the available
reverse mass. In the [observed failure](../../results/compact_agmatch1_data_20261223.json)
the isolated type alone uses about \(0.99534\) units of common
squared edge height. All admissible reverse types together,
including types other than chains, supply only \(0.18694\).
The numerical vector fails 141 of the 5,733 comparisons by more
than \(10^{-6}\). These differences concern a specific floating
point proposal. The [matching inequalities](compact_angular_transport.md)
themselves hold pointwise before summing over edges.

The [full regression](../../results/compact_hlctrl1_data_20261223.json)
checks these inequalities with the [squared lengths](compact_angular_speed.md),
[common side matrices](compact_angular_images.md) and
[ordinary face counts](compact_angular_census.md) on the same
41 measured vertices. The [retaining component test](compact_angular_branches.md)
allows 1,024 completions in dimension nine and 1,173 in dimension
ten. These numbers give necessary possibilities only. The first
[side-matrix trial](../../results/compact_imctrl1_failure_20261223.json)
treated only one unbounded pair per triangle. The
[corrected regression](../../results/compact_imctrl2_data_20261223.json)
retains a separate excess for every such pair.

### Which groups can occupy one vertex?

After matching the two ends of each edge, a new question remains.
Can the entering walls for different edges coexist? Here are
three ways to use the same observations. The construction does
not prescribe the forest of a vertex.

1. The [retaining components](compact_angular_common.md) on the two
   sides of an edge are the same. The
   [paired counts](../../results/compact_agcommon1_data_20261223.json)
   fall from 40,207 to 36,606 in dimension nine and from 58,005
   to 53,163 in dimension ten. The [lengths](compact_angular_directions.md)
   and the [first and second moments](compact_angular_moments.md) then
   use the same foot of the perpendicular to the edge. In the
   [first test](../../results/compact_mixctrl1_failure_20261223.json)
   the earlier control used an upper bound in place of a measured
   first moment. The [new control](../../results/compact_mixctrl2_data_20261223.json)
   uses brackets for the measured value.
2. Along a [quadrilateral](compact_angular_quadrilaterals.md)
   the two pairs of opposite sides constrain the same lengths.
   If no two successive side walls have a bond, there must
   still be a positive corner cosine after projection.
   The [shared paths](compact_angular_separators.md) account for
   all [120 such quadrilaterals](../../results/compact_pathctrl1_data_20261223.json)
   of the compact example. Of these, 102 have just one positive
   corner cosine.
3. At a vertex \(p\), put \(g_h=(-p\cdot n_h)^2\) for each
   entering wall \(h\). If \(C\) is the old inverse Gram and
   \(u_h\) records the negative products of the new wall with
   the old ones, then two distinct entering walls satisfy
   \[
          \sqrt{g_hg_w}=u_h^\top C u_w-n_h\cdot n_w .
   \]
   In particular \(g_hg_w\le1\) forces the pair to meet. Where
   all the relevant old contacts have labels at most six,
   [conjugation](compact_angular_conjugates.md) restricts the
   possible products. With \(g_h,g_w\le1\), this leaves
   [822 of 37,128 height pairs in dimension nine and 1,082 of
   54,615 in dimension ten](../../results/compact_agconjugates1_data_20261223.json).
   This uses no arithmeticity assumption. The unrestricted
   dihedral tail and disjoint wall distances remain in the parent
   constraints.

The cross term \(u_h^\top C u_w\) is a sum over the old
[components touched by both walls](compact_angular_shared.md).
Each group of edges acquiring one wall uses a disjoint set of
directions. One can therefore read its size and contacts into a
[network](compact_angular_network.md). Each step spends the size
of the group from the rank available and keeps only compatible
later groups. The same paths carry both the ordinary vertex counts
and the vertex energy. At a single vertex the signs of the
conjugates agree for the groups with known \(g_h\le1\).
Thus separate [height classes](compact_angular_classes.md) draw
on disjoint parts of the vertex population.

Finally one can [follow a wall](compact_angular_legs.md) along
an edge that it does not close. Either the edge is long enough,
or the opposite end must supply a compatible record of the same
wall. The [edge check](../../results/compact_agleg1_data_20261223.json)
measures 360 incidences and forces continuation on 302.
The [combined regression](../../results/compact_netctrl1_data_20261223.json)
checks all 1,148 corners, 3,826 equations and 179,292 cone
blocks on the known eight-dimensional chamber. These results
verify the observations on the example. A geometric exclusion
in nine or ten requires a separate certificate on the full model.

### Improving the upper bound in dimension nine

For the [LP with the network of groups](../../results/compact_distance_20261223/n9/nt1lp/result.json)
the [checked interval](../../results/compact_distance_20261223/n9/nt1lp/cover1/result.json) is
\[
           0\le\max\sigma\le\frac{578571274903}{10^{12}} .
\]
The [numerical calculation](../../results/compact_nt1n9pdlp1_20261223.json)
stopped at its time limit. Its proposed value was about
\(0.46924\), and one inequality had a violation exceeding
\(0.0013\). It supplies neither endpoint of the interval.

To recover an upper bound, round the proposed multipliers,
keeping all inequality multipliers nonnegative. Form the
sum of the resulting rows plus the objective \(\sigma\).
A positive coefficient on a nonnegative variable has to be
paid for. Start from the total mass \(m\le1\) and successively
mark any variable bounded above by a nonnegative combination
of variables marked earlier. Read the inequalities in both
orientations only for equations. Work backwards through these
layers, adding enough of the recorded rows to eliminate
all positive coefficients except the one on \(m\). The
[four layers](../../results/compact_distance_20261223/n9/nt1lp/cover1/cover.json)
contain 9,596, 36,694, 5,665 and 1,849 columns. Together with
the total this covers all 53,805 columns. The price of
the correction was \(0.118402607817\). Finally the
[checker](../../scripts/check_compact_angular_cover.py) reads the
[rational multipliers](../../results/compact_distance_20261223/n9/nt1lp/cover1/exact.json)
back and checks the objective against the original LP. The zero
assignment supplies the lower endpoint.

The [two-sided comparisons](compact_angular_balances.md) share
the component energies and the lengths of edges across a common
perpendicular. They also keep a common speed for each
[rectangle of quadrilaterals](compact_angular_rectangles.md).
The [regression in dimension eight](../../results/compact_balctrl1_data_20261223.json)
recovers all 1,148 corners, including 26 rectangles with
128 pairs of edges across the two groups. On the
[strengthened LP](../../results/compact_distance_20261223/n9/bal1lp/result.json)
the same procedure gives the [verified interval](../../results/compact_distance_20261223/n9/bal1lp/cover1/result.json)
\[
       0\le\max\sigma\le\frac{236673809997}{500000000000}
                    =0.473347619994 .
\]
The [candidate](../../results/compact_distance_20261223/n9/bal1lp/transfer2/result.json)
used the named rows of the preceding LP to initialize the solver.
It stopped at 650 seconds with slack about 0.4624. A scalar
inequality was violated by more than 0.0033. No positive lower
bound follows from this vector. The [correction](../../results/compact_distance_20261223/n9/bal1lp/cover1/cover.json)
covers all 61,267 columns, with the total followed by layers of
13,417, 37,460, 8,223 and 2,166. The correction costs exactly
\(0.011924823456\). The [exact certificate](../../results/compact_distance_20261223/n9/bal1lp/cover1/exact.json)
uses the original equations and scalar inequalities. Comparing
these two upper bounds does not determine the change in the
optimum.

The [next angular LP](compact_angular_bounds.md) in dimension
nine has [81,993 variables and 6,557 equations](../../results/compact_distance_20261223/n9/whole1lp/result.json).
The [exact replay](../../results/compact_distance_20261223/n9/whole1lp/verifiedv2/result.json)
leaves 71,192 coordinates and 353,406 scalar inequalities.
The [rescaled system](../../results/compact_distance_20261223/n9/whole1lp/ready/result.json)
passed the second audit. The [solver](../../results/compact_whole1n9transfer1_20261223.json)
reached its 600-second limit at about \(0.45925\) with a scalar
violation exceeding \(0.0017\). The
[correction](../../results/compact_distance_20261223/n9/whole1lp/cover1/cover.json)
covered every column and added \(0.034193516218\) to the rounded
objective coefficient. The [exact check](../../results/compact_distance_20261223/n9/whole1lp/cover1/result.json)
gives \(0\le\max\sigma\le61113365851/125000000000=0.488906926808\).
The previous bound \(0.473347619994\) still holds by retention.
The larger correction explains why this particular certificate
does not improve the bound.

In dimension ten the [same model](../../results/compact_distance_20261223/n10/whole1lp/result.json)
has 107,794 variables and 7,964 equations. The
[replayed reduction](../../results/compact_distance_20261223/n10/whole1lp/verified/result.json)
leaves 94,866 variables and 467,323 scalar inequalities.
The [second audit](../../results/compact_distance_20261223/n10/whole1lp/ready/result.json)
passed. The [numerical proposal](../../results/compact_whole1n10transfer1_20261223.json)
at about \(0.39243\) after 545 seconds violates both an equation
and a scalar inequality. The [first check](../../results/compact_whole1n10cover1_failure_20261223.json)
hit the memory limit. A [fresh check](../../results/compact_whole1n10cover2_20261223.json)
of the same proposal with the larger memory allowance verified the
[rational certificate](../../results/compact_distance_20261223/n10/whole1lp/cover2/result.json)
\[
      0\le\max\sigma\le 593363251993808513/10^{18}.
\]
The [second correction](../../scripts/check_compact_angular_repair.py)
uses the same proposal. Write the objective plus the priced rows as
a constant and a coefficient for each nonnegative variable. A positive
coefficient still needs to be cancelled. Before using the four layers,
move one price at a time. Cap the move so that no nonpositive coefficient
becomes positive, no positive one grows and the coefficient of the total
does not increase. A scalar inequality price must stay nonnegative.
Round the cap down to the price grid. Repeat in reverse and forward
row order, then apply the ordinary correction. Keep the better of
the two results.

These [two sweeps](../../results/compact_distance_20261223/n10/whole1lp/repair1/cover.json)
reduced the number of positive coefficients outside the total from
12,703 to 5,191 and then 4,951. Release the working matrix and
read the original model and certificate afresh. The
[independent arithmetic check](../../results/compact_distance_20261223/n10/whole1lp/repair1/result.json)
gives
\[
  0\le\max\sigma\le 144834771849096071/250000000000000000
      =0.579339087396384284 .
\]
Peak process-tree memory fell from
[5,495,193,600 bytes](../../results/compact_whole1n10cover2_20261223.json)
to [4,404,199,424 bytes](../../results/compact_whole1n10repair1_20261223.json).
Both calculations use the model preceding the extension with
[all sets of released walls](compact_angular_subsets.md).
Neither interval excludes a positive value.

### Improving a certificate with a smaller LP

The [certificate search](../../scripts/solve_compact_angular_refit.py)
starts with an exact upper bound. Reserve one explicit nonnegativity
row for each variable. Let \(q\) be the coefficient vector of
\(\sigma\), and write \(A\) for the rows left after that reservation.
Only the normalization \(1-\mathrm{total}\) has a constant term.
The old prices \(y^0\) on \(A\) and \(u^0\) on the reserved units satisfy
\[
               q+A^\top y^0+u^0=0,\qquad u^0\ge0 .
\]
Split \(A\) into two sets of rows \(F,R\). Let the prices \(w\)
of the first set vary individually. Use \(t y_R^0\) for the rest,
where \(t\ge0\). The new prices on the units must equal
\[
       t(q+u^0+A_F^\top y_F^0)-A_F^\top w-q.
\]
Require this vector to be nonnegative and impose the original signs
on \(w\). For a column outside the support of \(F\) and \(q\)
the expression is simply \(t u^0_j\), so no row is needed there.
Minimize the normalization price. The old certificate is feasible
at \(t=1\). The optimum in this search gives only an upper bound
for the full LP.

Include in \(F\) every remaining row containing the total or
\(\sigma\). Among the other rows touching the resulting columns,
add the 2,048 largest by maximum absolute coefficient on these
columns times absolute old price, omitting zero scores. Use
SoPlex over the rationals. Reconstruct every multiplier and replay
the identity on the original input, including the reserved units.

The [first attempt](../../results/compact_bal1n9refit1_failure_20261224.json)
compared a digest of indented JSON with the canonical digest.
The corrected check verifies the file digest for registration and
the parsed model digest for the certificate. In dimension nine
the [smaller LP](../../results/compact_distance_20261223/n9/bal1lp/refit2/search/result.json)
uses 2,108 individual prices and the scale, with 35,043 inequalities.
The [full replay](../../results/compact_distance_20261223/n9/bal1lp/refit2/result.json)
gives \(0\le\max\sigma<0.47099553\), improving on
\(0.473347619994\) for the same input. Its
[peak process-tree RSS](../../results/compact_bal1n9refit2_20261224.json)
was 2.91 GB. This calculation uses the earlier two-sided comparisons
and is inherited by the stronger models through exact retention.

For dimension ten the [same search](../../results/compact_distance_20261223/n10/whole1lp/refit2/search/result.json)
uses 2,613 individual prices and the scale, with 61,629 inequalities.
The [original LP check](../../results/compact_distance_20261223/n10/whole1lp/refit2/result.json)
improves the upper bound from \(0.579339087396384284\) to below
\(0.52022399\). The [first launch](../../results/compact_whole1n10refit1_deferral_20261224.json)
was deferred before starting the watchdog. The
[5 GB batch](../../results/compact_whole1n10refit2_20261224.json)
peaked at 4.02 GB. The lower bound in both dimensions is still
zero. These certificates do not settle either dimension.

### Tracking two entering walls

The [two partitions across an edge](compact_angular_pairs.md)
and the [crossing inequalities](compact_angular_crossings.md)
bound how many groups of edges can occur together. Their
[measured check](../../results/compact_crsctrl1_data_20261223.json)
compares 369 squares of sums of group weights on the known
compact chamber with the same sums obtained from the partitions.

A useful way to organize the geometry is to fix all the walls
at a vertex and two entering walls. On these \(n+2\) indices
draw an edge whenever deleting its two ends leaves a spherical
set. The [graph](compact_angular_gale.md) is bipartite, with
at most five active indices on either side. Quadrilaterals are
exactly its four-cycles. The [vector identities on the cycles](../../results/compact_aggale1_data_20261223.json)
use the same centre for every occurrence.

The [continuation test](compact_angular_continuation.md)
compares the two contacts after moving along an edge.
A [failed measurement](../../results/compact_agcarry1_failure_20261223.json)
led to a separate [zero-leg calculation](../../results/compact_agcarry3_failure_20261223.json).
At zero radicand the comparison must use only the constant term.
The [corrected check](../../results/compact_agcarry4_data_20261223.json)
passes all 296 measured directions. It fixes some quadrilateral
counts but does not itself delete a pair of types.

The [common Gram test](compact_angular_squares.md) then checks
whether both observations can have the *same* contacts on
overlapping components. In the group with squared heights
at most one the [calculation](../../results/compact_agtwo1_data_20261223.json)
leaves 192 of 207 pairs of types in dimension nine and 243 of
258 in dimension ten. These numbers count candidates. The
[joint frequencies](compact_angular_margins.md) attach three
measurements to an occurrence. The ordinary count and the
projection height on untouched components are unchanged on
reversal. The vertex height is allowed to vary. The
[full control](../../results/compact_mrgctrl1_data_20261223.json)
checks 4,015 equations and 232,439 blocks, including the
matrix extension. All 41 measured pairs are in the domain
of groups with at least three marks, of which 28 are also
in the domain of small heights. In this example the pairs
leave no untouched components. The nonzero contribution from
such components in other chambers needs its own checks.

### How much can a few long edges pay?

At a vertex \(p\), measure the distance to each wall \(h\)
not containing \(p\). Write \(g_h=\sinh^2 d(p,h)\).
There is [at most one wall](compact_angular_unique.md) satisfying
either \(g_h\le1/4\) or \(\tanh L_i\le1/2\) on an edge acquiring
\(h\). Two such walls would have to share an old component.
The Gram on the touched components would be singular, but
one real conjugate makes it positive definite. The
[separate arithmetic calculation](../../results/compact_agtiny1_data_20261223.json)
also checks the version about two short edges in ranks through
ten. Its prism example explains the threshold \(1/2\).

This has a simple use in the LP. One group of edges can have a
shortfall from the baseline \(1/2\). Its contacts also give
lower bounds on the lengths of edges outside the group, all
of which can be added at once. The [measured calculation](../../results/compact_agclose2_data_20261223.json)
in dimension eight has 123 wall distances at 41 vertices,
34 vertices with a close wall and 56 short oriented edges.
In dimensions nine and ten respectively, 69 and 78
[records](compact_angular_close.md) of a possible close group
are available with exact contact data. In both dimensions
the lower bound on the sum of their speeds and those of the
remaining directions exceeds \(n/2\) by at least \(0.3420131\)
on these records. Single edges and the unbounded labels
of triangles have separate inequalities.

A [direct calculation](compact_angular_mean.md) gives a useful
uniform version. For every compact Coxeter chamber of dimension
\(n\ge7\), at every vertex,
\[
                  \sum_i\min\{\tanh L_i,2/3\}\ge n/2.
\]
The [rational check](../../results/compact_agmean1_data_20261223.json)
checks 21 sets of constants and gives a surplus of at least
\(234037/750000\) at all 41 vertices of the known example.
This is particularly useful in dimensions nine and ten. At a
meeting pair of label at least four we can delete both directions
and apply the inequality again in their common face. That face
is Coxeter of dimension at least seven and the remaining lengths
are unchanged.

The [opposite corner comparison](compact_angular_span.md) applies
to every polygon with at least five sides. It uses both ends
of each edge together with a vertex separated from both of
them. Its [exact check](../../results/compact_agspan1_data_20261223.json)
uses 80 pairs on 16 polygons of the example, as well as a
regular right pentagon. These are tests of geometric
constraints. No exclusion follows from a measured check alone.

### One edge and each subset of its retained walls

For an edge exchanging walls \(i,j\), choose any subset \(R\)
of the common walls. Project the two normals off \(R\), with
squares \(a,b\) and product \(-q\). Let \(M,M_i,M_j\) be
the squared projection heights of the same centre off the walls
in \(R,R+i,R+j\). Then
\[
                 M\le\frac{a M_i}{a+q}+\frac{b M_j}{b+q}.
\]
The [determinant proof](compact_angular_projection.md) projects both
normals once more, this time off the projected centre. The
remaining space is Euclidean. The Gram determinant and the
square of the difference of the two normal heights give the row.
One can use \(q=1\) for disjoint exchanged walls and a lower
bound from any shared contacts in the meeting case. The
[exact check](../../results/compact_agproject1_data_20261223.json)
uses 164 edges of the eight-dimensional example and 128 subsets
on each, with five prices per comparison. It also records 810
coefficient tables for dimension nine and 960 for dimension ten.

There is a second useful simplification. Record a group of
directions acquiring one wall whenever one squared speed
\(\tanh^2 L_i\) is below \(2/5\). For a pair of these groups
the path between their contacts can force marks on the
[intervening nodes](compact_angular_separation.md). Then
[sort the bounds](compact_angular_order.md) before summing
any increasing function of the speeds. At every vertex the
[calculation](../../results/compact_agorder1_data_20261223.json)
gives
\[
 \sum_i\tanh^2(L_i/2)\ \ge\
 \begin{cases}
    5221300229/5000000000 & n=9,\\
    2342553399/2000000000 & n=10.
 \end{cases}
\]
In particular a farthest vertex cannot have mutually orthogonal
edge directions. At a general vertex the Euclidean norm uses
the inverse Gram of the directions, so the same scalar comparison
alone does not suffice.

The [combined model](compact_angular_bounds.md) uses these two
comparisons, the opposite corners and the close group simultaneously.
The [measured lift](../../results/compact_boundcontrol3_data_20261223.json)
on the compact chamber in dimension eight satisfies 5,417 equations
and 293,979 scalar and matrix conditions on 61,034 coordinates.
The additional rank-dependent inequality after deleting a heavy
bond requires \(n\ge9\). The eight-dimensional check does
not use that inequality.

### What the newer constraints measure

At every vertex list the entering walls responsible for the shortest
edges. The [initial segment test](compact_angular_prefix.md) keeps
up to three of these walls and bounds every continuation at once.
The [exact sums](../../results/compact_agprefix1_data_20261223.json)
improve the preceding lower bounds on \(\sum_i \tanh^2(L_i/2)\)
to \(1.0740573071\) in nine dimensions and \(1.2010739608\)
in ten. The [retained-component test](compact_angular_retentions.md)
applies a length comparison to both orientations of an edge.
It uses the components unchanged by the exchange to compare the
same sums at both ends. Its [measured check](../../results/compact_agretained1_data_20261223.json)
covers all 328 directed edges of the known compact chamber.

The common face counts give a second way to check the LP.
The [angle sums](compact_angular_curvature.md) determine two
signed volume tests through degree four. They use the
[same face counts](compact_angular_links.md) as the polygon
constraints. The [measured check](../../results/compact_aglinks2_data_20261223.json)
includes all 1,411 nonempty faces, counting the chamber itself.
The [area inequalities](compact_angular_areas.md) distinguish
the components of each retaining set. To use the varying
projection heights in these counts, [apply the face identities
inside each face](compact_angular_weighted.md), with a single
nonnegative walk weight throughout that face. The
[separate check](../../results/compact_agweighted1_data_20261223.json)
reconstructed 69 positive weights from the projected heights and
checked 3,432 weighted polygon incidences.

The [combined extension](compact_angular_subsets.md) uses the
[product criterion](compact_angular_product.md)
and [last-edge inequalities](compact_angular_poles.md) to test all
sets of released walls using the same triangle observations.
The [shorter last-edge proof](compact_angular_omitted.md#a-shorter-proof-of-the-last-edge-inequalities)
uses the slope of the omitted wall. For nonadjacent vertices
of a polygon the [directional comparison](compact_angular_sperner.md#a-comparison-without-a-maximum)
keeps the squared component perpendicular to the angle bisector.
The [combined check](../../results/compact_subsetcontrol1_data_20261223.json)
on the compact example measures 10,127 sets of at least two
directions at the 41 vertices. It passes all 7,405 equations
and 316,659 scalar or matrix conditions over the quadratic field.
These arguments apply in either unrestricted dimension.
In dimension nine the [registered extension](../../results/compact_distance_20261223/n9/sub1lp/registration/result.json)
retains all 6,557 equations and 388,707 inequalities of its parent.
The [new input](../../results/compact_distance_20261223/n9/sub1lp/result.json)
has 90,011 variables, 9,350 equations and 424,342 inequalities.
The first [two rounds](../../results/compact_distance_20261223/n9/sub1lp/faces2/result.json)
inferred 7,293 and 213 additional equations. This checkpoint was
incomplete.

The [new order of elimination](../../scripts/order_compact_angular_model.py)
puts the new local variables first, in increasing order of the number
of rows containing them, and preserves the preceding order among
old variables. This reduces the number of rows that acquire large
expressions for a shared marginal during substitution. Undoing the
[permutation](../../results/compact_distance_20261223/n9/ordsub1lp/result.json)
restores the original input byte for byte. The [retention check](../../results/compact_distance_20261223/n9/ordsub1lp/registration/result.json)
independently verifies all the equations and cones.

| Dimension nine | First round | Next batch | Result of the last batch |
|---|---:|---:|---|
| Original order | [7.40 GB](../../results/compact_sub1n9lpfaces1_20261223.json) | [8.17 GB](../../results/compact_sub1n9lpfaces2_20261223.json) | Two rounds completed |
| New order | [3.47 GB](../../results/compact_ordsub1n9lpfaces1_20261223.json) | [4.02 GB](../../results/compact_ordsub1n9lpfaces2_20261223.json) | Three rounds completed and stability checked |

The figures measure peak process-tree RSS in decimal GB. Different
pivots can expose different redundant equations. With the new order
the three rounds added 7,418, 200 and 6 equations. The
[stable face checkpoint](../../results/compact_distance_20261223/n9/ordsub1lp/faces2/result.json)
has equality rank 12,920. A face checkpoint alone cannot authorize
a solver run.

The [full pass](../../results/compact_distance_20261223/n9/ordsub1lp/pass1/result.json)
left 77,091 variables and 388,067 scalar inequalities.
[Replay from the registered input](../../results/compact_distance_20261223/n9/ordsub1lp/verified/result.json)
and the [audit after scaling](../../results/compact_distance_20261223/n9/ordsub1lp/ready/solver_ready.json)
passed. The [numerical run](../../results/compact_ordsub1n9transfer1_20261223.json)
stopped at 540 seconds. The proposal had \(\sigma\) about 0.10671,
total mass about 0.44654 and an equation residual exceeding 0.083.
Its zero normalization price did not certify a zero maximum. The
largest dual residual exceeded 0.009 on the count of rank-six
retaining sets.

The [seven layers of corrections](../../results/compact_distance_20261223/n9/ordsub1lp/repair1/cover.json)
covered all columns, but the last layer cost more than 4.88.
The resulting [verified upper bound](../../results/compact_distance_20261223/n9/ordsub1lp/repair1/result.json)
of 4.892586953063 is weaker even than the normalization bound of one.
By retention the [earlier certificate](../../results/compact_distance_20261223/n9/bal1lp/cover1/result.json)
still gives \(0\le\max\sigma\le0.473347619994\).
This computation does not decide whether the new rows decrease the
optimum.

Two further attempts on the same input explain why a numerical
zero is inconclusive. The [first restricted solve](../../results/compact_distance_20261223/n9/ordsub1lp/rows1/progress.jsonl)
attained one, but its proposed point violated 51,806 omitted rows.
The second round reached its time limit. The
[face-count correction](../../results/compact_distance_20261223/n9/ordsub1lp/facesprice1/prices.json)
instead used the original full LP proposal. It kept the signed
errors in the face counts until the last step.

Here is the latter calculation. For a cost \(\sum_r c_r S_r\)
on the ordinary counts, put
\[
 b_j=\sum_{k=0}^j {j\choose k}c_{n-k},\qquad
 d_i=\sum_{j=i}^{n-i}(\lambda-b_j).
\]
The cost is \(\sum b_j h_j\) and \(S_n=\sum h_j=\sigma\).
By symmetry the difference between \(\lambda S_n\) and the
cost is \(\sum_i d_i g_i\). Write \(a_0=1\) and let \(a_i\)
be the existing lower bounds in \(g_i\ge a_i g_0\) for \(i>0\).
It suffices to take the smallest \(\lambda\) with
\(d_i\ge0\) for \(i>0\) and \(\sum a_i d_i\ge0\).
The [checker](../../scripts/check_compact_angular_face_prices.py)
uses the corresponding rational multipliers on the symmetry
equations and the lower bounds. A final estimate
\(\sigma\le t\,\mathrm{total}+r\sigma\) gives an upper bound
when \(r<1\). The smallest of four values of \(r\) exceeded
1.29, so this correction supplied no certificate.

### Surplus facets and their incidences

For each face subtract its dimension from its number of facets.
The [surplus argument](compact_angular_surplus.md) gives a
proposed minimum of four for the chamber in dimensions nine and
ten, and for every facet in dimension ten. Its geometric step
uses the incompatibility of two five-wall minimal empty sets.
The extra wall retaining a nine-dimensional facet supplies the
same inverse Gram estimate for both remaining product types.

Passing to a facet reduces the surplus by exactly the number of
other facets disjoint from it. This gives lower bounds on \(g_2\)
and lets us count incidences crossing any fixed surplus cutoff.
Only existing columns are used. The
[measured check](../../results/compact_surcontrol1_data_20261224.json)
uses all 1,411 faces of the compact eight-dimensional example.
There were 12,114 evaluations of the new rows on individual
supporting faces. This control tests the counting formulas.
The geometric exclusions still require independent author review.

The [generator](../../scripts/run_compact_angular_surplus.py)
checks the parent source bindings and retains the original
objective. The two registrations check every parent row.

| Dimension | Variables | Added equations | Added inequalities | Registration |
|---|---:|---:|---:|---|
| 9 | 90,011 | 10 | 749 | [Ordered parent](../../results/compact_distance_20261223/n9/sur1lp/registration/result.json) |
| 10 | 119,702 | 27 | 1,210 | [Reordered during registration](../../results/compact_distance_20261223/n10/sur1lp/registration/result.json) |

Registration alone gives no optimization result. The two models
inherit the upper bounds proved on their respective parents.

In dimension ten the [first two rounds](../../results/compact_distance_20261223/n10/sur1lp/faces1/result.json)
of exact reduction found 8,369 and 199 implied equations. The
[third round and stability test](../../results/compact_distance_20261223/n10/sur1lp/faces2/result.json)
found six more. Together with the original equations they have
rank 15,730. The [equivalence check](../../results/compact_distance_20261223/n10/sur1lp/pass1/progress.jsonl)
accounts for all 565,928 scalar inequalities. Removing 17,078
constant rows and 26,242 duplicates leaves 522,608 inequalities
on 103,972 variables. The [fixed-point audit](../../results/compact_distance_20261223/n10/sur1lp/pass1/fixed_point_audit.json)
found no further reduction. The [batch](../../results/compact_sur1n10lppass1_20261224.json)
peaked at 7.60 GB of process-tree RSS.
The [replay from the original input](../../results/compact_distance_20261223/n10/sur1lp/verified/result.json)
reconstructed every original coordinate. The
[audit after scaling](../../results/compact_distance_20261223/n10/sur1lp/ready/result.json)
and [preflight](../../results/compact_distance_20261223/n10/sur1lp/ready/solver_ready.json)
passed. The [export](../../results/compact_sur1n10lpexport_20261224.json)
peaked at 8.84 GB.

### Choosing more rows for an exact certificate

In the [smaller LP for the multipliers](#improving-a-certificate-with-a-smaller-lp),
let \(b_F\) be the constants in the selected rows and write
\(v=q+u^0+A_F^\top y_F^0\). The dual of this smaller problem is
\[
 \max q^\top x,\quad x\ge0,\quad v^\top x\le0,\quad
 A_F x+b_F\ge0 ,
\]
with equality for the selected equations. Indeed the coordinates of
\(x\) are the multipliers on the column inequalities. The inequality
for \(v\) is the condition on the common scale \(t\). Columns omitted
from the smaller problem are assigned zero. In particular the old
solution yields a rational test point for the selected rows. It can
violate many of the remaining constraints.

The [row selection routine](../../scripts/solve_compact_angular_separation.py)
identifies rows and variables by name across extensions. It first
checks the entire old multiplier identity on the new input. It then
checks each candidate point on every row, using exact residuals.
For a violated row divide the magnitude of the failure by the
largest absolute coefficient of a variable. Add rows in descending
order of this quantity. This choice affects speed only.

Enlarging \(F\) preserves every previous upper certificate. For a
newly selected row \(i\), simply set \(w_i=t y_i^0\). The reconstructed
unit prices stay unchanged. After an improvement the checker restores
the full vector of prices and tests it on the registered input.
Only a point satisfying every original row supplies a lower bound.
Until then the lower bound is zero. A maximum of zero would exclude
the chamber because its measured \(\sigma\) is strictly positive.

In dimension ten the [initial test point](../../results/compact_distance_20261223/n10/sur1lp/gen1/initial.json)
failed 4,582 rows, although it passed all the surplus rows. The
[first search](../../results/compact_distance_20261223/n10/sur1lp/gen1/search1/result.json)
added 2,871 face and incidence rows together with up to 512 violated
rows. SoPlex reached 120 seconds without a rational solution.
The [second search](../../results/compact_sur1n10gen2_20261224.json)
added just 128 violated rows per round.

| Round | Individual prices | Upper bound rounded up | Violations of the full LP | Of these, surplus rows |
|---|---:|---:|---:|---:|
| [1](../../results/compact_distance_20261223/n10/sur1lp/gen2/round1.json) | 2,741 | 0.51963294 | 4,646 | 2 |
| [2](../../results/compact_distance_20261223/n10/sur1lp/gen2/round2.json) | 2,869 | 0.51498472 | 4,975 | 6 |
| [3](../../results/compact_distance_20261223/n10/sur1lp/gen2/round3.json) | 2,997 | 0.51481461 | 5,533 | 28 |

The [full rational replay](../../results/compact_distance_20261223/n10/sur1lp/gen2/result.json)
certifies \(0\le\max\sigma<0.51481461\). No surplus row has a
nonzero price in this certificate. The improved bound comes from
changing the other prices. A smaller upper bound can coexist with
more violations because each new optimum may be attained by a
different point of the smaller LP.

In dimension nine the [initial point](../../results/compact_distance_20261223/n9/ordsub1lp/gen1/initial.json)
violated 2,213 rows. The [search](../../results/compact_ordsub1n9gen1_20261224.json)
again added 128 prices per round. The last column counts violations
outside the selected rows. In every round the selected rows all passed.

| Round | Individual prices | Upper bound rounded up | Violations of the full LP |
|---|---:|---:|---:|
| [1](../../results/compact_distance_20261223/n9/ordsub1lp/gen1/round1.json) | 2,236 | 0.470247853 | 2,553 |
| [2](../../results/compact_distance_20261223/n9/ordsub1lp/gen1/round2.json) | 2,364 | 0.468856726 | 5,655 |
| [3](../../results/compact_distance_20261223/n9/ordsub1lp/gen1/round3.json) | 2,492 | 0.468709220 | 5,626 |
| [4](../../results/compact_distance_20261223/n9/ordsub1lp/gen1/round4.json) | 2,620 | 0.468709215 | 5,979 |
| [5](../../results/compact_distance_20261223/n9/ordsub1lp/gen1/round5.json) | 2,748 | 0.468709214 | 6,101 |

The [full rational replay](../../results/compact_distance_20261223/n9/ordsub1lp/gen1/result.json)
gives \(0\le\max\sigma<0.46870922\). The last two rounds together
improved the bound by less than \(6\cdot10^{-9}\). These computations
determine neither maximum. Both lower bounds use the zero vector.

#### Using several numerical proposals before an exact solve

The [simplex guide](../../scripts/solve_compact_angular_guide.py)
keeps the row \(v^\top x\le0\) fixed while it adds violated rows
and reuses the basis. Include the units on **every** column of
the original LP in the formula for \(v\), even if the selected
constraints do not touch that column. Later rows may use it.
The normalization \(1-\text{total}\ge0\) is always selected,
so the remaining rows have zero constant.

Suppose \(S\) is a set of added rows. In the exact search each
price in \(S\) is free to vary independently, subject to its
original sign condition. The recomputed row uses
\[
               v'=v+A_S^\top y_S^0 .
\]
On the selected constraints \(A_Sx\ge0\) for inequalities and
\(A_Sx=0\) for equations. Hence \(v'^\top x\le0\) implies
\(v^\top x\le0\). Equivalently, for a price \(t\ge0\) on the
old aggregate, add \(t y_S^0\) to the separate prices on \(S\).
This expresses the same certificate in the new variables.

A numerical dual helps choose \(S\). One can also select a row
whose old price times its slack is positive, since moving that
row tightens the aggregate at the current point. The choice need
not capture the entire numerical improvement. Only the rational
search and its check against the full input can establish a bound.

In the [dimension-nine trial](../../results/compact_ordsub1n9guide1_20261224.json)
the first numerical solution suggested 512 rows. The
[next simplex solve](../../results/compact_distance_20261223/n9/ordsub1lp/guide1/guide.json)
reached the time limit after 246,487 iterations. We kept the first
selection. Of the 512 additional prices, 63 were nonzero in the
[rational solution](../../results/compact_distance_20261223/n9/ordsub1lp/guide1/round1.json).
The corresponding point satisfied all 3,260 selected rows and
violated 6,694 others. The [full exact check](../../results/compact_distance_20261223/n9/ordsub1lp/guide1/result.json)
certifies \(0\le\max\sigma<0.46757298\). This improvement came from
choosing a different set of rows on the same input. It leaves open
whether any positive value is feasible.

### Sharing edge and polygon measurements

The [next construction](../../scripts/run_compact_angular_incidence.py)
keeps the same variables. An oriented edge records the distances
from its two ends to one projection. Their sum is the edge length.
The [endpoint comparison](compact_angular_endpoint_prices.md) uses
the lower bound on that length from both descriptions of the edge.
The [polygon comparison](compact_angular_unequal.md) uses the difference
of the two side distances and a full turn about the projected centre.
Grouping corners by the components at the vertex or by the length of
the polygon must give the same sums of angles and widths. A
[marked component](compact_angular_marked_turns.md) of the polygon's
retaining diagram persists at all of its corners.

The two incidence arguments count long corners forced by
[products of two simplices](compact_angular_four_three.md) and by
[edges transverse to a simplex](compact_angular_transverse.md).
The [measurement check](../../results/compact_inccontrol2_data_20261224.json)
uses 328 oriented edges, 316 polygons and 1,148 corners. It found
two product faces in the eight-dimensional chamber. The transverse
test used 34 directions across 18 simplices. Its forced count was
zero on this example. The check therefore does not test a strictly
positive demand for that inequality.

The [first check](../../results/compact_inccontrol1_data_20261224.json)
used an upper estimate for the direction term \(D\) in the marked
polygon test. In the form with nonnegative slack the coefficient
of \(D\) is positive. The second check uses a lower estimate at all
492 nonright corners. Thus passing the test implies the inequality
with the actual \(D\) on this example. The generated rows have the
same hashes in both checks. Independent geometric review is pending.

The [nine-dimensional](../../results/compact_distance_20261223/n9/inc2lp/registration/result.json)
and [ten-dimensional](../../results/compact_distance_20261223/n10/inc2lp/registration/result.json)
registrations check exact retention of the surplus model. The
column order changes to eliminate the polygon size measurements
first. Both inputs keep all 26 feature coordinates.

| Dimension | Variables | Inherited equations | Added equations | Inherited inequalities | Added inequalities |
|---|---:|---:|---:|---:|---:|
| [9](../../results/compact_distance_20261223/n9/inc2lp/result.json) | 90,011 | 9,360 | 450 | 425,091 | 23,204 |
| [10](../../results/compact_distance_20261223/n10/inc2lp/result.json) | 119,702 | 11,812 | 568 | 565,928 | 28,404 |

These checks establish that the earlier LP upper bounds carry over.
Registration alone gives no improvement and does not authorize a
solver launch.

The [reduction](../../scripts/fold_compact_angular_faces.py) combines
several proofs that inequalities hold with equality. Work modulo
the equations of the new input. If \(\sum_{i\in S}y_i g_i=0\)
with \(y_i>0\) and all \(g_i\ge0\), every \(g_i\) in the sum
vanishes. A second positive sum that vanishes modulo these rows
can be made zero by adding a signed combination of them. Now add
a large enough multiple of the first identity to make all the
coefficients on \(S\) positive again. Check the combined identity
on the new input before using any of the implied equations.

In dimension nine the [first pass](../../results/compact_distance_20261223/n9/inc2lp/fold1/result.json)
recovered 7,623 such equations and detected one more. It sets the
walk-weighted count of seven-faces of type
\(\Delta^4\times\Delta^3\) to zero. The
[weight vanishes on a disconnected support](compact_angular_four_three.md#linear-inequalities),
so the ordinary number of these faces need not vanish.
The [second pass](../../results/compact_distance_20261223/n9/inc2lp/fold2/result.json)
verified one positive combination of 10,880 rows, checked 7,624
implied equations and found no further equations by this procedure.
The rank rose from 8,733 to 13,378. The
[fixed-point reduction](../../results/compact_distance_20261223/n9/inc2lp/pass1/result.json)
leaves 76,633 variables and 410,081 inequalities. In addition
to solving the equations it drops 16,315 constant rows and
21,899 positive multiples of other rows. The [chain replay](../../results/compact_distance_20261223/n9/inc2lp/verified/result.json)
and [audit after rescaling](../../results/compact_distance_20261223/n9/inc2lp/ready/solver_ready.json)
passed on the same frozen input.

The [numerical search](../../results/compact_distance_20261223/n9/inc2lp/guide1/guide.json)
started from the previous 3,260 prices. Its first point violated
6,224 rows. The [exact calculation](../../results/compact_distance_20261223/n9/inc2lp/guide1/round1.json)
added 640 prices and used 127 of them with nonzero coefficients,
including three comparisons of unequal side distances.
The [check on the original input](../../results/compact_distance_20261223/n9/inc2lp/guide1/result.json)
gives \(0\le\max\sigma<0.46646561\). The point attaining the
upper bound in the smaller calculation violates 9,288 original
rows. Only the zero point supplies a verified lower bound here.

#### Counting the whole chamber

The [chamber count](compact_angular_counts.md) gives another
strictly positive quantity to test. With the ordinary face counts
\(S_j\) a chamber has \(S_0/S_n=1/v\) and \(S_0/S_1=1/m\), where
\(v,m\) are its vertex and facet counts. A price proving \(S_0=0\)
would suffice even if the LP allowed \(S_n>0\).

The [price search](../../scripts/solve_compact_angular_counts.py)
checked three identities in each dimension against the original
model. For the first two take reciprocals and round up to obtain
necessary vertex and facet counts.

| Dimension | Columns checked | Upper bound for \(S_0/S_n\) | Upper bound for \(S_0/S_1\) | Minimum vertices | Minimum facets |
|---|---:|---:|---:|---:|---:|
| [9](../../results/compact_distance_20261223/n9/inc2lp/counts1/result.json) | 90,011 | \(12222307/934003560\) | \(1/13\) | 77 | 13 |
| [10](../../results/compact_distance_20261223/n10/sur1lp/counts1/result.json) | 119,702 | \(75863385336737766721/8784983329736032916280\) | \(1/14\) | 116 | 14 |

In both dimensions the third identity gave only the trivial
upper bound of one on the share with \(n+4\) facets. In dimension
ten the searches for 15 facets and for at least 20 facets reached
the time limit without an exact certificate. In dimension nine,
\(9v=2f_1\) makes \(v\) even, so the first identity actually
requires at least 78 vertices. These are bounds in
the proposed models. They give no examples or claims of optimality.

#### Two further comparisons

The [ridge count](compact_angular_ridges.md) gives at least
\(d\) nonright ridges on every face of dimension \(d\ge5\).
In dimension five we count acute polygon corners along paths
of nonright ridges. In higher dimensions a facet either loses
a bond or forces an orthogonal splitting. The two walls
released at a nonright ridge belong to one connected component
of the retaining diagram before release. Thus even the marked
inequalities use only the existing counts.

The [length comparison](compact_angular_coshes.md) bounds
the product of the hyperbolic cosines of the two edge lengths
at a polygon corner. A second version sums around the polygon
so that each angle also contributes at its neighboring corners.
Neither family adds variables.

The [example check](../../results/compact_agridges2_data_20261224.json)
computed the projected products for 6,026 incidences directly.
Of these, 1,575 were negative. The minima of the nonright ridge
counts in dimensions five through eight were 5, 7, 8 and 10.
In particular the coefficient five is attained in the example.
The length check grouped 1,148 corners by polygon, testing the
comparison on 168 quadrilaterals and 16 longer polygons.
The [generator](../../scripts/run_compact_angular_ridges.py)
gave 65 ridge and 896 length inequalities in dimension nine,
and 100 and 1,132 in dimension ten. This tests the formulas
on one chamber. The proof of uniform coverage is separate.
The [first control](../../results/compact_agridges1_data_20261224.json)
predates a correction to the dimension index used to compare
the registration with the parent arrays. The second control
gave the same checks and row hashes for all three dimensions.

The registrations in [dimension nine](../../results/compact_distance_20261223/n9/ridge1lp/registration/result.json)
and [dimension ten](../../results/compact_distance_20261223/n10/ridge1lp/registration/result.json)
verified retention of every incidence constraint and all 26
feature coordinates. The [first model](../../results/compact_distance_20261223/n9/ridge1lp/result.json)
has 449,256 inequalities and the [second](../../results/compact_distance_20261223/n10/ridge1lp/result.json)
has 595,564. The registrations contain no optimization result.

In dimension nine the [positive combination](../../results/compact_distance_20261223/n9/ridge1lp/fold1/result.json)
recovered all 7,624 implied equations. The [reduction](../../results/compact_distance_20261223/n9/ridge1lp/pass1/result.json)
removed 13,378 variables, 16,316 constant rows and 21,900 positive
multiples. The [replay from the original model](../../results/compact_distance_20261223/n9/ridge1lp/verified/result.json)
verified a fixed point with 76,633 variables and 411,040 inequalities.
The [export](../../results/compact_distance_20261223/n9/ridge1lp/ready/solver_ready.json)
verified the inverse identities and repeated the fixed-point
audit after conditioning.

The [next search](../../scripts/solve_compact_angular_cold.py)
uses a fresh simplex presolve on each enlarged auxiliary LP.
It keeps the prices on all 26 feature equations and all 961
new inequalities independently adjustable. The first two
[numerical rounds](../../results/compact_distance_20261223/n9/ridge1lp/cold1/guide.json)
gave approximately \(0.466466\) and \(0.465830\). The third
ran out of time after 256,513 iterations. It supplied no prices.
In the [rational search](../../results/compact_distance_20261223/n9/ridge1lp/cold1/round1.json),
1,731 old rows with zero price in both the previous certificate
and the selected numerical proposal went back into the aggregate.
Another 1,750 rows gained individual prices. Of 4,904 individual
prices, 41 nonzero ones come from the new length comparisons.
Every new ridge comparison has price zero.

The [full rational check](../../results/compact_distance_20261223/n9/ridge1lp/cold1/result.json)
on the original 90,011 columns gives
\(0\le\max\sigma<0.46524546\). The optimizing point of the
smaller calculation passes all selected constraints but violates
14,347 rows of the original LP. The lower bound comes from the
zero vector. This comparison changes both the geometric constraints
and the set of adjustable prices, so it does not isolate how much
of the improvement depends on the length comparisons.

#### Which eight-faces can occur

The [eleven-facet argument](compact_angular_eleven.md) uses the
minimal empty sets of sides to force a disjoint pair in every
eight-face of surplus three. In the [resulting diagram](compact_angular_disjoint_child.md)
the eleven original side walls are all orthogonal to the walls
retaining the face. Three vertices and the midpoint of a segment
then require at least seventeen facets in any nine-dimensional
parent. Thus a nine-face with thirteen facets has no disjoint pair,
and a ten-face with fifteen facets has at most one. Apply the
[two published pair results](compact_angular_disjoint_child.md#the-whole-chamber-and-the-two-published-inputs)
only to the entire chamber. This gives at least 14 facets in
dimension nine and 16 in dimension ten under the proposed lift.
The argument leaves the larger numbers of facets open.

The [seven-face count](compact_angular_product_counts.md) shows
how to count the two product facets of such an eight-face without
counting their common exterior vertex twice. Each product has
20 vertices and one associated vertex outside all products.
Two products share that vertex precisely when they belong to
the same eleven-facet eight-face. With \(P\) products and \(L\)
such eight-faces this gives \(v\ge21P-L\) in the whole chamber.
The proof treats the weights on proper faces separately.

#### Two comparisons without a facet cutoff

The [sector comparison](compact_angular_sectors.md) cuts each polygon
into right triangles using the perpendicular feet of the common
centre. The two triangles at a corner give one turn. Their
different leg lengths give a correction to the bound on this
turn, using the same width as the edge calculation.

The [sign calculation](compact_angular_signs.md) orients every edge
by one random linear function in the Klein chart. On an \(m\)-face
the sum of the squared differences between the numbers of ascending
and descending edges is \(8f_2-m(m-2)f_0\). This holds for each
generic orientation by counting polygon minima and maxima.
The Gram matrix of the projected directions bounds the expectation
of the same sum from below. The Schur product theorem applies to
each odd power in the arcsine series. The resulting inequalities
use the existing face counts and component energies. Neither
comparison requires a new variable or a bound on the number of
facets. Independent geometric review is pending.

The [four controls](../../results/compact_agchildren1_data_20261224.json)
use the stored eight-dimensional chamber. The 41 vertices have
32 direction partitions of type \(4,3,1\) and nine of type
\(4,4\). Its two product facets have one common exterior vertex.
The sector check uses all 1,148 polygon corners. The sign check
recovers 69 supports, including the empty set. It verifies the
diagonal bound before taking tangents on 67 positive-dimensional
faces at each of two centres. The example has no nine-dimensional
parent, so these measurements cannot check those restrictions.

The [extension driver](../../scripts/run_compact_angular_extension.py)
binds these measurements and the four proofs to the input. Each
registration checked the full set of parent equations and cones
and all 26 feature coordinates.

| Dimension | Variables retained | New equations | New inequalities | Total equations | Total inequalities |
|---|---:|---:|---:|---:|---:|
| [9](../../results/compact_distance_20261223/n9/child1lp/registration/result.json) | 90,011 | 17 | 3,875 | 9,827 | 453,131 |
| [10](../../results/compact_distance_20261223/n10/child1lp/registration/result.json) | 119,702 | 26 | 4,798 | 12,406 | 600,362 |

The [dimension-nine](../../results/compact_distance_20261223/n9/child1lp/result.json)
and [dimension-ten](../../results/compact_distance_20261223/n10/child1lp/result.json)
registrations establish retention. The upper bounds above carry
over by inclusion.

In dimension nine the [first pass](../../results/compact_distance_20261223/n9/child1lp/fold1/result.json)
left more implied equations to check. The
[second pass](../../results/compact_distance_20261223/n9/child1lp/fold2/result.json)
completed the positive combination. The
[exact reduction](../../results/compact_distance_20261223/n9/child1lp/pass1/result.json)
used 7,645 implied equations. It eliminated 13,401 variables,
16,384 constant rows and 21,954 positive multiples. The
[replay from the frozen input](../../results/compact_distance_20261223/n9/child1lp/verified/result.json)
left 76,610 variables and 414,793 inequalities. The
[audit after conditioning](../../results/compact_distance_20261223/n9/child1lp/ready/solver_ready.json)
confirmed the fixed point.

#### Keeping the rational certificate small

The [new calculation](../../scripts/solve_compact_angular_grid.py)
rounds the prices to multiples of \(10^{-16}\), leaving every
geometric coefficient intact. A price rounded in either direction
may invalidate the dual identity. To repair it, first bound every
column in terms of columns from earlier stages, starting with the
total mass. Work backwards through the stages. Pay for a positive
residual by adding a multiple of a bounding row, rounding the
payment up. Only earlier columns can acquire a new positive
residual. Finally adjust the normalization price and use the
nonnegativity rows to obtain exact equality in every column.

The [numerical proposal](../../results/compact_distance_20261223/n9/child1lp/grid1/guide.json)
ran out of time after 199,756 iterations. It supplied no additional
prices. The [rational calculation](../../results/compact_distance_20261223/n9/child1lp/grid1/round1.json)
used 4,904 inherited prices, including all 26 feature equations,
and 3,890 individual new prices. Two new rows served as explicit
unit inequalities. Of the new individual prices, 151 are nonzero.
All are sector comparisons. The last rounding left 1,696 columns
requiring payment. After repair the
[original LP check](../../results/compact_distance_20261223/n9/child1lp/grid1/result.json)
gives
\[
     0\le\max\sigma\le
          \frac{4652421560588733}{10^{16}}<0.46524216 .
\]
The previous bound was \(0.46524546\), rounded up.
The smaller LP's maximizing point violates 14,428 original rows.
Only the zero point gives the lower bound above. The new upper
bound still does not exclude a compact nine-dimensional chamber.

#### Using all directions that maximize at a vertex

Choose one random linear functional in a bounded Klein chart.
On each face it picks a unique maximum almost surely. At a vertex
the set of directions that pick it has a computable size in the
hyperbolic tangent metric. This size factors over the components
of the vertex diagram. To transfer a lower bound to the chart,
put the same fraction of directions in two opposite spherical
caps along the projected centre axis, where the density is least.
The [polar angle argument](compact_angular_polar_cost.md) gives
one inequality for every face dimension from two up. Its linear
form needs only the existing component and pair counts.

Three further comparisons use the same centre and heights.
The [sign moments](compact_angular_higher_signs.md) count the
directions in which some incident edges rise and others fall.
The [quadrilateral argument](compact_angular_opposites.md)
relates the distances between both pairs of opposite sides.
For every meeting wall pair with label at least four, the
[projection to their common face](compact_angular_descent.md)
retains all surviving edge directions. In dimensions nine and
ten the projected chambers have dimensions seven and eight.
The height ratio on each is at most \(2395/2689\) and \(8/9\),
respectively, under the proposed mean length lemma.

The [four controls](../../results/compact_agmore1_data_20261224.json)
check 10,127 choices of vertex and face on the stored example.
The sign and polar calculations use 1,206 faces of dimension at
least two. The opposite-side test uses 672 edge incidences of
168 quadrilaterals. The two marked six-faces check the transfer
of the measurements. The length lemma only applies from dimension
seven, so the control uses it on the whole eight-dimensional chamber.

| Dimension | Polar angles | Sign moments | Opposite sides | Mean length and height |
|---:|---:|---:|---:|---:|
| 9 | 225 | 588 | 259 | 6 |
| 10 | 255 | 678 | 296 | 6 |

The [dimension-nine registration](../../results/compact_distance_20261223/n9/more1lp/registration/result.json)
retained all 90,011 columns, 9,827 equations and 453,131 inequalities.
The [dimension-ten registration](../../results/compact_distance_20261223/n10/more1lp/registration/result.json)
retained all 119,702 columns, 12,406 equations and 600,362 inequalities.
Both keep all 26 feature coordinates. The
[first model](../../results/compact_distance_20261223/n9/more1lp/result.json)
now has 454,209 inequalities and the
[second](../../results/compact_distance_20261223/n10/more1lp/result.json)
has 601,597. Independent geometric review is pending.

In dimension nine the [new reduction](../../results/compact_distance_20261223/n9/more1lp/pass1/result.json)
retained 76,610 variables and 415,871 inequalities. The
[replay](../../results/compact_distance_20261223/n9/more1lp/verified/result.json)
and [post-conditioning audit](../../results/compact_distance_20261223/n9/more1lp/ready/solver_ready.json)
passed. The [numerical proposal](../../results/compact_distance_20261223/n9/more1lp/grid1/guide.json)
reached its time limit. All 1,078 new prices were still available
individually in the [rational search](../../results/compact_distance_20261223/n9/more1lp/grid1/round1.json)
alongside 8,794 inherited ones. After exact payment for rounding
errors, four opposite-side rows and one height row have nonzero
prices among the additions. The [full certificate](../../results/compact_distance_20261223/n9/more1lp/grid1/result.json)
gives
\[
 0\le\max\sigma\le
       \frac{21694241736952102107}{46630000000000000000}
       <0.46524216 .
\]
The improvement in the certified upper endpoint is less than
\(1.6\cdot10^{-12}\). The maximizing point of the smaller LP
violates 14,667 original rows. The calculation leaves the optimum
of the full LP undetermined.

#### Why the two weights stop working

In dimension nine consider the local angular and length sums
\(A,E\) of the [tail argument](compact_angular_tail.md). To prove
nonnegativity of \(A+\lambda E\) at every vertex, a single ratio
\(\lambda\) has to pass both of the following local tests.

| Diagram | Wall heights at the limit \(H=1,\ \delta=0\) | Necessary ratio |
|---|---|---:|
| \(A_1^9\) | all \(1/3\) | \(\lambda<0.96\) |
| \(A_3^3\) | all \(1/\sqrt{30}\) | \(\lambda>1.4\) |

These tests are limits of local timelike data. They show the
obstruction to a pointwise proof by this sign test alone. They
do not assert the existence of a chamber with either vertex.

The [edge correction](compact_angular_overlap.md) counts an isolated
retaining wall with a plus sign when the exchanged wall touches
it and a minus sign otherwise. At the other endpoint a single
contact cancels, while two contacts force an extra term in the
length estimate. For edges with four retaining components this
corrects the sign in both tests at \(\lambda=1/2\). An additional
term handles exchanged walls that meet.

The [ordinary face comparison](compact_angular_ordinary_caps.md)
counts one maximum on each face before applying the common
normalization. It bounds \(f_q/f_0\) from below for
\(3\le q\le n-2\). The [projected sign estimate](compact_angular_projection_signs.md)
uses the higher odd powers in the arcsine expansion and the
inclusion relations between connected walk supports. It gives a
term that can remain positive as \(\sigma\) tends to zero.

The [initial measurements](../../results/compact_agproj1_data_20261224.json)
include the two rational interval tests above, 328 oriented
edges of which 92 have at least one shared isolated wall, 8,938
vertex and face incidences and 47 component matrices. The
[first registration failed](../../results/compact_proj1n9lp1_failure_20261224.json)
because an ordinary face inequality reused an earlier row name.
The new name distinguishes the polar comparison from the census.
The [repeated controls](../../results/compact_agproj2_data_20261224.json)
returned identical measurements.

| Dimension | Shared walls | Ordinary face counts | Sign variance | Total inequalities |
|---:|---:|---:|---:|---:|
| [9](../../results/compact_distance_20261223/n9/proj2lp/registration/result.json) | 18 | 166 | 7 | 454,400 |
| [10](../../results/compact_distance_20261223/n10/proj2lp/registration/result.json) | 22 | 216 | 9 | 601,844 |

The [nine-dimensional](../../results/compact_distance_20261223/n9/proj2lp/result.json)
and [ten-dimensional](../../results/compact_distance_20261223/n10/proj2lp/result.json)
models retain every earlier constraint and column. Registration
alone does not measure the effect on the optimum. Independent review
of the proposed geometric argument remains open.

#### Testing the remaining two dimensions

In dimension nine the [reused face proof](../../results/compact_distance_20261223/n9/proj2lp/fold1/result.json)
combines 10,905 original inequalities with positive coefficients.
It verifies 7,645 implied equations. Together with the old equations
these have rank 13,401. The [exact pass](../../results/compact_distance_20261223/n9/proj2lp/pass1/progress.jsonl)
removes 16,384 constant inequalities and 21,954 duplicate inequalities.
The [audit](../../results/compact_distance_20261223/n9/proj2lp/pass1/fixed_point_audit.json)
leaves 76,610 variables and 416,062 scalar inequalities at a fixed
point. The [replay](../../results/compact_distance_20261223/n9/proj2lp/verified/result.json)
starts with the 90,011 original variables. The [audit after conditioning](../../results/compact_distance_20261223/n9/proj2lp/ready/fixed_point_audit.json)
and [preflight](../../results/compact_distance_20261223/n9/proj2lp/ready/solver_ready.json)
passed. The reduction preserves feasibility in both directions and
supplies no new bound on its own.

There are two different ways to enlarge an auxiliary LP.

* Add rows that a candidate violates. The
  [previous search](../../results/compact_distance_20261223/n9/more1lp/grid1/round1.json)
  proposed 600 such rows. Transferring only the previous individual
  prices does not add those rows. The [new search](../../scripts/solve_compact_angular_bundle.py)
  also carries the proposed indices by row name. It can group
  other violated inequalities by family, orienting equations
  toward the violation and scaling each row by a positive power
  of two or its reciprocal. A price on a sum is expanded into prices
  on the original rows before the full check.
* Add coordinates that a proposed proof fails to cover. The
  [coordinate test](compact_angular_columns.md) starts with the
  support of a trial point and tests every row. If the restricted
  problem forces zero, lift its prices and check every omitted
  column. A positive residual identifies a coordinate to include
  next. Conversely, a positive point extended by zeros and verified
  on all original rows would settle that these constraints alone
  cannot force zero.

The [first grouped search](../../results/compact_distance_20261223/n9/proj2lp/bundle1/round1.json)
tested the old trial on the new dimension-nine input. Of the 14,669
violations, 602 were priced individually and 14,067 entered 280 sums.
The [auxiliary solve](../../results/compact_distance_20261223/n9/proj2lp/bundle1/search1/result.json)
reached its time limit without returning either rational vector.
The [full check](../../results/compact_distance_20261223/n9/proj2lp/bundle1/result.json)
verified the inherited price vector and the zero point on the new
model. The upper bound remains \(21694241736952102107/46630000000000000000\).
No improvement or optimum follows from this run.

The [coordinate search](../../results/compact_distance_20261223/n9/proj2lp/columns1/result.json)
started with 1,153 coordinates from the previous auxiliary trial.
In eight rounds every restricted support vanished by sign propagation.
On the [eighth support](../../results/compact_distance_20261223/n9/proj2lp/columns1/round8.json)
of 9,553 coordinates the resulting price vector had five positive
residuals outside the support. All five were counts of four-faces.
The next support includes them. Until all outside residuals are
nonpositive, this zero certificate is restricted to that support.

The [continuation](../../results/compact_distance_20261223/n9/proj2lp/columns2/result.json)
forced every coordinate to vanish on a
[support of size 40,753](../../results/compact_distance_20261223/n9/proj2lp/columns2/round16.json),
with 1,234 positive residuals outside it. Adding 2,000 coordinates
changed the result. On the [next support](../../results/compact_distance_20261223/n9/proj2lp/columns2/round17.json),
30,361 coordinates including ordinary vertex mass survived the sign
test. The projected LP passed the size limit of 2,200,000 nonzero
terms during assembly. No solver was run on this support.
The [smaller test](compact_angular_screen.md) begins with the
ordinary rows and adds violated rows on these surviving columns.
A proof of zero must still cover every omitted coordinate. A
positive trial must satisfy every omitted row.

The [first assembly](../../results/compact_distance_20261223/n9/proj2lp/screen1/round1.json)
read 7,847,395 terms using a table of 608,013 distinct rational
coefficients including zero. The selected problem exceeded a limit
of 250,000 terms. With a larger allowance the
[first solve](../../results/compact_distance_20261223/n9/proj2lp/screen2/round1.json)
used 398,270 terms on 10,079 variables. It found a rational point
with positive ordinary mass and 289 nonzero coordinates. Substitution
in the original model found 1,547 violated rows. The
[next solve](../../results/compact_distance_20261223/n9/proj2lp/screen2/round2.json)
added 1,200 of these rows, together with every surviving term they
contain. It reached the time limit without an exact vector. A
[longer attempt](../../results/compact_proj2n9screen3_failure_20261224.json)
hit its one GiB process-tree limit. Neither run gives a certificate
for the projected support or for the full LP.

A third test [works in ordinary vertex units](compact_angular_bounded.md).
An entry with only negative occurrences in a row apart from already
bounded positive terms is bounded as well. Iterating this rule
identifies a collection of coordinates bounded by multiples of
\(\sigma\). Searching for combinations of the corresponding rows
avoids dividing individual measurements by the total squared height.
A certificate for any resulting comparison still has to hold on
the whole original input.

On the dimension-nine projection model the
[selection](../../results/compact_distance_20261223/n9/proj2lp/bounded1/selection.json)
found 13,025 coordinates bounded by ordinary mass. It used 23,872
rows directly and 320 more by matching outside terms. The
[three identities](../../results/compact_distance_20261223/n9/proj2lp/bounded1/result.json)
were checked on all 90,011 original columns. The first two give
\[
  S_0\le\frac{24478981}{2464899840}S_9,\qquad
  S_0\le\frac1{14}S_1.
\]
Consequently the model requires at least 101 vertices, hence 102
since the sum of the vertex degrees is even, and at least 14 facets.
The third comparison gives only the trivial bound of one on the
share with fourteen facets. The exact optima here concern the
chosen price supports alone. The next geometric argument gives
a stronger lower bound on the number of vertices.

#### From edge lengths to ordinary face counts

The [centre comparison](compact_angular_centres.md) gives a limitation
of reweighting the same local observations at many centres. The
vertex heights admit a unique centre minimizing their sum of squares.
As \(\sigma\) tends to zero at this centre, the change in normalized
directions has mean square at most \(\sigma\) under the new weights.
If locations are otherwise independent of all observations in the
limiting relaxation, the change of weights alone cannot remove a
feasible local distribution.

The proposed alternative uses the same ordinary measurements at the
two ends of an edge and on the faces containing them. The
[normalized wall products](compact_angular_transport_moments.md)
and [marked component pairs](compact_angular_transport_pairs.md)
record which component contributes to the energy at a vertex.
The [edge inequalities](compact_angular_carriers.md) use the number
of components retained at both ends. The [face polynomial](compact_angular_face_series.md)
then gives all ordinary incidence sums and signed angle sums by two
substitutions, including the triple product previously estimated
in degree six. The [section argument](compact_angular_sections8.md)
uses a tree of facets and the projection of heavy pairs. Its
conditional exclusion of a tree in dimension ten requires minimality.
Only unconditional rows apply to the unrestricted dimension-ten model.
The [entry count](compact_angular_sections8.md#how-disjoint-facets-constrain-the-next-two-dimensions)
has a simple starting point. Each vertex of a facet has one edge
leaving it. An outside vertex receives at most four of these
edges, since they all acquire the same new wall. In two special
cases the possible recipients of multiple edges are determined
by the original wall normals. The resulting proposed minima use
the inherited restrictions on products and disjoint pairs.

| Dimension | Arbitrary face | Whole compact Coxeter chamber |
|---:|---:|---:|
| 8 | 40, or 60 with at least twelve facets | 41 |
| 9 | 88, or 108 with at least fourteen facets | 120 |
| 10 | No additional assertion | 212 |

The last column uses the published disjoint-facet input only in
dimensions nine and ten. The eight-dimensional example has eleven
facets and 41 vertices. Its count alone does not test the inequalities
for eight-faces with at least twelve facets. These proposals await
independent geometric review. The number of vertices has no upper
cutoff in either remaining LP.

The [joint control](../../results/compact_agordm1_data_20261224.json)
uses all 1,411 nonempty faces of the eight-dimensional chamber
and 69,871 nested pairs, including equal pairs. It compares
1,608 flag coefficients and 1,608 angle coefficients. The latter
are checked against products of the same reflection-flat tables.
At two distinct interior centres the transport tests use all 164
edges and 1,205 faces of dimensions two through seven. The active
graph has ten edges and one tree. Its development has 13 facets,
12 nonright ridges and 74 vertices. The regression also checks 70
projections in the two heavy sections. These tests do not replace
a proof of the universal inequalities.

The [joint construction](../../scripts/run_compact_ordinary_lift.py)
adds the ordinary moments, marked pairs, face counts, carrier
inequalities and section inequalities to each projection model.
Both registrations check that all old variables, equations and
inequalities survive with their original coefficients. The counts
include the nonnegativity rows for individual variables.

| Dimension | New variables | New equations | New inequalities | Total variables | Total equations | Total inequalities |
|---:|---:|---:|---:|---:|---:|---:|
| [9](../../results/compact_distance_20261223/n9/ordm1lp/registration/result.json) | 2,194 | 1,646 | 7,192 | 92,205 | 11,473 | 461,592 |
| [10](../../results/compact_distance_20261223/n10/ordm1lp/registration/result.json) | 3,777 | 2,882 | 12,206 | 123,479 | 15,288 | 614,050 |

The [nine-dimensional input](../../results/compact_distance_20261223/n9/ordm1lp/result.json)
and [ten-dimensional input](../../results/compact_distance_20261223/n10/ordm1lp/result.json)
both retain all 26 feature prices. Registration does not settle
whether these additional constraints force zero ordinary mass.

In dimension nine the [first reduction](../../results/compact_distance_20261223/n9/ordm1lp/fold1/result.json)
found 43 more implied equations. The [second reduction](../../results/compact_distance_20261223/n9/ordm1lp/fold2/result.json)
combined 10,991 inequalities to infer 7,688 equations in total.
The [verified rank](../../results/compact_distance_20261223/n9/ordm1lp/fold2/progress.jsonl)
increased from 9,217 to 13,912. The search for further forced
equations stopped at closure. The [next pass](../../results/compact_ordm1n9lppass1_deferred_20261224.json)
was deferred before launch with 4.46 GB of RAM available. The
additional 9 GB reserve was chosen for this large job. The
full reduction, its replay and the audit after conditioning are
still required before solving the enlarged model.

The [column order experiment](../../results/compact_distance_20261223/n9/ordm1lp/order1/result.json)
puts less frequent variables first in elimination. The same 19,161
equations then have rank 13,912, with 697,210 terms in the full
substitution map. The experiment counts 23,337,299 visits to
substitution terms before collecting equal variables. This is a
cost measurement. The order experiment does not authorize solving.
The [assembly program](../../scripts/run_compact_ordered_lift.py)
orders the columns of a fresh extension by how many original rows
contain each variable, breaking ties by the number of equations
and then by the original position. The objective and all rows use
names. A separate registration compares the two models by measure
and monomial. A support expressed in the old indices is no longer
a support in the new indices.

#### Comparing volumes two dimensions apart

The [divergence argument](compact_angular_divergence.md)
uses the same height function on a face and on every one of its
facets. Integrating twice bounds the face volume by a sum over its
ridges. The same ridge lies in several such faces. All the boundary
terms there use projections of one gradient. For instance, with
seven orthogonal retaining walls there are 21 pairs of released
walls, yet the sum of the first boundary terms is at most six.
The [linear formulation](compact_angular_divergence.py) allocates
the available energy among the seven directions, keeping one
allocation for every target type. In other ranks the construction
uses every direction in the same way. These proposed rows do
not enter the two registrations above.

The [eight-dimensional check](../../results/compact_agflux1_data_20261224.json)
tests 6,558 incidences between even faces and their ridges. It
recomputes the normalized volumes by multiplying angle tables and
checks the signed forms on all 1,411 faces. Keeping these exact
volumes, a rational choice of auxiliary energies, allocations and
boundary terms satisfies all 4,114 rows. This verifies consistency
on the example without numerically integrating a particular centre.
The same construction generates 7,970 rows in dimension nine and
20,864 in dimension ten before adding the individual nonnegativity
conditions. Its geometric proof awaits independent review.

#### Closing the comparison at polygons

The [polygon calculation](compact_angular_planar.md) uses the same
height on every edge. The sum of the two endpoint contributions
over the boundary of a polygon is at most its area plus its energy
integral. At each vertex a lower bound on those contributions uses
the ordinary wall moments already measured there. This connects the
area in the face series to the moments used to bound edge lengths.
It also connects the area to the energy used for four-faces.

The [joint check](../../results/compact_agplane1_data_20261224.json)
uses 316 polygons and 492 corners within individual components at
each of two distinct interior centres. The wall moments are the
actual ones at each centre. For the energy integral the check uses
the same rational auxiliary values as the volume experiment.
All 95 polygon rows pass at both centres. The construction adds
146 inequalities in dimension nine and 239 in dimension ten without
additional variables beyond the volume comparison. The dihedral
charge accounts for the entire unbounded range by subtracting the
ordinary share of the limiting tag on the first marked occurrence.

The [dimension-nine registration](../../results/compact_distance_20261223/n9/plane1lp/registration/result.json)
checks the combined polygon and volume extension against all 11,473
equations and 461,592 inequalities of its parent. The [new input](../../results/compact_distance_20261223/n9/plane1lp/result.json)
has 95,814 variables, 11,978 equations and 472,812 inequalities,
including the individual unit rows. The [assembly](../../results/compact_plane1n9assemble1_20261224.json)
and [registration](../../results/compact_plane1n9register1_20261224.json)
used separate batches. The first writes the canonical input by
reading each parent row once. The second independently reads both
complete models for the comparison.

The [first dimension-nine reduction](../../results/compact_distance_20261223/n9/plane1lp/fold1/progress.jsonl)
checks the 7,688 earlier implied equations on the enlarged input.
They raise its rank from 9,722 to 14,417. The [next pass](../../results/compact_distance_20261223/n9/plane1lp/fold2/progress.jsonl)
incorporates 33 more equations and raises the rank to 14,441.
It finds 42 further equations in 21 pairs. Each pair forces a
triangle angle variable to vanish because its upper bound is zero.
The [third pass](../../results/compact_distance_20261223/n9/plane1lp/fold3/progress.jsonl)
incorporates all 42 equations, of which 21 are independent.
The search stabilizes at rank 14,462 after verifying 7,763
implied equations with a positive combination of 11,067 rows.
The [full reduction](../../results/compact_distance_20261223/n9/plane1lp/pass1/progress.jsonl)
then removes 16,596 constant and 22,851 duplicate inequalities.
The [fixed-point audit](../../results/compact_distance_20261223/n9/plane1lp/pass1/fixed_point_audit.json)
passes with 81,352 variables and 433,365 inequalities.
Separate chain replay, conditioning, a second audit and preflight
are required before solving the model.

The [packed reader](../../scripts/fold_compact_angular_packed.py)
constructs one rational row at a time. It uses hashes to find
possible opposite rows and compares their coefficients exactly.
Every free variable still has a nonnegativity row. Any negative
unit forces a further reduction. In the absence of negative units,
only a homogeneous row with all negative coefficients can cancel
against units. These tests cover the same scalar cases as the
ordinary search. General positive linear dependencies can remain.
The [first](../../results/compact_plane1n9fold1_20261224.json)
and [second](../../results/compact_plane1n9fold2_20261224.json)
batches recorded peaks of 3.54 GB and 498 MB of resident memory
under different levels of system memory pressure.
The [third batch](../../results/compact_plane1n9fold3_20261224.json)
ran with a one GiB limit and peaked at 496 MB.
The [full pass](../../scripts/prepare_compact_angular_packed.py)
writes the reduced rows in order and reads them by offset in
the ordinary exact verifier and audit. It produced a complete
reconstruction map and a standard reduction proof. The
[watchdog](../../results/compact_plane1n9packedpass1_20261224.json)
recorded 531 seconds and 744 MB of peak process-tree RSS.

The [supplementary replay](../../results/compact_distance_20261223/n9/plane1lp/packedreplay1/result.json)
rebuilt all 494,675,082 bytes of the target from the registered
input and the saved proof. It used the original pass checker on
each source row, recovered all 95,814 original coordinates, and
repeated the fixed-point audit. Its [watchdog](../../results/compact_plane1n9packedreplay1_20261224.json)
recorded 756 MB peak process-tree RSS. This additional check
leaves the production replay and conditioning requirements in place.

The [dimension-ten assembly](../../results/compact_distance_20261223/n10/plane1lp/assembly.json)
has 133,026 variables, 16,431 equations and 643,557 inequalities.
The [registration](../../results/compact_distance_20261223/n10/plane1lp/registration/result.json)
retains all 123,479 previous variables, 15,288 equations and
614,050 inequalities. It also preserves all 26 feature prices.

The [joint positivity test](compact_angular_positive.md) requires at
once positive ordinary vertex mass, chamber mass, inverse height
moment and total volume and energy in every even dimension from
two through the dimension of the chamber. For any actual chamber
one common positive rescaling makes each of these finitely many
quantities exceed a prescribed threshold. This leaves the numbers
of faces and the diameters unrestricted. Only the sums over all
retaining types are required to be positive.

The first trials use the earlier dimension-nine projection model.
There the two required measurements are vertex mass and chamber
mass. Each auxiliary problem retained all 26 feature equations
and had exact optimum one. The last column counts failed equations
and inequalities after substitution in the full input.

| Trial | Variables | Constraints | Nonzero coordinates | Violated rows |
|---|---:|---:|---:|---:|
| [First](../../results/compact_distance_20261223/n9/proj2lp/positive1/round1.json) | 13,132 | 32,838 | 434 | 964 |
| [Second](../../results/compact_distance_20261223/n9/proj2lp/positive2/round1.json) | 17,004 | 37,038 | 396 | 2,257 |
| [Third](../../results/compact_distance_20261223/n9/proj2lp/positive2/round2.json) | 17,928 | 38,288 | 508 | 3,808 |
| [Fourth](../../results/compact_distance_20261223/n9/proj2lp/positive3/round1.json) | 18,532 | 39,236 | 743 | 7,234 |

Each step added 350 violated rows with their full supports.
The next point obeyed those rows but violated others. These
trials give neither a feasible point for the full input nor an
exclusion. The [first batch](../../results/compact_proj2n9positive1_20261224.json)
and [second batch](../../results/compact_proj2n9positive2_20261224.json)
both stayed below one GiB of process-tree resident memory.

In dimension ten the [first trial](../../results/compact_distance_20261223/n10/sur1lp/positive1/round1.json)
on the surplus model used 18,052 variables and 40,430 constraints.
The point had 493 nonzero coordinates and violated 833 original
rows. Adding 500 of those rows gave a [second trial](../../results/compact_distance_20261223/n10/sur1lp/positive2/round1.json)
with 22,585 variables and 45,424 constraints. Its point had
546 nonzero coordinates and violated 2,477 original rows.
Both auxiliary optima were exactly one. In both dimensions,
adding rows changed the support of the candidate. The number
of violations therefore need not decrease with each solve.
The [third dimension-ten trial](../../results/compact_distance_20261223/n10/sur1lp/positive3/round1.json)
included 1,200 further rows and used 33,302 variables and 57,316
constraints. Its exact auxiliary optimum was again one. The
point had 1,018 nonzero coordinates and violated 8,595 rows.
In particular none of the positive trials settles feasibility
on the complete inputs.

#### Counting polygons with the same retaining type

The [corner and area inequalities](compact_angular_polygon_types.md)
use a polygon's full retaining type. A triangle needs two corners
with short paths in the vertex diagram. A quadrilateral needs one.
In an \(m\)-gon, the required count is at least \(5-m\), a linear
function even when triangles and quadrilaterals are counted
together. Two further linear bounds use the area estimates at
three, four and five sides. All of them use existing variables.

The [joint control](../../results/compact_agptype1_data_20261224.json)
checks 358 inequalities on the eight-dimensional example, using
316 polygons, 1,148 corners and 164 edges. The polygon areas in
units of \(2\pi\) sum to \(387/10\). The proposed rows number 599
in dimension nine and 1,271 in dimension ten. The subsequent
partition extension includes these inequalities. Their effect
on the LP and their independence from the full system remain open.

#### Passing from a face to its facets

At a vertex, group edges according to the wall that enters at
their other ends. Restricting to a facet deletes one direction
from those groups. A partition \((2,1)\) gives two occurrences
of \((1,1)\) and one of \((2)\). The [facet equations](compact_angular_flag_groups.md)
match this count to the ways to delete one retaining wall of
the facet. They hold in every dimension from three to the
ambient dimension. At polygons they recover the same triangle
and quadrilateral counts as the original census.

There is a second comparison along the same flags. The
[volume inequality](compact_angular_flag_volume.md) bounds
even-dimensional face volumes below by products of the
projected heights of the original walls at vertices. A
recurrence on subsets sums all orders of projection. Linear
inequalities relate the resulting higher powers to the
wall moments already used in the edge comparisons.

The [joint control](../../results/compact_agflagjoint1_data_20261224.json)
uses 10,455 vertex incidences on positive-dimensional faces
of the eight-dimensional example. It finds 132 triangles,
168 quadrilaterals and 16 pentagons. The volume test uses two
actual interior centres. For each of \(A_4,B_4,D_4,F_4,H_4\)
it compares the recurrence to direct expansion in all 24 orders.
The table counts rows before the individual nonnegativity rows.

| Dimension | Partition and incidence rows | Polygon rows | Volume and moment rows | New variables |
|---:|---:|---:|---:|---:|
| 8 | 2,287 | 358 | 8,064 | 2,399 |
| 9 | 4,431 | 599 | 11,644 | 4,293 |
| 10 | 8,933 | 1,271 | 17,502 | 7,947 |

The [dimension-nine assembly](../../results/compact_distance_20261223/n9/flagjoint1lp/assembly.json)
combines these constraints with the volume input. Its 100,107
variables occur in 14,511 equations and 491,246 inequalities,
including nonnegativity. The [registration](../../results/compact_distance_20261223/n9/flagjoint1lp/registration/result.json)
checks all 95,814 parent coordinates, 11,978 equations and 472,812
inequalities, keeping the full set of 26 feature prices.

#### Which face counts are independent

The [inverse formulas](compact_angular_partition_projection.md)
use two operations. Deleting a direction acts by differentiation
after a triangular change of variables. At each dimension the
integration constants count exactly the partitions without
singletons. The vertex totals determine the coefficient of the
all-singleton term after the change of variables. In the ordinary
face counts, the same deletion of retaining walls gives a finite
formula for all odd dimensions in terms of the even ones.

Every original inequality still applies, including the signs of
the reconstructed quantities. This is important already for the
partition \((2,1,1)\), whose coefficient contains a negative
multiple of the count for \((2,2)\). The [checker](../../scripts/check_compact_partition_projection.py)
tests both the explicit inverse and uniqueness by triangular
elimination. This calculation by itself cannot strengthen the LP.

On the [known example](../../results/compact_agprojection8v1_data_20261224.json)
the formulas recover 1,361 coordinates by direct comparison
with counts on all 1,411 faces, including the whole chamber.
The [dimension-nine test](../../results/compact_agprojection9v1_data_20261224.json)
checks all 14,511 equations and 491,246 individual inequalities
of the assembled input, preserving all 26 feature equations and
accounting for the sign of each of the 2,863 omitted variables.
The explicit substitution leaves 97,244 variables. It makes
4,429 equations and 40 inequalities identities. The number of
nonzero coefficients falls only from 8,458,052 to 8,447,437.
The reconstruction simplifies the equations but can introduce
many terms in the remaining rows. The frozen input is unchanged.
The [dimension-ten calculation](../../results/compact_agprojection10v1_data_20261224.json)
checks the two families separately from the full assembly.
It determines 5,468 coordinates and verifies 6,964 equations.

#### One inscribed ball for all the wall heights

Choose the centre of a largest inscribed ball. The walls it
touches form a connected diagram because their normals have a
positive linear combination along the timelike centre. The
[inradius argument](compact_inradius_moments.md) gives
\(\sinh^2 r\ge1/232\) from the contacts in this diagram. Thus
every wall height at this centre has the same positive lower
bound relative to the norm of the centre.

The [proposed inequalities](compact_angular_inradius.py) compare
the ordinary counts with their height-weighted counterparts. For
each pair of component types they use three moments of one scalar,
the squared hyperbolic secant of the distance to the vertex.
Only the second moment is new. Testing its two-by-two moment
matrix in rational directions gives linear constraints. Each
vertex, edge and face observation must use the same centre.
The inradius bound does not give a uniform positive lower
bound for the normalized objective.

The [exact control](../../results/compact_agincenter1_data_20261224.json)
checks all 55 choices of nine of the eleven walls in the known
example. At the maximizing centre nine walls touch the ball and
\(\sinh^2 r=(762+421\sqrt5)/305561\). The check evaluates
7,684 proposed equations and inequalities. It uses the actual
wall heights and face volumes. For the energy integral it uses
the rational upper assignment from the divergence check.
This does not evaluate the integral itself.

| Dimension | Additional pair moments | Equations | Inequalities before individual signs |
|---:|---:|---:|---:|
| 8 | 119 | 23 | 7,661 |
| 9 | 162 | 27 | 10,797 |
| 10 | 215 | 30 | 15,446 |

The measurements use the facet and volume extension as their
parent. The [combined model](#one-length-at-the-two-ends) below
includes this family in its dimension-nine registration. The
[ordinary lift driver](../../scripts/run_compact_ordinary_lift.py)
reads the proof location from the module. For these measurements
the module is `inradius` and its parent is `flagjoint1lp`.

#### Two wall heights through the face incidences

For each connected component of the retaining walls of a face,
form the matrix of products of the original wall heights.
The [deletion rule](compact_angular_face_moments.md) tracks
two marked walls as long as they remain connected. Deleting
an outside wall leaves their component unchanged. Deleting
an inside wall can split it. Products in different components
are never needed for a connected target. This gives a matrix
version of Euler's equation and linear tests of positive
semidefiniteness for the weighted differences of face counts.
One scalar at each rank keeps the contribution of every bond
of label at least five, even if its component splits.

The [walk capacity comparison](compact_angular_walk_capacity.md)
uses the same weights to count how many directions and corners
remain available after fixing a face. The [control](../../results/compact_agfacemom1_data_20261224.json)
compares 2,205 marked incidence forms with a direct count of
68,460 incidences in the known chamber. The capacity check
covers 1,205 faces. Both use the exact same incenter.

| Dimension | Matrix rows | Capacity rows | Added variables |
|---:|---:|---:|---:|
| 8 | 5,823 | 1,997 | 998 |
| 9 | 9,621 | 3,377 | 1,746 |
| 10 | 15,126 | 5,264 | 2,848 |

#### Lower bounds from the neighbours of a vertex

In a two-face or four-face take the convex hull of a vertex and
all its neighbours on that face. The [corner simplex argument](compact_angular_ears.md)
bounds overlaps and gives a positive lower bound on total volume
per vertex in ordinary units, independently of the centre.
The same short edges must be used on all incident faces.
If any edge has \(\tanh L<1/5\), every other edge from the
vertex has \(\tanh L>9/10\). Otherwise the four smallest values
are at least \(0.200,0.280,0.413,0.500\) in increasing order.

The [edge check](../../results/compact_agears1_data_20261224.json)
tests the order bounds on all 328 directed edges in the known
example and compares the volume demands with exact angle sums.
It checks 858 rows. The proposed family has 1,430 rows in
dimension nine and 2,756 in dimension ten before individual
nonnegativity constraints.

The [independent arithmetic check](../../scripts/check_compact_ear_determinants.py)
inverts each finite component Gram matrix in its exact quadratic
field and expands the minors by permutations. The [first test](../../results/compact_ageardet1_failure_20261224.json)
required an error strictly smaller than one unit of the rounding
grid. For the last two nodes of \(B_4\), the exact factor is
\(1/2\) and the lower enclosure is \(49999999/10^8\).
The [completed check](../../results/compact_ageardet2_data_20261224.json)
verifies every lower bound and a gap of at most \(10^{-8}\).
Of 3,383 finite minors, 31 attain that gap. No coefficient
of the LP was changed.

#### One length at the two ends

The [interval comparison](compact_angular_speed_bins.md) splits
the edges at \(0.2,0.28,0.413,0.5,0.9\) according to \(\tanh L\).
An edge keeps the same length and the same number of retaining
components when its orientation is reversed. At each vertex the
first four thresholds constrain the number of short directions.
If a direction falls below the first threshold then every other
direction lies above the last. Apply both comparisons to the
ordinary counts and to the original squared heights.

The [joint measurements](../../results/compact_agspeedjoint1_data_20261224.json)
combine the interval, incenter, matrix, walk and corner simplex
rows. On the known example the six intervals contain 0, 8, 20,
28, 178 and 94 directed edges. The following sizes exclude the
individual nonnegativity rows.

| Dimension | Interval rows | Combined rows | New coordinates |
|---:|---:|---:|---:|
| 8 | 4,273 | 20,635 | 2,705 |
| 9 | 4,963 | 30,215 | 4,186 |
| 10 | 5,653 | 44,275 | 6,785 |

The [dimension-nine assembly](../../results/compact_distance_20261223/n9/speedjoint1lp/assembly.json)
contains 104,293 variables, 16,105 equations and 524,053
inequalities including the nonnegativity rows.
The [registration](../../results/compact_distance_20261223/n9/speedjoint1lp/registration/result.json)
checks all 100,107 old coordinates, 14,511 equations and 491,246
inequalities, with all 26 feature prices available. Its
[watchdog](../../results/compact_speedjoint1n9register1_20261224.json)
recorded a peak of 5.26 GB of process-tree resident memory.

The [first reduction](../../results/compact_distance_20261223/n9/speedjoint1lp/fold1/progress.jsonl)
replays a positive combination of 11,067 inequalities. The
7,653 implied equations raise the rank from 13,126 to 17,779.
The [second reduction](../../results/compact_distance_20261223/n9/speedjoint1lp/fold2/progress.jsonl)
verifies 405 more equations, of which 255 are independent.
This brings the rank to 18,034 and the search for further
equations stops. The [full reduction](../../results/compact_distance_20261223/n9/speedjoint1lp/pass1/progress.jsonl)
checks the equivalence of the substitutions on every source row.
It removes 18,449 constant inequalities and 25,437 duplicates.
The [fixed-point audit](../../results/compact_distance_20261223/n9/speedjoint1lp/pass1/fixed_point_audit.json)
passes on the remaining 86,259 variables and 480,167 inequalities.
The [batch](../../results/compact_speedjoint1n9packedpass1_20261224.json)
used 1.19 GB of peak process-tree resident memory.
The [replay from the registered input](../../results/compact_distance_20261223/n9/speedjoint1lp/verified/result.json)
reconstructed all 104,293 original variables. After scaling,
the [second audit](../../results/compact_distance_20261223/n9/speedjoint1lp/ready/fixed_point_audit.json)
and [preflight](../../results/compact_distance_20261223/n9/speedjoint1lp/ready/result.json)
passed. The recorded peaks were [7.01 GB for replay](../../results/compact_speedjoint1n9lpverify_20261224.json)
and [7.34 GB for export](../../results/compact_speedjoint1n9lpexport_20261224.json).

#### Which comparisons reach the first LP

The [initial selection rule](../../scripts/solve_compact_angular_screen.py)
starts with coordinates bounded by a multiple of ordinary vertex
mass by successive sign implications. It includes the 26 feature
equations and prefers comparisons entirely within this set.
This can miss whole families that link ordinary counts to heights.
In particular it would select only 8,293 of the 30,215 additional
rows of the dimension-nine model.

The [extended selection](../../scripts/prepare_compact_angular_selection.py)
uses the order in the registered input. It reads the sizes of
the families from the joint control and checks their nonzero
counts separately. It takes all five families and every earlier
equation involving a coordinate they use outside the
initial bounded set. Every selected row retains all its columns.
The [selection record](../../results/compact_distance_20261223/n9/speedjoint1lp/selection1/result.json)
gives these counts before and after removal of proportional rows.

| Family | Initial rule | Required | Retained by original index |
|---|---:|---:|---:|
| Interval of the edge length | 1,446 | 4,963 | 4,963 |
| Inscribed ball | 5,417 | 10,824 | 10,821 |
| Products on faces | 0 | 9,621 | 8,235 |
| Walk capacities | 0 | 3,377 | 3,377 |
| Corner simplexes | 1,430 | 1,430 | 1,430 |

Each of the other 1,389 required rows has a retained representative
of the same kind. The check divides equations by their first
nonzero coefficient and inequalities by its absolute value, then
compares all coordinates over the rationals. Including 2,988
additional linking equations brings the selection to 87,630
original indices before deduplication and unit signs.
The [positivity test](compact_angular_positive.md) can read this
selection with `--resume selection1 --max-nnz 2200000`. The
preparation step checks the row list and does not solve the LP.

In the [first trial](../../results/compact_distance_20261223/n9/speedjoint1lp/positive1/round1.json)
the resulting auxiliary LP has 58,333 variables and 139,518 rows.
The [solver](../../results/compact_distance_20261223/n9/speedjoint1lp/positive1/search1/solver.stdout)
reached its 350-second limit after 30,397 iterations. No primal
or dual vector was returned. The zero printed in the final log
therefore gives no upper bound. This [batch](../../results/compact_speedjoint1n9positive1_20261224.json)
used 2.38 GB of peak process-tree resident memory.

The [second selection](../../results/compact_distance_20261223/n9/speedjoint1lp/selection2/result.json)
keeps the initial rows and adds the missing interval and inscribed
ball comparisons. This adds 8,924 original indices. The corner
simplex comparisons are already present. The resulting test has
29,467 variables and 96,304 rows. The
[solver log](../../results/compact_distance_20261223/n9/speedjoint1lp/positive2/search1/solver.stdout)
records a numerical problem, a switch to multiprecision and
an error after 38,165 iterations. The [exact check](../../results/compact_distance_20261223/n9/speedjoint1lp/positive2/round1.json)
received neither vector. The [batch](../../results/compact_speedjoint1n9positive2_20261224.json)
used 1.71 GB of peak process-tree resident memory.

The [separate comparisons](../../results/compact_distance_20261223/n9/speedjoint1lp/bounded1/result.json)
use 62,974 rows on the bounded coordinates together with 324
rows matched on at most two outside coordinates. They price the
[inverse-height moment](../../results/compact_distance_20261223/n9/speedjoint1lp/bounded1/theta/solver.stdout)
against ordinary vertex mass, and the whole chamber against
[vertices](../../results/compact_distance_20261223/n9/speedjoint1lp/bounded1/vertices/solver.stdout)
and [facets](../../results/compact_distance_20261223/n9/speedjoint1lp/bounded1/facets/solver.stdout).
Each solve reached its 126-second limit. No identity was verified.
The [batch](../../results/compact_speedjoint1n9bounded1_20261224.json)
used 3.25 GB of peak process-tree resident memory.

#### Repairing a comparison with the original inequalities

The [ratio argument](compact_angular_ratios.md) only needs a proposed
list of prices. Starting with ordinary vertex mass \(\sigma\),
each step bounds some coordinates by a sum of earlier ones.
Correct a positive residual by adding a multiple of the row that
gave its bound. In reverse order this leaves every coordinate
already processed nonpositive. Only the price of \(\sigma\)
can remain positive at the end.

In dimension nine, this argument reaches 25,012 coordinates.
The [proposal](../../results/compact_distance_20261223/n9/speedjoint1lp/ratio1/transport_theta.hint.json)
uses 62,720 original rows and all 26 feature equations. The
numerical solver reported an unknown status. After 684 corrections
the [rational identity](../../results/compact_distance_20261223/n9/speedjoint1lp/ratio1/transport_theta.exact.json)
gives
\[
  \theta\le
  \frac{25403399794566493837154615097}{31400000000000000000000000000}
   \,\sigma <0.809026\,\sigma
\]
for positive vertex mass. This improves the incenter estimate
\(\theta\le232\sigma/241\). Geometrically the ratio is the
mean of \(\operatorname{sech}^2d(o,p)\) over all vertices \(p\),
where \(o\) is the incenter used by the model.
The [check on all 104,293 original coordinates](../../results/compact_distance_20261223/n9/speedjoint1lp/ratio1/result.json)
also gives the previously known minimum of 120 vertices. For that
comparison the empty starting list gave a better bound than the
numerical proposal. The two checks together used
[2.05 GB of peak resident memory](../../results/compact_speedjoint1n9ratio1_20261224.json).

A [separate test](compact_angular_contract.md) considers cycles
of bounds. A positive weighted maximum on a cycle would decrease
strictly, forcing every coordinate in the cycle to vanish.
The [search](../../results/compact_distance_20261223/n9/speedjoint1lp/contractc1/result.json)
checked the signs of all 86,259 free coordinates and tried 56
iterations on rows with at most 128 terms. It omitted 21,450 wider
rows from this search. It found no new zeros beyond the 3,760
original coordinates already zero by substitution.

Starting with total height instead of vertex mass bounds all
104,293 coordinates. The [interior-point run](../../results/compact_distance_20261223/n9/speedjoint1lp/ratio2/slack.log)
retained 434,424 comparisons and 8,951,033 nonzero coefficients,
using the nonnegative variable bounds for the unit rows. It
reached its time limit after seven iterations and supplied no
multipliers. The [fallback identity](../../results/compact_distance_20261223/n9/speedjoint1lp/ratio2/slack.exact.json)
is the single original comparison
\(\sigma\le(4123/4663)\,\mathrm{total}\). The earlier
[upper bound](../../results/compact_distance_20261223/n9/more1lp/grid1/result.json)
remains stronger.

#### Area from one projected polygon

Use the same interior centre for every vertex of a polygon.
Its Klein image is a Euclidean polygon. The sum of the increases
in the interior angles under projection is exactly the hyperbolic
area. The [corner calculation](compact_angular_cross_turns.md#a-direct-area-bound-from-the-projected-corner)
uses only two inward slopes \(x,y\), the cosine \(k\) of the
hyperbolic angle and its sine \(s\). Put
\[
 L=\frac{2xy-k(x^2+y^2)}{s}.
\]
The angle increase is at least \(s\arcsin(L/(2s-L))\).
At a right angle with \(x=y\) this is exact. For any \(p>0\)
one linear comparison gives the weaker bound
\(p^2 L/2-(p-1)^2s\). Sum over corners and use the common
length of each edge at the two ends to bound the cross terms.
The resulting 64 area rows require no energy integral or
additional variable.

The [rank-eight comparison](compact_angular_mark_transfer.md)
uses the fact that an \(E_8\) or two \(H_4\) components at
a vertex remain whole components at every vertex of the face
cut out by those eight walls. Their energy is constant there.
This face is an edge in dimension nine and a polygon in dimension
ten. Counting all its vertices introduces a factor of two or
three, with an explicit correction when two selected vertices
use the same eight walls.

The [control](../../results/compact_agtransfer1_data_20261224.json)
checks 64 area rows and 32 further polygon comparisons on 316
polygons. The latter use the same auxiliary upper assignment for
the energy as the earlier calculation. The 19 rank-eight rows
use five additional measurements. The example tests two centres
and three mutual distance cosines. Its transverse face is a point,
and there are no unpaired products in this example.

The [dimension-nine registration](../../results/compact_distance_20261223/n9/transfer1lp/registration/result.json)
preserves all 104,293 original coordinates, 16,105 equations
and 524,053 inequalities. The [exact reduction](../../results/compact_distance_20261223/n9/transfer1lp/pass1/progress.jsonl)
checks 8,058 implied equations and reaches a fixed point on
86,264 variables and 480,286 inequalities. The
[peak process-tree resident memory](../../results/compact_transfer1n9packedpass1_20261224.json)
was 1.19 GB. The next model uses the original rows of this
intermediate model.

#### Edges between disjoint facets and projected turns

The [edge count](compact_angular_min_vertices.md) begins with a
facet of size 30 in an eight-face. At most three edges from an
outside vertex can enter that facet. If it has a disjoint partner
and there are at most three other vertices, every edge leaving
the facet must go directly to its partner. This would give a
prism with 60 vertices. A four-node Gram calculation excludes
the prism when the eight-face is a facet of a nine-chamber.

Together with the cases involving marks and seven-dimensional
products, the count gives two proposed inequalities for a compact
nine-chamber with \(m\) facets. Use \(f_0\ge130\) when \(m=14\)
and \(f_0\ge144\) when \(m\ge15\). The earlier disjoint-pair
argument excludes smaller \(m\). In dimension ten apply 130 also
to each compact Coxeter nine-chamber obtained by development.
The separate estimates for arbitrary faces use weaker bounds.

The [turn comparison](compact_angular_jensen.md) weights each
Klein polygon twice, first by a constant and then by the
squared height \(W\) of its plane. Write \(u=W/H^2\) at a
vertex of height \(H\), and let \(k\) be the intrinsic cosine
of its corner. The exterior angle, measured in full turns, is
at least
\[
 F_k(u)=\frac1\pi\arctan\sqrt{\frac{1+k}{1-k}u}.
\]
Both \(F_k(u)\) and \(\sqrt{u F_k(u)}\) are concave. Splitting
the retained fraction \(u\) into the incenter contribution and
the remaining Gram entries gives linear bounds for both sums.
These 40 inequalities use the existing columns.

The [control](../../results/compact_agvertexturn1_data_20261224.json)
tests 1,148 corners in dimension eight with the actual incenter
and reconstructed polygon weights. It has no unmarked parent
with a product facet, so the new counts all vanish in the
example. The [combined registration](../../results/compact_distance_20261223/n9/vertexturn1lp/registration/result.json)
keeps every parent row and all 26 free features. It adds ten
counts, 38 counting inequalities, 40 turn inequalities and ten
nonnegative signs. The geometric arguments await independent
review. The separate [dimension-ten height calculation](compact_height_certificates.md#dimension-ten)
later reached the exclusion threshold on its full geometric scope.

#### What the combined inequalities imply in dimension nine

The [fixed point](../../results/compact_distance_20261223/n9/vertexturn1lp/pass1/progress.jsonl)
has 86,274 variables and 480,374 inequalities. Both the
[replay from the original](../../results/compact_distance_20261223/n9/vertexturn1lp/verified/result.json)
and the [audit after conditioning](../../results/compact_distance_20261223/n9/vertexturn1lp/ready/fixed_point_audit.json)
passed. Peak process-tree resident memory was
[1.20 GB in the packed pass](../../results/compact_vertexturn1n9packedpass1_20261224.json),
[7.39 GB in the replay](../../results/compact_vertexturn1n9lpverify_20261224.json)
and [7.27 GB in the export](../../results/compact_vertexturn1n9lpexport_20261224.json).
These jobs ran one at a time.

The [repaired comparison](../../results/compact_distance_20261223/n9/vertexturn1lp/ratio1/result.json)
starts from 62,839 rows and uses 914 corrections to give
\[
 \theta\le
 \frac{380794280777826956745099303053}{471000000000000000000000000000}
 \,\sigma <0.808481\,\sigma
\]
for positive vertex mass. The numerical status was unknown. The
[64,482 nonzero prices](../../results/compact_distance_20261223/n9/vertexturn1lp/ratio1/transport_theta.exact.json)
give an exact identity on all 104,308 original columns.
For the chamber count this repair returned only the earlier
minimum of 120. The direct inequality gives a better result.

The [rational count LP](../../results/compact_distance_20261223/n9/vertexturn1lp/counts1/result.json)
uses 17,456 prices and 20,654 constraints. Its four selected
optima are exact. The verified comparisons include
\[
        f_0\ge130,\qquad m\ge14,\qquad
        1942056\,m\le259457\,f_0 .
\]
The first two minima already enter through geometric constraints.
The selected rows still allow all the chamber mass in the class
of 14 facets. For the vertex objective the selected optimum has
14 facets and 130 vertices, but the normalized six-face count
would give \(2021/6\) six-faces per chamber. Only the dual
identities are conclusions for the full LP.

For the comparison of ordinary vertex mass to total height,
the [transfer](../../scripts/prepare_compact_angular_price_pool.py)
removes the affine normalization from the old certificate and
checks the resulting homogeneous inequality against both inputs.
It uses separate label lists for inequalities and equations.
The [result](../../results/compact_distance_20261223/n9/vertexturn1lp/pool1/result.json)
checks the inherited bound \(21694241736952102107/46630000000000000000\).
The next proposal has 152,487 rows, including all nonunit
prices in that identity, 600 previously proposed separating
rows, all 78 new comparisons and all 26 feature equations.
The [first attempt](../../results/compact_distance_20261223/n9/vertexturn1lp/ratio2/slack.log)
used 113 iterations and ran out of time without any multipliers.
Its [fallback](../../results/compact_distance_20261223/n9/vertexturn1lp/ratio2/result.json)
is weaker than the inherited bound.

The [longer run](../../results/compact_distance_20261223/n9/vertexturn1lp/ratio3/slack.log)
on the same rows returned prices after 127 iterations with
unknown status. Applying 2,089 repairs gives the
[rational bound](../../results/compact_distance_20261223/n9/vertexturn1lp/ratio3/result.json)
\[
 \frac{\delta\,\#V}{M}
 \le\frac{63219143226344718704662236740035260553251}
         {138349503718621184000000000000000000000000}
 <0.456953.
\]
Here \(M=\sum_p H(p)^2\). Geometrically \(M/(\delta\,\#V)\) is the
mean of \(\cosh^2d(o,p)\) at the same incenter. The
[193,017 prices](../../results/compact_distance_20261223/n9/vertexturn1lp/ratio3/slack.exact.json)
cancel every original coefficient and the constant term with
the required signs. The [batch](../../results/compact_vertexturn1n9ratio3_20261224.json)
used 2.24 GB of peak process-tree resident memory. The bound is
positive. The full optimum and feasibility at positive vertex
mass are both open.

#### Small faces and active ridges in dimension ten

The [small-face argument](compact_angular_small_facets.md) rules out
a seven-face of type \(\Delta^4\times\Delta^2\times\Delta^1\)
by looking at missing sets of original walls. It gives at least
32 vertices for a seven-face with at least ten facets. It then
counts edges leaving disjoint facets to obtain the following
proposed lower bounds.

| Face | Condition | Vertices |
|---|---|---:|
| Eight-face | At least twelve facets | 64 |
| Nine-face | Thirteen facets | 94 |
| Whole ten-chamber | All allowed facet counts | 226 |

The [active-ridge argument](compact_angular_active_loads.md)
uses the graph of facets meeting along a ridge of label three
or five in a connected spherical triple. In a component with
a cycle one can assign a distinct incident edge to every node.
In a tree one node remains unassigned. Developing the tree yields
a compact nine-chamber, for which the earlier vertex count is 130.
This argument allows nine-chambers to exist.

The [joint control](../../results/compact_agsmall10v1_data_20261224.json)
uses the eight-dimensional example. Each of its nine seven-faces
outside the product class has exactly 32 vertices. The active graph
is a tree. The example does not test cycles, unmarked eight-faces
or larger dimensions. Their validity depends on the geometric
arguments, which await independent review.

The [registered input](../../results/compact_distance_20261223/n10/small1lp/registration/result.json)
retains all 643,557 inequalities and 16,431 equations of the
polygon model, including the 26 free feature prices.
The [fourteen families](../../results/compact_distance_20261223/n10/small1lp/result.json)
share one incenter and one set of flags. Together with the parent
they give 147,790 variables, 723,358 inequalities including signs
and 23,653 equations. The 226-vertex row is a geometric input.
It does not by itself contradict positive chamber mass.

Three passes checked the implied equations, beginning with the
[previous three rounds](../../results/compact_distance_20261223/n10/small1lp/fold1/progress.jsonl).
The [second pass](../../results/compact_distance_20261223/n10/small1lp/fold2/progress.jsonl)
confirmed 518 additional equations and detected another 277.
The [third pass](../../results/compact_distance_20261223/n10/small1lp/fold3/progress.jsonl)
checked 9,227 implied equations in total and found no further ones.
The [exact reduction](../../results/compact_distance_20261223/n10/small1lp/pass1/progress.jsonl)
accounts for all original rows. Its final audit leaves 123,113
variables and 670,058 scalar inequalities. The
[reduction batch](../../results/compact_small1n10packedpass1_20261224.json)
used 1.82 GB of peak process-tree resident memory.

The [first full replay](../../results/compact_small1n10lpverify_failure_20261224.json)
reached the 10 GB resident memory cap. It produced no verification
receipt. For this single scalar stage the
[streamed chain verifier](../../scripts/verify_conic_reduction_chain_streamed.py)
reads the frozen rows as sparse arrays. It reconstructs the complete
canonical target from the source and the proof, comparing each block
before using the saved matrix for indexed access. It checks every
source map with the same exact pass verifier, composes the original
coordinate maps, and repeats the fixed-point audit. The script binds
all inputs before and after replay. The
[replay](../../results/compact_distance_20261223/n10/small1lp/streamverified1/result.json)
matched all 965,887,110 bytes of the reduced model and checked
147,790 original coordinates. Its [peak memory](../../results/compact_small1n10lpstreamverify1_20261224.json)
was 1.79 GB.

The [first export](../../results/compact_small1n10lpexport1_failure_20261224.json)
also hit the RAM cap. The [scalar exporter](../../scripts/export_ready_global_scalar_streamed.py)
requires an equation-free scalar model and no interval pairs. It runs
the same equilibration on batches of blocks. Each column unit depends
only on the common reference, and each block scale depends only on
that block after column scaling. The exporter checks agreement with
the common column map in each batch and verifies every affine inverse.
The fixed-point audit, strict initialization, native export and
preflight use the full model. The [result](../../results/compact_distance_20261223/n10/small1lp/ready/result.json)
records 28,623,470 nonzero coefficients after conditioning.
The [batch](../../results/compact_small1n10lpbatchexport1_20261224.json)
peaked at 6.29 GB.

The [count LP](../../results/compact_distance_20261223/n10/small1lp/counts1/result.json)
uses 23,911 selected rows. Its [batch](../../results/compact_small1n10counts1_20261224.json)
peaked at 3.53 GB. Three rational identities on the
original coordinates give
\[
  f_0\ge226,\qquad f_9\ge16,\qquad
  \frac{f_9}{f_0}\le
  \frac{1144126965681121559651}{12576043487035959555250}.
\]
The first two conclusions recover geometric inputs. The
[direct 16-facet test](../../results/compact_distance_20261223/n10/small1lp/counts1/extra6/result.json)
ran out of time. A [separate check](../../scripts/check_compact_angular_count_slice.py)
normalizes the point from the facet objective to unit chamber mass.
It [satisfies all selected rows](../../results/compact_distance_20261223/n10/small1lp/slice1/result.json)
with mass one on the class of 16 facets. This is a fractional
point on the selection. The full input may exclude that point.

The [height comparison](../../results/compact_distance_20261223/n10/small1lp/ratio1/result.json)
gives, for the same incenter \(o\),
\[
   \frac1{f_0}\sum_p\frac1{\cosh^2 d(o,p)}
       \le \frac{472201250104101157357585109}{602880000000000000000000000}
       <0.783243.
\]
The numerical status was unknown. The bound follows from 1,777
repairs and a sign and coefficient check of
[115,525 rational prices](../../results/compact_distance_20261223/n10/small1lp/ratio1/transport_theta.exact.json).
For normalized vertex mass, the [transfer checker](../../scripts/prepare_compact_angular_round_pool.py)
uses the best certified separation round. Its
[two checks](../../results/compact_distance_20261223/n10/small1lp/pool1/result.json)
verify all 343,651 nonzero prices of the inherited homogeneous
identity before and after transfer.
The [larger search](../../results/compact_distance_20261223/n10/small1lp/ratio2/slack.log)
on 315,958 rows reached its 545-second limit at iteration 39.
It supplied no prices. The [one-row check](../../results/compact_distance_20261223/n10/small1lp/ratio2/result.json)
gave \(1117/1267\), weaker than the inherited bound of
\(\delta\,\#V/M<0.51481461\). The [peak resident memory](../../results/compact_small1n10ratio2_20261224.json)
was 3.51 GB. There is no zero certificate.

#### Stronger counts and geometric comparisons

The [facet transfer](compact_angular_facet_transfer.md) counts
how disjoint pairs in a facet appear in adjacent faces. It gives
proposed minima of 132 vertices for a whole nine-chamber and 232
for a whole ten-chamber. On a [nine-face with thirteen facets](compact_angular_nine_links.md)
each missing triple of facets gives a disjoint pair in each
of three eight-faces. A facet with 64 vertices and two pairs on
four labels is a prism over a prism. Its intersections force
the same pairs in neighboring facets, limiting how many such
small facets can occur. The resulting minimum is 96 vertices.

Two comparisons use distances to the same incenter, even for
chambers whose normalized vertex mass is very small.

* [Area and perimeter](compact_angular_isoperimetry.md) give
  a lower bound on the sum of squared edge speeds on each polygon
  with five or more sides. A regular right pentagon viewed from
  its centre attains equality in the geometric comparison.
* [Reversing edges](compact_angular_reversal_costs.md) bounds the
  height contributions at large forks. The argument accounts for
  the cost of an edge ending in a different component class.
  The isolated-class arguments leave mixed populations open.

These rows are separate from the 226-vertex model above. The
[dimension-nine](../../results/compact_agjoint9v1_data_20261224.json)
and [dimension-ten](../../results/compact_agjoint10v1_data_20261224.json)
control records bind the two extensions to their respective parents.
Both use the same eight-dimensional chamber. The checks include
164 edges, the common projection at both ends, and 16 polygons
of size at least five. No thirteen-facet nine-face occurs in that
control. The proposed counts and geometric comparisons require
independent review.

#### Sharing heights between the two ends of every measured edge

The [combined dimension-nine model](../../results/compact_distance_20261223/n9/joint1lp/result.json)
has 104,320 coordinates. The
[exact reduction](../../results/compact_distance_20261223/n9/joint1lp/pass1/result.json)
reached a fixed point with 86,284 coordinates and 480,496 scalar
inequalities. The [reduction batch](../../results/compact_joint1n9packedpass1_20261224.json)
peaked at 1.20 GB. This intermediate model has no solver result.

The next extension addresses a potential overcount. Several different
classes can cite the same reverse direction to pay for their departures.
On an actual edge the two ends have just one common squared projection
height. The [two-end lift](compact_angular_strip_transfer.md#keeping-the-two-ends-together-in-the-lp)
records that quantity and the two squared axial heights. The sums at
each node and each outside component have to agree with the existing
forward and reverse measurements for the covered incidences. This
includes every edge touching a vertex with a component of rank at
least \(n-2\). At other incidences the available totals give upper
bounds. No other vertex or edge is removed from the parent model.

The [mixed square](compact_angular_mixed_square.md) sums products
from distinct components at one vertex before applying Cauchy’s
inequality. Each price vector yields a linear inequality in existing
columns. The [face counts](compact_angular_prism_rigidity.md) relate
seven-faces of type \(\Delta^1\times\Delta^3\times\Delta^3\) to
eleven-facet eight-faces. The proposed seven-dimensional Coxeter
chamber bound of eleven facets and forty vertices uses a separate
exclusion. The labels and the assumptions on those sections matter.

The [first example check](../../results/compact_agflow9v1_failure_20261224.json)
failed on an incorrect quadrilateral count. The eight path facets
each have 184 polygons and 96 quadrilaterals. With the prism this
gives \(8\cdot96+120=888\) quadrilateral incidences. The corrected
[dimension-nine](../../results/compact_agflow9v2_data_20261224.json)
and [dimension-ten](../../results/compact_agflow10v1_data_20261224.json)
controls use the same eight-chamber. All 164 edge lengths were
checked and 74 edges entered the new variables. The surplus-four
cases and the dimension-specific exclusions do not follow from
that check. They require independent review.

#### Exact reduction of the shared edge model in dimension nine

The [registration](../../results/compact_distance_20261223/n9/twoend1lp/registration/result.json)
retains all 524,397 parent inequalities, 16,107 equations and
26 feature prices. The extension adds 7,555 measurements. The
[first reduction](../../results/compact_distance_20261223/n9/twoend1lp/fold1/result.json)
found 18 more forced equalities. The
[next pass](../../results/compact_distance_20261223/n9/twoend1lp/fold2/result.json)
confirmed closure. The [fixed point](../../results/compact_distance_20261223/n9/twoend1lp/pass1/result.json)
has 93,407 variables and 494,384 scalar inequalities.

The [streamed replay](../../results/compact_distance_20261223/n9/twoend1lp/streamverified1/result.json)
reconstructed all 575,815,946 bytes of the target and checked
the 111,875 original coordinates. The [export](../../results/compact_distance_20261223/n9/twoend1lp/ready/result.json)
passed the post-conditioning audit and native preflight. Its
[representation](../../results/compact_distance_20261223/n9/twoend1lp/ready/representation_statistics.json)
has 17,534,399 coefficients. Peak resident memory for the
[replay](../../results/compact_twoend1n9lpstreamverify1_20261224.json)
and the [export](../../results/compact_twoend1n9lpbatchexport1_20261224.json)
was 1.12 GB and 4.05 GB respectively. Only the stronger of these
two dimension-nine models was exported.

The [rational count LP](../../results/compact_distance_20261223/n9/twoend1lp/counts1/result.json)
searched 17,526 selected rows and checked all three identities on
the original coordinates. They give
\[
 f_0\ge132,\qquad f_8\ge14,\qquad f_8/f_0\le259457/1942056 .
\]
The first two inequalities recover the geometric inputs.
The last ratio did not improve. The [fourteen-facet test](../../results/compact_distance_20261223/n9/twoend1lp/slice1/result.json)
shows that the 17,526 selected rows allow unit chamber mass at
fourteen facets. This only tests the selection.

A [transfer](../../scripts/prepare_compact_angular_ratio_pool.py)
checked all 193,017 earlier prices against the old and new inputs,
giving the [same bound](../../results/compact_distance_20261223/n9/twoend1lp/pool1/result.json)
of \(\delta\,\#V/M<0.456953\). To improve it we kept every new family
and all 26 free feature prices in a search on 159,971 original
rows. The [first run](../../results/compact_distance_20261223/n9/twoend1lp/profile1/result.json)
reached its 545-second limit with no prices. The
[second run](../../scripts/refit_compact_angular_profile.py)
uses the identical selection with a numerical gap target of
\(10^{-4}\) to return candidate prices sooner. The IPX
[status](../../results/compact_distance_20261223/n9/twoend1lp/profile2/slack.log)
was unknown. The [rational repair and check](../../results/compact_distance_20261223/n9/twoend1lp/profile2/result.json)
gave a certificate with 209,066 nonzero prices. It proves
\[
  \frac{\delta\,\#V}{M}
  \le\frac{63187616413302323877169850254493491441033}
           {138349503718621184000000000000000000000000}
  <0.456725 .
\]
The [identity](../../results/compact_distance_20261223/n9/twoend1lp/profile2/slack.exact.json)
was checked on every original coordinate, including the affine
constant and the sign of every inequality price. The
[batch](../../results/compact_twoend1n9profile2_20261224.json)
peaked at 2.48 GB. The improvement concerns the bound on this
ratio. It gives no exclusion in dimension nine.

The [diagnostic](../../scripts/solve_compact_angular_profile.py)
also records the trial point. About 72.5% of its squared height
lies on vertices with three or four components. The combined
share of \(D_9,D_8+A_1,E_8+A_1\) is about 2.8%. Assigning zero
to omitted coordinates violates 30,371 unselected inequalities
and 5,129 unselected equations. Even on the selection some exact
residuals are nonzero. The trial point can suggest which
incidences to study, but supplies no feasible witness or proof
that a completion is impossible.

#### Counting the same vertex at every rank

Could we repair the preceding point by filling in the missing
coordinates? Hold the 78,128 measured coordinates fixed and allow
the other 33,747 to vary. The [projection check](compact_angular_projection_cuts.md)
adds original inequalities with nonnegative multipliers and equations
with either sign. It keeps combinations in which all missing
coordinates cancel. The [exact replay](../../results/compact_distance_20261223/n9/twoend1lp/pcuts1/result.json)
found 3,171 distinct violated comparisons. This is a partial
search. It skipped 990 large proposals. The strongest recorded
discrepancy is particularly simple. In a rank-five support an
\(F_4\) component leaves just one \(A_1\), so counting marked
\(F_4\)'s gives the same total as counting the pairs. One of the
two recorded values is zero, the other exceeds 41.75. Whatever
the missing coordinates, at least one recorded value must change
by more than 20.87 in these units. Another point may attain the
same objective.

At a vertex mark one of three components. If its rank is three
in dimension nine, the other two ranks add to six. Every rank-two
partner is accompanied by a rank-four partner. We can weight this
identity by the squared height, the energy of the marked component
or an edge observation on it. To impose all these comparisons at
once, record the [partition of the dimension](compact_angular_rank_parts.md)
into component ranks before choosing a mark. With
[two marks](compact_angular_rank_pairs.md), allocate the energy of
the remaining components by their rank in that same partition.
These equations require no list of allowable vertex diagrams.

The [section comparison](compact_angular_polar_sections.md) uses one
maximum of a linear functional per face with connected retaining
walls. The [polygon comparison](compact_angular_support_turns.md)
divides a full turn and the projection height in the same proportions
among the containing faces. The [eight-dimensional check](../../results/compact_agrparts9v1_data_20261224.json)
uses 41 vertices, 164 edges, 840 incidences on 53 sections and
316 polygons. For the section test it checks an auxiliary allocation
of the exact totals. It does not compute angular probabilities.
The proposed lower bounds of 40 and 96 vertices used for sections
still need independent geometric review.

The [nine-dimensional registration](../../results/compact_distance_20261223/n9/rank1lp/registration/result.json)
preserves all 538,314 inequalities and 16,574 equations of the
shared edge model. Adding 6,741 measurements gives 118,616
variables, 561,526 inequalities including signs, and 25,808
equations. All 26 feature prices remain free. The
[ten-dimensional control](../../results/compact_agrparts10v1_data_20261224.json)
gives 10,705 new measurements and 38,595 comparisons before signs.

The [first](../../results/compact_distance_20261223/n9/rank1lp/fold1/progress.jsonl)
and [second](../../results/compact_distance_20261223/n9/rank1lp/fold2/progress.jsonl)
passes found three and four further equalities. The
[third pass](../../results/compact_distance_20261223/n9/rank1lp/fold3/progress.jsonl)
confirmed 8,065 forced equations in total. The
[exact reduction](../../results/compact_distance_20261223/n9/rank1lp/pass1/progress.jsonl)
eliminated 23,819 coordinates and accounted for all source rows.
At the fixed point there are 94,797 variables and 511,313 scalar
inequalities. The [reduction batch](../../results/compact_rank1n9packedpass1_20261224.json)
used 1.32 GB of peak resident memory rounded up.

#### The radius of the same ball at every vertex

In dimensions at least nine the [proposed contact bound](compact_angular_contact_floor.md)
gives \(\sinh^2 r_P\ge1/70\). If a largest ball were smaller,
the normals at its points of contact would have to form a short
list of graphs. Their equations leave one possibility in
dimension nine. There the centre can be moved to increase the
clearance from every original wall, including those that did
not touch the ball.

The [inverse-height comparisons](compact_angular_contact_moments.md)
use \(u=\delta/H^2\) at each vertex. The energy of a marked
component and the energy outside it have separate lower bounds.
Multiplying both excesses by the same nonnegative \(1-Bu\)
links the two estimates. Summing the resulting inequalities
recovers a square, and summing over partitions recovers the
original inverse moments.

| Dimension | Additional measurements | Equations | Inequalities before signs |
|---:|---:|---:|---:|
| 8 | 260 | 122 | 5,709 |
| 9 | 384 | 158 | 8,842 |
| 10 | 568 | 206 | 13,579 |

The [example check](../../results/compact_agcontact9v1_data_20261224.json)
evaluates the 5,831 comparisons on the 41 actual vertices with
the earlier constant \(1/232\). The [ten-dimensional control](../../results/compact_agcontact10v1_data_20261224.json)
assembles the rank and radius families together. The stronger
contact estimate needs an independent review of its proof.

The [joint LP in dimension nine](../../results/compact_distance_20261223/n9/ball1lp/registration/result.json)
retains every row of the rank model. It has 119,000 variables,
25,966 equations and 570,752 inequalities with signs. All 8,065
forced equalities carry over. The [fixed point](../../results/compact_distance_20261223/n9/ball1lp/pass1/progress.jsonl)
has 95,026 variables and 520,052 inequalities. The
[streamed verification](../../results/compact_distance_20261223/n9/ball1lp/streamverified1/progress.jsonl)
matched all 667,654,335 bytes of the target and checked every
original coordinate. After conditioning, the
[export](../../results/compact_distance_20261223/n9/ball1lp/ready/result.json)
passed the fixed-point audit and native preflight with 20,206,299
nonzero coefficients. The [replay](../../results/compact_ball1n9lpstreamverify1_20261224.json)
and [export](../../results/compact_ball1n9lpbatchexport1_20261224.json)
peaked at 1.32 GB and 4.13 GB respectively, rounded up.

The [price transfer](../../scripts/prepare_compact_angular_marked_pool.py)
checks the earlier ratio on the two inputs, replays the 3,171
projected violations and compares the measured coordinates
against 157 new [complementary rank equations](../../results/compact_distance_20261223/n9/ball1lp/pool1/complements.exact.json).
In the \(A_3\) example, the recorded mass of rank-two partners
exceeds that of rank-four partners by more than \(0.073\).
No assignment to the new columns can remove this discrepancy.
The [selection](../../results/compact_distance_20261223/n9/ball1lp/pool1/result.json)
keeps the preceding prices, all newly added families and every
feature equation. It also includes the rows used by the projected
violations and 753 face comparisons, allowing overlaps. The
resulting search uses 200,272 rows and 89,719 columns.

The [numerical search](../../scripts/price_compact_angular_profile.py)
used a gap target of \(5\cdot10^{-4}\) to obtain proposed
multipliers. [IPX](../../results/compact_distance_20261223/n9/ball1lp/profile1/slack.log)
returned unknown after 94 iterations. The recorded point fails
exact residual checks even on the selected rows. The
[rational repair](../../results/compact_distance_20261223/n9/ball1lp/profile1/slack.exact.json)
instead gives an identity with 259,761 nonzero prices. The
[verification](../../results/compact_distance_20261223/n9/ball1lp/profile1/result.json)
checks the signs of inequality prices, the affine constant and
all 119,000 coefficients on the frozen input. In homogeneous
coordinates the ratio of `slack` to `total` is the normalized
mass \(\sigma\) defined above. For positive total mass we get
\[
 \sigma=\frac{\delta\,\# V}{\sum_{p}H_p^2}
 \le \frac{1804705845577590907630703695351425744481439}
          {4150485111558635520000000000000000000000000}
 <0.434819 .
\]
The [batch](../../results/compact_ball1n9profile1_20261224.json)
peaked at 2.61 GB. The bound improves the previous 0.456725 on
this ratio. The geometric hypotheses need review, and no
dimension exclusion follows from a positive upper bound.

In dimension ten the [joint registration](../../results/compact_distance_20261223/n10/ball1lp/registration/result.json)
adds the rank, section, polygon and incenter comparisons to the
[shared edge model](../../results/compact_distance_20261223/n10/twoend1lp/registration/result.json)
in one step. It retains all 156,247 original coordinates,
739,433 inequalities, 24,133 equations and the 26 free feature
prices. The [new model](../../results/compact_distance_20261223/n10/ball1lp/result.json)
has 167,520 variables, 789,216 inequalities including signs
and 38,003 equations. The [registration](../../results/compact_ball1n10register1_20261224.json)
peaked at 7.57 GB. The [face check](../../results/compact_ball1n10fold1_20261224.json)
verified 9,227 equations by positive combination of 13,179
inequalities. After including those equations, elimination has
rank 33,585. The [first fixed point](../../results/compact_distance_20261223/n10/ball1lp/pass1/progress.jsonl)
has 133,935 variables and 726,615 inequalities. The
[bounded pass](../../results/compact_ball1n10packedpass1_20261224.json)
took 894 seconds and peaked at 2.29 GB, rounded up.
The [chain replay](../../results/compact_distance_20261223/n10/ball1lp/streamverified1/progress.jsonl)
reconstructed all 1,195,722,202 bytes of the target and all
167,520 original coordinates. The [conditioned matrix](../../results/compact_distance_20261223/n10/ball1lp/ready/result.json)
passed the second audit and native preflight with 35,104,827
nonzero coefficients. The [replay](../../results/compact_ball1n10lpstreamverify1_20261224.json)
and [export](../../results/compact_ball1n10lpbatchexport1_20261224.json)
peaked at 2.18 GB and 7.54 GB respectively, rounded up.

#### Correcting the multipliers in dimension ten

The [count identities](../../results/compact_distance_20261223/n10/ball1lp/counts1/result.json)
on the original model give \(f_0\ge232\), \(f_9\ge16\) and
\[
 \frac{f_9}{f_0}\le
 \frac{145786383615725249479}{1613740093469216049125}.
\]
The first repeats a geometric input with one multiplier.
The optimality checks concern the selected count rows only.

For normalized vertex mass the [previous certificate](../../results/compact_distance_20261223/n10/ball1lp/pool1/result.json)
gives \(\sigma<0.51481461\). To preserve it in a smaller search,
give some of its rows independent multipliers and
[combine all remaining terms](compact_angular_grouped_prices.md)
into one inequality. The [first search](../../results/compact_distance_20261223/n10/ball1lp/group1/result.json)
left 69,585 individual rows and the [second](../../results/compact_distance_20261223/n10/ball1lp/group2/result.json)
left 144,085. Both solver statuses were unknown. The second
numerical estimate was about \(0.38238\), but correcting the
residuals in the initial order raised the bound to \(2.38596\).

An inequality \(x_j\le c x_i\) can cancel a residual of size
\(\epsilon\) at \(j\) at the expense of \(c\epsilon\) at \(i\).
With the same proposed multipliers we
[ordered the coordinates](compact_angular_routes.md) by estimated
cost in units of total squared height. The correction uses
rational arithmetic in reverse order. Its
[identity](../../results/compact_distance_20261223/n10/ball1lp/routes1/result.json)
has 233,711 nonzero multipliers. Checking signs, the constant
and all 167,520 original coefficients gives
\[
 \sigma\le
 \frac{17447618797827249594523496056812941}
      {34209000000000000000000000000000000}
 <0.510031 .
\]
The [correction](../../results/compact_ball1n10routes1_20261224.json)
peaked at 3.30 GB of resident memory, rounded up.

We can also [optimize the cost of correction](compact_angular_residual.md).
Keep the original proposal \(p\) fixed after rounding to a rational
grid and clipping the inequality prices at zero. If \(s,t\) index
ordinary mass and total squared height, write
\[
 e_s+A^\top p=b e_t+v,\qquad v_t=0 .
\]
Here \(A\) contains the homogeneous rows. Since
\(x_s\le b x_t+v^\top x\), it suffices to bound \(v^\top x\)
with \(x_t\le1\). The first selection uses the rows that paid for
the previous correction and all 26 feature equations. Each new
selection adds rows violated by an auxiliary numerical point.

The [first attempt](../../results/compact_distance_20261223/n10/ball1lp/residual1/result.json)
gave only a small improvement. Its expanded search returned an
error at 6,728 rows. The [retry](../../scripts/refit_compact_angular_residual.py)
divides the numerical objective by \(2^k\) and multiplies the
proposed increments by \(2^k\) before exact correction.

| Auxiliary rows including the cap | Columns | \(k\) | Corrected upper bound, rounded up |
|---:|---:|---:|---:|
| 6,728 | 70,278 | 19 | 0.456749 |
| 8,770 | 93,975 | 13 | 0.451906 |
| 10,487 | 97,837 | 16 | 0.426723 |

Only the best candidate and the incumbent were independently
rechecked in the [final comparison](../../results/compact_distance_20261223/n10/ball1lp/residual2/result.json).
The new identity has 238,992 nonzero multipliers. All signs,
the constant and all 167,520 coefficients check exactly, giving
\[
 \sigma\le
 \frac{29896223945277193006633379243439231293}
      {70060032000000000000000000000000000000}
 <0.426723 .
\]
The [batch](../../results/compact_ball1n10residual2_20261224.json)
peaked at 3.76 GB of resident memory, rounded up. The geometric
inputs still require review. The positive upper bound gives
no dimension exclusion.

#### Opposite heights and volumes of nested faces

An edge has two endpoint heights \(H_p,H_q\) and one projected
centre. If \(X,Y\) are its two axial heights, then
\(H_q^2=H_p^2-X^2+Y^2\). This determines the sum of \(H_q^2\)
on any list where all three terms on the right are measured.
For that same list put \(D=\sum\delta\) and
\(Z=\sum\delta^2/H_q^2\), in the common units. The matrix
\[
    \begin{pmatrix}\sum H_q^2&D\\D&Z\end{pmatrix}
\]
is a sum of outer products. The
[LP rows](compact_angular_inverse_slots.md) take its quadratic
form at rational directions. Reversing the edges recovers the
same inverse moments wherever the retained walls agree.

For example, keeping an \(H_4\) component allows five releases
outside it in dimension nine. No larger spherical component can
contain it. Consequently the sum of the opposite inverse moments
on these releases must equal \(5\theta_{H_4}\). The
[recorded observations](compact_angular_inverse_slots.md#an-inspection-of-the-dimension-nine-trial)
would require this sum to exceed \(0.00434\), while the measured
\(\theta_{H_4}\) is below \(0.000813\). This rules out preserving
those observations. The trial already had residuals and the
comparison does not bound a reoptimized solution.

Three further families use the existing columns.

* [Contract the Klein chart](compact_angular_contraction.md)
  about the common centre. Along this deformation the derivative
  of a face volume and that of an exterior angle use the same
  dihedral angles. On a face of dimension \(m\), let \(S_d\)
  be the sum of normalized \(d\)-volumes times exterior angles.
  The alternating sum \(T_d=S_d-S_{d+2}+\cdots\) satisfies
  \((m-1)T_d\ge d S_d\) for even \(2\le d<m\).
* [Keep the centre fixed](compact_angular_contraction_shared.md)
  across all the larger faces containing one face. Every
  component that remains intact keeps its entire contribution
  to the squared projection height.
* [Count nearby supporting walls](compact_angular_near_walls.md)
  at the projected centre of each face. Only \(d+2\) sides
  of a \(d\)-face can have squared hyperbolic sine of distance
  below \(1/70\). This limits how many subfaces can have small
  increments in their projected heights.

| Dimension | Opposite-height rows | Contraction | Shared centre | Nearby walls | New variables |
|---:|---:|---:|---:|---:|---:|
| 8 | 8,028 | 55 | 10 | 159 | 1,065 |
| 9 | 12,980 | 112 | 15 | 198 | 1,739 |
| 10 | 20,728 | 265 | 21 | 241 | 2,796 |

The [first control](../../results/compact_agslot9v1_data_20261224.json)
and [second control](../../results/compact_agslot10v1_data_20261224.json)
bind the arrays to the respective parents. The eight-dimensional
example has 41 vertices, 164 edges and 1,411 nonempty faces.
The shared-centre check uses 20,636 partial flags. The wall
check compares 45 incidence sums against the direct counts.
These are local checks on the example. The general geometric
arguments require independent review.

#### How the graph of wall contacts limits distances

For a \(d\)-face with \(d+b\) facets count pairs of its facets
that are disjoint or meet at a nonright angle. These pairs form
the edges of a connected graph. The normal Gram matrix has one
negative direction and nullity \(b-1\). The
[graph argument](compact_angular_cycle_rank.md) gives at least
\(d+b-1+\max(0,2b-5)\) edges. It uses no Coxeter assumption on
the face. This estimate can be imposed in the same surplus
classes as the ordinary face counts.

The graph also constrains distances. Select any \(q\ge d+3\)
sides of the face. Include the original retaining walls, which
have height zero at its projected centre. In the singular
component one must delete at least \(q-d\) nodes to leave a
positive definite Gram matrix. Removing one endpoint of each
edge with contact at least \(1/\sqrt2\) suffices. Every such
edge therefore contributes to the following estimate. If
\(a_Y\) is the hyperbolic sine of the distance to side \(Y\),
the [sum of the normals](compact_angular_cycle_energy.md) gives
\[
     \sum_{Y\ {\rm selected}} a_Y^2
        \ge \frac{(12/5)(q-d)-6}{q}.
\]
Averaging over all subsets of size \(2d+5\) gives a linear
bound for every larger number of sides.

Three more comparisons use the same centre. On a face \(F\)
let \(\eta\) be the squared hyperbolic secant of distance to
its projected centre. The [radial calculation](compact_angular_radial_flux.md)
keeps the integral of \(\eta^2\) as well as that of \(\eta\).
This bounds the boundary terms in the volume comparison from
both sides. The [Gaussian comparison](compact_angular_polar_variance.md)
uses second moments of the directions maximizing at a vertex.
The [edge comparison](compact_angular_shared_charge.md) multiplies
the endpoint inequality by a sum of heights on the common
retaining walls.

| Dimension | Contact counts | Height sums | Radial moments | Gaussian moments | Edge comparison | All nine families | New variables |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 256 | 17 | 8,028 | 1,582 | 31 | 18,166 | 1,334 |
| 9 | 323 | 20 | 16,313 | 2,534 | 36 | 32,531 | 2,136 |
| 10 | 400 | 23 | 44,297 | 3,906 | 41 | 69,922 | 3,544 |

The last two columns include the four families in the previous
table. Row counts exclude signs of new variables. Both
[dimension-nine](../../results/compact_agslot9v2_data_20261224.json)
and [dimension-ten](../../results/compact_agslot10v2_data_20261224.json)
controls evaluate the proposed extensions on the example in
dimension eight. The height comparison checks 346 subsets.
For the 657 ridge channels the control uses the actual volumes
and an auxiliary rational mixture of two ball radii per occupied
class. This tests 4,114 parent divergence rows and 8,028 new rows
on a common assignment. It does not compute the actual integrals
or prove feasibility of the entire LP.

The [dimension-nine registration](../../results/compact_distance_20261223/n9/slot1lp/registration/result.json)
keeps all 570,752 inequalities, 25,966 equations and 119,000
measurements of the inradius model, including all 26 free feature
prices. The nine families add 844 equations and 31,687 inequalities.
With the signs of the 2,136 new variables, the [extended LP](../../results/compact_distance_20261223/n9/slot1lp/result.json)
has 121,136 variables, 604,575 inequalities and 26,810 equations.
Registration checks retention and the local tests. The geometric
proof and the optimization are separate steps.

The [second elimination round](../../results/compact_distance_20261223/n9/slot1lp/fold2/result.json)
closed the implied equations at rank 24,753. The
[exact reduction](../../results/compact_distance_20261223/n9/slot1lp/pass1/result.json)
verified all source rows and reached a fixed point with 96,383
variables and 552,730 scalar inequalities. The
[peak process-tree RSS](../../results/compact_slot1n9packedpass1_20261224.json)
was 1.56 GB. Replay and the audit after conditioning are separate.

### Three further incidence comparisons

The [connected vertex argument](compact_angular_connected.md) uses
three positions on a path or fork, with reflections on an ordinary
path. A maximum in a connected class is impossible if the selected
edges all return to that class. This forces a disconnected vertex
for \(n\ge9\). More locally every face retained by \(B_r\) for
\(2\le r\le n-6\) has at least two disconnected vertices. Summing
the two ends of an edge yields three mass inequalities on the
original coordinates. No choice of a maximizing polygon is needed.

The [arriving sides](compact_angular_arrivals.md) count each new
wall once in the Gram matrix, then average its cost over the
simplex that reaches it. The [short edge comparison](compact_angular_brief_edges.md)
shares a single height budget among disjoint exchanges and the
opposite corners. Including the connected vertex rows, these
families add 103 rows in dimension nine and 123 in dimension ten,
before the signs of the 215 and 304 new variables.
The [local control](../../results/compact_agarrival9v1_data_20261224.json)
checks 10,127 face and vertex incidences and all 328 directions
at the 41 vertices of the compact eight-dimensional example.
All three transfer inequalities have positive slack there.
The example has no qualifying short pair. The ordinary \(B_r\)
incidence rows start in dimension nine and the code checks their
component multiplicities separately. These checks concern the
proposed rows and leave dimensions nine and ten open.

The [dimension-nine registration](../../results/compact_distance_20261223/n9/arrival1lp/registration/result.json)
kept all 121,136 earlier measurements, 26,810 equations and
604,575 inequalities. The [new input](../../results/compact_distance_20261223/n9/arrival1lp/result.json)
has 121,351 measurements, 26,864 equations and 604,839 inequalities.
The [dimension-ten control](../../results/compact_agslot10v3_data_20261224.json)
combines these three families with the preceding nine on the
inradius model. Neither check supplies an exclusion certificate.

The [arrival reduction](../../results/compact_distance_20261223/n9/arrival1lp/pass1/progress.jsonl)
checked the 8,099 forced equations again and reached a fixed
point with 96,544 variables and 552,994 inequalities. The
[reduction job](../../results/compact_arrival1n9packedpass1_20261224.json)
peaked at 1.45 GB. A fixed point here records the end of presolve.
It still requires replay and conditioning before a solve.

#### Pricing the common walls of an edge

The endpoints of an edge have the same retaining diagram after
the two exchanged walls are removed. Its component ranks bound
how much mass can be sent to each possible opposite end.
In the [full table](compact_angular_rank_exchange.md) two
branches of the same type may use different sets of walls.
The [check on the compact example](../../results/compact_agedges9v1_data_20261224.json)
identified a shared branch on 93 of its 164 edges. The table
would introduce 33,977 variables in dimension nine and 58,012
in dimension ten.

The [projected formulation](compact_angular_rank_prices.md)
uses only the old rank measurements for these comparisons.
It keeps the price inequalities implied by the table. It
may lose information about simultaneous assignments.
The [projection check](../../scripts/check_compact_angular_rank_exchange.py)
adds the exact price rows, margin equations and sign constraints
to eliminate the new columns. Of 13,974 projected inequalities
in dimension nine, [147 are negative](../../results/compact_edge_projection9v1_data_20261224.json)
on the saved approximate trial for the inradius LP. The largest
deficit in the recorded scaling exceeds \(0.08525\).
It occurs at the second node of \(H_4\) with retaining ranks
\((1,1,2,4)\). The [six-variable comparison](compact_angular_rank_prices.md#a-six-variable-example)
gives a weaker version with small coefficients. The trial has
numerical residuals. These checks do not establish separation
from a feasible point of the earlier LP.

The [direct generator](compact_angular_rank_prices.py) gives
23,473 price rows in dimension ten. The
[local checks](../../results/compact_agrprice9v1_data_20261224.json)
include all 8,110 price rows on the eight-dimensional example,
the [singleton exchanges](compact_angular_native.md), and
[marks in shared groups](compact_angular_group_marks.md).
There are six further [long polygon inequalities](compact_angular_long_corners.py)
in each target dimension. They use common weights on faces.
The [proposed lower bound](compact_angular_outer_polygon.md#long-corners-persist-under-normalization)
on the weighted number of corners of polygons with at least
five sides is \(5/2496\) times the total squared vertex height.
The argument includes arbitrarily large dihedral labels.
The finite example has 80 long corners, eight nonproduct
facets and three product facets. The checks on its facets
apply only to the eight nonproducts.

The combined models retain all parent measurements, equations
and inequalities, including all 26 free feature coefficients.
The price comparison adds no variables. Other families in the
same registration add measurements. Dimension nine starts from
the arrival model. Dimension ten [checks the families together](../../results/compact_agrprice10v1_data_20261224.json)
on the inradius model.

| Dimension and registration | Measurements | Equations | Inequalities including signs | Peak process tree RSS |
|---|---:|---:|---:|---:|
| [9](../../results/compact_distance_20261223/n9/rprice1lp/registration/result.json) | 122,654 | 27,527 | 623,151 | [6.07 GB](../../results/compact_rprice1n9register1_20261224.json) |
| [10](../../results/compact_distance_20261223/n10/rprice1lp/registration/result.json) | 174,034 | 40,713 | 893,955 | [8.71 GB](../../results/compact_rprice1n10register1_20261224.json) |

The [dimension-nine reduction](../../results/compact_distance_20261223/n9/rprice1lp/pass1/progress.jsonl)
reached a fixed point at 97,184 variables and 571,265 inequalities.
The [guarded run](../../results/compact_rprice1n9packedpass1_20261224.json)
peaked at 1.49 GB of process-tree RSS. The [first replay](../../results/compact_rprice1n9lpstreamverify1_failure_20261224.json)
rejected a change to a registered source. After both original sector
files were restored to their registered hashes, a [fresh replay](../../results/compact_distance_20261223/n9/rprice1lp/streamverified2/result.json)
reconstructed all 122,654 coordinates and the entire reduced matrix.
The [conditioning audit and preflight](../../results/compact_distance_20261223/n9/rprice1lp/ready/result.json)
passed. The [price transfer](../../results/compact_distance_20261223/n9/rprice1lp/pool1/result.json)
checks the old rational bound on the new input before selecting
255,968 rows for a search. The selection retains all 26 free feature
prices. Any resulting identity must hold on the original input.

The [first search](../../results/compact_distance_20261223/n9/rprice1lp/profile1/result.json)
reached the 660-second limit after 103 iterations. IPX returned
neither a point nor multipliers. The exact check recovered only the
earlier upper bound of 0.434819. The [process tree](../../results/compact_rprice1n9profile1_20261224.json)
peaked at 2.94 GB. The [two-stage search](../../scripts/checkpoint_compact_angular_profile.py)
checks that the selected rows are identical before saving the numerical
proposal. The second batch reopens the frozen input and checks the
repaired and inherited identities independently.

On the [second numerical run](../../results/compact_distance_20261223/n9/rprice1lp/proposal1/result.json)
IPX supplied 217,719 prices with status unknown. The
[first exact correction](../../results/compact_distance_20261223/n9/rprice1lp/profile2/result.json)
gave an upper bound above one. Reordering the
[payments](../../results/compact_distance_20261223/n9/rprice1lp/routes1/result.json)
gave 0.854573. Optimizing their cost gave successively
[0.538826](../../results/compact_distance_20261223/n9/rprice1lp/residual1/result.json)
and [0.481497](../../results/compact_distance_20261223/n9/rprice1lp/residual2/result.json).
All three bounds are weaker than the inherited one.
The [last test](../../results/compact_distance_20261223/n9/rprice1lp/residual3/result.json)
uses the inequality \(v^\top x\le\sum_j\max(v_j,-c)x_j\)
for nonnegative \(x\) and \(c>0\) in the numerical search
for a correction. This reduces the range of objective coefficients.
The [checker](../../scripts/enclose_compact_angular_residual.py)
still uses the original rational rows. Three attempts returned prices,
one ended in a solver error and two reached their time limit. None
improved the verified 0.481497 from the previous correction.
The best checked upper bound on \(\sigma\) remains 0.434819.

#### When a retained component has to come from another branch

Deleting the end wall of an \(A_5\) leaves an \(A_4\).
If the opposite deletion supplies no such branch, the opposite
vertex must already have a separate \(A_4\). The [branch
inequalities](compact_angular_branch_prices.md) charge against
the amount available at that vertex. They use the existing
columns, so the comparison can be tested at the same values
of the edge prices and threshold.

The [control](../../results/compact_agbranch9v1_data_20261224.json)
checks 7,119 branch rows, 1,065 [singleton comparisons](compact_angular_native_mixed.md)
and 13 [section comparisons](compact_angular_long_sections.md)
on the 41 vertices of the eight-dimensional example. The
section argument proposes \(13C\ge20v\) for the whole chamber
in dimensions nine and ten, where \(C\) counts corners on
polygons with at least five sides and \(v\) counts vertices.
It uses \(11C\ge10v\) on nonproduct sections of dimensions
six through nine. The test in dimension eight checks the
latter inequality on the chamber.

The [comparison](../../results/compact_branch_trial9v1_data_20261224.json)
evaluates rational expressions on the saved numerical trial
in dimension nine. Among 13,143 branch rows, 11,945 had an
earlier row with the same prices and threshold. In 127 cases
the trial passed the earlier row and failed the new one.
All 183 branch violations use columns of the selected LP.
Among the singleton rows, 31 of 1,588 evaluated rows failed.
Another 157 need new columns and were skipped. One section
comparison failed, for a marked \(E_8\) at grade one.
These comparisons test one trial assignment. They give no optimum or
exclusion certificate for the model.

#### What the two endpoints measure in common

The [joint lift](compact_angular_outside_prices.md) uses one incenter
throughout. An edge retains all but one of the walls at either end.
Each retained component either stays separate or joins the new wall.
Its [energy](compact_angular_retained_energy.md) is unchanged, since it
uses the same heights and inverse Gram matrix. If two retained walls
are singletons at their respective ends, the [other two edges](compact_angular_paired_starts.md)
obtained by releasing them share a constraint from the angle between
the new walls. This comparison uses the axial heights already measured
on the first edge.

At a vertex, all components have the [same inverse height](compact_angular_shared_height.md).
Splitting the excess over their minimum energies gives a positive
semidefinite matrix. The LP tests its quadratic form at rational
vectors. The face comparisons count [failed exchanges](compact_angular_failures.md)
and integrate [disjoint sectors](compact_angular_normal_tubes.md) normal
to exceptional ridges. The latter use both volume and radial energy.

The [control](../../results/compact_agtube9v1_data_20261224.json)
evaluates 32,580 rows in nine families on the dimension-eight
fixture. It checks 218 ordered pairs of components and ten contact
bounds at four exceptional supports. The example has no marked pair
where both released singleton walls are replaced by singletons.
The larger failed exchanges have separate counting tests. For the
radial moments the test uses an auxiliary mixture of balls matched
to the actual volumes. These checks leave the uniform geometric
arguments to be reviewed.

The [column check](../../results/compact_tubecheck9v1_data_20261224.json)
matches all 53,795 dimension-nine inequalities to the existing
122,654 coordinates. The [dimension-ten control](../../results/compact_agtube10v1_data_20261224.json)
uses its own parent. All [86,385 inequalities](../../results/compact_tubecheck10v1_data_20261224.json)
use the existing 174,034 coordinates. These proposed rows are
separate from the price search above.

An [exact evaluation](../../results/compact_tubecheck9v2_data_20261224.json)
at the saved dimension-nine trial gives the following counts.
The middle column restricts each family to inequalities whose
variables all occur in the numerical search. Eleven further
violations appear on setting unmeasured coordinates to zero.

| Measurement | Rows with all variables present | Violations among these rows |
|---|---:|---:|
| Outside components | 7,299 | 116 |
| Surviving branches | 13,143 | 155 |
| A singleton and another direction | 1,745 | 61 |
| Long polygons in sections | 24 | 0 |
| Retained energy | 14,111 | 11 |
| Two singleton exchanges | 7,100 | 14 |
| Normal sectors | 464 | 54 |
| Common inverse height | 9,720 | 390 |
| Failed exchanges | 153 | 45 |
| **Total** | **53,759** | **846** |

The numerical point already has residuals on selected rows and
larger discrepancies on omitted rows. These counts measure the
trial only. They cannot establish independence from the parent
constraints or exclude a chamber.

The [dimension-nine registration](../../results/compact_distance_20261223/n9/tube1lp/registration/result.json)
retains every earlier row and all 26 feature prices. Adding the
53,795 comparisons gives 676,946 inequalities, 27,527 equations
and 122,654 variables. The [exact reduction](../../results/compact_distance_20261223/n9/tube1lp/pass1/progress.jsonl)
reached a fixed point at 624,915 inequalities and 97,184 variables.
The [registration](../../results/compact_tube1n9register1_20261224.json)
used 6.30 GB of peak process-tree resident memory rounded up,
and the [packed reduction](../../results/compact_tube1n9packedpass1_20261224.json)
used 1.87 GB. The [independent replay](../../results/compact_distance_20261223/n9/tube1lp/streamverified1/result.json)
checked every original constraint, reconstructed all 122,654
coordinates and compared every byte of the reduced matrix. Its
[process tree](../../results/compact_tube1n9lpstreamverify1_20261224.json)
peaked at 1.65 GB. A fixed point establishes neither feasibility nor
infeasibility.

The [two-pass exporter](../../scripts/export_ready_compact_scalar_batches.py)
keeps the rescaling and the numerical writer in separate processes.
The first pass checks the inverse substitutions and records the digest
of its checkpoint in the watchdog output. This checkpoint alone cannot
authorize a solve. The second pass requires the same command followed
by `--checkpoint-ledger` and the path to the first watchdog record.
It checks that record against the helper sources and exact files,
reopens the scaled rows, repeats the full cone audit and checks the
native input. Each scalar margin row shares its immutable rational
coefficients with the original row. The [first pass](../../results/compact_tube1n9condition1_20261224.json)
peaked at 2.30 GB of resident memory and the [second](../../results/compact_tube1n9finish1_20261224.json)
at 1.60 GB, both rounded up. The [full post-conditioning audit and preflight](../../results/compact_distance_20261223/n9/tube1lp/ready/result.json)
passed for all 33,528,820 nonzero affine coefficients.

The [price transfer](../../results/compact_distance_20261223/n9/tube1lp/pool1/result.json)
rechecked the same 259,761 nonzero multipliers on both original
matrices. It collected 177,282 rows, including the 857 discrepancies
above. The [auxiliary LP](compact_angular_subprice.md) permits
decreases as well as increases in the chosen inequality multipliers
and keeps all equation multipliers free.

* The [simplex search](../../results/compact_distance_20261223/n9/tube1lp/subprice1/result.json)
  on 41,255 rows reached its 130-second limit after 44,906 iterations.
  It returned no usable multipliers.
* The [interior-point search](../../results/compact_distance_20261223/n9/tube1lp/subprice2/result.json)
  on 31,055 rows returned 18,367 proposed multipliers with status
  unknown. Exact correction on the original coefficients gave
  0.857917 rounded up, weaker than the inherited identity.

The [next search](compact_angular_increments.md) starts at the
checked identity. A change of zero in the multipliers is feasible.
All nonunit comparisons from row 570,752 onward can change, including
the 48,745 intermediate comparisons absent from the earlier selection.
The other 3,654 intermediate rows are coordinate nonnegativity
constraints. The search accounts for them through the available
unit multipliers. All 27,527 equation multipliers remain free.

After 46,035 simplex iterations the numerical proposal appeared to
save about \(0.00000607\). At the full step the
[exact correction](../../results/compact_distance_20261223/n9/tube1lp/increment1/result.json)
raised 0.434812 to 0.434960, both rounded up. At one sixteenth of
the step it gave 0.434825. An independent calculation checked every
coefficient of the better candidate and the inherited identity on
the original model. The [process tree](../../results/compact_tube1n9increment1_20261224.json)
peaked at 1.963 GB of resident memory rounded up. The best checked
upper bound on normalized vertex mass \(\sigma\) remains 0.434819.
These experiments leave the optimum open. To exclude a chamber by
this test one needs a nonpositive upper bound.

The [tangent LP](compact_angular_tangent.md) searches first for a
decreasing direction. Positive prices allow small changes in either
direction. An exact line search then limits the size of the step.
The [checked step](../../results/compact_distance_20261223/n9/tube1lp/tangent1/result.json)
changes two nonunit multipliers. It reduces the upper bound from
0.43481805068 to 0.43481804791, both rounded up. The auxiliary LP
needed only four pivots, but the available step was less than
0.000000003. Its optimum concerns the direction alone. A separate
pass over the original rows checked both identities by variable
name, including the constant and all signs. The [whole run](../../results/compact_tube1n9tangent1_20261224.json)
peaked at 616 MB of resident memory rounded up. The upper bound
at six decimal places and the dimension question are unchanged.

The [separate polygon comparison](compact_angular_outer_polygon.md)
uses equal prices. Its proposed restriction on six or more sides
concerns a maximizing polygon only. The local \(E_7\) example in
dimension nine has infinite volume and an arbitrary interior
center. It tests the limits of those height comparisons.

#### One center for polygon areas and four-face volumes

The [proposed comparison](compact_angular_weighted_four.md) weights each
face by the squared length of the projection of one timelike vector onto
its span, with the sign reversed. At a vertex this gives the same squared
height as in the angular LP. The normalized weights at the vertices sum
to one even when the ordinary mass approaches zero.

There are two ways to measure the area of a polygon. At each corner the
exterior angle minus the turn about the projected center gives the area
of the sector in units of \(2\pi\). The retaining walls also give a lower
bound on the polygon weight. Combining the two measurements compares
the weighted turns and ordinary volumes in each component count.

For four-faces, Gauss–Bonnet expresses the weighted volume using the
same polygon areas, [pairs](compact_angular_pair_charge.md) of released
walls at polygons and [quartets](compact_angular_quartet_charge.md)
at vertices. Applying the divergence theorem twice bounds that volume
from above. One tangent to the combined radial integral gives the
comparison on each sector. This leaves 15 four-face rows in each
dimension and five sector rows per possible polygon component count.
All 26 feature prices remain free.

The [first test](../../results/compact_agfour9v1_failure_20261224.json)
could not add elements from two separately constructed copies of the
quadratic field. Sharing a single copy resolved this problem. The
[control](../../results/compact_agfour9v2_data_20261224.json) checks
1,411 faces, 316 polygons and 1,148 corners of the compact example.
All 45 inequalities pass even with adverse turn endpoints and every
radial distribution compatible with the measured volumes.

The [dimension-nine diagnostic](../../results/compact_fourcheck9v1_data_20261224.json)
matches all 50 inequalities to coordinates in the saved trial. It finds
22 violations, including both sector and four-face rows. The trial
already violates older inequalities. The
[dimension-ten check](../../results/compact_fourcheck10v1_data_20261224.json)
matches all 55 rows to existing coordinates. This comparison is separate from
the registered extension above. It proves neither independence nor a
dimension exclusion. The geometric argument awaits review.

#### What the sides tell us about the interior

The [joint comparison](compact_angular_flux_balance.md) uses the
projection of the same incenter on the faces of dimensions two,
four, six and eight. Write \(W_F\) for the squared projection height
on a face and \(H\) for the height function. In a polygon the
divergence theorem expresses the integrals of \(W_F/H^2\) and
\((W_F/H^2)^2\) in terms of its area and two sums over the sides.
Each half of a side contributes just an arctangent and radicals.
In higher dimensions the [even-face calculation](compact_angular_even_flux.md)
combines the Gauss–Bonnet identities before estimating their quadratic
terms. The rows use the existing face measurements, including the
four-face comparisons above.

The [control](../../results/compact_agflux9v1_data_20261224.json)
on the eight-dimensional chamber distinguishes three estimates.
Using only \(0\le W_F/H^2\le1\) certifies 692 of the 705 inequalities.
Taking the extreme vertex heights on each face certifies 698.
Enclosing the two side sums on all 316 polygons certifies **all 705**.
The last check leaves the higher-dimensional integrals free within
their vertex bounds. Its [peak process-tree memory](../../results/compact_agflux9v1_20261224.json)
was 0.68 GB rounded up.

The [dimension-nine trial](../../results/compact_fluxcheck9v1_data_20261224.json)
violates 166 of the 848 comparisons. Every variable in these rows
was present in the trial. The [dimension-ten check](../../results/compact_fluxcheck10v1_data_20261224.json)
matches all 1,033 comparisons to existing coordinates. These checks
use the earlier model with 623,151 inequalities in dimension nine
and 893,955 in dimension ten. The proposed comparisons are separate
from the 53,795 and 86,385 additional inequalities above.
The trial already violates parent constraints. The geometric
arguments for this test await independent review.

#### How much of a polygon side is left

At a corner of angle \(\theta\), cut a length
\(\operatorname{artanh}(\cos\theta)\) from each incident side.
This moves the perpendicular to the point where it shares an ideal
endpoint with the neighboring side. The [length comparison](compact_angular_corner_lengths.md)
shows that in a polygon with at least five sides the two remainders
at every corner have sum greater than \(2\log 2\). In a quadrilateral
the corresponding bound depends on the opposite angle. Pairing
opposite corners removes the need to record which angles occur
together. Both estimates give linear inequalities on the three
existing measurements of each corner.

The [sectors](compact_angular_sector_variance.md) of these radii can
also be enlarged to disjoint [kites](compact_angular_kites.md).
Integrating the excess of the squared height over its minimum there
gives another comparison using the same data. The proposed
[joint test](compact_angular_face_comparisons.py) uses the same
projection on each face as the preceding comparisons.

The [eight-dimensional control](../../results/compact_agfc9v1_data_20261224.json)
checked 1,181 corner pairs and 1,740 distances from corners to
supporting lines. All 975 inequalities passed, including the earlier
705, the 84 side-length comparisons and the 186 sector comparisons.
The [saved dimension-nine trial](../../results/compact_fccheck9v1_data_20261224.json)
violates exactly 166 of the 1,148 rows. All 300 new rows pass at this
trial. Thus the 166 discrepancies come entirely from the earlier rows.
Agreement at one numerical point does not establish redundancy.
The [dimension-ten column check](../../results/compact_fccheck10v1_data_20261224.json)
matches all 1,378 inequalities to the existing 174,034 variables.
Both tests use the earlier registered models. The geometric proof
and the effect of the combined rows on the optimum remain open.

The [angle of parallelism](compact_angular_parallelism.md) gives
another way to use the shortened sides. At a corner of a polygon
with at least five sides, the two directions toward the next ideal
endpoints fit inside the corner angle. The equal projection heights
at the two ends of a side let us sum this estimate using only
measurements at the near end. The [product comparison](compact_angular_shortened.md)
also retains a lower bound for the product of the distances to the
two sides, measured by their hyperbolic sines.

On the [eight-dimensional example](../../results/compact_agsp9v1_data_20261224.json)
all 288 angle and 108 product comparisons passed. The
[dimension-nine trial](../../results/compact_spcheck9v1_data_20261224.json)
satisfies all 462 new inequalities on measured columns. The
[dimension-ten check](../../results/compact_spcheck10v1_data_20261224.json)
matches all 528 inequalities to the original columns. These
comparisons have been tested separately from the registered LP.

### The separate maximum-height condition

The [enclosing ball](compact_angular_contact_balance.md) connects
maximum-height tests to the sums in the angular LP. Its supporting
vertices have positive weights summing to one, each at most one half,
and their weighted tangent directions sum to zero. This gives a lower
bound for the sum of squared heights measured from the original
incenter. The argument also applies after projecting off the normal
span of a branch. The smaller list of possible diameter endpoints in
dimension nine requires a separate argument. Two cases involving
\(E_7\) must still be allowed at the enclosing ball. These proposed
rows depend on the earlier geometric exclusions and do not force a
positive fraction of all vertices to be supporting vertices.

At either endpoint of a suitably chosen diameter the diagram is
irreducible or has one singleton next to a large component. In the
second case following the singleton edge gives another vertex of
the same type. Its large component has the same energy. The two
diameter endpoints cannot be partners on this edge. Thus twice
the number of eligible irreducible vertices plus the number of
eligible singleton vertices is at least four. We can also count
the common energy just once per pair.

The [control](../../results/compact_agcb9v1_data_20261224.json)
recovers the height sum and vertex count from all 41 vertices
in dimension eight and checks five branch inverses. It does
not test the restrictions on diameter endpoints in higher dimensions.
In [dimension nine](../../results/compact_cbcheck9v1_data_20261224.json)
the saved trial fails the count and the comparison using the shared
energy. All five rows involve only measured coordinates. The
[dimension-ten check](../../results/compact_cbcheck10v1_data_20261224.json)
matches all five rows to original columns. These tests use the
earlier registered models and leave independence and optimality open.

The same balance applies inside each of the
[specified Coxeter sections](compact_angular_section_balance.md)
of dimension six, seven or eight. The projection preserves the
original vertex heights. Subtracting a common floor from the
remaining energy gives one inequality per type of retaining
diagram. The [control](../../results/compact_agsectbal9v1_data_20261224.json)
covers 46 incidences on the two eligible six-faces. Both have
label five, so the label-four row has zero mass on the example.
The [dimension-nine trial](../../results/compact_sectbalcheck9v1_data_20261224.json)
satisfies all four inequalities. The [dimension-ten check](../../results/compact_sectbalcheck10v1_data_20261224.json)
matches eight rows to existing columns.

### What the two ends of a diameter force

The [diameter argument](compact_angular_diameter_edges.md) uses the
endpoint classification of the contact balance. Each possible endpoint
lies on a unique edge retaining \(B_8,D_8,E_8\) in dimension nine or
\(D_9\) in ten. Both ends of every such edge belong to the listed
classes, and the two diameter endpoints lie on different edges.
Consequently the chamber has at least four vertices of those types.
Only two need realize the diameter. There are four count comparisons
in total, including two for polygons and three-faces.

For the [three height comparisons](compact_angular_paired_balance.md)
the key quantity is the squared height after projecting the original
incenter onto an edge. Both endpoints contribute the same projected
quantity. Their supporting weights in the enclosing ball have a joint
upper bound, so only part of this common contribution is needed.
The [example check](../../results/compact_agpairbal9v1_data_20261224.json)
recovers the projection at both ends of four edges, two of type
\(D_7\) and two of type \(E_7\). All seven rows use columns present
in the [dimension-nine trial](../../results/compact_pairbalcheck9v1_data_20261224.json)
and [dimension-ten model](../../results/compact_pairbalcheck10v1_data_20261224.json).
The first trial fails three counts and one height comparison.

The [ordinary-count diagnostic](compact_angular_diameter_counts.md)
tests how much of the argument survives with only a selected set of
multipliers. In dimension nine the [exact LP](../../results/compact_distance_20261223/n9/tube1lp/edgecount1/result.json)
uses 15,353 variables, 32,532 inequalities including the scale bound,
and 4,534 equations including all 26 feature equations. With the total
vertex count at most one, the largest chamber count is \(1/132\).
The maximizing point has facet count \(7/66\) and vertex count one.
It [satisfies all four diameter counts](../../results/compact_diampoints1_data_20261224.json)
strictly. Hence even after adding those four rows the selected
relaxation still permits the ratios of 14 facets and 132 vertices per
chamber. Its zero extension fails the three new height comparisons
and, on the full parent, 6,071 inequalities and 279 equations.
Whether a different extension exists is open.

In dimension ten both [direct searches](../../results/compact_distance_20261223/n10/ball1lp/edgecount1/result.json)
reached their time limits. The [dual search](../../scripts/probe_compact_diameter_prices.py)
uses exactly the same 30,270 selected comparisons and equations,
with the original column signs. Its [exact prices](../../results/compact_distance_20261223/n10/ball1lp/diamprice1/result.json)
certify maxima of \(1/232\) for the chamber count and \(1/2\) for
the eligible edge count at unit vertex count. Both upper estimates
were checked against the full original by replaying every coefficient.
The [maximizer of the chamber count](../../results/compact_dpricepoints10v1_data_20261224.json)
again satisfies all four diameter counts strictly. Setting all
unused coordinates to zero fails the three new height comparisons,
3,769 original inequalities and 213 original equations.

**Why larger minimum counts do not suffice.** Write \(U\) for chamber
count and \(C_i\) for the four counts on the left of the diameter
inequalities. In either selected relaxation there is an exact point
\(x\) with \(U(x)>0\) and a second point \(r\) with \(U(r)=0\)
and all \(C_i(r)>0\). In ten dimensions the four values on \(r\)
are \(1/2,1/2,1/3,1/4\) in order of increasing face dimension.
For any finite \(K_i\), take \((1-t)x+tr\) with \(t<1\) sufficiently
close to one. The chamber count is positive and every
\(C_i\ge K_i U\) holds by continuity. This explains the limitation
of these selected rows even if the four minimum counts improve.
The argument says nothing about the feasibility of the full LP.

The [common lift](compact_angular_enclosure.md) keeps the face, side,
contact, section and paired comparisons together. The
[nine-dimensional control](../../results/compact_agencl9v1_data_20261224.json)
authenticates the five sets of measurements and reproduces 1,626
proposed inequalities. The [ten-dimensional extension](compact_angular_nested_balance.md)
uses the same projections on the containing polygons and three-faces.
Its [first check](../../results/compact_agencnest10v1_failure_20261224.json)
lacked the example's wall products. After measuring those from the
unit normals the [control](../../results/compact_agencnest10v2_data_20261224.json)
verifies 28 incidences on six faces in dimension eight. The generator
produces 1,926 common inequalities and 12 additional comparisons in
dimension ten. These checks concern the lifts and coefficient arrays.
Neither dimension has been excluded. Independent review of the
geometric inputs is pending.

The [dimension-nine registration](../../results/compact_distance_20261223/n9/enclosure1lp/registration/result.json)
retains every parent constraint and all 26 free feature prices.
The [combined system](../../results/compact_distance_20261223/n9/enclosure1lp/result.json)
has 122,654 variables, 27,527 equations and 678,572 inequalities.
The [first reduction](../../results/compact_distance_20261223/n9/enclosure1lp/fold1/progress.jsonl)
uses 11,645 inequalities to prove that 8,099 rows must be tight.
The rank of the equations increases from 20,540 to 25,470.
The [registration](../../results/compact_enclosure1n9register1_20261224.json)
and [face reduction](../../results/compact_enclosure1n9fold1_20261224.json)
peaked at 2.282 GB and 0.740 GB of process-tree resident memory,
respectively, rounded up. These stages provide no objective estimate.

The [draft](../../results/compact_distance_20261223/n9/enclosure1lp/draft1/progress.jsonl)
eliminates 25,470 variables, 18,596 constant inequalities and
33,438 duplicates. The [separate audit](../../results/compact_enclosure1n9audit1_20261224.json)
indexes the remaining 626,538 rows in a file of byte positions.
The [equivalence check](../../results/compact_enclosure1n9pass1_20261224.json)
authenticates this index and the exact audit, then checks each
original constraint and the positive proofs of the forced equations.
The [fixed point](../../results/compact_distance_20261223/n9/enclosure1lp/pass1/result.json)
has 97,184 variables. The [preparation script](../../scripts/prepare_compact_angular_audited.py)
uses hard links for the checked matrix and proof. The two stages
peak at 1.320 GB and 1.162 GB of resident memory, rounded up.
The [independent reconstruction](../../results/compact_enclosure1n9images1_20261224.json)
reproduced all 1,275,722,765 bytes of the reduced matrix. The
[second replay](../../results/compact_distance_20261223/n9/enclosure1lp/streamverified1/result.json)
checks every source constraint and the exact congruences. The
[conditioning pass](../../results/compact_enclosure1n9condition1_20261224.json)
verified both inverse maps. Available physical memory then fell
to 5.731 percent during the first [post-conditioning audit](../../results/compact_enclosure1n9finish1_failure_20261224.json).
The [indexed exporter](../../scripts/export_ready_compact_scalar_indexed.py)
reopens the authenticated checkpoint and reads the conditioned rows
from disk during the same fixed-point test. Its
[second attempt](../../results/compact_enclosure1n9finish2_20261224.json)
peaked at 2.815 GB and completed the
[audit and preflight](../../results/compact_distance_20261223/n9/enclosure1lp/ready/result.json).
This preflight covers the enclosing-ball model only.

### Gale diagrams and the fourteen-facet class

[Burcroff, p. 39, footnote 2](https://arxiv.org/pdf/2201.03437#page=39)
credits Felikson and Tumarkin with an unpublished argument for
dimension at most eight at five extra facets. We give the reasoning
for the remaining nine-dimensional case explicitly. We do not assume
the result of those notes or claim priority for the exclusion.

Take a compact nine-chamber with fourteen facets. A
[proposed exclusion](compact_angular_fourteen.md) begins with its
disjoint pairs of facets. At a [paired endpoint](compact_angular_fourteen_endpoints.md)
all meeting labels are at most three. The
[five-dimensional sections](compact_angular_fourteen_sections.md)
and their [seven-sided case](compact_angular_fourteen_seven.md)
then exclude the two spherical types needed for a five-wall minimal
empty set. The [last seven-face](compact_angular_fourteen_intersections.md)
has ten facets. Its Gale diagram leaves just three possibilities,
all excluded by inverse Gram diagonals on the actual walls.

This would force at least fifteen facets and 144 vertices. The
equation setting the fourteen-facet count to zero excludes the entire
earlier family obtained by adding the saved zero-chamber direction to
the ordinary-count maximizer. In dimension ten the separate estimate
of at most two disjoint pairs applies to proper nine-faces with
fourteen sides. A developed Coxeter nine-chamber can also use the
minimum of 144 vertices.

The [omitted pair calculation](compact_angular_gale_stars.md)
counts the two outer groups on each three-edge path. At a long
polygon corner their sizes sum to at most three. The
[three-face comparison](compact_angular_three_face_edges.md)
counts short paths in the original diagram of the walls retaining
an edge. Both calculations use existing columns. The
[orthogonal extension argument](compact_bugaenko_extensions.md)
concerns particular arithmetic lattices and cannot be imposed on an
arbitrary chamber. All of these arguments remain subject to source
review. No reviewed dimension bound changes.

The [exact controls](../../results/compact_agmcface9v1_data_20261224.json)
compare Gale minors and Gram positivity for all 210 possible vertex
sets of the [six-dimensional example](../../data/known_examples/p6_10_exact_certificate.json).
They recover the same 31 vertices. The group tests use 327 omission
graphs in that example and 1,909 in the eight-dimensional chamber.
The three-face check counts 3,444 edge incidences on all 374 three-faces
of the latter. The [separate arithmetic controls](../../results/compact_bugaline1_data_20261224.json)
check the basis changes, residue calculations and projection constants.
These are checks of identities, not replays of the literature inputs.

The [nine-dimensional diagnostic](../../results/compact_mcfacecheck9v1_data_20261224.json)
uses the old numerical profile. The
[ten-dimensional check](../../results/compact_mcfacecheck10v1_data_20261224.json)
checks column availability. Neither optimizes the new proposals.

| Comparison | Rows in 9 | Fully assigned in 9 | Failed among those | Rows in 10 |
|---|---:|---:|---:|---:|
| Omitted pairs | 120 | 95 | 10 | 190 |
| Three-face paths | 468 | 351 | 178 | 784 |
| Fourteen facets and consequences | 3 | 3 | 2 | 6 |
| Total | 591 | 449 | 190 | 980 |

In the previous exact count maximizer the surplus-five count
equals the chamber count, both 1/132. Its shortfalls in the two
new inequalities are 1/132 of a facet and 1/11 of a vertex at
the selected normalization. This is distinct from testing the
older numerical profile in the table.

The [combined comparison](compact_angular_gale_extension.md) also
includes the marked and polygon projections. The
[first registration in dimension nine](../../results/compact_distance_20261223/n9/gale1lp/registration/result.json)
retains all 27,527 equations and 678,572 inequalities on the original
122,654 variables. It adds 1,147 inequalities and one equation.
The [ten-dimensional arrays](../../results/compact_aggcombined10v1_data_20261224.json)
include 88,323 shared height inequalities for a total of 90,008
additions. The further [three-group proposal](compact_angular_gale_triples.md)
is untested and is outside these arrays.

### Counting the union of two facets

The [new count in nine dimensions](compact_angular_pair_union.md)
applies to every facet count from fifteen on. If just \(t\) vertices
are outside two disjoint facets \(X,Y\), a face avoiding \(X\)
and not contained in \(Y\) has at most \(5t\) vertices. This follows
by counting edges leaving its intersection with \(Y\). For a matching
of disjoint pairs this limits how many new pairs can appear inside a
facet. The extremal case would require a
[matching of size five at fifteen facets](compact_angular_fifteen.md).
A separate argument handles the case of facets with several disjoint
partners. Together with the fourteen-facet argument the proposed
minimum is **164 vertices**.

In [dimension ten](compact_angular_pair_union_ten.md) a nine-face
with thirteen sides has at least 96 vertices. If it has 96 or 98,
any of its facets has at most 72 or 76 vertices respectively.
The proof uses the difference of two \(h\)-polynomials to count
minimal sets of sides that prevent an intersection. Two meeting
thirteen-sided facets therefore cover at least 120 vertices. The
proposed whole-chamber minimum is **240 vertices**.

The [local checks](../../results/compact_agpair9v1_data_20261224.json)
use 11 facets in the eight-dimensional example and 10 in the
six-dimensional one. They check the difference of the two
\(h\)-polynomials at every facet, and the entering edges at 247
incidences of outside vertices with those facets. The examples
have no faces of the new higher-dimensional classes.

At unit vertex count the proposed inequalities cap the chamber
coordinate at \(1/164\) in dimension nine and \(1/240\) in dimension
ten. The old ordinary-count points attained \(1/132\) and \(1/232\)
in their respective relaxations, hence fail the new rows. These
upper estimates do not determine the new optima. In particular
they do not rule out a positive chamber coordinate. Both proofs
await independent source review.

### Why adding a zero-chamber direction no longer repairs those two points

Let \(U\) count whole chambers and \(V\) vertices. The row
\(V\ge cU\) alone is easy to repair in the earlier count LP.
Adding enough of a direction with \(U=0,V=1\) pays the deficit.
Instead separate the counts by the number of facets. In the class
of \(n+b\) facets let \(G_{b,j}\) be the sum of the \(j\)-th
differences of the \(h\)-vector. Here the dimension is the whole
chamber dimension \(n\). The original equations and inequalities give
\[
 U=\sum_b G_{b,0},\qquad G_{b,0}\ge0,\qquad
 0\le G_{b,j}\le\binom{b+j-2}{j}G_{b,0}\quad(2\le j\le n/2,\ b<n).
\]
The partition includes the pooled class \(b\ge n\). The upper
estimate is only used in the exact classes, where also
\(G_{b,1}=(b-1)G_{b,0}\). Thus **every** direction satisfying
these rows with \(U=0\) vanishes on each exact class.

The [exact check on the original rows](../../results/compact_galesegment1_data_20261224.json)
locates the partition and the relevant coefficients in both frozen
inputs. The old nine-dimensional maximizer has \(G_{5,0}=1/132\)
where the new equation requires zero. In ten dimensions its
counterpart has positive mass in both the 16- and 17-facet classes.
For \(b=6,7\) the vertex total \(V_b=\sum_j(11-2j)G_{b,j}\)
satisfies \(V_b-240G_{b,0}=-8G_{b,0}<0\). Consequently no
positive multiple of either old point can be repaired by adding
any such zero-chamber direction. This argument leaves open
different distributions of the positive chamber count.

The [checker](../../scripts/check_compact_gale_count_segments.py)
reads the original rational rows. Both extensions retain all
parent constraints and all 26 feature coefficients.

| Dimension | Variables | Equations | Inequalities | Exact retention |
|---|---:|---:|---:|---|
| [9](../../results/compact_distance_20261223/n9/gale2lp/result.json) | 122,654 | 27,528 | 679,736 | [17 more inequalities](../../results/compact_distance_20261223/n9/gale2lp/registration/result.json) |
| [10](../../results/compact_distance_20261223/n10/gale2lp/result.json) | 174,034 | 40,713 | 983,988 | [90,033 more inequalities](../../results/compact_distance_20261223/n10/gale2lp/registration/result.json) |

The [first dimension-ten registration](../../results/compact_gale2n10register1_failure_20261224.json)
stopped when the process monitor timed out. The [second attempt](../../results/compact_gale2n10register2_20261224.json)
kept the same limits and completed all three canonical file checks.
The [dimension-nine registration](../../results/compact_gale2n9register1_20261224.json)
peaked at 2.42 GB and the ten-dimensional one at 2.60 GB, rounding up.

### What the registered Gale LP proves in dimension nine

The fourteen-facet equation forces additional zeros in successive
groups of columns. The [first scan](../../results/compact_distance_20261223/n9/gale2lp/fold1/progress.jsonl)
found nine more equalities, the [second](../../results/compact_distance_20261223/n9/gale2lp/fold2/progress.jsonl)
sixteen and the [third](../../results/compact_distance_20261223/n9/gale2lp/fold3/progress.jsonl)
nine. These concern the first differences, the nonright ridge and
triple counts, the vertex groups and the quadrilaterals of this class.
The [fourth scan](../../results/compact_distance_20261223/n9/gale2lp/fold4/progress.jsonl)
closed with 8,133 inferred equations, using 11,679 source inequalities.
The [exact reduction](../../results/compact_distance_20261223/n9/gale2lp/pass1/result.json)
leaves 97,166 variables and 627,615 inequalities.
The [independent replay](../../results/compact_distance_20261223/n9/gale2lp/streamverified1/result.json)
checks every original coordinate, scalar map and positive combination.
The [preflight](../../results/compact_distance_20261223/n9/gale2lp/ready/result.json)
includes the inverse identities and audit after scaling.

The [count experiment](../../results/compact_distance_20261223/n9/gale2lp/edgecount1/result.json)
uses 15,704 columns, 33,419 inequalities and 4,535 equations on
the positive-count test. With vertex count at most one, the exact
maximum chamber count falls from \(1/132\) to \(1/164\).
All the positive chamber count in this maximizer occurs in the
15- and 16-facet classes. In the second experiment the maximum of
the \(B_8,D_8,E_8\) edge counts combined at zero chamber count remains
\(1/2\). These are optima of selected rows only. Setting the absent
coordinates of the positive point to zero fails 7,415 original
inequalities and 360 equations. This does not decide whether some
other assignment of those coordinates works.

On the full model the [price transfer](../../scripts/transfer_compact_price_chain.py)
matches each paid equation and inequality to its exact coefficients,
including repeated labels. A paid lower bound \(a(V-cU)\) on vertices
can use \(ac/164\) copies of \(V-164U\). This releases
\(a(1-c/164)V\) per unit price. Using the equality between vertex
mass and the objective, then dividing by its new coefficient, gives
the [verified bound](../../results/compact_distance_20261223/n9/gale2lp/pool1/result.json)
\(V/M\le0.434818039806\), rounded up.
The [fixed-gain search](compact_angular_fixed_gain.md) next tried
four numerical price changes. Only the first improved the bound
after exact correction. The [two original identities](../../results/compact_distance_20261223/n9/gale2lp/gain1/result.json)
give \(V/M\le0.434817907410\), rounded up. All 26 feature prices
remain free. This is an upper bound on the optimum. An exclusion
by this objective requires an upper bound of zero.

### Checking the dimension-ten Gale LP

The [reduction](../../results/compact_distance_20261223/n10/gale2lp/pass1/result.json)
starts with 174,034 variables and 40,713 equations. Positive
combinations of original inequalities force 9,281 additional
equations. The resulting rank is 36,208. The
[replay](../../results/compact_distance_20261223/n10/gale2lp/streamverified1/result.json)
recomputes the linear map and all 983,988 scalar images. Among
them 21,594 are constant. Removing those and the positive
duplicates leaves 919,564 inequalities on 137,826 variables.
The replay reconstructs the reduced matrix byte for byte. The
[checker](../../scripts/check_compact_scalar_sections.py) splits
each pass at the substitution map so that every phase can use
one thread and the same five GB memory limit.

The [streamed scaling](../../scripts/condition_compact_scalar_stream.py)
verifies the inverse identities on each group of rows. The
[post-scaling audit](../../results/compact_distance_20261223/n10/gale2lp/ready/fixed_point_audit.json)
leaves no pending reduction. The [preflight](../../results/compact_distance_20261223/n10/gale2lp/ready/result.json)
covers 70,144,496 nonzero coefficients. All cones here are scalar.

The [selected count LP](../../results/compact_distance_20261223/n10/gale2lp/edgecount1/result.json)
uses 24,287 variables, 51,688 inequalities including the scale
bound, and 7,208 equations in the positive test. Its exact
maximum chamber count at unit vertex count is \(1/240\), down
from \(1/232\). The maximum \(D_9\) edge count at zero chamber
count remains \(1/2\). Both values have exact primal and dual
checks on the selection. The separate [price search](../../results/compact_distance_20261223/n10/gale2lp/diamprice1/result.json)
recovered the second bound on the original rows. It left the
first target unverified in that run. Extending the positive
count solution by zeros fails 3,337 original inequalities and
188 equations.

The [full price transfer](../../results/compact_distance_20261223/n10/gale2lp/pool1/result.json)
gives \(V/M\le0.426722955897\), rounded up.
The [first search](../../results/compact_distance_20261223/n10/gale2lp/gain1/result.json)
gave four numerical proposals. All four weakened this bound
after exact correction. Larger searches in
[nine](../../results/compact_distance_20261223/n9/gale2lp/gain2/result.json)
and [ten](../../results/compact_distance_20261223/n10/gale2lp/gain2/result.json)
hit the time limit. Their corrected proposals gave no improvement.

### Further vertex and integer comparisons

The proposed [nine-dimensional proof](compact_angular_equal_nine.md)
excludes equality at 164 by examining the disjoint pairs and the
edges leaving the two unions. Parity then gives at least 166.
In [dimension ten](compact_angular_equal_union.md) two meeting
small facets cover at least 122 vertices. In the limiting graph
there are two disjoint unions, so the proposed minimum is 244.
These arguments still need independent review.

The [integer comparisons](compact_angular_integer_growth.md) use
only the previous 164 and 240 hypotheses. In nine dimensions the
15- and 16-facet classes require \(g_2+g_3\ge19\) and
\(g_2+g_3\ge16\), respectively. The selected count maximizer
violates both. This uses Macaulay growth on each face before
averaging. It also works on lower-dimensional faces with their
own vertex minima. Neither the new integer comparisons nor the
166 and 244 estimates entered the registered Gale LPs.

### Growth with no upper limit on facets

The last class of \(d\)-faces contains all faces with at least
\(2d\) facets. Keeping a single column \(G_j\) for the sum of their
\(j\)-th \(g\)-numbers previously allowed \(G_j=0<G_{j+1}\) at
positive \(j\). This is how both saved zero-chamber directions
put vertex mass into that class.

The [packing argument](compact_angular_pooled_growth.md) orders
the facets by distance from a common interior point. Neighbors
later in the order project to unit directions with mutual dot
product below \(3/4\). A spherical polynomial bounds their number
by \(D_d\), independently of how many facets the face has.
In a suitable monomial basis of a quotient of the polar face ring,
deleting one factor from a basis monomial gives another basis
monomial. Counting the possible deleted factors gives
\[
   G_{j+1}\le \min\{(D_d+j)/j,\ D_{d-j+1}+j\}G_j
   \qquad(1\le j<\lfloor d/2\rfloor).
\]
This works on each face and with every existing nonnegative walk
weight. A [stronger bound for the chamber](compact_angular_graded_growth.md)
deletes a leaf in a connected diagram. A proper face need not have
Coxeter angles, so only the first rule is applied there.

The [exact controls](../../results/compact_agpg9v2_data_20261224.json)
check the polynomial identities and 2,088 pairs of compatible leaf
attachments by Gram inversion. The generator can use a different
polynomial degree from the illustrative table in the proof.
The resulting chamber multipliers \(G_{j+1}\le L_jG_j\) are

| Dimension | \(L_1\) | \(L_2\) | \(L_3\) | \(L_4\) |
|---|---:|---:|---:|---:|
| 9 | 3,162 | 651 | 174 | |
| 10 | 7,318 | 1,399 | 343 | 157 |

Both saved directions have \(G_3=0<G_4\) in the whole chamber.
The dimension-ten count maximizer also has \(G_1=0<G_2\)
among eight-faces with at least sixteen facets. The ordinary growth
rows alone leave the dimension-nine count maximizer untouched.
The [fourteen-facet equation](compact_angular_fourteen.md) cuts it.
These tests read only the ordinary count coordinates of the saved
points. They do not assign missing height measurements.

The [second comparison](compact_angular_perpendicular_pairs.md)
counts an edge in a containing face when it is perpendicular to
both endpoint facets there. Each such edge uses a different disjoint
pair of facets. The two endpoint diagrams determine exactly how many
containing faces count that edge. Summing the comparison with and
without the excess of the projected height gives rows on existing
columns. The example check covers all 164 edges of Bugaenko's
eight-chamber. The growth tests cover 516 faces of dimension at least
four in that chamber and 53 in the six-dimensional control, including
14 in the unbounded class.

The [first test](../../results/compact_agpg9v1_failure_20261224.json)
stopped on an incorrect auxiliary assertion. The energy reserved for
an edge covers all \(n-1\) retaining walls. A count of \(n-d\)
would omit released walls. The corrected test includes the case of
seven singleton components. The [repeat](../../results/compact_agpg9v2_20261224.json)
validated 88 growth and height rows plus 28 perpendicular-edge rows
in dimension nine, and 130 plus 32 in dimension ten. The
[first check of the columns](../../results/compact_agpgcheck1_failure_20261224.json)
found that the full edge table is absent from the registered
LPs. The [projected comparison](compact_angular_perpendicular_prices.md)
instead splits the payment between the two endpoints and uses
the available rank totals. These proposals await independent
geometric review and have not been included in the two registered
Gale models. Both dimension exclusions remain open.

### Keeping the same components when the face dimension changes

In the dimension-nine [selected count LP](../../results/compact_distance_20261223/n9/gale2lp/edgecount1/result.json),
both the positive optimum and the zero-chamber direction have
\(M_{3,B_2}=0<M_{4,B_2}\). Fix the two walls of a label-four
ridge. Among its facets take just those supplied by walls
orthogonal to both. At most 537 later facets in this set meet
each facet, in order of decreasing distance from an interior
point. Count pairs by their earlier facet and sum over ridges.
The [resulting inequality](compact_angular_component_growth.md)
\(M_{4,B_2}\le537M_{3,B_2}\) rejects both solutions and
every nonzero nonnegative combination. It involves only two
ordinary counts. In dimension ten the same rule gives
\(M_{5,A_2}\le358M_{4,A_2}\), violated by the
[earlier direction](../../results/compact_distance_20261223/n10/ball1lp/diamprice1/points.json).

The [stress argument](compact_angular_face_stresses.md) works in the
opposite direction. At \(d=9,10\) any family of disjoint codimension
two faces has size at most \(g_3\). Join two codimension two
faces when they meet. Order all vertices of this graph at random
and keep each vertex that comes before all its neighbors.
With \(F_j\) the number of faces of codimension \(j\),
every integer \(q\ge1\) gives
\[
 q(q+1) g_3 \ge 2q F_2-6(F_3+F_4).
\]
Together with upper growth this keeps \(G_3\) positive when
\(G_2>0\) in the pooled class. A [separate rank estimate](compact_angular_separating_faces.md)
keeps \(G_2\) positive when \(G_1>0\).

The [first calculation](../../results/compact_agset9v1_failure_20261224.json)
compared an unreduced triple of coefficients with its primitive
integer form. After division by their gcd, both
[dimension-nine](../../results/compact_agset9v2_data_20261224.json)
and [dimension-ten](../../results/compact_agset10v2_data_20261224.json)
controls passed. The two ways of counting marks agree on 216
entries from all 1,411 nonempty faces of the eight-dimensional
example. The tests include 42 evaluations of the stress formulas.

| Proposed inequalities | Dimension 9 | Dimension 10 |
|---|---:|---:|
| Fixed components | 481 | 926 |
| Disjoint faces and rank estimates | 251 | 562 |
| Integer growth and vertex counts | 37 | 85 |
| Growth in the pooled class | 88 | 130 |
| Perpendicular edges | 52 | 60 |
| Total | 909 | 1,763 |

Both registrations retain every original equation and inequality.
The [dimension-nine extension](../../results/compact_distance_20261223/n9/gale3lp/registration/result.json)
has 680,645 inequalities. The [dimension-ten extension](../../results/compact_distance_20261223/n10/gale3lp/registration/result.json)
has 985,751. Neither adds columns.

The [exact test](../../results/compact_agsegmentsv1_data_20261224.json)
uses only added inequalities for which the earlier selected LPs
assigned every variable. Its [checker](../../scripts/check_compact_component_segments.py)
matches the count partition, nonnegativity and each finite-class
upper estimate in the registered matrices. This gives the following
numbers of strict violations with arbitrary values on unmeasured
columns.

| Dimension | Tested | Positive solution | Zero-chamber direction | Saved mixture |
|---|---:|---:|---:|---:|
| 9 | 725 | 13 | 18 | 18 |
| 10 | 1,350 | 29 | 20 | 15 |

The proposed floor fails separately in the 15- and 16-facet classes
in dimension nine and the 16-, 17- and 18-facet classes in ten.
The [fixed-class argument](#why-adding-a-zero-chamber-direction-no-longer-repairs-those-two-points)
applies to each class. Thus even an arbitrary zero-chamber direction
obeying the count bounds cannot repair either of those positive
solutions. This is a separation result for the specified solutions.
It does not settle whether new ones exist.

The [polygon strip proposal](compact_angular_heavy_faces.md)
is separate and has no computational check here. These comparisons
await independent geometric review.

The [joint checks](../../results/compact_agint9v1_data_20261224.json)
verify 160 integer Macaulay expansions and 129,948 comparisons of
the proposed prices with the full edge table in the example.
The [column check](../../results/compact_agpgcheck2_data_20261224.json)
recovers all 328 endpoints from their physical labels and checks
each measured contact class in its own channel. It then reads
both original LPs, verifies that all columns exist and that no
new row name repeats an old one. The checks use the following rows.

| Dimension | Integer growth and vertex minima | Packing and height | Projected edge comparisons | Existing columns used |
|---|---:|---:|---:|---:|
| 9 | 37 | 88 | 52 | 1,378 |
| 10 | 85 | 130 | 60 | 2,145 |

For the nine-dimensional count LP the two ordinary integer rows
in the 15- and 16-facet classes fail on both the new maximizer and
its saved mixture with the zero-chamber direction. That direction
fails \(174G_3-G_4\ge0\) by exactly \(166127743583/333045125440\).
The positive endpoint cannot be repaired by **any** zero-chamber
direction satisfying the original count bounds. In each exact
class all its \(G_j\) vanish by the same partition argument as
before. These computations leave other positive solutions open.

### Sharing height measurements in dimension ten

In ten dimensions the [joint height construction](compact_angular_joint_heights.md)
uses the model that already records the rank partitions. The
[measurement check](../../results/compact_agjheight10v1_data_20261224.json)
verified 592 sources from the two earlier checks and reproduced
88,323 inequalities. The [column check](../../results/compact_jointheightcheck10v1_data_20261224.json)
found all their coordinates among the 174,034 parent variables.
This verifies that both sets of comparisons can use the same
measurements. It does not classify the resulting LP.

### Counting one maximum for each marked face

Choose a random linear function in the Klein chart. On each face
there is almost surely just one maximum. Mark a component of the
retaining walls and weight the maximum by the squared height of
the projection onto the intersection of those walls. The same
weight applies at every vertex of the face. This gives one
[comparison per type of mark](compact_angular_retained_polar.md).
For the chamber itself the simplest cone is
\[
 V^{n+1}\le (2^n U)^2 M^{n-1},
\]
where \(U\) is the chamber count, \(V\) the vertex count and \(M\)
the sum of squared heights in the common scale. With finite \(M\)
this forces \(V=0\) when \(U=0\), excluding the second point of
the count experiment above. It permits positive \(U,V\) for
sufficiently large \(M\).

The [LP generator](compact_angular_retained_polar.py) takes finitely
many tangents to the marked comparisons. They need not force the
same conclusion at \(U=0\) as the full cone. On the compact
[dimension-eight example](../../results/compact_agmarkcap9v1_data_20261224.json)
all 235 rows pass, including direct checks of the ingredients for
40 face capacities and 328 classes of incidences. In dimension nine
the [earlier numerical trial](../../results/compact_markcapcheck9v1_data_20261224.json)
assigns every coordinate used in 307 of the 327 comparisons.
It violates eight of those 307. In particular the polygon tests
with an \(A_6\) or \(F_4\) mark detect violations independently of
how the omitted coordinates are filled. The generator gives 435
comparisons in dimension ten. These are proposals awaiting review.

For polygons a [direct angle calculation](compact_angular_polygon_polar.md)
gives a stronger test of this trial. The maximum occurs in an arc of
directions. Compressing the circle along the projected radius gives
an arctangent bound on the arc probability. The LP uses tangents
in the ratio of the energy lost on releasing the two walls to the
weight of the mark. The weight can consist of the energy alone.
This keeps the test meaningful when ordinary counts vanish.
The [control](../../results/compact_agpolygonpolar9v1_data_20261224.json)
compares all 190 grouped rows with direct sums on 3,648 marked
corners of 316 polygons in dimension eight. In nine dimensions
the [trial](../../results/compact_polygonpolarcheck9v1_data_20261224.json)
assigns all coordinates in 210 of 230 rows and violates 41 of them.
The six largest reported discrepancies involve an \(H_4\) mark.
The generator yields 270 inequalities in ten dimensions. These
trial checks give no numerical bound on the full objective.

For each polygon with at least five sides, the
[strip construction](compact_angular_strip.md) joins the two forward
ideal endpoints of the sides adjacent to a specified edge.
Two explicit points on that line meet all wall inequalities.
An upper bound on height at the vertices therefore gives two
linear inequalities on the height functional at fixed geometry.
These comparisons are separate from the registered joint model.

The separate [projection onto two walls](compact_angular_feet.md)
requires a vertex of maximum height. One length variable determines
every projected product on the same edge. The two feet of a common
perpendicular give positive semidefinite matrices of order three.
The [check in dimension eight](../../results/compact_agfeet3_data_20261223.json)
covers 41,984 choices of directed edge and retaining set before
the tests at the two maxima. The bound at a maximum cannot be
used at every vertex of the angular LP. These controls and
the new geometric comparisons are pending review. They do not
exclude either unrestricted dimension.

### Why opposite points need to share the entering walls

Here is a limitation of a simpler test at the farthest vertex \(p\).
Release any nonempty set \(J\) of incident walls, and suppose the
resulting face has a vertex \(b\) on none of the released walls.
Project the old normals off the retained walls. In the face let \(N\)
have these projected columns, \(G=N^\top N\), and \(W=NG^{-1}\).
The columns of \(W\) are the corresponding original duals. Put
\[
 D=-N^\top b,\qquad b=\sqrt{1+\|WD\|^2}\,p-WD .
\]
The matrix \(G+DD^\top\) is entrywise nonnegative. Indeed it is
the Gram matrix of the projections of \(N\) to the tangent space
at \(b\). If \(M\) consists of the new normals there, projected
off the same retained walls, then
\[
      G+DD^\top=U(M^\top M)^{-1}U^\top,\qquad U=-N^\top M\ge0 .
\]
The new normals span this tangent space, and their Gram matrix
has nonnegative inverse. These statements use acuteness in the face.

Normalize the height as \(F=-(p-x)\cdot{}\) with \(x\perp p\)
and \(\|x\|<1\). Thus \(F(p)=1\). Consider just the tests
\[
 D>0,\qquad D_iD_j\ge-G_{ij}\quad(i\ne j),\qquad
       \sqrt{1+\|WD\|^2}\le1+x\cdot WD .
\]
The last inequality is \(F(b)\le F(p)\). Even imposing these tests
for **every** nonempty \(J\), with the same \(x\) throughout, permits
both \(D_9\) and \(D_{10}\).

Use the usual unit normals \((e_i-e_{i+1})/\sqrt2\) for \(1\le i<n\)
and \((e_{n-1}+e_n)/\sqrt2\) for the last node. Take
\[
       x=(n-1,n-2,\ldots,1,0)/\sqrt L,\qquad D_i=1/\sqrt2 .
\]
The choices \(L=205,289\) give squared norms \(204/205,285/289\)
respectively, with every wall height positive. Write
\(P_j=e_1+\cdots+e_j\). The duals on the stem are \(\sqrt2 P_j\),
and those on the two leaves are \((P_{n-1}\pm e_n)/\sqrt2\).
Inverting their Gram on the selected indices by successive
differences gives a coupling \(-1/(2d)\) between consecutive
selected stem nodes at gap \(d\). With last selected stem node
\(j\), a single selected leaf couples to it by \(-1/(n-j)\).
Two selected leaves each couple by \(-1/[2(n-1-j)]\) and couple
to each other by \(-(n-2-j)/[2(n-1-j)]\), taking \(j=0\)
in this last formula for an empty stem. Other off-diagonal
entries vanish. This proves the product inequalities.

Write \(WD=\sum_{j=1}^{n-1} u_jP_j+z e_n\). On the stem \(u_j\)
is the membership indicator, while \(u_{n-1}\) is half the number
of selected leaves and \(z\) half their signed count. Put
\[
 k_j=j(2n-1-j)/2,\qquad A_{ij}=L\min(i,j)-k_i k_j,\qquad
 B_j=A_{jj}+2\sum_{i<j}\max(0,A_{ij}).
\]
The short arithmetic check is

| \(n\) | \(L\) | \(A_{n-1,n-1}\) | \(B_1,\ldots,B_{n-1}\) |
|---|---:|---:|---|
| 9 | 205 | 344 | 141, 355, 438, 322, 205, 211, 360, 778 |
| 10 | 289 | 576 | 208, 561, 777, 724, 486, 373, 451, 762, 1506 |

Since \(z^2=u_{n-1}(1-u_{n-1})\) and \(A_{n-1,n-1}\ge L\),
\[
 L\big(\|WD\|^2-(x\cdot WD)^2\big)
   = u^\top A u+Lz^2
   \le\sum_j B_j u_j
   \le 2\sqrt L\sum_j k_j u_j
   =2L\, x\cdot WD .
\]
This gives the height comparison by squaring. The construction
tests only the displayed relaxation. It supplies no chamber or
feasible point for the full LP.

One way to restore the common walls is to keep any known columns
\(M_A\) of \(M\) and put \(U_A=-N^\top M_A\). Then
\[
 G+DD^\top-U_A(M_A^\top M_A)^{-1}U_A^\top
\]
is positive semidefinite, entrywise nonnegative and of rank at most
\(|J|-|A|\). Project the tangent vectors at \(b\) off \(M_A\)
and apply the same Gram identity to the remaining normals.
For a known wall absent at \(b\), one still has its original
half-space inequality on \(b\). These requirements tie the
opposite points to the same incident data. Their sufficiency
for exclusion is open.

### A different choice of maximum

Let \(G\) be the Gram of the walls at a vertex and \(f\) their
heights from a fixed interior centre. For \(0\le r\le1\) maximize
\[
               f^\top ((1-r)\mathrm{Id}+rG)^{-1}f .
\]
The choices \(r=0,1\) give the sum of squares and the farthest
vertex, respectively. The [edge comparison](compact_angular_quadratic.md)
cancels the common submatrix at the two ends. Taking the positive
square root gives a linear inequality in one vector of wall heights
at the selected vertex, even when the arriving wall meets the departing
one. A disjoint product can always be replaced by its lower endpoint.
Use a separate maximum for each \(r\).

The [check on the same chamber](../../results/compact_agquadratic2_data_20261223.json)
uses three choices of the centre, 162 maxima counting ties and
1,296 oriented edge comparisons. The accompanying component
calculation assumes that the only meeting labels are two and
three. Only the geometric comparison and the measured test allow
arbitrary labels.

### Choosing the test points

Let \(q\) be a known vertex, possibly different from the
maximum \(p\). Use \(F(Y)=-(p-x)\cdot Y\) throughout.
If a wall closes an edge of tangent \(t_i=\tanh L_i\),
its supporting equation along the inward unit direction
\(-U_i\) has slope \(1/t_i\) when its constant is scaled
to one. Every other wall off \(q\) has slope at most \(t_i\)
by acuteness. These are the two entries needed for
[simultaneous directions](compact_walls/projections.md#moving-in-several-directions-with-some-walls-still-unknown).
For any nonnegative combination \(u=\sum_i a_i U_i\),
let \(L>0\) bound the slope of every wall in direction \(-u\).
Then \(Lq-u\) satisfies all wall inequalities. Compactness
requires \(L>|u|\), and normalization gives just one linear row
\[
              L F(q)-F(u)\le\sqrt{L^2-|u|^2}.
\]
The calculation can use a single upper bound for every wall
closing none of the chosen edges. Thus we can test a direction
before knowing all the walls.

The same idea applies when some directions have been projected
away. The [two triangle coordinates](compact_walls/projections.md#two-observations-on-the-same-hidden-triangle)
are projections of one vector. The [face inequalities](compact_walls/projections.md#lower-bounds-on-overlapping-faces)
express the energy on each overlapping subspace in the same
original normal heights. A change of face never resets the centre.

The [example check](../../results/compact_cwe49_20261223.json) uses
two distinct farthest vertices of the same eight-dimensional chamber.
For each, it checks the comparisons in the original coordinates,
including the moved vertices, and the separate algebraic tests of
the triangle formulas. One can often go farther by
[using both endpoints of a segment](compact_walls/projections.md#a-linear-comparison-at-a-vertex-away-from-the-maximum).
At a vertex away from the maximum, keep its actual height in
the comparison with the reverse tangent. With two directions
ending on one wall, apply both comparisons before maximizing
over walls. The example checks 784 directed steps for each choice
of the original maximum.

### Inputs to the compact comparisons

The [compact projection argument](compact_projection.md) reduces the sharpness
question to a least counterexample in dimension 9 or 10. At a vertex
farthest from an interior point in either dimension, the diagram has at
most three components. With three, one has rank one or two. The last
steps use [two dihedral components](../../results/compact_two2_20261223.json),
[four small components](../../results/compact_four3_20261223.json)
and [three ranks of at least three](../../results/compact_atrip1_20261223.json).
The [dimension 12 comparison](../../results/compact_fork_d12first_20261222.json)
and the [two](../../results/compact_fork_moved2_20261222.json)
[parts](../../results/compact_fork_moved1_20261222.json) of the dimension 11
comparison use the same vector at the original vertex, including at
[replacement vertices](compact_fork_bridge.md).
The [projection checks](../../results/compact_projection_20261222.json),
[common-wall checks](../../results/compact_common_walls_20261222.json),
[tree checks](../../results/compact_tree_20261222.json),
[prefix estimates](../../results/compact_prefix_20261222.json),
[connected chain tests](../../results/compact_chain_end_20261222.json) and
[unified chain tests](../../results/compact_chain_singleton_20261222.json)
verify the arithmetic. The last calculation excludes both a single
chain and a chain with an isolated node in the flag dimensions. A separate argument gives at least sixteen facets
for any compact Coxeter nine-polytope extending the specified Bugaenko
chamber as a facet. The remaining cases and independent author review
are open. The accepted bounds are unchanged.

### Distance variables in the compact LP and SDP

Fix \(n=9\) or \(10\) and minimize the squared norm of the vector at
one farthest vertex. A lower bound of one would contradict strict
interiority. These are optima of necessary conditions, so a value
below one leaves the dimension open.

| Constraints | LP in 9 | SDP in 9 | LP in 10 | SDP in 10 |
|---|---:|---:|---:|---:|
| [Component counts and separate distances](compact_distances.md) | .613 | .613 | .659 | .659 |
| [A short component and its partners](compact_distance_coupling.md) | .63075 | .63075 | .674535462356 | .681188572992 |
| [Whole ranks and reciprocal comparison](compact_distance_paths.md) | .649106445876 | .649106445876 | .692054418541 | .692054418541 |
| [Common wall distances and sorted ranks](compact_distance_marginals.md) | .75 | .75 | .75 | .75 |
| [Shared distances on Coxeter faces](compact_face_distances.md) | .85 | .85 | .85 | .85 |
| [Opposite walls and edge lengths](compact_terminal_distances.md) | .90 | .90 | .90 | .90 |
| [Component exclusions and joint angle tables](compact_joint_angles.md) | .90 | .90 | .90 | .90 |
| [Retained angles and two adjacent edges](compact_distance_replay.md#retained-angles-in-the-fixed-dimensional-programs) | .90 | .90 | .90 | .90 |

The first relaxation lets a singleton have zero length without
changing any other distance. Coupling lengths removes that solution.
The [coupled certificates](../../results/compact_distance_20261223/prices2/result.json)
show a strict SDP gain in ten dimensions, using the
[exact LP optimum](../../results/compact_distance_20261223/n10/coupledlp/soplex/original_check.json).
In nine dimensions, the new optimizer uses one rank-two component
and \(7/4\) rank-four components. Routing the remaining rank through
its integer partial sums removes this possibility. The reciprocal
comparison gives a \(2\times2\) matrix inequality. A single supporting
line for each type, with corresponding energy planes, recovers the
strength of these blocks to within \(6\cdot10^{-15}\) in the third row.
The [nine-dimensional](../../results/compact_distance_20261223/n9/pathssdp/tight/result.json)
and [ten-dimensional](../../results/compact_distance_20261223/n10/pathssdp/tight/result.json)
checks enclose the SDP optima in intervals of width below \(10^{-24}\).
Both third-row assignments use \(A_{n-1}\) and \(A_1\). Each can set
the probability of different opposite walls to the same value on
every pair of chain directions. A feasible assignment does not
establish that such a collection of actual walls exists.

The fourth row imposes [shared wall inequalities](compact_wall_prices.md)
before averaging. The same ordered ranks determine both the incidence
counts and the energy sums. In dimensions [nine](../../results/compact_distance_20261223/n9/marginalsdp/result.json)
and [ten](../../results/compact_distance_20261223/n10/marginalsdp/result.json)
the scalar price inequalities already certify \(3/4\). A rational
assignment supported on \(B_n\) attains it even in the SDP.
The fifth row uses a \(3\times3\) matrix for each pair of incident
walls with label at least four. Project the original interior point
onto their compact Coxeter face and charge its distance from that
face against the same total energy. For a singleton next to a
rank-eight or rank-nine component, one edge length must satisfy
every wall product in the other component. These comparisons
raise the exact optimum to \(17/20\) in
[dimension nine](../../results/compact_distance_20261223/n9/facesdp/result.json)
and [dimension ten](../../results/compact_distance_20261223/n10/facesdp/result.json).
A point supported on \(D_n\) attains the optimum in the relaxation.
The connected \(A_9\) and \(B_{10}\) cases separately cost at least
\(.90\). Further inequalities are necessary for a proof of exclusion.

The sixth row keeps both projections of each opposite wall, along and
perpendicular to the edge. Its height at the original centre controls
what can happen at the other endpoint. The same singleton edge length
has to satisfy the comparisons on every axis of the other component.
[Closed interval covers](compact_terminal_distances.md#the-remaining-comparisons-at-910)
supply the last prices. The [conditional distance matrix](compact_terminal_distances.md#testing-the-angle-against-the-neighboring-edge)
tests acuteness at a shared half-edge length. All 26 feature potentials
remain available.

In the sixth row the exact optima are \(9/10\) in the
[nine-dimensional LP](../../results/compact_distance_20261223/n9/terminallp/result.json),
[nine-dimensional SDP](../../results/compact_distance_20261223/n9/terminalsdp/result.json),
[ten-dimensional LP](../../results/compact_distance_20261223/n10/terminallp/result.json)
and [ten-dimensional SDP](../../results/compact_distance_20261223/n10/terminalsdp/result.json).
The lower certificates use scalar rows alone. All four upper
certificates use a single connected \(D_n\) event. At this stage
the rank events with price exactly \(9/10\) are

| Dimension | Ranks with the minimum price |
|---|---|
| 9 | \(9,\ 1+8,\ 2+7,\ 4+5,\ 1+4+4,\ 2+3+4\) |
| 10 | \(10,\ 1+9,\ 2+8,\ 2+4+4\) |

This table describes one dual certificate. A low price for an event
does not show that it supports an optimizer or a polytope.

Two [further angle tests](compact_terminal_distances.md#further-inequalities-at-the-full-energy-cap)
each exclude all four displayed assignments. One uses just the first and
third edge times. The other propagates four adjacent contacts exactly.
The [rational check](../../results/compact_timebox2_20261223.json) gives
slacks below \(-.038\) and \(-.009\), respectively. Its
[initial attempt](../../results/compact_timebox1_failure_20261223.json)
could not separate consecutive cosine enclosures at label \(10^6\).
The current test increases the precision until the enclosures are disjoint.
Even imposing [all two-threshold comparisons](compact_distance_replay.md#why-two-time-thresholds-leave-the-minimum-unchanged)
leaves other rational solutions at the same cost.

The scalar solver independently attained the same value using
[rank four and rank five](../../results/compact_distance_20261223/n9/terminallp/soplex/original_check.json)
in dimension nine and
[a dihedral and two fours](../../results/compact_distance_20261223/n10/terminallp/soplex/original_check.json)
in dimension ten. Both assignments have zero mass on the long forks.
Consequently cuts restricted to those forks alone cannot increase the
minimum of the LP. The new geometric work also has to constrain how
a small component and its partners share the same opposite walls.

A [further reduction for three components](compact_small_side.md#coverage-of-triples)
now gives a proposed price one for every triple. In ranks \(1+2+6\)
the calculation uses the same vertex of a triangular prism or cube
on the first three axes. In ranks \(1+1+7\) it keeps one continuous
side length of a quadrilateral. The
[prism and cube checks](../../results/compact_threeside3_20261223.json)
and the [quadrilateral checks](../../results/compact_sidesquare2_20261223.json)
passed at the full energy cap. These restrictions apply at the
original farthest vertex. The seventh row imposes these exclusions.

For [two components of ranks at least three](compact_small_side.md#two-components-of-ranks-at-least-three),
the last comparisons use the polygon from the same pure wall
on every direction of its partner. The
[additional corner check](../../results/compact_fivecorner1_20261223.json)
handles \(H_4\) beside \(B_5,D_5\). These arguments propose
price one for all such pairs. They include the \(4+5\) pattern
that attains the sixth-row LP minimum in dimension nine.

With a singleton next to the remaining large component,
a contact to that component forces a perpendicular corner at the
point of attachment. All four resulting
[comparisons](../../results/compact_tilt1_20261223.json) passed.
For [both kinds of small component](compact_small_side.md#a-dihedral-with-a-single-partner)
the remaining opposite is perpendicular to all old walls of the
large component. The connected case and these two families still
require a full exclusion at one.

### Using one actual wall for all its contacts

The [pointwise comparison](compact_walls/coverage.md) returns to a
single farthest vertex before taking any averages. Each old axis has
an actual opposite wall, and a wall closing several axes has only one
distance variable. All products use the same variables and all adjacent
vertices use [one functional](compact_walls/endpoints.md). The
[polygon calculation](compact_walls/README.md) treats the projected
sides as nonobtuse. The Coxeter spectrum applies to the original
facets only.

The [radius calculations](compact_walls/radius.md) use a separate
scope for each dimension. Here \(R\) is the maximum distance to a
fixed interior centre. All tests disable the higher-dimensional
wall and face bounds. Each audit counts only full, closed scopes and
matches the source hashes in the original records.

| Dimension | Proposed lower bound on \(\tanh^2 R\) | Full cases | Checker inputs |
|---|---:|---:|---|
| 7 | \(3/4\) | [239](../../results/compact_cwscope1_20261223.json) | [Source snapshot](../../results/compact_radius7_075_source_20261223.json.gz) |
| 8 | \(79/100\) | [302](../../results/compact_cwscope2_20261223.json) | [Source snapshot](../../results/compact_radius8_079_source_20261223.json.gz) |
| [6](compact_walls/projections.md#full-coverage-at-143-over-200) | \(143/200\) | [684](../../results/compact_rad6scope1_20261223.json) | [Source snapshot](../../results/compact_walls25coherent_source_20261223.json.gz) |
| 7 | \(4/5\) | [486](../../results/compact_rad7scope1_20261223.json) | [Source snapshot](../../results/compact_radius7_080_source_20261223.json.gz) |
| 8 | \(17/20\) | [551](../../results/compact_rad8scope1_20261223.json) | [Source snapshot](../../results/compact_radius8_085_source_20261223.json.gz) |

The enlarged tables in [seven](compact_walls/projections.md#full-coverage-at-four-fifths-in-dimension-seven)
and [eight](compact_walls/projections.md#full-coverage-at-seventeen-twentieths-in-dimension-eight)
dimensions use the short opposite of a chain to control a component
of rank one or two beside it. Both tests keep all finite labels
and unbounded disjoint distances. If \(B\) is the Gram of two normals
with a bond of label at least four and \(f\) gives their heights, we
obtain \(f^\top B^{-1}f\le E-4/5\) in dimension nine and
\(f^\top B^{-1}f\le E-17/20\) in dimension ten.
The original \(19/20\) calculation below uses the earlier tables.

The [exact calibration](compact_walls/radius.md#a-calibration-from-a-real-chamber)
of the stored Bugaenko chamber gives
\(\tanh^2 R_{\min}=4\sqrt5-8\), about \(0.944272\). This provides
an upper limit on any universal radius floor in dimension eight.
The [control check](../../results/compact_cwe8_20261223.json) verifies
all 41 vertices. Three attain the maximum at the edge midpoint.
Only two can do so at a strict centre, and both pass the
[cone comparisons at neighbouring vertices](compact_walls/endpoints.md#choosing-a-timelike-direction-by-a-small-cone-problem).
The check also hides two known closing walls to test that their edges
still admit a continuation. In dimensions nine and ten the proposed
[simple pair estimate](compact_walls/simple_pair.md) and the radius
floors enter [three rank inequalities](compact_walls/linear_program.md).
A rank inequality requires the same lower bound at every actual
occurrence of that rank split before averaging. The
[additional projection tests](compact_walls/projections.md) keep
the directions of the displacements and the energy left on their
orthogonal complements.

A [three-row calculation](compact_walls/projections.md#three-inequalities-at-a-second-vertex)
illustrates the difference between testing a point and testing the
edges leaving it. In dimension nine a facet isometric to Bugaenko's
eight-dimensional chamber cannot contain a farthest vertex from
a strict interior centre. At either possible endpoint the hypothetical
extension forces a second vertex of type \(H_3+D_6\). One step in
the \(D_6\) directions gives a linear comparison. Its sum with two
elementary rows, with weights \(1,10,1\), contradicts \(|x|<1\).
The [rational calculation](../../results/compact_orth2_20261223.json)
checks the positive margin. The argument is local and leaves the
other possible \(E_8+A_1\) configurations in the full test.

For \(n=10\), [all 30 cases](../../results/compact_cwscope3_20261223.json)
close on \(E<19/20\). The [checker sources](../../results/compact_walls10_095_source_20261223.json.gz)
for this conclusion are frozen. A selected first cell, a replay of
an open interval or a cutoff cannot supply a family price.

On each of the three remaining rank events \(R\), write \(m_R\) for
its mass and \(s_R\) for the energy there. Add just
\(s_R\ge(19/20)m_R\). The geometric comparison precedes averaging.
In particular every edge ending at one wall has to use that same
wall in all comparisons. The earlier conditional marginals let
different choices pass different tests. This accounts for the
[mixtures below](#a-solution-that-survives-the-additional-inequalities).

The [LP registration](../../results/compact_distance_20261223/n10/wall95lp/registration/result.json)
retains 602 equalities and 50,113 cones. The
[SDP registration](../../results/compact_distance_20261223/n10/wall95sdp/registration/result.json)
retains 602 equalities and 58,372 cones. Both keep all 26 feature
potentials. The [LP](../../results/compact_distance_20261223/n10/wall95lp/result.json)
and [SDP](../../results/compact_distance_20261223/n10/wall95sdp/result.json)
each have a checked exact minimum of \(19/20\). The reduction records for the
[LP](../../results/compact_distance_20261223/n10/wall95lp/ready/solver_ready.json)
and [SDP](../../results/compact_distance_20261223/n10/wall95sdp/ready/solver_ready.json)
include the replay and audit after conditioning. SoPlex also
[certifies](../../results/compact_wall95n10lpsoplex_20261223.json)
the LP objective \(1-E=1/20\) on a point supported on \(D_{10}\).
The SDP certificate was checked directly on the original array.
These are optima of necessary conditions. The points do not exhibit
chambers. For the [scaled variables](../../results/compact_distance_20261223/n10/wall95sdp/scaled.json)
the remaining inequality is \(M/20-1\ge0\) with \(M=\cosh^2 R\).

For reproduction, run the [scope audit](compact_walls/linear_program.md#reading-the-verification-records).
Then run the following check for each role, changing `lp` to `sdp`
on the second run. Each command uses the serial scientific watchdog.

~~~sh
scripts/run_compact_wall_model.py --check-only \
  --parent results/compact_distance_20261223/n10 --name wall95 --role lp \
  --scope results/compact_cwscope3_20261223.json \
  --seven results/compact_cwscope1_20261223.json \
  --eight results/compact_cwscope2_20261223.json \
  --control results/compact_cwe8_20261223.json
~~~

The original registrations omit `--check-only` and require fresh
output paths, LP first. Follow [the reduction workflow](CONSTRAINT_WORKFLOW.md)
on the two frozen models, using their own registrations and reference
points. The [LP solve](../../scripts/solve_compact_distance_lp.py)
checks the certificates on the original variables. The geometric
sources remain subject to independent review.

### The strict test at one

At a farthest vertex the actual squared tangent distance is strictly
below one. At this threshold the [scaling identity](compact_walls/linear_program.md#a-feasibility-test-without-a-strict-inequality)
turns full coverage into a contradiction with constant \(-1\). A
completed diagram test alone excludes only that diagram at a maximum.
The counts below use the [component reduction](compact_small_side.md)
and the lower-dimensional inputs above.

| Dimension | Cases covered | Cases requiring more work |
|---|---|---|
| 9 | [26 of 31](../../results/compact_energy9audit21_20261223.json) | \(B_{8}+A_1,\ B_{9},\ D_{8}+A_1,\ D_{9},\ E_{8}+A_1\) |
| 10 | [28 of 30](../../results/compact_energy10audit22_20261223.json) | \(D_{10},\ D_{9}+A_1\) |

The [audit](../../scripts/check_compact_energy_scope.py) matches each
run to a saved source tree and its own check on the eight-dimensional
example. It checks coverage and provenance. Replaying the inequalities
themselves requires running the recorded commands on those sources.
A search stopped with no open box reported contributes no exclusion.
These are research checks pending geometric and source review.

#### Choosing the centre once

The registered energy bounds \(9/10\) and \(19/20\) hold at every
interior centre. At a smallest enclosing ball use positive weights
on at most \(n+1\) of its farthest vertices whose unit directions
sum to zero after weighting. Taking the Lorentz square of their
weighted sum gives a [diameter estimate](compact_walls/projections.md#choosing-one-centre-near-a-diameter-endpoint).
It permits the following strict floors at one interior centre
sufficiently close to a diameter endpoint.

| Ambient dimension | Lower bound on \(\cosh\Delta\) | Selected energy exceeds |
|---|---|---|
| 9 | \(11\) | \(9917/10000\) |
| 10 | \(219/10\) | \(9979/10000\) |

The scope checker records this choice separately and requires the
ambient target one. The same centre and vertex apply in every
comparison. A projected face keeps its own energy estimate.

#### One variable for each edge length

Along an edge of length \(L\) take \(r=\operatorname{sech} L\),
\(t=\tanh L\) and the forward and reverse heights \(X,Y\).
If the far endpoint has height \(H\), the identities
\[
   X=t-rY,\qquad H=r+tY,\qquad tX+rH=1,\qquad tH-rX=Y
\]
hold simultaneously. The [endpoint LP](compact_walls/projections.md#pricing-all-the-assigned-lengths-together)
keeps the same \(r,Y,H\) in every comparison involving that edge.
After a numerical choice of multipliers the
[integer check](compact_walls/path_prices.hpp) recomputes the sum
on the original inequalities and accounts for all coefficients
left over in those three variables. The [control](../../results/compact_cwe41_20261223.json)
tests 84,060 inequalities from the changes of coordinates in each
run, including separate tests on prescribed pairs of edges.

#### What passes from a face to the original vertex

Intersect the walls of a \(D_4\) through the maximum. The centre
splits orthogonally into the part \(x_J\) on the face and the
part \(x_S\) normal to it. Projection preserves the maximum.
A wall on this face either meets all four removed walls at right
angles or has a single simple bond to a leaf. Recording that leaf
allows the [contact formula](compact_walls/projections.md#recovering-contacts-with-the-removed-normals)
to recover the angles and distances upstairs. The following are
bounds for the selected centre, conditional on the original incident type.

| Original type | Incident type on the face | Lower bound on \(\lVert x_J\rVert^2\) | Check |
|---|---|---|---|
| \(D_{10},D_9+A_1\) | \(B_6,B_5+A_1\) | \(439/500\) | [Six-dimensional tests](../../results/compact_energy10audit8_20261223.json) |
| \(D_8+A_1,E_8+A_1\) | \(B_4+A_1,F_4+A_1\) | \(81/100\) | [Five-dimensional tests](../../results/compact_energy9audit4_20261223.json) |
| \(E_7+I_2(7)\) | \(B_3+I_2(7)\) | \(239/250\) | [Label seven](../../results/compact_energy9audit19_20261223.json) |
| \(E_7+A_2\) | \(B_3+A_2\) | \(239/250\) | [Label three](../../results/compact_energy9audit14_20261223.json) |

The last two rows have the same price and different projected Gram
matrices. At the same maximum the orthogonal components satisfy
\(\lVert x_J\rVert^2+\lVert x_S\rVert^2<1\). The calculations for
[label three](../../results/compact_cw192_20261223.json) and
[label seven](../../results/compact_cw198_20261223.json) both
leave less than \(11/250\) for \(\lVert x_S\rVert^2\).
With label three, using that one bound in every comparison of the
[nine-dimensional calculation](../../results/compact_cw194_20261223.json)
excludes all eight alternatives for the first wall. The
[scope audit](../../results/compact_energy9audit15_20261223.json)
counts this case once.

With label seven the [earlier test](../../results/compact_cw195_20261223.json)
at \(193/200\) left a box with trial price about \(0.938894\).
The [return comparison](compact_walls/projections.md#a-linear-comparison-at-a-vertex-away-from-the-maximum)
closes its [whole region at \(47/50\)](../../results/compact_cw197_20261223.json).
The [unrestricted face test](../../results/compact_cw198_20261223.json)
at \(239/250\) covers both orientations of the triangular wall
in 118,373 boxes. Inserting this lower bound at the original
maximum also closes the [two ambient orientations](../../results/compact_cw199_20261223.json)
in 20,418 nodes and 13,958 boxes. The [scope audit](../../results/compact_energy9audit20_20261223.json)
therefore excludes \(E_7+I_2(7)\) for the selected centre in
dimension nine.

For example the first row leaves less than \(61/500\) for
\(|x_S|^2\). It constrains **every** displacement in the removed
span at once, even at another vertex on that face. The
[five-dimensional run](../../results/compact_cw176_20261223.json)
also tested \(B_5\). A surviving interval on that branch prevents
use of \(81/100\) for an original \(D_9\).

#### One set of wall heights at several vertices

For example, at a vertex of type \(E_7+I_2(7)\) the two normals
of the pair have inverse Gram diagonal \(1/\sin^2(\pi/7)>4\).
Any nonzero contact would contribute more than one to the cost
of a wall meeting their intersection. Every wall of the
seven-dimensional face must therefore be perpendicular to both
normals. The third wall of the
[triangle](compact_walls/projections.md#a-face-cut-out-by-the-pair-with-label-seven)
keeps its spatial coefficients in this plane as we move to another
vertex on the face. Its time coefficient changes by the hyperbolic
cosine of the distance moved. The two sets of heights share a
single [norm bound](compact_walls/projections.md#a-single-lp-on-the-face-and-its-complementary-directions).

The same [substitution](compact_walls/projections.md#transporting-the-two-blocks-to-an-adjacent-vertex)
works with the four removed normals of \(D_4\). The
[eight-dimensional check](../../results/compact_cwe40_20261223.json)
tests 1,222 inequalities at eight vertices on such a face, for
each of two choices of farthest vertex. Keep the four heights as
unknowns until all the comparisons have been added. Cauchy's
inequality then [eliminates the four heights together](compact_walls/projections.md#keeping-the-same-four-removed-coordinates).
The [check of this step](../../results/compact_cwe50_20261223.json)
tests the 45 inverse entries for the four possible removed
diagrams. At each maximum it also checks 128 return steps and
93 wall times across 31 vertices. The [next check](../../results/compact_cwe51_20261223.json)
widens both the scales and the heights to test the
[linear coefficients](compact_walls/projections.md#raising-the-coefficients-in-a-common-height-estimate).
The example tests the lift. It supplies no upper bound on dimension.

#### Splitting on the isolated edge

For \(D_9+A_1\) in dimension ten write \(L\) for the edge length
in the isolated direction. Its opposite is perpendicular to the
whole \(D_9\), so the reciprocal contact is \(y=1/\cosh L\).
This same edge survives the projection that removes \(D_4\).
It has number ten in the original chamber and six on the face.
For \(y\le7/8\) the [original chamber calculation](../../results/compact_cw201_20261223.json)
with the face bound \(439/500\) gives a contradiction.
For \(y\ge7/8\) a [separate face calculation](../../results/compact_cw200_20261223.json)
gives \(9/10\) in 32,257 boxes. Keeping that lower bound, apply
the [energy identity at the other vertices](compact_walls/projections.md#the-energy-floor-at-a-different-vertex).
For each choice of the original maximum the
[example check](../../results/compact_cwe52_20261223.json)
tests both linear forms of the identity at 40 vertices. The
[stronger face calculation](../../results/compact_cw203_20261223.json)
gives \(229/250\) in 118,154 boxes. Less than \(21/250\) remains
for the four removed directions. The [audit](../../results/compact_energy10audit18_20261223.json)
records this as a face bound on that range.

#### The first edge of \(D_{10}\)

Separate the opening label on the first edge into
[at most seven](../../results/compact_cw173_20261223.json),
[eight](../../results/compact_cw172_20261223.json),
[higher finite labels](../../results/compact_cw174_20261223.json)
and a disjoint opening. All three finite ranges close in the
ambient chamber. For a disjoint opening put \(y=\sqrt{C_{11}}/A_1\)
in the notation of the [step formula](compact_walls/projections.md#computing-a-step-from-its-projected-square).
The projected \(B_6\) face has the same parameter.
With fixed transverse contacts the edge length decreases as
\(y\) increases.

The [first estimate](../../results/compact_cw187_20261223.json)
gives \(\lVert x_J\rVert^2\ge9/10\) on the disjoint branch.
For \(y\ge7/8\) the [second estimate](../../results/compact_cw205_20261223.json)
raises that bound to \(229/250\) in 21,785 boxes.
The [example calculation](../../results/compact_cwe53_20261223.json)
checks the step formula on 328 openings and 388 other directions
for each of the two maxima. For each choice it checks the additional
height comparisons at ten vertices obtained by
[changing the closing direction](compact_walls/projections.md#a-closing-wall-can-change-its-direction).

### Which solutions survive the joint angle tests

The seventh row retains every parent comparison. It gives zero mass
to the proposed exclusions and retains the necessary conditions on
the small opposite wall in the remaining pairs. For a full-rank
\(B_n\) or \(D_n\), [two edges and their angle](compact_joint_angles.md)
have a common table of moments. A matrix of order nine checks squares
of products of the two edge coordinates. Matrices of order four
enforce the angle interval on the same data. The scalar version keeps
the diagonals. The extra tests remove the earlier connected \(D_n\)
assignment and both earlier split LP optimizers.

The [exact minimum](../../results/compact_distance_20261223/jointbounds/result.json)
is still **\(9/10\)** in all four models. The previous lower
certificate works without changing its multipliers. For the upper
certificate use the connected \(A_n\) event alone. None of the
new conditional tables is active on this event. To reconstruct
the [rational point](../../scripts/check_compact_joint_optima.py),
start at the middle position with time .91 in dimension nine or
\(\sqrt{5/6}\) at both middle positions in dimension ten. Convert
each target time to the half-length parameter by the rounding rule
of the [terminal check](compact_terminal_distances.md#checking-the-lp-and-sdp).
Moving outwards, target the midpoint of the adjacent correlation
interval divided by the preceding realized time. Reflect the values
about the middle. Use centre projections
\((.54,.62,.67,.69,.71)\) from either end towards the middle.
The checker substitutes this point into every equality and cone and
verifies the scalar lower certificate against each original array.
In particular the SDP conclusions use rational matrix checks
without a native SDP solve.

SoPlex independently attains the same LP value on \(B_n\), in
[dimension nine](../../results/compact_distance_20261223/n9/jointlp/soplex/original_check.json)
and [dimension ten](../../results/compact_distance_20261223/n10/jointlp/soplex/original_check.json).
Hence changing the conditional tables on \(B_n,D_n\) alone cannot
raise the SDP minimum, and excluding only \(A_n\) would still leave
an LP optimizer. These are feasibility statements for moments. The
[proposed hand argument for connected chains](compact_moved_analytic.md)
is separate and under review.

### The angle with the old wall

The [six-position calculation](compact_distance_replay.md#a-path-test-using-the-angle-with-the-old-wall)
gives a common lower bound of \(1/500\) on 46 paths. On a connected
\(A_n\) the [end comparison](compact_distance_replay.md#four-walls-at-the-lighter-end-of-a-chain)
forces a nonzero tilt in the first four positions from the lighter
end in dimension nine, and the first three in dimension ten. The
proof uses one centre and positive combinations of projected walls.

The [four tests of scale and tilt](compact_distance_replay.md#which-wall-data-must-be-kept-together)
explain why these comparisons alone leave energy \(9/10\) attainable.
The last assignment even matches the first two scale moments at
each position to a distribution of spherical extensions of the
retained diagram. Its angle with the deleted wall is incompatible
with a tilt at either end. The resulting linear inequality separates
this point.

The [next assignment](../../results/compact_walllaw3_20261223.json)
matches each wall's angles and distance separately. At the
first two positions its times lie in a
[forbidden rectangle](compact_distance_replay.md#a-rectangle-excluded-even-with-arbitrary-tilts).
For any connected \(A_n,B_n,D_n\) of full rank the two contacts
would have to be chosen together. All possible joint choices
are excluded on this rectangle, including arbitrary dotted labels.

The eighth row uses these [additional inequalities](compact_retained_angles.py).
In the [nine-dimensional LP](../../results/compact_distance_20261223/n9/retainedlp/result.json)
and [SDP](../../results/compact_distance_20261223/n9/retainedsdp/result.json)
and the [ten-dimensional LP](../../results/compact_distance_20261223/n10/retainedlp/result.json)
and [SDP](../../results/compact_distance_20261223/n10/retainedsdp/result.json),
the exact optimum remains \(9/10\). Take one part of the chain
assignment from the seventh row and nine parts of the rational
centre of the one-wall intervals. One fails the end tilt bound,
the other the rectangle comparison. Their average in these
proportions passes both. The [checker](../../scripts/run_compact_retained_angles.py)
tests every original equality and matrix on the resulting point,
and verifies the earlier lower multipliers against the new input.

### Separating every mixture of the two points

The rectangle row (R) has a simple weakness. An edge far from the
rectangle contributes a large square. A small fraction of such
edges can therefore hide a much larger fraction inside the rectangle.
One can use the same original moments to rule out every convex
mixture of the two displayed assignments.

Use the [two-band polynomial](compact_distance_replay.md#a-scalar-comparison-that-sees-two-separated-bands)
\(P_i(w)\) for positions 1 and 2. Take \(a_i,b_i\) to be the half-length
values of the old and one-wall points respectively. Write
\(t(w)=2w/(1+w^2)\), \(D_i=t(b_i)-t(a_i)\ne0\), and put
\[
  x_i=\frac{t_i-t(a_i)}{D_i},\quad
  B_i=\frac{16P_i(w_i)}{\delta^2D_i^2},\qquad\delta=1/2000 .
\]
If \(|w_i-b_i|\ge\delta\), then \(x_i^2\le B_i\), since
\(|t'|\le2\) and \((1+w_i^2)^2\le4\). If both positions are
closer to their \(b_i\), the time deviations from .853 and .921
are each below \(1/750\). Their squared sum is then below
\(1/250000\), contradicting (R). Hence at least one square is controlled. Using
\(x_j^2\le2(x_j-x_i)^2+2x_i^2\) for the other square proves
\[
             2(x_1-x_2)^2+3(B_1+B_2)-x_1^2-x_2^2\ge0 .
\]
This is one LP row. The squared difference uses the shared time
product, and the two polynomials are linear in the stored moments.
Replace the constant by its multiple of the connected chain mass.

The row evaluates to zero on the old point and to \(-2\) on the
one-wall point. Let \(c_0<0<c_1\) be their respective slacks in
the squared light-end comparison. Adding \((c_1-c_0)/2\) times the
new row to that comparison gives the same negative number \(c_0\)
on **every** convex mixture. This gives a dual certificate on that line. The [calculation](../../scripts/check_compact_retained_mixture.py)
checks the [coefficients and four evaluations](../../results/compact_distance_20261223/mixtures/result.json).
Run it under the watchdog after both SoPlex checks with
`--root results/compact_distance_20261223 --output NEWNAME`.
It also checks the additional source bindings of the end-band
arithmetic against the [recorded calculation](../../results/compact_scalesupp2_20261223.json).
That separate receipt supplements the family registration. The
new separating row is outside the frozen arrays.

SoPlex also found LP optima concentrated on
[\(B_9\)](../../results/compact_distance_20261223/n9/retainedlp/soplex/original_check.json)
and [\(B_{10}\)](../../results/compact_distance_20261223/n10/retainedlp/soplex/original_check.json).
At position 9 in the first and 2 in the second, the time moments
give **\(-1/4\)** for the square \((t-1/2)^2\). This is impossible
for a real distribution. The corresponding SDP time Gram block
already tests this square. In the LP the same test is a single
scalar row, with the constant multiplied by the \(B_n\) mass.

The square has value zero on the two chain points. Conversely both
chain comparisons have value zero on the SoPlex point. Adding the
square to the previous combination gives the following exact values.

| Dimension | Original chain | Independent walls | SoPlex point |
|---|---:|---:|---:|
| 9 | \(-1/363\) | \(-1/363\) | \(-1/4\) |
| 10 | \(-25/2187\) | \(-25/2187\) | \(-1/4\) |

By linearity the new comparisons exclude every convex combination
of these three assignments in the LP coordinates. Other optimizers
remain, as the following construction shows.

### A solution that survives the additional inequalities

There is still an exact solution of energy \(9/10\) after all
the preceding tests. In the two chain assignments leave the
independent-wall part unchanged. Split the \(1/10\) share of the
old chain in half. In one half add \(1/50\) to the two end
half-length parameters \(w_1,w_n\) and recompute the affected
time, scale and pair coordinates using the same zero residuals.
This gives weights \(1/20,1/20,18/20\) on the three arrays.
Feasibility is asserted only for their weighted sum. The
[checker](../../scripts/check_compact_retained_spread.py)
verifies all original matrices and equalities and the added tests
[in both dimensions](../../results/compact_distance_20261223/spread/result.json).
It rechecks the lower multipliers. The \(B_n\) square vanishes
because all the mass is on \(A_n\).

One can even vary the two-band comparison. Use either end of the
chain for position 1. Allow any distinct half-length anchors
\(a_i,b_i\in[0,1]\) for which the polynomial coefficient
\(\lambda_i\) exists and is nonnegative. Let \(\delta>0\) satisfy
\(|t(b_i)-\tau_i|+2\delta\le.002\) on both axes, with
\(\tau_1=.853,\tau_2=.921\). Use the closed rectangle exclusion
in the proof of (R). These are all valid tests by the previous
argument.

For the first position put \(a=a_1,b=b_1\), and let \(u,v,z\)
be its three half-length values in the order just given.
Monotonicity gives \(.55<b<.57\) and \(\delta\le.001\).
The checker verifies \(u<v<.55\) and, with \(e(s)=(1,s)^t\),
\[
 \sum_{s\in\{u,v\}}\big((.55-s)^2-.001^2\big)e(s)e(s)^t
               -18(.001)^2 e(z)e(z)^t\succeq0 .
\]
Testing on \((-a,1)\) gives
\(\mathbb E[(w-a)^2((w-b)^2-\delta^2)]\ge0\).
Indeed the first two coefficients only increase on using the
actual \(b,\delta\), and the third is at least \(-18(.001)^2\).
Since \((1+w^2)^2\le4\), \(\lambda_1\ge0\) and \(|t'|\le2\),
\[
 \mathbb E B_1
 \ge \frac{4\mathbb E[(w-a)^2(w-b)^2]}{\delta^2 D_1^2}
 \ge \frac{4\mathbb E[(w-a)^2]}{D_1^2}
 \ge \mathbb E x_1^2 .
\]
Thus the new row has expectation at least
\(\mathbb E(2x_1-x_2)^2\ge0\). The moments used here are
actual averages of the three **time pairs**. This does not
assert a simultaneous realization of the walls.

This gives a limit of the indicated family of comparisons for
one rectangle. It does not rule out stronger conditions coupling
the two walls. Run the checker under the same watchdog after the
mixture check, with `--root results/compact_distance_20261223 --output NEWNAME`.
It reads the saved mixture record in `mixtures/result.json`.

The [reproduction steps](compact_distance_replay.md) give the exact
matrix checks and the solver gates. All 26 corner potentials are
available throughout. These marked-vertex models have a separate
fixed-dimension scope from the earlier finite-volume incidence models.
The calculations and the geometric claims require separate reviews.

## Current dimension-57 search

Uniform graph constraints now govern which projected wall graphs can occur at a vertex and which compact cube facets can meet in a common coface. The dimension-57 LP has 142,603 variables, 19,715 equations and 176,832 inequalities. With the earlier noncubical counts fixed, its minimum compact tesseract count rose from 3.835901 to 9.456501 per two-face. A repaired full witness still gives \(E=0.123938747\ldots\). The tail graph blocks use a finite shared moment system on both parity rays. [Graph obstructions, tail lift and exact results](tail_graph_obstructions.md)

The preceding cubical incidence LP counts compact cubical faces and cubical faces with ideal vertices in dimensions three through seven. Adjoining the cube and tesseract counts excludes the preceding exact witness. It requires at least 3.835901 compact tesseracts per two-face yet assigns zero to four-faces with eight facets. The new positive-size witness reallocates its four-faces and attains the same excess, \(E\simeq0.123938747\). The verified full LP upper is \(0.154311610\) rounded upward. Two exhaustive signed-axis checks give an ambient-dimension-independent exclusion of cubical faces of dimension seven and higher, subject to geometric source review. [Cubical face counts and exact checks](cubical_face_count_results.md)

The preceding triangle-edge LP had 142,459 variables, 19,704 equalities and 176,024 scalar inequalities. A compact-simplex inequality and a common \(E_6\) supply condition at the ends of a mixed edge had reduced the certified upper from 0.155636081 to 0.154311610. [Earlier three-face incidence and triangle-edge results](three_face_incidence_results.md)

At the earlier simultaneous triangle allocation stage the maximum normalized excess was **12/71**, down from **0.174422726** before the closed-polygon cuts. A second rational assignment had excess **0.1330291287**, positive size and positive finite-to-ideal edge mass. [Exact primal and dual optimum](../../results/global_projected_families_20261202/triangle_allocations/optimum.json) · [Strict witness for the triangle allocation](../../results/global_positive_size_20261202/triangle_allocations/joint_support/result.json)

The [projected incidence LP](projected_master.md) matches 26 manuscript features, separates three face sizes, and maximizes incidence excess per two-face. The pooled and quadrilateral versions have 1,142 variables. The [registered extension](../../results/global_projected_master_20261202/registration/result.json) retains all 51 equations and 8,950 scalar inequalities and adds one row. The [exact comparison](../../results/global_projected_master_20261202/comparison.json) gives the same positive optimum for both, 182576324555/238419685728. The first optimizer violates the new row. Transferring 4119932/18673221 units of ideal adjacency from quadrilaterals to triangles repairs it while preserving every feature, face count and vertex moment.

The pooled inequality already bounds total ideal adjacency by total affine feature mass. In each face-size group the affine feature mass is at most its number of ideal corners. Consequently any quadrilateral deficit can be placed within the spare ideal-corner capacity of the other two groups. This preserves the incidence objective for every feasible pooled point. To change this objective through quadrilateral geometry, a face-star inequality must also restrict an observable outside that freely adjustable allocation.

One further scalar row on the same 1,142 variables reduces the exact maximum to **15372203635/24334334759** (0.6317083983), a decrease of 17.51%. Every affine component of rank 25 or greater in an ideal link satisfies `(r−25)(n−1−r) ≥ 0`. Summing this inequality over the components ties their count, total rank and sum of squared ranks. It holds throughout the tail. The solve and the matching rational primal and dual certificates are for dimension 57. Positive excess remains feasible in this projected LP. [Rank inequality and source](../../scripts/probe_projected_affine_rank_20261202.py) · [Exact optimum](../../results/global_projected_master_20261202/rank_range/optimum.json)

The [search driver](../../scripts/run_projected_incidence_master_20261202.py) freezes both inputs, solves each registered LP and replays its rational primal and dual certificates. Run scientific stages serially through the repository watchdog. The [full level-8 model](../../results/global_operator_bound_search_heap_20261130T185423Z/level8_model/result.json) has a different projection and feasibility remains open.

### Compatibility of face and vertex counts

The following cumulative extensions maximize the same incidence excess per two-face in dimension 57. Each retains the 26 free feature potentials. Each linked optimum includes a feasible rational point and dual multipliers giving the same bound.

| Additional information | Maximum excess |
|---|---:|
| Reciprocal-weighted affine rank inequality | [0.59835121](../../results/global_projected_families_20261202/reciprocal/optimum.json) |
| One rank distribution for all five long-affine moments | [0.59831851](../../results/global_projected_families_20261202/ranks/optimum.json) |
| One opposite sidewall for both PSD deletion tests at an ideal triangle corner | [0.59451330](../../results/global_projected_families_20261202/triangle/optimum.json) |
| Upper and lower bounds on cusp height from its factor ranks | [0.59451330](../../results/global_projected_families_20261202/height/optimum.json) |
| Exact allocation of the coarse corner counts across triangles, quadrilaterals and larger faces | [0.39935418](../../results/global_projected_families_20261202/face/optimum.json) |
| Modular inequalities for each cusp's total rank | [0.39896369](../../results/global_projected_families_20261202/residues/optimum.json) |
| Orthogonality of the common sidewall at a right triangle corner | [0.39866766](../../results/global_projected_families_20261202/right/optimum.json) |
| Optimized cusp-height inequality covering every partition of rank 56 | [0.39865194](../../results/global_projected_families_20261202/priced/optimum.json) |
| Integer partition of rank 57 at each finite vertex | [0.39508870](../../results/global_projected_families_20261202/packing/optimum.json) |
| Mixed-edge capacities at the finite right corner of a triangle | [0.39508870](../../results/global_projected_families_20261202/mixed/optimum.json) |
| Simultaneous completion of the three simple cusp diagrams of a triangle | [0.38214699](../../results/global_projected_families_20261202/closed/optimum.json) |
| Rank-one companion required by each rank-55 cusp factor | [0.37985853](../../results/global_projected_families_20261202/companion/optimum.json) |
| Integer partition of rank 56 at every cusp, with all factor types | [0.37985853](../../results/global_projected_families_20261202/cusp_packing/optimum.json) |

The largest reduction in these stages comes from an older geometric rule used with a new incidence constraint. A corner qualifies when its two marked walls lie at diagram distance at most nine or in the same component of order at most seventeen. The local routing theorem requires at least two qualifying corners per triangle and one per quadrilateral. The LP now allocates the exact number available from finite vertices and from ideal vertices among all face sizes. Each counted corner belongs to one two-face. [Routing theorem and distance family](../../manuscripts/finite_volume57_consolidated.tex) · [Allocation and units](coarse_face_capacity.py)

At an ideal triangle corner in an affine cycle of order at least ten, the common-wall test bounds the distance between the marks by four. If another corner is right, the bound improves to two. In this case the spherical Gram remaining after deleting either mark is connected. Orthogonality forces the opposite sidewall to contact only the other mark, whose inverse diagonal is `d(m−d)/m` for cycle order `m` and mark distance `d`. Schur complementation requires this value to be at most two. The complete-family tests also include branched and exceptional types. [Common-wall test](triangle_schur_capacity.py) · [Right-corner refinement](triangle_right_schur.py)

The finite rank formulation represents an ordered list of component ranks by a path from 0 to 57 whose steps have those lengths. Reversing each path and averaging the two flows reduces the number of flow variables to 841. Nonnegative flows decompose into paths, so the projection gives exactly the possible population averages of finite component counts. It excludes an earlier optimum supported on ranks 16, 22 and 28, since an odd total cannot be formed from even steps. The 2,226-variable packing LP has an optimum with 80 nonzero coordinates. Its numerical support enabled exact rational reconstruction and verification against all original rows. [Rank partition formulation](finite_rank_packing.py) · [Certificate recovery](../../scripts/recover_projected_lp_support_20261202.py)

For the closed triangle test, take a simple cusp with a connected diagram on each of the two incident edges. Such an edge forces an ideal neighbor to be simple. For each possible pair of edge diagrams, the LP uses all affine completions, comparing the contacts of the third sidewall with every common supporting wall. For instance, a triangle cannot have three simple cycle cusps of rank 56. At one of them, deleting either mark gives a path. The third wall would have to join the two ends of both paths, whose endpoint sets disagree on their common nodes. Thus each triangle corner at such a cusp has a finite neighbor. The corresponding edge has at most eight possible triangle corners at the cusp. Counting the available edge endpoints at finite vertices controls their reuse. The final dual of this stage gives a nonzero multiplier to the resulting affine-A paid-corner row. [Complete endpoint census and proof](simple_cusp_triangle_completion.py) · [Rational dual](../../results/global_projected_families_20261202/closed/optimum.json)

The maximum at the cusp rank partition stage is **844639686370/2223563806913**, a 39.87% decrease from the preceding rank-interval LP. The primal point and dual bound were checked over the rationals against 255 equalities and 10,971 scalar inequalities in 3,038 variables.

The full cusp partition has the same maximum as its single rank-one companion inequality. Both vertex populations of the optimizer now admit decompositions into valid integer partitions with their specified component types. Every linear inequality valid for the separate first-moment counts of all such finite forests or all such cusp products already holds there. The optimizer still uses rank-55 affine cycles paired with rank-one factors. Their edges have disconnected supporting diagrams, outside the connected-edge test for simple cusp completion. This identifies a specific gap between the rank information and the shared-wall information. [Product-cusp rank lift](cusp_rank_packing.py) · [Final point and dual multipliers](../../results/global_projected_families_20261202/cusp_packing/optimum.json)

### Shared faces at product cusps

These extensions start from the cusp rank partition LP and keep its objective, dimension and 26 free feature potentials. The first three rows give separate comparisons against the same parent. Subsequent rows combine the constraints.

| Constraint set | Maximum incidence excess per two-face |
|---|---:|
| Exact partition-height pricing at the parent optimizer, with coverage of every other partition | [0.37985291](../../results/global_projected_families_20261202/partition_height/optimum.json) |
| Long-cycle triangle compatibility over every spectator product | [0.37848921](../../results/global_projected_families_20261202/product_triangles/optimum.json) |
| Uniform cusp-height envelope alone | [0.34478232](../../results/global_projected_families_20261202/height_only/optimum.json) |
| First two sets together | [0.37848205](../../results/global_projected_families_20261202/combined_product/optimum.json) |
| All three sets | [0.32288597](../../results/global_projected_families_20261202/uniform_height/optimum.json) |
| One aggregate unpaid-corner inequality for quadrilaterals | [0.32288597](../../results/global_projected_families_20261202/quad_unpaid/optimum.json) |
| Quadrilateral Gram constraints with common rank and marked distance | [0.31645929](../../results/global_projected_families_20261202/product_quads/optimum.json) |
| Exact cusp-height contribution whenever one factor has more than half the total rank | [0.31449552](../../results/global_projected_families_20261202/dominant_height/optimum.json) |
| Signature and parity restrictions on entirely ideal polygons of every size | [0.31449552](../../results/global_projected_families_20261202/all_faces/optimum.json) |
| Match each restricted ideal quad corner to an available finite corner of the appropriate weight | [0.31308920](../../results/global_projected_families_20261202/quad_payments/optimum.json) |

If a triangle corner varies in an affine cycle of rank at least nine, an ideal neighbor must complete its long edge path into a cycle of the same rank. A triangle with two such ideal corners consumes the unique pair of fork leaves of a whole finite D component at its third vertex. This supplies the incidence multiplicity for all ambient dimensions and permits arbitrary other factors at the cusp. [Geometric proof and counting conventions](product_cycle_triangles.md)

For a quadrilateral with a cycle of order m and marks at distance d, ideal neighbors on both sides repeat the two original attachment columns on the supporting walls. The projected normals all have squared norm 1/d + 1/(m−d). When d ≥ 3, two negative directions would be required in the Lorentz three-space of the face. At distance two the rank equation and the native Coxeter bond values leave only the case m = 12. The LP counts the available finite neighbors simultaneously with the triangle assignments. [Gram proof and complete quadrilateral family](product_cycle_quadrilaterals.py)

The polygon argument also gives a restriction independent of face size. An entirely ideal polygon carrying a cycle of order m ≥ 10 must have even length and 1/d + 1/(m−d) > 1/4. Its common attachment columns alternate. At a shortest boundary chord, the cross ratio of four consecutive ideal vertices gives the strict inequality. [All-polygon signature proof](product_cycle_polygon_signature.py)

The final quadrilateral matching allocates each qualifying ideal corner to a distinct finite neighbor on its face. It counts which ordinary, distance-nine and right-angle weights those finite neighbors can supply across all ranks. Its maximum of **351602155195/1123009540928** is 17.58% below the cusp rank partition stage. SoPlex returned a rational feasible point and a dual bound that agree on all 4,028 original variables, 282 equalities and 13,568 scalar inequalities. The positive optimum leaves dimension 57 open in this projection. The certified point uses triangles and quadrilaterals only, so restrictions confined to larger faces have no effect at that point. Its long affine ranks include 54, 55 and 56. [Finite payment matching](product_cycle_quad_payments.py) · [Exact primal and dual](../../results/global_projected_families_20261202/quad_payments/optimum.json)

### Shared edges, triangle completions and the global height histogram

Starting at **0.313089197**, matching the whole spectator diagram at a mixed edge lowered the dimension-57 maximum incidence excess per two-face to **0.310915291**. Conditioning cusp height on all 3,141 multisets of ranks 8 through 28 in the population with no dominant factor lowered it to **0.284547999**. Smaller factors enter through their total rank and variance. The height proof compares their signed sum with fair signs and with ranks packed up to the cap. Direct convolutions check 15,198 small-rank cases. [Edge compatibility](cycle_edge_companions.py) · [Cusp-height proof](cusp_height_profiles.py) · [Height certificate](../../results/global_projected_families_20261202/profile_height/optimum.json)

A generic height on the Klein chamber gives one histogram for all its face counts. If a vertex of a simple link has index j, select j below the section and n−1−j above. The sum of the binomial coefficients of order k−1 of the selected indices equals twice the number of k-faces. The same histogram records the absolute cusp height and its even moments. For instance, nonnegativity of the integer polynomial L(L−21)(L−22) gives 6 f₄−80 f₃+420 f₂ ≥ 0. This cuts off the original quadrilateral-matching witness. Reoptimization found the same excess on the cusp-height model after imposing the histogram. [Face-count construction](height_face_vector.py) · [Even moments](height_even_moments.py) · [Link slices](link_slice_orientation.py)

The common diagram on the supporting walls and three sidewalls of a compact triangle gives a different restriction. When all three corner diagrams are connected, deleting any one sidewall leaves a spherical tree. This limits the wall pairs at which a full-rank classical component can contribute. Removing private branches extends the estimate to reducible corner diagrams. The first triangle row lowered the maximum to **0.284525280**. Bounding squared-cosine allocations using the spherical inverse Grams left that optimum attainable. [Three-deletion proof](finite_triangle_completions.py) · [Reducible diagrams](finite_triangle_private_rank.py) · [Angle spectrum](finite_angle_spectrum.py) · [Replayed angle certificate](../../results/global_projected_families_20261202/angle_spectrum/replayed_optimum.json)

A single-ideal long-cycle triangle with two nonright finite corners contributes three ordinary units unless its finite corners consume both an end pair of a whole A component and the fork-leaf pair of a whole D component. At a mixed edge whose finite deletion has at most k components, the cusp has at most k affine factors. One of them must have rank at least ⌈(n−1)/k⌉. The shared supply for all such triangles lowers the maximum to **0.282166417**. Adding the oriented simplex and nonsimple link-slice conditions gives the same optimum, with an exact primal assignment and dual bound on 11,818 variables, 316 equalities and 29,023 inequalities. The computations use the dimension-57 member of the rank-dependent families. [Fork and end-pair supply](cycle_triangle_forks.py) · [Mixed-triangle count](mixed_triangle_companions.py) · [Exact certificate](../../results/global_projected_families_20261202/slice_orientation/optimum.json)

For the angle-spectrum stage, the first watchdog stopped its closing audit when the driver changed during execution. A fresh bounded run regenerated the same scientific model, repeated the local checks and exact solve, and verified both primal and dual certificates. [Replay receipt](../../results/global_angle_spectrum_replay_20261202.json)

The earlier finite-eight/ideal-five theorem applies to dimensions at most 80. It gives a complete triangle and quadrilateral cover at 57, including finite cross-component half-weights and every affine factor. Integrating its actual gains, losses and half-weights lowered the maximum from **0.282166417** to **0.260268145**. A separate right-triangle condition uses a minimal indefinite subdiagram on at most ten nodes. At a finite right corner the path through the opposite wall forces the two marks to lie within a total of seven steps of eligible contacts. The 111 rows from this test and surviving edge ranks left the same excess attainable. [Source theorem](../../results/fresh_finite8_ideal5_combined_payments_20261017.md) · [Quadrilateral allocation](quad_local_cover.py) · [Right-triangle proof](right_triangle_core.py) · [Chein, p. 4](https://www.numdam.org/item/M2AN_1969__3_3_3_0/) · [Exact certificate](../../results/global_projected_families_20261202/right_core/optimum.json)

Transfer of the manuscript's printed tail weights is a separate question. The right-triangle LP admits an exact point that satisfies the proposed aggregate quadrilateral payment with equality and still has excess **0.217603574**. The two rational input points and their mixing proportions give the full assignment. The construction imposes no sign on the quadrilateral deficit of any actual polytope. [Dimension lift and its locality premise](face_dimension_lift.md) · [Exact sensitivity calculation](../../results/global_quad_deficit_20261202/right_core/1_1/support.json)

At a finite vertex, a quadrilateral's cross-component half-weight requires a small component and a specified large component in the same spherical forest. An acyclic network packs the full rank 57 into components and recovers all nine of these joint moments simultaneously. Requiring this lowered the exact excess to **0.197984155**. Recording the two largest ranks then lowered it to **0.194361808**. If both ranks are at least h, deleting any one wall preserves a spherical component of rank at least h. At the opposite endpoint of a mixed edge this component lies in a single affine factor. The LP sums these restrictions over mixed triangles, with the actual multiplicity of their finite and ideal corners. SoPlex produced matching rational primal and dual solutions after a HiGHS basis warm start. [Joint vertex counts](coupon_rank_population.py) · [Two largest ranks](surviving_rank_population.py) · [Exact 19,304-variable optimum](../../results/global_projected_families_20261202/surviving_ranks/optimum.json)

On this last model, solving the quadrilateral sensitivity problem directly in the dual gives the sharp upper bound **0.183979769** (rounded) under the additional hypothesis that the quadrilateral deficit is nonpositive. The verified dual identity bounds the excess by an affine function of the deficit. An exact primal point attains the intercept at deficit zero. Thus proving the dimension-57 transfer of this one aggregate face inequality would still leave positive excess here. [Dual calculation](../../scripts/solve_projected_quad_tradeoff_20261202.py) · [Exact affine identity and attaining point](../../results/global_quad_deficit_20261202/surviving_ranks/best_dual_warm/verified_support.json)

The next programs constrained the ways an edge can occur at its two
ends. The [fork multiplicities](../../results/global_projected_families_20261202/edge_forks/optimum.json)
reduced the optimum. Adding [ratios for the marked affine nodes](../../results/global_projected_families_20261202/affine_mark_ratios/optimum.json)
left that value unchanged. Matching [edge types](../../results/global_projected_families_20261202/typed_edge_transport/optimum.json)
lowered it again. The [completion](../../results/global_projected_families_20261202/edge_completion_price/optimum.json)
and [mixed-edge](../../results/global_projected_families_20261202/mixed_edge_dual_price/optimum.json)
prices gave the same maximum. The [separate triangle check](../../results/global_projected_families_20261202/triangle_ratio_price/pricing.json)
added no variables or scalar inequalities.

Keeping the [number of ideal vertices on each polygon](../../results/global_projected_families_20261202/polygon_vertex_status/optimum.json)
and then [counting mixed edges jointly](../../results/global_projected_families_20261202/joint_mixed_edges/optimum.json)
gave two further decreases. The subsequent tests of the
[path](../../results/global_projected_families_20261202/finite_path_hosts/optimum.json),
[classical](../../results/global_projected_families_20261202/finite_classical_hosts/optimum.json)
and [short](../../results/global_projected_families_20261202/finite_short_core/optimum.json)
finite triangle diagrams all kept the latter optimum. A
[separate attempt to count flags at a cusp](../../results/global_cusp_triangle_flags_run_20261202.adapter.json)
stopped under the watchdog.

### One allocation for all triangle types

The [joint polygon calculation](closed_polygon_round.py) combines directed
triangle counts with the number of available polygon edges, Lambert
quadrilaterals, pairs in a vertex link and the possible embeddings of
the minimal indefinite diagram. The counts all use the same normalization
by the number of two-faces. Its [exact maximum excess](../../results/global_projected_families_20261202/closed_polygon_round/optimum.json)
is \(12/71\).

The [next LP](triangle_core_allocation.py) allocates all seven triangle
types at once, distinguishing the number of ideal corners and the
right-angle data. A triangle with a varying affine factor of rank at
most eight uses one eligible occurrence in the common supply. The others
use one minimal indefinite diagram and its three deletions. A marked pair
in a finite component can be spent only once per occurrence. At a finite
corner of a triangle with \(j\) ideal vertices, exactly \(j\) incident
edges are mixed. Counting those same edges in the allocation ties all
types to the same supply.

The [exact optimum](../../results/global_projected_families_20261202/triangle_allocations/optimum.json)
is again \(12/71\), although two points of the preceding relaxation
have no such allocation. Eliminating the extra variables gives
[two verified Farkas inequalities](../../results/global_projected_families_20261202/triangle_allocations/fiber_farkas.json).
On the old optimizer their slacks are \(-1\) and zero. On the old
positive-size witness the first slack is positive and the second is
\(-1\). Each inequality thus excludes a point that satisfies the other.

A second exact assignment on the enlarged LP has incidence excess **0.1330291287**, $2/f_2$ approximately **0.00000924619**, and **0.00924619** physical mixed edges per two-face. Every equality and inequality was checked on the full vector. Mixing this point in any positive proportion with the optimizer preserves positive size and mixed-edge mass. As that proportion tends to zero, the excess approaches **12/71**. Thus even the supremum over these strictly positive data remains **12/71**. [Rational witness and original-row check](../../results/global_positive_size_20261202/triangle_allocations/joint_support/result.json)

There is a simple diagnostic on the all-finite part of either model. Write $D$ for twice the triangle fraction plus the quadrilateral fraction minus the total excess sides above five, per two-face. The number of corners per two-face is $5-D$. Every finite vertex has $\binom{57}{2}=1596$ corners and a vertex allowance of 364, so the incidence excess there is $D-364(5-D)/1596=(70D-65)/57$. Both optimizing assignments have $D=757/710$. Reaching zero on this part of the relaxation requires $D\leq13/14$. The two optimizers attain the same value of $D$ with different triangle fractions.

The shared quadrilateral constraints couple the finite-eight and coarse corner weights through the same face supports. Seven inequalities on the original coordinates exclude the preceding $12/71$ assignment. The resulting model has an exact positive-size, mixed-edge point with excess $0.132783619$ to nine decimal places. [Registered constraints](../../results/global_projected_families_20261202/shared_quadrilaterals/freeze.json) · [Original-row check](../../results/global_positive_size_20261202/shared_quadrilaterals/joint_support/result.json)

Matching the whole diagram of an edge between a finite acute corner and its finite right neighbor gives four inequalities violated by that point. The closed-face model also follows three specified supporting components around each small polygon. Across spherical host ranks 13 through 57, one exceptional quadrilateral configuration can be charged to a physical finite–ideal edge with multiplicity one. The new model has a rational positive-size point with excess about $0.132661135$. A second point, with zero size coordinate, attains $43020/261199$. Both satisfy all 18,362 equalities and 149,604 scalar inequalities. The exact optimum on the restricted mixed-edge columns is $43020/261199$. [Geometric argument](three_white_components.md) · [Registration and source-point tests](../../results/global_projected_families_20261202/closed_face_transport/freeze.json) · [Positive-size witness](../../results/global_positive_size_20261202/closed_face_transport/joint_support/result.json) · [Column pricing and full primal check](../../results/global_closed_face_columns_pass1_20261202/result.json)

Every corner of a two-face sees the same Coxeter diagram of its containing facets. One cut applies the triangle and quadrilateral payment counts separately to faces on which every component of that diagram has rank at most 39. The preceding $43020/261199$ point violates this cut by $13770/261199$ in units per two-face. A different point still attains that objective. A rational dual certificate for the unrestricted model lowers the earlier upper bound of $12/71$ to approximately $0.1686657834$. [Face-support cut](white_rank_payment.py) · [Full dual certificate and exact replay](../../results/global_white39_outer_upper_native_20261202/result.json)

The next model counts faces, corners and paid corners together by the largest rank of a component of the supporting diagram. One bin contains ranks up to 28. There is a bin for each rank from 29 through 55. A vertex has at most one component of rank above 28, so the contributions of all its other components must fit a single budget across the bins. At cusps this budget counts the choices in each simplex factor of the link. Separate inequalities cover the lower thresholds using all spherical and affine component types. On the same section with 425 available mixed-edge coordinates, the exact maximum falls from $43020/261199$ to $3088980/19119461$. The latter point passes all 18,487 equations and 150,675 scalar inequalities in the unrestricted model. [Histogram and local counting argument](shared_white_face_histogram.py) · [Complete lower-rank inequalities](uniform_white_rank_payment.py) · [Registration](../../results/global_projected_families_20261202/white_rank_faces/freeze.json) · [Exact primal and restricted dual checks](../../results/global_joint_white_columns_pass1_20261202/result.json)

For the full histogram LP the exact primal and dual bounds give
$$
\frac{3088980}{19119461}\ \le\ \max E\ <\ 0.167519017 .
$$
The rational dual gives approximately $0.1675190166760$. The full primal point attaining the lower endpoint has zero size coordinate. A second rational point has $E\simeq0.132496680$, $2/f_2\simeq9.22310\times10^{-6}$ and about $0.00922310$ mixed finite–ideal edges per two-face. Convex combinations with a positive weight on the second point retain positive size and mixed-edge mass and approach the lower endpoint. Both points satisfy the full dimension-57 LP. [Original-coordinate dual replay and lower bound](../../results/global_joint_white_full_upper_native_20261202/result.json) · [Rational positive-size witness](../../results/global_positive_size_20261202/white_rank_faces/seed_support/result.json)

The same dual gives one inequality on the original triangle-allocation model. Its multipliers combine 323 whole-face histogram inequalities, 180 quadrilateral inequalities, one finite-edge inequality and 115 added equations. All 734 auxiliary coordinates cancel exactly. The old $12/71$ optimizer has slack approximately $-0.003635954$ in this row. Adding this single inequality to the original model reproduces the displayed primal and dual bounds. The check uses the original coordinates and exact arithmetic. [Combined inequality, multipliers and original-point slack](../../results/global_projected_families_20261202/white_rank_faces/one_polygon_cut.json)

There is a single target in every dimension for the normalized $D_5$ incidence excess $E$. Write $s_F$ for the number of sides of a two-face, $m=\lfloor(n-1)/2\rfloor$ and $\gamma_n=\lfloor(n-1)^2/4\rfloor/n$. Define
$$
W=\frac1{f_2}\sum_F(s_F-4),\qquad
H=\frac1{f_2}\sum_{v\ \mathrm{ideal}}(G_v-\gamma_n V_v).
$$
Then
$$
E=\frac{5}{2(2m+1)}\bigl(2-mW-(2m+1)H\bigr).
$$

Indeed the finite allowance per corner is $c=\beta_n/\binom n2=(m-2)/(2(2m+1))$ for both parities. Every vertex has $(n-1)V_v/2$ corners, and its allowance exceeds $c$ times that count by $\tfrac52(G_v-\gamma_nV_v)$. The term in parentheses vanishes at every finite vertex. Summing, using $D_5/f_2=1-W$ and $4+W$ corners per two-face, gives the formula. For each actual product-of-simplices cusp link its symmetric unimodal $h$-vector is a nonnegative sum of indicators of centered intervals. On each interval $\min(j,n-1-j)$ has average at least $\gamma_n$. A simplex link therefore contributes zero to $H$ and every nonsimple cusp contributes strictly positively. [Manuscript definitions and incidence inequality](https://github.com/sashakolpakov/CoxeterPolytopes/blob/4bf50d7630336a1908c29257bb24455668eb835b/arxiv/linear_programming_dimension_bounds/main.tex)

At dimension 57 the target is $28W+57H\ge2$. The incidence theorem gives positive excess for an actual polytope, so an independent geometric proof of this inequality would exclude dimension 57. With simplex links alone, the total of $s_F-4$ over faces with at least five sides must exceed the triangle count by at least $f_2/14$ to reach this target. The formula rewrites the existing objective and can be used to assess a family of new cuts.

The cusp correction admits a quantitative bound, which is already covered in the fixed-57 model. In a nonsimple cusp of link size $V$, the centered layers of the $h$-vector give $G-784V/57\ge (14/57)V$, with equality for ranks $1+55$. To see its status in the LP, let $\mu_{T,r}$ count affine factors weighted by $V/f_2$, let $M=\sum(r/56)\mu_{T,r}$, and let $S$ be the mass of rank-56 factors. If $A$ is the aggregate absolute height and $u=1624/57$, then $2H=uM-A$. The existing two-uniform comparison has slack $Z=\sum(r/56)h_r\mu_{T,r}-A$, where $h_r$ is its two-factor absolute height. In these units,
$$
2\bigl(H-(14/57)(M-S)\bigr)
  = Z+\sum_{T,\,r<56}(r/56)(28-h_r)\mu_{T,r}.
$$
For $s=\min(r,56-r)$ the last coefficient uses $28-h_r=2(s-1)(42-s)/(3(57-s))\ge0$. Thus the proposed cusp inequality follows from a retained row, the total rank equality and nonnegative factor masses. [Two-uniform height comparison](cusp_height_support.py)

### Triangle stars and the three-faces they share

Deleting one of a triangle's three sidewalls from its diagram gives the opposite vertex diagram. The finite-endpoint weight proof therefore applies separately at each rank of the common supporting diagram. Count finite right triangle corners once across all ranks. In the $3088980/19119461$ witness the only finite component supplying rank 41 is $D_{57}$, and there are no ideal vertices. None of the eligible marked pairs of that component gives supporting rank 41. The assigned rank-41 triangle count is $82620/19119461$. Ranks 41 through 51 all give violated original-coordinate inequalities. The child also subdivides each rank above 28 into its three possible spherical types $A$, $B$ and $D$. [Endpoint argument](closed_triangle_white_bins.py) · [Registration and exact separation](../../results/global_projected_families_20261202/coupled_triangle_stars/freeze.json)

Three incident edge directions at a finite vertex determine a three-face. Suppose two of its triangular faces meet in an edge $AB$ with both endpoints finite, and let $C,D$ be the opposite vertices. Both $A$ and $B$ already have all three of their neighbors in this three-face. If it had another vertex, removing $C,D$ would disconnect it. Three-connectivity rules this out, so the three-face is a tetrahedron. The argument applies in the closed Klein model and allows $C,D$ to be ideal. Consequently the directions from a finite vertex to finite neighbors split into classes. Two distinct directions are in the same class when they span a triangular two-face. The matrix with ones on the diagonal and a one on each such pair is positive semidefinite, since each class contributes an all-ones block. [Balinski's theorem, p. 432](https://msp.org/pjm/1961/11-2/pjm-v11-n2-p03-p.pdf) · [Multiplicity and mixed-endpoint accounting](tetrahedral_triangle_closure.py)

On the original mixed-edge section with 425 available coordinates the closed-triangle constraints lower the checked maximum from $3088980/19119461$ to $1170/7339$. The latter point satisfies the full LP. Its full-model dual upper bound is approximately $0.167311758604$. The next rank and three-face model excludes this point in two ways. Faces of maximum supporting rank from 20 through 22 lack coarse corner payments, with slack $-44585/1409088$. The compact-triangle bound that follows entire private branches between endpoints gives slack $-1420343837/34021372944$. A new feasible point reaches the same $1170/7339$ with $D_{17}$ replacing $A_{17}$ as a leading component. The six-direction PSD test separates a fractional example satisfying the triple conditions. The point used for pricing satisfies the selected PSD test. [Full dual check](../../results/global_coupled_triangle_upper_native_20261203/result.json) · [Two separations and local PSD test](../../results/global_projected_families_20261202/common_face_stars/freeze.json) · [New feasible point and section optimum](../../results/global_common_face_columns_native_20261203/result.json)

A uniform way to count components at every rank is to mark one of the 55 walls containing a two-face. If the common supporting diagram has $m_h$ components of rank $h$, assign the fraction $h m_h/55$ of this face to rank $h$. The fractions sum to one. Use the same fractions for every corner and for its payments. This couples small, repeated components to their actual faces. Large ranks agree exactly with the maximum-rank counts after multiplication by $h/55$.

The vertex-side computation keeps one symmetric table of distinct component occurrences for each endpoint type. For native types $U,V$ with multiplicities $m_U,m_V$, its entry counts $m_U(m_V-\mathbf1_{U=V})$. Cusp entries have the additional vertex-link factor $V_v$. The partner counts satisfy $\sum_V r_V P_{UV}=(R-r_U)M_U$, where $R=57$ at finite vertices and $R=56$ at cusps and $M_U$ is the corresponding first moment. The same partner table supplies all 55 marked-rank classes. Literal finite forests, three-factor cusps, mixed triangles and half-coupon quadrilaterals check the counting formulas. [Native wall census](marked_support_census.py) · [Partner identities](marked_wall_partners.py) · [Face incidence and local checks](../../results/global_projected_families_20261202/marked_wall_stars/local_lifts.json)

The marked-wall identity itself is dimension-uniform, with $n-2$ in place of 55 and partner ranks $R=n$ or $n-1$. The registered optimization instantiates the supporting diagrams, payment rules and right-corner capacities at $n=57$. Its full LP satisfies $0.1415761795<\max E<0.156487712$. This upper bound is strictly below $1170/7339$, an attained value of its immediate parent. Thus marking the wall and coupling the partner counts provably lowered the full optimum. The new lower endpoint comes from a point with finite–ideal edges and zero size coordinate. A separate exact point has $E\simeq0.141547932$, $2/f_2\simeq1.15479\times10^{-6}$, and approximately $0.00292558$ mixed edges per two-face. Since the new positive-size point satisfies the parent, mixing it with the old parent witness also gives positive-size parent points above the new upper bound. [Full rational bounds](../../results/global_marked_wall_upper_native_20261203/result.json) · [Positive-size point](../../results/global_positive_size_20261202/marked_wall_stars/seed_support/result.json)

The marked-wall dual projects to a single inequality on the preceding face-star coordinates. It combines 19,423 scalar rows and 1,167 equations, eliminating all 20,480 new coordinates. The preceding $1170/7339$ witness has slack approximately $-0.006387545$. The original model plus this one inequality certifies the displayed upper bound. [Exact projected inequality](../../results/global_projected_families_20261202/marked_wall_stars/one_polygon_cut.json)

The same partner tables determine the first and second moments of the vector $m$ of native component counts at a vertex. Each finite vertex contributes $[1;m][1;m]^T/f_2$ and each cusp contributes $V_v[1;m][1;m]^T/f_2$. Their sums must be positive semidefinite. Also, for integral $b,k$, every vertex contributes a nonnegative multiple of $(b^T m-k)(b^T m-k-1)$. Searching the previous rational witness and the auxiliary outer optimum produced 48 distinct scalar inequalities on the existing coordinates. The previous full witness violates 32 of them. For example, with $a,d,e$ counting $\widetilde A_6,\widetilde D_{16},\widetilde E_8$ at a cusp, it gives a weighted sum of approximately $-0.184606426$ to $(1+8a+d-4e)^2$. At finite vertices it gives approximately $-0.000359562$ to the sum of $s(s-1)/f_2$ for $s=m_{D_5}-m_{D_{24}}$. Both signs were checked in rational arithmetic. [Moment construction](component_partner_psd.py) · [Registered inequalities and source slacks](../../results/global_projected_families_20261202/component_partner_psd/freeze.json)

The tightened original-row dual gives $\max E<0.156472672$. All 48 new moment multipliers are zero in this certificate. The improvement from $0.15648771127$ therefore also holds for the preceding marked-wall LP, using its own constraints. The moment rows do independently separate the previous rational assignment. A strict witness for the model with all 48 rows has $E\simeq0.134543502393$, $2/f_2\simeq7.45435\times10^{-6}$ and about $0.00745435$ finite–ideal edges per two-face. It passes all 175,791 scalar inequalities and 19,704 equations. The 26 manuscript feature potentials remain free. [Full-model upper bound](../../results/global_partner_psd_upper_native_20261203/result.json) · [Original-row multipliers](../../results/global_partner_psd_upper_native_20261203/certificate.json) · [Strict primal and exact replay](../../results/global_positive_size_20261202/component_partner_psd/seed_support/result.json)

A second rational assignment attains **exactly the old restricted optimum** $E\simeq0.141576179518567$. All its 2,587 nonzero coordinates belong to the preceding 425-mixed-coordinate section. The parent section's exact dual bounds every point of its strengthened section, so its optimum is unchanged after the 48 cuts. For the **full** dimension-57 incidence LP the verified interval is $0.1415761795<\max E<0.156472672$. The exact optimum of the full LP remains open. [Attaining point and target comparison](../../results/global_partner_joint_support_max_native_20261203/result.json) · [Previous restricted dual bound](../../results/global_marked_wall_columns_native_20261203/result.json) · [Previous section coordinates](../../results/global_marked_wall_columns_native_20261203/maps.json)

The final dual can be used on the earlier face-star LP as a single additional inequality. Summing its signed equation and nonnegative scalar multipliers cancels all 20,480 added coordinates. The old $1170/7339$ point has slack approximately $-0.00589083846$ on the resulting row. The parent with this row gives the same certified upper bound and admits the projected positive-size witness. [Combined inequality and original-coordinate checks](../../results/global_projected_families_20261202/component_partner_psd/one_polygon_cut.json)

### Combining rank partitions, endpoint moments and mixed sides

The next dimension-57 LP retains every preceding constraint and adds 142 scalar inequalities on the same 142,459 coordinates. Its 85 conditional partner inequalities count what remains after removing one component at a vertex. For instance, after a finite $D_{42}$ is marked, a rank-eight partner leaves seven more nodes to account for. Thus the number of rank-eight partners is bounded by the number of partners with ranks other than eight or fifteen. The preceding restricted optimum violates this necessary inequality with slack approximately $-0.0000683896$ per two-face. [Conditional packing proof and tests](conditional_partner_packing.py) · [Original-coordinate prices](../../results/global_face_screen_conditional_partner_packing_20261203_native/prices.json)

There are 19 inequalities requiring the marked ranks and maximum rank at a face to arise from one partition of 55, 18 inequalities using the same integer component statistic at finite and ideal corners, 18 inequalities for its variation across payment and face-size classes, and two matching mixed sides against the common edge-diagram deletions. Each family excludes both the old attaining point and the previous positive-size witness. Altogether the old attaining point violates 89 of the 142 new rows. The old auxiliary optimum lacks the mixed coordinates needed to price the mixed-side test. [Geometric lift](shared_face_rank_constraints.md) · [Retained rows and source counts](../../results/global_projected_families_20261202/common_face_rank_union/freeze.json) · [Full parent retention](../../results/global_projected_families_20261202/common_face_rank_union/registration/result.json)

The full LP dual gives $\max E<0.155636081$, improving the previous certified upper bound by approximately $0.00083659136$. Of the new inequalities, eight conditional partner rows, three face-partition rows, three conditional variance rows and one common-statistic row have positive multipliers. The other 127 new rows can be omitted while preserving this certificate. In the corresponding 55,345-coordinate outer LP, retaining just the two rank-packing families and their derived rows gave an exact optimum of approximately $0.156262257683$. Restoring the full union and its derived rows lowered that outer optimum by approximately $0.000626177602$. Both upper certificates replay on the original coordinates. [Rank-packing pair](../../results/global_face_rank_pair_upper_native_20261203/result.json) · [Full-union upper-bound replay](../../results/global_face_union_upper_native_20261203/result.json) · [Original multipliers](../../results/global_face_union_upper_native_20261203/certificate.json)

We compared all five families individually, all ten pairs and their union on one support of 3,514 coordinates containing the previous attaining point. Conditional partner packing by itself lowered the exact section optimum from $0.141576179519$ to $0.102350418022$. All five together attained the same rational value. Face partitions alone preserved the old section optimum, but adding them to conditional variance lowered $0.140718593886$ to $0.140715417538$. Mixed-side matching alone gave $0.141567563095$ and its combination with conditional variance gave $0.140713879728$. The union's attaining point was checked on every original row, so it also supplies a lower bound for the full LP. These comparisons of maxima hold on the specified support. [Parent, two single families, their pair and the union](../../results/global_face_union_core_combinations_native_20261203/result.json) · [Other single families and all remaining pairs](../../results/global_face_union_pair_comparisons_native_20261203/result.json)

On the larger 12,653-coordinate support used for the preceding model, the old optimum was $0.141576179519$ and the union gives $0.131530897530$, both rounded. The first attempt on this support exhausted its rational solve budget. Replacing homogeneous scalar nonnegativity rows by column lower bounds gave a rational primal and a matching section dual. The full-row replay of the primal supplies the current lower bound. The separate strict point has $2/f_2\simeq1.12258\times10^{-7}$, mixed-edge mass about $0.00455559$ per two-face and $E\simeq0.09112258305$. Convex combinations give positive-size points approaching the larger attained value. [Earlier optimum on this support](../../results/global_partner_joint_support_max_native_20261203/result.json) · [Compact exact solve and full replay](../../results/global_face_union_compact_section_native_20261203/result.json) · [Strict point](../../results/global_positive_size_20261202/common_face_rank_union/seed_support/result.json)

The 15 positive new multipliers also give one weighted inequality on the parent coordinates. Adding that single inequality to the parent reproduces the full-union upper certificate. The old attaining witness satisfies the combined row with slack approximately $+0.00205904237$, even though it violates 89 individual new inequalities. Thus the compressed certificate preserves this upper bound while retaining a point that the full system excludes. [Combined row and exact replay](../../results/global_projected_families_20261202/common_face_rank_union/one_polygon_cut.json)

## Earlier full moment models

The frozen **level-7 edge compatibility model** has 97,515 moment variables,
29,259 equalities, 5,322 PSD blocks and 387,685 scalar inequalities. Its
[primal and normalized Farkas dual](../../results/global_edge_closure_current/result.json)
are preserved in [byte-verified archives](../../results/global_edge_closure_current/archive_roundtrip.json).
All 26 manuscript feature coefficients, including contextual and cross-component
terms, remain free in the dual. There are no selected lists of vertex forests or
marked face diagrams.

The occupation measures retain complete supporting-component populations,
attachment profiles and shared inverse-Gram responses. Every triangle or
quadrilateral uses the same supporting walls at all its corners. Common edge
populations link face sides to their two endpoints. Complete rooted spherical
schemas tie these attachments to edge diagrams, while classified complete cusps
supply the ideal vertex data. Sparse moment and polynomial-ideal closure use a
consistent registry for each measure. Unbounded A/B/D ranks and labels remain
symbolic within the proved envelopes.

The model retains every level-5 constraint. Its
[exact comparison](../../results/global_edge_closure_current/strict_strengthening_audit.json)
finds 465 violated equations involving only the previous witness's moments, so
that witness has no extension. The
[local lift checks](../../results/global_edge_schema_lifts02/result.json) cover
nonzero attachment responses and an ideal quadrilateral. These checks establish
neither global feasibility nor geometric nonexistence.

This export treats dimension 57, using the completed n >= 58 theorem as an
anchor. The general formulation can instead represent a dimension band or an
unbounded parity tail. Changing that scope requires a corresponding uniform
instantiation check; it is not an ordinary fixed-scope constraint extension.

**Level-7 feasibility remains undecided.** The
[26 November diagnosis](../../results/global_solver_diagnosis_completion_20261126.json)
separates a native restart problem from genuine degeneracy of the certificate
cone. Neither has been resolved by adding or dropping geometric constraints.

SDPA updates both primal and dual variables. Its current input maximizes a common
margin `alpha` subject to `F_b(x) - alpha I >= 0` and `alpha <= 1`. This auxiliary
problem has strict primal starting points even when the original `alpha = 0`
problem is infeasible. A native `pFEAS` label therefore does not decide the
original problem.

The [matched restart test](../../results/global_sdpa_restart_tolerance_matched02/result.json)
used exactly the old input and initial arrays, changing only `epsilonDash` from
`1e-10` to `1e-8`. The old run stopped after two iterations; the matched run
completed its 16-iteration budget without the short-step error. The
[source audit](../../results/global_sdpa_restart_mechanism_20261126.json)
identifies inconsistent initialization and update thresholds for a tiny residual
ratio, followed by the centering guard. Exact acceptance tolerances were unchanged.
The new branch comprises 16 + 16 + 16 iterations, with saved margin about
`-0.000824115`. Its [recomputed diagnostics](../../results/global_sdpa_tolerance_diagnostics02/result.json)
give an ordinary dual adjoint residual of `4.03e-8` and an original, unshifted
prepared-cone minimum of `-0.000823461`. It is not a feasible point. This diagnostic
did not repeat the earlier check of all 29,259 original equalities.

The [exact scalar-row minor](../../results/global_conic_rank02/result.json)
has full column rank 61,788, so ordinary linear redundancy in that coefficient
map does not explain the stop. Nevertheless, exact coefficient checks prove
forced zero rows in the certificate cone. Five facial-reduction rounds verify
274 coordinate directions and remove 767 dual coordinates. The
[separate replay](../../results/global_dual_face_replay01/result.json) checks every
facial implication over the rational source model and every reduced numerical
coefficient. It preserves certificate feasibility; it does not assert that the
minimal face has been found or that the reduced cone has a strict feasible point.

Independent backends were run on the same frozen model:

| Backend and problem | Native result | Verified conclusion |
| --- | --- | --- |
| [SCS, common-margin auxiliary](../../results/global_scs_auxiliary01/result.json) | Inaccurate solution at time limit, 1,075 iterations | Affine residual `0.242`; candidate rejected |
| [Clarabel/QDLDL, unreduced certificate search](../../results/global_clarabel_certificate01/result.json) | `MaxTime`, 8 iterations | No decision |
| [Clarabel/Faer, exactly reduced certificate search](../../results/global_clarabel_reduced_faer01/result.json) | `PrimalInfeasible`, 33 iterations | Numerical classification remains uncertified |

The last row concerns the normalized certificate problem
`A^T y = 0, b^T y = -1, y in K*`, for an original problem `Ax + s = b, s in K`.
A feasible certificate would exclude the original problem. Infeasibility of the
certificate search is a different statement. The returned ray gives a candidate
for a compressed primal problem; its [exact rounding attempts](../../results/global_clarabel_certificate_ray_check01/result.json)
and [scalar polishing attempts](../../results/global_clarabel_certificate_ray_polish02/result.json)
did not produce an exact point. This does not disprove the numerical infeasibility
classification. `PrimalInfeasible` and `NumericalError` are separate native statuses.
Even an exact compressed point
would require a separate lift and check before establishing feasibility of the
full original SDP. No exact feasibility or infeasibility decision, cutoff, or
geometric bound follows from these numerical statuses.

The [earlier original-model check](../../results/global_edge_closure_terminal_check04/result.json)
and [array diagnostic](../../results/global_edge_closure_iterate_diagnostics04/result.json)
remain historical evidence: all 29,259 original equalities held for that older
candidate, but its cones and proposed Farkas completion failed.

The [earlier representation audit](../../results/global_edge_closure_representation_audit01/result.json)
motivated the replacement pipeline. Its old large numerical representations have
been removed; compact execution records remain historical evidence.

## Rational certificate reduction and the saved ray

The [rational reduction record](../../results/global_rational_certificate_completion_20261126.json)
adds an exact reduction of the certificate equalities, after the proved dual-face
reduction. It uses actual symmetric-matrix entries and the trace factor two;
there are no svec square roots in the exact arithmetic. Clearing denominators
and removing integer content gives primitive integer equations.

The [separate replay](../../results/global_rational_certificate_replay01/result.json)
checks all source equalities and the complete reconstruction map:

| Quantity | Before | After |
| --- | ---: | ---: |
| Nonzero certificate equalities | 61,514 | 1 |
| Certificate variables | 361,652 | 300,139 |
| Largest denominator, in bits | 205 | 203 in the reconstruction map |

The remaining normalization has nine terms, including its constant. All scalar
and PSD cones are retained through the exact map. The largest primitive integer
coefficient has 261 bits. Selecting scalar columns that occur in only one
original equation prevents substitution into other equations and bounds map
size by the source coefficient count. The earlier cascading attempt hit its
[15-million-term guard](../../results/global_rational_certificate_prepare01/result.json);
it is retained as an unsuccessful preparation record and authorizes no solve.

The [balanced export](../../results/global_rational_certificate_ready01/result.json)
uses the exact positive unit `62,500,000` for the free variables and the entire
homogeneous cone. Dividing the normalization by `125,000,000,000` gives right
side `-1` and maximum absolute coefficient `1`. All homogeneous cone coefficients
remain unchanged. This is a change of units, with an exact inverse, and preserves
certificate feasibility. Its [Clarabel rerun](../../results/global_balanced_clarabel01/result.json)
ended with `NumericalError` at iteration 45; it obtained no exact decision.

The [saved-ray diagnosis](../../results/global_clarabel_exact_ray_diagnosis01/result.json)
evaluates the binary64 values as exact rationals, before decimal-grid rounding.
The derived compressed point has 2,726 negative scalar rows. Its triangle-cover
value is about `-1.5695e-10`; the worst scalar value is about `-7.1896e-9`, or
7.44% of that row's absolute term sum. Thus the saved ray needs refinement or
structured reconstruction. Its exact interpretation already violates necessary
scalar conditions, while the truth of Clarabel's infeasibility classification
remains undecided. Finer decimal grids of the same binary64 output do not add
solver precision.

For reconstruction, [Dostert–de Laat–Moustrou, Section 3](https://optimization-online.org/wp-content/uploads/2020/01/7553.pdf)
combine exact affine projection with kernel recognition, including quadratic
fields. The rational constraint parametrization remains valid over real number
fields. No field has been identified from this saved ray, and no number-field
certificate has yet been computed. Candidate kernel relations may guide rounding;
they require a separate proof before becoming constraints on every feasible point.

## Explicit dual and field reconstruction

The [completed retry record](../../results/global_dual_field_completion_20261126.json)
records the next actual runs and exact reconstruction attempts. Denote the
balanced certificate search by `C`. Its explicit normalized dual has an exact
[61,513-coordinate parametrization](../../results/global_balanced_dual_prepare01/result.json),
whose [separate replay](../../results/global_balanced_dual_replay01/result.json)
checks every source coefficient and cone. The
[algebraic proof](../../notes/lp/global_formulation.md#dual-certificate-after-exact-equality-reduction)
shows that cone membership in this parametrization gives a normalized dual
certificate proving `C` infeasible. It does not assert full original-primal
feasibility. The original certificate side remains available as well.

| Actual Clarabel/Faer run | Native result | Exact decision |
| --- | --- | --- |
| [Balanced `C`](../../results/global_balanced_clarabel01/result.json), 300,139 variables | `NumericalError`, iteration 45 | None |
| [Explicit dual](../../results/global_explicit_dual_clarabel01/result.json), 61,513 variables | `InsufficientProgress`, iteration 41 | None |
| [Cone-rescaled explicit dual](../../results/global_cone_balanced_dual_clarabel01/result.json), full PSD blocks | `NumericalError`, iteration 54 | None |

All three used binary64. The requested feasibility tolerance was `1e-11` and
the requested infeasibility tolerance was `1e-12`; the native residuals and
returned-array diagnostics remain separate. These runs do not confirm the
earlier numerical `PrimalInfeasible` classification.

The [unit audit](../../results/global_primal_dual_units01/result.json) found
moderate column maxima but whole rows as small as `1.4e-15`. The
[current cone-unit export](../../results/global_dual_cone_units02/result.json)
uses positive dyadic scalar units and PSD diagonal congruences. Four rounds
bring every nonzero scalar or PSD matrix-row envelope, measured in the solver's
symmetric-entry units, into `[0.5,2]`, with
maximum coefficient `2`. All numerical entries have checked inverses and no
coefficient was discarded. This is a coefficient-scale test, not an eigenvalue
bound or a proof of strict feasibility. The final native configuration disabled
chordal decomposition and retained full PSD blocks. It made further progress
before stopping; the simultaneous configuration changes do not isolate a single
cause of the numerical failure.

Exact reconstruction was actually attempted on both sides, over `Q`,
`Q(sqrt(2))`, `Q(sqrt(3))` and `Q(sqrt(5))`. It included literal binary64 dyadics,
exact rational and quadratic unpacking, common grids, LLL kernel proposals and
exact affine projection. Shared grids avoid unrelated rational denominators.
The FLINT arithmetic uses the positive square-root embedding and exact LDL;
its [fixtures](../../results/global_dual_field_checks03/result.json) reconstruct
a nonrational rank-one matrix and reject an indefinite one. A
[separate fixture](../../results/global_source_field_checks02/result.json)
checks nonrational Farkas identities, positive normalization and inverse units.
These fixtures are not certificates for the research model.

The [certificate-side attempts](../../results/global_source_field_attempt01/result.json)
reject all 13 candidates at `finite_vertices_nonnegative_guard_a1`, with value
about `-0.0015467`. The
[explicit-dual attempts](../../results/global_dual_field_attempt01/result.json)
also reject all 12 candidates. The literal dyadic point has triangle-cover value
about `-0.0201117`; stricter kernel projection gives about `-0.0127193`.
Candidate algebraic kernels were detected, but none produced a globally feasible
point. Failed reconstruction does not prove infeasibility in the tested fields,
nor exclude other fields. No full-problem field certificate passed, so no full
candidate-certificate replay or new geometric bound is claimed.

The [local cleanup receipt](../../results/global_dual_field_local_cleanup_20261126.json)
removes only the unused numerical cache of the first, superseded congruence
export. Its execution record, exact unit description and source version remain.
Current exact dual inputs, solver arrays and reconstruction evidence are retained.

## SDPA-GMP at 256 bits

The [GMP completion record](../../results/global_gmp_completion_20261126.json)
records two full-model attempts at 256-bit arithmetic. Both reached their
780-second native batch limit, with no completed iteration reported and no
solution arrays returned. The original SDP and both certificate searches remain
undecided. No new GMP field reconstruction or geometric bound is claimed.

The [input export](../../results/global_gmp_dual_prepare01/result.json) uses
100-significant-digit decimals from rational actual matrix entries, with the
checked dyadic cone units. Its
[separate replay](../../results/global_gmp_dual_replay01/result.json) checks all
5,231,866 coefficients and the exact trace objective. The relative decimal-input
error bound is `1e-98`; native arithmetic uses 256 bits, about 77 decimal digits.
The full feasible set is retained. The
[trace-objective argument](../../notes/lp/global_formulation.md#trace-objective-for-the-multiprecision-run)
explains its strictly positive dual point and the distinction from a Farkas ray.
The [input-precision fixture](../../results/global_gmp_input_checks02/result.json)
recovers a `1e-40` perturbation that binary64 cannot resolve. Printed decimal
places, arithmetic precision and stopping tolerances are recorded separately.

The [stock solver attempt](../../results/global_gmp_dual256_01/result.json)
spent its batch in symbolic graph construction. A
[private build](../../results/global_gmp_graph_build01/result.json) replaces
repeated multiset merges by marked unions of the same block-support cliques.
Compiled old/new/independent graph checks passed 300 cases, and all 93 other
numerical source files matched their upstream hashes. The installed solver was
untouched. SDPA-GMP and its pinned source-subset archive are external toolchain
inputs retained in the local installation; their source URL, commit and hashes
are recorded in the build receipt. The repository does not bundle that solver
executable. The [private solver attempt](../../results/global_gmp_graph_dual256_01/result.json)
passed graph construction, selected sparse computation and reached actual GMP
Schur assembly and Cholesky factorization. It timed out during the first Newton
step. This is a time-limited run, not an infeasibility classification or a
numerical-error termination. The objective and backend setup differ from the
earlier Clarabel runs, so these runs do not isolate the effect of precision.

The [structural diagnosis](../../results/global_gmp_schur_cost01/result.json)
counts 627,025,775 cached variable pairs. Five integer arrays per pair require
12,540,515,500 bytes of payload before matrix values and other structures.
This is an integer-cache count, not a measurement of total RSS or Cholesky fill.
The private run's monitored process-tree RSS peaked at 5,078,368,256 bytes;
the macOS sampler reported a separate footprint peak of `19.4G`. These memory
metrics are retained separately. No pair-cache redesign has been implemented.

The [checkpoint regression](../../results/global_gmp_checkpoint_checks02/result.json)
checks actual one-iteration output and a native warm restart at 256 bits. Initial
files contain only the three unlabeled brace arrays; report headers are removed.
A [one-iteration longer-batch plan](../../results/global_gmp_longer_plan01/result.json)
was prepared before the subsequent
[explicit user authorization](../../results/global_gmp_hour_authorization_20261126.json).
The [first authorized hour batch](../../results/global_gmp_hour_checkpoint01/result.json)
reached its 3,300-second native time limit during the first Newton step, without
a completed iteration, terminal phase or solution arrays. Its
[monitor](../../results/global_gmp_hour_checkpoint01_monitor.json) allowed 3,600
seconds overall and measured a peak process-tree RSS of 6,345,277,440 bytes.
Samples near minutes 40 and 54 show GMP arithmetic in sparse Cholesky. No native
numerical error was printed. This scoped override preserves one thread, the
10 GB RSS cap, shared lock and percentage resource gates. Historical 900-second
records retain their actual limits. The
[hour-batch completion record](../../results/global_gmp_hour_completion_20261126.json)
distinguishes the time limit from solver infeasibility or convergence.

The new [continuation fixture](../../results/global_gmp_continuation_checks01/result.json)
passed actual cold and warm native calls, exact rational positive-definiteness
checks and transfer of every printed GMP digit. It tests the restart adapter,
not full-model feasibility. The full run has no saved state to resume; repeating
it unchanged would repeat the first factorization. A larger uninterrupted budget
or faster factorization is needed before this checkpoint strategy can advance.
The direct GMP-vector checker is prepared but has not run on this model because
there is no returned vector. Cone checks and a separate exact replay of all
300,139 adjoint identities remain required for a certificate.

The [archive receipt](../../results/global_gmp_input_archives_20261126.json)
verifies a complete byte round trip of the 667,751,942-byte native input into
its retained `.gz` archive. Restore that file before a fresh-checkout replay or
run. Current exact inputs, all proof receipts and source-bound diagnostics remain
available; byte restoration does not perform a mathematical check.

## Constraint and solver workflow

Follow [CONSTRAINT_WORKFLOW.md](CONSTRAINT_WORKFLOW.md). It specifies the
uniform family argument, parent-constraint retention, source-bound checks,
exact reduction to a fixed point, proof replay, numerical units and mandatory
native launch receipt. Aggregate incidence equations must not be treated as
pointwise identities when multiplying by state coordinates.

The [completed regeneration](../../results/global_edge_closure_regenerated01/result.json)
exactly matches the frozen scientific input. The
[fixed-point preparation](../../results/global_edge_closure_presolve06/result.json)
has 61,787 variables and 289,596 cones. Its
[post-reduction audit](../../results/global_edge_closure_presolve06/fixed_point_audit.json)
reports zero remaining recognized reductions. Each face-propagation round and
every deleted or compressed source cone has an exact reconstruction proof.
The [complete-chain replay](../../results/global_edge_closure_replay02/result.json)
passed. The [scaled export](../../results/global_edge_closure_ready03/result.json)
has a matching [launch receipt](../../results/global_edge_closure_ready03/solver_ready.json)
and a clean audit after conditioning. Scaling checks both coordinate inverses
and every affine matrix entry. It uses sparse elimination and preserves shared
population coordinates when a response-coordinate pivot is available.

The production path consists of these separate serial jobs:

1. `scripts/regenerate_global_constraints_20261125.py`
2. `scripts/prepare_conic_model_20261125.py`, repeated using `--previous` until
   the recorded fixed-point audit passes
3. `scripts/verify_conic_reduction_chain_20261125.py`
4. `scripts/export_ready_global_sdp_20261125.py`
5. `scripts/run_sdpa_checkpoint_20261125.py`, with explicit native input,
   checked initialization and matching `--preflight`
6. `scripts/recover_sdpa_checkpoint_20261125.py`, with the new prepared source,
   native checkpoint and frozen original input explicitly supplied

For the explicit certificate search, encode the same native input with
`scripts/compare_conic_solvers_20261126.py encode`. Then run
`scripts/prepare_dual_face_model_20261126.py prepare` on the exact prepared model,
followed by a separate `verify` invocation. Production certificate solves through
`scripts/compare_conic_solvers_20261126.py solve --mode certificate` require both
`--dual-face-model` and `--dual-face-replay`. Missing proofs block launch; the
explicit `--unreduced-certificate-diagnostic` exception is for comparison only.
The [encoding and gate checks](../../results/global_conic_backend_production_gate_checks03/result.json)
cover signs, both PSD triangle orders, off-diagonal trace multiplicity, known
feasible and infeasible fixtures, and rejection of missing facial proofs.

Continue the explicit certificate path with
`scripts/reduce_certificate_rational_20261126.py prepare` and a separate `verify`,
then `scripts/balance_rational_certificate_20261126.py export`. Each export binds
the prior proof replay and checks its source and artifact hashes. These steps
change the representation of the certificate problem; they add no geometric
restriction and do not alter the frozen necessary-data model.

Every scientific command runs under the shared lock and the monitored runner in
[AGENTS.md](../../AGENTS.md), with fresh output and ledger names. For example:

```sh
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py --parent-lock \
  --ledger results/research_prepare_pass1_monitor.json -- \
  scripts/prepare_conic_model_20261125.py \
  --original results/global_edge_closure_current/necessary_primal.exact.json \
  --output results/research_prepare_pass1
```

Restore the frozen JSON from its retained `.gz` archive if needed. A completed
pass can still be `NOT_SOLVER_READY`; repeat it until no recognized reductions
remain. Neither a timeout nor a strictly feasible auxiliary starting point
substitutes for this test. Original candidates must pass every original equation
and cone. Certificates require exact identities, PSD witnesses and the verified
reduction chain. The gate does not promise a well-conditioned Schur system or
that all possible cone faces have been found.

The old exploratory solve wrappers are retired. Their mathematical helpers
remain where current reduction or recovery needs them. Sign, cone-order,
full-precision output and restart checks use explicitly marked tiny fixtures.

## Retained exact obstruction to weaker formulations

The full **level-5 SDP is exactly feasible**. Its
[rational point](../../results/global_shared_cusp_scalar_circuits01/original_feasible_point.exact.json)
satisfies all 9,388 original equalities, 3,643 PSD blocks and 134,833 scalar
inequalities. An [independent integer Bareiss check](../../results/global_shared_cusp_independent/result.json)
also verifies the certificate ruling out its normalized Farkas certificate dual,
including all 193,440 adjoint equations. This witness proves that the weaker
relaxation cannot exclude dimension 57; it asserts no geometric realization.
These accepted research inputs and certificates remain intact.

## Cleanup and restoration

The [25 November cleanup record](../../results/repository_search_cleanup_20261125/README.md)
lists the removed obsolete searches, notes and numerical payloads. Superseded
tracked payloads restore from the pushed tag `pre-search-cleanup-20261125` at
`70b23827`. Untracked obsolete generated searches were deliberately deleted;
the tag does not back them up. Compact historical status and source records are
preserved with their original scope. Current scientific inputs, exact witnesses,
certificates and proof-chain evidence take priority over disposable numerical
caches.

The [archive receipt](../../results/global_constraint_pipeline_archive_20261126.json)
binds every reduction proof, the final exact models/maps, numerical input,
initialization and all three new native checkpoints by complete byte round trips.
Large raw files are ignored local working copies. Restore their `.gz` archives
before a replay or continuation in a fresh checkout; the regenerated input's
[restoration note](../../results/global_edge_closure_regenerated01/README.md)
uses the already-retained frozen archive. Intermediate compiled models are
reconstructed from the original and reduction proofs, so their obsolete raw
copies are not required for a fresh replay. Restoring bytes does not rerun any
mathematical verification.

The [completion record](../../results/global_constraint_pipeline_completion_20261126.json)
collects the verified preparation, terminal solver status and cleanup receipts.
The [later diagnosis record](../../results/global_solver_diagnosis_completion_20261126.json)
adds the matched restart, exact dual-face replay and alternative solver results.
Its [archive receipt](../../results/global_solver_diagnosis_archives_20261126.json)
preserves both new native checkpoints by complete byte round trips. The sparse
encoding, dual embedding and returned alternative-solver arrays are retained
inputs for the current replay and candidate checks.
