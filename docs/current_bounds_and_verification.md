# Current bounds and verification

Updated 27 December 2026. The repository has four prepared submission
manuscripts within its existing three paper families.
The table lists the internally reviewed bounds. The [working LP manuscript](../arxiv/linear_programming_dimension_bounds/main.pdf#page=4)
gives the sharp finite-volume bound of 21. Its geometric reductions and
use of the pinned arithmetic inputs await independent author review.

## Dimension bounds

| Class | Largest published example | Prior bound | Repository ceiling |
|---|---:|---:|---:|
| General Coxeter, finite volume | 21 | 995 (Prokhorov/Khovanskii), 81 ([Guo–Zheng preprint](https://arxiv.org/abs/2611.01795)) | **57** |
| General compact Coxeter | 8 | 29, Vinberg | **17** |
| Compact arithmetic Coxeter | 8 | 29, Vinberg | **15** |
| Noncompact arithmetic Coxeter | 21 | 21, Esselmann | **21**, published and sharp |
| Arithmetic Coxeter, compact or noncompact | 21 | 29 overall | **21**, sharp overall |
| Right-angled, finite volume, all vertex types | 8 | 12, Dufour | **8**, internally sharp |
| Right-angled, entirely ideal | 4 | 6, Kolpakov | **4**, internally sharp |
| Right-angled, compact | 4 | 4, published and sharp | **4**, unchanged |

The general finite-volume, general compact and right-angled arguments assume
no arithmeticity. Arithmetic reflection lattices automatically have the
quadratic-form model; “first type” adds no restriction to these arithmetic rows.
Compact and noncompact arithmetic cases have different proofs. Exact published
scopes and references are in the [assumption register](manuscript_assumptions.md).

### Compact sharpness investigation

The working argument excludes a compact Coxeter ten-polytope of arbitrary
facet count. For every interior centre the greatest vertex distance \(R\)
satisfies \(\tanh^2 R\ge19/20\). Applying this at the centre of a smallest
enclosing ball gives \(\cosh\Delta\ge219/10\) for the chamber diameter.
Each hypothetical chamber therefore admits an interior centre near a
diameter endpoint with \(E=\tanh^2 R>9979/10000\). For this centre and
one fixed farthest vertex the 30 geometric cases force \(E\ge1\), while
finite distance gives \(E<1\). In scaled coordinates the original LP
rows sum exactly to \(0\ge1\). Independent author review of the inherited
rank and radius estimates and their implementations remains open.
[Geometric proof and scope of review](../research/global_formulation/compact_ten_height_review.md) · [Exact scaled certificate](../results/compact_distance_20261223/n10/height1lp/scaled.json)

The descent argument places a least counterexample above dimension eight
in dimension nine or ten. Excluding dimension nine would therefore
complete this approach to sharpness at eight. Constructing a compact
nine-polytope would instead give a lower bound of nine. Sharpness at nine
would require a separate exclusion of all higher dimensions.
[Descent argument](../research/global_formulation/compact_projection.md#scope)

#### Compact dimension nine

**Open as of 27 December.** The [coverage ledger](../results/compact_nine_coverage_ledger_20261226.json)
records 29 of 31 types at a selected farthest vertex under the inherited
assumptions. The [order-four audit](../results/compact_nine_prism_results_20261227.json)
completes one branch within \(D_9\). The [remaining geometry](../research/global_formulation/compact_nine_prism_results.md)
still allows two pure disjoint openings at \(D_9\) and a separate
\(E_8+A_1\) case. The geometry and its implementation await independent
author review. The reviewed ceilings above are unchanged.

For the selected diameter \(\Delta\), put \(D=1-E=\operatorname{sech}^2\Delta\).
The [two-endpoint argument](../research/global_formulation/compact_circuit_pair_results.md)
requires \(0<D<2/375\). The following checks concern the same registered
model, `pureOpenings1sdp`, at different levels of constraint.

| Test | Verified outcome |
|---|---|
| [Linear maximum](../results/compact_distance_20261223/n9/pureOpenings1sdp/linear1/result.json) | Exact optimum \(D=2/375\) for the equations, scalar constraints and matrix diagonals. |
| [Strict interval](../results/compact_distance_20261223/n9/pureOpenings1sdp/linearInterval1/result.json) | Interpolating two rational assignments and setting \(t=1/D\) gives every strict value at unit \(D_9\) mass. Both radius matrices also pass. |
| [Full SDP at the saved numerical point](../results/compact_distance_20261223/n9/pureOpenings1sdp/literal1/result.json) | All equations pass. The point violates 34 scalar inequalities and 127 matrix conditions. Feasibility remains undecided. |

The [interpolation proof](../research/global_formulation/compact_nine_pure_results.md#the-entire-strict-interval)
explains why the linear test cannot establish the desired contradiction.
The assignments provide no geometric realization. See the
[proof map and open tasks](../research/global_formulation/README.md#repeating-the-energy-one-argument-in-dimension-nine)
before using any of the earlier model results below.

#### Earlier compact investigations

The following research history includes local paths for earlier models
and logs. Some of these files are absent from Git. See the
[December reproduction guide](../repro/lp_dimension_bounds/README.md#scope-of-the-december-research-files)
for the published dimension-nine and dimension-ten inputs.

At a vertex farthest from the diameter line, at most three isolated edges can close on walls perpendicular to their respective edges. All nine edges at either selected diameter endpoint have uniform length bounds. For a transverse maximum of type \(D_6+3A_1\), the six core edges and the three singleton edges give inequalities for the same vector. Comparing the Gram products of their actual closing walls gives \(\sinh^2 R<302\), where \(R\) is the distance to the diameter line. The corresponding comparisons for \(B_6+3A_1\) and \(E_6+3A_1\) give \(\sinh^2 R<90\). These results apply for every labelling and facet count. [Four-edge theorem](../research/global_formulation/compact_at_most_three_pure_axes.md) · [Endpoint length bounds](../research/global_formulation/compact_both_endpoint_length_bounds.md) · [Joint closing-wall argument](../research/global_formulation/compact_d6_singleton_cycle_coupling.md) · [Certificate at 302](../results/compact_d6_singleton_cycle_boundary_20261226.json) · [Other rank-six links](../results/compact_close_line_rank_six_types_20261226.json)

The dimension-nine edge comparison requires the half-edge time \(w=\tanh(L/2)\) and the diameter projection \(x\) onto that edge to satisfy \(0\le w\le x\) on each occurrence. On the second \(D_9\) edge of the most recent feasible predecessor, the recorded edge times force \(\mathbb E[w^2]>0.5988\), whereas the angular moments give \(\mathbb E[x^2]<0.5939\). These data cannot be realized together for any transverse radius, wall numbering, or joint distribution. Across 50 archived assignments with 15 distinct sets of endpoint moments, all violate at least one of the new edge constraints. The new fixed-nine model retains all parent constraints and all 26 feature potentials. It has 17,249 equations and 237,256 cones. Dimension nine remains open. [Geometric lift and rational inequality](../research/global_formulation/compact_edge_axial_rows.md) · [Original-coordinate prices](../results/compact_edge_axial_rows_20261226.json) · [Archive comparison](../results/compact_edge_archive_prices_20261226.json) · [Registration](../results/compact_distance_20261223/n9/edgeDominance1sdp/registration/result.json)

An independent comparison isolates a finite opening where the second wall closes only its own edge. The allowed Coxeter labels force \(w\ge0.7726334\) there. The saved conditional mean of \(x\) is less than \(0.772406\). Changing every edge time while keeping this positive event mass and its mean facet heights still cannot produce a chamber. The earlier small-radius and interval-supported points certify feasibility only for their respective frozen inputs. [Opening proof](../research/global_formulation/compact_d9_finite_unshared_axis.md) · [Exact conditional price](../results/compact_d9_finite_unshared_axis_20261226.json) · [Exact predecessor replay](../results/compact_interval_endpoint_primal_20261226.json)

Two of the registered edge inequalities together separate the entire convex hull of the 50 saved assignments. Their rational combination uses a cubic square on the second \(D_9\) edge and a positive-part comparison on an \(E_8\) edge. A separate restriction applies directly to chambers. If the second \(D_9\) edge has a finite bond of order \(m\ge71\), its fork attachment is impossible and its long-tip attachment requires \(x-w>1/50\). This follows by testing the diameter against points above every point of the seven-dimensional ridge. The arithmetic check binds the inherited 486-case radius estimate. For \(m\ge900\) the diameter comparison alone suffices. [Exact convex-hull separator](../results/compact_edge_archive_hull_20261226.json) · [Ridge argument](../research/global_formulation/compact_d9_second_bond_gap.md) · [Rational cutoff check](../results/compact_d9_second_bond_gap_20261226.json)

The interaction also applies to the two ends of the actual diameter. At each end choose its marked pair of disjoint facets, and let \(d_p,d_q\) be the two interfacet distances. The pairs are distinct in all three combinations of \(D_9\) and \(E_8+A_1\). The feet of each common perpendicular are inside the chamber. Comparing feet belonging to different pairs gives \(\tanh d_p\tanh d_q\ge\tfrac12\operatorname{sech}\Delta\). A scalar reoptimization initially used only \(E_8+A_1\) endpoints. Adding 46,891 scalar and Gram inequalities moved its optimizer entirely to \(D_9\), at the same positive deficit. The two-end comparison separates the former point; the latter satisfies it. [Wall-pair theorem and controls](../research/global_formulation/compact_two_dotted_pairs.md) · [Distinctness at marked ends](../research/global_formulation/compact_two_endpoint_pairs_review.md) · [Reoptimized LP](../results/compact_distance_20261223/n9/endpointScalarGram1lp/soplex/original_check.json)

A comparison among the supporting vertices of the smallest enclosing ball gives the uniform bound \(\cosh\Delta>1101/100\) in dimension nine, using the existing unrestricted-center radius and link reductions. Under the opposite assumption the ball needs ten supporting vertices. At one of them the nine directions to the others have a Gram matrix close to that of a regular simplex. Its entries are incompatible with every possible incident \(B_8,D_8\), or \(E_7\) subdiagram. In particular \(\operatorname{sech}^2\Delta<10000/1212201\). This bound still allows positive deficit. [Proof](../research/global_formulation/compact_jung_contact_gap.md) · [Exact arithmetic](../results/compact_jung_contact_gap_20261226.json)

Adding the two-end constraints and the ten-contact inequality to the 17,334-variable scalar LP gives exactly the interval \([0,10000/1212201]\) for the deficit. The maximal point uses only \(E_8+A_1\) endpoints. In the exact dual, the ten-contact row has multiplier \(1/1212201\) and all other multipliers vanish. The midpoint of the two certified extremizers has deficit \(5000/1212201\) and satisfies all 12,374 original equations and 127,256 scalar inequalities. Thus imposing the geometric strict upper inequality still leaves positive deficits in the scalar LP. [Exact maximum](../results/compact_distance_20261223/n9/contactJung1lp/soplex/original_check.json) · [Minimum and strict positive point](../results/compact_distance_20261223/n9/contactJung1lp/strictInterval1/original_check.json) · [Full SDP registration](../results/compact_distance_20261223/n9/contactJung1sdp/registration/result.json)

The product of the two marked interfacet speeds also gives a \(2\times2\) positive semidefinite matrix coupling the \(D_9,D_9\), mixed, and \(E_8+A_1,E_8+A_1\) endpoint cases through their first moments of \(r=\operatorname{sech}\Delta\). The projected SDP obtained by adding its two affine matrix inequalities and the endpoint radius caps to the scalar LP has the same exact closed deficit interval \([0,10000/1212201]\). Both original extremizers satisfy the added constraints. The strict midpoint uses only \(E_8+A_1\) ends and admits the single radius parameter \(r=50\sqrt{2}/1101\) for this matrix. The matrix also passes on all 38 archived points tested with full pair coordinates. All 38 have zero mixed-cell mass. [Matrix and exact projection](../research/global_formulation/compact_type_speed_matrix.md) · [Exact extrema and midpoint checks](../results/compact_type_speed_matrix_20261226.json)

A chamber-wide count gives at most six distinct ultraparallel facet pairs whose distances satisfy \(\tanh^2\ell<r/\sqrt2\). It follows from the fact that choosing one wall in each short pair must always produce a forest. At most nine pairs can satisfy the broader condition \(\tanh^2(\ell/2)<r/4\). The resulting inequalities on the 81 cross-wall slots hold on both tested full-coordinate assignments for every positive scale and every subset of slots. The current geometric input forces two distinct marked pairs and supplies no lower bound of seven in the narrower range. [Counting proof and moment inequalities](../research/global_formulation/compact_dotted_pair_multiplicity.md) · [Exact all-subset checks](../results/compact_dotted_pair_multiplicity_prices_20261226.json)

None of the points on the reported segment between the saved scalar extremizers extends to the full SDP. On component axis 6 of the \(E_8\) link (zero-based numbering), let \(w=\tanh(L/2)\) and let \(l\) be its geometric lower bound. The integral of \((w-l)(3-4w^2)^2/(1+w^2)^2\) is nonnegative for any actual edge distribution. Every moment needed for this integral is fixed by the scalar coordinates, and its exact value is negative at both saved extrema. Linearity rules out the whole segment irrespective of the missing full coordinates. The strict midpoint alone has 469 negative fully determined two-by-two principal determinants. [Moment formula](../research/global_formulation/compact_half_edge_support.md) · [Original Gram tests and separating inequalities](../results/compact_strict_scalar_gram_20261226.json)

After six separating Gram inequalities were imposed together, exact reoptimization found a different assignment entirely on \(E_8+A_1\) attaining the same deficit \(10000/1212201\). The resulting LP has 127,262 scalar cones. A further registered SDP imports every fully supported Gram matrix and every supported two-by-two principal test with one extra coordinate for finite diameter. It has 17,335 variables, 12,374 equations and 132,507 cones before reduction. [Reoptimized original-coordinate primal and dual](../results/compact_distance_20261223/n9/scalarGramDirections1lp/soplex/original_check.json) · [Complete projection and uniform lift](../research/global_formulation/compact_scalar_gram_projection.md) · [Projection inventory and geometric controls](../results/compact_distance_20261223/n9/scalarGramProjection1sdp/local_lifts.json)

This complete projection is exactly feasible. Its rational point has \(D=25162934853309159/9223372036854775808>0\), with about 65.18% of the endpoint mass on \(D_9\) and 34.82% on \(E_8+A_1\). The determinant of the finite-radius block is greater than \(0.0675\). Replaying the saved point checked all 12,374 original equations and all 132,507 cones, including 127,258 scalars, 4,247 zero matrices and 1,002 matrices checked by their exact characteristic polynomials. [Rational point](../results/compact_distance_20261223/n9/scalarGramProjection1sdp/coneDistanceCheck1/original_point.exact.json) · [Exact original-coordinate replay](../results/compact_distance_20261223/n9/scalarGramProjection1sdp/coneDistanceCheck1/result.json)

The point as saved cannot extend to the full model. The three full reciprocal-diameter moment matrices imply \(T\ge N_D^2/D_D+N_E^2/D_E\) when both type deficits are positive. Here \(T\) is the total squared radius-cosine moment and \(N_i,D_i\) are the type mass and its share of the diameter deficit. A rational direction gives exact slack \(-1021551198451409/4398046511104\). Setting \(T=1581\) and keeping every other coordinate fixed restores positivity of the typed reciprocal matrix and preserves all 132,507 projected cones. This calculation excludes the original radius assignment. [Full-model inequality, exact violation and one-coordinate repair](../results/compact_typed_reciprocal_completion_20261226.json)

With the same 17,334 scalar coordinates and \(T=1581\), an exact assignment satisfies all 17,249 full-model equations and 50,901 matrix entries forced to vanish by zero diagonals. The affine equations leave 32,490 free variables after these implications. The saved choice for them violates 1,429 scalar inequalities, so affine consistency alone does not give a full feasible point. [Exact affine completion and original-row checks](../results/compact_scalar_fibre_equations_20261226.json)

Solving for all those free coordinates simultaneously excludes **every** full-SDP completion of the mixed endpoint data, for **every** radius assignment. At a \(D_9\) endpoint where one wall closes edges two and three, let \(M=a_4+a_5\) be the event mass split between Coxeter labels four and five. A measured moment \(Y\) must obey \(Y\ge0.9411254969542809\,a_4+0.9803558594007479\,a_5\), with both coefficients rational as written. Since \(a_5\ge0\), this implies \(Y\ge0.9411254969542809\,M\). The mixed point violates this last inequality. The verified full-coordinate certificate uses exactly two nonnegative terms and one original allocation equality. [Geometry and moment matrices](../research/global_formulation/compact_shared_wall_residuals.md) · [Exact Farkas certificate with the radius free](../results/compact_distance_20261223/n9/contactJung1sdp/fixedScalarFibre1/original_check.json)

Reoptimizing with the same two label masses across all 33 shared-wall residual matrices gives a new exact solution. It has positive squared reciprocal diameter \(D=48616176807772145/18446744073709551616\). Exact substitution after reloading the point verifies all 12,375 equations and 132,575 cones. The mixed edge moments in this assignment also pass two further joint tests. After subtracting the label-four and label-five contributions, rational lower bounds for the five-by-five and six-by-six moment matrices of the three edge lengths are positive semidefinite. [Geometric lift and matrix definitions](../research/global_formulation/compact_shared_wall_projection.md) · [Rational point and original checks](../results/compact_distance_20261223/n9/sharedWallProjection1sdp/angleRepair1/result.json) · [Joint three-edge checks](../results/compact_shared_three_edge_cliques_20261226.json)

The registered `contactJung1sdp` with 237,293 original cones passed the independent reduction replay and solver preflight. SDPA produced a complete 16-iteration checkpoint. Exact recovery from its primal and dual arrays yielded no feasibility decision. The restart reached the 10 GB process-tree limit, and a longer cold run timed out before saving a new checkpoint. A sparse original-feasibility run and a separate minimization of the distance to the product cone both produced candidates rejected in the original coordinates. The reported positive deficit interval applies to the projected problems. [Preflight](../results/compact_distance_20261223/n9/contactJung1sdp/ready1/solver_ready.json) · [Two-sided SDPA recovery](../results/compact_distance_20261223/n9/contactJung1sdp/pairedRecovery1/result.json) · [Restart stop](../results/compact_contact_jung_sdpa_restart_stop_20261226.json) · [Cold-run result](../results/compact_distance_20261223/n9/contactJung1sdp/native3/result.json) · [SCS original-coordinate check](../results/compact_distance_20261223/n9/contactJung1sdp/scsFace1/result.json) · [Cone-distance candidate check](../results/compact_distance_20261223/n9/contactJung1sdp/coneDistanceCheck1/result.json)

The reoptimized point also permits a common split of the measured diameter heights between the two labels. Taking the same conditional mean on both labels violates a prism inequality. A rational nonproportional split satisfies all 98 height and prism halfspaces and the conditional covariance tests on both affected edge partitions. At an \(E_8+A_1\) end the singleton neighbour has the same eight lateral directions. Projecting the lateral edge on axis \(j\) into the opposite singleton wall reaches hyperbolic tangent \(\tanh L_j/\cosh K\), where \(K\) is the singleton length. All 64 ordered comparisons with a lateral neighbour on axis \(i\) pass on the new point. The two vertex links in this argument belong to the same physical edge. [Prism height split](../results/compact_prism_height_split_20261226/result.json) · [Projection proof](../research/global_formulation/compact_e8_adjacent_edge_transport.md) · [Exact two-vertex checks](../results/compact_e8_adjacent_edge_transport_20261226.json)

For a finite second opening at a \(D_9\) diameter end, the whole-ridge and terminal-edge comparisons leave only orders \(m\le86\) at the long tip and \(m\le18\) at a fork leaf. Order six contains an affine subdiagram. These are necessary ranges. The disjoint alternative has \(-n_2\cdot W_2>1+1/26112\). [Finite-order proof](../research/global_formulation/compact_d9_second_order_cutoff.md) · [Exact finite cases](../results/compact_d9_joint_opening_angles_20261226.json) · [Disjoint interval](../results/compact_d9_second_disjoint_gap_20261226.json)

The shared-wall point fails the interval restrictions on pairs of lengths within individual angle classes. In the order-two class for the first and third \(D_9\) edges, divide \((w_1-0.414218)(0.485331-w_1)(2w_3-1)^2\) by \((1+w_1^2)^2(1+w_3^2)^2\), with \(w_i=\tanh(L_i/2)\). The numerator is nonnegative on the allowed edge intervals and the denominator is positive. Its integral from the saved conditional moments equals \(-187886541012941654161327/1152921504606846976000000000000\). The full calculation finds 82 negative matrices on the original angle classes and three further failures after subtracting the shared-wall atoms. Their entries depend only on measured coordinates, so varying the radius and omitted moments cannot remove these contradictions. [Uniform geometric proof](../research/global_formulation/compact_conditional_edge_pair_intervals.md) · [Exact prices for all 392 matrices](../results/compact_conditional_edge_pair_intervals_20261226.json)

There is a separate obstruction on the second edge alone once its wall type is retained. Its five tilted-length moments must split among the two shared labels, the unshared finite attachments and the tilted disjoint walls, with their measured masses. The point passes both ordinary one-dimensional interval matrices on this remaining marginal. A single rational linear functional separates it from every mixture of the allowed finite orders and all values in both disjoint intervals. [Complete support and derivation](../research/global_formulation/compact_d9_tilted_second_support.md) · [Rational separating row](../results/compact_d9_tilted_second_support_20261226.json)

Reoptimization with all 392 interval matrices has an exact rational solution supported entirely on \(E_8+A_1\) endpoints. In this point the 392 matrices vanish and the reciprocal-diameter moment is positive. Exact substitution verifies all 12,375 equations and 132,967 cones. This case survives the 64 comparisons across the singleton edge. Its eight mean lateral speeds and 28 off-diagonal speed products also have an exact simultaneous representation on 37 of the 256 corners of their enclosing box. [Original-coordinate feasibility](../results/compact_distance_20261223/n9/conditionalBox1sdp/pureE8Section1/result.json) · [Adjacent comparisons](../results/compact_pure_e8_adjacent_20261226.json) · [Common eight-speed representation](../results/compact_e8_boolean_speeds_20261226.json)

The same pure endpoint assignment violates a comparison with the spherical link at a neighbouring vertex. Set \(S=\int\tanh^2 L_{A_1}\) on the marked \(E_8+A_1\) endpoints and \(V_i=\int\lVert R_i\rVert^2\) for the transverse part of the wall closing its \(i\)-th lateral edge. Long-tip replacement gives \(V_4\le(110/91)S\) in the stored component numbering. Here \(V_4\) is approximately 0.347 and \(S\) approximately 0.168, a violation greater than 0.14. The short-tip comparison \(V_7\le(11/4)S\) also separates the point. On a \(D_9\) endpoint these three \(E_8\) quantities vanish. [Proof using the replacement links](../research/global_formulation/compact_e8_tip_residual_ratio.md) · [Exact two-type prices](../results/compact_two_type_opening_rows_20261226.json)

The complete directional comparison uses one actual closing wall on each of nine \(D_9\) directions and eight \(E_8\) directions. All eight \(E_8\) comparisons exclude the previous pure endpoint assignment. The model with all 17 comparisons, the three tip bounds and the tilted second-edge spectral constraint is exactly feasible at a different pure \(E_8+A_1\) assignment. Exact replay verifies 12,375 equations and 132,991 cones. Its positive deficit is \(D=2051689652293088395168947646107991/250638062763534649326699263121424384\), approximately 0.0081858662. The identical point passes the 64 neighbouring-edge and five singleton comparisons, and its eight-speed means and cross products admit a joint Boolean-corner distribution. [Common-wall derivation](../research/global_formulation/compact_axis_residual_budget.md) · [Checks on former assignments and genuine eight-dimensional stars](../results/compact_axis_residual_budget_20261226.json) · [Exact feasibility of the current SDP](../results/compact_distance_20261223/n9/axisBudget1sdp/pureE8Fit1/result.json) · [Further tests on the same point](../results/compact_axis_budget_e8_same_point_20261226.json)

The global maximum of \(D\) in the 132,991-cone SDP is **exactly \(10000/1212201\)**. The LP of original and conditioned diagonals and retained separating directions attains this value in the unrestricted, pure \(D_9\), and pure \(E_8+A_1\) sections. Its global dual uses the original Jung diameter row. A second rational pure \(E_8+A_1\) assignment attains the same upper bound in the full SDP. It passes all 12,375 equations and 132,991 cones before and after reloading. The maximizer also passes the 64 adjacent-edge and five singleton comparisons, and its 37 joint speed observations have a common corner distribution. The preceding positive point lies strictly below the ceiling, so feasibility persists under the strict diameter cap as well. The separate 237,293-cone model retains variables outside this projection and has no certified global decision. [Three exact LP optima](../results/compact_distance_20261223/n9/axisBudget1sdp/globalDeficitDiagonals1/summary_global_E8_D9.json) · [Global upper certificate](../results/compact_distance_20261223/n9/axisBudget1sdp/globalDeficitDiagonals1/global/original_check.json) · [Attaining rational SDP point and exact replay](../results/compact_distance_20261223/n9/axisBudget1sdp/pureE8Cap1/result.json) · [Additional comparisons on the maximizer](../results/compact_axis_budget_e8_cap_20261226.json)

Every hypothetical compact Coxeter nine-polytope admits an isometric real
section of a surface nef cone in which actual smooth curves realize all
facet incidences. The mixed Hodge-index matrix admits a positive definite
completion for any finite wall Gram matrix. Adding the requirement that
the nine curves at a vertex all have self-intersection at least \(-64\)
gives an exact 46-row contradiction. Already the known compact Bugaenko
eight-polytope forces a curve with self-intersection at most \(-170\) in
a realization preserving all facet incidences. In dimension nine, unit
facet evaluations also force the surface to have Picard number at least 18.
[Polytope-to-surface construction and rank proof](../research/global_formulation/compact_surface_marked_curve.md) · [Exact surface certificate and control](../results/compact_surface_incidence_farkas_20261226.json)

The construction search also uses specified divisor classes on fixed surfaces.
A rational elliptic surface gives a 70-wall Coxeter chamber with 122 finite
vertices and 720 edges having only one finite endpoint. On a K3 surface with
22 walls, the real hyperplane sections of its nef cone have been tested in
all directions. None yields a compact Coxeter nine-polytope. A quadratic
bound on the nonnegative \(D_9\) endpoint sphere cuts the previous SDP
point. The earlier endpoint-sphere SDP admits an exact rational point on all
182,545 cone constraints, including its six oriented sphere inequalities.
A further feasible assignment represents the endpoint heights by 52
rational points on the required sphere. [Atomic witness and full SDP check](../results/compact_distance_20261223/n9/radialSphere1sdp/sphereSupported1/result.json)
[Construction routes and exact records](../research/global_formulation/README.md#construction-routes-in-dimension-nine)

An independent surface construction gives two finite \(E_8+A_1\) vertices
and an edge between them on one nine-dimensional nef section of a nodal
Coble surface. The full explicit section is compact with 12 facets and
38 vertices. It has a ridge angle strictly between \(\pi/4\) and
\(\pi/3\), and minimal nonfaces of orders six and nine rule out a Coxeter
realization of its face lattice. Allowing the two endpoints to move
independently still excludes a compact Coxeter section with the
specified perpendicular \(E_8\) tree and the same two sets of zero curves.
Every real hyperplane
section on an unnodal Coble surface is excluded as a compact Coxeter
nine-polytope by its vertex links and the right-angled dimension bound.
[Explicit surface and proofs](../research/global_formulation/compact_nine_coble_surfaces.md)

Actual walls from the feasible SDP give a 52-facet Coxeter chamber with
64 finite vertices, including the two marked vertices at the prescribed
separation. Three adjacent vertices in the source \(D_9\) corner prove
that its marked vertex cannot be farthest from any point of hyperbolic
space. Two replacement constructions, for \(D_9\) and \(E_8+A_1\),
realize the marked pair as the unique diameter of the hull of all
their finite vertices. Both contain the entire eight-dimensional
bisector. Compact completion of either requires at least ten
additional mirrors inducing facets on that bisector.
[Distance inequality, constructions and section proof](../research/global_formulation/compact_diameter_farthest_vertex_cone.md)
A further compactness comparison chooses eight actual vertices in the
directions transverse to a diameter. At each of them a nonnegative
combination of incident walls supports the whole chamber. Its evaluations
at the eight vertices and both diameter endpoints are prescribed. The two
36-wall examples fail these equations with their current mirrors. The
dimension-eight control supplies all fourteen upper and lower supporting
wall combinations on Bugaenko's example. Extension of the dimension-nine
SDP point to these data is open.
[Geometric lift and exact control](../research/global_formulation/compact_transverse_extrema.md)
A construction with
larger separation closes all 164 edges of a compact middle section and
cuts its six-vertex escape direction. A different pair of ideal rays
survives the resulting 28,355 walls. Two of its cap reflections already
have a product whose adjoint trace has a nonreal conjugate, excluding
pseudo-arithmetic lattice completions containing them.
[Two-cap trace calculation](../research/global_formulation/compact_nine_midpoint_bridge.md)
The compact 34-facet and 29-facet
trial polytopes each have an exact obstruction to Coxeter realization
of their face lattices. [Shapes, coordinates and obstructions](../research/global_formulation/compact_radial_pair_shapes.md#shapes-obtained-from-the-atoms)

A separate construction search tested direct descent from Conway's
25-dimensional chamber, its Borcherds face in dimension 21, and Vinberg's
nonarithmetic chamber in dimension 18. No compact Coxeter nine-face
occurs in these parents. The Conway calculation does exhibit a
finite-volume Coxeter nine-face with 12 facets, 24 finite vertices and
one cusp. Its full Gram matrix and vertex coordinates are recorded.
[Face census and geometric argument](../research/global_formulation/compact_nine_ambient_faces.md) · [The one-cusped face](../results/conway_nine_a14_a2_20261225.json)

Moving two mirrors after deleting wall 6 and adjoining six walls gives
a seventeen-facet Coxeter chamber in \(\mathbb H^9\). The former cusp
pair meets in a compact Bugaenko seven-polytope and one facet is a
compact Bugaenko eight-polytope. An explicit ideal endpoint satisfies
all seventeen inequalities. On the dimension-nine SDP side, the
existing rational point also satisfies nine additional endpoint-frame
matrix inequalities.
[Chamber coordinates and ideal ray](../results/conway_nine_bugaenko_facet_20261225.json) · [Exact SDP tests](../results/compact_diameter_frame_transport_20261225.json)

A 60-wall extension retains the compact eight-dimensional facet,
has two compact seven-dimensional ridges, and gives finite endpoints
to the normal edges at all 41 facet vertices. It still has an open
set at infinity above the midpoint of two of those vertices.
[New mirrors and compactness witness](../results/conway_nine_bugaenko_oblique_cap_20261225.json)

In dimensions 9 and 10 the earlier [distance LP and SDP](../research/global_formulation/README.md#distance-variables-in-the-compact-lp-and-sdp)
minimize \(\tanh^2 R\) for the farthest vertex from one interior point.
The sorted rank constraints gave \(3/4\) and the [shared face distances](../research/global_formulation/compact_face_distances.md)
gave \(17/20\). Tracking the edge lengths and opposite walls together raises
the exact minimum to \(9/10\) for both relaxations in each dimension.
An explicit rational moment assignment attains that value. Further
[angle inequalities](../research/global_formulation/compact_terminal_distances.md#further-inequalities-at-the-full-energy-cap)
exclude this particular assignment. These relaxations gave lower bounds
below the threshold of one needed to exclude a chamber.
The proposed [reductions by component](../research/global_formulation/compact_small_side.md#coverage-of-triples)
would leave only a connected diagram or a component of rank at least
seven beside a singleton or a dihedral. In the latter cases, the
[dihedral](../research/global_formulation/compact_small_side.md#a-dihedral-with-a-single-partner)
or [singleton](../research/global_formulation/compact_small_side.md#a-singleton-beside-rank-eight-or-nine)
would have one opposite perpendicular to the whole large component.
The [joint models](../research/global_formulation/compact_joint_angles.md)
incorporate these comparisons and conditional angle tables on the
full-rank \(B_n,D_n\) diagrams. The [exact four-way check](../results/compact_distance_20261223/jointbounds/result.json)
still gives \(9/10\), now on \(A_n\). This verifies the optimum
on the original arrays. The proposed geometric reductions await review.
The [replay guide](../research/global_formulation/compact_distance_replay.md)
separates checks of the cone certificates from the geometric inputs.

The [retained-angle extension](../research/global_formulation/compact_distance_replay.md#retained-angles-in-the-fixed-dimensional-programs)
adds a common exclusion for two edge lengths on each full connected
diagram, tests on six-node paths, and restrictions on the wall scale.
In dimension nine both the [LP](../results/compact_distance_20261223/n9/retainedlp/result.json)
and [SDP](../results/compact_distance_20261223/n9/retainedsdp/result.json)
again give \(9/10\). The [LP](../results/compact_distance_20261223/n10/retainedlp/result.json)
and [SDP](../results/compact_distance_20261223/n10/retainedsdp/result.json)
in dimension ten have the same exact minimum. A rational mixture
attains it despite the exclusion of each of its two constituents.
The [supplementary check](../results/compact_distance_20261223/mixtures/result.json)
binds the end-band calculation and tests a further linear inequality.
Together with a nonnegative square, it excludes the convex hull of the
three displayed LP points in each dimension. A
[different mixture](../results/compact_distance_20261223/spread/result.json)
passes the new inequalities at the same energy, even allowing
[variable anchors](../research/global_formulation/README.md#a-solution-that-survives-the-additional-inequalities)
for that rectangle. The compact ceilings remain 17 and 15.

The [simultaneous wall comparisons](../research/global_formulation/compact_walls/linear_program.md)
raise the dimension-ten minimum to **\(19/20\)**. The
[audit](../results/compact_cwscope3_20261223.json) covers all 30
cases, using the proposed radius estimates in [dimension seven](../results/compact_cwscope1_20261223.json)
and [dimension eight](../results/compact_cwscope2_20261223.json).
The strengthened [LP](../results/compact_distance_20261223/n10/wall95lp/result.json)
and [SDP](../results/compact_distance_20261223/n10/wall95sdp/result.json)
each have an exact feasible point and a matching lower certificate.
The [SoPlex check](../results/compact_wall95n10lpsoplex_20261223.json)
also gives a rational optimality certificate for the LP.
[Rescaling by \(\cosh^2 R\)](../results/compact_distance_20261223/n10/wall95lp/scaled.json)
gives \(\cosh^2 R/20-1\ge0\) for every interior centre. This is the
radius estimate used in the final dimension-ten centre selection above.

For a centre near a diameter endpoint, the [common LP](../research/global_formulation/compact_wall_flow.md)
retains the earlier rows and couples the wall data from every edge.
The [nine-dimensional](../results/compact_distance_20261223/n9/flow1lp/soplex/original_check.json)
and [ten-dimensional](../results/compact_distance_20261223/n10/flow1lp/soplex/original_check.json)
exact primal and dual checks match the initial estimates from the
diameter. A [second-moment test](../research/global_formulation/compact_wall_transport.md)
separates these particular solutions. The [two edge inequalities](../research/global_formulation/compact_edge_squares.md)
link the length and height squares. The [dimension-nine](../results/compact_prsqedge1lpn9x1_data_20261223.json)
and [dimension-ten](../results/compact_prsqedge1lpn10x1_data_20261223.json)
rational points still attain the initial estimate after adding the LP
rows. The [dimension-nine SDP](../results/compact_prsqedge1sdpn9x1_data_20261223.json)
and [dimension-ten SDP](../results/compact_prsqedge1sdpn10x1_data_20261223.json)
allow the same energies with a different choice of means. The
[opposite wall estimates](../research/global_formulation/compact_opposite_products.md)
and [joint angle test](../research/global_formulation/compact_contact_spectrum.md)
separate further points. The [dimension-nine](../results/compact_prspspec1sdpn9x2_data_20261223.json)
and [dimension-ten](../results/compact_prspspec1sdpn10x2_data_20261223.json)
original SDP checks still match the starting estimates after a change
of less than \(0.002068\) in the mean wall scales. An exclusion would
require a verified upper bound of zero for the deficit \(1-E\).

The [angle sum on a two-face](../research/global_formulation/compact_polygon_heights.md)
and the [contact bounds](../research/global_formulation/compact_contact_budget.md)
give a further 7,336 and 8,539 scalar rows in dimensions nine
and ten respectively. The [dimension-nine](../results/compact_prpypoly1lpn9x1_data_20261223.json)
and [dimension-ten](../results/compact_prpypoly1lpn10x1_data_20261223.json)
LP assignments match the original lower certificates after changing
each mean half tangent by less than \(9\cdot10^{-9}\).

For the corresponding SDPs a [four-node assignment](../scripts/check_compact_length_variation.py)
and a reduction in off-diagonal covariances restore the same
optima in [dimension nine](../results/compact_prcvpoly1sdpn9x1_data_20261223.json)
and [dimension ten](../results/compact_prcvpoly1sdpn10x1_data_20261223.json).
These rational assignments satisfy the original cones and match
the exact lower bounds. They give no geometric examples.

The [conditional edge LP](../research/global_formulation/compact_wall_consensus.md)
in dimension nine still admits the same [rational optimum](../results/compact_prcscone1lpn9x1_data_20261223.json)
across 3,187 contact classes. The [all-vertex comparison](../research/global_formulation/compact_all_vertices.md)
uses a common height on each polygon. Its [edge and face checks](../results/compact_allv1_data_20261223.json)
and the [alternating corner checks](../results/compact_qalt1_data_20261223.json)
use the known example of dimension eight. Independent geometric review is pending.

The [angular LP](../research/global_formulation/compact_angular_model.md)
in dimension nine has 6,500 variables, 561 equalities and 26,762 scalar
inequalities. Its [rational optimum](../results/compact_distance_20261223/n9/ang1lp/soplex/original_check.json)
is approximately **0.904754**. This is the maximum of the common centre
norm squared with sign reversed, counted once per vertex and divided
by the sum of the squared vertex heights. It would have to vanish
to rule out compact chambers. The [exact regression in dimension eight](../results/compact_angctrl1_data_20261223.json)
checks every corner in the stored example, including the matrix
extension. The [weighted face count](../research/global_formulation/compact_angular_walks.md)
has a [separate verification](../results/compact_dscount1_data_20261223.json).

The [simplex extension](../research/global_formulation/compact_angular_groups.md)
counts edges ending on a common wall together. Its [short inequality](../results/compact_distance_20261223/n9/grp1lp/separation.json)
bounds the old solution's weighted triangle and heavy exchange counts by 48.
The old solution would require about 66.039. After all the simplex and walk
constraints the [verified optimum](../results/compact_distance_20261223/n9/grp1lp/soplex/original_check.json)
is about **0.792906**, still positive. The
[direct angle constraints](../research/global_formulation/compact_angular_perspective.md)
and [distance constraints](../research/global_formulation/compact_angular_length.md)
have [exact controls in dimensions four and eight](../results/compact_arcctrl2_data_20261223.json).

The [infinite tail](../research/global_formulation/README.md#why-only-two-unrestricted-dimensions-remain)
uses the least dimension of a compact counterexample above eight.
At dimension \(n\ge11\), a meeting label at least four would
give a smaller compact Coxeter face still above eight. With
only labels two and three, let \(x\) be the number of quadrilaterals
per vertex, counting each polygon once. The two rows
\(x\le n-1\) and \(8x>n(n-6)+5(n\bmod2)\) have the same
eliminating multipliers \(8,1\) for every \(n\). They contradict
each other at all \(n\ge13\), including 13 by strictness.

For a least counterexample of dimension 11 or 12 only labels two
and three are possible at meeting walls. In that scope the same
[angular LP](../research/global_formulation/README.md#exact-angular-certificates-in-dimensions-eleven-and-twelve)
has exact maximum zero in
[dimension 11](../results/compact_distance_20261223/n11/arc1lp/dense2/result.json)
and [dimension 12](../results/compact_distance_20261223/n12/arc1lp/dense1/result.json).
The shorter checks use integer multiples of original rows. The sums
are nonpositive in every column and strictly negative on the
positive slack. Separate replays cover
[all 7,838 columns](../results/compact_arc1n11slim2_data_20261223.json)
and [all 10,707 columns](../results/compact_arc1n12slim2_data_20261223.json).

The [common angular comparison](../research/global_formulation/compact_angular_uniform.md)
uses the corner charge \((1+e)/5\), with \(e\) the bond
indicator, and edge weight \(1/2\) in both ranks. The
[arithmetic replay](../results/compact_agunif1_data_20261223.json)
covers all 39 and 49 pairs of component count and maximum
rank, respectively, and checks the polynomials in both parities
from dimension thirteen on. These are checks of explicit
inequalities, separate from the original LP replays.

The [same angular weights](../research/global_formulation/compact_angular_tail.md)
extend to every higher dimension after descent. From 13 on
a fork would yield a smaller counterexample by removing
\(D_4\). For the paths the [first calculation](../results/compact_agtail1_data_20261223.json)
covered every largest rank from ambient dimension 17 through 31.
It also handled all but eight largest ranks in dimensions 13–16.
The [refinement](../research/global_formulation/compact_angular_gap.md)
keeps the number of components and closes the remaining
[54 tests](../results/compact_aggap1_data_20261223.json).
The [combined checker](../scripts/check_compact_angular_gap.py)
binds both previous calculations. The analytic inequality
for \(n\ge32\) gives a positive lower bound \(9/160\) after
division by the vertex height squared.

The [single matrix calculation](../research/global_formulation/compact_angular_profile.md)
now gives a shorter verification of this same comparison from
11 through 31. In a tie at rank four a fork takes priority
over a path. That choice suffices to settle the two open
cases of the [first calculation](../results/compact_agprofile2_data_20261223.json).
The [checker](../scripts/check_compact_angular_ties.py) reconstructs
the full family and verifies the original 568 supports and two
additional ones, both using one distinguished occurrence. Its
[receipt](../results/compact_agties1_data_20261223.json) also
checks the positive polynomial in the whole range from 32 on.

Geometric review remains pending. The
[unrestricted comparisons](../research/global_formulation/compact_angular_polar.md)
also have [exact controls](../results/compact_polarctrl1_data_20261223.json)
on all 328 oriented edges of the compact dimension-eight example.
The [minimal intersection test](../research/global_formulation/compact_angular_intersection.md)
forces zero mass on [153 of 313 marked simplex configurations](../results/compact_agint1_data_20261223.json)
in both dimensions nine and ten.
The [two endpoint descriptions](../research/global_formulation/compact_angular_matching.md)
agree on all [328 measured orientations](../results/compact_matctrl1_data_20261223.json).
The [polygon size test](../results/compact_sizecontrol1_data_20261223.json)
uses all 316 polygons. One common matrix on the sides of a
maximal simplex has order at most five. Its
[interval arithmetic check](../results/compact_agcov1_data_20261223.json)
covers every projected matrix in dimensions 9 and 10 and all 430
measured subface weights in the example.

For the unrestricted nine-dimensional
[polygon size LP](../results/compact_distance_20261223/n9/size1lp/upper1/result.json)
the verified upper bound on the slack is \(0.58756086\). To exclude
a chamber the required upper bound is zero. The numerical proposal
fails [141 comparisons of opposite endpoint masses](../results/compact_agmatch1_data_20261223.json).
The [strengthened control](../results/compact_hlctrl1_data_20261223.json)
passes with the same known chamber in dimension eight.

The [network of simultaneous groups](../research/global_formulation/compact_angular_network.md)
shares the counts and vertex energy of the entering walls.
The [rational check in dimension nine](../results/compact_distance_20261223/n9/nt1lp/cover1/result.json)
gives \(0\le\max\sigma\le578571274903/10^{12}\). The
[correction of the proposed multipliers](../research/global_formulation/README.md#improving-the-upper-bound-in-dimension-nine)
covers every column. The numerical value near 0.46924 failed
some inequalities. The [two-sided length and component test](../research/global_formulation/compact_angular_balances.md)
passes on [all 1,148 measured corners](../results/compact_balctrl1_data_20261223.json)
of the eight-dimensional chamber. The [corresponding LP](../results/compact_distance_20261223/n9/bal1lp/result.json)
has [verified bounds](../results/compact_distance_20261223/n9/bal1lp/cover1/result.json)
\(0\le\max\sigma\le0.473347619994\). The numerical proposal at
about 0.4624 violates scalar constraints. The
[correction](../results/compact_distance_20261223/n9/bal1lp/cover1/cover.json)
covers all 61,267 columns. Reoptimizing 2,108 multipliers and
one common scale gives the stronger
[checked upper bound](../results/compact_distance_20261223/n9/bal1lp/refit2/result.json)
\(\max\sigma<0.47099553\).
For the [larger model](../research/global_formulation/compact_angular_bounds.md)
the [checked upper bound](../results/compact_distance_20261223/n9/whole1lp/cover1/result.json)
is \(0.488906926808\). The earlier upper bound remains stronger.
The solver's proposed \(0.45925\) violates the original rows.
The [dimension-ten certificate](../results/compact_distance_20261223/n10/whole1lp/cover2/result.json)
on the same model gives \(0\le\max\sigma\le0.593363251993808513\).
Reusing slack in the original rows gives a
[stronger certificate](../results/compact_distance_20261223/n10/whole1lp/repair1/result.json)
from the same proposal, with \(0\le\max\sigma\le0.579339087396384284\).
The [smaller LP for the multipliers](../research/global_formulation/README.md#improving-a-certificate-with-a-smaller-lp)
also improves this result. The
[original LP check](../results/compact_distance_20261223/n10/whole1lp/refit2/result.json)
gives \(0\le\max\sigma<0.52022399\).
These calculations establish neither optimality nor a positive lower bound.
The [opposite-point comparisons](../research/global_formulation/README.md#why-opposite-points-need-to-share-the-entering-walls)
alone admit explicit common height vectors for \(D_9\) and \(D_{10}\).
They leave open whether all the comparison points can share the same walls.

The [ordered lengths](../research/global_formulation/compact_angular_order.md)
and the [first three short groups](../research/global_formulation/compact_angular_prefix.md)
give pointwise lower bounds on \(\sum_i\tanh^2(L_i/2)\) of
[1.0740573071 in nine and 1.2010739608 in ten](../results/compact_agprefix1_data_20261223.json).
This precludes mutually orthogonal edges at a farthest vertex.
The [projection comparison](../research/global_formulation/compact_angular_projection.md)
uses both ends at each possible retained rank. Its
[arithmetic control](../results/compact_agproject1_data_20261223.json)
covers 20,992 projections in dimension eight. The
[common counts and angle sums](../research/global_formulation/compact_angular_links.md)
passed a [check on all 1,411 nonempty faces](../results/compact_aglinks2_data_20261223.json).
The [new comparisons](../research/global_formulation/README.md#what-the-newer-constraints-measure)
also include a separate semidefinite test at a vertex of maximum
height. The [combined face and edge check](../results/compact_subsetcontrol1_data_20261223.json)
on the example covers 10,127 choices of a vertex and at least
two incident directions. The [registered extension in dimension nine](../results/compact_distance_20261223/n9/sub1lp/result.json)
has 90,011 variables. A [permutation](../results/compact_distance_20261223/n9/ordsub1lp/result.json)
reduced the memory needed for elimination and restored the original
input byte for byte on inversion. The [replayed reduction](../results/compact_distance_20261223/n9/ordsub1lp/verified/result.json)
passed. The solver reached the time limit, and the
[exact correction](../results/compact_distance_20261223/n9/ordsub1lp/repair1/result.json)
gave a weaker bound than the earlier certificate.
An alternative [correction using the face counts](../results/compact_distance_20261223/n9/ordsub1lp/facesprice1/result.json)
gave no certificate. The [surplus constraints](../research/global_formulation/compact_angular_surplus.md)
use the proposed minimum of \(d+4\) facets in dimensions nine and ten
and count how the excess over dimension drops at each facet.
The [local check](../results/compact_surcontrol1_data_20261224.json)
covered all 1,411 faces of the eight-dimensional example and
tested the rows separately for each supporting face.

The dimension-ten surplus model passed [exact replay](../results/compact_distance_20261223/n10/sur1lp/verified/result.json)
and the [audit after conditioning](../results/compact_distance_20261223/n10/sur1lp/ready/solver_ready.json).
[Selecting additional multipliers](../research/global_formulation/README.md#choosing-more-rows-for-an-exact-certificate)
gave verified bounds of [\(0\le\max\sigma<0.46524216\) in dimension nine](../results/compact_distance_20261223/n9/more1lp/grid1/result.json)
and [\(0\le\max\sigma<0.51481461\) in dimension ten](../results/compact_distance_20261223/n10/sur1lp/gen2/result.json).
The dimension-ten certificate gives every surplus row zero weight.
In both dimensions the only verified lower bound here comes from
the zero vector. Neither maximum is determined.

A [second objective](../research/global_formulation/compact_angular_counts.md)
compares the weight of one chamber with its total vertex or facet
weight. The [dimension-nine check](../results/compact_distance_20261223/n9/inc2lp/counts1/result.json)
replayed three identities on all 90,011 columns. The
[dimension-ten check](../results/compact_distance_20261223/n10/sur1lp/counts1/result.json)
did so on all 119,702 columns. The first two identities require
at least 77 vertices and 13 facets in dimension nine and 116
vertices and 14 facets in dimension ten under the proposed lift.
The third leaves the \(n+4\) facet case open. Two timed searches
for other bins in dimension ten produced no certificates.

The [new incidence constraints](../research/global_formulation/README.md#sharing-edge-and-polygon-measurements)
compare measurements at both ends of each edge and around each polygon.
The [example check](../results/compact_inccontrol2_data_20261224.json)
covers 328 oriented edges and 1,148 corners. The nine-dimensional
model passed [chain replay](../results/compact_distance_20261223/n9/inc2lp/verified/result.json)
and the [audit after rescaling](../results/compact_distance_20261223/n9/inc2lp/ready/solver_ready.json).

The proposed [ridge inequality](../research/global_formulation/compact_angular_ridges.md)
requires at least \(d\) nonright ridges in every face of dimension
\(d\ge5\). The [control](../results/compact_agridges2_data_20261224.json)
checked 6,026 incidences and found equality in dimension five.
It also tested a [comparison of adjacent lengths](../research/global_formulation/compact_angular_coshes.md).
The [dimension-nine](../results/compact_distance_20261223/n9/ridge1lp/registration/result.json)
and [dimension-ten](../results/compact_distance_20261223/n10/ridge1lp/registration/result.json)
registrations verify that adding 961 and 1,232 inequalities
respectively preserves every parent constraint.
In dimension nine the [fixed-point replay](../results/compact_distance_20261223/n9/ridge1lp/verified/result.json)
leaves 76,633 variables and 411,040 inequalities. The
[conditioned input](../results/compact_distance_20261223/n9/ridge1lp/ready/solver_ready.json)
passed preflight. The [ridge model certificate](../results/compact_distance_20261223/n9/ridge1lp/cold1/round1.json)
uses 41 length inequalities and no ridge inequalities. The point
solving the smaller problem violates 14,347 original rows.
The dimension-ten bound still uses the earlier surplus model.

Parity strengthens the vertex count in dimension nine to 78,
since \(9v\) is twice the number of edges. The proposed
[eleven-facet lemma](../research/global_formulation/compact_angular_eleven.md)
and [parent count](../research/global_formulation/compact_angular_disjoint_child.md)
use the original chamber walls even for a face. With the two
published disjoint-pair theorems applied to the whole chamber
they require at least 14 facets in dimension nine and 16 in
dimension ten. The [product count](../research/global_formulation/compact_angular_product_counts.md)
explains which vertices of different seven-faces may be charged
together. The [sign](../research/global_formulation/compact_angular_signs.md)
and [sector](../research/global_formulation/compact_angular_sectors.md)
inequalities apply at arbitrarily large facet counts.
The [four local controls](../results/compact_agchildren1_data_20261224.json)
passed in dimension eight. The [dimension-nine](../results/compact_distance_20261223/n9/child1lp/registration/result.json)
and [dimension-ten](../results/compact_distance_20261223/n10/child1lp/registration/result.json)
registrations retained every earlier constraint and added 3,892
and 4,824 rows, respectively.

The [dimension-nine replay](../results/compact_distance_20261223/n9/child1lp/verified/result.json)
left 76,610 columns and 414,793 inequalities. The
[conditioned model](../results/compact_distance_20261223/n9/child1lp/ready/solver_ready.json)
passed its fixed-point audit. The numerical proposal reached its time
limit. The [rational solve and repair](../results/compact_distance_20261223/n9/child1lp/grid1/round1.json)
gave nonzero prices to 151 new sector comparisons. After exact repair
of the rounded prices the [full check](../results/compact_distance_20261223/n9/child1lp/grid1/result.json)
gives \(\sigma\le4652421560588733/10^{16}\) on the original input.
The smaller LP's maximizing point violates 14,428 original constraints.

The next [joint lift](../research/global_formulation/compact_angular_polar_cost.md)
uses maximizing directions and sign moments on faces, both distances
across a quadrilateral, and projected edge lengths at meeting pairs
of label at least four. The [local controls](../results/compact_agmore1_data_20261224.json)
passed on the eight-dimensional example. The registrations added
[1,078 inequalities in dimension nine](../results/compact_distance_20261223/n9/more1lp/registration/result.json)
and [1,235 in dimension ten](../results/compact_distance_20261223/n10/more1lp/registration/result.json),
preserving all columns and previous constraints. In dimension nine
the [replay](../results/compact_distance_20261223/n9/more1lp/verified/result.json)
and [audit after conditioning](../results/compact_distance_20261223/n9/more1lp/ready/solver_ready.json)
passed. The [certificate](../results/compact_distance_20261223/n9/more1lp/grid1/result.json)
lowers the previous upper endpoint by less than \(1.6\cdot10^{-12}\).
The maximizing point of the smaller LP violates 14,667 original rows.

The [two local tests](../research/global_formulation/compact_angular_overlap.md)
require incompatible price ratios for a pointwise extension of the
tail proof to dimension nine. The [controls](../results/compact_agproj2_data_20261224.json)
verify the two interval estimates. On the eight-dimensional example
they also check the signed count of shared isolated walls.
The [dimension-nine registration](../results/compact_distance_20261223/n9/proj2lp/registration/result.json)
added 191 inequalities and the [dimension-ten registration](../results/compact_distance_20261223/n10/proj2lp/registration/result.json)
added 247. They retain all previous constraints. The
[nine-dimensional reduction](../results/compact_distance_20261223/n9/proj2lp/pass1/result.json)
has 76,610 variables and 416,062 inequalities. The
[full replay](../results/compact_distance_20261223/n9/proj2lp/verified/result.json)
and [preflight after conditioning](../results/compact_distance_20261223/n9/proj2lp/ready/solver_ready.json)
passed.

The [new face count](../research/global_formulation/compact_angular_sections8.md#how-disjoint-facets-constrain-the-next-two-dimensions)
proposes at least 120 vertices in dimension nine and 212 in
dimension ten. All edges entering the same facet from one outside
vertex belong to one simplex group. The count uses the earlier
restrictions on products, marked eight-faces and disjoint pairs.
For arbitrary nine-faces use only 88 vertices, or 108 with at least
fourteen facets. The stronger whole-chamber count uses the disjoint-pair
theorem. A [polynomial in the component counts](../research/global_formulation/compact_angular_face_series.md)
gives the flag and angle sums with the same multiplicities. The
geometric inputs await independent review. Neither a lower bound on
the number of vertices nor a positive upper bound on \(\sigma\)
rules out the two unrestricted dimensions.

The [eight-dimensional check](../results/compact_agordm1_data_20261224.json)
uses 1,411 faces, 69,871 nested pairs and 164 edges at two distinct
interior centres. The example has eleven facets, so it cannot test
the proposed minimum for eight-faces with twelve or more facets.
The [dimension-nine registration](../results/compact_distance_20261223/n9/ordm1lp/registration/result.json)
and [dimension-ten registration](../results/compact_distance_20261223/n10/ordm1lp/registration/result.json)
retain all prior rows and 26 free feature prices. The
[new inputs](../research/global_formulation/README.md#from-edge-lengths-to-ordinary-face-counts)
have 92,205 and 123,479 variables respectively.

The [dimension-nine closure](../results/compact_distance_20261223/n9/ordm1lp/fold2/result.json)
has rank 13,912 after inferring 7,688 equations. The remaining
reduction and replay are pending. A separate [volume calculation](../research/global_formulation/compact_angular_divergence.md)
compares the volumes of even faces and their ridges using one
interior point. An [auxiliary rational assignment](../results/compact_agflux1_data_20261224.json)
passed all 4,114 proposed rows at the known eight-dimensional
example's face counts and volumes. The two registered inputs above
do not yet include these rows.

The [polygon comparison](../research/global_formulation/compact_angular_planar.md)
adds an area constraint by applying the boundary formula on edges.
The [example check](../results/compact_agplane1_data_20261224.json)
uses the actual wall moments at two interior points, the exact
areas of 316 polygons and upper estimates for the energy integrals.
The [dimension-nine registration](../results/compact_distance_20261223/n9/plane1lp/registration/result.json)
and [dimension-ten registration](../results/compact_distance_20261223/n10/plane1lp/registration/result.json)
include both the polygon and the higher-dimensional comparisons
and retain all previous rows. The [joint positivity test](../research/global_formulation/compact_angular_positive.md)
explains what a certificate would have to establish. Its
[seven trials](../research/global_formulation/README.md#closing-the-comparison-at-polygons)
use earlier models. Every proposed point violates some of the
original rows.

The [exact reduction](../results/compact_distance_20261223/n9/plane1lp/pass1/progress.jsonl)
of the volume input in dimension nine reaches a fixed point
with 81,352 variables and 433,365 inequalities. The
[preparation receipt](../results/compact_distance_20261223/n9/plane1lp/pass1/result.json)
still requires replay and conditioned checks before a solve.

The [polygon counts by retaining type](../research/global_formulation/compact_angular_polygon_types.md)
use the same counts for short paths and for lower bounds on area.
The [control](../results/compact_agptype1_data_20261224.json)
checks all 358 inequalities on 316 polygons of the known example.
It generates 599 additional inequalities in dimension nine and
1,271 in dimension ten. The [dimension-nine registration](../results/compact_distance_20261223/n9/flagjoint1lp/registration/result.json)
retains all 11,978 equations and 472,812 inequalities from its parent.

The [next comparison](../research/global_formulation/README.md#passing-from-a-face-to-its-facets)
uses the change in edge groups under passage to a facet and lower
bounds on even-dimensional volumes from complete flags. The
[joint control](../results/compact_agflagjoint1_data_20261224.json)
checks 10,709 rows on the eight-dimensional example. The proposed
extension adds 4,293 variables in dimension nine and 7,947 in
dimension ten. Neither gives a new bound yet.

The [reconstruction check](../results/compact_agprojection9v1_data_20261224.json)
uses the facet equations and the ordinary Euler relations to
eliminate 2,863 variables. It checks every row of the dimension-nine
assembly, preserving the 26 feature equations. The [supplementary
replay](../results/compact_distance_20261223/n9/plane1lp/packedreplay1/result.json)
concerns the earlier polygon and volume model. It verifies its
reduction and inverse map at low memory. Production replay,
conditioning and preflight are still required for that model.

The [incenter comparison](../research/global_formulation/compact_inradius_moments.md)
uses a largest inscribed ball and the moments of the distance to
its centre. The [control](../results/compact_agincenter1_data_20261224.json)
checks 7,684 rows on the known example, with auxiliary values
for the energy integrals. The proposed extensions in dimensions
nine and ten add 162 and 215 pair moments respectively. Their
effect on the LP has yet to be determined.

The [matrix and walk check](../results/compact_agfacemom1_data_20261224.json)
compares 2,205 marked incidence formulas to counts on the known
chamber. The [corner simplex estimate](../research/global_formulation/compact_angular_ears.md)
uses a different measurement. It bounds the volumes of two-faces
and four-faces below in ordinary vertex units. The [length check](../results/compact_agears1_data_20261224.json)
tests all 328 directed edges. These are local regressions.
Neither test proves an exclusion in dimension nine or ten.

The [independent determinant calculation](../results/compact_ageardet2_data_20261224.json)
checks all 3,383 finite component minors through order four at
ranks up to ten. The [combined control](../results/compact_agspeedjoint1_data_20261224.json)
uses the same intrinsic length at the two ends of each edge.
It checks 20,635 rows on the known chamber. The
[dimension-nine registration](../results/compact_distance_20261223/n9/speedjoint1lp/registration/result.json)
retains the previous 100,107 variables, 14,511 equations and
491,246 inequalities. The new model has 104,293 variables,
16,105 equations and 524,053 inequalities. The [exact reduction](../results/compact_distance_20261223/n9/speedjoint1lp/pass1/progress.jsonl)
eliminates 18,034 variables and leaves 480,167 inequalities.
The [fixed-point audit](../results/compact_distance_20261223/n9/speedjoint1lp/pass1/fixed_point_audit.json)
finds no further reductions in its scope. The [replay](../results/compact_distance_20261223/n9/speedjoint1lp/verified/result.json)
reconstructs the original variables. The [export](../results/compact_distance_20261223/n9/speedjoint1lp/ready/result.json)
passes the conditioned audit and preflight.
The [first trial](../results/compact_distance_20261223/n9/speedjoint1lp/positive1/round1.json)
includes all five new families. It reached the solver time limit.
A [smaller trial](../results/compact_distance_20261223/n9/speedjoint1lp/positive2/round1.json)
encountered numerical trouble. Neither returned a solution or
an exclusion certificate. A dimension exclusion
requires a certificate and a separate geometric review.

The [multiplier repair](../research/global_formulation/compact_angular_ratios.md)
subsequently gave an [exact comparison](../results/compact_distance_20261223/n9/speedjoint1lp/ratio1/result.json)
in dimension nine. For the chosen incenter, the mean squared
hyperbolic secant of its distances to the vertices is below
0.809026 under the proposed geometric inputs. The [total-height trial](../results/compact_distance_20261223/n9/speedjoint1lp/ratio2/result.json)
reached its time limit and left the stronger earlier bound on
ordinary vertex mass unchanged.

The [area comparison](../research/global_formulation/compact_angular_cross_turns.md#a-direct-area-bound-from-the-projected-corner)
gives 64 rows using the actual polygon areas. A separate
[argument on transverse faces](../research/global_formulation/compact_angular_mark_transfer.md)
uses the constancy of the energy of a rank-eight block at every
vertex on its common face. The [joint control](../results/compact_agtransfer1_data_20261224.json)
checks 115 rows in dimension eight. Its transverse face is a point.
The [dimension-nine pass](../results/compact_distance_20261223/n9/transfer1lp/pass1/result.json)
reached a fixed point with 86,264 variables and 480,286 inequalities.
The next model retains these rows.

The [new count](../research/global_formulation/compact_angular_min_vertices.md)
uses edges between disjoint facets to obtain at least 130 vertices
for a hypothetical compact nine-chamber with 14 facets and 144 for
one with at least 15. The [turn estimates](../research/global_formulation/compact_angular_jensen.md)
apply two different weights to the same projected corners. The
[eight-dimensional control](../results/compact_agvertexturn1_data_20261224.json)
checks 1,148 corners with the actual incenter. All its eight-faces
have eleven facets, so it tests only zero counts for the new
unmarked classes. The [combined model](../research/global_formulation/README.md#what-the-combined-inequalities-imply-in-dimension-nine)
reached a fixed point with 86,274 variables and 480,374 inequalities.
The [repaired prices](../results/compact_distance_20261223/n9/vertexturn1lp/ratio1/result.json)
lower the mean estimate to 0.808481. The [rational count check](../results/compact_distance_20261223/n9/vertexturn1lp/counts1/result.json)
gives at least 130 vertices, at least 14 facets and at most
259457/1942056 facets per vertex. The optimality statements apply
only to the selected comparisons. A [second exact identity](../results/compact_distance_20261223/n9/vertexturn1lp/ratio3/result.json)
lowers the upper bound on normalized ordinary vertex mass from
0.465243 to 0.456953. All these geometric constraints await review.
The [seven-face exclusion](../research/global_formulation/compact_angular_small_facets.md)
raises the proposed lower bound for a ten-chamber to 226 vertices.
The [joint registration](../results/compact_distance_20261223/n10/small1lp/registration/result.json)
combines this with [counts on active ridges](../research/global_formulation/compact_angular_active_loads.md)
and the preceding polygon and face conditions. The
[eight-dimensional example](../results/compact_agsmall10v1_data_20261224.json)
attains the 32-vertex floor on nine seven-faces and tests one tree
of the active graph. The [exact reduction](../results/compact_distance_20261223/n10/small1lp/pass1/progress.jsonl)
leaves 123,113 variables and 670,058 inequalities.
The [streamed replay](../results/compact_small1n10lpstreamverify1_20261224.json)
and [batched export](../results/compact_small1n10lpbatchexport1_20261224.json)
passed at 1.79 and 6.29 GB of peak resident memory after the
original runs reached 10 GB. The [count identities](../results/compact_distance_20261223/n10/small1lp/counts1/result.json)
confirm the 226-vertex and 16-facet inputs. The
[selected comparisons](../results/compact_distance_20261223/n10/small1lp/slice1/result.json)
still allow the entire mass at 16 facets. The
[repaired prices](../results/compact_distance_20261223/n10/small1lp/ratio1/result.json)
give a mean inverse squared height below 0.783243.

The [next comparisons](../research/global_formulation/README.md#stronger-counts-and-geometric-comparisons)
give proposed vertex minima of 132 and 232 in dimensions nine and
ten respectively. They also use the area and perimeter of long
polygons and both endpoints of edges at large forks. These are
separate from the model used for the reduction above. Independent
review and both dimension exclusions remain open.

The [next lift](../research/global_formulation/README.md#sharing-heights-between-the-two-ends-of-every-measured-edge)
uses a common projection height and two axial heights on the same
edge. The [example check](../results/compact_agflow9v2_data_20261224.json)
checked 164 lengths and 74 edges with both ends recorded. The
[prism argument](../research/global_formulation/compact_angular_prism_rigidity.md)
and its seven-dimensional section bounds are proposed geometric inputs.
The [dimension-nine replay](../results/compact_distance_20261223/n9/twoend1lp/streamverified1/result.json)
checked 111,875 original coordinates. The
[rational count identities](../results/compact_distance_20261223/n9/twoend1lp/counts1/result.json)
recover the 132-vertex and 14-facet inputs. The
[distance certificate](../results/compact_distance_20261223/n9/twoend1lp/profile2/result.json)
improves the upper bound on normalized vertex mass from
0.456953 to 0.456725.
The numerical solver returned unknown. The exact coefficient
identity proves this upper bound, with no optimality claim.

The [completion check](../results/compact_distance_20261223/n9/twoend1lp/pcuts1/result.json)
found 3,171 distinct row combinations violated by the recorded
trial even when all 33,747 omitted coordinates are free. This
rules out that completion, leaving the ratio certificate intact.
The [rank partition model](../research/global_formulation/README.md#counting-the-same-vertex-at-every-rank)
shares the same remaining ranks across all choices of marked
components. Its [registration](../results/compact_distance_20261223/n9/rank1lp/registration/result.json)
retains all previous rows and the 26 free feature prices. The
geometric inputs await review. Both base cases remain open.

The [rank reduction](../results/compact_distance_20261223/n9/rank1lp/pass1/result.json)
reached a fixed point at 94,797 variables and 511,313 scalar
inequalities. A separate [inradius argument](../research/global_formulation/compact_angular_contact_floor.md)
proposes \(\sinh^2 r_P\ge 1/70\) for all \(n\ge9\).
The [inverse-height measurements](../research/global_formulation/compact_angular_contact_moments.md)
use this estimate on both ends of each edge. The
[eight-dimensional check](../results/compact_agcontact9v1_data_20261224.json)
keeps \(1/232\) and therefore checks only the moment formulas.
The [joint model](../results/compact_distance_20261223/n9/ball1lp/registration/result.json)
keeps the full rank system. The [replay](../results/compact_distance_20261223/n9/ball1lp/streamverified1/result.json)
verified all 119,000 coordinates. The
[checked price identity](../results/compact_distance_20261223/n9/ball1lp/profile1/result.json)
improves the bound to \(\delta\,\#V/\sum_p H_p^2<0.434819\)
for this model, with \(\delta=-z^2\) and \(H_p=-z\cdot p\).
The numerical status was unknown. The positive bound gives
no exclusion, and the geometric inputs still require review.
For the [ten-dimensional model](../results/compact_distance_20261223/n10/ball1lp/registration/result.json)
the [streamed replay](../results/compact_distance_20261223/n10/ball1lp/streamverified1/result.json)
checked all 167,520 coordinates. The [conditioned export](../results/compact_distance_20261223/n10/ball1lp/ready/result.json)
passed the second fixed-point audit and preflight. The solver
returned unknown. [Correcting the proposed multipliers](../research/global_formulation/compact_angular_routes.md)
in order of estimated cost gave a [rational identity](../results/compact_distance_20261223/n10/ball1lp/routes1/result.json)
with 233,711 nonzero multipliers and \(\sigma<0.510031\).
Using the [remaining error as the objective](../research/global_formulation/compact_angular_residual.md)
of a smaller LP gave a stronger [identity on the original input](../results/compact_distance_20261223/n10/ball1lp/residual2/result.json).
Its 238,992 nonzero multipliers give \(\sigma<0.426723\).
The positive upper bound leaves dimension ten open.

The next [edge inequalities](../research/global_formulation/compact_angular_rank_prices.md)
compare the ranks left after deleting one wall at each endpoint.
The [projection check](../results/compact_edge_projection9v1_data_20261224.json)
found 147 violations in 13,974 comparisons with an approximate
dimension-nine trial. These are exact evaluations of a saved
numerical point. No feasibility or infeasibility follows.
The [local measurements](../results/compact_agrprice9v1_data_20261224.json)
also check the eight-dimensional example. The
[long polygon argument](../research/global_formulation/compact_angular_outer_polygon.md#long-corners-persist-under-normalization)
gives a proposed positive lower bound on the weighted number of
long corners even when \(\sigma\) approaches zero. Both geometric
arguments await independent review.

The dimension-nine [reduction](../results/compact_distance_20261223/n9/rprice1lp/pass1/progress.jsonl)
reached an exact fixed point at 97,184 variables and 571,265
inequalities. The [complete replay](../results/compact_distance_20261223/n9/rprice1lp/streamverified2/result.json)
recovers all 122,654 original coordinates. After the [conditioning
audit and preflight](../results/compact_distance_20261223/n9/rprice1lp/ready/result.json),
the [transfer check](../results/compact_distance_20261223/n9/rprice1lp/pool1/result.json)
verified the earlier upper bound of 0.434819 on the enlarged model.
The [next numerical proposal](../results/compact_distance_20261223/n9/rprice1lp/proposal1/result.json)
returned 217,719 prices. After [exact correction](../results/compact_distance_20261223/n9/rprice1lp/residual3/result.json)
the best new identity gave only 0.481497. The earlier bound stands.

The proposed [branch comparisons](../research/global_formulation/compact_angular_branch_prices.md)
use the types of the surviving wall components at both endpoints.
The [trial check](../results/compact_branch_trial9v1_data_20261224.json)
found 127 violations at prices and thresholds where the earlier
rank comparison passed. This tests one numerical trial. It
does not exclude dimension nine.

The [joint comparison](../research/global_formulation/compact_angular_outside_prices.md)
keeps the same component energies along an edge and the same inverse
height across each vertex. The [control](../results/compact_agtube9v1_data_20261224.json)
tests 32,580 rows in dimension eight. It uses an auxiliary distribution
for the radial moments. The [column check](../results/compact_tubecheck9v1_data_20261224.json)
matches all 53,795 proposed dimension-nine inequalities to existing
coordinates. The [dimension-ten check](../results/compact_tubecheck10v1_data_20261224.json)
does the same for 86,385 inequalities. The [dimension-nine trial](../results/compact_tubecheck9v2_data_20261224.json)
fails 846 proposed rows using only measured coordinates. The trial
already fails some parent rows. These checks give no new dimension bound.

The [dimension-nine reduction](../results/compact_distance_20261223/n9/tube1lp/pass1/progress.jsonl)
including the 53,795 additional inequalities reached a fixed point
with 97,184 variables and 624,915 inequalities. The
[exact replay](../results/compact_distance_20261223/n9/tube1lp/streamverified1/result.json)
reconstructed all 122,654 original coordinates. The
[conditioned model](../results/compact_distance_20261223/n9/tube1lp/ready/result.json)
passed the full repeat audit and preflight. Its two export passes
peaked at [2.30 GB](../results/compact_tube1n9condition1_20261224.json)
and [1.60 GB](../results/compact_tube1n9finish1_20261224.json)
of resident memory, rounded up. The [simplex search](../results/compact_distance_20261223/n9/tube1lp/subprice1/result.json)
reached its time limit. The [interior-point proposal](../results/compact_distance_20261223/n9/tube1lp/subprice2/result.json)
gave a weaker inequality after exact correction. The best checked upper
bound on normalized vertex mass remains 0.434819 in dimension nine.
The [search starting at the checked identity](../research/global_formulation/compact_angular_increments.md)
allowed every nonunit inequality from row 570,752 onward to change.
The [exact check](../results/compact_distance_20261223/n9/tube1lp/increment1/result.json)
gave 0.434825 rounded up for the better of the two steps. The
numerical improvement disappeared when all coefficient residuals
were paid for. The [watchdog](../results/compact_tube1n9increment1_20261224.json)
recorded a peak of 1.963 GB rounded up.
The [direction search](../research/global_formulation/compact_angular_tangent.md)
then gave a [checked upper bound](../results/compact_distance_20261223/n9/tube1lp/tangent1/result.json)
of 0.43481804791 rounded up. It checked the candidate and the
inherited identity by reading one original row at a time.
The [process tree](../results/compact_tube1n9tangent1_20261224.json)
peaked at 616 MB rounded up. This positive bound leaves dimension
nine open.
The separate
[four-face argument](../research/global_formulation/compact_angular_weighted_four.md)
uses a single center to weight all faces. The
[eight-dimensional control](../results/compact_agfour9v2_data_20261224.json)
passes all 45 rows even when the radial integrals vary over the
full range at the measured volumes. The
[saved trial](../results/compact_fourcheck9v1_data_20261224.json)
violates 22 of the 50 dimension-nine rows. This tests a single
numerical point. The [dimension-ten check](../results/compact_fourcheck10v1_data_20261224.json)
matches 55 rows to existing coordinates.

The [combined comparison](../research/global_formulation/compact_angular_flux_balance.md)
includes these rows and relates the measurements on faces of
dimensions two, four, six and eight. At the measured volumes,
the [eight-dimensional control](../results/compact_agflux9v1_data_20261224.json)
certifies 698 of 705 inequalities using vertex heights and all
705 using side integrals on the polygons. The [dimension-nine trial](../results/compact_fluxcheck9v1_data_20261224.json)
violates 166 of 848 rows, all on measured coordinates.
The [dimension-ten check](../results/compact_fluxcheck10v1_data_20261224.json)
matches all 1,033 rows to existing coordinates. These comparisons
were checked separately from the registered reduction above.
The [side-length comparison](../research/global_formulation/compact_angular_corner_lengths.md)
and [sector comparison](../research/global_formulation/compact_angular_sector_variance.md)
bring the [eight-dimensional check](../results/compact_agfc9v1_data_20261224.json)
to 975 inequalities. All pass. The
[same dimension-nine trial](../results/compact_fccheck9v1_data_20261224.json)
satisfies all 300 additional rows. The [dimension-ten check](../results/compact_fccheck10v1_data_20261224.json)
matches all 1,378 rows to existing variables. Independent geometric review is pending.

For the two sides incident to one corner, the
[angles of parallelism](../research/global_formulation/compact_angular_parallelism.md)
and [product estimate](../research/global_formulation/compact_angular_shortened.md)
give 396 further comparisons on the
[eight-dimensional chamber](../results/compact_agsp9v1_data_20261224.json).
They all pass. The [dimension-nine trial](../results/compact_spcheck9v1_data_20261224.json)
satisfies all 462 inequalities on measured columns. The
[dimension-ten check](../results/compact_spcheck10v1_data_20261224.json)
matches all 528 inequalities to existing variables.

The proposed [enclosing-ball and diameter comparisons](../research/global_formulation/compact_angular_contact_balance.md)
use the existing incenter measurements. The
[control](../results/compact_agcb9v1_data_20261224.json) checks their
accounting on 41 vertices and five branch inverses. The
[dimension-nine trial](../results/compact_cbcheck9v1_data_20261224.json)
fails two of five inequalities, concerning the number of possible
diameter endpoints and the energy common to a singleton pair.
The [dimension-ten check](../results/compact_cbcheck10v1_data_20261224.json)
matches all five rows to existing columns. These proposals rely on
the earlier geometric exclusions and test individual candidate points.

The [section version](../research/global_formulation/compact_angular_section_balance.md)
applies the balance in each specified Coxeter face. Its
[control](../results/compact_agsectbal9v1_data_20261224.json) measures
46 incidences on two six-faces, both with label five. The
[dimension-nine trial](../results/compact_sectbalcheck9v1_data_20261224.json)
passes all four comparisons. The [dimension-ten check](../results/compact_sectbalcheck10v1_data_20261224.json)
matches all eight rows to existing columns.

The [diameter argument](../research/global_formulation/compact_angular_diameter_edges.md)
places the two endpoints on distinct eligible edges. The
[paired comparisons](../research/global_formulation/compact_angular_paired_balance.md)
use one projected height for both ends of an edge. Their
[example check](../results/compact_agpairbal9v1_data_20261224.json)
covers eight incidences on four edges. In dimension nine the
[exact count LP](../results/compact_distance_20261223/n9/tube1lp/edgecount1/result.json)
has maximum chamber count \(1/132\) at unit vertex count.
Its maximizing point [passes all four new counts](../results/compact_diampoints1_data_20261224.json)
but fails the three paired height comparisons when unused entries
are set to zero. This optimum concerns only the selected rows.
Both [direct count searches in ten](../results/compact_distance_20261223/n10/ball1lp/edgecount1/result.json)
timed out. The [dual calculation](../results/compact_distance_20261223/n10/ball1lp/diamprice1/result.json)
on the same rows attains \(1/232\) at unit vertex count. Its
[maximizer](../results/compact_dpricepoints10v1_data_20261224.json)
also passes all four counts. In each dimension a second exact point
has zero chamber count and all four face counts positive. Convex
combinations therefore allow any fixed increase of these four
minima per chamber in the selected relaxation. Both dimensions
remain open.

The [dimension-nine registration](../results/compact_distance_20261223/n9/enclosure1lp/registration/result.json)
retains the original 122,654 variables and all 26 free feature
coefficients. With the 1,626 additional inequalities, the
[full model](../results/compact_distance_20261223/n9/enclosure1lp/result.json)
has 678,572 inequalities and 27,527 equations. The
[face reduction](../results/compact_distance_20261223/n9/enclosure1lp/fold1/result.json)
checks positive combinations of the original inequalities. Its
[verified reduction](../results/compact_distance_20261223/n9/enclosure1lp/pass1/result.json)
leaves 97,184 variables and 626,538 inequalities. The
[independent replay](../results/compact_distance_20261223/n9/enclosure1lp/streamverified1/result.json)
checked all original coordinates and congruences. The
[conditioning checkpoint](../results/compact_enclosure1n9condition1_20261224.json)
verified both inverse maps. The first audit stopped at the available
RAM floor. The [indexed continuation](../results/compact_enclosure1n9finish2_20261224.json)
completed the [post-conditioning audit and preflight](../results/compact_distance_20261223/n9/enclosure1lp/ready/result.json)
for this model. These checks imply no objective bound.

The separate [fourteen-facet proposal](../research/global_formulation/compact_angular_fourteen.md)
excludes the first remaining facet count in dimension nine. It uses
Burcroff's missing-triple lemma on the whole chamber, Coxeter sections
at specified spherical blocks and a Gale diagram on a seven-face.
The proposed minima are 15 facets and 144 vertices. A proper
nine-face in dimension ten is subject only to the separate disjoint-pair
comparison in that argument. The [arithmetic extension argument](../research/global_formulation/compact_bugaenko_extensions.md)
concerns specified integral splittings of the lattice of Bugaenko's
eight-chamber. These results await independent source review. Neither
changes a reviewed dimension bound.

[Burcroff, p. 39, footnote 2](https://arxiv.org/pdf/2201.03437#page=39)
records an unpublished Felikson–Tumarkin proof for five extra facets.
The proposed derivation uses the published structural lemmas.
The [local controls](../results/compact_agmcface9v1_data_20261224.json)
and the [arithmetic checks](../results/compact_bugaline1_data_20261224.json)
do not replace geometric review. Of the 591 proposed rows in dimension
nine, the [old trial](../results/compact_mcfacecheck9v1_data_20261224.json)
assigns every coordinate of 449 and violates 190 of those. All 980 rows
in [dimension ten](../results/compact_mcfacecheck10v1_data_20261224.json)
use existing columns.

The [first Gale registration](../results/compact_distance_20261223/n9/gale1lp/registration/result.json)
adds one equation and 1,147 inequalities on the same variables,
including both marked and polygon projections. The
[later proposal for dimension nine](../research/global_formulation/compact_angular_pair_union.md)
uses the [fifteen-facet case](../research/global_formulation/compact_angular_fifteen.md)
and the whole range above it. In
[dimension ten](../research/global_formulation/compact_angular_pair_union_ten.md)
the argument instead bounds the overlap of two small facets.
The [example checks](../results/compact_agpair9v1_data_20261224.json)
include 247 incidences of a vertex outside a facet. The proposed
minima of 164 and 240 vertices would exclude the earlier exact
count maximizers. They give upper estimates on the chamber count
at unit vertex count. They do not determine either new LP optimum
or prove a dimension bound.

The [nine-dimensional model](../results/compact_distance_20261223/n9/gale2lp/result.json)
has 27,528 equations and 679,736 inequalities on 122,654 variables.
The [ten-dimensional model](../results/compact_distance_20261223/n10/gale2lp/result.json)
has 40,713 equations and 983,988 inequalities on 174,034 variables.
The [first dimension-ten attempt](../results/compact_gale2n10register1_failure_20261224.json)
stopped at a process-monitor timeout. The [repeat](../results/compact_gale2n10register2_20261224.json)
passed the registration checks under the same memory limit.
The [exact comparison](../results/compact_galesegment1_data_20261224.json)
uses the count partition and the Macaulay upper bounds in the
original inputs. With zero chamber count all the exact classes
used in that comparison vanish. Thus adding any such direction
cannot repair the fourteen-facet equation in dimension nine
or the deficits in the 16- and 17-facet classes in dimension ten.
The [nine-dimensional reduction](../results/compact_distance_20261223/n9/gale2lp/pass1/result.json),
[independent replay](../results/compact_distance_20261223/n9/gale2lp/streamverified1/result.json)
and [preflight](../results/compact_distance_20261223/n9/gale2lp/ready/result.json)
passed. They leave 97,166 variables and 627,615 inequalities.
The [selected count LP](../results/compact_distance_20261223/n9/gale2lp/edgecount1/result.json)
has exact chamber maximum \(1/164\) per vertex. The
[full original-row identity](../results/compact_distance_20261223/n9/gale2lp/gain1/result.json)
gives \(V/M\le0.434817907410\), rounded up. The optimum of that
full LP is unknown. Separate arguments propose [166 vertices](../research/global_formulation/compact_angular_equal_nine.md)
and [244 vertices](../research/global_formulation/compact_angular_equal_union.md)
and further [integer count comparisons](../research/global_formulation/compact_angular_integer_growth.md).
These proposed improvements await independent review and are
absent from both of these inputs.

The [dimension-ten reduction](../results/compact_distance_20261223/n10/gale2lp/pass1/result.json)
uses 9,281 inferred equations and has rank 36,208. The
[independent replay](../results/compact_distance_20261223/n10/gale2lp/streamverified1/result.json)
checks the source combinations and the images of all 983,988
inequalities, reconstructing the exact matrix on 137,826 variables
with 919,564 inequalities.
The [post-scaling audit](../results/compact_distance_20261223/n10/gale2lp/ready/fixed_point_audit.json)
and [native preflight](../results/compact_distance_20261223/n10/gale2lp/ready/result.json)
passed. The [selected LP](../results/compact_distance_20261223/n10/gale2lp/edgecount1/result.json)
has exact maximum \(1/240\) chambers at unit vertex count, and
maximum \(1/2\) for the \(D_9\) edge count at zero chamber count.
The [separate price run](../results/compact_distance_20261223/n10/gale2lp/diamprice1/result.json)
recovered the edge bound and left the chamber target unverified.
The [transferred full identity](../results/compact_distance_20261223/n10/gale2lp/pool1/result.json)
gives \(V/M\le0.426722955897\), rounded up. None of
[four numerical proposals](../results/compact_distance_20261223/n10/gale2lp/gain1/result.json)
improved it after exact correction. The enlarged searches in
[nine](../results/compact_distance_20261223/n9/gale2lp/gain2/result.json)
and [ten](../results/compact_distance_20261223/n10/gale2lp/gain2/result.json)
reached their time limits without improving the verified bounds.

The [separate growth proposal](../research/global_formulation/compact_angular_pooled_growth.md)
covers the full class of \(d\)-faces with at least \(2d\) facets.
The [new checks](../results/compact_agpg9v2_data_20261224.json)
give \(G_4\le174G_3\) in the nine-dimensional chamber class and
\(G_4\le343G_3\) in dimension ten. Both saved directions have
\(G_3=0<G_4\). The tests also check
[perpendicular edges](../research/global_formulation/compact_angular_perpendicular_pairs.md)
on the eight-dimensional example. These preliminary edge rows
use an auxiliary table [absent from the Gale models](../results/compact_agpgcheck1_failure_20261224.json).
The [projected prices](../research/global_formulation/compact_angular_perpendicular_prices.md)
use rank totals instead. The [joint test](../results/compact_agint9v1_data_20261224.json)
checks the negative residuals on the new dimension-nine maximizer
and its saved mixture. The [column check](../results/compact_agpgcheck2_data_20261224.json)
verifies all 177 proposed rows in dimension nine and 275 in
dimension ten against the registered variable names.

The [component comparison](../research/global_formulation/compact_angular_component_growth.md)
uses just two columns per row. The single row
\(M_{4,B_2}\le537M_{3,B_2}\) cuts both saved dimension-nine
points and their entire nonnegative span apart from the origin.
In dimension ten \(M_{5,A_2}\le358M_{4,A_2}\) cuts the older
direction with positive \(D_9\) edge count. The new
[affine stress comparisons](../research/global_formulation/compact_angular_face_stresses.md)
give lower bounds on first differences in the unbounded classes.
The [first control](../results/compact_agset9v1_failure_20261224.json)
compared the dimension-eight coefficients before division by
their common factor of two to the reduced formula. The
[dimension-nine](../results/compact_agset9v2_data_20261224.json)
and [dimension-ten](../results/compact_agset10v2_data_20261224.json)
controls passed after primitive integer normalization. Their five
families total 909 and 1,763 inequalities respectively. These are
tests of the formulas and the known example. Independent review
and both dimension exclusions remain open.

The next [nine-dimensional](../results/compact_distance_20261223/n9/gale3lp/registration/result.json)
and [ten-dimensional](../results/compact_distance_20261223/n10/gale3lp/registration/result.json)
registrations retain every original constraint. The
[exact separation check](../results/compact_agsegmentsv1_data_20261224.json)
tests 725 and 1,350 added inequalities, respectively, using only
coordinates that the selected LPs measured. The old positive
solutions violate 13 and 29 of these. The saved zero-chamber
directions violate 18 and 20. The finite-class inequalities
exclude every sum of a positive multiple of one of these
positive solutions with an arbitrary zero-chamber direction
obeying the indicated count rows.

In dimension ten the [common height check](../results/compact_jointheightcheck10v1_data_20261224.json)
matches 88,323 proposed inequalities to the original coordinates.
The separate [marked-face tests](../research/global_formulation/compact_angular_retained_polar.md)
pass all 235 rows on the [known example](../results/compact_agmarkcap9v1_data_20261224.json).
The earlier dimension-nine trial [violates eight](../results/compact_markcapcheck9v1_data_20261224.json)
of these proposed comparisons on the coordinates it assigned.
The [planar calculation](../research/global_formulation/compact_angular_polygon_polar.md)
also passes its [example checks](../results/compact_agpolygonpolar9v1_data_20261224.json).
It [rejects the trial](../results/compact_polygonpolarcheck9v1_data_20261224.json)
on 41 rows independently of the missing values. Neither test
gives a global infeasibility certificate.

Two subsequent geometric audits address the smaller chambers used
as faces in the calculation. They cover [486 cases in dimension
seven](../results/compact_rad7scope1_20261223.json) at \(E<4/5\)
and [551 in dimension eight](../results/compact_rad8scope1_20261223.json)
at \(E<17/20\). Both use the [same positive control](../results/compact_cwe24_20261223.json).
The [geometric argument and replay instructions](../research/global_formulation/compact_walls/projections.md#full-coverage-at-four-fifths-in-dimension-seven)
identify the additional assumptions and the archived checker sources.
A [six-dimensional audit](../results/compact_rad6scope1_20261223.json)
covers 684 cases at \(E<143/200\), with its own [positive control](../results/compact_cwe31_20261223.json).
This estimate applies in particular to the common face of
[two perpendicular pairs](../research/global_formulation/compact_walls/projections.md#full-coverage-at-143-over-200)
with both labels at least seven in dimension ten.

#### What remains at the exclusion threshold

The [current coverage table](../research/global_formulation/README.md#the-strict-test-at-one)
concerns one centre chosen near a diameter endpoint. Each type in
the table describes the incident walls at a farthest vertex.
The [choice of centre](../research/global_formulation/compact_walls/projections.md#choosing-one-centre-near-a-diameter-endpoint)
allows the use of \(E>9917/10000\) in dimension nine and
\(E>9979/10000\) in dimension ten. These inequalities concern the
original chamber. A projected chamber uses its own lower bound.

For example, in the nine-dimensional \(E_7+I_2(7)\) case,
[projection off four incident normals](../results/compact_cw198_20261223.json)
gives a squared norm of at least \(239/250\) on the face.
This leaves strictly less than \(11/250\) on the perpendicular
four-space. The [ambient calculation](../results/compact_cw199_20261223.json)
uses that single bound at all the vertices and excludes both
orientations of the pair. The [audit](../results/compact_energy9audit20_20261223.json)
records the exclusion once. Only a complete cover of the incident
types can give the strict contradiction in the global LP.

## Current manuscripts

| Manuscript | PDF | TeX source |
|---|---|---|
| Dimension bounds 57 / 17 / 15 | [45 pages](../arxiv/hyperbolic_coxeter_dimension_bounds/main.pdf) | [main.tex](../arxiv/hyperbolic_coxeter_dimension_bounds/main.tex) |
| Sharp right-angled dimensions 8 / 4 | [6 pages, 2 figures](../arxiv/sharp_dimension_bounds_8_and_4/main.pdf) | [main.tex](../arxiv/sharp_dimension_bounds_8_and_4/main.tex) |
| On the second smallest ideal right-angled hyperbolic four-polytope | [18 pages, 5 figures](../arxiv/ideal_four_dimensional_volume_and_structure/main.pdf) | [main.tex](../arxiv/ideal_four_dimensional_volume_and_structure/main.tex) |
| Linear programming certificates for dimension bounds of hyperbolic Coxeter polytopes | [74 pages](../arxiv/linear_programming_dimension_bounds/main.pdf) | [main.tex](../arxiv/linear_programming_dimension_bounds/main.tex) |

The concise article contains the main geometric arguments; its
[GitHub proof catalogue](../arxiv/hyperbolic_coxeter_dimension_bounds/ADDENDA.md)
locates the full case proofs, computational proofs and reproduction records.
The [complete dimension proof addendum](../manuscripts/addenda/dimension_bounds_20261030/main.pdf)
has 76 pages of main exposition and complete
proof appendices from page 77. Parts I/IV prove finite volume 57; Parts II/V
prove compact 17; Parts III/VI prove arithmetic compact 15, using the compact
theorem within the same document. The appendices supply necessary case proofs.
The [contents guide](../arxiv/DIMENSION_BOUNDS.md) identifies their locations.

The [LP companion](../arxiv/linear_programming_dimension_bounds/README.md)
uses a vertex of maximum height. By Lemmas 3.1–3.2, a least counterexample
has dimension 22, 23, 24 or 25. Lemma 3.4 supplies simultaneous comparisons
covering the finite and ideal cases. A polytope would give a strictly
positive gap. The largest certified upper bound is zero. Section 3
therefore gives **21**, attained by the Borcherds chamber.

Sections 4–6 recover **17** and **15**. Local theorems exclude 167 classes.
In the remaining 678 compact and 72 additional arithmetic classes, lower
bounds on disjoint supports sum to at least one. Lean checks these sums
against the catalogue under the stated geometric premises.
[Witnesses](../repro/lp_dimension_bounds/disjoint_supports.json) ·
[Verification guide](../repro/lp_dimension_bounds/README.md) ·
[Proof map and edition history](../manuscripts/linear_programming_dimension_bounds/README.md)

Each source folder also contains its matching `main.pdf`, beside `main.tex`,
`references.bib` and the generated
`main.bbl`, with figures inline. Standard pdfLaTeX and BibTeX, or
`latexmk -pdf main.tex`, build the paper without Python. The
[current release manifest](../release/manifest.json)
binds the exact sources, bibliographies, PDFs and build receipts. Compilation and source-assembly
review add no new mathematical or Lean execution.
The three earlier four-step pdfLaTeX/BibTeX builds passed with zero TeX or BibTeX
warnings, no undefined references or citations, and Type 1 fonts.
The LP submission has separate build and package entries in that manifest.

## Verification boundaries

The [current 57/17/15 companion](../repro/dimension_bounds/README.md) maps the
article's propositions to complete proofs, checkers, inputs and selected Lean
declarations. It identifies public-checkout routes separately from
bulk-dependent regeneration. Historical catalogue identifiers retain their
original edition selections.

“Internally reviewed” means a complete written argument, a source-bound review
by another author and root acceptance. It does not mean external refereeing,
complete computational regeneration or a formalization of the whole geometry.

| Result | Written and computational evidence | Conditional Lean scope and remaining inputs |
|---|---|---|
| Finite-volume dimension 21, working revision | [Exact arithmetic](../results/section_final_independent_20261222.json) checks 5,706 systems from the [geometric reductions](../research/global_formulation/section_results.md). | No Lean claim for §3. Lemmas 3.1–3.4 derive the geometry and identify the pinned calculations. |
| Finite-volume dimension 57 | Complete argument; [259-unit current-rule conjunction](../results/finite57_current_rule_release_completion_20261025.json), including all 64 selected application shards, covers 28,028 maps, 12,518 nonunit applications and 83 prefixes. [Reproduction and proof map](finite_volume57_reproduce.md). | Selected kernels check internal deductions. Geometric statements, native classifications and specified inherited finite data remain inputs. This is not a fresh combined replay of the historical 146-job inventory or full transitive regeneration. |
| Compact dimension 17 | Complete geometric case proofs and global composition; [proof map](compact17_consolidated_proof_map_20261025.md). | [Two modules compiled and separately axiom-audited](../results/compact17_targeted_lean_completion_20261025/manifest.json): seven scalar and three composition declarations. Geometry, analytic estimates, coefficient funding and complete inventories remain explicit premises. |
| Compact arithmetic dimension 15 | Complete field reduction, four computed propositions, final dyadic exclusion and global composition; [dependency map](compact_arithmetic_consolidation_proof_map_20261025.md). | [Fourteen dyadic declarations compiled and separately audited](../results/lean_quadratic_dyadic_triple_verification_20261023/manifest.json). Number fields, geometric realization and the named computed outputs remain external inputs. |
| Right-angled dimensions 8 / 4 | Complete projection, tensor and ideal-equality arguments; two exact script checks. [Proof map](right_angled_sharp_dimensions_publication_proof_map_20261021.md). | Selected projection/height/tensor/count kernels, with 30 audited declarations and a separately recorded five-declaration regular-cell supplement. Actual geometry and the cited code, facet and rigidity theorems remain inputs. |
| Second ideal four-volume and unique double | Complete gap, equality-spectrum and recognition arguments; four exact model/incidence/root checks. [Proof map](ideal_ra4_volume_and_structure_proof_map.md). | The selected ideal kernel has eight audited declarations. Actual cuts, topology, recognition, gluing and published classifications remain written or literature inputs. The chain theorem has its stated facet-spectrum hypothesis. |

Finite57's 25 bounded replacement PASS units and the other 111 inherited
script-command records retain their original scopes; the core eleven is
unchanged. The [current-rule reproduction guide](finite_volume57_reproduce.md)
distinguishes these records from the 259-unit application conjunction. A source
hash, a saved output, a written review and an actual checker execution establish
different things. Failed and deferred attempts remain in their dated records.

The arithmetic proof uses the published golden-lattice theorem at its literal
lattice, full reflection-group and dimension scope. Its
[primary-source authentication](bugaenko_golden_lattice_cutoff_authentication_20261026.md)
is complete; that theorem remains an external mathematical input. The full
invariant-lattice argument and four computed propositions remain necessary.

Lean verifies the internal implications from the hypotheses listed in each
logic map. Printed foundational axiom lists do not enumerate ordinary theorem
parameters. The [formal guide](../formal/README.md) identifies the separate
compilation and actual axiom-audit records; no complete geometric Lean proof
is claimed.

## Volume results and reproduction

The ideal-volume article proves that the second distinct volume is 8π²/3,
uniquely attained by the reflected double of the regular ideal 24-cell. Its
separate chain theorem applies to octahedral and doubled-octahedral facets;
it is not a decomposition theorem for arbitrary ideal four-polytopes.

The [compact RA4 source](../manuscripts/compact_ra4_volume_constraints.tex)
and [proof map](compact_ra4_volume_constraints_reproduce_20261019.md) provide
supporting constraints. The [Guo–Zheng preprint](https://arxiv.org/abs/2610.33053)
establishes the compact 120-cell facet and volume minima. A compact
second-volume classification remains open here.

The [submission guide](arxiv_submission_editions_20261028.md),
[reproduction entry](../repro/README.md) and
[computational proof contract](computational_proof_contract.md) explain the
algorithms, required outputs and serial execution commands. The
[public-data guide](../repro/PUBLIC_DATA.md) states which inputs are available;
no asset from the separate 936-file/33-archive bulk collection has been uploaded.
Preparing the current sources and documentation did not rerun mathematical
workers or Lean modules.
