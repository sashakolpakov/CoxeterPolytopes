# Coxeter Polytopes

[![Paperlane Lean: builds](https://pragyaangaur.dev/Paperlane/lean/sashakolpakov/CoxeterPolytopes.svg)](https://pragyaangaur.dev/Paperlane/lean/sashakolpakov/CoxeterPolytopes.html)

Hyperbolic Coxeter dimension bounds, right-angled volume problems, exact
certificates and selected Lean verification.

**[Read the detailed documentation](https://sashakolpakov.github.io/CoxeterPolytopes/)**
· [PDFs and editions](manuscripts/README.md)
· [Submission packages](arxiv/SUBMISSION.md)
· [Reproduction](repro/README.md)
· [Formal logic](formal/README.md)

## Linear programming dimension bounds

The [74-page LP manuscript](arxiv/linear_programming_dimension_bounds/main.pdf)
proves the sharp finite-volume bound **21** in
[§3, pp. 4–55](arxiv/linear_programming_dimension_bounds/main.pdf#page=4),
**17** for compact polytopes and **15** for compact arithmetic polytopes.

For finite volume, choose one vertex of maximum height. The same projection
inequality handles finite and ideal vertices. Descent reduces the problem
to dimensions 22–25, where [5,706 systems of comparisons](research/global_formulation/section_results.md)
all give a nonpositive upper bound on a gap that must be positive.
[Lemmas 3.1–3.2](arxiv/linear_programming_dimension_bounds/main.pdf#page=4)
prove descent. [Lemma 3.4](arxiv/linear_programming_dimension_bounds/main.pdf#page=11)
derives the comparisons, including the wall eliminations and cusp cases.
The [symmetric LP](arxiv/linear_programming_dimension_bounds/main.pdf#page=53)
uses the same weights on the primal and dual sides.
Borcherds’ example attains 21. Independent author review of the revised
proof is pending.

For the compact bounds, local theorems exclude 167 of the 917 classes.
In each remaining class, lower bounds on disjoint sets of squared projection
norms sum to at least one. Lean checks the selected supports and rational
sums against the published catalogue at the stated geometric inputs.

The compact dimension-ten working argument excludes a chamber of any
facet count. Its earlier estimate \(\tanh^2 R\ge19/20\) holds for every
interior centre, where \(R\) is the greatest vertex distance. It guarantees
one interior centre near a diameter endpoint for which
\(\tanh^2 R>9979/10000\). Fixing that centre and a farthest vertex, the
geometric comparisons cover 30 vertex types and force \(\tanh^2 R\ge1\).
The scaled LP is exactly infeasible. The inherited geometric estimates
and their implementations still await independent author review.
[Dimension-ten argument](research/global_formulation/compact_ten_height_review.md) · [Exact LP check](results/compact_ten_height_source_review_20261225.json)

The descent argument places the *least* possible counterexample to the
compact bound of eight in dimension nine or ten. Together with the
dimension-ten argument, this leaves dimension nine for that proof. A
compact nine-dimensional example would raise the known lower bound to
nine. Sharpness at nine would also require excluding every higher
dimension.
[Least-counterexample reduction](research/global_formulation/README.md#why-only-two-unrestricted-dimensions-remain)

### Compact dimension nine remains open

The working argument covers **29 of 31** possible types at a selected
diameter endpoint. The [order-four exclusion](research/global_formulation/compact_nine_prism_results.md)
removes the last finite second opening at \(D_9\). Two types remain,
\(D_9\) with two pure disjoint openings and \(E_8+A_1\). Independent
author review of the geometric reductions is pending.

The immediate need is a geometric inequality covering the **whole pure
\(D_9\) branch**. With all mass on \(D_9\), [two exact witnesses](research/global_formulation/compact_nine_pure_results.md#the-entire-strict-interval)
interpolate to satisfy the current linear test for every admissible
diameter deficit. Reweighting those rows or adding restrictions confined
to \(E_8+A_1\) leaves this obstruction intact. The full SDP is undecided.

[Proof map and ways to help](research/global_formulation/README.md#repeating-the-energy-one-argument-in-dimension-nine) · [Verification status](docs/current_bounds_and_verification.md#compact-dimension-nine) · [Data availability](repro/PUBLIC_DATA.md)

### Earlier counting arguments

| Ambient dimension in the counting calculations | Proposed minimum facets | Proposed minimum vertices | Facet-count argument |
|---|---:|---:|---|
| Dimension 9 | 16 | [166](research/global_formulation/compact_angular_equal_nine.md) | [Excluding fifteen facets](research/global_formulation/compact_fifteen_exclusion.md) |
| Dimension 10 | 16 | [244](research/global_formulation/compact_angular_equal_union.md) | [Bounding the overlap of small facets](research/global_formulation/compact_angular_equal_union.md) |

These vertex minima come from proposed geometric proofs that still
need independent review. With the earlier minima of 164 and 240,
the selected LP maxima fell from \(1/132\) to \(1/164\) chambers
per vertex in [dimension nine](research/global_formulation/README.md#what-the-registered-gale-lp-proves-in-dimension-nine)
and from \(1/232\) to \(1/240\) in [dimension ten](research/global_formulation/README.md#checking-the-dimension-ten-gale-lp).
The [strengthened models](research/global_formulation/README.md#keeping-the-same-components-when-the-face-dimension-changes)
include the proposed 166 and 244 minima. The
[integer face counts](research/global_formulation/compact_angular_integer_growth.md)
also explain why those two maximizing solutions cannot come from chambers.
There is a second, shorter test. At each label-four ridge count
the facets perpendicular to both walls, then count the meeting
pairs among those facets. A [uniform packing bound](research/global_formulation/compact_angular_component_growth.md)
limits the second count to 537 times the first in dimension nine.
Both its \(1/164\) maximizer and its saved zero-chamber direction have a positive
second count and a zero first count.

The [exact checks](results/compact_agsegmentsv1_data_20261224.json)
also exclude adding any zero-chamber direction satisfying the
indicated count rows to either of these positive solutions.
The [packing inequalities](research/global_formulation/README.md#growth-with-no-upper-limit-on-facets)
also exclude the two saved directions themselves, using the same
formula for arbitrarily many facets. The LP still needs
a proof that **every** positive chamber count is impossible. The
[arithmetic obstruction](research/global_formulation/compact_bugaenko_extensions.md)
concerns specific extensions of Bugaenko's eight-dimensional example.
It plays no role in the unrestricted LP.

<details>
<summary>Compact LP and SDP experiments, exact checks and the higher-dimensional argument</summary>

| Ambient dimension | Exact minimum of \(E\) in the indicated LP and SDP |
|---|---|
| 9 | [\(9/10\)](research/global_formulation/README.md#the-angle-with-the-old-wall) |
| 10 | [\(19/20\)](research/global_formulation/README.md#using-one-actual-wall-for-all-its-contacts) |

The earlier angle constraints allowed [mixtures of incompatible wall data](research/global_formulation/README.md#a-solution-that-survives-the-additional-inequalities).
The stronger calculation keeps one distance for each distinct opposite
wall and checks all contacts with the same centre before averaging.
In dimension ten it gives the arbitrary-centre input \(\cosh^2 R\ge20\)
used to choose the centre for the final energy-one comparison.
[Selection of the centre](research/global_formulation/compact_ten_height_review.md#the-choice-available-in-every-hypothetical-chamber)
A [single LP for all incident types](research/global_formulation/README.md#one-centre-for-every-edge)
asks each edge to recover the same centre and second moments.
The initial optima equal the estimates obtained by choosing a
centre near a diameter endpoint. The [variance test](research/global_formulation/compact_wall_transport.md)
and [joint contact test](research/global_formulation/compact_contact_spectrum.md)
separate several explicit optima. New assignments attain the
same minima in both the LP and the SDP. Even after the
[polygon inequalities](research/global_formulation/compact_polygon_heights.md)
the LP still allows a shift in the mean half tangents that
restores the same minima.

For the [conditional edge LP](research/global_formulation/README.md#what-remains-free-after-specifying-the-edge-lengths)
in dimension nine the same value is again attained exactly.
The [angular LP](research/global_formulation/compact_angular_model.md)
sums the corner angles about one projected centre per polygon.
The [simplex constraints](research/global_formulation/compact_angular_groups.md)
reduce the verified maximum in dimension nine from
[0.904754](results/compact_distance_20261223/n9/ang1lp/soplex/original_check.json)
to [0.792906](results/compact_distance_20261223/n9/grp1lp/soplex/original_check.json),
rounded. This objective is positive for every actual chamber.
With the [group constraints](research/global_formulation/compact_angular_network.md)
the [rational upper bound](results/compact_distance_20261223/n9/nt1lp/cover1/result.json)
is \(0.578571274903\). A [smaller LP for the multipliers](research/global_formulation/README.md#choosing-more-rows-for-an-exact-certificate)
uses violations of the original constraints to choose which multipliers
to vary independently. Exact checks on the full inputs give
[\(\max\sigma<0.46524216\) in dimension nine](results/compact_distance_20261223/n9/more1lp/grid1/result.json)
and [\(\max\sigma<0.51481461\) in dimension ten](results/compact_distance_20261223/n10/sur1lp/gen2/result.json).
Both intervals start at zero. These angular LPs would require an upper
bound of zero to exclude a chamber. The
[opposite-point test](research/global_formulation/README.md#why-opposite-points-need-to-share-the-entering-walls)
explains why testing each face separately can miss the obstruction.
The [face constraints](research/global_formulation/compact_angular_surplus.md)
use the number of facets in excess of the dimension. Passing to a
facet reduces this count by exactly the number of facets disjoint
from it. The [next constraints](research/global_formulation/README.md#sharing-edge-and-polygon-measurements)
require the two ends of each edge and the corners of each polygon
to agree on shared measurements. Neither construction adds LP variables.
The [earlier count certificates](research/global_formulation/README.md#counting-the-whole-chamber)
give at least 78 vertices in dimension nine after using parity,
and 116 in dimension ten. A proposed [count of edges entering a facet](research/global_formulation/compact_angular_sections8.md#how-disjoint-facets-constrain-the-next-two-dimensions)
raises these necessary counts to **120 and 212**. It uses the
[eight-face argument](research/global_formulation/README.md#which-eight-faces-can-occur)
that also gives at least 14 and 16 facets respectively. A lower
bound on the vertex count cannot by itself exclude a chamber.
The [two enlarged LPs](research/global_formulation/README.md#from-edge-lengths-to-ordinary-face-counts)
use the same vertex and face counts in the edge and angle constraints.
Both passed the exact check that all earlier constraints are retained.
The [volume comparison](research/global_formulation/README.md#closing-the-comparison-at-polygons)
uses one height function on a face and its boundary. On a polygon,
the endpoint contributions along its edges link its area to the
wall measurements at its vertices. The [positivity test](research/global_formulation/compact_angular_positive.md)
asks whether the counts, volumes and energy integrals required
of a chamber can all be positive at once.
The [facet equations](research/global_formulation/README.md#passing-from-a-face-to-its-facets)
track which edges span triangles when passing from each face
to its facets. The same flags give a lower bound for volumes
from the heights of the walls at a vertex.
The [reconstruction formulas](research/global_formulation/compact_angular_partition_projection.md)
recover the partitions containing singletons and the ordinary
counts of odd-dimensional faces. The [incenter argument](research/global_formulation/compact_inradius_moments.md)
uses one inscribed ball to bound the heights of all walls at once.
The [matrix comparison](research/global_formulation/compact_angular_face_moments.md)
keeps these same wall products when counting a face inside another.
An independent [corner simplex estimate](research/global_formulation/compact_angular_ears.md)
gives a lower bound on volume per vertex from the lengths of
incident edges.
The [dimension-nine reduction](research/global_formulation/README.md#one-length-at-the-two-ends)
leaves 86,259 variables. The [row selection](research/global_formulation/README.md#which-comparisons-reach-the-first-lp)
keeps all five new families in the first positivity test.
Two positivity trials and three separate comparisons gave
no exclusion certificate.
The [rational repair](research/global_formulation/README.md#repairing-a-comparison-with-the-original-inequalities)
first verified a bound of 0.809026 on the mean squared hyperbolic
secant of the distances from the incenter to the vertices in
dimension nine. The [direct area estimate](research/global_formulation/README.md#area-from-one-projected-polygon)
uses the increase of each interior angle under Klein projection.
The [disjoint-facet count](research/global_formulation/compact_angular_min_vertices.md)
gives proposed minima of 130 vertices for a nine-chamber with
14 facets and 144 for one with more. The [polygon inequalities](research/global_formulation/compact_angular_jensen.md)
compare ordinary corner counts and squared heights at the same incenter.
The [combined calculation](research/global_formulation/README.md#what-the-combined-inequalities-imply-in-dimension-nine)
lowers the mean bound to 0.808481 and checks the 130-vertex inequality
on the full list of original coordinates. The upper bound on
normalized vertex mass drops to 0.456953.

In dimension ten the proposed [count of small faces](research/global_formulation/compact_angular_small_facets.md)
gives at least **226 vertices**. The [joint model](research/global_formulation/README.md#small-faces-and-active-ridges-in-dimension-ten)
also counts ridges of labels three and five using a single graph
on the facets. The [checked distance inequality](results/compact_distance_20261223/n10/small1lp/ratio1/result.json)
puts the mean of \(1/\cosh^2 d(o,p)\) below 0.783243 for an
incenter \(o\). A [separate extension](research/global_formulation/README.md#stronger-counts-and-geometric-comparisons)
proposes at least 132 vertices in dimension nine and 232 in
dimension ten. Its geometric comparisons passed the example check
in dimension eight. The [shared edge constraints](research/global_formulation/README.md#sharing-heights-between-the-two-ends-of-every-measured-edge)
give both ends of each measured edge a common projection height
and compare directions in different components at the same vertex.
The [checked dimension-nine inequality](research/global_formulation/README.md#exact-reduction-of-the-shared-edge-model-in-dimension-nine)
lowers the upper bound on normalized vertex mass to 0.456725.
The selected count rows still allow fourteen facets. An
[exact check of the trial point](research/global_formulation/README.md#counting-the-same-vertex-at-every-rank)
shows why the next LP uses one partition of the dimension at
each vertex. A [new inradius argument](research/global_formulation/compact_angular_contact_floor.md)
proposes \(\sinh^2 r_P\ge 1/70\) for compact chambers in every
dimension at least nine. With these comparisons the upper bounds on
normalized vertex mass fall to [**0.434819** in dimension nine](research/global_formulation/README.md#the-radius-of-the-same-ball-at-every-vertex)
and [**0.426723** in dimension ten](research/global_formulation/README.md#correcting-the-multipliers-in-dimension-ten).
Both rational identities have been checked on the full LP inputs.
The next [edge comparisons](research/global_formulation/README.md#pricing-the-common-walls-of-an-edge)
use the ranks of the walls shared by both endpoints and add
no variables for those comparisons. Tracking [which components
survive the exchange](research/global_formulation/README.md#when-a-retained-component-has-to-come-from-another-branch)
rejects a saved trial in 127 comparisons where the corresponding
rank inequalities passed. A [joint comparison of the two endpoints](research/global_formulation/README.md#what-the-two-endpoints-measure-in-common)
also uses one inverse height for every component at a vertex.
The [even-face comparison](research/global_formulation/README.md#what-the-sides-tell-us-about-the-interior)
uses the same center on faces of dimensions two, four, six and eight.
Direct integration along polygon sides certifies the last seven
of 705 checks on the eight-dimensional example. The saved
dimension-nine trial violates 166 of 848 proposed inequalities
and some earlier constraints. It satisfies all 300 additional
[side-length and sector comparisons](research/global_formulation/README.md#how-much-of-a-polygon-side-is-left)
and the 462 comparisons obtained by shortening the two incident sides.
It fails two of the five proposed [enclosing-ball and diameter comparisons](research/global_formulation/compact_angular_contact_balance.md).
These count the possible endpoints and the energy shared by a pair.
The [diameter argument](research/global_formulation/README.md#what-the-two-ends-of-a-diameter-force)
requires at least four vertices of the eligible types. In both
dimensions the selected count LP still admits positive chamber
count for any fixed increase in the four face minima. The exact
maxima with the proposed four counts at unit vertex count are
**1/132** and **1/232**. A separate [fourteen-facet
argument](research/global_formulation/compact_angular_fourteen.md)
would require at least **15 facets and 144 vertices** in dimension
nine. It rules out the facet count of the first maximizing point.
The proof awaits review and leaves larger facet counts open.
The [dimension-nine extension](results/compact_distance_20261223/n9/enclosure1lp/result.json)
keeps every parent constraint and adds 1,626 inequalities, including
comparisons that use the common projection onto each edge.
The [marked-face comparisons](research/global_formulation/README.md#counting-one-maximum-for-each-marked-face)
reject the earlier numerical trial. A direct polygon calculation
finds 41 violations using only coordinates the trial assigned.
The [Gale tests](research/global_formulation/compact_angular_gale_stars.md)
recover all 31 vertices of the six-dimensional control. Counting
[unions of facets](research/global_formulation/README.md#counting-the-union-of-two-facets)
would raise the required vertex counts to **164 in dimension nine**
and **240 in dimension ten**. These cut off both earlier count
maximizers. The [new upper bound](results/compact_distance_20261223/n9/gale2lp/gain1/result.json)
on vertex mass divided by total squared height in dimension nine
is approximately \(0.4348179074\). It remains positive.
The geometric inputs to this counting argument await independent review.

The [projected
edge directions](research/global_formulation/compact_angular_signs.md)
give a polygon constraint for all facet counts. The
[two local tests](research/global_formulation/README.md#why-the-two-weights-stop-working)
explain why adjusting the ratio of the two weights used in higher
dimensions cannot suffice in dimension nine. Counting shared wall
contacts corrects the sign in both tests. These proposals await
independent geometric review.

In dimensions 11 and 12, a least counterexample would have only
labels two and three at meeting walls. The same
[angular LP with edge distances](research/global_formulation/README.md#exact-angular-certificates-in-dimensions-eleven-and-twelve)
has exact maximum zero in both dimensions. Separate integer checks
cover all columns in [dimension 11](results/compact_arc1n11slim2_data_20261223.json)
and [dimension 12](results/compact_arc1n12slim2_data_20261223.json).
The [same angular comparison](research/global_formulation/README.md#one-angular-comparison-from-dimension-eleven-on)
works at every \(n\ge11\) after descent. Its corner charge is
\((1+e)/5\) for bond indicator \(e\) and the edge weight is \(1/2\).
A [single rule](research/global_formulation/compact_angular_profile.md)
gives [570 exact checks](results/compact_agties1_data_20261223.json)
in dimensions 11 through 31. The
[direct estimate](research/global_formulation/compact_angular_tail.md)
from 32 on needs no table of ranks. A shorter alternative uses
the [two-row count](research/global_formulation/README.md#the-two-rows-that-cover-infinitely-many-ranks)
from 13 on. Independent geometric review is pending.

The [test at one](research/global_formulation/README.md#the-strict-test-at-one)
tracks which cases are excluded for one centre close to a diameter
endpoint. It lists every unresolved incident type.
The [radius calculations](research/global_formulation/README.md#the-strict-test-at-one)
give proposed lower bounds on \(\tanh^2 R\) of \(143/200\), \(4/5\)
and \(17/20\) in dimensions six, seven and eight respectively. These
control how far the centre can lie from a Coxeter face.

</details>

[TeX source](arxiv/linear_programming_dimension_bounds/main.tex) ·
[Proof map and editions](manuscripts/linear_programming_dimension_bounds/README.md) ·
[Exact certificates and reproduction](repro/lp_dimension_bounds/README.md) ·
[LP reading guide](notes/lp/LP_READING_GUIDE.md)

## Reviewed bounds

The [45-page geometric article](arxiv/hyperbolic_coxeter_dimension_bounds/main.pdf)
gives the reviewed bounds **57 / 17 / 15**. Its
[proof catalogue](arxiv/hyperbolic_coxeter_dimension_bounds/ADDENDA.md)
locates the full cases in the [565-page supplement](manuscripts/addenda/dimension_bounds_20261030/main.pdf).
The [reproduction and Lean companion](repro/dimension_bounds/README.md)
links each technical proposition to its proof, inputs and verification records.

| Class | Largest published example | Prior bound | Repository ceiling |
|---|---:|---:|---:|
| General finite volume | 21 | 995 (Prokhorov), 81 ([Guo–Zheng preprint](https://arxiv.org/abs/2611.01795)) | **57** |
| General compact | 8 | 29 | **17** |
| Compact arithmetic | 8 | 29 | **15** |
| Noncompact arithmetic | 21 | 21 | **21**, published and sharp |
| Right-angled finite volume | 8 | 12 | **8**, internally sharp |
| Entirely ideal right-angled | 4 | 6 | **4**, internally sharp |
| Compact right-angled | 4 | 4 | **4**, published and sharp |

Repository improvements are internally reviewed written arguments at their
[stated inputs](docs/manuscript_assumptions.md). Selected Lean kernels verify
conditional internal logic; the entire geometry is not formalized. There is
no new polytope example. The published golden-lattice theorem used by
arithmetic 15 now has a [primary-source check](docs/bugaenko_golden_lattice_cutoff_authentication_20261026.md).
Arithmetic reflection lattices automatically admit the quadratic-form model.

## Papers and verification

The four [manuscripts](arxiv/README.md) belong to three paper families.
Alongside the two dimension papers are
[sharp right-angled dimensions 8/4, 6 pages](arxiv/sharp_dimension_bounds_8_and_4/main.pdf)
and [second ideal four-volume, 18 pages](arxiv/ideal_four_dimensional_volume_and_structure/main.pdf).
Each PDF sits beside its source. The [release index](release/manifest.json)
and [edition guide](docs/arxiv_submission_editions_20261028.md) identify
the current files and earlier editions.

The ideal RA4 paper treats the second volume and its unique double, and a
restricted 24-cell chain theorem. The compact RA4 paper proves constraints;
the compact 120-cell facet and volume minima are established in the
[Guo–Zheng preprint](https://arxiv.org/abs/2610.33053). The compact second-volume
problem remains outside this repository's proved results.

Inspect verification plans without launching proof jobs:

```sh
python3 -B scripts/verify_manuscript.py --list
python3 -B scripts/verify_manuscript.py finite57 --mode core --plan
```

Actual execution is serial and monitored. Bulk research assets are not
uploaded; [availability and exact replay limits](repro/PUBLIC_DATA.md) are
explicit. The documentation separates source review, computation, Lean,
PDF compilation and publication evidence.

The [repository map](docs/repository_layout.md) separates manuscript sources,
local upload archives (`dist/`), release metadata, proof records (`results/`),
and audits. Historical publication staging is compressed with verified byte
restoration; recorded scientific inputs retain their original paths.

The [LP documentation](notes/lp/README.md) identifies the geometric inputs,
exact projection checks and compact certificates for the working revision.

A separate [global LP/SDP research formulation](notes/lp/global_formulation.md)
uses shared Gram data and common incidence marginals. The earlier
dimension-57 calculation has an exact feasible point in the
[shared-cusp model](results/global_shared_cusp_independent/result.json).
Later local experiments found exact feasible points for projected LPs. The
full strengthened SDP remains open. The [research guide](research/global_formulation/README.md)
describes the published models and their verification procedure.
