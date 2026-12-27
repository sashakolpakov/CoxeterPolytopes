# Diameter pairs and exact SDP checks in compact dimension nine

## A necessary bound on every pair

Assume the [marked endpoint reductions](compact_surviving_openings.md),
the [seven-dimensional radius estimate](compact_d9_second_bond_gap.md#projection-onto-the-physical-ridge)
and the inherited geometric inputs to the [diameter argument](compact_jung_contact_gap.md).
Then a [selected diameter pair](compact_diameter_pair.md) in a hypothetical
compact Coxeter nine-polytope satisfies
\[
 d^2=\cosh^2\Delta>375/2,\qquad 0<D=\operatorname{sech}^2\Delta<2/375.
\]
This is a working result pending independent author review. It leaves
arbitrarily small positive deficits outside this exclusion.

For an \(E_8+A_1\) endpoint the [two exceptional frames](compact_pair_deficit.md)
and [mixed frames](compact_mixed_overlap.md) give the result.
The remaining argument uses both \(D_9\) frames. Suppose \(d^2\le375/2\).
At each end at least one wall among 1 through 3 and one among 5
through 9 must be missing from the other frame. The
[overlap bound](compact_d9_overlap.md) leaves at most four missing.
In particular the number missing at each end is the same and is
2, 3 or 4. These statements apply to the original walls regardless
of how many other facets the polytope has.

Identify the shared walls by a bijection preserving their unit Gram.
After exchanging the two leaves independently and switching endpoints,
the [first check](compact_common_frames.md) tests all such bijections.
The [second check](compact_common_frames_refined.md) reopens the full
contact intervals for each unfinished bijection. It uses the spatial
product of two normals in the opposite frame, the first closing wall
at that endpoint, the radius of a heavy ridge and the exclusion of
singular positive semidefinite subdiagrams. Every unbounded dotted
label is covered by the initial height estimate. The counts below
refer to identifications visited, with no claim of nonisomorphism.

| Missing per end | Common walls | Tested | Excluded in first check | Additional exclusions | Remaining |
|---:|---:|---:|---:|---:|---:|
| 2 | 7 | 108 | 104 | 4 | 0 |
| 3 | 6 | 1,130 | 1,125 | 5 | 0 |
| 4 | 5 | 4,666 | 4,664 | 2 | 0 |
| Total | | 5,904 | 5,893 | 11 | 0 |

The [initial receipt](../../results/compact9_common_frames1_20261226.json)
retains the eleven unfinished identifications. The
[refined receipt](../../results/compact9_common_frames2_20261226.json)
binds the first one by digest and records each exclusion. The two
watchdog records give the [initial command](../../results/compact9_pair_frames_run_20261226.json)
and [refined command](../../results/compact9_pair_refined_run_20261226.json).
Thus the assumed short diameter is impossible under the stated inputs.

Separate geometric arguments discuss [two deletions](compact_d9_two_deletions.md),
the two remaining three-deletion patterns with [both leaves](compact_d9_three_leaf_pair.md)
or [two stems](compact_d9_three_stem_pair.md), and the
[four-deletion reduction](compact_d9_four_deletions.md) with its
[shared paths](compact_d9_five_shared.md). These supplementary arguments
are independent of the interval calculation and await review.

## The model actually sent to SDPA

The [registered extension](../../results/compact_distance_20261223/n9/circuitPair1sdp/result.json)
was frozen before the two-frame check above. It keeps every variable,
equation and cone of the 132,991-cone model. Its
[eleven new inequalities](compact_circuit_pair_rows.md) cover all eight
\(E_8\) directions, the long tip and two estimates on the endpoint
average. With \(\kappa=2/375\), \(\eta=10000/1212201\),
\(m=N_{D9}\), total deficit \(D=1-\sum_I E_I\) and the original
squared radius coordinate \(t\), the last two read
\[
 D\le\kappa+(\eta-\kappa)m,\qquad
 t\ge 1/\kappa-(1/\kappa-1/\eta)m .
\]
The precise source of \(\eta\) is the [quantitative Jung estimate](compact_jung_contact_gap.md)
and its [original cone](compact_contact_jung_formulation.md).
The new common-frame argument strengthens these to \(D<\kappa\)
and \(t>1/\kappa\) on actual pairs of **all** types. This improvement
does not enter the frozen model for \(m>0\).

The [fixed point](../../results/compact_distance_20261223/n9/circuitPair1sdp/warm1/result.json)
has 1,842 free coordinates and 27,934 cones. The
[independent replay](../../results/compact_distance_20261223/n9/circuitPair1sdp/verified1/result.json)
recovers all 17,349 coordinates. The
[conditioned preflight](../../results/compact_distance_20261223/n9/circuitPair1sdp/ready1/solver_ready.json)
binds 26,710 scalar and 1,224 matrix blocks. The
[SDPA checkpoint](../../results/compact_distance_20261223/n9/circuitPair1sdp/native1/result.json)
stopped at a small step. The [recovery attempt](../../results/compact_distance_20261223/n9/circuitPair1sdp/recovery1/result.json)
failed the exact primal and separating-certificate checks. The native
objective is an auxiliary margin. Deficit values below come directly
from rational assignments to the original variables.

## Exact endpoint assignments

At \(m=0\) the deficit row gives \(D\le 2/375\).
The [attaining point](../../results/compact_distance_20261223/n9/circuitPair1sdp/pureE8Cap1/original_point.exact.json)
and its [verification record](../../results/compact_distance_20261223/n9/circuitPair1sdp/pureE8Cap1/result.json)
give equality. The checker evaluated all 12,375 original equations,
127,296 scalar cones, 5,294 zero matrices and 412 remaining matrices,
then repeated the tests after reloading the written point. This is
the exact maximum in the pure \(E_8+A_1\) section. An actual chamber
cannot attain this value under the geometric inputs above.

For a strict test the [second point](../../results/compact_distance_20261223/n9/circuitPair1sdp/pureE8Fit1/original_point.exact.json)
has \(D=1/200\) and \(t=200\). Its
[double replay](../../results/compact_distance_20261223/n9/circuitPair1sdp/pureE8Fit1/result.json)
has positive slack on **all eleven** added rows. The two diameter
slacks are \(1/3000\) and \(25/2\). Both pure \(E_8+A_1\) points
were recovered by [fixing a rational target](../../scripts/fit_compact_circuit_deficit.py).

The [pure \(D_9\) assignment](../../results/compact_distance_20261223/n9/circuitPair1sdp/pureD9Cap1/original_point.exact.json)
attains \(\eta\), the global upper bound. The
[recovery code](../../scripts/fit_compact_circuit_d9.py) verifies that
the original scalar cone named `all_center_nine_contact_diameter_gap` is
exactly \(10000-1212201D\). The [exact check](../../results/compact_distance_20261223/n9/circuitPair1sdp/pureD9Cap1/result.json)
passes 127,296 scalar cones, 5,108 zero matrices and 598 other matrices
in addition to the 12,375 equations. It also repeats the full check
on the saved point. The angular support choices were used only to
construct this one witness.

### The exact dependence on endpoint mass

Let \(x_E,x_D\) be the two attaining points. For every \(m\in[0,1]\),
the common-coordinate assignment \((1-m)x_E+m x_D\) obeys all
original affine equations and positive semidefinite conditions by
convexity. Its \(D_9\) mass equals \(m\). Both diameter rows vanish
at both endpoints and hence along this whole segment. Thus the
**same** assignment simultaneously attains
\[
 \max_{N_{D9}=m} D=(1-m)\kappa+m\eta,\qquad
 \min_{N_{D9}=m} t=(1-m)/\kappa+m/\eta .
\]
The eleven rows exclude both saved pure \(E_8+A_1\) assignments of
the parent, including its displayed maximizer. The global optimum
remains unchanged. For \(0<m<1\) the two
displayed values have product
\(1+m(1-m)(\eta-\kappa)^2/(\eta\kappa)>1\). They cannot describe
one physical diameter. The common-wall argument above excludes
the **entire maximizing segment**, including both pure ends, without
assuming equality in the radius block.

## What remains at strictly smaller deficits

The [interpolation argument](compact_circuit_interpolation.md) proves a
stronger statement for the same frozen model. For **every**
\(0<D\le2/375\) and \(0\le m\le1\), exactly the radii \(t\ge1/D\)
are feasible. For arbitrary \(m\) and variable radius, the admissible
deficits are exactly
\[
            0<D\le(1-m)(2/375)+m(10000/1212201).
\]
The upper endpoints were established above. To reach arbitrarily small
positive values, first remove the radius coordinate from the
interpolation and verify the two limiting assignments on the remaining
constraints. The first [exceptional-end attempt](../../results/compact_distance_20261223/n9/circuitPair1sdp/pureE8Limit1/result.json)
failed the exact budget inequality. Imposing equality there during
candidate recovery gives the checked
[exceptional-end limit](../../results/compact_distance_20261223/n9/circuitPair1sdp/pureE8Limit2/result.json)
and [fork-end limit](../../results/compact_distance_20261223/n9/circuitPair1sdp/pureD9Limit1/result.json).
The zero radius entries are placeholders. Zero deficit is infeasible.

The [interpolation check](../../results/compact9_circuit_interpolation1_20261226.json)
verifies the coefficients of all three radius blocks and both limiting
assignments on the other 132,999 cones. The
[recorded command](../../results/compact9_pair_interpolate_run_20261226.json)
selects the second exceptional-end limit with `--e8 pureE8Limit2`.
The proof restores those three
blocks at every positive deficit in the stated interval. As a separate
check, the [mixed rational example](../../results/compact9_circuit_interpolation1_20261226_mixed.exact.json)
at \(D=1/1000,\ m=1/2,\ t=1000\) passes all 12,375 equations,
127,296 scalar cones, 4,700 zero matrices and 1,006 other matrices.
Consequently even a stronger finite lower bound on the diameter alone
would leave feasible endpoint data for all mixtures. The existence of
a compact chamber in dimension nine remains open.

Strictness in the new comparisons also survives throughout the open
interval. In the exceptional section interpolate the coordinates other
than \(t\) first from the limit to the point at \(1/200\), then from
that point to the one at \(2/375\). At each \(0<D<2/375\) the point
at \(1/200\) has positive weight, so all nine new axis inequalities
are strict. Restore \(t=1/D\) as in the proof, then mix at the same
deficit with the pure \(D_9\) data. The nine strict slacks persist
whenever \(m<1\). The two diameter rows are strict for all \(m\)
in this range of deficits.

## Joint moments in the larger model

The [contact-Jung model](../../results/compact_distance_20261223/n9/contactJung1sdp/result.json)
has 54,369 variables, 17,249 equations and 237,293 cones. It retains
additional joint moments. The [scalar projection](compact_scalar_gram_projection.md)
explains the relationship to the smaller model before the later
inequalities were added. The two current systems have different
constraint families. Interpolation in one gives no extension to the
other.

Three recovery runs used the larger model's own
[verified input](../../results/compact_distance_20261223/n9/contactJung1sdp/ready1/solver_ready.json).
They restricted the candidate search to pure \(E_8+A_1\) data and
allowed the other scalar observations to vary. The initial linear
point supplied a starting vector only. Exact substitution, separate
completion of reciprocal moments and removal of duplicate matrices
left 8,938 numerical coordinates. Every candidate was reconstructed
in the original 54,369 variables.

| Recovery method | Original scalar inequalities violated | Most negative original scalar slack, approximate |
|---|---:|---:|
| [Affine and cone projections](../../results/compact_distance_20261223/n9/contactJung1sdp/pureE8Full1/result.json) | 262 | \(-2.05\cdot10^{-6}\) |
| [Corrections using negative eigendirections](../../results/compact_distance_20261223/n9/contactJung1sdp/pureE8Polish1/result.json) | 262 | \(-2.05\cdot10^{-6}\) |
| [Local rescaling](../../results/compact_distance_20261223/n9/contactJung1sdp/pureE8Local1/result.json) | 258 | \(-3.68\cdot10^{-7}\) |

The last candidate passes the original equations and has positive
deficit, approximately \(0.00338318\). The most negative scalar
is `diameter_contact_E8_1_E8_1_remote_right_0_exposure_axis_4`.
All three runs stopped exact checking after the scalar failures.
The [numerical diagnostics](../../results/compact_distance_20261223/n9/contactJung1sdp/pureE8Local1/progress.jsonl)
also show negative eigenvalues in the 101-dimensional diameter moment
matrix and the 124-dimensional joint matrix with the third vertex.
These results reject the particular candidates. Feasibility of this
larger SDP remains undecided.

The [projection run](../../results/compact9_pair_full_run_20261226.json),
[correction run](../../results/compact9_pair_polish_run_20261226.json) and
[local run](../../results/compact9_pair_local_run_20261226.json) record
the actual commands and resource limits. The
[last checkpoint](../../results/compact_distance_20261223/n9/contactJung1sdp/pureE8Local1/candidate.json)
binds a resumable candidate. No accepted dimension bound changes.
