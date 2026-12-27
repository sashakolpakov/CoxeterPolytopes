# Reoptimizing the diameter deficit after the wall-scale tests

The [registered 133,012-cone model](compact_wall_scale_model.md) has the
same exact deficit range as its [parent](compact_circuit_pair_results.md).
For \(m=N_{D9}\) put \(k=2/375\) and \(u=10000/1212201\).
With the radius coordinate free, the range at fixed mass is
\[
                  0<D\le (1-m)k+mu,\qquad 0\le m\le1 .
\]
For every \(0<D\le k\) and every such \(m\), the possible squared
radius coordinates are exactly \(t\ge1/D\). In particular, restricting
to the proposed geometric range \(D<k\) gives supremum \(k\) at
every mass, with no maximum there. The construction applies to marginal
type masses. It does not force a single pair with unlike endpoints.

## Upper certificate and attainment

The [registration](../../results/compact_distance_20261223/n9/wallScale1sdp/registration/result.json)
retains all 17,349 variables, 12,375 equations and 133,002 parent cones,
including the row \((1-m)k+mu-D\ge0\). The ten additional rows
exclude the entire [previous interpolation](compact_wall_scale_difference.md).
Two new points attain the upper row at the two pure masses.

| Mass | Deficit | Squared radius | Exact checks on reloading |
|---:|---:|---:|---|
| 0 | \(2/375\) | \(375/2\) | [127,306 scalars, 5,294 zero matrices, 412 other PSD matrices](../../results/compact_distance_20261223/n9/wallScale1sdp/pureE8Cap1/result.json) |
| 1 | \(10000/1212201\) | \(1212201/10000\) | [127,306 scalars, 5,108 zero matrices, 598 other PSD matrices](../../results/compact_distance_20261223/n9/wallScale1sdp/pureD9Cap1/result.json) |

Both [exceptional](../../results/compact_distance_20261223/n9/wallScale1sdp/pureE8Cap1/original_point.exact.json)
and [fork](../../results/compact_distance_20261223/n9/wallScale1sdp/pureD9Cap1/original_point.exact.json)
points satisfy every original equation. Convexity gives attainment at
every intermediate mass. Along this segment both the deficit and the
radius bound are tight, so the minimum radius at fixed mass is
\((1-m)/k+m/u\). The segment has \(Dt>1\) for \(0<m<1\).
Under the proposed strict geometric bound, all points on it are excluded.

## One linear adjustment works throughout the old family

Let \(A_{Ii}=\int(\ell-h)\) and \(V_{Ii}=\int |R|^2\), with the
[original normalization](compact_wall_scale_difference.md). Put
\(\epsilon=1/4096\). For each exceptional axis \(i=1,\ldots,7\)
in zero-based component numbering, let
\[
 L_i=\tfrac54 A_{E8,i}-V_{E8,i}
     -{\bf1}_{i=4}\tfrac45\,\mathrm{transverse}_{E8,4,3}.
\]
Increase the mean scale on that axis by
\(\tfrac45(\epsilon N_{E8}-L_i)\).
On the second fork edge increase the mean scale by
\(\epsilon N_{D9}-(A_{D9,1}-V_{D9,1})\).
All other coordinates stay fixed. These increments are linear in
the original observations. In particular no radius occurs.

The [exact calculation](../../results/compact_distance_20261223/n9/wallScale1sdp/linearRepair1/result.json)
checks this map on the five original anchors, including the exceptional
point at \(D=1/200\). Each increment is nonnegative there. All ten
new slacks are at least \(\epsilon\) times the respective type mass,
including the unchanged axis 0 and the unrefined long-tip inequality.
This margin belongs to the [repaired exceptional cap](../../results/compact_distance_20261223/n9/wallScale1sdp/linearRepair1/pureE8Cap1_4096.exact.json).
The separately recovered exceptional cap in the table attains the same
deficit with several of the new rows tight. The two fork caps coincide.
The [worker](../../scripts/check_compact_wall_scale_repair.py) also
checks every inherited constraint at each repaired positive point,
and every constraint independent of \(t\) at each repaired limit.
These last checks are essential because a change in scale affects
other rows and matrix entries. Linearity and convexity extend the
conclusion to the whole five-anchor hull on the nonradius coordinates.

The [first exceptional limit search](../../results/compact_distance_20261223/n9/wallScale1sdp/pureE8Limit1/result.json)
missed a long-tip ratio row by about \(6.0\cdot10^{-18}\).
The repaired [exceptional limit](../../results/compact_distance_20261223/n9/wallScale1sdp/linearRepair1/pureE8Limit2_4096.exact.json)
and [fork limit](../../results/compact_distance_20261223/n9/wallScale1sdp/linearRepair1/pureD9Limit1_4096.exact.json)
pass all 133,009 radius-independent cones. Their radius entries are
placeholders. Zero deficit is excluded by \(Dt\ge1\).

For each type, interpolate from its repaired limit to its repaired
cap on the coordinates other than \(t\). At deficit \(s\) the
weight of the cap is \(s/k\) or \(s/u\), respectively. Set
\(t=1/s\). For \(0<s\le k\), mix at this common deficit with
weights \(1-m,m\). The [family check](../../results/compact_distance_20261223/n9/wallScale1sdp/linearFamily1/result.json)
verifies every incidence of \(t\), the flow identities at the anchors
and the exact deficit row. The same [rank-one decompositions](compact_circuit_interpolation.md#a-single-physical-radius)
therefore restore both radius matrices, and the scalar radius inequality
holds since \(1/s\ge1/k\). Increasing \(t\) preserves these conditions.
For \(k<s\le(1-m)k+mu\), interpolate the feasible mixed point at \(k\)
with the attaining point at that mass, now retaining the weighted radius.

At \(D=1/1000\), \(m=1/2\) and \(t=1000\), the
[mixed point](../../results/compact_distance_20261223/n9/wallScale1sdp/linearFamily1/mixed.exact.json)
agrees with the old mixed point outside the eight scale coordinates.
All 12,375 equations, 127,306 scalar inequalities, 4,700 zero matrices
and 1,006 remaining matrix cones pass. The [checker](../../scripts/check_compact_wall_scale_family.py)
compares all original coordinates and evaluates every cone.

## Solver and verification records

The [fixed point](../../results/compact_distance_20261223/n9/wallScale1sdp/warm1/result.json)
has 1,842 free variables and 27,944 cones. The
[replay](../../results/compact_distance_20261223/n9/wallScale1sdp/verified1/result.json)
and [conditioned preflight](../../results/compact_distance_20261223/n9/wallScale1sdp/ready1/solver_ready.json)
passed. [SDPA](../../results/compact_distance_20261223/n9/wallScale1sdp/native1/solver.stdout)
stopped at iteration 57 because the step was too small. Its auxiliary
margin gives no decision. The exact optimum follows from the original
upper row and the checked points. The registered child is unchanged
by any of the restrictions used in witness recovery.

The watchdog records include the commands for
[registration](../../results/compact9_ws_registration_run_20261226.json),
[reduction](../../results/compact9_ws_reduce_run_20261226.json),
[reconstruction](../../results/compact9_ws_target_run_20261226.json),
[verification](../../results/compact9_ws_verify_run_20261226.json),
[conditioning](../../results/compact9_ws_export_run_20261226.json),
[SDPA](../../results/compact9_ws_native_run_20261226.json),
[the exceptional cap](../../results/compact9_ws_e8cap_run_20261226.json),
[the fork cap](../../results/compact9_ws_d9cap_run_20261226.json),
[the first exceptional limit](../../results/compact9_ws_e8limit_run_20261226.json),
[the fork limit](../../results/compact9_ws_d9limit_run_20261226.json),
[the simultaneous adjustment](../../results/compact9_ws_linear_run_20261226.json)
and [the family check](../../results/compact9_ws_family_run_20261226.json).

These results concern a necessary-data relaxation. They give no
realization, no change in accepted bounds and no extension to the
[larger joint model](compact_joint_wall_scale_model.md).

## What survives a change in the mean scales

The audit below uses the saved rational coordinates and hand calculations.
The two proposed inequalities are outside both frozen models. They have
yet to undergo registration, machine replay and independent author review.

Use the same oriented diameter endpoint and actual entering walls as in
the [ten-row lift](compact_wall_scale_difference.md). All indices on
stored moments start at zero. Work pointwise before integrating, with
zero contribution from an absent type. Write \(V_{Ii}\) as above and
\(H_{Iij}=\mathrm{transverse}_{I,i,j}=\int R_i\cdot U_j\).

**Second edge of \(D_9\).** In the [standard basis](compact_d9_opening_rows.md#both-opening-times)
the hub dual is \(U_7=(e_1+\cdots+e_7)/\sqrt7\) in one-based numbering.
For the [three possible replacements](compact_d9_second_disjoint_gap.md#all-possible-replacements)
the residual is zero, \(\ell e_3/\sqrt2\), or
\(\ell(e_3+\cdots+e_8\pm e_9)/(2\sqrt2)\), respectively.
On the two attached branches the released contact is at least \(1/2\),
so the [scale formulas](compact_wall_scale_difference.md)
give \(\ell\le1/2\) and \(\ell\le2/3\), respectively. Hence
\[
 \begin{array}{ll}
 |R|^2=\ell^2/2\le\ell/4<\ell/\sqrt{14}=R\cdot U_7
   &\text{(long tip)},\\
 |R|^2=7\ell^2/8\le7\ell/12<5\ell/(2\sqrt{14})=R\cdot U_7
   &\text{(either leaf)}.
 \end{array}
\]
The pure case gives equality at zero. Thus \(V_{D9,1}\le H_{D9,1,6}\)
even without invoking the subsequent exclusion of both fork leaves.

**Long tip of \(E_8\).** Write \(B=\mathrm{time\_product}_{E8,4,4}\)
and \(H=H_{E8,4,3}\). The integral of \(\ell^2\) is
\(N_{E8}-B+V_{E8,4}\). On the branch perpendicular to the retained
\(E_7\), the [projection formula](compact_e8_tip_residual_ratio.md#a-ratio-for-each-incident-wall)
gives \(1/\ell^2=K\ge\varphi^2\) and \(R\cdot U_3=0\).
Thus \(\ell^2\le(3-\sqrt5)/2<191/500\). On the
[attached branch](compact_e8_long_tip_transverse_budget.md) one has
\(\ell=2h,\ R\cdot U_3=\sqrt3 h/2\). The released contact
\(\gamma\ge1/\sqrt2\) gives \(h=1/(4\gamma+3)\le3-2\sqrt2<.1716\).
Consequently
\[
 \ell^2+\tfrac{71}{40}R\cdot U_3
 <4(.1716)^2+\tfrac{71}{80}(1.733)(.1716)<191/500 .
\]
This proves \(N_{E8}-B+V_{E8,4}+(71/40)H\le(191/500)N_{E8}\).

The [saved coordinates](../../results/compact_distance_20261223/n9/wallScale1sdp/linearRepair1/result.json)
give the following strict rational comparisons by cross multiplication.
Each row has zero in the other type's coordinates.

| Repaired anchors | Bounds on the stored moments |
|---|---|
| [Fork limit](../../results/compact_distance_20261223/n9/wallScale1sdp/linearRepair1/pureD9Limit1_4096.exact.json) and [cap](../../results/compact_distance_20261223/n9/wallScale1sdp/linearRepair1/pureD9Cap1_4096.exact.json) | \(V_{D9,1}>.16,\ H_{D9,1,6}<.13\) |
| [Exceptional limit](../../results/compact_distance_20261223/n9/wallScale1sdp/linearRepair1/pureE8Limit2_4096.exact.json) | \(1-B>.1738,\ V_{E8,4}>.1181,\ H>.051\) |
| [Exceptional cap](../../results/compact_distance_20261223/n9/wallScale1sdp/linearRepair1/pureE8Cap1_4096.exact.json) and [strict point](../../results/compact_distance_20261223/n9/wallScale1sdp/linearRepair1/pureE8Fit1_4096.exact.json) | \(1-B>.1743,\ V_{E8,4}>.1179,\ H>.0507\) |

The exceptional left sides exceed \(.382425\) and \(.3821925\),
respectively. Thus the **sum of the two left sides minus the sum of
the right sides exceeds \(1/10000\)** on the entire five-anchor hull.
The sum involves neither a mean wall scale nor the radius. This rules
out every repair confined to those coordinates under the stated
geometric assumptions. It leaves other moment assignments open.

## Audit of the joint refit

The [237,303-cone child](compact_joint_wall_scale_model.md) adds the
ten rows to the contact-Jung parent. It does not inherit the smaller
model's circuit bounds. Its [registration](../../results/compact_distance_20261223/n9/jointWallScale1sdp/registration/result.json),
[fixed point](../../results/compact_distance_20261223/n9/jointWallScale1sdp/warm1/result.json)
with 32,858 variables and 79,856 cones, [replay](../../results/compact_distance_20261223/n9/jointWallScale1sdp/verified1/result.json)
and [preflight](../../results/compact_distance_20261223/n9/jointWallScale1sdp/ready1/solver_ready.json)
preceded the [bounded refit](../../results/compact9_ws_jointrefit_run_20261226.json).
There was no separate SDPA run on this child.

The [refit](../../scripts/fit_compact_joint_wall_scale.py) transfers the
parent checkpoint through the original units after checking variable
order. The search fixes a pure exceptional section, leaves \(D\) free
and fits 8,938 coordinates after projection. The [result](../../results/compact_distance_20261223/n9/jointWallScale1sdp/pureE8Refit1/result.json)
passes all 17,249 equations and all ten new rows. Of 225,368 original
scalar inequalities, 267 fail in exact arithmetic. The worst slack
is approximately \(-2.723\cdot10^{-8}\) on the remote right exposure
of axis 2. The [parent seed](../../results/compact_distance_20261223/n9/contactJung1sdp/pureE8Local1/result.json)
had 258 failures and worst slack about \(-3.678\cdot10^{-7}\).
The scalar failures stop the full exact matrix check. Neither count
decides feasibility, even on this section.

### Which diameter moments fail

For the pure pair of mass one let \(r=\operatorname{sech}\Delta\),
\(\mu=\mathbb E r,\ D=\mathbb E r^2,\ b=\mathbb E(1/r)\).
With \(c=3/40\), the [proposed geometric bound](README.md#circuit-tests-at-the-two-diameter-endpoints-in-dimension-nine)
implies \(r<\sqrt{2/375}<c\).
The [interval matrix](compact_diameter_reciprocal.md) must therefore satisfy
\[
 \mathbb E\left[(c/r-1)(1,r)^\mathsf T(1,r)\right]
 =\begin{pmatrix}cb-1&c-\mu\\ c-\mu&c\mu-D\end{pmatrix}\succeq0 .
\]
The parent seed already violates \(D\le c\mu\), since \(D>.0033\)
and \(\mu<.038\). The refit has
\[
 .0367<\mu=\frac{2710742039857148449}{73786976294838206464}<.0368,
 \qquad .00264<D=\frac{11934340298795}{4503599627370496}<.00265 .
\]
It passes \(D\le c\mu\). However, the [completion routine](../../scripts/fit_compact_full_e8.py)
uses \(U=1/11\), as allowed by the frozen parent, and sets
\[
 b=1+\frac{1+(U-\mu)^2/(U\mu-D)}{U}<61 .
\]
Indeed \(U\mu-D>.00068\) and \(U-\mu<.055\). Hence
\[
 (cb-1)(c\mu-D)<(61c-1)(.00012)<(.0382)^2<(c-\mu)^2 .
\]
The **completed** moments fail the proposed support test. This failure
can be repaired for the diameter marginal alone. Take \(a=.073\),
\(x=(a\mu-D)/(a-\mu)\). The displayed bounds imply
\(\mu^2<D<a\mu\), so \(0<x<\mu<a<\sqrt{2/375}\). Assign mass
\((\mu-x)/(a-x)\) to \(a\) and the remainder to \(x\). The first two
moments are exactly \(\mu,D\). This changes the inverse moments and
gives no joint endpoint witness. A single physical diameter would
require \(\mu^2=D\), which also fails here.

The audit identifies two separate issues for any future reoptimization.
The smaller family needs changes to its transverse or time moments.
In the joint model the diameter support must be carried through the
inverse moments if the proposed bound is used. Neither observation
excludes the full feasible set. Compact dimension nine remains open.
