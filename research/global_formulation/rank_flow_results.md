# Does the rank flow LP exclude dimension 22?

**No.** There is a positive rational solution in every terminal dimension,
even when all four budgets must pay the same slack. The
[geometric derivation and LP](rank_flow.md) explain the lift. The
[model source](rank_flow.py) gives the coefficients. The [exact optima](../../results/rank_flow_20261221/optima.json)
contain a path and a reference to a certificate for every experiment.
The submission bounds are unchanged.

## From the infinite range to four tests

The numbered Section 3 of the supplied manuscript gives an edge and
three-face comparison. The reduction of dimension requires the local
geometry of Part III. A heavy finite bond allows a step of size two.
In its absence an induced \(D_4\) allows a step of size four.
If neither occurs, the cusp variance bound contradicts the cap 3.
At a finite maximum, the weakest of the four rank-21 chain estimates
is \(1.00177704\), and the uniform estimate from rank 22 onwards is
\(1.01999763\). The available squared norm is strictly below one.
For smaller chains, summing the charge \(r/21\) with a single possible
loss of \(1/21\) gives at least \((n-1)/21\). The
[arithmetic record](../../results/rank_flow_descent_20261221.json)
contains outward bounds, integer multipliers and the source digest.
The geometric premises and monotonicity argument are in [the lift](rank_flow.md#removing-the-infinite-tail).

Thus any counterexample with \(n\ge26\) gives a counterexample in
\(\{22,23,24,25\}\) after finitely many steps. This is conditional
on the stated geometric premises. A proof of the target by descent
requires exclusions in **all four** dimensions. A positive LP point
in any one of them leaves that proof incomplete.

## Experiment

Give one extremal vertex unit mass. Its components consume rank \(n\)
at a finite vertex or \(n-1\) at a cusp. Each component pays a lower
bound on its squared norm or variance. States remember the remaining
rank, the possible exceptional component and the allowed discounts.
A directed path records those choices. Nonnegative flow and conservation
are the linear constraints for mixtures. The budget left over bounds
a slack that must be strictly positive for an actual vertex.
Maximizing the slack is a longest path LP. A feasible path gives the
lower bound, node potentials give the upper bound. The implementation
also retains the shared incidence rows and 26 free feature potentials.

The comparisons below use the same original LP in each dimension.
The direction and joint columns use local geometry. The two columns
using the initial prices additionally assume the authors' pinned
component estimates. They do not use the terminal eliminations.
All entries in the following table are exact, with terminating
decimals written as such.

| \(n\) | Connected, direction | Connected, joint | Ideal, variance | Ideal, joint |
|---:|---:|---:|---:|---:|
| 22 | 0.999956179 | 0.901337811 | 1.907 | 1.407 |
| 23 | 0.999955904 | 0.900718533 | 5471/3000 | 1.3285 |
| 24 | 0.999955641 | 0.900125614 | 1.907 | 0.75 |
| 25 | 0.999955388 | 0.899556901 | 2.157 | 2/3 |

| \(n\) | Disconnected, direction | Joint | With initial prices | Joint with initial prices | Maximizing types for the last column |
|---:|---:|---:|---:|---:|---|
| 22 | 0.928203231 | 0.898979486 | 0.35607 | 0.35607 | \(A_9+D_{13}\) |
| 23 | 0.928203231 | 0.898979486 | 0.30619 | 0.30619 | \(A_9+X_8+A_6\) |
| 24 | 0.928203231 | 0.898979486 | 0.28394 | 0.28394 | \(A_9+X_8+E_7\) |
| 25 | 0.928203231 | 0.898979486 | 0.29 | 0.29 | \(A_9+2X_8\) |

Here \(A_9\) takes the exceptional slot and \(X_8\) denotes an ordinary
copy of \(E_8\) outside the special singleton configuration. For example
in dimension 22 the two charges are 0.17272 and 0.47121. Their sum
is 0.64393 against the budget 1. Changing the joint direction estimate
does nothing to this maximizing path once those charges are imposed.

The [original-row audit](../../results/rank_flow_20261221/original_audit.json)
checks primal feasibility, dual signs, coefficient cancellation, equality
of objectives and complementary slackness for all 32 optima. For each
of the 12 pairs of dimension and sector, take the strongest column
and assign that same value to all four slack variables. The
[additional audit](../../results/rank_flow_20261221/path_audit.json)
checks the resulting feasible point. The single-column upper certificate
still applies, so these are **also the exact joint optima with a single
common slack** at unit mass in that sector.

## Why the LP fails

There is a direct elimination of the incidence block for this objective.
The only inequalities joining it to the flow are the lower bounds
on the finite vertex and ideal edge-end counts. Both are easy to satisfy
simultaneously. To see the amount of freedom, let \(C=\binom n2\)
and take a large \(L>0\). Set
\[
 V=2L,\quad H=2nL,\quad f_1=2nL,\quad f_2=CL,\quad
 f_3=(n-2)CL/6 .
\]
Take \(L\) triangles, \(L\) pentagons and \((C-2)L\) quadrilaterals.
The number of sides is \(4CL\), so the polygon average is four,
\(f_{23}=6f_3\), and \(f_{13}=12f_3\). Set the bad count to zero
and the weight to \(f_3\). All the Part I inequalities hold since
\(12\lambda_n>1\) and the upper three-face average is above six.
Allocate each of the five corner totals in the same proportions over
the 26 atoms. The two vertex totals and the three polygon totals each
sum to \(4CL\), so every feature balances. Choosing strictly positive
proportions lets these formal counts dominate any fixed finite set
of lower demands on the atom counts by increasing \(L\).
Thus the incidence block admits an extension of **every** unit flow.
Changing its dual weights cannot improve this objective. The earlier
[corner and solver diagnosis](extremal_lp.md#what-failed-previously)
concerns different LP and SDP projections.

There is a more restrictive obstruction without minimizing type by type
separately for each column. Take the counts of an \(n\)-cube and use
\(D_n\) for each formal finite vertex except the one possible replacement
at the mark. Keep one of the following marks fixed across all columns.

| Mark | Least allowance over dimensions 22–25 and all four comparisons |
|---|---:|
| \(D_n\) | 0.899556901 |
| \(A_1+D_{n-1}\) with exceptional singleton | 0.20961 |
| A simple cusp of type \(\widetilde D_{n-1}\) | 0.0785 |

In the last row the cusp replaces one finite vertex. Its variance
is \((n+1)/8\), its cover mass is \(1/2\), and the allowance is
\(3.3285-(n+1)/8\). The [checker](../../scripts/check_rank_flow_paths.py)
uses the literal finite and affine pair weights of the indicated types,
puts the resulting totals on the quadrilateral side and verifies all
original rows with the common slack \(1/16\) in all 12 examples.
It also substitutes a full path through each of 14,794 arcs across
the four dimensions. These are checks of formal counts only.
No common Gram realization of the cube, or even of these corner
assignments on each individual face, is asserted.

## A local incidence inequality that detects some of the lost geometry

The following tests are separate from the frozen LP. They use Part III's
polygon lemma at the same maximum with finite denominator 2, without
any assumption that the polytope lacks heavy edges or \(D_4\)'s.
For an ordinary bond \(ij\) at the maximum, let \(\tau_{ij}=1\)
if the polygon is triangular with at least one other finite vertex,
and zero otherwise. Write \(K=u_i\cdot u_j\) and
\(V_{ij}=(u_i+u_j)/2\). By the local lemma and positivity of the
individual projections,
\[
 x\cdot V_{ij}\ge (1-\tau_{ij})P(K),\qquad
 P(K)=\frac{(1+K)(1+K-\sqrt{2-2K})}{4K}.
\]
For fixed nonnegative \(w\) on bonds of a component \(T\), this gives
a single linear inequality on the same marked incidence counts
\[
 e_T+2\sum_{ij} w_{ij} P(K_{ij})\,\tau_{ij}
 \ \ge\ 2\sum_{ij}w_{ij}P(K_{ij})-
                   \Big\|\sum_{ij}w_{ij} V_{ij}\Big\|^2.
\]
Here \(e_T=\|x_T\|^2\) at unit mass. Multiply the constant term by
the mass of this component in an aggregate row. If the right hand
side exceeds one, at least one flag in the support must be present
at every actual such mark. Hence the sum of those flag counts is at
least the component mass. This last step uses the pointwise
zero-or-one alternatives before averaging.

For \(A_r\), \(r\ge22\), use each listed pair \(i,i+1\) and its
reflection, giving each the same listed multiplier in millionths.

| Indices from one end | Multipliers | Lower bound if all the flags vanish |
|---|---|---:|
| 1, 4, 7, 10 | 279165, 240333, 148159, 108962 | 1.061632 |
| 2, 5, 8 | 353831, 171685, 211182 | 1.050111 |
| 3, 6, 9 | 389782, 143160, 160769 | 1.018753 |

The supports are disjoint as sets of bonds. They force at least
three distinct triangular corners. For longer chains the ordinary
cosines increase and \(P\) increases. Pairing each column with its
reflection bounds the subtracted Gram term by the one at 22,
as in the [tail argument](rank_flow.md#removing-the-infinite-tail).
The [rational substitutions](../../results/rank_flow_20261221/pairs.json)
use the lower enclosure of each numerator and the upper enclosure
of each denominator and Gram entry.

For the \(B,D\) stems use \(u_i=(\epsilon_1+\cdots+\epsilon_i)/\sqrt i\)
through \(r-1,r-2\) respectively. The two remaining \(D\) directions
have prefix correlations \(\sqrt{i/r}\) and mutual correlation
\((r-2)/r\). Include the ordinary fork bonds and omit the double bond
of \(B\). The [stem record](../../results/rank_flow_20261221/stems.json)
gives the following one-group floors at zero flags.

| Rank | \(B\) | \(D\) |
|---:|---:|---:|
| 21 | 0.985639 | 0.972766 |
| 22 | 0.997910 | 0.985639 |
| 23 | 1.009597 | 0.997910 |
| 24 | 1.020757 | 1.009597 |
| 25 | 1.031435 | 1.020757 |

Two disjoint groups also work for \(B_{24},B_{25},D_{25}\).
In particular the all-quadrilateral \(D_{24}\) and \(D_{25}\)
assignments violate necessary geometry. At \(D_{22}\) the displayed
floor leaves 0.014361 of slack even in the absence of these triangles.
That difference is a limitation of the particular certificate.
It does not establish feasibility of the full polygon system.

To gain from these rows one must also restrict **which** triangles can
pay them. For example, a triangle with a finite opposite endpoint
requires one missing wall with contacts \(\beta\) satisfying
\[
 A^2=\beta^\top G^{-1}\beta-1>0,\qquad
 F_i=\beta_{-i}^{\top}G_{-i}^{-1}\beta_{-i}\le1,\qquad F_j\le1
\]
with at least one strict inequality. Two different such walls must
satisfy \(AA'-\beta^\top G^{-1}\beta'\) in the Coxeter spectrum.
This is the shared information absent from the aggregate comparison.
A mere lower bound on the global triangle count can be paid by
increasing \(L\) in the extension above.

## Separate choice of height

The [alternative ideal-maximum argument](rank_flow_ideal.md) takes
finite height \(-\langle z,p\rangle/(38/25)\) and leaves ideal height
unchanged. It gives a proposed exclusion of ideal maxima throughout
\(n\ge22\). Its [scalar check](../../results/rank_flow_20261221/ideal_estimates.json)
covers the rank estimates by a recurrence on affine factors, along
with the exceptional metric and numerical comparisons. This leaves
the geometric argument subject to review. With this choice a finite
maximum only gives \(s_i(1-y_i)<25/38\) at an ideal neighbor.
The LP above uses \(s_i(1-y_i)\le1/2\). Applying both conclusions
at the same mark without a new proof would leave a gap.

## Reproduction

The [source bindings](../../results/rank_flow_20261221/sources.json)
and [frozen component prices](../../results/rank_flow_20261221/component_bounds.json)
suffice for checking the saved experiment. To rebuild it, use the
supplied ZIP as the first argument below and the absolute unpacked
[pinned source directory](extremal_lp.md#how-to-reproduce-the-arithmetic)
as the second. Only its Part III tower data enter the comparison.
Use a fresh output prefix as the third argument. The example uses
CPython 3.12 and the repository's shared serial watchdog. The
preparation and replay steps here reached their fixed points in
one batch each. Stop on a checkpoint and follow the
[workflow](CONSTRAINT_WORKFLOW.md) if this changes.

```sh
#!/bin/sh
# Arguments: path to the supplied ZIP, pinned upstream source, fresh results prefix.
set -eu
zip=$1
work=$2
out=$3
run_rank_check() {
    step=$1
    shift
    python3.12 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
        --parent-lock --ledger "${out}_${step}.json" -- "$@"
}
tail_file="${out}_descent.json"
run_rank_check tail scripts/check_rank_flow_tail.py "$zip" "$tail_file"
run_rank_check freeze scripts/run_rank_flow.py freeze "$out" \
    --catalogue-dir "$work/partIII" --tail "$tail_file"
for n in 22 23 24 25
do
    d="$out/$n"
    run_rank_check "register$n" scripts/register_global_constraint_change_20261125.py \
        --parent "$d/base.json" --input "$d/model.json" \
        --family-record "$d/family.json" --output "$d/registration"
    run_rank_check "pass1_$n" scripts/prepare_conic_model_20261125.py \
        --original "$d/model.json" --registration "$d/registration/result.json" \
        --output "$d/pass1"
    run_rank_check "chain_$n" scripts/verify_conic_reduction_chain_20261125.py \
        --prepared "$d/pass1" --output "$d/verified" --max-stages 4
done
run_rank_check condition scripts/audit_rank_flow.py condition "$out"
run_rank_check optimize scripts/run_rank_flow.py optimize "$out"
run_rank_check replay scripts/run_rank_flow.py replay "$out"
run_rank_check original scripts/audit_rank_flow.py replay "$out"
run_rank_check paths scripts/check_rank_flow_paths.py "$out" "$out/path_audit.json"
run_rank_check pairs scripts/check_rank_flow_pairs.py "$tail_file" "$out/pairs.json"
run_rank_check stems scripts/check_rank_flow_stems.py "$tail_file" "$out/stems.json"
run_rank_check ideal scripts/check_rank_flow_ideal.py "$out/ideal_estimates.json"
```
