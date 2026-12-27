# Compact dimension nine after the regional wall checks

The [ledger](../../results/compact_nine_coverage_ledger_20261226.json)
and [follow-up audit](../../results/compact_nine_energy_results_20261227.json)
leave **29 of 31 types covered** at the selected maximum.
The [history](compact_nine_energy_attempt.md) explains the relation
to the finite-volume LP and dimension ten. The
[geometric calculations](compact_nine_energy_results.md) are
conditional on the inherited hypotheses. Independent author review
is pending. No accepted dimension bound changes.

## What is still missing

The [audit script](../../scripts/check_compact_nine_energy_results.py)
checked all 30 logs in three serial batches against the selected
commands, proof inputs and watchdog records. The
[initial sweep](../../results/compact_nine_residual_regions_20261226/result.json)
used ten seconds per region. The
[longer runs](../../results/compact_nine_residual_long_20261227/result.json)
used ninety seconds on seven unfinished regions. The
[interval and singleton tests](../../results/compact_nine_singleton_slices_20261227/result.json)
used twenty-eight seconds per slice. A stopped job contributes no exclusion.

| Frame | Current restriction | Outstanding cases |
|---|---|---|
| \(D_9\) | \(W_1\perp W_2,\ t_1t_2=1/\sqrt2,\ \cosh L_2<4\) | Long attachment of order four, or pure disjoint with \(\sqrt{79/60}\le g<2\). |
| \(E_8+A_1\) | Orders four and five both require a simple attachment at the long tip's neighbor. A pure eight requires a disjoint middle opening. | Attached four or five, six or seven, pure or mixed eight in the remaining interval, the finite tail and the disjoint long opening. |

The finite second orders five, seven, eight and nine and the disjoint
long attachment at \(D_9\) are all covered. The pure interval
\(20/61\le y_2\le1/2\) and both remaining perpendicular mixed
order-five singleton cases are covered as well. The latter two,
together with the \(H_3\) argument, remove the whole perpendicular
order-five branch. The surviving regions supply no assertion of
realizability.

## Second registered model

The [previous native point](../../results/compact_distance_20261223/n9/residualProjection1sdp/literal1/result.json)
was already rejected by its original cones. In the
[later diagnostic](../../results/compact_nine_energy_results_20261227.json)
its unshared finite fork mass is about .12859. Its tilted mass exceeds
the shared mass by .15794, and its exceptional long-tip slack under
the new comparison is about \(-.01561\). The first two quantities
must vanish and the third must be nonnegative.

The [eight-row lift](compact_nine_remaining.md) uses these regional
conclusions. Its [registration](../../results/compact_distance_20261223/n9/remainingOpenings1sdp/registration/result.json)
preserves every constraint of the preceding input. It has 17,349
variables, 12,383 equations and 133,039 cones. The
[first reduction](../../results/compact_distance_20261223/n9/remainingOpenings1sdp/warm1/result.json)
exposed ten additional equations of rank nine. The
[second pass](../../results/compact_distance_20261223/n9/remainingOpenings1sdp/pass2/result.json)
reached a fixed point at 1,825 variables and 27,852 cones.
The [two-stage replay](../../results/compact_distance_20261223/n9/remainingOpenings1sdp/verified1/result.json)
verified the reductions and all original coordinate maps.

The [conditioned preflight](../../results/compact_distance_20261223/n9/remainingOpenings1sdp/ready1/solver_ready.json)
passed. [SDPA](../../results/compact_distance_20261223/n9/remainingOpenings1sdp/native1/result.json)
stopped numerically in phase pFEAS at iteration 49. The
[reported gap](../../results/compact_distance_20261223/n9/remainingOpenings1sdp/native1/solver.stdout)
is about \(1.06\cdot10^{-9}\). This does not establish feasibility.

The [original-input checker](../../scripts/check_compact_remaining_native.py)
reconstructed both saved decimal vectors as rationals and evaluated all
eight rows at both points. The table gives rounded values from the
[exact comparison](../../results/compact_distance_20261223/n9/remainingOpenings1sdp/literal1/result.json).
An equation requires zero, a scalar slack requires a nonnegative value.

| Row | Earlier SDPA point | New SDPA point |
|---|---:|---:|
| Unshared finite mass | .128590 | 0 |
| Shared order-five mass | .013345 | 0 |
| Tilted mass minus shared mass | .157937 | 0 |
| Squared residual identity | −.065822 | 0 |
| Time product upper slack | −.004144 | \(3.35\cdot10^{-13}\) |
| First time square lower slack | .022866 | .019593 |
| Second time square upper slack | .025037 | .030117 |
| Exceptional long-tip upper slack | −.015609 | .001336 |

The new point passes 12,383 equations, 127,307 scalar inequalities
and 5,604 matrix blocks. Ten scalar inequalities and 118 matrix blocks
fail. The scalar failures all concern the exceptional long tip.
The smallest scalar slack is approximately \(-1.68\cdot10^{-11}\)
on the row named `no_contact_E8_4_5` in the original input.
The literal point is rejected. The solver supplied no infeasibility
certificate.

One [bounded recovery](../../results/compact_distance_20261223/n9/remainingOpenings1sdp/nativeFace1/result.json)
used the saved decimal coordinates without rounding. The four
successive projections left 2, 5, 7 and 35 negative scalars. Even
the first of these had a smallest slack near \(-.00708\).
The final one fell to \(-.09825\). Each attempt failed at the scalar
stage, so none has a full matrix census. The saved SDPA point above
remains the unmodified reference for the comparison. The relaxation
is undecided. The next geometric question is whether the common
long-tip restrictions can be combined with the other two tips
before averaging. Compact dimension nine remains open.
