# Which failures survive arbitrary completion?

An angular [profile](../../scripts/solve_compact_angular_profile.py)
records the coordinates \(I\) present in a search on selected rows.
The other coordinates \(J\) were given zero when inspecting residuals.
A violated row can have a positive coefficient on an unseen coordinate.
It is therefore useful to ask whether assigning values to all of \(J\)
can repair the failure.

Write the homogeneous inequalities as \(a_i x\ge0\) and the equations
as \(a_i x=0\). The [checker](../../scripts/check_compact_angular_projection_cuts.py)
looks for combinations \(g=\sum_i w_i a_i\) such that

* \(w_i\ge0\) for inequalities, with either sign allowed on equations,
* \(g_j=0\) for every \(j\in J\),
* \(g_I x_I^*<0\) at the recorded rational values.

Here \(I\) includes the two quantities whose ratio is being tested.
The affine normalization has zero price. Any true LP point must then
move at least one observed coordinate by
\[
     \|x_I-x_I^*\|_\infty\ \ge\
      -g_I x_I^*/\sum_{i\in I}|g_i|.
\]
The inequality follows by expanding \(g(x-x^*)\) and using the
triangle inequality. It allows any assignment to the omitted
coordinates, even if the recorded zero extension was a poor choice.
It does not rule out a different point with the same objective.

## Proposing and checking combinations

For each unknown \(y\) keep upper bounds for \(y\) and \(-y\),
starting at infinity and zero respectively. A signed row
\(a y+\sum_j b_j u_j\ge0\) bounds \(-\mathrm{sign}(a)y\)
by the current upper bound for \(\sum b_j u_j\) divided by
\(|a|\). Use each earlier bound only with its nonnegative
magnitude. For equalities try both signs. Keep the source row and
the preceding round for each update.

If the calculated maximum of a row is negative, reconstruct the
combination recursively. At each step add a positive multiple of
the oriented bounding row to cancel the desired coefficient.
At the initial step use the original nonnegativity row. Round
numbers decrease, so this procedure terminates. The numerical
passes, the number of proposed rows and the limits on expansion
size affect only which proofs are attempted. Recheck the prices,
all cancellations and the exact residual using the original
rational rows and the stored binary point written as fractions.
Only successful proofs are reported. The next LP selection can
include each original row used in such a proof. The frozen model,
its entire scope and all 26 feature prices remain unchanged.
