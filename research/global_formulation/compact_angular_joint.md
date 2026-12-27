# Checking the angle and edge inequalities together

Use the [energy recurrence](compact_angular_energy.md) for flag
chambers with labels two and three at meeting pairs. Its
normalization and interval rules are unchanged. At a vertex the
shared energy satisfies \(\sum_T\rho_T<1\).
For the angle charge use the same \(t\) throughout the chamber.
Multiply the [edge inequality](compact_angular_length.md) by
any fixed \(w\ge0\) and add it to the
[angular inequality](compact_angular_perspective.md). Both
inequalities have nonpositive sum over the chamber. In the
computation a lower bound on their sum **at a vertex** uses
the same normalization \(H^2\) in both terms.

## Internal terms

Use formula (2) of the angular inequality on one component.
For each node \(i\), (3) of the edge inequality has the form
\(a_i H^2-b_i X_i^2\) for a prescribed support. This adds
\[
     w\sum_i a_i \quad\text{to }A,\qquad
     w\sum_i \left(a_i C_T-b_i v_i^\top v_i\right)
                         \quad\text{to }B .
\]
Use \(a_i\) rounded down and \(b_i\) rounded up. The matrices
\(v_i^\top v_i\) are rational for the simply laced scope. Take
a lower bound \(b\) by the exact test \(B-b C_T\succeq0\)
after all entrywise lower roundings. This gives
\(A(1-\rho_T)+b\rho_T\). There is no prescribed sharing of
the energy between nodes of a component.

## Cross terms

Equation (3) of the angular inequality is affine in the two
squared dual heights. On a cross pair of groups substitute
upper bounds on the two average squared dual heights for
negative coefficients, and zero for positive coefficients.
Each such lower support is valid simultaneously, so the maximum
is also valid. Round the upper means up to multiples of \(1/512\).
The family of support points uses integer multiples of \(1/32\)
for the square roots of the two side variables. The input
to the rank recurrence uses only the resulting lower bounds.

The [checker](../../scripts/check_compact_angular_joint.py)
keeps lower values in integral units of \(10^{-7}\).
In the table calculation the integer coefficients before
multiplication by the grid indices have magnitude below \(10^{11}\).
The energy mesh has at most 1024 steps, the rank is at most 12,
and there are at most 66 pairs per vertex. In particular the
integer products, the finite recurrence values and the unreachable
sentinel \(10^{15}\) fit in signed 64-bit arithmetic. An unreachable
predecessor is always discarded. Residues of dividing the two
energy intervals give exactly the same lower recurrence as in the
scalar calculation. Its trace is diagnostic, with no assertion
of realizability. Failure of a prescribed comparison is inconclusive.
