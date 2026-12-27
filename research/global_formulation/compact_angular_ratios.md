# Comparing two positive quantities without a rational basis

Fix a registered angular model in dimension nine or ten. Retain its
entire lift, all real distances allowed by that lift, all labels
including its dihedral pool, and the 26 free feature prices. The
following certificate search uses only the existing rows. It needs
no further geometric restriction or estimate for the diameter.

Let \(q\) and \(r\) be two coordinates positive on every actual chamber.
For example, the ordinary chamber mass \(S_0\), ordinary vertex mass
\(\sigma\), inverse-height moment \(\theta\) and total height mass
are positive by their definitions. A certificate for \(q\le b r\)
with \(b=0\) excludes the chamber, subject to the geometric inputs.
A positive \(b\) bounds a ratio only. For \(q=S_0\) and \(r=\sigma\)
it gives at least \(\lceil 1/b\rceil\) vertices, since these two
measurements have exactly the same positive scaling.

## Repair of the multipliers

Use [sign propagation](compact_angular_bounded.md) starting with
the coordinate \(r\). Each step adds a set \(J\) of coordinates
and supplies an original homogeneous row \(a x\ge0\) with
\(a_j<0\) on \(J\). All its other nonzero coefficients belong
to earlier steps, counting the starting coordinate as step zero.
An equation may be used in either orientation. The program verifies
this property on the exact original rows.

Use any proposed nonnegative inequality prices and free equation
prices. Form the vector
\[
       v=e_q+\sum_i y_i a_i
\]
over the rationals. The normalization cap has price zero. If a
coordinate outside the propagation order has positive residual,
the program tries the prices on rows wholly inside the order.
Empty prices also work if \(q\) is reached.

Process the steps in reverse. At a step with group \(J\), add
\(w a\) to \(v\), choosing
\[
        w\ge\max\big(0,\max_{j\in J}v_j/(-a_j)\big).
\]
This leaves the residual nonpositive on \(J\) and preserves all
coordinates already processed. Only the starting coordinate can
remain positive at the end. Put \(b=\max(0,v_r)\). Add the
appropriate unit inequalities to obtain the exact identity
\[
            b e_r-e_q=\sum_i y'_i a_i .
\]
Each oriented payment uses a nonnegative multiplier. Rounding
the initial prices and rounding each payment up to the next
multiple of \(10^{-18}\) change no source coefficient.

## What is checked

The [driver](../../scripts/solve_compact_angular_ratios.py) checks
the model registration and native preflight. For the proposal it
uses either every comparison supported on the propagated coordinates
or an explicit selection of original rows. In both cases every
feature equation is present. The proposal maximizes \(q\) with
\(r\le1\) in the homogeneous system, using powers of two for row
scaling. The original cap is unnecessary here because the desired
identity is homogeneous. All variables appearing in those rows
retain their original nonnegativity. A solver status has no role
in verifying the inequality.

After the search the program rereads the prices and the complete
frozen model. The [independent checker](../../scripts/solve_compact_angular_counts.py)
checks signs and the rational identity in every column and in the
constant term. Neither a primal solution on the selected rows nor
optimality of the bound on the full input is asserted.
