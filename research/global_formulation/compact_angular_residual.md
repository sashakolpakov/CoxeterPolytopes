# Pricing the error of a proposed certificate

The [calculation](../../scripts/price_compact_angular_residual.py)
uses one registered scalar LP after full replay and native preflight.
It only searches for multipliers. The chamber measurements and all
the original constraints remain fixed.

Write \(A_i x\ge0\) for a homogeneous inequality and \(A_i x=0\)
for an equation. The variables are nonnegative. Let \(t\) denote
total mass and \(s\) ordinary mass. Round the proposed prices
to the nearest multiple of \(10^{-24}\), clipping inequality
prices at zero, to obtain \(p\). Compute exactly
\[
 e_s + A^\top p = b e_t + v,\qquad v_t=0.
\]
An upper bound for \(v^\top x\) under \(x_t\le1\) now controls
the additional cost of correcting the proposal.

Let \(y\) be the certificate obtained from \(p\) by the previous
[triangular correction](compact_angular_routes.md), with bound \(B\).
Each inequality increment \(y_i-p_i\) is nonnegative. Take all
nonzero increments except the explicit nonnegativity rows, and
allow all 26 feature prices to vary. This selection already gives
\(v^\top x\le (B-b)x_t\) by the old identity. We may discard
unused coordinates from this auxiliary search because their
coefficients in \(v\) are nonpositive and they occur in none
of the selected rows. Keep the negative coefficients on all
remaining coordinates.

Maximize \(2^{26}v^\top x\) numerically. Convert row prices back
by multiplying by their positive row scales and dividing by
\(2^{26}\). Ignore the cap price, clip negative inequality
increments at zero and add the increments to \(p\). Apply the
triangular correction to the full proposed prices. Two further
searches can add up to 6,000 original rows each, chosen by the
residual divided by the largest coefficient in the row, using
zero for omitted coordinates. Only the selection depends on this
point. The numerical status and these residuals are diagnostic.

Read the full original model again. Check the old and proposed
identities against all coefficients, constants and price signs.
Keep the smaller verified bound. An upper bound greater than zero
does not exclude a dimension.
