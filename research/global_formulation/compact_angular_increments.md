# Improving a checked price vector from a feasible start

This [search](../../scripts/optimize_compact_angular_increments.py)
uses the registered scalar LP after exact replay and preflight. It
changes only the auxiliary choice of multipliers. The chamber lift,
the scope and all scientific rows are fixed.

Write \(t\) for the total squared height and \(s\) for ordinary vertex
mass. Put aside the affine cap and one unit inequality \(x_j\ge0\)
per coordinate. Let \(A\) denote the other homogeneous rows. Sign
conditions apply only to inequality prices. The inherited identity is
\[
          e_s+A^\top p+u=B e_t,\qquad u\ge0 .
\]
Here \(u\) contains the unit prices. For any changes \(h\) to the
other multipliers satisfying
\[
 p_i+h_i\ge0\quad\text{on inequalities},\qquad
 (A^\top h)_j\le u_j \quad (j\ne t),
\]
replace the nonroot unit prices by \(u_j-(A^\top h)_j\). With
zero root price the new upper bound is \(B-u_t+(A^\top h)_t\).
If this is negative we can charge the difference to the root
unit and certify zero. Thus we minimize the coefficient at \(t\)
directly. The zero change is feasible. All equation prices,
including all 26 feature prices, can move in either direction.

The numerical proposal uses nonnegative increases and decreases,
with a decrease bounded by the old price on each chosen inequality.
Previously unused inequalities can enter through increases. One
option admits every nonunit inequality from a specified index
onward, irrespective of its current price or any previous violation.
Other original prices can stay fixed. This restriction controls only
the search for a certificate.

For a direction on row \(i\) with sign \(\epsilon\), use the
variable \(y\ge0\) for a price change \(\epsilon 2^{a_i-g}y\),
where the integer \(a_i\) denotes a scale exponent. Scale
the comparison at \(j\) by \(2^{g+d_j}\) with \(d_t=0\).
The numerical matrix then contains
\(\epsilon 2^{d_j+a_i} A_{ij}\) and the right side is
\(2^{g+d_j}u_j\). Check every transported nonzero and the solver's
entry count. Neither feasibility nor optimality is inferred from
the numerical status. A saved basis can be used only for the same
frozen matrix and ordered directions with the same scales.

Convert proposed changes to rationals, enforcing the inequality
signs exactly. Remove the old unit prices, compute the net change
and apply the [triangular correction](compact_angular_subprice.md).
When necessary also test one sixteenth of the proposed change.
Reopen the original unscaled matrix independently and check every
column, the affine constant and the signs for the candidate and
the inherited prices. Retain the smaller checked bound. A positive
upper bound does not exclude the chamber.
