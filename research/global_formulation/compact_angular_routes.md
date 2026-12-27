# Repairing a price vector in a different order

A small numerical residual can be expensive. When a row bounds a
column by a large multiple of another column, using this bound to
cancel the residual can increase the final coefficient on total mass.
The [alternative order](../../scripts/repair_compact_angular_routes.py)
keeps the frozen chamber model, the same 26 free feature prices and
all of its rational entries. It uses an existing proposal with no
price on a virtual row. It neither solves a new geometric model nor
treats a solver estimate as a bound.

Start with \(r=\mathtt{total}\). A permissible row is an original
homogeneous inequality \(a x\ge0\) or either sign of an equation.
All variables have explicit nonnegativity rows. If every positive
coefficient of \(a\) is on an already ordered coordinate, then
any as yet unordered \(j\) with \(a_j<0\) can come next. Indeed
\[
 x_j\le \frac{\sum_{a_i>0}a_i x_i}{-a_j}.
\]
Start the cost of \(r\) at one. For each available choice estimate
the cost of the numerator by summing the costs already assigned
with those positive coefficients. Divide by \(-a_j\), take the
least estimate among current choices and continue. Only the order
uses floating point. After selecting it, recheck every sign and
the availability of every positive term with rational arithmetic.

Use [triangular repair](compact_angular_ratios.md) in reverse
order. The initial residual is the vector of the quantity to bound
plus the proposed combination of rows. To cancel a positive residual
at \(j\), add a nonnegative multiple of its chosen oriented row,
rounding the multiple up to the next grid point. This creates no
positive term later than \(j\). Negative residuals at the end are
paid by the original unit rows. The coefficient still required at
\(r\), increased to zero if negative, gives an upper bound. Grids
\(10^{-24}\) and \(10^{-15}\) give two candidates.

Read the original matrix independently. Accept the smaller recovered
bound only after checking the full original identity, the signs of
every inequality price and the affine constant. Verify the previous
certificate on the same matrix and keep the better of the two.
In particular this procedure does not certify any feasibility claim
about the proposed point. A strictly positive upper bound on
normalized vertex mass still leaves the dimension open.
