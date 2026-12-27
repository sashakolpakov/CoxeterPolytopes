# Local improvements to an exact compact LP bound

The [tangent search](../../scripts/price_compact_angular_tangent.py)
starts from the [inherited identity](compact_angular_increments.md) on
a registered and verified scalar model in dimension nine or ten. It uses
the same chamber measurements, original rows and 26 free feature prices.
Only the numerical search for prices changes.

## Which coordinates can prevent an improvement?

Write \(s\) for ordinary vertex mass and \(t\) for total squared height.
Set aside the affine cap and one nonnegative unit row for each variable.
With \(A\) the remaining homogeneous rows, the old proof reads
\[
                   e_s+A^\top p+u=B e_t .
\]
The unit prices \(u_j\) are nonnegative. Inequality prices \(p_i\)
are nonnegative and equation prices have either sign.

For a price direction \(h\), let \(r=A^\top h\). If \(u_j>0\), any
small enough positive step \(\alpha\) permits the new unit price
\(u_j-\alpha r_j\). Only zero unit prices require a sign condition
on the direction itself. The same reasoning applies to decreasing
an inequality price. Thus the auxiliary LP minimizes \(r_t\) subject to
\[
 \begin{aligned}
       r_j&\le0 && (j\ne t,\ u_j=0),\\
       h_i&\ge0 && (i\text{ an inequality},\ p_i=0),\\
       -r_t&\le1 .
 \end{aligned}
\]
The last row only fixes a scale. Every strict descent direction can
be rescaled to \(r_t=-1\). Zero is a feasible start. The LP also
imposes the first two sign conditions on prices below the respective
positive thresholds, which default to \(10^{-10}\) in original units.
These extra conditions restrict the search. The proof retains the
exact values of even the smallest prices.

All equations have both signs available. The [row pool](compact_angular_subprice.md)
also supplies new comparisons, priced inequalities involving \(t\),
and the requested number of other high scoring prices. Other
inequalities can be added by an interval of original zero-based
indices with an exclusive upper end. The routes option includes
the payment rows for the active coordinates. Unselected prices
remain unchanged during optimization.

The [increment solver](../../scripts/optimize_compact_angular_increments.py)
receives the two coefficients \(-A_{it},A_{it}\) followed by the
active coordinates. The first defines the sole positive right side,
the second the objective. Rows with only one possible sign come first.
The saved selection identifies every original row and coordinate.
The solver checks transport of nonzero entries in the projection and
returns proposed rational directions. A saved basis is reusable only
with the same frozen input, projection, routes, directions and scales.

## An exact step on the complete model

Recompute \(r\) on all columns. In reverse
[payment order](compact_angular_routes.md) cancel any positive
coefficient at an active coordinate. Each payment increases an
inequality price or changes an equation price. It cannot create a
positive coefficient change later in the order. Round the payment
magnitude up to a multiple of \(10^{-24}\). Write \(h,r\) for the
corrected direction and its full coefficient vector.

Choose the smallest of \(1\) and all the following ratios
\[
        \frac{p_i}{-h_i}\quad(i\text{ an inequality},\ h_i<0),
 \qquad \frac{u_j}{r_j}\quad(j\ne t,\ r_j>0).
\]
Every numerator here is strictly positive by construction. With this
step \(\alpha\) the nonunit prices \(p+\alpha h\) and the nonroot unit
prices \(u_j-\alpha r_j\) have the required signs. The resulting bound
is exactly
\[
          \max\{0,B-u_t+\alpha r_t\}.
\]
If the untruncated bound is negative, assign its opposite to the root
unit price. The code checks this formula and that no further payment
is needed.

A larger step can sometimes improve this bound. Up to the inequality
price limit, estimate the cost of an exhausted unit price by
\(c_j\max\{0,\alpha r_j-u_j\}\), where \(c_j\) is the route estimate.
Starting with slope \(r_t\), add \(c_j r_j\) at the successive unit
breakpoints. Try the first breakpoint where this estimate stops
decreasing, or the inequality limit if none does. Only the exact
triangular correction determines the resulting bound.

Finally reopen the original unscaled matrix. Read one row at a time
and accumulate the two exact identities by the original variable
names. This check needs no second copy of the matrix in memory.
It compares the file digest with the registered input, counts every
price index, checks all inequality signs and requires every residual
including the affine constant to vanish. Keep the smaller checked
bound. A positive upper bound leaves the exclusion open.
The auxiliary LP status alone has no geometric implication.

## Example

Inside the serial scientific watchdog the following choice includes
the preceding rank and group comparisons in the dimension-nine model.
The range is specific to that saved model. The time limit applies to
the proposal, leaving the remainder of the batch for exact checks.

~~~text
scripts/price_compact_angular_tangent.py --model results/compact_distance_20261223/n9/tube1lp --selection pool1 --name tangent1 --seconds 230 --limit 3000 --routes --from-row 570752 --until-row 676946
~~~
