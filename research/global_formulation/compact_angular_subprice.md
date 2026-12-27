# Repricing part of an exact upper bound

The [search script](../../scripts/reprice_compact_angular_identity.py)
uses the frozen compact scalar LP in dimension nine or ten after
registration, replay and native preflight. It starts from an
[inherited rational identity](../../scripts/prepare_compact_angular_row_pool.py).
The face measurements, chamber assignment and original scientific
rows are unchanged. This auxiliary search can reduce previously
positive multipliers, and it leaves all 26 feature equations free.

## The quantity to minimize

Use \(s=\mathtt{slack}\), \(t=\mathtt{total}\) and write \(A_i x\ge0\)
for a homogeneous inequality, including the unit rows \(x_j\ge0\).
An equation has right side zero and allows a multiplier of either
sign. Exclude the affine cap. The inherited identity reads
\[
       e_s+A^\top p=B e_t .
\]
Here \(e_j\) is a coordinate vector. Choose a vector \(u\) by
copying some inequality prices of \(p\), including every unit
price, and giving other rows price zero. Put \(d=A^\top u\).
The remaining prices \(p-u\) have the required signs. For \(t=1\)
the identity gives \(s\le B-d^\top x\).

Minimize \(d^\top x\) over nonnegative \(x\) with \(t=1\) and
the selected rows. The normalization is legitimate on every
actual chamber since total squared height is positive. Choosing
the zero vector instead would lose any positive lower bound.
Every row with a released price is available to the search,
including unit rows through the variable lower bounds. Thus the
objective is nonnegative on the selected system. A coordinate
outside the selected rows can be discarded since only its
nonnegative unit price contributes to the objective.

Suppose we can prove \(d=A^\top v+\Delta e_t\) with the usual
price signs. Then
\[
          e_s+A^\top(p-u+v)=(B-\Delta)e_t .
\]
This also works with a convex combination of the old and new
prices. The numerical output merely proposes \(v\). In particular
no feasibility, infeasibility or optimality conclusion uses the
status of this minimization.

## Which multipliers change

Keep every equation, all selected new comparisons, and every
priced nonunit inequality involving \(t\). Add up to the requested
number of other priced inequalities ordered by
\(p_i\max_j|A_{ij}|\). This score is invariant under positive row
scaling compensated by the inverse price scaling. Release the old
inequality prices on this selection and the unit rows once. The
old equation prices remain as a starting value for unrestricted
changes.

If a numerical point is available, later rounds can use up to
3,000 additional rows per round. The
[violation ordering](compact_angular_residual.md) tests the
zero extension of that point on the original rows. This changes
the available new prices while keeping \(u\) fixed. No assertion
is made about whether the omitted coordinates can be filled in.

## Scaling and repayment

Use the [ordered payments](compact_angular_routes.md) to estimate
the cost of each positive coefficient error in units of total.
The column scales are powers of two between 1 and \(2^{12}\),
increasing with the estimated cost. Check the sign and order of
each payment on the exact original row. In the numerical search
write \(x_j=2^{h_j}y_j\), keep \(h_t=0\), multiply row \(i\)
by \(2^{k_i}\), omit the constant objective term at \(t=1\)
and multiply the remaining objective by \(2^g\). Each numerical
row price \(v'_i\) therefore proposes \(2^{k_i-g}v'_i\) in the
original units. The column factors cancel. Round to the nearest
multiple of \(10^{-24}\) and clip negative inequality prices to
zero. Every nonzero original row entry on the selected LP must
survive the transport.

Let \(u_0\) be the unit part of \(u\). At
\(\alpha=1,1/16\) start from the exact prices
\[
        p-u_0-\alpha(u-u_0)+\alpha v.
\]
Leaving out the old unit prices makes their full slack available
to absorb positive errors. Compute the coefficient changes
relative to \(p\) exactly. In reverse order, cancel a remaining
positive error at \(j\ne t\) with its checked oriented row,
rounding the necessary positive amount up to a multiple of
\(10^{-24}\). This introduces no positive error later in the
order. If the resulting change at \(t\) is \(r_t\), use
\(\max(0,B+r_t)\) as the new bound and pay every remaining
negative coefficient by its original unit row.

Save the release, scales, selected rows, proposals and correction
summaries. The smallest proposed corrected bound is checked
independently of the packed representation by reading the full
original model and recomputing all coefficients, the constant and
the price signs. Recheck the inherited identity in the same way.
Keep both identities and use the smaller checked bound, retaining
the incumbent on a tie. With no usable proposal the inherited
identity is rechecked alone. Any strictly positive bound leaves the
exclusion open.

The command below belongs inside the serial scientific watchdog.
The numerical time allowance is split over the requested rounds.

~~~text
scripts/reprice_compact_angular_identity.py --model results/compact_distance_20261223/n9/tube1lp --selection pool1 --name subprice1 --seconds 420
~~~
