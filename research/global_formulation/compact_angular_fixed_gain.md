# Searching for a finite decrease in a verified upper bound

The [price search](../../scripts/price_compact_angular_fixed_gain.py)
uses a registered scalar model after its own reduction, replay,
conditioning, second audit and native preflight. It takes the
[transferred proof](../../scripts/transfer_compact_price_chain.py)
on the new original rows. The geometric measurements are unchanged.
This is an untested method proposal.

## Keeping the available prices in the search

Let \(V\) be ordinary vertex mass, \(M\) total squared height and
\(\sigma=V/M\) for \(M>0\). With one unit row per variable set aside
and the affine cap unused, the incumbent has the form
\[
              e_V + A^\top p + u = B e_M .
\]
The unit prices \(u\) and the inequality prices in \(p\) are
nonnegative. All equation prices, including the 26 feature prices,
remain free. In the [tangent calculation](compact_angular_tangent.md)
a descent direction can consume a tiny positive price almost
immediately. Here the available amounts enter the auxiliary LP.

Choose a desired decrease \(\Delta>0\). Seek a price direction \(h\)
and a fraction \(0\le w\le1\), putting \(r=A^\top h\), with
\[
 r_M+w\le0,\qquad r_j\le u_j/\Delta\quad(j\ne M),\qquad
 h_i\ge-p_i/\Delta\quad(i\text{ an inequality}).
\]
With all budgets satisfied exactly, take \(p'=p+\Delta h\) and
\(u'_j=u_j-\Delta r_j\) for \(j\ne M\). The resulting bound is
\(\max(0,B-u_M+\Delta r_M)\), assigning any negative excess to the
unit price at \(M\). Thus a fraction of one would attain the target
unless the bound already reaches zero. No division by chamber count
is needed. The search does not exclude directions of chamber count
zero by assumption.

## Numerical proposals and exact recovery

Keep the incumbent outside the selected row set. On selected rows
use nonnegative variables \(z_i^+,z_i^-\) with
\(h_i=2^{k_i}(z_i^+-z_i^-)/L\) and store \(Lw\), where
\(L=2^{\text{power}}\). Omit a negative variable only for an
unpriced inequality. Bound a negative inequality variable by
\(Lp_i2^{-k_i}/\Delta\). Coordinate \(j\) has additional scale
\(2^{s_j}\) on the coefficients and budget. The root scale is one.
The powers keep nonzero matrix entries above the solver's small
coefficient threshold. Finite budgets are capped at \(10^{18}\)
only for this guide. The objective minimizes
\(-Lw+2^{-\text{penalty power}}\sum_i(z_i^++z_i^-)\). This modest
penalty discourages cancellation. Zero is feasible.

Initially include the root and coordinates with
\(u_j\max(1,c_j)\) below or equal to a threshold, using estimated
[payment costs](compact_angular_routes.md) \(c_j\). After each
proposal round the actual price changes to the grid \(10^{-24}\),
clip at the exact inequality bounds and compute the change in
**every** original coefficient. Add violated omitted budgets in
decreasing order of estimated payment cost times excess. The
recorded limits bound the number of rounds and added coordinates.

Independently of this prioritization, each proposal receives the
full [rational correction](compact_angular_subprice.md) against
the old unit prices. The ordered payments can undo some or all of
the proposed gain. Reopen the unscaled model, check the file digest,
and verify by variable name the signs, indices, affine constant and
all coefficients of both the best candidate and the incumbent. Keep
the smaller verified bound. A failed search or positive bound gives
no exclusion.

## Initial selections

Under the serial scientific watchdog, after the corresponding
preflight and transfer to a selection named **pool1**, two independent
example argument lists are

~~~text
scripts/price_compact_angular_fixed_gain.py --model results/compact_distance_20261223/n9/gale2lp --selection pool1 --name gain1 --seconds 300 --gain 1/200 --limit 5000 --rounds 4 --focus-from 676946
scripts/price_compact_angular_fixed_gain.py --model results/compact_distance_20261223/n10/gale2lp --selection pool1 --name gain1 --seconds 300 --gain 1/200 --limit 5000 --rounds 4 --focus-from 982303 --from-row 893955 --until-row 893980
~~~

The zero-based focus cutoff affects only unpriced inequalities
in the supplied pool. The additional interval uses an exclusive
upper end. In dimension nine the cutoff keeps the enclosing-ball
and Gale additions. In ten the extra interval restores the 25
pair-union rows preceding the shared-height comparisons. Omitting
the cutoff keeps every new candidate from the pool. The optional
route flag includes the payment rows for the initially selected
coordinates. All payment rows remain available for exact repair.
