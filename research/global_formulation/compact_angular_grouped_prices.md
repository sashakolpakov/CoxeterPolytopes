# Keeping an earlier price identity in a smaller search

Use a frozen scalar model after registration, exact reduction, chain
replay, conditioning, the second fixed-point audit and native preflight.
The [search](../../scripts/price_compact_angular_grouped.py) changes
only the space of proposed prices. All validity checks refer to the
original model, with the same geometry and original rational entries.

Write the homogeneous rows as \(a_i x\ge0\) or \(a_i x=0\), including
the variable signs. Let \(q\) denote ordinary mass and \(r\) total
squared height. Start with an exact certificate
\[
 b_0 e_r-e_q=\sum_i y_i^0 a_i .
\]
The affine cap has zero multiplier, and each old price on an
inequality is nonnegative. Select a set \(S\) of original rows.
It includes the latest added families, the 26 free feature equations
and unpriced comparisons in the preceding selection. Use a budget of
additional old rows, ordering them by
\(\lvert y_i^0\rvert\max_j\lvert a_{ij}\rvert\).
This ordering affects only the search. It drops no term from the identity.

The complementary sum is
\[
 v=b_0e_r-e_q-\sum_{i\in S}y_i^0a_i .
\]
Use an individual price on each member of \(S\) and a nonnegative
price \(t\) on \(v\). Every variable remains nonnegative. In
particular, old unit prices are included in \(v\) and further unit
prices can be added independently. The new search can still recover
the old identity by setting \(t=1\) and using \(y_i^0\) on \(S\).

For the floating-point proposal only, raise a nonzero coefficient
of \(v\) of magnitude less than \(\max_j|v_j|/2^{37}\) to this
positive threshold. This retains the support, and the new row is
implied by the exact row and nonnegativity. The exact sum is saved
separately. The [rational correction](compact_angular_ratios.md)
uses the original \(v\) throughout, including its smallest entries.
It applies the triangular payments on original constraints only.
Expand the final price \(t\) back to all unselected old prices
as \(t y_i^0\). Together with the new prices, this gives weights
on original rows. Recheck both certificates against every coordinate
of the frozen input, including signs and the constant.
Keep the certificate with the smaller upper bound for the next
model. A tie retains the inherited certificate. In either case
the trial identity and both verification results remain available.

The point from the auxiliary calculation may violate any number of
individual constraints. The solver status, the graph of violated
constraints and all price orderings are diagnostic only. Only a
checked identity with zero bound can exclude a chamber whose \(q>0\).
