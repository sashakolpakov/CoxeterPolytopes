# Fixing the number of components in the angular test

Retain the coefficients \(1,1/2\) and the support formulas of
the [common angular calculation](compact_angular_tail.md).
In dimensions eleven and twelve use the already checked
[component arguments](compact_angular_uniform.md) with precisely
these coefficients. In dimensions thirteen through thirty-one,
take the cases where the estimate by largest rank alone was
inconclusive. The same vertex has some number \(c\) of components,
with
\[
                         cr\ge n,\qquad c+r\le n+1,
\]
where \(r\) is the largest rank. Every rank in this part of the
test has only the path type by the descent in the common calculation.

Fix \(c\) as well as \(r\). For a distinguished occurrence of rank
\(r\) put \(k=n-r\). The other ranks \(d\) satisfy
\[
         1\le d\le r,\qquad c-2\le k-d\le(c-2)r.
\]
In the minimization over complementary ranks keep the number of
remaining occurrences as a second index. The value on the empty
list is zero at rank zero. Given the values for \(a\) occurrences,
take the minimum over adding each available rank and its cost to
obtain the values for \(a+1\) occurrences. For the distinguished
component use the entry at \((c-1,k)\). For a component outside
use its own cost plus the entry at \((c-2,k-d)\). The individual
matrix tests are unchanged.

One can also keep the [common square](compact_angular_schur.md)
on cross terms and use the [coupled recurrence](compact_angular_rank_bins.md)
on the same rank and count. Its first component has rank \(r\),
and all later ranks are at most \(r\). Every proposed choice of
tangent parameters is checked with rational inequalities.
Either calculation suffices for the same pointwise inequality.

The [checker](../../scripts/check_compact_angular_gap.py) binds
both prior computations, checks that the lists contain every
required rank, and refines only the uncovered cases. The
unbounded range uses the positive polynomial of the common
calculation. These comparisons are conditional on the stated
geometric arguments. They give no extension of the flag
hypothesis to the two smaller dimensions.
