# Which vertices can supply a common wall component?

Use the [rank prices](compact_angular_rank_prices.md) on the same
compact chamber, for dimension nine or ten and all labels. Retain
all earlier measurements, one incenter and one common normalization,
including the 26 free feature prices. The joint extension also uses
the [singleton comparisons](compact_angular_native_mixed.md) and
[long corners on sections](compact_angular_long_sections.md).
All are proposed inequalities pending independent geometric review.

Delete the wall exchanged on an edge. A branch left by the
deletion must occur at the other end. If the branch is absent
from the other deletion, the receiver has to supply the whole
component from **outside** its marked component. This is a
restriction even when the two endpoints have the same component
ranks.

For example, on deleting node three of an \(H_4\), counted from
the five end, the branches are a pair of label five and an
isolated wall. If the opposite end deletes a node of \(A_2\),
only an isolated wall is left there. The receiver must therefore
have a separate pair of label five. For an upper bound we can
use all its outside pairs of label at least five. The two ends
of the \(A_2\) together have available mass
\(2P_{A_2,I}-F_{A_2,I}\) in the
[ordered pair notation](compact_angular_rank_pairs.md#marking-a-pair),
where \(I\) denotes that pool. Each outside pair is counted with
its full multiplicity. This requires no new variables.

## A general price

Fix retaining ranks \(R\), source root \(t\) and one branch type
\(D\) of its deletion \(A\). At the opposite root \(u\) write
\(S\) for the branches common to **both** deletions, counting
only identifications of the actual wall sets. Then
\[
 k=m_D(A)-m_D(S)
\]
distinct outside occurrences of \(D\) are required there. For
each possible \(u,k\) take the minimum lower length cosine
over the [matching records](compact_angular_rank_exchange.md)
having these values. This includes all contact classes and all
partial identifications, including pooled labels. Let \(p_{uk}\)
be its lower price for \(ax+by\), using the same three slopes,
rounding and diagonal convention as in the rank prices. Reversal
preserves \(k\) on the diagonal \(u=t\). Group the two
orientations of each such edge before applying its symmetric
price, since only their sum has equal forward and reverse axes.

For a positive threshold \(\lambda\) define
\[
 b_u=(\lambda-p_{u0})_+,\qquad
 d_u=\max_{k>0}\frac{(\lambda-b_u-p_{uk})_+}{k},
\]
using zero when the relevant set is empty. The [generator](compact_angular_branch_prices.py)
uses the positive prices as thresholds up to \(p_{t0}\) if
that entry exists, and omits unchanged tests and singleton marks.
We claim
\[
       aX_t+bY_t+\sum_u(b_u W_u+d_u B_{uD})\ge\lambda W_t .
\]
Here \(B_{uD}\) bounds from above the common edge height squared
summed at \(u\) once per outside occurrence of \(D\). Indeed the
price on the edge plus \(b_u+kd_u\) is at least \(\lambda\).
Sum over all departures from \(t\) and reverse. For the term
\(b_u\) we may include all edges arriving at \(u\). For the
term \(d_u\) we may include all outside occurrences, since
they cover the \(k\) required ones. These increases use only
nonnegative coefficients. In particular there is no assumption
that the most favorable receivers for different departures can
all be used at once.

## The outside supply

The receiver root \(u\) lies in an irreducible component \(U\)
at a partition \(L\) determined by \(R,u\). Write \(J\) for its
node orbit. At a fixed occurrence of \(U\) and another of \(D\)
the available weight is exactly
\[
       |J|H^2-\sum_{i\in J}X_i^2 .
\]
If \(J\) contains all nodes use
\(B_{uD}=|J|P_{UD}-F_{UD}\) at \(L\). Otherwise use the
[axis lower comparison](compact_angular_contact_moments.md)
on the orbit to subtract a lower bound. More precisely,
\(\sum_{i\in J}X_i^2\ge r E_U+s\delta\) follows by comparing
the coefficients of \(f_j f_l\) in the two quadratic forms,
then using \(f_j f_l\ge\rho\delta\) on each nonnegative
remainder. The [earlier bound](compact_angular_rank_parts.py)
computes \(s\) at \(\rho=1/232\). Multiply it by
\(232\rho\) with \(\rho=1/70\) in the two target dimensions
and \(1/232\) on the control. This gives the upper bound
\[
                 |J|P_{UD}-r V_{UD}-s' D_{UD}
\]
with \(s'\) the rescaled coefficient. Equal types here count
distinct ordered occurrences. This argument uses every
possible outside component, without bounding the number of
facets or the length of an edge. The local check evaluates
these rows on the actual rank and pair moments in the compact
eight-dimensional example.
