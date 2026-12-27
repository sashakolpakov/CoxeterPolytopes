# Bounds in ordinary vertex units

The angular problem caps the total squared height at one. All other
rows are homogeneous. A chamber gives positive ordinary vertex mass
\(\sigma\), positive whole-chamber mass \(S_0\), and, in the
[ordinary moment extension](compact_angular_transport_moments.md),
positive \(\theta\). The question is whether any of these quantities
can be proved zero. Their size in units of the total squared height
can be misleading. The cap is unnecessary for a homogeneous comparison
of two counts.

## Identifying coordinates bounded by ordinary mass

Omit the cap, retaining the full nonnegative coordinate set. Start
with \(B=\{\sigma\}\) and orient each equation both ways. In a row
\(a x\ge 0\) whose positive terms are already in \(B\), put each
negative coordinate in \(B\) as well. Indeed, given the previously
established inequalities \(x_i\le C_i\sigma\), we have
\[
      x_j\le\frac{\sum_{a_i>0}a_i C_i}{-a_j}\,\sigma
                     \quad(a_j<0).
\]
This also applies to an empty numerator. Start with \(C_\sigma=1\).
Thus every recorded coordinate has a finite bound. The program uses
[zero propagation](compact_angular_columns.md) on the support omitting
\(\sigma\) and replays the oriented implications in forward order.
This computes exactly the closure under the displayed rule. Other
positive combinations of rows can bound additional coordinates.
For example, the first transport budget puts all entries of the
ordinary wall matrices and the pooled energy into \(B\) immediately.

The [search](../../scripts/solve_compact_angular_bounded.py) takes
all homogeneous rows supported on \(B\), with a separate nonnegative
unit price available in every column. It includes the 26 original
feature equations with free prices throughout. Another source of
comparisons is pairs of rows whose coefficients outside \(B\) are
opposite up to positive scale after orienting equations. A positive
combination cancels all those outside terms. The optional width
limits how many outside terms are examined for such matches. The
search includes the two **original** rows independently, with all
their original signs and coefficients. Neither the support test nor
the width restricts which chambers the proof covers.

## What a certificate proves

Use the [count pricing LP](compact_angular_counts.md) with these
chosen rows. For each requested comparison \(c^\top x\le b\,t^\top x\),
read every multiplier back from disk and verify the identity on the
full frozen model, including every outside column. In particular,
\(S_0\le bS_n\) gives at least \(\lceil1/b\rceil\) vertices when
\(b>0\). A certificate \(S_0\le0\) excludes the chamber. In the
extended model the same applies to \(\theta\le0\), since every
summand \(\delta^2/H_p^2\) is strictly positive before the common
normalization. A positive upper bound proves neither feasibility
of the whole LP nor existence of a polytope. This is a search for
linear combinations of existing rows and adds no geometric constraint.
