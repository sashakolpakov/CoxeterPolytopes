# One matrix comparison for the finite ranks

This is a direct check of the [two angle and length sums](compact_angular_tail.md).
It takes as input the full family after the two geometric descent
steps. No recorded list of successful cases is used. From dimension
eleven through twelve a spherical component is a path, a fork \(D\),
or one of the three exceptional \(E\)'s. From thirteen onward only
paths are needed. The same comparison below applies throughout the
finite range. The [quadratic lower bound](compact_angular_tail.md#an-analytic-estimate-on-the-whole-unbounded-range)
applies at every rank starting with 32.

## One component at a time

Fix a vertex, take one component \(T\) of greatest rank \(r\),
and set \(k=n-r\). With \(v=Cf\) the two sums at the vertex
have the lower bound
\[
 A H^2 - \sum_D v_D^\top M_D v_D,\qquad
 H^2=-z^2+\sum_D v_D^\top G_D v_D.
\]
Every occurrence appears in each sum. The [cross-component supports](compact_angular_tail.md#finite-comparison-for-the-shorter-paths)
use one distinguished occurrence \(T\). All the remaining pairs
of different occurrences use a symmetric plane. This writes
\(A\) as one fixed cost and a sum of costs for the other
occurrences. The corrected matrix for each occurrence depends
only on its type, its role and the chosen support parameters.
In particular there is no product between heights on different
components.

For each \(D\) reserve that occurrence and lower bound the cost
\(A\) on the remaining decompositions. If \(D=T\), only the original
distinguished occurrence is needed. Write \(L_D\) for the total
including the reserved costs. The sufficient test is
\[
                 L_D>0,\qquad L_D G_D-M_D\succ0 .
\]
Indeed \(A\ge L_D\) separately for each \(D\), and the term
\(A(-z^2)\) is strictly positive. Integer elimination is on a
matrix whose entries have been rounded downward. It suffices
for the sign of this quadratic on \(v_D\ge0\).

## The same minimum with or without a component count

First allow any number of other components of rank at most \(r\).
Start the minimum at zero for rank zero. At rank \(j\) minimize
the cost of a type of rank \(d\le j\) plus the minimum for
\(j-d\) over all eligible types.
If this estimate fails, one may also fix the number \(h\) of
the other components, decrementing that number with each step.
The possible values are \(h\le k\le hr\). Finally one may fix
the greatest rank \(d\) of the others, with
\(d\le r,\ h-1\le k-d\le (h-1)d\). This just decreases the
rank cap and reserves an occurrence of rank \(d\) if one is
still needed. Empty decompositions are allowed precisely at
rank zero with zero components left.

All three cases involve the same minimum and the same matrix.
The [checker](../../scripts/check_compact_angular_profile.py)
uses floating point only to suggest the points of tangency.
Every support at those points is enclosed by rational arithmetic,
and every matrix is checked by positive integer pivots.
The check is conditional on the geometry and entails no bound
in the unrestricted dimensions nine and ten.
