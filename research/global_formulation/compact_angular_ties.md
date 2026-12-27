# A single two-weight certificate starting at eleven

Use the [global angular and length sums](compact_angular_uniform.md)
and the [rank minimum](compact_angular_profile.md) at **every**
dimension from eleven through 31. In case of a tie at rank four,
give a fork priority over a path. This convention discards no
vertex. Wherever a fork can lead, the test with that leader
allows every other type of the same or smaller rank.

The [checker](../../scripts/check_compact_angular_ties.py) reconstructs
the rank and multiplicity ranges, including the support tests with
an unrestricted count. Each recorded support is used only to supply
points of tangency. For a fixed count and second largest rank it
is permissible to use a tie among the largest components.
In the two cases in dimension eleven with a leading path of
rank four, a second rank four and three or four further components
including that second occurrence, it is enough to allow only
paths. The remaining rank after the two leaders is three.

If two equal leaders are reserved, take the same internal support
on both. For every pair between them use the right-angle
support at the suggested height fractions of their two axes.
Add the sum of its intercepts to the fixed cost. Add to each
leader's subtracted diagonal the sum of the corresponding
slope magnitudes divided by its inverse Gram diagonal. By
symmetry this is the same for each occurrence. The other pairs
use the original rule, now with two leader contributions for
each outside occurrence. Minimize over the remaining rank
and count with the same recurrence. This is just the original
matrix test with two occurrences distinguished.

The [analytic estimate](compact_angular_tail.md#an-analytic-estimate-on-the-whole-unbounded-range)
on the same sums closes every larger dimension. In the descent
argument the least hypothetical dimension above eight is used
throughout. A meeting label at least four first gives a smaller
Coxeter face if the dimension is at least eleven, and a fork
gives one if it is at least thirteen. These steps explain the
component families in the recurrence. This certificate does
not establish the two unrestricted exclusions needed in
dimensions nine and ten. The mathematical argument is subject
to independent review.
