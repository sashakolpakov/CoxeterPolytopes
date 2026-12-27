# The two rank budgets at one occurrence

Let \(p\) be a vertex and fix one occurrence \(T\) of a
spherical component of rank \(r\). Consider every group \(s\)
of at least two directions whose entering wall touches \(T\).
Use the [determined contacts](compact_angular_shared.md), including
a contact that has no marks in \(T\). A group with no such
record keeps the previous tests. A group of size \(a\) with
\(b\) marks in this occurrence uses \(b\) of the \(r\) directions
of \(T\) and \(a-b\) of the \(n-r\) directions outside \(T\).
For every collection at this one occurrence we therefore have
\[
          \sum b\le r,\qquad \sum(a-b)\le n-r .
\]
These two budgets apply before any averaging.

## Which contacts can share the occurrence?

Force the two indicated slots of the records to be the same
occurrence of \(T\). In the [pair test](compact_angular_shared.md)
first compare these two slots, allowing every symmetry of the
component and requiring their marks to be disjoint. Add the
resulting contribution to \(u_h^\top C u_w\) and the excluded
labels from this component. Use the original partial matching
recurrence on the remaining slots with only \(n-r\) rank left.
For each result use the meeting or disjointness test on the
whole mixed product. If a compatible meeting cannot be excluded,
or a disjoint pair is still possible, keep the two records as
neighbors. This test only removes impossible coincidences at
the distinguished occurrence. It makes no assertion about their
compatibility on distinct copies of the same type.

## A linearly weighted count

For nonnegative prices \(d_i\) on the resulting local records,
let \(D_i\) be the largest price of a sequence containing \(i\)
that fits both budgets and is pairwise compatible, with repetitions
also subject to the test. Compute \(D_i\) by taking \(i\)
first and using the [ordered recurrence](compact_angular_network.md)
on its neighbors, keeping both budgets. It terminates because
each step costs at least two directions in total. Equal
neighborhoods with equal costs can be identified. For any
actual occurrence of \(T\),
\[
                 \sum_{i\text{ present}} d_i/D_i\le 1 ,
\]
with zero prices omitted. The denominator of each term is at
least the total price of the actual records.

Use all the records of size at least three as one list. Also
use all records with \(g_h\le1\), divided by the signs at the
eight embeddings. Lists for different signs are disjoint at
a vertex. Finally the two rank bounds by themselves apply to
all determined records without these restrictions. A group
meeting more than one occurrence is counted separately on
each, with the multiplicity of its actual contacts. The
[control](../../scripts/check_compact_angular_slots.py) tests
every measured contact of the eight-dimensional example.
