# Matching the contributions of two entering walls

Consider every maximal simplex of dimension at least two with
the [projected matrix](compact_angular_completion.md) over
\(K=\mathbb Q(\sqrt2,\sqrt3,\sqrt5)\) from the
[common height calculation](compact_angular_conjugates.md).
As there, the extra test omits the triangle labels above six.
The full domain still includes these and all disjoint exchanges.

## One observed component at a time

Let \(p\) be the vertex missing side \(h\), let \(I\) be its old
walls, \(C_I\) their inverse Gram, and \(u_h\) their list of negative
products with the entering wall. Let \(J\) index the edges acquiring
\(h\), and \(R=I-J\). If \(A\) is the Gram of the sides projected
off \(R\) and \(N=-A^{-1}\), then
\[
   g_h=(-p\cdot n_h)^2=1/N_{hh},\qquad
   (C_I u_h)_i=N_{hi}/N_{hh}\quad(i\in J).                       \tag{1}
\]
Indeed the expansion of \(p\) in these sides and retaining walls
has coefficient \(N_{hi}/\sqrt{N_{hh}}\) on side \(i\),
by the [vertex formula](compact_angular_directions.md). Dividing
by the coefficient of \(n_h\) gives the second assertion by
taking products with the old normals. In particular every
old component containing a mark has at least one positive contact.

The rooted tree on the diagonal \(A_{hh}\) gives all components
of \(R\) touched by side \(h\). Each carries a single contact,
since it and \(h\) form a tree. Its label is at most five,
since a larger bond would isolate \(h\) from all other sides.
For each connected part of marks at the deletion of \(h\), take
every possible old spherical component \(T\) and every placement
of the marks furnished by the common matrix. The contacts between
\(h\) and the marks are known. For each branch remaining after
erasing the marks one may place a contact from the rooted tree
whenever the labelled rooted branches agree. Keep the resulting
component only if it gives (1) simultaneously on all the marks in it.

Use a recurrence on the remaining rank and unused contacts of
\(h\). Each chosen component consumes its rank and its indicated
contacts. A branch still unused at the end is a whole additional
old component, touched by \(h\) without a mark. It consumes its
rank just once. This process records for each marked part the
possible components together with their marks and contacts.
For additional components use their possible entries in sorted
order with empty entries as padding. Unaffected components
do not occur in these records. No assumption about their type
or arrangement is needed. Every actual placement survives,
although choices recorded in separate positions need not be
simultaneously realizable.

## When can two groups occur at one vertex?

For a second entering wall \(w\), write \(\mu=-n_h\cdot n_w\).
Resolving both normals at \(p\) gives
\[
      \sqrt{g_h g_w}=\mu+
              \sum_T (u_h)_T^\top C_T(u_w)_T .                 \tag{2}
\]
The sum is over shared **occurrences** of components. A shared
component has the same labelled spherical type on both lists.
Take every isomorphism of the two copies with disjoint sets of
marks. For each such choice record its term in (2). Unshared
components contribute zero. Every shared component saves its rank
once when computing the total required rank. A partial matching
recurrence accumulates possible sums in \(K\) with the minimum
required rank. Exclude choices exceeding the dimension.

There is one further check within a shared component. Consider
a path from a contact of \(h\) to a contact of \(w\), with no
other contacts of either on this path. The two contacts may use
the same node. Clear the path Gram, leaving the two-by-two Gram
with diagonals \(a,b\) and off-diagonal \(-\mu-q\).
For each candidate label with cosine in \(K\), exclude
\(a,b>0,\ ab=(\mu+q)^2\). This would give a parabolic principal
diagram, impossible for a compact chamber. Carry the union of
the excluded labels along the recurrence.

For a meeting pair, (2) now determines the label from the sum.
Use the [conjugation test](compact_angular_conjugates.md) for
the full list of possibilities, including the exceptional labels
8, 10 and 24 possible only for a zero sum. Disjointness requires
the square of one plus the sum to be strictly below \(g_hg_w\).
All comparisons use exact arithmetic in \(K\).

The [control](../../scripts/check_compact_angular_shared.py)
compares the recorded marks and contacts with the eight-dimensional
example and checks its actual pair labels, including disjoint pairs
when present. A surviving pair is a possible value in a necessary
test. The test alone gives no dimension bound.
