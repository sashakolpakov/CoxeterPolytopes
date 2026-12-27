# How many original facets can close the directions normal to the polygon?

Let \(K\) be the marked \(D_7\) in a compact nine-dimensional chamber.
Consider any of its seven directions releasing a wall \(j\) for which
a ray stays inside the half-spaces of the walls of the entire polygon
\(F=P\cap K^\perp\), retains \(K-\{j\}\), and would escape to infinity.
The [ray construction](compact_d7_polygon_completion.md) supplies all
seven directions except in the stated quadrilateral with a \(D_8\)
attachment and finite label four or five, where it supplies the six
directions other than the long tip.
Compactness supplies another physical facet \(w\) at the first exit.
It is disjoint from \(F\), while \(K-\{j\}+w\) is spherical. If
several walls truncate the ray simultaneously one can choose any one
of them. For an original facet \(w\) disjoint from \(F\), define
its allowed deletions by

\[
 J(w)=\{j : (K-\{j\})\cup\{w\}\text{ is spherical}\}.
\]

The same seven labels from \(w\) to \(K\) determine every membership
test for this set. Several directions may use the same physical facet,
but all of them must belong to its one set \(J(w)\). Full-chamber Gale
duality also forces a further original wall in the positive support of
each [secondary missing-face circuit](compact_return_supports.md).

The full set \(K+w\) is nonspherical. Every minimal nonspherical subset
includes \(w\) and all of \(J(w)\). It is Lannér and has at most five
members, so \(|J(w)|\le4\). A dotted bond at \(h\in K\) permits only
deletion \(h\). If an ordinary bond \(w,h\) has label at least six,
a spherical deletion of an old node other than \(h\) must leave this
bond as an entire component of type \(I_2\). Hence \(h\) must be a leaf
of \(K\) and that deletion must be its unique neighbor. This treats
all large labels without a cutoff.

For the remaining possibilities the [checker](../../scripts/check_compact_d7_exterior_cover.py)
tests all \(4^7\) assignments with labels \(2,3,4,5\). It computes the
seven spherical deletions by finite Coxeter classification. It rejects
each assignment that has a minimal nonspherical subset of order above
five or with nonnegative determinant. For orders at most five the
inherited exact sign test bounds an algebraic integer and its conjugates.
The cover calculation includes the singleton masks and leaf-neighbor
masks as upper allowances for the unbounded labels. It checks both the
full set and the set with the long tip omitted. A cover in this calculation
must still satisfy all simultaneous wall and metric conditions to be
realizable in a chamber.

There is a further two-wall test when the required directions and the
arcs between them escape from one common anchor \(y\). Suppose exactly
two physical facets outside the polygon truncate those rays. Each ray
has a first wall. In direction \(z\) its first wall maximizes
\((z\cdot w)/(-y\cdot w)\) over the two facets, with a positive
maximum by compactness. The denominator is positive since \(w\) misses
\(F\). If the winners assigned to two directions \(j,k\) differ, the
two continuous functions agree at a point of the arc between them, with
positive value and a finite simultaneous hit. This includes ties at
either endpoint. The positive arc between \(z_j,z_k\) retains every
wall of \(K-\{j,k\}\). Thus \((K-\{j,k\})+w+u\) must be spherical
for every differently assigned pair, with the same two wall labels
throughout. Replacing the mutual bond by orthogonality weakens all
of these tests simultaneously, by spectral-radius monotonicity applied
to the nonnegative off-diagonal contact matrix. The checker tries every
assignment of the shared directions to the two facets. For the six-axis
test a candidate that needs to cover just two axes may have a label
at least six. Deleting its adjacent node must isolate that bond, so
the new wall can touch only the leaf and its old neighbor. The latter
label can only be \(2,3,4,5\) for the second deletion to be spherical.
The symbol seven represents every high bond for these sphericity tests.
