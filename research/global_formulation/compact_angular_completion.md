# Completing a simplex Gram matrix from two vertices

Let a [group simplex](compact_angular_groups.md) have sides
\(S\), dimension \(a=|S|-1\ge2\) and retaining walls \(R\).
Its side normals after projection off \(R\), **before normalization**,
have Gram
\[
                   A=G_S-B C_R B^\top ,
\]
where \(B\) is the matrix of negative products between sides
and retaining walls. Every proper principal submatrix is positive
definite. The full matrix has one negative eigenvalue since the
simplex is compact in its span. We use the following observation
to find the possible entries of \(A\) without specifying \(R\).

## A connected set of marks

Make a graph on \(S\) by joining \(i,j\) if \(A_{ij}<0\).
They are joined exactly when there is a direct bond or a
path with all internal vertices in \(R\), by inverse positivity
on each connected component of \(R\). The graph on \(S\)
is connected. Indeed a minimal empty intersection contains
all of \(S\) and is connected. Its paths project to walks
in this graph.

Let \(J\subsetneq S\) be nonempty. The components of the
induced graph on \(J\) are precisely the nonempty sets of marks
in the components of the spherical diagram \(R\cup J\).
For any such connected set \(I\), its matrix \(A_I\) is the
Schur complement in **one spherical component** \(T\) with
the nodes of \(I\) marked. Equivalently
\[
                 (A_I)^{-1}=(G_T^{-1})_{I,I}.
\]
The formula also holds with \(J\) in place of \(I\), with
zeros between the separate components. In particular every
mark at a vertex knows both its original inverse diagonal
and its side norm after projecting off the entire retaining
set. If the same marks occur at different vertices, all the
entries of the common projected matrix agree.

## Only one missing entry

Every finite connected graph with at least two vertices has
at least two vertices whose deletion leaves a connected graph.
Take two leaves of a spanning tree. Choose two such sides
\(h,k\), using the first two in the fixed order to avoid
duplication. Both \(A_{S-h}\) and \(A_{S-k}\) therefore occur
in the single-component calculation. Glue them along the equal
submatrix \(A_{S-\{h,k\}}\). Only \(A_{hk}\) remains
undetermined. Zero requires the direct label two. Every nonzero
possibility occurs in the single-component table on the proper
subset \(\{h,k\}\), with the same two diagonals and the same
direct label. Test all remaining deletions by the same rule.

For each deletion, sum the minimum numbers \(|T|-|I|\) of
unmarked nodes needed in its separate connected parts.
This cannot exceed \(n-a\). This necessary test allows
different realizations at different deletions. A common
realization is not asserted. The argument never lists the
unmarked vertex forests or requires a cap on disjoint distances.

## Large labels and exact labels of entries

If a bond of label at least six joins a side to a retaining
wall, that pair is isolated in every spherical diagram
containing the bond. Every third node occurs with it after
some side deletion since \(|S|\ge3\). The pair would therefore
be separated from the other sides, a contradiction. The same
reasoning rules out such a bond between two sides when there
are at least four sides. A retaining component with a bond
of label at least six has no contact with any side. Thus the
only remaining case is a direct bond between two sides of a
triangle. It has two unit diagonal entries after projection.
Use separate symbols for six and the entire tail starting
at seven. There is no other entry of the projected matrix
that involves the value of this label.

For the other entries the program uses outward rational
intervals evaluated on the spherical components. An entry
receives an integer label only after the endpoints of its
interval have the same nearest integer on the chosen grid.
Equal actual entries must therefore have the same label.
A label represents the entire containing interval, so even
a collision would cost only sharpness. The program checks
that no positive negative product is labelled zero. The
direct Coxeter labels are also matched independently.

## Compatibility with earlier information

Clearing just the retaining nodes of a
[marked pair of obstructions](compact_angular_intersection.md)
gives upper bounds on the diagonal entries and lower bounds
on the negatives of the off-diagonal entries. The same holds
with just the first obstruction. These tests are applied
with outward rounding. At each deletion the marked component
must admit every one of its roots in the corresponding
[set of allowed matches](compact_angular_extension.md).
Existence of at least one such component is required per
connected part. None of these tests removes an actual simplex.

## Remembering the spherical component of a side

When labelling a diagonal \(A_{ii}\), record also the connected
component of \(i\) in \(R\cup\{i\}\), rooted at \(i\).
For a nonzero off-diagonal record the connected component of
\(i,j\) in \(R\cup\{i,j\}\), rooted at \(i\) with a second
mark at \(j\). The transpose entry carries the reversed marking.
These trees are obtained inside any one spherical component
containing those marks by erasing the other marks and taking the
remaining component of the root. No node outside that component
could enter after more deletions. Thus the extra labels agree
on all overlaps. The tree code recursively sorts the children
by bond and marked branch, starting from the root.

Write \(R_i\) for the retaining nodes in the single-root component.
If the pair is connected its doubly marked tree has order
\(2+|R_i\cup R_j|\). Otherwise \(R_i\cap R_j=\varnothing\).
The labels therefore give all pairwise intersection sizes. For
every subset \(J\) of the sides, require
\[
      \sum_{i\in J}|R_i|-\sum_{i<j\in J}|R_i\cap R_j|
                        \le |R|=n-a .
\]
Each node in the union contributes at most one on the left.
The test uses only the two rooted records from the same
one-component calculation.
