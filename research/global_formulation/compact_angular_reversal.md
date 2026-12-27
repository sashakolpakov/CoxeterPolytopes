# One record for the two orientations

Consider an edge \(pq\) on no triangle. Write \(i\) for the
leaving wall and \(h\) for the entering wall, and let \(R\) be
the walls containing the edge. This calculation applies when
the exchange label is finite through six and neither marked
component is a pooled dihedral. Every other edge keeps the full
constraints. Use the [contact records](compact_angular_affine.md)
at the two ends.

## The common information

Each component of \(R\) meets \(i\) in at most one bond and
\(h\) in at most one bond. Indeed adding either node to \(R\)
gives a forest. For each component with at least one bond, record
its spherical type and the two optional contacts, with nodes and
labels, up to **one common symmetry** of the component. Keep
the sorted multiset and the label of \(i,h\). A record at \(p\)
determines this multiset by deleting \(i\) from its marked
component. A record at \(q\) gives the same multiset with the two
columns interchanged. Reversing twice must recover the record.
The unused components are arbitrary and are never specified.

For a marked minimal empty intersection, place its at most three
retaining vertices on these components. On a component retain
the set of masks for which all labels including noncontacts
agree. A connected part of the retaining vertices must have all
of its nodes in a single mask. Combine disjoint masks on distinct
components. All the vertices of the minimal intersection must
be covered because its diagram is connected. The full test
requires the correct minimal intersection and reversed contacts
for the same branch assignments.

## The length

Let \(C\) be the inverse Gram on \(R\), and let \(x,y\) give the
negative products of \(i,h\) with \(R\). Write \(\mu=-n_i\cdot n_h\).
Compute
\[
            A=1-x^\top Cx,\quad B=1-y^\top Cy,\quad
            Q=\mu+x^\top Cy .
\]
Each cost is a sum on just the recorded components.
The Gram in the hyperbolic edge line has positive diagonal
\(A,B\) and mixed entry \(-Q\). Thus \(W=\cosh^2 L=Q^2/(AB)\).
At \(p\) the squared height of \(h\) is \(B(W-1)\) and at
\(q\) that of \(i\) is \(A(W-1)\). All three quantities are
checked against the same contact assignments. This is a local
necessary test. Contact records satisfying it need not occur in
a chamber.

The [control](../../scripts/check_compact_angular_reversal.py)
uses all finite exchanges of the compact eight-dimensional
example with the two marked components outside the dihedral pool.
That example has only disjoint exchanges on edges outside triangles.
The common record and length formulas also hold on edges in triangles,
so the check tests those identities there as well. A separate
singleton control exchanges an isolated node with the central
node of a seven-node chain. Its role is to check local arithmetic.
