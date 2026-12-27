# Labelled incidences inside the simplex groups

Each [group simplex](compact_angular_groups.md) comes with a minimal
empty intersection \(L\). At the vertex missing side \(h\), the diagram
\(L-h\) occurs as an induced labelled subdiagram of the incident
spherical diagram. It has at most four nodes. The same observation
can therefore be counted once on each side of the following
comparison.

Choose any connected labelled diagram \(B\) of order at most
four with one marked node. Consider all oriented edges, marking
the leaving node \(i\). If \(L-h\) contains \(B\) with mark
\(i\), then so does the component of \(i\) at the vertex.
We count an incidence only once even when there are several
embeddings. With \(z_e\) denoting the squared height of the
edge, this gives
\[
       \sum_{F,h,i}\mathbf1_{B\subseteq L-h}\,z_e
       \ \le\
       \sum_{p,i}\mathbf1_{B\subseteq I(p)}\,z_e.               \tag{1}
\]
The marks must agree. Each left incidence determines a distinct
right incidence, because the vertex and the axis determine a
unique group. The same inequality holds for \(H_p^2-z_e\) and
for \(z_e\) restricted to heavy or complementary exchanges. The
exchanged label is known on the left because both exchanged
nodes belong to \(L\).

Now mark an unordered pair on \(B\). At a vertex of the simplex
with two other sides \(i,j\), this pair spans a triangle. If a
copy with both marks occurs in \(L-h\), the two axes lie in a
single component of the ambient vertex. Each pair at the vertex
determines at most one such triangle. Thus (1) holds also for
these pairs and for weights \(H_p^2\), the common squared height
\(z_{hij}\) of the triangle, \(H_p^2-z_{hij}\),
\(X_i^2+X_j^2\), and the nonnegative sum
\((z_{hi}-z_{hij})+(z_{hj}-z_{hij})\). Only internal pairs
are needed on the right. The left quantities are all linear
in the group weights, while the right quantities are linear
in the original angular observations.

The calculation takes every mark and every connected induced
subset of order at most four, up to permutations preserving the
mark set. It also uses the union of the marks of each fixed
unmarked diagram and the union over diagrams containing a
given label. Each union means occurrence of at least one of the
constituent conditions. Labels from seven on use one symbol.
In the dihedral pool the available side permits the union over
all labels 5, 6 and at least 7, since the actual label must
belong to one of them. At the level of a single occurrence
the implication is still pointwise. This uses neither a list of
vertex diagrams nor a prescribed list of realizable simplexes.

For example, the occurrence of a labelled \(H_4\) in the core
forces a full \(H_4\) component. A larger irreducible spherical
diagram cannot contain it. Counting only ranks or only the
presence of a bond of label at least four would allow the
wrong component to be used in this comparison.
