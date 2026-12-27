# Two newly acquired walls at one vertex

Work at any vertex \(p\) of a compact chamber with old wall
set \(I\). Use the records for two different entering walls
\(h,w\) in the [continuation test](compact_angular_continuation.md).
The old walls have Gram \(G\). On each irreducible component
keep the negative products \(u,v\) with these two walls, including
all contacts on components that have no marked nodes.
For each group the data are determined up to symmetries on one
component at a time. Allow all partial identifications of the
two sets of occurrences, and every identification by a symmetry
with disjoint marks. No component disjoint from the two sets
of contacts need be specified.

Write \(g_a=(-p\cdot n_a)^2\) for the two squared heights.
With \(\mu=-n_h\cdot n_w\), the [mixed product](compact_angular_shared.md)
requires
\[
        \sqrt{g_hg_w}=\mu+u^\top G^{-1}v.
\]
When \(\mu>1\), retain the entire disjoint range. In this case
the two entering walls have no common point. In the remaining
case the comparison supplies the actual label and \(\mu^2\)
in the field of the contact data. If \(\mu\) is outside
the field, the two walls touch disjoint sets of components
and every mixed term below is zero.

## One determinant

For \(S\subseteq I\) write \(C_S=G_S^{-1}\) and form
\[
   (a,b,c)=
   (u_S^\top C_Su_S,\ v_S^\top C_Sv_S,\ u_S^\top C_Sv_S),
   \qquad D_S=(1-a)(1-b)-(\mu+c)^2 .
\]
All three entries add across old components. After clearing
the normals of \(S\), the Gram on \(h,w\) has diagonal
\(1-a,1-b\), mixed entry \(-\mu-c\) and determinant \(D_S\).
This gives two tests.

1. If \(a,b<1\), then \(D_S=0\) gives a singular positive
   semidefinite subdiagram and contradicts compactness.
   Use all subsets of one component at a time and add their
   triples. Partial sums with a negative determinant may be
   omitted, since the triples are nonnegative and the determinant
   decreases as long as both diagonal entries remain positive.
   The [single-wall test](compact_angular_affine.md) already
   forbids a diagonal entry of zero.
2. When \(i\) is a mark of \(h\) and \(j\) a mark of \(w\),
   take \(S=I-\{i,j\}\). The two diagonal entries are positive
   by the spherical replacements at the adjacent vertices.
   The polygon obtained by releasing \(i,j\) is a quadrilateral
   exactly when \(D_S>0\). Indeed in that case the spherical
   walls \(S,h,w\) define a vertex, adjacent to both endpoints
   reached by releasing \(i\) and \(j\). In the other direction
   the opposite vertex of a quadrilateral has exactly these
   incident walls. The two groups differ, so a triangle is
   impossible.

The number of positive determinants must be the common integer
of the continuation calculation. This time the single choice
of contact identifications is retained across all the marks.

## The same data at the neighbor

Move along the edge releasing \(j\) and acquiring \(w\).
The new old set is \(I-j+w\), and the two exterior walls
of interest are \(h,j\). To compute their contacts erase
\(j\) from its component and keep the contacts with \(j\)
on the remaining branches. Join exactly the pieces touched
by \(w\) to this new node. Retain also the contacts of \(h\)
with \(w\) and of \(j\) with \(w\). Previously omitted components
are orthogonal to the new contacts as well. No choice of
additional walls is needed.

The new vertex has a spherical set of walls. For either
exterior wall with negative products \(b\) and inverse of
the old Gram \(C\), compute \(g=b^\top Cb-1\).
The directions at which that exterior wall enters are exactly
the roots \(l\) with \((Cb)_l^2/C_{ll}>g\), by the
[projection argument](compact_angular_legs.md).
The reverse group acquiring \(j\) has the same size as
the group acquiring \(w\), since the edge belongs to the
same maximal simplex. When at least two directions now
acquire \(h\), that record is again in the field scope.
For this step use only direct labels from two through six
on \(h,w\). Leave the other choices with the determinant
and the original continuation tests.

If both new groups are in the family under consideration,
require the new pair of records with its actual common
contacts to be present as well. Repetition reaches a fixed
point since the number of pairs is finite. Every actual
occurrence has its prescribed neighbor at every pass, so
these requirements preserve all actual chambers.
The compression identifying interchangeable components and
interchanging the two incoming walls preserves multiplicities
of the directed moves. In particular each such move is
reversible, since on reversing, the exterior label is the
old contact with \(j\), which was at most six.

The [arithmetic check](../../scripts/check_compact_angular_squares.py)
uses the actual two contact lists of each pair of groups in
the compact dimension-eight example. It compares the number
of quadrilaterals and the multiset of returns in each direction
against measurements at adjacent vertices. The abstract
calculation uses complete families of component slots and
no preselected list of spherical vertex diagrams. It is a
necessary test, with a separate review required before any
dimension bound can be changed.
