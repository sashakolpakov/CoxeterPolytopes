# Heavy bonds and two directions in a simplex

These [ordinary incidence rows](compact_angular_group_marks.py) apply to every
compact hyperbolic Coxeter chamber of dimension nine or ten. The same proof
applies in dimension eight for control. They extend the
[group counts by retaining type](compact_angular_flag_groups.md), with the
same common positive scale, interior point and all 26 free feature prices.
They impose no bound on distances, labels or the number of walls. Independent
source review and a dimension exclusion remain open.

## The two counts

At a vertex of a \(d\)-face \(F\), call the \(d\) directions of its edges
released. Each direction is indexed by the unique original wall dropped
on that edge. Group the released directions by the original wall entering
at their other endpoint. The [simplex argument](compact_angular_groups.md#partition-the-directions)
applies after restricting to \(F\). Two directions are in the same group
exactly when they span a triangle. A group of \(j\) directions spans a
\(j\)-simplex, whole as a group in \(F\) at all its \(j+1\) vertices.
Indeed those vertices are pairwise adjacent and already exhaust their
degrees in this simple \(j\)-face. An extra direction making a triangle
with a reverse edge would give an additional triangle through that edge
at the original vertex. The groups in \(F\) can be smaller than those
in the ambient chamber.

Make the following marks using the **full ambient diagram at the vertex**.

* Mark the two endpoints of each bond of label at least four.
* For each component \(F_4\) or \(H_4\), mark as one unordered pair its two
  nodes outside the heavy bond. Call this a light pair.

Every spherical component has at most one heavy bond. Thus the single
marks and the pairs occupy disjoint nodes. At a vertex count each mark
only when all its nodes belong to one group in \(F\). Let \(G_j\) count
the groups of size \(j\), \(E_j\) their marked endpoints and \(W_j\) their
light pairs. Sum over the vertices of \(F\). In particular \(G_j\) counts
each whole \(j\)-simplex \(j+1\) times. By disjointness,
\[
 E_j+2W_j\le jG_j,\qquad W_3\le G_3,\qquad W_1=0 .
\]

## What one simplex forces

Write \(K\) for the original walls retaining one of the group simplices
of dimension \(j\ge2\), and \(A\) for its \(j+1\) original side walls.
Its vertex missing side \(h\) lies on \(K\cup(A-\{h\})\), with group
\(A-\{h\}\) in \(F\). The set \(K\cup A\) has empty intersection.
Choose **one** inclusion-minimal empty subset \(L\) of it. Every such
subset contains \(A\), since omitting any side gives a vertex.
The [minimal intersection argument](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls)
gives a connected Lannér diagram \(L\) of order at most five. This proves
\(j\le4\). It uses positive definiteness for meeting sets and excludes
singular positive semidefinite subdiagrams by compactness. No Coxeter
property of \(F\) or of the simplex is needed.

The diagram \(L\) has a heavy bond. Every pair in it meets. A cycle
with all bonds simple is affine if chordless, and any cycle on a proper
subset is already nonspherical. A simply laced tree of order at most
five is spherical or contains the affine four-arm star. Choose one
heavy bond \(e\), preferring a label at least five if present.
Use this **same** \(L,e\) at all vertices of the simplex.
Other minimal supports may exist and give no additional charge.

If both ends of \(e\) belong to \(A\), they give two endpoint marks
at each of the \(j-1\) vertices missing neither. If just one belongs
to \(A\), it gives one mark at each of \(j\) vertices. If neither does,
\(j=2\) and \(L\) has order five.

We need an extra fact when \(|L|=5\). There is a four-node subset
containing \(e\) of type \(H_4\) or \(F_4\).

* For a label at least five, extend \(e\) to a connected four-node
  subset. It is spherical and hence \(H_4\) by the finite list. The
  label is five.
* With labels only three and four, the
  [tree test](compact_angular_omitted.md#two-elementary-diagram-facts)
  rules out a minimally indefinite tree. A shortest cycle must use
  all five nodes. Two fours would give a proper affine path with
  end bonds four, either adjacent or separated by a single three.
  The unique four becomes the middle of \(F_4\) on deleting the
  vertex opposite it.

Both four-node types have no connected spherical extension. If
\(L-A\subseteq e\), the omitted fifth node is a side \(h\). At the
vertex missing \(h\), this four-node subset is a full component, and
its two light nodes belong to the group \(A-\{h\}\). They contribute
one light pair in addition to any endpoints already counted.

These alternatives give the rows
\[
\begin{aligned}
 E_2+2W_2&\ge \tfrac23 G_2,\\
 E_3&\ge\tfrac34G_3,& E_3+W_3&\ge G_3,\\
 E_4&\ge\tfrac65G_4,& W_4&\ge\tfrac15G_4 .
\end{aligned}
\]
For a triangle, the only case needing the light pair has both bond
ends retained by the simplex. For a tetrahedron, the only case giving
fewer than four endpoint marks has exactly one end retained, so
\(L\) has order five and that end is its only extra node. For a
four-simplex \(L=A\). These counts are per simplex before division by
\(j+1\). At each vertex the directions of distinct groups are disjoint,
so no mark pays twice. The choice of support is only a proof device.
The columns count actual marks independently of the choice.

For comparison, let \(E\) count all released endpoints, and \(\widehat W\)
all light pairs whose two directions are released. Adding the rows gives
\[
 E+2\widehat W\ \ge\ \tfrac23G_2+G_3+\tfrac85G_4 .
\]
The separate rows prevent singleton endpoints or light pairs split
between groups from paying for a triangle. They also keep different
group sizes separate. The facet equations below enforce this distinction
through successive restrictions. The implementation uses the separate
rows, so the displayed aggregate inequality is implicit.

## Restricting to a facet

Sum all counts over faces of each retaining type \(S\) of rank \(r=n-d\),
with the common multiplier of the [ordinary face series](compact_angular_face_series.md).
Keep every component type and multiplicity, with singleton factors
determined by rank. For each label at least six use the same dihedral tag
on all occurrences of that physical bond before taking expectations.
Such bonds are isolated in a spherical diagram and all admissible tags
count as heavy. No tag changes an endpoint or a light pair.

Let \(m_{RS}\) be the number of individual node deletions from type \(R\)
of rank \(r+1\) that yield \(S\). Write \(P_{S,A}\) for the existing
vertex counts of group size partition \(A\), so \(G_{j,S}\) is their sum
with the multiplicity of part \(j\). Use nonnegative columns for
\(E_{j,S},W_{j,S}\) with \(2\le j\le\min(4,d)\). Counts outside the
available sizes vanish. For \(2\le j\le\min(4,d-1)\),
\[
\begin{aligned}
 \sum_R m_{RS} E_{j,R}&=(d-j)E_{j,S}+j E_{j+1,S},\\
 \sum_R m_{RS} W_{j,R}&=(d-j)W_{j,S}+(j-1)W_{j+1,S}.
\end{aligned}
\]
Passing to a facet through the vertex removes one released direction.
A size-\(j\) group keeps its marks at the same size for the \(d-j\)
deletions outside it. A size-\((j+1)\) group shrinks to size \(j\),
preserving a marked endpoint for \(j\) deletions and a light pair for
\(j-1\). The incoming side counts exactly the same flags by the
choice of the wall to drop from \(R\). All marks use the ambient
diagram, so restriction cannot create a mark or merge two groups.

Use the [existing direct count](compact_angular_flag_groups.md#how-a-heavy-bond-has-to-occur)
\(D_S\) of heavy bonds with both directions released. If \(C_R\)
counts vertex incidences in faces of type \(R\), and \(h(S)\) counts
the heavy bonds among the retainers, then
\[
 E_{1,S}=2D_S+\sum_R m_{RS}(h(R)-h(S))C_R-\sum_{j=2}^4 E_{j,S}.
\]
The middle term counts bonds with exactly one released endpoint.
Use \(0\le E_{1,S}\le G_{1,S}\), eliminating \(E_{1,S}\) by this
formula.

At \(d=2\) let \(L_S\) count all corners whose released pair is a
light pair. Compute it directly from the full vertex type coefficients
of the ordinary series. Replace each \(F_4\) in turn by \(B_2\), or
each \(H_4\) by \(I_2(5)\), and count the resulting type \(S\).
This deletes exactly the two light nodes with no ordering factor.
Then
\[
         W_{2,S}\le L_S,\qquad
         E_{1,S}+2(L_S-W_{2,S})\le G_{1,S}.
\]
Indeed a light pair outside a triangle uses two singleton directions,
neither a heavy endpoint. The implementation omits pair columns when
no such polygon type can occur. Above dimension two it carries the
possible types upwards through every one-wall deletion. Every released
light pair belongs to its two-dimensional face through the vertex, so
this loses no possible mark.

## Local control

The control reconstructs all vertex and face incidences in the stored
eight-dimensional chamber. Two edges are grouped by their actual
entering wall. The control measures the two marks on the original
Gram diagrams, checks the light-pair count on polygons, and evaluates
the generated equalities and inequalities. For each distinct group
simplex it checks every possible minimal support inside the retaining
and side walls and every preferred heavy bond in it for the required
four-node witness. Those alternate choices are checked separately.
Each group contributes to its measured counts only once per vertex
of each containing face in which it is a whole group. This control
tests the example's occupied cases only.
