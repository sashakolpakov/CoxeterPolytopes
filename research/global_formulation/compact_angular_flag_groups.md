# How an edge partition restricts to a facet

Use every face of a compact chamber in dimension nine or ten,
with dimension eight for the control. All observations use the
ordinary common multiplier of the [face series](compact_angular_face_series.md).
Fix a face \(F\) of dimension \(d\), with \(r=n-d\) retaining
walls of spherical type \(S\). The rank specifies the missing
singleton factors. The arguments below apply to each assignment
of the dihedral tags. Keep a single tag on each label throughout
all its incidences and take the same expectations as in the
series. Heavy means label at least four. Every dihedral tag
from five through the limiting tag is heavy.

The joint extension also incorporates the [polygon
comparisons](compact_angular_polygon_types.md) and the [lower
volume prices along complete flags](compact_angular_flag_volume.md).
They use the same face counts, heights and projected wall
moments at the same centre. Each face is counted with its
original incidences throughout.

## One equation from removing one edge

At a vertex of \(F\) group its \(d\) edge directions by the wall
entering at the far end. The [simplex argument](compact_angular_groups.md#partition-the-directions)
shows that each group spans a simplex, is a whole group at its
other vertices and has size at most four. Restriction to a facet
of \(F\) removes exactly one direction from the partition.
The entering walls of the remaining edges are unchanged.

Write \(p_{S,A}\) for the number of vertex incidences of these
faces with partition \(A\) of \(d\). Its sum over \(A\) equals
the face-series vertex total \(C_S\). At the chamber itself
use the sum of the original vertex pattern variables over all
numbers of incident components. For a type \(R\) of rank \(r+1\)
let \(m_{RS}\) count the individual deletions giving type \(S\).
Let \(b_{AB}\) count the ways to remove one element from the
groups of sizes \(A\) and obtain \(B\), dropping empty groups.
For \(d\ge3\) impose
\[
 \sum_R m_{RS}p_{R,B}=\sum_A b_{AB}p_{S,A}.
\]
Both sides count flags of a vertex in a facet of \(F\), summed
over \(F\). On the left each possible containing \(F\) corresponds
to releasing one specified wall. On the right every direction
specifies a unique facet through the vertex. For example a vertex
of pattern \((2,1)\) gives two patterns \((1,1)\) and one \((2)\).
This also explains why the multiplicities cannot be replaced by
indicators.

For a fixed type \(S\) let \(G_j=\sum_A m_j(A)p_{S,A}\)
with \(m_j\) the number of parts equal to \(j\). There are
\(G_j/(j+1)\) maximal group simplices of dimension \(j\) in
these faces. The count \(T_S\) of triangles, with incidence
multiplicity, satisfies
\[
             3T_S=\sum_A\sum_{a\in A}\binom a2 p_{S,A}.
\]
For \(d=2\) this is \(p_{S,(2)}\). Quadrilaterals use one count
\(W_S\) per retaining type. In dimensions \(d>2\),
\((d-2)W_S=\sum_R m_{RS}W_R\) since each quadrilateral lies
in \(d-2\) facets of \(F\). When \(d\ge8\) use the
[two-group inequality](compact_angular_surplus.md#two-groups-of-four-at-a-vertex)
\[
 \binom d2 C_S-3T_S-4W_S\ge
             4\sum_A\binom{m_4(A)}2p_{S,A}.
\]

## How a heavy bond has to occur

A direction corresponds to an incident wall whose removal
releases it. At a vertex of \(F\), call these \(d\) walls
released. A group simplex of dimension \(j\ge2\) has \(j+1\)
side walls. A minimal empty subset of the sides and the walls
containing that simplex contains every side and at most
\(4-j\) other walls, by the
[minimal intersection bound](compact_endpoint_reach.md).
This subset is connected and has a heavy bond. Indeed every pair
meets, and a connected diagram of order three through five with
only simple bonds is either spherical, affine, or contains a
cycle on a proper subset. For a tree the possibilities are a
path, a fork of type \(D\), or the affine four-legged star.
A cycle is already nonspherical, with a chord giving a cycle on
fewer nodes. These alternatives exclude minimal indefiniteness.

For each simplex choose one such heavy bond, preferring a five
when present. A bond joining two
sides occurs at \(j-1\) of its vertices, with both ends in
the group. A bond from a side to a retaining wall occurs at
\(j\) vertices. Here the retaining wall of the simplex can
itself be a released direction of \(F\) outside the group.

At all vertex incidences of the faces of type \(S\) count

* \(D_S\), heavy bonds with both ends released,
* \(X_S\), heavy bonds with just one end released,
* \(B_S\), released nodes which are endpoints of heavy bonds
  or adjacent to such endpoints in the full vertex diagram.

A four-group uses three internal bonds across its five vertices.
A three-group uses two internal bonds or three bonds leaving
the group. Internal bonds are counted only once. We claim
that in all dimensions \(d\ge3\)
\[
 D_S\ge\tfrac35G_4,\qquad
 D_S+\tfrac23 X_S\ge\tfrac35G_4+\tfrac12 G_3 .
\]
Each tetrahedron needs two units. If its chosen bond goes from a
side to a wall in \(S\), the three incidences in \(X_S\) suffice.
Otherwise a bond leaving the group goes to a released direction
outside it, giving three incidences in \(D_S\). Choose two for
which the surviving nodes of the minimal empty set still contain
a neighbor of the bond. The set is connected, and distinct
vertices omit distinct sides, so at most one of the three
deletions can remove every neighbor.

Suppose two groups choose the same incidence. Each minimal empty set consists
of the four sides of its tetrahedron and the opposite endpoint of
the bond. At the vertex the missing side has been deleted from
each set. The two resulting four-node sets share just the bond
endpoints because the two groups are disjoint.

* If the chosen label is four, both five-node diagrams have no
  five, and no label above five is possible in order five. Indeed
  any bond with an adjacent node occurs in a spherical triple.
  Both diagrams are chordless cycles by the
  [tree test](compact_angular_omitted.md#two-elementary-diagram-facts).
  Their surviving paths lie in one spherical component of rank
  at least six. A four in this rank is terminal in a chain of
  type \(B\). Both paths must extend from its same inner endpoint
  to different nodes, which is impossible.
* If the chosen label is five, its spherical component is a
  dihedral pair, \(H_3\) or \(H_4\). At most one node outside
  the bond can be adjacent to it. The chosen incidences would
  give two distinct neighbors.

Thus all chosen incidences are distinct. This proves both
inequalities.

Each two-group contributes at least two incidences to \(B_S\).
For a bond between its sides, both ends occur at their common
vertex. A side meeting a heavy bond in a retaining wall occurs
twice. If both ends of the heavy bond are retained by the
triangle, these two nodes exhaust its extra nodes. Connectivity
then puts one side adjacent to an endpoint, again at two
vertices. Three-groups contribute at least three and four-groups
at least six. The directions of the groups are disjoint, so
\[
                  B_S\ge\tfrac23G_2+\tfrac34G_3+\tfrac65G_4 .
\]

All three measurements have short linear definitions. Start
\(B\) on edges by deleting a marked node of the full vertex type
and \(D\) on polygons by deleting a heavy pair. Use the unshifted
vertex counts of the series and count each marked occurrence.
Both propagate by one deletion
\[
 (d-1)B_S=\sum_R m_{RS}B_R,\qquad
 (d-2)D_S=\sum_R m_{RS}D_R
\]
above their respective starting dimensions. These factors count
the ways of keeping the marked direction or pair in a facet.
For \(X_S\) use \(\sum_R m_{RS}(h(R)-h(S))C_R\) with \(h\)
the number of heavy bonds. Each heavy bond with one released
end is counted in exactly the extension adding that end.

## Polygons by type

A triangle gives a corner at which the two released walls lie
in a connected subset of at most four nodes containing a heavy
bond. Start with the chosen bond of the minimal empty set.
Grow a connected subset one node at a time until it contains
two sides. The third side is still absent, and the other nodes
are retained, so the entire subset occurs at the corner.
The corresponding count of possible corners bounds \(T_S\)
above. It can be computed by marking two nodes in one irreducible
component and deleting both.

Another bound counts \(D_S\) together with the number of polygon
sides for which the new wall is on or adjacent to a heavy bond
in the diagram consisting of the retaining walls and this side.
The same three cases used for a two-group show that each triangle
contributes at least one. This side count uses the edge counts of
the series and the marked one-node deletion.

Write \(N_S\) for the number of polygons. Require
\(N_S\ge T_S+W_S\) and \(C_S\ge5N_S-2T_S-W_S\).
The [two corner prices](compact_angular_polygon_types.md)
now have to pay at least \(2T_S+W_S\) and \(4T_S+2W_S\)
respectively. With \(V_S\) in units of \(2\pi\), sum the triangle
and quadrilateral area floors and the long polygon bound to get
\[
 V_S\ge C_S/4-N_S+(\epsilon+1/4)T_S+W_S/52 .
\]
The ordinary triangle and quadrilateral corner variables from
the [census](compact_angular_census.md) must sum to the same
\(3T_S\) and \(4W_S\) after grouping by the number of components
in \(S\).

The [generator](compact_angular_flag_groups.py) uses the complete
component schemas and all partitions with parts at most four.
Its controls use actual containing faces and entering walls of
the dimension-eight example. The variables are nonnegative
ordinary counts in the common measure. No PSD rank equalities
are imposed. All earlier rows and the 26 free feature prices
are to be retained. Independent geometric review and the
effect on the LP remain open.
