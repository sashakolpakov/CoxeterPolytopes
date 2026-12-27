# Following a side around a polygon

These proposed ordinary inequalities apply to every compact Coxeter
chamber of dimension nine or ten. The checks use the same construction
on an eight-dimensional example, except for the additional rows
specific to nine and ten. Keep the whole parent model, all distance
variables, all incidence marginals and all 26 free feature prices.
No new columns are required.

## The elementary case

When a polygon retains a connected \(B_7\) in dimension nine or
\(D_8\) in dimension ten, a side either extends that diagram by
one node or has no bond to it. Two extending sides cannot be
consecutive. Color an endpoint of an extending side black.
The black corners occur in disjoint pairs. In particular a triangle
must contain a white corner. Write \(N,H,U\) for the numbers of
polygons, black corners and white corners with this fixed type of
retaining diagram. Then
\[
                         4N\le H+2U.
\]
The [parity argument](compact_angular_parity_ridges.md) replaces
the last \(U\) in \(H+U+U\) by the number of white corners with a
bond of label at least four between the two additional walls. The
same argument covers \(D_7,E_7\) in dimension nine. These inequalities
are included explicitly. The [separate vertex estimates](compact_angular_balanced_bond.md)
count white vertices in the whole chamber and on four-bonds.

## A rule for general retaining diagrams

Use the [chosen vertex marks](compact_angular_short_corners.md).
Fix a full retaining type \(R\) of rank \(n-2\), including isolated
nodes. Color each side by the rooted tree of its additional wall
in the edge diagram. This tree is the component of that wall,
rooted at the wall itself, with all its bond labels. For an
unbounded dihedral use the same [random tag](compact_angular_face_series.md#unbounded-labels-and-checks)
on the physical bond at every occurrence. The color is constant
along the side. All that matters is equality of colors. Two
different physical sides may have the same color.

Make an undirected graph \(G_R\) on these colors. Include a
transition \(ab\), allowing a loop, whenever a marked vertex can
give colors \(a,b\) on releasing two directions and retaining \(R\).
Use every such deletion in the finite component schema. For
\(t=3,4\), form a subgraph \(G_{R,t}\) keeping only transitions
that pass the [local test](compact_angular_short_corners.md#testing-a-direction-pair-at-one-marked-vertex)
for an entirely marked \(t\)-gon. Set \(G_{R,5}=G_R\).
In particular every entirely marked \(t\)-gon gives a closed
walk of length \(t\) in \(G_{R,t}\). Repeated colors and repeated
edges are allowed. We need no converse.

For \(d=4,5,6\) give each corner a charge \(p\) as follows. Start
at zero and take the maximum of the following applicable amounts
for \(3\le t<d\).

* At a marked corner of colors \(a,b\), charge \((d-t)/t\)
  if the particular deletion passes the test for \(t\) and there
  is a walk of length \(t-1\) from \(a\) to \(b\) in \(G_{R,t}\).
  Every deletion passes the local test for five.
* At an unmarked corner put \(k=1\), and add one for each of
  the two sides whose color is incident to no edge of \(G_R\).
  If there is no walk of length \(t-1\) from \(a\) to \(b\) in
  \(G_R\), increase \(k\) to at least two. Do the same in dimension
  ten when \(t=3\) and the bond between the two released nodes
  has label less than four, including an orthogonal pair. Charge
  \((d-t)/k\).

Indeed every entirely marked short polygon receives at least
\(d-t\) in total. On a polygon with unmarked corners, each
unmarked corner has computed a lower bound \(k\) for their number.
Its two neighbors are distinct. A side color missing from the
graph forces the neighbor on that side to be unmarked. A lone
unmarked corner would leave a path through all the other corners
in the **full** graph. The dimension-ten test follows because
otherwise all three vertex diagrams of the triangle would have
only simple bonds, as in the [unmarked charge proof](compact_angular_short_corners.md#pick-a-set-of-edge-types).
If there are \(l>0\) unmarked corners, each pays at least
\((d-t)/l\). Again the total suffices. A polygon with \(t\ge d\)
already has enough corners. Thus for each \(R\)
\[
        d\,N_R\ \le\ \sum_{\text{corners retaining }R}(1+p).
\]
We omit comparisons with no marked transition at all.

## Returning to the common data

For each term in the [component polynomial](compact_angular_face_series.md)
apply the deletion rules separately to the two selected components
or inside the one containing both directions. All other factors
pass through unchanged. Singletons are implicit in the total rank.
The resulting coefficient of each term in the vertex polynomial
is the sum of \(1+p\) over direction pairs retaining \(R\).
The left side uses the coefficient of \(R\) in the polygon
polynomial. The existing inverse binomial transform gives both
as linear forms in the common moments. Take expectations over
all tags and multiply by the ordinary weight. In particular
the use of a root never requires a new joint distribution.

The [implementation](compact_angular_short_slices.py) checks every
applicable polygon separately on the dimension-eight control and
again checks the rows after transforming to component moments.
The [diagnostic](../../scripts/check_compact_short_corners.py) only
reads saved solutions. These proposed rows require independent
review and a new registration before any solver use.
