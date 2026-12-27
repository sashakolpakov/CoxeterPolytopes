# Corner counts and area for each polygon type

Take the [ordinary face series](compact_angular_face_series.md) of the
same compact chamber in dimension nine or ten, with dimension eight
for the control. Keep the common scale, all previous constraints and
all 26 free feature prices. Fix the full type \(U\) of the \(n-2\)
retaining walls of a polygon. As in the series, the rank determines
the number of omitted singleton factors. Write \(N_U\) for the number
of these polygons and \(C_U\) for their total number of corners.
The proposed rows are
\[
 5N_U-C_U\le\sum_{p\text{ of type }U} a_p,\qquad
 10N_U-2C_U\le\sum_{p\text{ of type }U} b_p .
\]

At a vertex release the two walls \(i,j\) defining the corner. Let
\(\ell\) be their distance in the spherical diagram, infinite if
disconnected. The interior angle has cosine \(k\ge0\), positive
precisely for finite \(\ell\), by inverse Gram positivity on each
connected block. Use
\[
\begin{aligned}
a_p &= \mathbf1_{\ell\le7},\\
b_p &= \mathbf1_{k>0}
  +\mathbf1_{\{\ell=1\}\,\cup\,\{k>1/2\}\,\cup\,L}
  +\mathbf1_{k>1/\sqrt2}.
\end{aligned}
\]
Here \(L\) requires \(2\le\ell\le7\) and a possible opposite label
pair in the [Lambert test](compact_angular_lambert.md). The union
contributes at most one.

## Why each polygon pays

For an \(m\)-gon the required sums are \(5-m\) and \(2(5-m)\).
Only triangles and quadrilaterals need consideration. Use the
[minimal empty intersection bound](compact_endpoint_reach.md)
on the ambient walls. Each such set has at most five nodes, is
connected and spans a timelike vector.

For a triangle a minimal empty set among the retained and side
walls must contain all three sides. In a spanning tree, at least
two of the three paths between sides avoid the third side. Each
such path uses at most two internal walls and survives at its
corner. For a quadrilateral take a minimal empty set on each
opposite pair together with the retaining walls. Both members of
the specified pair are necessary. The two sets intersect or have
a bond between them, since orthogonal subspaces cannot both contain
timelike vectors. In their union take a shortest path from either
member of one pair to either member of the other. Its internal nodes
are retained and number at most six. It survives at a corner, since
the endpoints are adjacent sides. This proves the first count even
if opposite ambient walls meet away from the polygon.

For the second count, a triangle has at least two acute angles.
With three, one is strictly below \(\pi/3\). With two, one is
strictly below \(\pi/4\). The strict hyperbolic angle sum thus
gives at least four units in either case. Two acute corners of a
quadrilateral already give two units. If only one is acute, the
first count puts it at distance at most seven. Either its sides
are bonded, or all adjacent ambient pairs are orthogonal, since
every bond gives an acute corner. In the latter case the unique
acute corner passes the Lambert test. It therefore pays both units.

## Using the same counts for area

Let \(V_U\) be the sum of the polygon areas divided by \(2\pi\),
in the same units as \(N_U,C_U\). This is the dimension-two
entry of the [volume comparison](compact_angular_divergence.md).
The [area estimate](compact_angular_areas.md#a-uniform-area-estimate)
gives lower bounds \(\epsilon\) for triangles and \(q=1/52\)
for quadrilaterals, with \(0<\epsilon\le q\). For \(m\ge5\)
the angle sum gives \((m-4)/4\). The successive slopes through
these bounds are \(q-\epsilon, 1/4-q, 1/4\), in increasing order.
Thus extending either of the first two line segments to all \(m\)
still gives a lower bound. Summing by type gives
\[
\begin{aligned}
 V_U&\ge\epsilon N_U+(q-\epsilon)(C_U-3N_U),\\
 V_U&\ge q N_U+(1/4-q)(C_U-4N_U).
\end{aligned}
\]
In particular there is no need to allocate new variables to
triangles or quadrilaterals. The same inequalities hold for each
assignment of the retaining tags and hence in expectation.

## Linear lift and scope

Use the ordinary transfers at target rank \(n-2\) and source
dimensions two and zero for \(N_U,C_U\). For each coefficient
\([X^V]P_n\), mark a pair inside one nonsingleton component \(T\).
Replace that occurrence by the components remaining after deletion
of the pair, counting the multiplicity of \(T\) in \(V\). Credit
the two prices to the resulting type \(U\). Pairs from distinct
components have zero price. All coefficients \([X^V]P_n\) are
nonnegative, so whenever one price dominates the other after
scaling on every contributing mark, only the stronger row is needed.

For rank at least three use the upper enclosure of \(k^2\) from the
Lambert calculation for both strict comparisons. This can only
increase the right side. In rank two both walls are released and
the second price is two for labels three and four, three for every
larger label. The dihedral tags \(6,\infty\) thus have identical
prices on release. Retained tags follow the same physical bond
throughout every polygon. Taking expectations gives the stated
rows at the common ordinary scale.

The polygon symmetry, \(g\) and area rows alone allow a formal
four-corner polygon with all angles right and zero area. Both
new inequalities reject those local data. This comparison leaves
open redundancy in the full system of coupled dimensions.
The [row generator](compact_angular_polygon_types.py) uses existing
series columns. Its dimension-eight control groups actual corners
by retaining wall set and checks both counts polygon by polygon.
It also recovers the area sums by multiplying angle tables on
the actual vertices, edges and polygons, then compares every
generated row against these direct sums. The draft has no
registration or exclusion claim.
