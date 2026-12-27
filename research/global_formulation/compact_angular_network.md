# Which groups can use the same vertex?

Retain all [height classes](compact_angular_classes.md) and
their incidence weights. The following comparison uses just
two pieces of information. The groups at a vertex partition
the directions, and any two of them pass the
[shared component test](compact_angular_shared.md). This yields
a network LP without giving a list of vertex forests.

## Letters and their weights

Consider the groups of size at least two for which the exact
contact test is available. At the vertex missing \(h\) record
the size \(a\), the value \(g_h\), and the possible marks and
contacts in each of the touched spherical components. Use this
record as a letter. If the component recurrence has no possible
output the group has zero mass. Two letters are compatible if
they fit the total rank and pass the pair test. A repeated
letter must pass the same test against itself. Letters of equal
size with equal sets of allowed neighbors may be identified,
since any allowable sequence in the old alphabet still has
an allowable image. In particular the values for repeated letters
are consistent within each identified class.

For the network take all these letters with \(g_h\le1\).
They share the signs of the conjugates at each vertex, so use
a separate network for each sign pattern. Give the ordered
sequence at each vertex the two nonnegative weights
\[
                  \delta/M,\qquad (H^2-\delta)/M.
\]
The first weight of a letter is known from the
[ordinary counts](compact_angular_census.md). For the second
weight use the base excess \((Z_F^2-\delta)/M\) for the simplex
\(F\) and all nonempty walk weights omitting \(h\). The latter
come with the two [linear images](compact_angular_images.md),
one lower and one upper, of the same side matrix.
Use any one order on the letters, and sort them at each vertex.

## The network

The state consists of the remaining number of directions \(b\)
and the set \(S\) of letters still available. Initially \(b=n\)
and the full alphabet of the sign pattern is available.
Reading \(i\) consumes \(a_i\) directions. Keep letters
\(j\ge i\) in \(S\) that are compatible with \(i\) and fit
the remaining number of directions. This is a directed acyclic
graph since the number of unused directions decreases. Every
actual sequence has a path, which may stop at any state.

For each weight sum the flow through each arc. The flow out
of a state is at most the flow in, and the flow out of the
initial state is at most the corresponding population.
A letter's total flow counts every group of that type once.
Eliminate its initial arc by subtracting all later occurrences
from the total. If the latter has an interval, use its lower
endpoint for a demand on initial capacity and its upper endpoint
for a supply to later states and for the initial arc's
nonnegativity. At each sign pattern the two initial capacities
together fit the previous vertex mass for this sign. Summing
over signs costs at most \(\sigma\) and the total energy,
respectively.

## A bound with no flow variables

Give each letter a nonnegative price \(r_i\). Let \(P_i\) be
the largest total price of an allowable sequence containing
\(i\). This can be computed by taking \(i\) first and then
running the recurrence in its neighbor set with \(n-a_i\) places.
Every possible vertex therefore satisfies
\[
                        \sum_{i\text{ there}} r_i/P_i\le 1 .
\]
Zero prices contribute zero. Indeed each positive denominator
is at least the total price at that vertex. The sum includes
multiplicities. The program uses unit prices, group sizes,
numbers of pairs of marks, and indicators of a specified size.
It applies this version also to the alphabet of all groups of
size at least three, with unrestricted height. All such groups
have the requisite small-field labels.

Use each inequality again after fixing the number \(c\) of
old components. This number is known at each deletion from
the number of retaining components in the ordinary counts.
On the energy side use just the base excess of the simplex
in the numerator, because that part has the known \(c\) and
is nonnegative and at most the energy at each occurrence.
Both budgets come from the original population of vertices
with \(c\) components and its component energies.

The [control](../../scripts/run_compact_angular_network.py)
uses both weights on the same measured paths and checks the
original constraints including the matrix extension. The parent
retains all other groups, including the triangle tail and
all disjoint exchanges. All 26 feature coefficients stay free.

## A price for unmarked directions

For every recorded letter \(s\), keep the sum \(m_s\) of the
squared vertex heights with the same denominator \(M\), subject
to the lower and upper images above. The arcs of the network use
\(m_s\) minus the ordinary count for the second weight.
Use the [exterior projection](compact_angular_legs.md) on every
direction through the same vertex. Let \(J\) be the set of marks,
\(r\) the total rank of the touched components, and \(u=\tanh^2 L\)
for an edge. A marked direction \(i\) gives the exact square
\[
    u_i=g_h(C_I)_{ii}/(C_Iu_h)_i^2 .
\]
An unmarked direction in these components gives
\(u_i\ge D_p/g_p\). Each of the \(n-r\) other directions has
\(D_p=0\) and gives the lower bound in the projection test.
A letter inconsistent with the mark criterion or giving
a parabolic subset has zero mass.

Choose nonnegative prices \(\lambda_s\) adding to at most
one at each vertex. This holds for \(a_s/n\), for the
conditional prices of the large groups, and for the prices
combining the disjoint sign patterns. For any increasing
nonnegative function \(F\), sum the lower estimates for \(F(u_i)\)
on all \(n\) directions at \(s\), calling this sum \(A_s\).
Then
\[
                \sum_s\lambda_s A_s m_s
                  \le M^{-1}\sum_{p,i} H_p^2 F(u_i).
\]
There is also a version using only the \(n-r\) directions
outside the touched components, with price \(a_s\). At any such
direction \(i\) of type \(T\), the total price of the groups
using this direction is at most \(n-|T|\), since all their
marks are in other components.

There is a second lower estimate. Replace the lower bound
on the \(n-r\) directions by the escape threshold
\(t=c_B/(G+c_B)\). At any occurrence where \(u<t\) the
same wall must enter in a recorded group at the other end,
with an unmarked direction in its touched components.
In that record \(u=D_q/g_q\) is known exactly because the
first end has zero leg. The ratio \(H_p^2/H_q^2\) is at
most \(\cosh^2 L=1/(1-u)\), since the centre projects
to a point of the edge. Thus the correction at the second
end is at most
\[
               \max_{s:\,B(s)=B}\lambda_s
                     \frac{(F(t)-F(u))_+}{1-u}
\]
times its mass. Sum this correction over all the possible
receiving occurrences and subtract it from the initial demand.
The reverse end, its wall and the released direction determine
the original incidence, so each one is used at most once.

For \(F(u)=u,\sqrt u\) use the squared and first tangent
observations. For \(\min(u,b)\) subtract from the squared
tangent budget the known excess on the marked directions.
For \(F(u)=\tanh^2(L/2)\) use the sum of \(X_i^2/M\).
Indeed on an edge with projected squared height \(z\),
\(X_i^2+Y_i^2\ge(\cosh L-1)z\) and
\(H_p^2+H_q^2=2z+X_i^2+Y_i^2\). These give
\[
  (H_p^2+H_q^2)\tanh^2(L/2)\le X_i^2+Y_i^2.
\]
Every demand is rounded down and every correcting credit up.
No distance between disjoint walls is fixed.
