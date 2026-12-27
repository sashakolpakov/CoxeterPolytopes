# The same face counts at all the vertices of a simplex

Keep the [two endpoint table](compact_angular_matching.md),
[polygon partition](compact_angular_sizes.md),
[distance comparison](compact_angular_speed.md) and
[common matrices on the sides](compact_angular_images.md).
In the notation of the [vertex model](compact_angular_model.md)
write \(d=\delta/M\), with \(M=\sum H^2\).
Every face weight divided by \(M\) contains \(d\) once. Track
the count of occurrences with weight \(d\) in addition to the
variable height weights. As before all comparisons are homogeneous
and a common nonnegative scale up to one can multiply the lift.

## Counting the components

At vertices with \(c\) components the weighted count of vertices
is \(p_c=m_c-\sum_T e_T\). The corresponding count of occurrences
of \(T\) there is
\[
                 d_T=m_T-e_T-\sum_U v_{UT}.
\]
Indeed these differences remove the energies of every component
at a vertex, once per chosen occurrence. For ordered pairs of
distinct component occurrences introduce the corresponding
\(d_{TU}=d_{UT}\). It is bounded by \(p_{TU}-v_{TU}-v_{UT}\),
since these two energies still leave \(d\) and all the other
energies. Its row sum and rank sum are \((c-1)d_T\) and
\((n-|T|)d_T\). As in the parent, if both types agree the two
orders of distinct copies are counted.

For a corner in \(T\) use \(d_T\) on its two marks. For a pair
from two distinct components use \(d_{TU}\), counting one order
for unequal types and halving the sum for equal types. This
gives the total \(d\)-count for every corner class. Split it
by polygon size into three, four and at least five. Each share
is bounded by its old \(Z^2/M\) variable. Split quadrilaterals
also by the presence of an ambient bond and use the bond and
length-seven path tests on the same ordinary counts.

## Retaining the number of components of the common face

For each completion let \(q\) be the number of components on
the retaining walls \(R\). Use every value allowed by the
[retaining component recurrence](compact_angular_branches.md).
Let \(b_i\) be the number of bonds from side \(i\) to \(R\).
It is the number of branches at the root of the diagonal record.
For any proper subset \(J\) of sides, the number of components
on \(R\cup J\) is
\[
       q+|J|-\sum_{i\in J}b_i-
                      \#\{\text{bonds between two members of }J\}.
\]
This counts vertices minus edges in a forest. Omitting one
side therefore gives the component count at that vertex. Omitting
three gives the common number of retaining components on a
triangle. Require each indicated root type to fit the resulting
vertex rank and each triangle class to occur in the full family
of corner classes.

Split the mass of the completion over the remaining \(q\)'s.
In each cell put the count \(D\) with weight \(d\), and \(S\)
with weight \(Z_F^2/M\) of the common simplex \(F\).
Then \(0\le D\le S\). The \(S\)'s sum to the base weight in
the [side matrix](compact_angular_covariance.md) calculation.
They also sum to the original empty walk weight at the coarser
marked template. An impossible completion has zero moments.
Apply these further bounds to the same \(D,S\).

* At each vertex, groups of size at least \(b\) have count at
  most \(\lfloor n/b\rfloor\), and the sum of their sizes is
  at most \(n\). Apply both to \(D\) at the determined vertex
  component count.
* A compulsory marked root in a component \(T\) uses one of
  its ordinary occurrences. If its orbit has \(m\) members,
  the available count is \(m d_T\). The extra \(S-D\) is the
  retained energy of the simplex. It is at most the retained
  energy of the edge after subtracting \(d\), since deleting
  more walls only decreases the squared height. The latter is
  known from \(m_T,d_T\) and the individual axis squares. For
  a compulsory additional marked component of type \(U\) the
  available ordered pair count is \(m d_{TU}\). These capacities
  are used once for each first mark since every axis belongs
  to just one group.
* The three corners of a triangle receive equal ordinary weight.
  A compulsory class uses \(D\) within the ordinary and at least
  \(S\) within the polygon weights. For an ambiguous class allow
  the full ordinary count in each possible class, keeping the
  common total.

## Separating the empty walk

Let \(T,Q\) be the ordinary weighted counts of triangles and
quadrilaterals, each face counted once. The simple-polytope
count on the whole chamber is
\[
       8(2T+Q)\ \ge\ \big(n(n-6)+5(n\bmod2)\big)\sigma .
\]
It is the empty-walk part of the [weighted count](compact_angular_walks.md).
Every nonempty walk also has nonnegative contribution to its own
face inequality. Hence the original weighted row minus the
displayed row is nonnegative. The outward lower estimate on the
odd-dimensional correction of the nonempty walks remains valid,
since the empty contribution there is known exactly. All 26
feature potentials remain available.
