# One projection height on the fixed walls

Use all the observations of the [third-edge model](compact_angular_payments.md)
with the same normalization and all the original rows, cones and
feature equations. The additional data use all the
[represented positions](compact_angular_represented.md) of
the observed pairs with mutual labels two through six. Each
list of records with multiplicities is a class. The same
record always gives the same class. Larger labels and
disjoint pairs retain the full earlier tests.

For one set \(J\) of walls, let \(R\) be the walls that occur
at every represented position, equivalently the isolated
indices in the omission graph. The squared projection height
\[
                    Z=\delta+ f_R^\top C_R f_R
\]
is common. It is at least the squared projection height on
the untouched components, with equality if there are no other
fixed walls. A wall can be in \(R\) while belonging to a
component touched by both entering walls.

Sum \(Z\) once per \(J\) in the class, with the same divisor
\(M\) as in the parent. Write \(N_r\) for the number of positions
of type \(r\) in a member of the class. The ordinary and
untouched weights at \(r\) are \(N_r\) times the corresponding
class weights. Identify these with the old observations where
available. Add the squared vertex heights at \(r\), writing
\(M_r\) for this sum with the same divisor, and identify them
with the prior observations as well. A seed whose class
violates an earlier necessary test has zero mass.

## Pair and collective distances

For vertices \(p,q\) at distance \(d\), the projected centre
lies between the endpoints on their line. Indeed, the inward
tangent of this chord at \(p\) is in the tangent cone generated
by the inward edge tangents. Toward each of these edges the
linear height is initially decreasing. At \(q\) use the
opposite orientation. Hence \(H_q\ge H_p/\cosh d\).
The reverse Lorentz inequality with the sum of the two unit
vertex vectors, both perpendicular to \(R\), gives
\(H_p^2+H_q^2\ge(1+\cosh d)Z\).
Let \(k_{rs}(d)\) count the positions of type \(s\) at
distance \(d\) from any one position of type \(r\).
The identity \(N_r k_{rs}(d)=N_s k_{sr}(d)\) allows the same
inequalities on \(M_r/N_r,M_s/N_s\) whenever this count is
positive. Thus for the two inequalities one can independently
take the strongest available cosine or reciprocal.

There is also a useful price for the entire collection.
Choose nonnegative weights \(w_r\) and auxiliary coefficients
\(u_r\ge0\) vanishing where \(w_r=0\), with at least one
positive coefficient. The reverse Lorentz inequality applied
to the sum of vertex vectors with coefficients \(u_r\),
followed by ordinary Cauchy, gives
\[
 \sum_r w_r M_r \ \ge\
 Z\,\frac{\sum_{r,s}N_r u_r u_s\sum_d k_{rs}(d)\cosh d}
                {\sum_{r:w_r>0} N_r u_r^2/w_r} .
\]
Here \(Z\) on the right denotes the class sum. The proof holds
for each \(J\) before summing. This is a Rayleigh quotient
on one positive matrix. A few products with the matrix
supply rational trial coefficients. The inequality holds
at any trial, so no eigenvalue estimate or convergence claim
is required. Use lower bounds on each hyperbolic cosine
and the separate trivial bound \(\sum N_r w_r\) from
\(H_p^2\ge Z\).

## Incidences and energy

Suppose a position has groups \(s,t\), of sizes \(a,b\)
respectively, with \(a\ge1\). The record contributes to \(s\)
with either of two prices.
The first is \(b/(n-a)\) from counting directions outside
\(s\) at that vertex. The second is
\(k(w)/((a+1)(n-a))\) from [counting the same choices
over the whole simplex](compact_angular_represented.md#charging-every-position-of-a-simplex).
The two totals are bounded separately. In the second use
only pairs for which the full position list was recovered.
At every position the corresponding charges are the ordinary
mass, the excess of its vertex height squared above that
mass, and \(Z-\delta\). The last of these is bounded above
by the excess of the simplex height, since all fixed walls
contain the simplex. For single marked directions use the
available direction count after removing the known multiple
groups and bound the excess by the vertex excess.

When \(a,b\ge2\) and \(a+b+2\) is the number of nonisolated
indices of the graph, the marks cover **all** the directions
at \(p\) outside the fixed set \(R\). Thus
\[
             H_p^2-Z\le(H_p^2-Z_s)+(H_p^2-Z_t)
\]
with \(Z_s,Z_t\) the squared projection heights of the two
simplexes. Indeed every [walk](compact_angular_walks.md)
on the old walls visiting a nonfixed wall visits a mark of
at least one group. Give nonnegative prices to group types.
For each group type divide its price by an upper bound on the
number of its charged partners, namely the remaining rank
divided by the smallest eligible partner size, rounded down.
The lesser of the two adjusted prices on a pair then spends
at most the assigned price at each group. The right side
sums directly from the old simplex observations.

Finally charge all positive pairs once against the
[corner capacities](compact_angular_margins.md#one-price-per-actual-corner),
including the newly visible singletons. Use \(Z-\delta\)
for excess because every such polygon retains the fixed
walls. On pairs outside the enlarged calculation use the
untouched projection as before. Take the union, counting a
record observed by more than one domain only once.

The [driver](../../scripts/run_compact_angular_positions.py)
checks the height on the actual fixed walls in dimension
eight with the original centre, directly in the quadratic
field. Independent geometric review and exact certification
are required before any change of a dimension bound.
