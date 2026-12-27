# Testing an extra wall against known incidence

This is a local comparison within the [original LP](linear_program.md).
It applies before or after all opposites at the original maximum
have been assigned. Its use is conditional on source review. The
pointwise variables, maximum, wall scales and all parent prices
are unchanged.

## When a set of faces has no unseen neighbour

Take any set of distinct original walls and a collection of verified
vertices incident to these walls. At each vertex the incident set
has exactly \(n\) members by simplicity. A positive definite Gram
on \(n\) known walls gives such a vertex. To see this, project an
interior point orthogonally off their span. This adds a nonnegative
combination of their normals by inverse positivity. Each other wall
has nonpositive product with every added normal and strictly negative
product with the interior point. Thus the normalized projection is
feasible, and the point is unique because the projected space has
one dimension. The same argument for fewer walls proves that they
meet whenever their Gram is positive definite.

For every recorded vertex delete one member of its incident set in
each possible way. Group the resulting sets of \(n-1\) walls, counting
each vertex at most once by its full set of wall indices. A set
occurring twice accounts for both ends of an edge. Keep every other
set on the boundary list. One may stop the construction of the
vertex list at any time, provided that these counts are made for the
whole list that was actually kept.

Suppose \(J\) is contained in some recorded vertex and in no member
of the boundary list. The face cut out by \(J\) has no unrecorded
vertices. Otherwise a path in the graph of this face would cross
from a recorded vertex to an unrecorded one. The crossing edge would
supply a member of the boundary list containing \(J\). The graph is
connected because one can follow a strictly increasing edge of a
generic linear functional to its unique maximum in the Klein model.
Consequently a wall outside the known set cannot meet this face.
Any nonempty intersection would itself have a vertex.

For a proposed additional unit wall \(w\), first take \(J\) to be
all the normals of a recorded vertex known to be perpendicular to
\(w\). A measured contact smaller than \(1/2\) is zero by the
original Coxeter spectrum. One may add further normals of this
vertex to \(J\). Write \(C\) for the full inverse Gram of the
vertex, and \(b_j\) for an upper bound on \(-w\cdot n_j\) on \(J\),
with all entries outside \(J\) set to zero. If \(b^\top C b<1\),
the enlarged set meets \(w\). Indeed, the principal block of the
full inverse dominates the inverse of the principal block by the
Schur complement formula. Inverse positivity permits replacing the
actual contacts by their nonnegative upper bounds, and the last
pivot of the enlarged Gram is positive. Thus a wall required at an
unfilled edge cannot have such contacts with any fully accounted
face. The vertex collection is used only for this implication. It
does not assert that the original polytope has few facets.

## Carrying a necessary wall to a further comparison

Use the [complete disjunction on an unfilled edge](turn_projection.md).
Every previously recorded wall is distinct from the true opposite
because of the strict slope comparison at that edge. In each retained
band express this new wall in the original basis by the
[change of origin](gale_prices.md). The unit spectrum against all
known walls and the incidence test above can now eliminate a band.
If a test is skipped its band still counts as a possibility. Having
no possibilities excludes the parent. If precisely one band remains,
one may carry its interval data to all the other vertices. This step
requires a complete disjunction. A candidate which merely survives
while other alternatives are untested supplies no new wall.

Repeat the vertex and edge comparisons in the enlarged set.
At every vertex keep the original \(F\), its actual value \(H\)
there, and its original heights on the incident unit normals. Each
known exterior wall yields a lower step from its shadow or closure.
At an actual closure with tangent \(t\), the upper row
\(F(U_i)\le tH\) follows from positivity of the exterior height
and inverse positivity after deletion of \(i\). Two strict closures
on different walls give the [distinct-opposite comparison](endpoints.md).
Adding further walls in this way preserves all earlier inequalities.
There is no change of centre at any stage.

The positive control uses all 41 vertices of Bugaenko's example.
It deletes each of its eleven walls in turn, retains the vertices
not using that wall, and checks the corresponding boundary, closed
facet and edge tests against the true incidences and the original
functional.
