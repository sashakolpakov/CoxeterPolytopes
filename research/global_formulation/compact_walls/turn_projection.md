# Projecting a complete choice of a second opposite

The [edge calculation](gale_prices.md) may be applied while only
some of the initial opposites have been fixed. This is a pointwise
comparison at the same centre in the same local LP. It assumes
neither a bound on the number of facets nor a particular type of
the next vertex. These deductions and their implementation require
independent review.

## The full disjunction

Let \(p\) be a maximum and \(q\) the other end of a known edge.
At a facet maximum keep that facet through both edge moves. All
original incident normals, and all opposite normals already used at
\(p\), are known. For a direction \(i\) at \(q\) use the comparison
only if each known exterior wall has scaled slope strictly less
than its scaled time in that direction. Then the true opposite
\(w\) is a different wall from every known one. Otherwise omit the
comparison. There is no requirement that \(w\) miss every edge
of \(p\). It may later be chosen as an opposite at \(p\).

Take the full list of spherical replacements, including the closed
tails of the contact cosines. In a finite real reflection group the
diagram is a forest of maximum degree three. This also follows
directly from positive definiteness. The vector of ones on a cycle,
or the vector of value two on a node and one on four neighbours,
would have nonpositive norm. Hence the new wall has at most three
neighbours among the retained normals and at most one in each
connected component. One may leave a potential attachment in the
list if the connection is undecided. A list stopped before completion
is unusable.

Within a pattern take the whole interval of \(z=\operatorname{sech}
d(q,r)\), where \(r\) is the new endpoint. Intersect it with the
bounds from the known walls and apply the contact contractions of
the [second step](gale_prices.md). At a split, use two closed
children. Discard a child only by an impossible contact, a necessary
geometric inequality, or a verified linear combination of the
comparison rows and the energy cone. The parent rows used here
can be any subset of the previously established rows. In particular,
the vector used to choose a subset need not be the actual centre.
An interrupted comparison returns no cut.

## Comparing the new wall to all known walls

In this paragraph the maximum is global. Write \(W=zF(w)\),
\(A=aF(u)\) with \(z,a>0\) for the two current scales and put
\(g=-za\,w\cdot u\), \(s=za\). If \(g>s\) throughout the box, the
points
\[
 \frac{g w+s u}{\sqrt{g^2-s^2}},\qquad
 \frac{s w+g u}{\sqrt{g^2-s^2}}
\]
belong to the original chamber. They are unit timelike, on the
future sheet by evaluation at the interior centre. Testing against
\(w,u\) gives one zero and one negative product in each case.
Every other wall has nonpositive product with both numerators by
acuteness. The two linear rows are consequently
\[
 gW+z^2 A\le z\sqrt{g^2-s^2},\qquad
 a^2 W+g A\le a\sqrt{g^2-s^2}.
\]

If \(g<s\), use the bound \(B\) for the norm of the projection
onto the two-plane of the unit normals. One can always take
\(B=1\). Indeed the centre projects to a timelike vector on the
orthogonal face. The normalized projection belongs to the chamber
by inverse positivity, acuteness and the two zero products.
Evaluating the original functional there gives this bound. For
a proven simple bond use the [two-wall estimate](simple_pair.md).
For a proven multiple bond use the appropriate Coxeter ridge
estimate. For \(0\le c\le g/s\), Cauchy applied to
\(w+u,w+cu,cw+u\) gives
\[
 aW+zA\le s B\sqrt{2-2c},\qquad
 aW+czA,\ caW+zA\le s B\sqrt{1-c^2}.
\]
When the contact straddles one keep only the sum. On the disjoint
part use \(w+u\) divided by \(\sqrt{2g/s-2}\), which is feasible
by the same wall checks. Use the larger of the two upper bounds.
Equality of the unit contact to one is impossible in the compact
case. It would give a future null vector \(w+u\) satisfying all
wall inequalities. A point at infinity is then approached along
the normalized segment from any interior point.

## A common linear row

Take the interval hull of all surviving lengths **within each**
contact pattern and evaluate that pattern's rows again on its
whole hull. If no pattern remains the partial branch is impossible.
If there is just one, add its rows. For more than one, choose a
proposed inequality \(v\cdot\xi\ge h\) by weakening one of the
rows in a surviving pattern. In each other pattern include
\(-v\cdot\xi\ge-h\) and test exclusion under the original strict
energy limit by the [linear certificate](linear_program.md).
Only a successful certificate in every other pattern permits
the common row. The entire procedure applies unchanged to the
marked case with its normalized functional and retained directions,
omitting the global two-wall inequalities above.

The implementation is in [turn_projection.hpp](turn_projection.hpp).
The control hides each true opposite of the Bugaenko eight-polytope
in both directions of every edge in turn. Each completed projection
must contain that opposite in a surviving pattern and length hull.
The true height vector must satisfy the corresponding rows and every
returned common row. The positive examples test the lift. Coverage
of a higher-dimensional family requires its own separate audit.
