# Endpoint prism width and common marked-wall containment in fixed dimension nine

The parent selects a diameter pair and one vertex farthest from its line.
Use the parent lift at this selection, including its random choice of an
endpoint for the wall occupations. Take all [joint containment products](compact_marked_height_products.md)
at the selected vertex and the two [conditional prism width comparisons](compact_endpoint_prism_width.md)
in the same observation. This gives an extension for every actual compact
nine-polytope in the parent domain. The marked vertex needs no prescribed
link type. Each endpoint outside the two prism events contributes zero to
their moment blocks. No new variables are required for the containment
products. The two event matrices add ten moments in all. The parent's
constraints, feature coordinates and normalization are retained.

## Source review of the endpoint event and width comparison

The [diameter marginal](compact_diameter_pair.md) chooses an end with
probability one half. The event at that end is the wall with closing mask
six and the specified Coxeter label in the [shared-wall law](compact_shared_wall_laws.md).
There can be just one such wall because the edge in the second direction
has just one other endpoint and that vertex is simple. The two possible
labels partition this event. Its two recorded masses therefore equal the
probabilities for a single chosen endpoint. This identification does not
require the farthest transverse vertex to have a particular type.

For a compulsory chamber point \(Tp+X\) with \(X\in p^\perp\), the squared
hyperbolic sine of its distance from the diameter line equals the squared
Euclidean norm of the component of \(X\) perpendicular to the diameter
direction \(e\). This follows by orthogonal projection to
\(\operatorname{span}(p,e)^\perp\). The maximum over chamber points is
attained at a vertex because the tube of radius \(R\) around a geodesic
is convex. The eighteen [prism and edge points](compact_shared_wall_prism_edges.md)
are therefore all within the same tube. For a pair of spatial vectors
\(X,Y\), replace \(e\) by its normalized projection into their span.
This can only decrease each perpendicular squared norm. In this plane,
bounding the transverse coordinate in both terms of the determinant gives
\[
 |\det(X,Y)|\le \sinh R\left(|t\cdot X|+|t\cdot Y|\right)
 \le \sinh R\max_{\pm}\|X\pm Y\|,
\]
where \(t\) is the resulting unit direction. The final inequality follows
by choosing the sign to align the two scalar products. A zero projection
allows any unit direction in the plane. The interval checker proves its
rational lower bound by multiplication against the positive denominator.

The vector \(t'=(1,u,W)\) depends on the line and its maximum and is
unchanged by exchange of the diameter ends. Summing the parent moments
over its unordered endpoint cells gives \(\mathbb E[t't'^{\mathsf T}]\).
Restrict this same matrix integrand to the two disjoint events and their
complement. Each resulting matrix is positive semidefinite. Multiplying
the pointwise prism width bound by \(1-u>0\) and integrating on its
event gives the two scalar rows. For a parent value of rank one, every
positive semidefinite summand is a multiple of that same matrix. Its
upper-left coordinate fixes the multiple. This verifies the claimed
test for extension in that case.
