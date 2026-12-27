# The dimension-nine endpoint SDP after excluding fifteen facets

The [parent SDP](compact_mcleod_constraints.md) uses both ends of one
diameter and their actual wall normals. Use the same lift and its three
unordered pairs of endpoint types. All original facet counts and dihedral
labels in the compact nine-dimensional problem are in scope. The
[proof at fifteen facets](compact_fifteen_exclusion.md) and the earlier
smaller-facet exclusions are premises for the count inequality here.

Let \(M\) be the sum of the two endpoint-type masses. Introduce one
coordinate \(F\), the integral of the number of original facets against
this same marked-vertex occupation. Each of the two orientations of a
chamber has its actual facet count. At one endpoint, the nine incident
walls and its distinct edge-closing walls are disjoint sets of *labels*.
Each nonempty mask groups precisely the axes closed by one external
wall. The original wall group mass \(m_g\) counts this wall once.
Consequently
\[
 F\ge16M,\qquad F\ge9M+\sum_g m_g .
\]
Sum over the two surviving endpoint types, using their common parent
weight. The second row also holds at a vertex in any dimension after
replacing nine by the number of incident facets. There are at most
nine distinct opposite walls at a nine-dimensional simple vertex.
For a necessary-data point the new coordinate can attain eighteen
at unit mass without imposing an upper bound on actual facet counts.

Two inequalities compare the mass of a physical finite second wall
in the marked \(D_9\) frame with the mass of the corresponding
nonzero transverse component. Five equalities identify the mass and
four one-edge moments of the same transverse event in two angular
laws. The separate [mask and angle proof](compact_d9_mask_angle_gluing.md)
gives the uniform lift. Additionally, contracting the exterior square
of the scaled cross Gram gives a positive semidefinite block of order
72 for each endpoint-type pair. Its entries are affine in the original
pair moments. The [exterior-square derivation](compact_diameter_exterior_square.md)
allows all cross-wall labels and facet counts.

The [registration and point checker](../../scripts/register_compact_nine_facet_count.py)
retains each original equation and cone, the existing moment registry
and all 26 feature potentials. It checks the facet incidence count on
the vertices of the compact eight-dimensional example and binds the
branch and exterior-square regression results. Its verification stage
reads the newly registered scientific input and checks the rational
point on every equation and cone in original coordinates. An actual
feasible point settles feasibility without a numerical stopping criterion.
