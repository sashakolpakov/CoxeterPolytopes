# Reoptimizing the wall-scale inequalities in dimension nine

The fixed-nine model `wallScale1sdp` extends [the circuit model](compact_circuit_pair_rows.md)
on exactly its original population. Choose the same [diameter pair](compact_diameter_pair.md)
of each hypothetical compact Coxeter nine-polytope, average its two orientations
and use all parent variables, including all 26 free feature potentials.
Keep every parent equation and cone. No rank, incidence, facet count,
edge length or label restriction is added to the domain.

The [ten additional scalar inequalities](compact_wall_scale_difference.md)
use the original edge measure at the same endpoint with the same remote
vector, actual entering wall and retained normals. Use the eight bounds
on the exceptional component, its refined long-tip bound, and the bound
on the second edge of the fork diagram. An absent type contributes zero.
The proof covers the two possible attachments and the pure case on that
fork edge, all spherical replacements at the exceptional end, and finite
and unbounded dotted contacts. The sum used to separate the old anchors
is redundant once the individual inequalities hold.

The [generator](compact_wall_scale_rows.py) and
[registration](../../scripts/register_compact_wall_scale.py) compare all
ten forms against the exact separating calculation and check local data.
The original deficit and reciprocal-radius rows stay in force. The later
uniform strict geometric diameter inequality is used when interpreting
solutions, outside the frozen cone list. This keeps the effect of the
ten new rows separately measurable. The scientific input is a feasibility
problem. To maximize deficit at a prescribed marginal mass, the inherited
upper inequality supplies a bound and a checked assignment attaining it
suffices for optimality. Any section or support choices used in recovery
are for finding witnesses only. Independent geometric review is pending.
