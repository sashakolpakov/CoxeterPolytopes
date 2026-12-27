# Wall scales on the full joint endpoint data in dimension nine

Use the [contact-Jung parent lift](compact_contact_jung_formulation.md)
of every hypothetical compact Coxeter nine-polytope under the fixed-nine
reductions. Choose the same [diameter pair](compact_diameter_pair.md).
In each orientation retain the original remote endpoint, tangent vector,
all wall and height products, the third vertex and the common incidence
marginals. Keep every variable, equation and cone of the joint model and
all 26 free feature potentials. The ranks and the domain are unchanged.

For the endpoint on this orientation use its actual incident edges and
closing walls. The [wall-scale proof](compact_wall_scale_difference.md)
applies to each of the eight component edges at an exceptional endpoint
and to the second edge from the long tip at a fork endpoint. At the
exceptional long tip apply both versions. Zero out terms of an absent
type. These inequalities hold pointwise for every finite and disjoint
opening allowed by the parent at every facet count. Integrate with the
original half weights. No independence of different edge or endpoint
moments is assumed. This gives the ten rows in the
[generator](compact_wall_scale_rows.py) with the same original
coordinate meanings as in the [smaller model](compact_wall_scale_model.md).

This is a separate child of the 237,293-cone joint model. It inherits
the ten-contact diameter upper bound. It adds no separate diameter
constraint or other row from the smaller model. The
[checkpoint comparison](../../results/compact9_wall_scale_checkpoints_20261226.json)
uses rejected candidates and therefore gives no proof of independence
on the parent feasible set. Pure-type restrictions used in recovery
are witness searches only. Independent geometric review is pending.
