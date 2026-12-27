# Eight rows for the remaining compact nine-dimensional openings

Choose the [same pair of diameter endpoints](compact_diameter_pair.md)
and the two orientations with equal weights as in the
[parent lift](compact_residual_projection.md). Every hypothesis on
the selected pair is inherited. Keep all variables, all constraints,
all twenty-six free potentials, all shared walls, and the original
rank and incidence conditions. The
[regional analysis](compact_nine_energy_results.md) and
[audited partition](../../results/compact_nine_energy_results_20261227.json)
justify the following restrictions, conditional on the geometric
inputs and pending independent author review. A time limit anywhere
in the partition keeps that entire region eligible.

At a selected \(D_9\) endpoint either the second opening is pure
disjoint or it is attached at the long tip with released order four.
In the latter case the closing mask is exactly 6, by the
\(B_3+D_6\) replacement and the [second-wall mask argument](compact_d9_opening_rows.md#second-wall-masks).
In the former it is 2, dotted. Both entering walls are perpendicular
to one another in either case. Use the original quantities of the
[tilted marginal](compact_d9_tilted_second_support.md) and
[shared atoms](compact_d9_shared_opening_atoms.md). With \(M\) the
finite shared mass, the four identities are
\[
 M_{2,0}=0,\qquad M_{6,5}^{\rm label}=0,\qquad
 B_0=M,\qquad V-2B_2+M/2=0.
\]
Indeed on the shared event \(h=1-1/\sqrt2,\ B_2=h,\ V=h^2\)
pointwise, and on the pure event all three vanish. Use the
[first-pair comparison](compact_d9_pure_simple.md) and
[first interval exclusion](../../results/compact_nine_singleton_slices_20261227/pure_D9_1.stdout)
to get \(t_1t_2=1/\sqrt2\) and \(\cosh L_2<4\). The parent already
has the lower rational enclosure of \(t_1t_2\). Add its upper
enclosure, \(t_2^2\le15/16\) and \(t_1^2\ge8/15\), integrated
against the same mass. Round the upper product outwards at the
parent's precision of \(10^{-12}\). No positive width is discarded.

At \(E_8+A_1\) use the
[singleton and middle-tip exclusion](compact_nine_energy_results.md#singleton-openings-at-e_8a_1).
The perpendicular long opening is disjoint or has order at least
seven. Here \(H=R_4\cdot U_3=0\) and \(\ell^2\le1/(4\cos^2(\pi/7))\).
On the attached branch \(\ell=2h\), \(H=\sqrt3h/2\) and
\(h\le3-2\sqrt2\). Thus the fourth scalar inequality is
\(\int(\ell^2+32H/25)\le309N_{E8}/1000\). Use the original
\(\ell^2=1-t^2+|R_4|^2\). Integrating with zero contributions
from an absent type permits every endpoint mixture.

The [generator](compact_nine_remaining.py) evaluates the fork rows in
\(\mathbb Q(\sqrt2)\) at the actual order-four opening and at both
ends of the closed pure range in \(t_2^2\). It checks the exceptional
envelopes by rational inequalities. Registration also replays the parent
projection and eight-dimensional normalization controls. No solver
output is used to justify the validity of an inequality.
