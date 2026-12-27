# The rank-six energy cost for two nearly coincident ideal directions

At a transverse maximum \(v\) for the complete line through diameter endpoints of a compact hyperbolic nine-polytope, let \(p_+,p_-\) denote its two unit ideal directions at \(v\). Put \(F=(p_++p_-)/2,\ E=(p_+-p_-)/2,\ b=|F|^2=1-|E|^2\), so \(F\perp E\). Suppose \(b\ge4999/5000\) and the spherical link is \(D_6+3A_1\). Write \(D\) for the rank-six subspace and \(u=F/b\). Every conclusion below is independent of the two endpoint heights within the marked link and its singleton allocations.

The vector \(F\) is the Klein displacement from \(v\) to its foot on the line. This foot lies on the segment between the diameter endpoints. If \(v\) is distinct from an endpoint, the cosine rule makes the angle at that endpoint acute, since its distance to the other endpoint is at least that other endpoint's distance to \(v\). Thus \(F\) obeys all chamber halfspaces and has nonnegative coordinates in the positive tangent cone. The virtual vector \(u\) has squared norm \(1/b\). It supplies angular comparisons; membership in the chamber is used only for \(F\).

For every feasible Klein displacement \(y\) the full transverse-tube comparison gives
\[
 2F\cdot y\ge |y|^2+(F\cdot y)^2-(E\cdot y)^2 .
\]
Cauchy–Schwarz in \(F^\perp\) gives
\((E\cdot y)^2\le(1-b)(|y|^2-(F\cdot y)^2/b)\). Substitution and division by \(b\) prove precisely the point inequality
\[
 2u\cdot y\ge |y|^2+(u\cdot y)^2,\qquad
 u\cdot y\ge1-\sqrt{1-|y|^2}.
\]
This applies to the original edge and all the projected auxiliary displacements. [Ordinary point comparison and complete component catalogue](compact_projection.md#component-estimates-in-dimensions-nine-and-ten) [Ideal tangents](compact_transverse_ideal_directions.md)

## Actual walls, native hyperbolicity and the adjusted upper comparison

Write \(w=sv-z\) in the sign convention of the component catalogue. Pairings with \(F\) have \(F\cdot z\le s\). Every true edge has \(\tau=\tanh L\ge21/100\), since the transverse maximum has four spherical components. Two edges in different components cannot share an owner. For their projected common wall the foot inequality would require \(\sum F\cdot d_i/\tau_i\le1\). The angular comparison, on the other hand, gives
\[
 \sum F\cdot d_i/\tau_i\ \ge b\left(\tfrac12+
 \frac{1}{1+\sqrt{1-(21/100)^2}}\right)>1 .
\]
The edge lengths stay finite. Thus all foreign shadows and the strict geometric bounds on retained single-contact costs in the native catalogue apply unchanged. [Four-component edge floor](compact_short_edge_collar.md#four-spherical-components-at-a-transverse-maximum)

Suppose \(w\) closes a \(D_6\) edge. Its native contact column contains an entry at least \(1/2\), since otherwise its slope on that edge would vanish. The squared height is \(s^2=(\tau_i\, z\cdot d_i)^2\). The \(D_6\) inverse Gram \(C\) has \(\min_{ij} C_{ij}^2/C_{ii}=1/3\), so \(s^2\ge(21/100)^2/12\). Write \(K=|z_D|^2\), \(Q=|z_{D^\perp}|^2\); then \(Q<1,\ K+Q=1+s^2\). Equality \(K=1\) gives a feasible null ray as in the ordinary proof. For \(K<1\), the two feasible projected displacements separately give
\[
 u\cdot z_D\ge \frac{s}{1+\sqrt{1-s^2/K}},
 \qquad u\cdot z_{D^\perp}\ge\frac{s}{1+\sqrt{1-s^2/Q}} .
\]
For \(0\le a\le1\), \(1/(1+\sqrt{1-a})\ge1/2+a/8\). Both \(K,Q<1\), hence summing gives \(u\cdot z\ge s(1+s^2/4)>s/b\), contrary to the foot halfspace inequality. This proves \(K>1\) for every native owner. A purely simply-laced native diagram with \(w\) is therefore impossible by compact Lannér minimality.

For \(K>1\), the original feasible displacement \(z_{D^\perp}/s\) gives \(u\cdot z_{D^\perp}\ge s-\sqrt{K-1}\), including \(Q=0\). The true foot again yields
\[
                 u\cdot z_D \le \sqrt{K-1}+(1/b-1)s .
\]
The [checker](../../scripts/check_compact_close_line_d6.py) uses this enlarged upper bound with strict rejection only. All lower angular comparisons, shadow inequalities and Gram pair tests stay unchanged. As in the source catalogue, the virtual energy \(e_D=|u_D|^2\) need only be tested up to .70, where inversion of its angular cap is monotone. Above .70 the target already holds. The catalogue covers all spherical replacements and all actual finite labels, with the uniform old cutoff on shared native labels supplied by this unchanged angular cap. The worker reports the minimum including every surviving shared-wall pattern. It computes the rank-six component only; the three singleton energies require a separate estimate.
