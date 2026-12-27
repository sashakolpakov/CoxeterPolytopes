# Lateral edges at both ends of the singleton edge

Let \(p\) be an \(E_8+A_1\) endpoint of the marked diameter of a compact Coxeter nine-chamber. Let \(p'\) be its neighbour along the singleton edge of length \(K\). Write \(a=\cosh K\), \(s=\tanh K\), and \(r=\operatorname{sech}\Delta\). The eight retained facets have spherical diagram \(E_8\). The ninth facet at \(p'\) is orthogonal to all eight, since no connected finite Coxeter diagram properly contains \(E_8\). Thus both ends have the same eight unit inward lateral tangents \(u_i\), lying in the Euclidean span of the retained normals and orthogonal to both \(p,p'\). This does not require \(p'\) to be a marked maximum. Number these axes by the scalar component registry at \(p\). Write \(c_{ij}=u_i\cdot u_j\), \(t_i=\tanh L_i\), \(h_i=\operatorname{sech} L_i\) for the actual lateral edge at \(p\), and \(t'_i\) for its counterpart at \(p'\). [Singleton geometry](compact_e8_opening_rows.md)

## Projecting one edge into the opposite facet

The nearest point of any chamber point \(z\) on the opposite singleton hyperplane with outward unit normal \(v\) is represented by \(z-(z\cdot v)v\). This is future timelike. Since \(z\cdot v\le0\), and every other facet normal pairs nonpositively with \(v\), the projection satisfies every chamber inequality. The old singleton normal is \(n\), with \(p'=a p-\sinh K\,n\) and \(v=\sinh K\,p-a n\).

Project the actual far endpoint \(\cosh L_j\,p+\sinh L_j\,u_j\) of the lateral edge. Before normalization the answer is \(a\cosh L_j\,p'+\sinh L_j\,u_j\). It lies on the corresponding edge ray and has hyperbolic tangent parameter \(t_j/a\). The reverse projection works from \(p'\) to \(p\). Consequently

\[
 t_j/a\le t'_j\le a t_j .
\]

Both the original far endpoint on axis \(i\) and the projected point on axis \(j\) belong to the chamber. The diameter bounds their distance even if they are not among the chosen diameter endpoints. Their Lorentz product gives

\[
 r\,[1-c_{ij}(1-s^2)t_it_j]
 \ \le\ h_i\sqrt{(1-s^2)[1-(1-s^2)t_j^2]}.                         \tag{1}
\]

There is a second point on the ray at \(p'\). Every terminal facet of a lateral edge there has some strictly positive contact with one of the two singleton endwalls. If it met both orthogonally, its normal would lie in the span of the retained \(E_8\) normals. Inverse positivity and its nonpositive contacts would express that normal as a nonpositive linear combination of these normals, contradicting its sign at a strict interior point. The terminal facet is distinct from the endwalls and from the eight retained walls. Thus some contact is at least \(1/2\). The endwall identity in the [local opening proof](compact_e8_opening_rows.md) gives \(t_j'^2\ge(1-s^2)/(1+3s^2)\). This uses the same endpoint pair with their roles reversed, local acuteness and the finite vertex link. In particular no conclusion about which vertex is farthest is transferred to \(p'\).

Take the point on the \(j\)-ray at this universal lower length \(\ell_*\), with \(\cosh\ell_*=\sqrt{1+3s^2}/(2s)\) and \(\sinh\ell_*=\sqrt{1-s^2}/(2s)\). Comparison to the actual far endpoint on axis \(i\) gives

\[
 2s h_i\ \ge\ r\left[\sqrt{(1+3s^2)/(1-s^2)}-c_{ij}\sqrt{1-s^2}\,t_i\right]. \tag{2}
\]

## Tests in the existing scalar coordinates

Use the orientation-weighted occupation of the marked \(E_8+A_1\) type, of mass \(m\), and denote integration over it by \(\int_E\). Write \(S=\int_E s^2\), \(H_i=\int_E h_i^2\), \(d=\int_E r^2\), and \(I=\int_E r\). These give \(S=\mathrm{TT}_{A_1,0,0}\), \(H_i=m-\mathrm{TT}_{E_8,i,i}\), \(d=m-E_{A_1}-E_{E_8}\). Set \(C=100/1101\) from the [fixed-nine diameter bound](compact_jung_contact_gap.md) and \(s_0=41/1000\) from the [three-tip comparison](compact_endpoint_scalar_gram_lp.md). The latter is used only at the original marked endpoint, whose singleton length is the same at the neighbour.

From (2), Cauchy–Schwarz gives \(2\sqrt{S H_i}\ge(1-c_{ij})d/C\). Equivalently, for every \(\lambda>0\),

\[
 S/\lambda+\lambda H_i\ge(1-c_{ij})d/C.
\]

For a stronger test of (1), use \((1-s^2)[1-(1-s^2)t_j^2]\le h_j^2+s^2-s^4\) and \(\int_E s^4\ge S^2/m\). The left side of (1) on integration is at least \(I-c_{ij}(1-s_0^2)\int_E r t_it_j\). The upper bound from the right side is \(\sqrt{H_i(H_j+S-S^2/m)}\).

For (2) use the lower estimate \(A I-B\int_E r t_i\), with \(A=\sqrt{(1+3s_0^2)/(1-s_0^2)}\) and \(B=c_{ij}\sqrt{1-s_0^2}\). The upper bound is \(2\sqrt{S H_i}\). Each expression \(AI-B\int_E r x\) used in these two tests is bounded below by all of

\[
 (A-B)I_0,\quad A I_0-B C\int_E x,\quad A I_0-B\sqrt{d\,\int_E x^2},\quad
 (A-B\bar x)I_0-B\sqrt{(d-I_0^2/m)(\int_E x^2-m\bar x^2)} .
\]

Here \(0\le x\le1\), \(\bar x=(\int_E x)/m\), and \(I_0\le I\). The last expression follows from centred Cauchy–Schwarz and increases as \(I_0\) increases. For \(x=t_it_j\) an upper bound on \(\int_E x^2\) is the least of \(\int_E t_it_j,\int_E t_i^2,\int_E t_j^2\). Both \(d/C\) and \(\sqrt{m^3/T_E^{\max}}\) are lower bounds for \(I\). The checker rounds the latter downward and uses the greater resulting rational bound for \(I_0\). Here \(T_E^{\max}=T-m_D^2/d_D\) bounds \(\int_E 1/r^2\), with the quotient taken as zero if the other type has zero mass. This follows by applying Cauchy–Schwarz to the other type and Jensen to \(r\) on this type. [Typed reciprocal comparison](compact_diameter_reciprocal.md)

The [pricing checker](../../scripts/price_compact_e8_adjacent_edge_transport.py) covers all 64 ordered choices, including identical axes across the two different vertices. Every bound is homogeneous in the oriented endpoint measure except for the global coordinate \(T\) used to bound its reciprocal moment. Pure and mixed diameter pairs both contribute on their \(E_8+A_1\) endpoints. The \(D_9\) first opening has a nonorthogonal old released wall, so the proof of the identical lateral frame across a perpendicular singleton edge does not apply to that opening.
