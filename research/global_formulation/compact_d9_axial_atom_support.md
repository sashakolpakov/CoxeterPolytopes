# Diameter comparisons on the 52 axial atoms

Write \(f_i=-r q\cdot n_i\) for the direct \(D_9\) wall heights, \(r=\operatorname{sech}d(p,q)\), \(C\) for the inverse unit Gram and \(x_i=(Cf)_i/\sqrt{C_{ii}}\) for the axial scalar product along the \(i\)-th edge, numbered from zero. Every actual observation has \(f\ge0,\ f^T C f=1-r^2\). The recorded positive 52-atom law at \(r=1/10000\) realizes the retained means and squares. The checker reconstructs all those entries from the atoms and compares them to the saved full point. [Axial-law construction](compact_divisor_radial_moments.md)

## Support of any marked D9 end

Let \(t_i=\tanh L_i\) for the first edge lengths, \(\beta=79/128\), \(\varphi=(1+\sqrt5)/2\), \(\rho_i^2=C_{0i}^2/(C_{00}C_{ii})\). The first pure wall gives \(x_0\le t_0\le\sqrt\beta\). The squared lower speed floors are \(t_0^2\ge1/2,\ t_1^2\ge1/(2\beta)\), and \(t_i^2\ge(1+\rho_i^2/\varphi)/\varphi\) for \(i>0\). Every first edge comparison requires \(x_i\ge t_i/(1+\sqrt{1-t_i^2})\). The second normal satisfies \(f_1\le21/50\). The compulsory fourth point in the plane of the first two edges gives
\[
 (Cf)_0-2(1-\beta)f_0\ \ge\ \sqrt{2\beta}-\sqrt{2(1-\beta)(2\beta-1)}.
\]
The checker rounds bounds outward. On a shared second/third closer of label four or five it also tests the farthest-point inequalities at every one of the other seventeen compulsory prism and outgoing points, plus containment in the known first and shared walls. An atom failing a global comparison cannot represent a D9 diameter end. An atom failing only a shared-label comparison cannot contribute to that label. [Opening bounds](compact_d9_opening_rows.md) · [Retained edge floors](compact_d9_retained.md) · [Fourth point](compact_d9_compulsory_face_probe.md) · [Prism points](compact_shared_wall_prism_edges.md)

Only the mass and conditional first moments of the shared label are prescribed. Each atom may assign any fraction of its probability to that event. The highest support-compatible label probability is the sum of the eligible atom probabilities. When it exceeds the required probability, sorting the eligible atoms in either direction of a fixed height functional computes the smallest and largest possible integral on that event. Those capacities apply to this particular atomic representation.

## Tests independent of the atomic representation

Write the unconditional certified linear inequalities as \(b_j+B_j f\ge0\), and \(A=C^{-1}\). For each rational direction \(n\) and any nonnegative multipliers \(\lambda\), the full support satisfies
\[
 n^T f\le \sqrt{(n+B^T\lambda)^T A(n+B^T\lambda)}+\lambda^Tb .
\]
This follows from the inequalities and \(f^TCf\le1\). The numerical optimizer only proposes multipliers. The checker rounds them to nonnegative rationals and recomputes the bound using outward ball arithmetic. It does this for both signs of each wall coordinate, each edge-dual coordinate and nine rational approximations to the covariance eigenvectors. Products of any two original or resulting nonnegative affine factors must have nonnegative expectations in the prescribed moment matrix. Each such factor \(L\) also satisfies \((\mathbb E[Lf])^T C(\mathbb E[Lf])\le(\mathbb E L)^2\), by the triangle inequality. These tests depend on the original degree-two moments alone. A negative price separates every representing measure from the specified necessary support. A test which only rejects particular atoms has a narrower conclusion.
