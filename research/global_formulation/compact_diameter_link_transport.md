# An exact test of a residual covariance construction

Fix the two original \(D_9\) endpoint height marginals of the [contact witness](../../results/compact_distance_20261223/n9/diametercontact1sdp/d9point1/result.json). Let \(A\) be the unit Gram matrix of the finite frame, \(C=A^{-1}\), \(H=\mathbb E[ff^T]\), \(E=\operatorname{tr}(CH)\), and \(d=1-E\). In the original product construction the cross products satisfy
\[
 \mathbb E[Z_{ij}Z_{kl}]=H_{ik}H_{jl}/E^2+(d/8)L_{ik}L_{jl},\qquad L=A-H/E.
\]
They are independent of the choice of distribution for reciprocal diameter at fixed second moment \(d\). For \(T(M)=2M_{jk}+4M_{ak}+4M_{jb}\) on a simple path \(a-j-k-b\), the candidate's path slack is
\[
        H_{ii}T(H)/E^2+(d/8)L_{ii}T(L),\qquad T(L)=-1-T(H)/E.
\]
Any negative slack remains negative under arbitrary changes of that reciprocal-diameter distribution which retain the construction and its height marginals.

The [transport diagnostic](../../scripts/check_compact_link_residual_transport.py) also allows a change of covariance. Decompose \(L=\sum_s q_s U_s\) by rational scalar pivots with \(U_s\succeq0\) of rank one, \(q_s>0\), and \(\operatorname{tr}(C U_s)=1\). The normalization gives \(\sum_s q_s=8\). Replace the residual tensor by
\[
       d\sum_{s,t}\pi_{st}\,U_s\otimes U_t,
       \qquad\pi\ge0,\quad \pi^T=\pi,\quad \pi\mathbf1=q.
\]
Both Gram contractions of the residual are preserved and its tensor matrix is positive semidefinite. For every path the slack is an affine function \(c_\ell+\langle K_\ell,\pi\rangle\). The same holds for any sum of signed Schur complements appearing in the [edge constraints](compact_diameter_spherical_edge_capacity.md). Choosing a subset of the positive-part epigraphs gives a necessary linear inequality on the original moments. The diagnostic checks its coefficient formulas against the literal original joint matrices at the saved product point. Symmetrizing the cost matrices allows the use of ordinary row and column transport with the same two marginals.

A restriction-specific obstruction consists of rational weights \(\lambda_\ell\ge0\) summing to one and rational row and column prices \(u_s,v_t\) such that \(u_s+v_t\ge\sum_\ell\lambda_\ell K_{\ell,st}\) on every pair. Every admissible coupling then satisfies
\[
 \sum_\ell \lambda_\ell(c_\ell+\langle K_\ell,\pi\rangle)
 \le \sum_\ell\lambda_\ell c_\ell+\sum_s q_s(u_s+v_s).
\]
A negative right side precludes any feasible coupling in this fixed decomposition. The numerical fit supplies proposed prices; exact maxima over each row give rational \(u_s\) valid simultaneously for all columns. A positive feasibility result requires constructing the entire assignment, taking the smallest valid epigraph for each Schur complement, checking the original model, serializing the rational point, reopening it and checking it again. A restriction-specific obstruction does not decide whether the full dimension-nine model is feasible.
