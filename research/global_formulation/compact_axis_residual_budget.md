# The retained wall contacts bound every transverse square

At a marked diameter endpoint of type \(D_9\) or \(E_8+A_1\), let \(i\) range over every axis of the connected \(D_9\) or \(E_8\) component. This gives seventeen inequalities in original coordinates. With \(S=\mathrm{time\_product}_{A1,0,0}\), they are
\[
 \mathrm{normal\_product}_{I,i,i}\ \le\
  {\bf1}_{I=E_8}\,S+
  \sum_{\substack{j\ne i\\C_{jj}-C_{ij}^2/C_{ii}<4}}
      c_{ij}\,\mathrm{transverse}_{I,i,j},
 \qquad
 c_{ij}=2^{-20}\left\lceil 2^{20}\frac{\sqrt{C_{ii}C_{jj}}}{C_{ij}}\right\rceil.
\]
Here \(I\) is the component and \(C\) is the inverse of its unit Gram matrix. \(C_{ij}>0\) in both connected diagrams. Every term is integrated over the same occurrence of the endpoint. In particular \(S\) contributes only at \(E_8+A_1\), where the singleton population equals the \(E_8\) population. [Moment dictionary](compact_terminal_distances.md#which-components-of-a-tilt-can-be-nonzero) · [Original transverse coordinates](compact_transverse.py)

## One wall at one endpoint

Use the original outward unit normals \(n_j\) and the positive unit duals \(U_j=\sum_k C_{jk}n_k/d_j\), with \(d_j=\sqrt{C_{jj}}\). Thus \(U_j\cdot n_k=\delta_{jk}/d_j\), and \(U_i\cdot U_j=K_{ij}=C_{ij}/(d_i d_j)>0\). The inward edge direction is \(-U_i\). With \(p\) the endpoint, the actual wall \(W\) that closes its \(i\)-edge has normalization
\[
        \ell W=t_i p-U_i-R_i,\qquad R_i\cdot U_i=0,\quad\ell>0 .
\]
Put \(\beta_j=-W\cdot n_j\ge0\). These include the released contact at \(j=i\) with its actual value, even if dotted. Taking the product with \(U_i\) gives the exact identity
\[
  \sum_j\lambda_j=1,\qquad \lambda_j=\ell\,C_{ij}\beta_j/d_i\ge0 .
\]
The singleton contributes nothing to this identity because it is perpendicular to \(U_i\).

Let \(R_I\) be the projection of \(R_i\) on the connected component. Expand it in the basis of old normals. Its coefficient at \(j\) is \(d_j(R_i\cdot U_j)\), including zero at \(i\). For \(j\ne i\), \(R_i\cdot n_j=\ell\beta_j\). To see the sign of \(R_i\cdot U_j\), solve this last system over the retained normals. The coefficient vector equals \(\ell (G_{I-i})^{-1}\beta_{I-i}\), which is nonnegative by inverse positivity, including when the retained diagram is disconnected. Taking the product of the expansion with \(R_I\) gives
\[
  |R_I|^2=
  \sum_{j\ne i}d_j\ell\beta_j(R_i\cdot U_j)
  =\sum_{j\ne i}\lambda_j\,\frac{R_i\cdot U_j}{K_{ij}}.
\]
Every \(\lambda_j\) is at most one. This controls the square using quantities already present as first transverse moments. It differs from bounding the norm of the full spatial part by a single constant in the earlier basis inequalities. [Basis expansion at the original vertex](compact_basis.py)

There is an exact support restriction. The component normal \(n_j\) is retained at the opposite vertex if \(j\ne i\). Its contact \(\beta_j\) is zero or at least \(1/2\). Sphericity of the replacement gives
\[
    1>\beta_{I-i}^{\mathsf T}(G_{I-i})^{-1}\beta_{I-i}
       \ge \left(C_{jj}-C_{ij}^2/C_{ii}\right)\beta_j^2 .
\]
Thus if the diagonal is at least four, \(\lambda_j=0\). On all other terms one may replace \(\lambda_j\) by one and \(1/K_{ij}\) by its rational upper bound, since every \(R_i\cdot U_j\) is nonnegative.

At a \(D_9\) endpoint \(R_i=R_I\). At an \(E_8+A_1\) endpoint the remaining component of \(R_i\) is along the singleton normal \(n\); its coefficient is \(\ell b\), \(b=-W\cdot n\). The physical opposite singleton wall is distinct from \(W\). Its unit product with \(W\) gives \(\ell b\le t_i s\le s\), with \(s\) the singleton speed. The two components are perpendicular, so \(|R_i|^2=|R_I|^2+(\ell b)^2\le |R_I|^2+s^2\). These arguments cover zero residual, a residual entirely along the singleton, and arbitrary sharing of the closing wall across several axes. [Physical singleton comparison](compact_e8_opening_rows.md)

## Exact checks

The [generator](compact_axis_residual_budget.py) verifies each inverse against its original diagram. The [pricing worker](../../scripts/check_compact_axis_residual_budget.py) checks the rational rounding by squaring, exercises every permitted retained column of both diagrams, and independently reconstructs both sides of the unrounded weighted identity on the genuine compact eight-dimensional example. At each of its two marked \(E_8\) vertices it takes the actual neighboring vertex, locates its entering facet, and computes the physical transverse square from the Lorentzian edge length. These comparisons take place in the input's exact quadratic field. The pricing output separately lists the signed rational slack of each original-coordinate row on each supplied checked point.
