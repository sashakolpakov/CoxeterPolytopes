# Squared dotted-pair speeds across the three endpoint cells

At the two marked diameter endpoints use the proved distinct unordered dotted pairs and their interfacet speeds \(t_p,t_q\). For every actual pair, \(t_pt_q\ge r/2\), where \(r=\operatorname{sech}\Delta\). Write \(D,E\) for the link types \(D_9,E_8+A_1\). Put
\[
 U_D=2\,\mathrm{time\_product}_{D9,0,0}-N_{D9},\qquad
 U_E=\mathrm{time\_product}_{A1,0,0}.
\]
These are the integrals of squared interfacet speed on the corresponding endpoint, under uniform endpoint orientation. The factor at \(D_9\) uses its opening identity \(t^2=2\tanh^2 L_1-1\). Write \(R_{ij}=\int_{\{i,j\}}r\) for the first reciprocal-diameter moment on each **unordered** cell. The registered full model stores it at indices \(0,1\) of that cell's original moment block. [Two-pair lift](compact_two_endpoint_pairs_review.md) · [Cell normalization](compact_diameter_pair.py) · [Speed coordinates](compact_e8_two_singleton_times.md)

On a pure \(DD\) event, \(t_p^2+t_q^2-r\ge0\) contributes only on the first diagonal. On \(EE\) it contributes only on the second. A mixed event contributes
\[
 \begin{pmatrix} t_D^2&-r/2\\-r/2&t_E^2\end{pmatrix}\succeq0
\]
by its nonnegative diagonals and \(t_D^2t_E^2\ge r^2/4\). Adding the three integrals gives the single affine PSD condition
\[
 \boxed{\begin{pmatrix}2U_D-R_{DD}&-R_{DE}/2\\-R_{DE}/2&2U_E-R_{EE}\end{pmatrix}\succeq0.}
\]
The [previous scalar compiler](compact_e8_two_singleton_times.py) includes the equal-weight comparison and four unequal positive ratios \(1/2,2/3,3/2,2\), expressed using endpoint second radius moments. The matrix tests every direction and uses the actual first radius moment of each cell. Its mixed-cell determinant is additional to those finite directional tests. For example, take a unit mixed cell of constant reciprocal radius \(r=1/11\), \(U_D=999r/5000\) and \(U_E=4995r/16000\). For all five listed ratios \(s\), \(sU_D+U_E/s\ge r/2\). At \(s=5/4\) the left side is \(999r/2000<r/2\). This is a control for the directional tests alone.

## Exact projection when the scalar point does not store cells

Let \(D_D=N_{D9}-E_{D9}\) and \(D_E=N_{A1}-E_{A1}-E_{E8}\) be the two endpoint marginals of \(r^2\), and let \(C\) be a uniform upper bound on \(r\). Allow \(0\le r\le C\) for this projection. Write \(z=\int_{DE}r^2\), so the pure second moments are \(D_D-z/2,D_E-z/2\). Each \(R_{ij}\) is at least the respective cell second moment divided by \(C\). Replacing the first moments by these lower bounds increases the diagonals and decreases the magnitude of the off-diagonal, hence preserves positivity of this two-by-two matrix whenever it held before. The resulting matrix is
\[
 B(s)=\operatorname{diag}(2U_D-D_D/C,\,2U_E-D_E/C)
       +\frac{s}{C}\begin{pmatrix}1&-1\\-1&1\end{pmatrix},\qquad s=z/2.
\]
It increases in positive semidefinite order with \(s\), and \(s\le \min(D_D,D_E)\). The scalar point can therefore satisfy this matrix only if \(B(\min(D_D,D_E))\succeq0\). Equivalently both affine matrices \(B(D_D)\) and \(B(D_E)\) must be PSD.

Conversely, suppose \(N_D+N_E=1\), the masses are nonnegative, and \(0\le D_i\le C^2 N_i\). Set \(m=\min(D_D,D_E)\). Put mixed mass \(2m/C^2\) at \(r=C\); put pure mass \((D_i-m)/C^2\) at \(r=C\) and pure mass \(N_i-D_i/C^2\) at \(r=0\). These nonnegative masses give precisely the original endpoint masses and second moments. Their first moments attain the three lower bounds and the new matrix is \(B(m)\). This proves exactness for the closed radius-moment completion problem just described. Other full-model constraints and the strict positivity of a chamber's reciprocal radius require their own checks.

For scalar data supported on a single type \(T\), choose one common radius \(r=\sqrt{D_T}\) throughout that cell. The other type has zero speed integral and deficit. With \(0<D_T<C^2\), this gives a strictly positive radius below the geometric cap. The matrix has just one potentially nonzero diagonal, \(2U_T-\sqrt{D_T}\). Its exact test is \(U_T\ge0\) and \(4U_T^2-D_T\ge0\). If \(D_T=C^2\) the same test gives a positive radius at the closed cap. The pricer distinguishes these cases at every pure-type scalar input.

The [exact pricer](../../scripts/price_compact_type_speed_matrix.py) reports all principal minors and a rational separating direction on failure. It also tests the scalar completion at both the original \(1/11\) cap and the [improved \(100/1101\) cap](compact_jung_contact_gap.md). An endpoint marginal that already exceeds its cap is reported separately from the sign of the speed matrix.
