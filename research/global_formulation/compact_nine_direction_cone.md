# Directional inequalities at a dimension-nine \(D_9\) diameter endpoint

Let \(f\ge0\) be the nine endpoint heights, \(C\) the inverse unit-normal Gram matrix, and \(r=\operatorname{sech}\Delta\). The parent lift has \(\|f\|_C=\sqrt{1-r^2}\) and \(0<r\le1/11\). In zero-based coordinates the first wall gives \((Cf)_0\le\sqrt{79/64}\) and the second gives \(f_1\le21/50\). The two compulsory probes give \((Cf)_0\ge C_{00}(2928/10000)\) and \((Cf)_1\ge C_{11}(313/1000)\). [Opening bounds](compact_d9_opening_rows.md) and [endpoint probes](compact_d9_compulsory_face_probe.md)

Normalize \(f\) to \(C\)-norm one. Each linear upper bound \(\ell(f)\le U_0\) yields a homogeneous bound \(\ell(f)\le U\|f\|_C\) with \(U=(201/200)U_0\), since \((201/200)^2>121/120\). The checker rounds the first upper bound outward. For the offending axis \(i\), \(\ell(e_i)>U\|e_i\|_C\). For every other axis \(j\) choose a rational \(k_j\ge0\) such that

\[
\ell(k_j e_i+e_j)\ge U\|k_j e_i+e_j\|_C .
\]

Then \(f_i\le\sum_{j\ne i}k_j f_j\) is necessary. If this bound failed, \(f\) would be the sum of the displayed rays with coefficients \(f_j\), plus a strictly positive multiple of \(e_i\). The triangle inequality would give \(\ell(f)>U\|f\|_C\). A lower bound \((Cf)_i\ge L\) gives a second family of homogeneous cuts \((Cf)_i\ge L\,v^\mathsf{T}Cf/\|v\|_C\), by Cauchy–Schwarz and \(\|f\|_C\le1\). All the tested directions \(v\) are nonnegative, so rounding the denominator upward preserves the inequality.

The checker intersects these rational halfspaces with the nonnegative orthant by exact double description. For each proposed rational vector \(b\) it checks \(b^\mathsf{T}v\ge\|v\|_C\) on every extreme ray of the resulting cone. The triangle inequality extends this to every point of the cone. Therefore \(b^\mathsf{T}f\ge\sqrt{1-r^2}\ge1-r/11\). Products with any nonnegative endpoint factor are necessary. Weighting the Lorentz vector \((1,r,f)\) by a nonnegative factor and integrating also preserves its cone because \(r^2+\|f\|_C^2=1\) pointwise.

In the active \(D_9,D_9\) cell the computation found 518 extreme rays and six distinct rational majorants. Both archived assignments gave the same set of majorants. For each it tested 7,884 products and 72 weighted Lorentz inequalities. The earlier assignment violated six Lorentz inequalities. The sphere-supported assignment passed all 7,956 checks. The receipt gives the exact rational coefficients and violations. [Checker](../../scripts/check_compact_nine_direction_cone.py) and [exact results](../../results/compact_nine_direction_cone_20261226.json)
