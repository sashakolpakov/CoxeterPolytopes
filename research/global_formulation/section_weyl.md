# The equality at the last \(D_{25}\) fork

This short check uses the 38 forced walls and the ordered 25 active sets
of Guo, Kolpakov and Zheng, Part III §15.1, “The last two sets in
dimension 25”. The [connected case](section_connected.md) describes the
geometric prerequisites. In particular the successive forcing of walls
31 through 38, including the exclusion of the alternate last wall, is
still required. The simplification concerns the final tangent equality.

Write \((t,v)=tp-v\) at the marked vertex \(p\), with Lorentz product
\(-ts+v\cdot w\). Use the source normals \(R_i\) of squared length two.
Put
\[
 H=(70,24,23,\ldots,1,0)=70(1,\rho).
\]
Then \(H^2=0\) by \(\sum_{j=1}^{24}j^2=4900\). Each of the 38 roots
satisfies \(\langle H,R_i\rangle=-1\). For the extra walls use the
prefix sum \(r(49-r)/2\), unchanged by the final sign at the fork.
We need no geometric hypothesis on the null ray \(H\).

## A formula for every comparison vertex

Each active set \(B\) induces \(D_{25}\). Number the stem from its
free end through the trivalent node by \(r=1,\ldots,23\). Give these
nodes coefficients \(c_r=r(49-r)/2\) and both tips coefficient 150.
For the Cartan matrix \(C_B=2I-\operatorname{Adj}_B\), direct substitution
gives \(C_Bc=\mathbf1\) and \(\sum c_i=4900\). Thus
\[
 Q_B=(T_B,v_B)=\frac{H+\sum_{i\in B}c_iR_i}{70}
\]
is orthogonal to \(B\), has norm squared \(-1\), is future pointing,
and satisfies \(\langle H,Q_B\rangle=-70\). It is a vertex of the
original polytope. Indeed, for any other outward normal \(R\), its
projection onto \(Q_B^\perp\) has coefficients
\(C_B^{-1}(\langle R_i,R\rangle)_{i\in B}\le0\) in the active basis.
Here \(C_B^{-1}\) is nonnegative by the convergent geometric series
for \((2I-\operatorname{Adj}_B)^{-1}\). Pairing the decomposition of
\(R\) with an interior point shows that its coefficient along \(Q_B\)
is positive. Hence \(\langle R,Q_B\rangle<0\), including for every
original wall outside the list.

Maximality at \(p\), with \(z=E(p-x)\), now gives
\[
 x\cdot v_B\ge T_B-1=\rho\cdot v_B.
\]
In particular the square root in the time-one comparison for
\(w_B=v_B/T_B\) is exactly \(1/T_B\).

## One sparse sign check

For the 25 old walls and the 25 active sets form
\[
 M_{kB}=-2\langle R_k,Q_B\rangle=
 \begin{cases}
 0 & k\in B,\\
 (1+\sum_{i\in B,\ i\sim k}c_i)/35 & k\notin B .
 \end{cases}
\]
The entries are integers. In the standard \(D_{25}\) realization the
projections of \(R_k\) to the active span have integral pairings with
the roots, hence half-integral coordinates by the successive differences
and final sum. Their squared norms are
\(2+\langle R_k,Q_B\rangle^2\). Thus \(M_{kB}^2\) is integral, and
\(M_{kB}\) is rational. For example, the first column has entries
\((17,6,8,9,19)\) on the omitted nodes \((7,14,15,16,24)\).

The remaining finite check is that \(Ma=\mathbf1\) has a strictly
positive solution. Since the old spatial roots form a basis, this
identity says exactly \(\sum_B a_Bv_B=35\rho\). Summing the comparisons
gives \(x\cdot\rho\ge1\), impossible for \(\|x\|<1\).
The time-one multipliers are \(\lambda_B=a_BT_B/35\). The matrix is
nonsingular, so these recover the unique original tangent coefficients.

[The checker](section_weyl.py) uses the wall table in
[section_connected.py](section_connected.py) and entry 9, counting from
zero, of the pinned cone25 JSON. It checks the induced diagrams, all
38 pairings at each vertex, divisibility, the exact solve and substitution,
and returns \(G,b,\lambda\) in source order. It reads no archived
multipliers. Execution and comparison of the returned data are separate
from this derivation.
