# Which endpoints a transverse maximum sees

Let \(p,q\) be the diameter endpoints and \(v\) a vertex at greatest distance from the complete line \(L=pq\), with the notation of the [three-frame model](compact_diameter_transverse_mark.md). Write \(P_\perp\) for the Lorentz projection to the Euclidean space \(\operatorname{span}(p,q)^\perp\). Along an outgoing unit edge tangent \(d_i\), the edge line is \(x(t)=v\cosh t+d_i\sinh t\). The function \(F(t)=\|P_\perp x(t)\|^2\) is the squared hyperbolic sine of the distance to \(L\). Since \(x''=x\),
\[
 F''(t)=2\|P_\perp x'(t)\|^2+2\|P_\perp x(t)\|^2 .
\]
At \(v\) the second term is strictly positive. A positive segment of the edge lies in the chamber and has \(F(t)\le F(0)\). Thus \(F'(0)<0\), including when some other vertices tie the maximum.

At the marked vertex write \(G\) for the Gram matrix of its nine incident unit normals, \(D=G^{-1}\) and \(d_i=-\sum_jD_{ij}\nu_j/\sqrt{D_{ii}}\). The future unit projection data satisfy
\[
 P_\perp v =v-\frac{b-ra}{1-r^2}p-\frac{a-rb}{1-r^2}q,\quad
 p\cdot d_i=\frac{X_i}{r\sqrt{D_{ii}}},\quad
 q\cdot d_i=\frac{Y_i}{r\sqrt{D_{ii}}}.
\]
Consequently \(-F'(0)\) is a strictly positive multiple of \((b-ra)X_i+(a-rb)Y_i\). Since \(X,Y\) are nonnegative, \(T_i=X_i+Y_i>0\) for every \(i\). Equivalently each irreducible component of the marked link must contain at least one original wall missing at least one diameter endpoint. Indeed all the \(l_i,m_i\) vanish in a component shared by both endpoints, whereas an inverse irreducible positive definite Coxeter Gram block has all entries positive.

The earlier all-right exclusion ensures that some \(C_{ij}=-G_{ij}\) is positive. Hence the permutation-invariant observable
\[
 K=\sum_{i<j} C_{ij}(T_i+T_j)
\]
is strictly positive at every actual marked chamber. All terms of its first moment already occur in the three-frame SDP. In each cell add a scalar \(H\) and the cone with diagonal \(\mathbb E[K],H\) and off-diagonal cell mass. The actual lift takes \(H=\mathbb E[1/K]\) on the finite orientation law and zero in empty cells. The cone is an average of positive semidefinite matrices of determinant zero.

In the initial transverse lift the active cell has \(D_6+3A_1\) at its mark. All nonzero marked heights and their inverse-Gram coefficients are supported on the three isolated axes, so every term of \(K\) vanishes. This conclusion survives arbitrary simultaneous relabeling of the marked normals. At that fixed point the candidate cone has determinant \(-1\) for every \(H\).

A different lift of the very same endpoint data passes this condition. Let \(t=(1-r)/2\) be the original common marked height on isolated axis 6. Replace this common component by height \(t/3\) on axis 6 and height \(2t/3\) on end node 0 of \(D_6\). Retain the distinct-axis fluctuations on axes 7,8. The column of the inverse \(D_6\) Gram matrix at 0 is \((2,2,2,2,1,1)^T\). Its diagonal entry 2 gives preserved common energy \((t/3)^2+2(2t/3)^2=t^2\). Updating the inverse-Gram coefficients by the same column preserves the three scalar products in the marked frame and makes \(K>0\). These statements concern feasibility of the necessary-data relaxation. A realization by mirrors requires further information.
