# Six vertices and six rational weights exclude every line at the fifteen-wall corner

At the original \(D_6+3A_1\) vertex retain the nine incident walls and just the six entering walls numbered by axes \(0,4,5,6,7,8\) in the [sixteen-wall construction](compact_seven_cap_star.md). The incident Coxeter Gram is \(G\) with diagonal one and entries \(-1/2\) on \(01,12,23,34,35\). The tangent metric on inward-normal coordinates is \(C=G^{-1}\). Put \(t=\sqrt{\sqrt2-1}\), \(u=\sqrt{(2\sqrt2-1)/7}\). Use \(e_i\) for the coordinate basis.

| Vertex | Entering walls | Klein coordinate \(x_j\) | Weight \(\lambda_j\) |
|---:|---|---|---:|
| 3 | 7,8 | \(t(e_7+e_8)\) | \(93/100\) |
| 5 | 6,8 | \(u e_6+t e_8\) | \(39/100\) |
| 6 | 6,7 | \(u e_6+t e_7\) | \(39/100\) |
| 9 | 4,5 | \((e_4+e_5)/(5t)\) | \(78/100\) |
| 13 | 0 | \(t e_1/\sqrt2\) | \(48/100\) |
| 19 | 0,6 | \(t e_0/\sqrt2+u e_6\) | \(13/100\) |

Each row has nine incident walls chosen from these fifteen, with positive definite Gram. Each such set gives a vertex in any compact Coxeter completion retaining those fifteen walls, by the elliptic face criterion. Its point is unique. The released old walls are exactly the indices in its displayed coordinate support. The cap equations for rows with entering wall \(i\) are \((Cx_j)_i=\sqrt{C_{ii}}\tanh L_i\), with right sides \(\sqrt2\,t,1/t,1/t,u,t,t\) in the order \(0,4,5,6,7,8\). These equations give the listed coordinates directly.

For clarity, the full transverse comparison at six points is
\[
 2F\cdot x_j\ge\lVert x_j\rVert^2+(F\cdot x_j)^2-(D\cdot x_j)^2,
 \qquad \lVert F\rVert^2+\lVert D\rVert^2=1,
\]
where \(F,D\) are the half-sum and half-difference of the unit directions to the ideal ends of the same line. Let \(X\) have the six Klein vectors as columns in an orthonormal tangent basis, \(W=\operatorname{diag}(\lambda_j)\), \(K=X^\top X=(x_i^\top C x_j)_{ij}\), \(A=XWX^\top\), and \(b=XW\mathbf 1\). For \(A\preceq I\), the positively weighted sum and completion of a square give \(\operatorname{tr}A\le1+b^\top(I+A)^{-1}b\). [Derivation](compact_stencil_actual_line.md)

All entries of \(K\) belong to \(\mathbb Q(\sqrt2)\). The factors \(u\) occur only on the isolated sixth axis, so mixed terms in \(ut\) or \(u/t\) vanish. Positivity of \(W^{-1}-K\) gives \(A\prec I\) by the nonzero singular values of \(XW^{1/2}\). The identity
\[
 b^\top(I+A)^{-1}b
 =\sum_j\lambda_j-\mathbf 1^\top(W^{-1}+K)^{-1}\mathbf 1
\]
then reduces the contradiction to two six-by-six matrices. The [verification-only replay](../../scripts/verify_compact_stencil_six_weights.py) checks the six support equations, exact Gram products, every positive elimination pivot of \(W^{-1}\pm K\), and the strict rational comparison
\[
 \sum_j\lambda_jK_{jj}-1-\sum_j\lambda_j+
 \mathbf 1^\top(W^{-1}+K)^{-1}\mathbf 1>1/100 .
\]
It uses rational arithmetic in the basis \(1,\sqrt2\), with signs determined by exact squaring. This excludes the marked corner as a farthest vertex for every geodesic. A completion could have its farthest vertex elsewhere.
