# Source review of the transverse obstruction on six compulsory vertices

The stored line certificate has strictly positive weights on six original vertex indices. Their full supports are spherical independently of the other candidate vertices. A closing mirror is indexed here by its outgoing axis.

| Vertex | Released old axes | Closing axes | Rank-nine spherical type |
|---|---|---|---|
| 3 | 7,8 | 7,8 | \(D_6+A_1+I_2(4)\) |
| 5 | 6,8 | 6,8 | \(D_6+A_1+A_2\) |
| 6 | 6,7 | 6,7 | \(D_6+A_1+A_2\) |
| 9 | 4,5 | 4,5 | \(A_4+3A_1+I_2(4)\) |
| 13 | 1 | 0 | \(D_4+3A_1+I_2(8)\) |
| 19 | 0,6 | 0,6 | \(D_5+2A_1+A_2\) |

If a Coxeter chamber contains the nine incident mirrors and the six listed closing mirrors as facets, each support determines a true chamber vertex. For any chamber interior point, orthogonal projection off a positive-definite Gram of outward normals adds a nonnegative linear combination of those normals. The projected vector remains future timelike and strictly satisfies every other wall inequality. Normalization proves the claim, including for a compact completion with further facets. In particular the proof drops the extra closing mirror on axis 2 from the sixteen-wall star.

In the Klein chart at \(v\), every complete line is specified by its distinct null endpoints \(v+p,v+q\), with \(p,q\) unit tangent vectors. Normalized distance comparison at \(v+x\) gives \(0\le(p+q)\cdot x-\|x\|^2-(p\cdot x)(q\cdot x)\). This follows by taking the squared norm of orthogonal projection into the endpoint plane. Antipodal \(p,q\) also satisfy the formula and correspond to a line through \(v\).

Write \(F=(p+q)/2,\ D=(p-q)/2\). For nonnegative weights put \(A=\sum\lambda xx^T,\ b=\sum\lambda x\) in orthonormal tangent coordinates. Summing those inequalities and using \(A\preceq I\) gives

\[
\operatorname{tr}A\le 2F^T b-F^T A F+D^T A D
\le 1+2F^T b-F^T(I+A)F
\le 1+b^T(I+A)^{-1}b .
\]

The middle inequality uses \(\|F\|^2+\|D\|^2=1\). The final inequality completes a positive square. Thus the computed strict reverse inequality rules out every complete geodesic.

The checker's coordinates \(y_i=-\nu_i\cdot x\) have metric \(C=G^{-1}\). Under \(x=C^{1/2}y\), put \(M=\sum\lambda yy^T,\ m=\sum\lambda y\). Then

\[
 I-A=C^{1/2}(G-M)C^{1/2},\qquad
 b^T(I+A)^{-1}b=m^T(G+M)^{-1}m,\qquad
 \operatorname{tr}A=\sum\lambda y^TCy .
\]

These are exactly the three quantities used in the interval verification. The receipt gives nine strictly positive elimination pivots for \(G-M\) and a strict reverse-inequality gap exceeding \(0.03302443\). Outward arithmetic verifies rational proposed weights divided by \(10^9\) against the original radicals. The conclusion excludes these fifteen facets at a vertex chosen to maximize distance to a line. It does not require a particular diameter, an assignment of signed atoms, or the additional axis-2 mirror.

Reviewed source and data are [the checker](../../scripts/check_compact_stencil_actual_line.py), [the six-weight receipt](../../results/compact_stencil_actual_line_20261226.json), and [the finite vertex supports and Gram labels](../../results/compact_seven_cap_star_20261226.json).
