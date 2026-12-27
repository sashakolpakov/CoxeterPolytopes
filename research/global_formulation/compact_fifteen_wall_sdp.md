# A common-line SDP certificate for one forced arrangement in dimension nine

Fix the original vertex \(v\) and nine incident walls of the [sixteen-wall configuration](compact_seven_cap_star.md). Use the six entering walls indexed by axes \(0,4,5,6,7,8\); the entering wall on axis 2 can be omitted. The six finite comparison vertices have indices \(3,5,6,9,13,19\) in the [incidence certificate](../../results/compact_seven_cap_star_20261226.json). Their entering wall sets are, in order, \(\{7,8\},\{6,8\},\{6,7\},\{4,5\},\{0\},\{0,6\}\). Each has nine independent incident walls with positive definite Gram matrix. To see that it persists in a completion, project an interior point of the completion orthogonally in the Lorentz model to the complement of those nine normals. The projection adds a nonnegative combination of those normals because their Gram inverse is entrywise nonnegative. Every other outward wall has nonpositive inner product with each of them. The projection therefore remains on the interior side of every other wall, and its normalization gives the same finite vertex.

Let \(x_j\) be the tangent-space Klein coordinate of comparison vertex \(j\) in an orthonormal frame centered at \(v\). For a complete geodesic take the unit directions \(p,q\) from \(v\) toward its two ideal endpoints. The [distance identity](compact_stencil_actual_line.md) gives a necessary inequality for each comparison:

\[
 (1-p\cdot x_j)(1-q\cdot x_j)\le1-\|x_j\|^2.
\]

Put \(F=(p+q)/2\) and \(D=(p-q)/2\). One actual line supplies the following simultaneous semidefinite constraints by taking \(f=F, B=FF^\top, C=DD^\top\):

\[
 \begin{pmatrix}1&f^\top\\f&B\end{pmatrix}\succeq0,\qquad
 C\succeq0,\qquad \operatorname{tr}(B+C)=1,\qquad
 2 f\cdot x_j - x_j^\top Bx_j + x_j^\top Cx_j\ge\|x_j\|^2 .
\]

Take nonnegative weights \(\lambda_j\), \(A=\sum_j\lambda_jx_jx_j^\top\), and \(b=\sum_j\lambda_jx_j\). If \(A\preceq I\), summing the six rows and taking the trace pairing with \(C\succeq0\) gives

\[
 \operatorname{tr}A\le 1+2b^\top f-\langle I+A,B\rangle
 \le 1+2b^\top f-f^\top(I+A)f
 \le 1+b^\top(I+A)^{-1}b .
\]

The middle inequality uses \(B\succeq ff^\top\), and the last completes the square. Thus any positive lower bound on \(\operatorname{tr}A-1-b^\top(I+A)^{-1}b\) is an infeasibility certificate even after dropping the rank-one restrictions. The [initial six rational weights and certified pivots](../../results/compact_stencil_actual_line_20261226.json) give a lower bound of \(33/1000\). Simpler weights \((93,39,39,78,48,13)/100\) give a gap above \(1/100\) by exact arithmetic in \(\mathbb Q(\sqrt2)\). In particular the weighted contradiction can be scaled to \(0\ge1\). [Six-dimensional Gram calculation](compact_stencil_six_weights.md) · [Exact quadratic-field replay](../../results/compact_stencil_six_weights_20261226.json) · [Independent source review](compact_stencil_actual_line_review.md)

This excludes these fifteen walls at a transverse maximum in every compact completion and for every choice of the line. A chamber can have its transverse maximum at a vertex with different entering walls. The [global dimension-nine model](../../results/compact_distance_20261223/n9/threeSingletons1sdp/balanced2/result.json) still admits an exact rational point.
