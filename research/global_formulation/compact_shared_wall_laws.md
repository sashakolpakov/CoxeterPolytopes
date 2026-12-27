# One wall closes the second and third edges at a marked $D_9$ vertex

Use the diameter-endpoint measure of the fixed dimension-nine model, with the same normalization on its wall masks and edge lengths. Number the three long-stem axes from one, as in the [opening proof](compact_d9_opening_rows.md). Let $M$ be the event that one wall closes exactly edges two and three. Its occupation is the original coordinate `flow_D9_wall_6_0_mass`. Every occurrence has one of two labels $m=4,5$ on the second old wall. Its three edge lengths are then fixed. Put $g=\cos(\pi/m)$ and $D=4g^2+4g+1/2$. Their hyperbolic tangents are

\[
t_1=\frac{2g+1}{\sqrt{2D}},\qquad
t_2=\frac{1}{\sqrt{2}\,t_1},\qquad
t_3=\frac{\sqrt{6D}}{4g+3}.
\]

The wall contact calculation and the orthogonality giving $t_1t_2=1/\sqrt{2}$ are in the [two-label derivation](compact_d9_shared_opening_atoms.md). In particular the same label determines all three lengths on each occurrence. Let $a_4,a_5$ be their nonnegative occupations, so $a_4+a_5=M$. These numbers must serve simultaneously in the following matrices of the registered model.

* In each of axes one, two and three take both order-three Hankel localizers of the half-tangent. For each ordered pair among the three, also take both mixed time localizers and their interval-weighted versions. Their integrands are positive semidefinite pointwise. The univariate and mixed polynomial identities are in the [support derivation](compact_half_edge_support.md).
* For the first and third axes take the full nine-by-nine conditional square on the `right` class. For axes two and four and axes three and five take the three-by-three first-axis principal submatrix on the `left` class. On $M$, the first opposite is pure and the second and third are tilted, so all three conditional observations include $M$. The two marginal submatrices use only the measured length at the second or third axis. [Conditional class proof](compact_d9_mask_angle_gluing.md)

Write $B$ for such an original matrix and $B_m$ for its evaluation on one occurrence with label $m$. Integrating the positive semidefinite integrand on the complement of $M$ gives

\[
             B-a_4 B_4-a_5 B_5\succeq0 .
\]

For a hypothetical compact nine-polytope the $a_m$ come from the chosen endpoint itself, followed by the original occupation averaging. All other endpoint types contribute zero to these $D_9$ observables. There is no tail or facet-count assumption. The [checker](../../scripts/check_compact_shared_wall_laws.py) reads all 33 indicated submatrices from the original scientific input. It evaluates each $B_m$ with 256-bit outward ball arithmetic. It either verifies all residual matrices at one common rational allocation by interval elimination, or extracts bounds on that allocation. For a rational vector $q$, certified rational floors $b_m\le q^\top B_mq$ give the original-coordinate inequality $q^\top Bq-b_5 M\ge(b_4-b_5)a_4$. Two incompatible bounds exclude the supplied point from this lift. Floating point is used only to propose test vectors. Satisfying these finitely many necessary conditions does not imply compact completion.

## The two marked $E_8+A_1$ links

There is a separate exact inequality on an actual edge with the labelled incidences of the two marked Conway links. In the original flow ordering the $E_8$ diagram is the chain $0,1,\ldots,6$ with 7 attached to 4. Removing 1 gives $E_6+A_1$, plus the exterior singleton 8. This is the unique deletion giving $E_6+2A_1$. The reversal of the first five indices in the [component map](compact_wall_flow.py) sends this released axis to the parent component index 3.

The [two-link Schur complement](compact_conway_transverse_strip.md) gives $\cosh L\ge7+3\sqrt5$ on this labelled event. If $m$ is its mass and $s$ its integral of $\operatorname{sech}L$, the exact inequality has rational semidefinite form

\[
 \begin{pmatrix}13m-4s&3m\\3m&m-4s\end{pmatrix}\succeq0 .
\]

Indeed the smaller eigenvalue is $7m-4s-3\sqrt5\,m$, and $1/(7+3\sqrt5)=(7-3\sqrt5)/4$. The complementary occurrences supply the rest of the edge occupation and of its hyperbolic secant, namely $N_{E8}-m$ and $N_{E8}-2Y_{E8,3}-s$. The full registered sphere-supported assignment has $N_{E8}=Y_{E8,3}=0$, so the two-link inequality and both complement identities admit the all-zero extension there. A separate $E_8+A_1$ vertex selected as a transverse maximum has its own measure. Its occupation cannot be identified with that of a diameter endpoint without proving the marks coincide.
