# The exterior square of the two endpoint frames

Use the two actual endpoints, oriented cell mass and normalization of the
[diameter moment model](compact_diameter_pair.md). Let \(C_2(M)\) be the
matrix of two-by-two minors indexed on each side by increasing pairs.
For one observation write \(T=A^{-1/2}ZB^{-1/2}\). The physical identity
\(ZB^{-1}Z^{\mathsf T}=r^2 A+ff^{\mathsf T}\) and energy
\(f^{\mathsf T}A^{-1}f=1-r^2\) give singular values \(1,r,\ldots,r\).
The singular values of \(C_2(T)\) are all pairwise products of two of
these numbers, by applying the exterior square to a singular value
decomposition. Its largest singular value is \(r\). Congruence by
\(\operatorname{diag}(C_2(A^{1/2}),C_2(B^{1/2}))\) and integration
over one cell therefore give a necessary matrix inequality
\[
  \begin{pmatrix}
       \mathbb E[r]\,C_2(A) & \mathbb E[C_2(Z)]\\
       \mathbb E[C_2(Z)]^{\mathsf T} & \mathbb E[r]\,C_2(B)
  \end{pmatrix}\succeq0 .
\]
All integrals include the cell mass. A cross entry uses the difference
of **two recorded second moments**. Reversing the endpoints transposes
this cross block. The three unordered endpoint cells give three matrices
of order 72. No facet-count restriction enters the proof.

The parent emits first-order transport and contracted Gram identities,
and a moment matrix of order 101 in each cell. The exterior-square
test uses the same moment variables. The [pricing checker](../../scripts/check_compact_diameter_exterior_square.py)
reads their entries from the registered parent and evaluates these three
additional matrix inequalities at the saved constant-diameter point.
A negative rational direction gives a separating linear inequality in
original coordinates. Passing these inequalities concerns this point
and these matrices. The control uses the actual unit wall Grams at
vertices 32 and 33 of the compact eight-dimensional example. Its matrix
has order 56 and nullity seven, since exactly seven singular values of
the exterior square equal \(r\).
