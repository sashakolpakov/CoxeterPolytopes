# Positive reciprocal diameter in each pair

Use the two chosen diameter endpoints and the randomly oriented parent lift from the [two-endpoint formulation](compact_diameter_pair.md). In a pair cell the reciprocal diameter cosine \(r=\operatorname{sech}\Delta\) takes values in \((0,U]\) with \(U=1/11\). Write \(m,a,d,b,t\) for the cell integrals of \(1,r,r^2,r^{-1},r^{-2}\), respectively. The two new integrals exist in each genuine chamber because its diameter is finite. Summing \(t\) over the three cells gives the original parent's squared-cosh radius coordinate.

The Gram matrix of the vector \((1/r,1,r)\) and the Gram matrix obtained by integrating \((U/r-1)(1,r)^\top(1,r)\) are positive semidefinite. This gives
\[
\begin{pmatrix}t&b&m\\b&m&a\\m&a&d\end{pmatrix}\succeq0,\qquad
\begin{pmatrix}U b-m&U m-a\\ U m-a&U a-d\end{pmatrix}\succeq0 .
\]
Adding the principal block with entries \(m,a,d\) to the second matrix and dividing by \(U\) gives the positive semidefinite block with entries \(b,m,a\). Thus \(ab\ge m^2\), and the first matrix also gives \(mt\ge b^2\). For nonzero mass these imply \(t a^2\ge m^3\). At unit mass, the original squared-cosh coordinate is at least the inverse square of the mean reciprocal diameter cosine. When \(Ua=d\) the zero last diagonal in the second matrix forces \(Um=a\).

The original two-endpoint model and all its parent constraints remain part of this extension. At the two actual Bugaenko diameter endpoints the control verifies every new matrix entry using its geometric rank-one factor.
