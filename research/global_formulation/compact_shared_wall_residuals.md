# A rational SDP for one wall closing two edges in dimension nine

At a marked diameter endpoint of type $D_9$, let $M$ be the occupation of the event that one wall closes edges two and three. On this event the two possible labels on the second old wall are 4 and 5. Each determines all three edge lengths. Take $a_4,a_5$ to be the occupations of the two labels in the same endpoint measure. They are nonnegative, and $a_4+a_5=M$. An endpoint of another type contributes zero to all three variables. This construction inherits the fixed dimension-nine domain, the conditions on its diameter endpoints and the original occupations. [Lengths and classification](compact_d9_shared_opening_atoms.md)

For each of the 33 moment matrices or principal submatrices in the [shared-wall derivation](compact_shared_wall_laws.md), let $B$ be its total integral and $B_m$ its pointwise value on the indicated event with label $m$. Positivity of the integrand on the complement gives

\[
B-a_4 B_4-a_5 B_5\succeq0.
\]

The scientific input uses rational symmetric lower bounds $L_m\preceq B_m$. To obtain one, take a symmetric rational approximation $C$ to $B_m$. Bound the absolute error in each entry by a symmetric nonnegative rational matrix $E$ using outward interval arithmetic at the algebraic edge lengths. Set $d_i=\sum_j E_{ij}$ and $L_m=C-\operatorname{diag}(d)$. For every real $x$,

\[
\left|x^\mathsf{T}(B_m-C)x\right|
\le\sum_{ij} E_{ij}|x_i x_j|
\le\sum_i d_i x_i^2 .
\]

Thus the registered blocks $B-a_4L_4-a_5L_5\succeq0$ hold for every actual occupation. The two label masses are shared across all 33 blocks. Rounding weakens the constraints by a certified amount. The separate scalar row uses a directed lower bound on one quadratic form of the original algebraic matrices. It remains valid regardless of the rational approximations used for the full matrices. [Generator](compact_shared_wall_residuals.py)
