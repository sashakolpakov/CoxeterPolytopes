# A common label for all 33 shared-wall residual matrices

Take the fixed nine-dimensional compact chamber, diameter endpoints and their oriented endpoint occupations from the [parent projection](compact_scalar_gram_projection.md). At a marked endpoint of type $D_9$, restrict its measure to the event that one wall closes edges two and three. Its mass is $M$. The [shared-wall classification](compact_d9_shared_opening_atoms.md) splits this event into the two labels 4 and 5. Their masses obey $a_4,a_5\ge0$ and $a_4+a_5=M$. Every occurrence counted with label $m$ supplies the same three prescribed edge lengths in each of the 33 matrix integrals. At other endpoint types these three masses vanish.

For each directed pair of distinct axes $i,j$ used here, put $w_i=\tanh(L_i/2)$ and $t_j=\tanh L_j$. The original three mixed coordinates are the integrals of $t_j w_i^k/(1+w_i^2)^2$, for $k=0,1,2$, over the whole marked $D_9$ occupation. The low, high and interval constraints on this pair use those same coordinates. Four additional directed pairs supply twelve coordinates absent from the parent. [Conditional moment definitions](compact_conditional_moments.py)

Let $B$ be one of the original 33 principal moment matrices. Its integrand $B_m$ on the event of label $m$ is determined by the three edge lengths. The matrix integral over the complement is positive semidefinite. With the certified rational lower matrices $L_m\preceq B_m$, this gives

\[
B-a_4 L_4-a_5 L_5\succeq0 .
\]

The same two masses occur in every matrix. Registration reconstructs both atoms, the 66 interval bounds and all 33 original rational matrices. The variables of these matrices, the source equalities directly involving their newly required coordinates and the other source coordinates of those equalities are retained. The projection includes every newly supported full cone and every newly supported order-one or order-two principal submatrix. Exact duplicates are identified using the parent's explicit zero-coordinate equations. [Rational matrix bounds](compact_shared_wall_residuals.md)

The typed reciprocal constraint uses the two oriented endpoint masses $m_i$, their reciprocal squared-diameter moments $d_i$ and $T=\mathbb E[\cosh^2\Delta]$. Each of the three unordered endpoint cells supplies two endpoint contributions, each weighted by one half. Adding the congruences of their original reciprocal matrices and substituting the five original marginal identities gives

\[
\begin{pmatrix}T&m_D&m_E\\ m_D&d_D&0\\m_E&0&d_E\end{pmatrix}\succeq0 .
\]

The parent retains its separate two-by-two cone with unit off-diagonal enforcing positive total deficit at finite $T$. These constructions commute with taking convex combinations of actual chamber data. [Original reciprocal lift](compact_diameter_reciprocal.md)

For the previous projected feasible point the archived Farkas combination uses label-five nonnegativity, one diagonal of the third-axis residual and the allocation equality. The common masses cancel, leaving a negative rational value in parent coordinates independent of $T$. This excludes that point even after varying the reciprocal lift. A dimension-nine exclusion would require an original-input infeasibility certificate for the freely reoptimized model and verification of the geometric lift.
