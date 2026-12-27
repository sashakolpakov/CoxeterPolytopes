# Fourth moments on the same two conditional edge intervals

At the marked endpoint let $w_i=\tanh(L_i/2)$, $t_i=\tanh L_i$ and $h_i=\operatorname{sech}L_i$. Each of the eight original angular states for an ordered pair $i,j$ is a measurable subset of the endpoint occupation. Its 25 coordinates form the matrix

\[
 B_{ab}=\int_{\rm state} b_a(w_i)b_b(w_j)\,d\mu,
 \qquad b=(1,t,h,t^2,th).
\]

These are unnormalized integrals. In particular $B_{00}$ is the state mass. [Angular state definitions](compact_joint_angles.md)

The whole table has an exact rational change of basis. With $k=0,1,2,3,4$, the five functions $w^k/(1+w^2)^2$, in order, are

\[
 (1+h)/2-t^2/4,\quad (t+th)/4,\quad t^2/4,\quad
 (t-th)/4,\quad (1-h)/2-t^2/4.
\]

Writing their coefficient matrix as $C$ gives $Y=CBC^{\mathsf T}$. Thus $Y_{ab}$ is the integral of $w_i^a w_j^b$ against the positive measure $d\mu/[(1+w_i^2)^2(1+w_j^2)^2]$ on this state. Clearing the denominator in $b$ gives the five polynomials $1+2w^2+w^4,2w+2w^3,1-w^4,4w^2,2w-2w^3$. The checker multiplies their coefficient matrix by $C$ and verifies the identity matrix over the rationals.

Use the stored rational bounds $l_i\le w_i\le u_i$ and put $g_i(w)=(w-l_i)(u_i-w)$. For each $e,f\in\{0,1\}$ let $v$ contain the monomials $w_i^a w_j^b$ with $0\le a\le2-e$, $0\le b\le2-f$. The matrix

\[
 \int_{\rm state}
 \frac{g_i(w_i)^e g_j(w_j)^f\,vv^{\mathsf T}}
 {(1+w_i^2)^2(1+w_j^2)^2}\,d\mu
 \succeq0
\]

has order 9, 6, 6 or 4. Entrywise expansion uses only $Y_{ab}$ with $a,b\le4$. The double localizer tests a square of a bilinear polynomial weighted by both interval factors on the same occurrence. These four tests apply to every complete conditional table. For $D_9$ the bounds come from the marked endpoint support. The $B_9$ tables use $[0,1]$ and have zero mass under the registered two-type endpoint lift. [Half-edge support proof](compact_half_edge_support.md)

In the original zero-based table for $D_9$, axes 0 and 2, state \(\mathrm{right}\) is exactly the tilted-third event. The two shared-wall labels are disjoint subevents of this state, with known masses $a_4,a_5$ and known edge times on both axes. Subtract their pointwise integrands, using the same $a_4,a_5$ in all four matrices. The resulting matrices are integrals over the complement of those labels **within this state**. The labels also occur in state \(\mathrm{left}\) for the pairs $(1,3)$ and $(2,4)$. On these events the first-axis time is known. Its marginal has moments $B_{a0}$ and density $d\mu/(1+w_i^2)^2$. Both univariate matrices of orders three and two permit the same subtraction. The checker uses the original bivariate table on the two latter pairs. [Incidence and shared marginal identities](compact_d9_mask_angle_gluing.md) · [Two algebraic atoms](compact_d9_shared_opening_atoms.md)

For an atomic integrand $A_m$, directed interval arithmetic supplies rational matrices $L_m\preceq A_m\preceq H_m$. A symmetric matrix of entrywise errors $E$ about a rational centre is bounded in quadratic form by the diagonal matrix of its absolute row sums, since $2|x_i x_j|\le x_i^2+x_j^2$. Subtracting $a_4H_4+a_5H_5$ therefore gives a lower matrix whose exact rational LDL check can certify the complement. A negative rational direction after subtracting $a_4L_4+a_5L_5$ yields a necessary affine inequality in the stored coordinates and an exact negative price at this point. A positive verdict concerns the stated matrix tests. A full representing measure on the box or a compact chamber requires further conditions.
