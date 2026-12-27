# Projected face and cusp constraints

The numerical rank-58 recovery that reported 377 had 96 variables and 116,911 rows. Its exact completion used the local face theorems and the finite-vertex budgets. The dimension-57 SDP has 98,726 variables before reduction. Its new face-star variables carry geometric information, but the corner features see only some of it. Keeping 26 free feature potentials preserves the freedom to choose weights. It does not by itself recover the proof of the face lower bounds. [Rank-58 recovery](../../results/finite_volume_lp58_union_20261106/current_candidate_exact.json) · [Face theorems](https://github.com/sashakolpakov/CoxeterPolytopes/blob/4bf50d7630336a1908c29257bb24455668eb835b/arxiv/linear_programming_dimension_bounds/main.tex) · [Level-8 scope](../../results/global_operator_bound_search_heap_20261130T185423Z/level8_model/family_record.json)

## A single inequality on the quadrilateral feature counts

For a quadrilateral with cyclically numbered corners, let \(\eta_i\) indicate an ideal vertex and \(d_i\) indicate an edge between its two marked nodes in the **original** Coxeter diagram. This uses the original wall pair before projection to the face. Write \(Z_{4,i,2}\) for the mass of intrinsic atom 2 at corner \(i\), and \(L_4\) for integration over the quadrilateral population. Then

\[
 \sum_{i=0}^3 Z_{4,i,2} \ \ge\ L_4\!\left(\sum_{i=0}^3\eta_i d_i\right).
\]

At an ideal corner the varying simplex factor supplies the two marks. When \(d_i=1\), their distance in this affine component is one. Its ordinary affine weight is exactly one. Each such corner therefore contributes one unit of atom 2, and every other corner contributes a nonnegative amount. This counts the same incidences on both sides, including at nonsimple cusps. The affine rule for all sufficiently large components pays unit weight at distance one. The finite tables account for the small ranks and exceptional factors. This reasoning applies separately at every corner and in every dimension in the model. Taking the sum makes the row invariant under cyclic relabeling. The analogous finite-corner row uses atom 1 and \((1-\eta_i)d_i\). At distance one no same-component contextual mark occurs, and marks in the same component cannot activate a cross-component feature. [Corner definitions](https://github.com/sashakolpakov/CoxeterPolytopes/blob/4bf50d7630336a1908c29257bb24455668eb835b/arxiv/linear_programming_dimension_bounds/main.tex) · [Distance rules](../../scripts/finite57_literal_weights_audit_20261024.py) · [Original wall adjacency](white_profiles.py)

The dimension-57 level-5 global witness has quadrilateral slack \(-11808165617531/385000000000\). All four individual ideal-corner slacks are negative. If one pools the same ideal adjacency counts over *all* face sizes, the slack is \(8122697042559/10000000000>0\). Thus face size alone makes a measurable difference, even with all 26 global feature totals present. The single quadrilateral inequality strictly cuts the projection of level 5 onto its two scalar totals. It uses eight existing first or mixed moment slots in level 8. Later levels already remove this level-5 witness through other constraints, so its violation cannot decide independence at level 8. [Independently checked witness](../../results/global_shared_cusp_independent/result.json) · [Exact slacks and level-8 row](../../results/global_projected_quadrilateral_row_20261202.json)

The verified level-8 equality and face substitutions turn the eight entries into a homogeneous row with 203 nonzero coefficients. It survives these substitutions. Among 305,279 reduced scalar inequalities and PSD diagonal entries, none implies it by a single positive scaling and nonnegative constant slack. This test leaves combinations of inequalities and PSD multipliers open. The eight original entries are the simpler interface for a master problem. [Exact reduction test](../../results/global_projected_quadrilateral_reduction_20261202.json)

## Rank-58 control for the face interface

At dimension 58 let a single quadrilateral have projected Gram diagonal 1, consecutive entries −1/4, and opposite entries −3/2. Take all four time coordinates equal to 1/2. The spatial Gram is positive semidefinite of rank two, with kernel spanned by the constant and alternating vectors. The four angles are finite and nonright. Assign unit mass to the neutral group and its sole atom at every corner. This matches the common face's angle and flag moments at every corner, and the shared projected Gram satisfies the rank and sign tests.

The resulting face feature vector is four times the first coordinate vector. The manuscript's published weight in that coordinate is zero. The required charge is one. Thus the projected Gram and the per-corner feature interface alone do not imply the manuscript's quadrilateral estimate, even at its original dimension. This test concerns those local constraints. The additional marked-component, edge and global incidence equations would have to be checked to claim a feasible point of the complete model. The example also does not transfer a rank-58 face theorem to rank 57. [Corner groups and marginal equations](model.py) · [Base face domain](faces.py)

## Two linear cusp inequalities in existing coordinates

Let the ideal link have factor ranks \(r_i\ge1\), \(R=\sum_i r_i=n-1\), and put \(t=1/n\). Write \(X_r\) for a uniform variable on \(\{-r,-r+2,\ldots,r\}\) and \(S_r\) for the sum of \(r\) independent fair signs. Define \(u_r=\mathbb E|X_r|\), \(m_r=\mathbb E|S_r|\), and \(b=t\mathbb E|\sum_i X_{r_i}|\), with independent factors. The manuscript obtains this distribution from the link's product h-polynomial. The ideal-vertex allowance divided by the size of the link is \(3R/4-5b/(4t)\). An excessive height makes a positive incidence excess easier to achieve. [Ideal-link formula](https://github.com/sashakolpakov/CoxeterPolytopes/blob/4bf50d7630336a1908c29257bb24455668eb835b/arxiv/linear_programming_dimension_bounds/main.tex) · [Relaxed allowance](vertices.py)

For each radius the centered interval has at least as much binomial mass as uniform mass. Indeed, the interval consists of the largest binomial probabilities, and their average is at least the overall average. Thus the absolute values admit a common-quantile coupling with \(|X_r|\ge|S_r|\). Give the two magnitudes the same independent fair sign, and couple blocks independently. Then \(\mathbb E|X_r-S_r|=u_r-m_r\). The triangle inequality gives the upper bound below. For the lower bound, replacing one block by its coupled larger magnitude increases the expected absolute sum: conditionally on the other blocks with sum \(z\), averaging over its sign gives \(\max(|z|,a)\) at magnitude \(a\). Replace each block in turn. Hence

\[
m_R\ \le\ \mathbb E\left|\sum_iX_{r_i}\right|\ \le\ m_R+\sum_i (u_{r_i}-m_{r_i}).
\]

Put \(p_j=\binom{2j}{j}/4^j\) and \(g(j)=m_{2j}=2jp_j\). The absolute mean of the walk increases by its probability of being at zero at the preceding step. Thus \(m_{2j+1}=m_{2j+2}\), and \(g(j+1)-g(j)=p_j\) decreases. The affine upper bound \(g(j)\le p_{28}(28+j)\) holds for all nonnegative integer \(j\), by summing these increments on either side of 28. With \(\delta=1\) for even \(n\) and zero otherwise, this gives \(tm_R\le p_{28}(1+(55+\delta)t)/2\). Also \(m_R\ge m_{56}\) for \(n\ge57\).

For a stored fixed type \(T\), write \(U_T\) for its count divided by \(n\). For each of the four long affine families write \(U_T,V_T\) for its count and rank sum divided by \(n\). All long ranks are at least 25, so \(u_r-m_r\le(r+1)/2-m_{25}\), using \(u_r\le(r+1)/2\) and monotonicity of \(m_r\). Combining gives two scalar rows per parity with no auxiliary coordinates,

\[
 m_{56}t\ \le b\ \le
 \tfrac12p_{28}\bigl(1+(55+\delta)t\bigr)
 +\sum_{T\ \mathrm{fixed}} (u_{r(T)}-m_{r(T)})U_T
 +\sum_{T\ \mathrm{long}} \left(\tfrac12V_T+(\tfrac12-m_{25})U_T\right).
\]

These pointwise rows integrate against the existing ideal-vertex measure. They cover every admissible product link in either parity throughout \(n\ge57\). All coefficients are rational. At dimension 57 a link with 56 rank-one factors gives equality on both sides. The current ideal-height envelope admits an unscaled height of 32/5 there. This tests local strictness using a formal cusp population. A global test must also respect the other occupation measures and incidence equations.

The saved level-5 global witness satisfies both integrated cusp rows strictly. The exact run checked the rational cusp population, the rank-58 Gram and neutral corner moments, and 1,881 marked edges in the stored finite and affine types. Its global tests use the frozen witness and model from the independent verification record. [Checker](../../scripts/check_projected_cusp_and_face_rows_20261202.py) · [Run](../../results/global_projected_quadrilateral_row_20261202.json)

## How to compare the next families

Use the rank-58 face and vertex certificates as controls for which projections of the manuscript argument a proposed master recovers. Record the premises of each transfer before carrying it to rank 57. Start with the feature totals and the face and vertex incidence terms that enter the certificate. For the candidate above, preserve just the additional quadrilateral total of the mixed indicator. Local Gram or classification arguments can justify rows in those coordinates. Retain the disaggregated face states locally when needed to derive a further cut.

At a fixed dimension one comparison maximizes the incidence excess with the number of two-faces scaled to one, replacing the existing excess normalization. Homogeneity and positivity of the two-face count imply that an excess above zero is equivalent to feasibility of the current normalized system. An upper bound of zero certified on the relaxation suffices to exclude the dimension. For a comparison on level 8, use the same projected coordinates and normalization before and after the proposed row. An exact witness of negative row slack in the parent proves strictness. A checked nonnegative lower bound on its slack proves redundancy. Bounds straddling zero leave that question open. The positive excess can survive a strict cut. No new level-8 feasibility decision follows from these diagnostics.
