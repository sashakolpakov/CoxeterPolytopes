# Fixed-nine semidefinite projection on the scalar endpoint coordinates

Start with the complete registered contact-Jung scalar model, including its original mass constraints, every scalar cone and all 26 free feature potentials. Retain its coordinates in order. Append the one full-model coordinate \(T=\mathrm{strict\_cosh\_squared\_radius}\). The scientific objective is feasibility. Every actual chamber has the two consistently chosen and uniformly oriented endpoint lifts from the [joint diameter construction](compact_diameter_pair.md). The squared norm at either end is \(1-r^2\), \(r=\operatorname{sech}\Delta\). The normalized scalar deficit \(D=1-\sum E_i\) is therefore \(r^2\), and \(T=\cosh^2\Delta\) gives the registered [strict radius block](compact_nine_strict.md)
\[
 \begin{pmatrix}D&1\\1&T\end{pmatrix}\succeq0 .
\]
At a true single chamber its determinant vanishes. In a convex occupation the integral is positive semidefinite and entails \(DT\ge1\). In particular \(D>0\) for any finite feasible assignment. The conditioning reference sets units only.

Use an affine entry of the original full model whenever every coordinate in it belongs to the retained variable set. Transfer every full equation whose coefficients meet this condition. For each original full cone whose entire matrix meets it, retain its complete positive semidefinite matrix. For every remaining cone, retain every supported diagonal and every two-by-two principal matrix whose two diagonals and off-diagonal are supported. When the entire principal matrix of the supported diagonal indices is known, use that complete matrix. A zero off-diagonal splits a two-by-two requirement into its two diagonal inequalities. Literal repetitions, or repetitions after removing variables already set to zero by individual inherited equations, have the same values on every scalar point. All positive semidefinite conditions transferred in this way are direct consequences of the registered full cone at the same chamber.

The two further projected [type-speed matrices](compact_type_speed_matrix.md) are
\[
 B(s)=\operatorname{diag}(2U_D-D_D/C,\,2U_E-D_E/C)+
       \frac{s}{C}\begin{pmatrix}1&-1\\-1&1\end{pmatrix},
 \qquad s=D_D,\ D_E,\qquad C=100/1101 .
\]
Add \(D_i\le C^2N_i\) for each endpoint type. These use the same component energies, mass and observed squared edge speeds as the scalar parent. Distinctness of the two physical dotted pairs supplies the mixed event's determinant. The smaller \(B(s)\) is necessary after projecting the first radius moments, and increasing \(s\) preserves positivity. [Endpoint-pair proof](compact_two_endpoint_pairs_review.md) · [Diameter cap](compact_jung_contact_gap.md)

The [registrar](../../scripts/register_compact_scalar_gram_projection.py) audits the complete source matrix inventory against the resulting cones and preserves the exact parent prefix for warm presolve. The projection gives a necessary fixed-nine model. Its feasible points can still fail to extend to the full moment model, while a verified infeasibility certificate on its scientific input would apply to its uniform chamber lift under the inherited geometric reductions.
