# Rational directions from the full endpoint Gram matrices

Use the registered fixed-nine scalar and full semidefinite models with the same chosen diameter pair and uniform endpoint orientation. Every hypothetical compact chamber under their inherited reductions supplies both lifts. Their matching scalar names represent the same observables. For any original positive semidefinite block \(G(x)\) of the full model and any fixed rational vector \(v\),
\[
 \sum_i v_i^2G_{ii}(x)+2\sum_{i<j}v_iv_jG_{ij}(x)\ \ge\ 0 .
\]
If the resulting affine form involves only coordinates in the scalar model, it is therefore a necessary inequality on the original scalar variables. This projection uses the block of the registered scientific input before presolve. It also permits exact cancellation of coefficients of other variables within the displayed sum.

The [registrar](../../scripts/register_compact_scalar_gram_directions.py) appends up to six such inequalities to the scalar contact-Jung model. It selects distinct full blocks with strictly negative prices at the verified scalar maximizer, giving priority to directions that also cut the entire segment from the archived minimum point to that maximizer. It reconstructs the row directly from the original block and checks each claimed price at all three saved scalar points. The negative prices establish separation of those assignments. Other optimizers with the same deficit may remain.

Each selected row inherits its uniform lift from its named original full-model block and its source-bound local controls. The registrar checks the quadratic expansion on a rank-one Gram matrix and also compares direct matrix and scalar evaluation at the actual saved assignments. The original scalar variables, equations, all 26 free potentials and all parent cones are retained. The unchanged deficit objective is solved under the ordinary registration, exact reduction, replay, conditioning, preflight and original-coordinate primal/dual verification gates.
