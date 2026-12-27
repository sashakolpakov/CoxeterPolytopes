# Strict finite radius in the nine-dimensional flow SDP

Take a hypothetical compact hyperbolic Coxeter nine-polytope. Choose a strict interior centre sufficiently close to a diameter endpoint as in the [distance comparison](compact_walls/projections.md#choosing-one-centre-near-a-diameter-endpoint), and one farthest vertex. Apply the [parent flow lift](compact_wall_flow.md) to this same centre, vertex and collection of actual opposite walls throughout. The original variables, equations, positive semidefinite blocks and all 26 unrestricted feature multipliers are retained. All facet counts and finite dihedral labels allowed by the parent remain in scope.

The [archived threshold-one comparison](../../results/compact_energy9galea15_20261225.json) accounts for 29 of the 31 possible incident types from the parent rank reduction. It uses the [marked height cap](../../results/compact_mr9h420v7_data_20261225.json) and the stated lower-dimensional radius and wall-projection inputs. For any of these 29 types the comparison requires energy at least one, whereas an actual finite vertex has energy strictly below one. Thus the selected maximum belongs to one of the other two types, \(D_9\) or \(E_8+A_1\). The exact coverage and marked tables are replayed against the recorded source versions at registration. The geometric derivations and their inherited premises remain subject to review.

The actual parent measure puts its entire unit of mass on the marked vertex. The masses of the two remaining types therefore sum to one. Each coordinate local to an eliminated type is an integral against a zero measure, including its first and second moments. The component counts and energies of every component other than \(D_9,E_8,A_1\) also vanish. Averaging actual lifts preserves these linear identities. They concern only the selected maximum.

Write \(E=\sum_T E_T=\tanh^2 R\), where \(R\) is its distance from the chosen centre. Introduce one real variable \(t\) and require
\[
    \begin{pmatrix} 1-E & 1 \\ 1 & t\end{pmatrix}\succeq0 .
\]
For the actual lift take \(t=\cosh^2 R\). Its determinant vanishes and both diagonal entries are positive. Conversely, a feasible matrix has \(1-E>0\), because a zero diagonal entry of a positive semidefinite matrix forces its entire row to vanish. This formulation needs no positive uniform lower bound on \(1-E\).

A verified infeasibility certificate for the frozen original model would therefore exclude dimension nine conditional on the geometric reductions. A feasible point would describe the allowed moments. The preparation reference provides coordinate scales for conditioning. Its feasibility is incidental to its use. The dimension-eight regression checks the radius identity at the known chamber's actual maxima. The dimension-nine support restriction depends on its separate coverage proof.
