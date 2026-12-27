# Exact component energies in dimension nine

Use the centre and farthest vertex of the [strict finite-radius model](compact_nine_strict.md). Its surviving occupations are supported on the frames \(D_9\) and \(E_8+A_1\). For old unit normals \(n_i\) with Gram matrix \(G\), let \(f_i=\langle x,n_i\rangle\) for the single tangent displacement \(x\) in the parent. If \(S\) is a connected component, its orthogonal projection of \(x\) is \(\sum_{i\in S}(G_S^{-1}f_S)_i n_i\). The component energy is therefore \(f_S^\top G_S^{-1} f_S\). This uses the same normalized tangent displacement in the parent component data and in every frame moment. [Component variables](compact_distances.md) and [frame variables](compact_wall_flow.md)

Let \(Q_F\) be the integral of \(ff^\top\) against the occupation in frame \(F\). Every old Gram in these two frames has diagonal one and entries zero or \(-1/2\) elsewhere. Thus the inverse coefficients are rational. With \(Q_{F,S}\) the corresponding principal submatrix, the three original component energies satisfy

\[
 E_{D_9}=\operatorname{tr}(G_{D_9}^{-1}Q_{D_9}),\quad
 E_{E_8}=\operatorname{tr}(G_{E_8}^{-1}Q_{E_8+A_1,E_8}),\quad
 E_{A_1}=(Q_{E_8+A_1})_{8,8}.
\]

The last index uses the zero-based frame order. The full energy of either frame equals the sum of its component traces by orthogonality. Each trace identity is linear in the shared moments and holds pointwise for any actual chamber. Integration therefore preserves it for averaged occupation data. The construction checks every coefficient against the archived flow table and multiplies the exact inverse by the unit-normal Gram in the flow numbering. The known compact eight-dimensional chamber independently checks the full energy and each one-dimensional projection in the Lorentz model.

All original support, incidence, finite-radius and PSD constraints are retained. Solving the strengthened model and reviewing its geometric assumptions are separate from verifying these identities.
