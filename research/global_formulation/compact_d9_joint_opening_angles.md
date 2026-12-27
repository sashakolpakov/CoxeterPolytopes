# A common angular test for every finite second opening at a D9 diameter end

Use orthonormal tangent coordinates based at the D9 end. The inward
unit edge duals at the first seven nodes are the normalized prefix
sums of the first seven coordinate basis vectors. The two leaf
directions have their first eight coordinates equal to \(1/3\) and
their last coordinate equal to \(\pm1/3\). Thus the common diameter
vector \(H=rq-p\), with \(\|H\|<1\), has nine ordered coordinates
\(H_1\ge\dots\ge H_8\ge |H_9|\). The checker verifies the entire
eleven-wall Lorentz Gram matrix on each finite opening before using it.
[Second-wall classification](compact_d9_opening_rows.md)

The known old and entering walls give both lower and upper height
inequalities on \(H\). The [compulsory fourth point](compact_d9_compulsory_face_probe.md)
adds its own diameter inequality, and the [retained spherical frame](compact_d9_retained.md)
gives the half-edge comparisons on every remaining direction. Let
\(V=N+W-hp\) be the spatial part of the two-wall sum on the finite
ridge. The whole-ridge estimate supplies \(H\cdot V\ge h-Bs\).
Its individual wall estimates are \(-rq\cdot N,-rq\cdot W\le
B\sin(\pi/m)\): the nonnegative N and W heights have joint quadratic
norm \((a^2+2\gamma ab+b^2)/\sin^2(\pi/m)\le B^2\). [Ridge bounds](compact_d9_second_bond_gap.md)

A further finite set of necessary inequalities comes from the same
eleven known walls. Project \(p\) or one omitted wall normal Lorentz
orthogonally away from a spherical subset \(S\). This adds a
nonnegative combination of the normals in \(S\), because the inverse
Gram is entrywise nonnegative. The projected \(p\) is timelike and
satisfies every other facet inequality. For a projected omitted normal
\(T\) of timelike norm, the original omitted facet inequality holds
as well, since the product with \(T\) equals the squared norm of its
projection. Such a point is future pointing by its pairing with an
interior point. After normalization each point \(Y\) lies in the
compact chamber and yields \(H\cdot Y_{\rm sp}\ge Y_0-1\).
This includes arbitrary facets outside the eleven-wall configuration.
The generator uses only elliptic projection sets and may discard extra
valid ones, including nonisolated heavy bonds at orders four and five.
[Compulsory projections](compact_d9_unbounded_length.md)

At least one of the last three directions must meet its lower
threshold from the [three-pair argument](compact_d9_third_edge_cap.md).
Impose each alternative in turn on the same \(H\) and all preceding
inequalities. Write the resulting linear rows as \(A_i\cdot H\ge b_i\).
A nonnegative rational multiplier vector with
\(\sum_i\lambda_i b_i>\|\sum_i\lambda_i A_i\|\) excludes that
alternative by Cauchy–Schwarz. Numerical optimization proposes
multipliers in nine tangent coordinates. The checker verifies each
positive gap with directed real-ball arithmetic on the original
algebraic rows. Excluding a finite order requires valid certificates
for all three alternatives. A surviving alternative supplies no
polytope realization.
