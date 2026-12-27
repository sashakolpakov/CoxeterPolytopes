# A common transverse vector for the two diameter frames

Consider the stored equal-time, fixed-diameter assignment. At either end
write \(A\) for the wall Gram, \(F\) for the nine direct axial heights,
\(E=1-r^2\) for their squared inverse-Gram norm, and \(H\) for the nine
heights of the transverse mark in this frame. Write \(a=b\),
\(k=a/(1+r)\), and \(V=a^2-r^2-k^2E\).

Condition on the two axial vectors \(F,G\), drawn independently from the
stored sphere law. Realize each frame's orthogonal projection on the
eight-dimensional space perpendicular to the diameter line, with Gram
\(A-FF^T/E\) and \(A-GG^T/E\) respectively. Independently rotate these
two frames by uniform orthogonal transformations in this **same** space.
Their relative rotation has zero mean and entry covariance
\(\mathbb E[O_{ij}O_{kl}]=\delta_{ik}\delta_{jl}/8\). These are precisely
the rotation moments used by the [existing joint normal-frame law](compact_transverse_ambient_grams.md).
Thus all existing moments of the old two-frame coordinates, including their
cross-Gram matrix, retain their values.

Choose one independent uniform vector of squared norm \(V\) in the common
space. At the first end put \(H=kF+\eta\), where \(\eta_i\) is its scalar
product with the projected normal of wall \(i\). Use its scalar products
with the second frame for that end's residual. Conditional on both full
frames the residuals have zero mean. Consequently their products with any
single old frame coordinate, including a cross-Gram entry, have mean
zero. At the first end,
\[
\mathbb E[\eta\eta^T\mid F]=(V/8)(A-FF^T/E).
\]
The same formula holds at the second end. The residual cross block has
mean zero after averaging the independent relative rotation. This gives
\(\mathbb E[HH'^T]=k^2\mathbb E[FG^T]\); assigning the same scalar noise
at both ends would give a different cross block. Geometrically, the
marked unit vector is fixed by its two equal endpoint time coordinates
and its common perpendicular component divided by \(r\). This construction
supplies endpoint moments. The full trial separately assigns the marked
wall heights and checks all the frozen constraints.

For the unit dual axis \(d\) used in the [Bessel rows](compact_endpoint_bessel.md),
write \(x=F\cdot d,\ y=H\cdot d\), interpreting the dot products in
the Euclidean tangent frame. At a fixed axial atom \(x\), \(y=kx+\xi\)
with \(\mathbb E[\xi]=\mathbb E[\xi^3]=0\),
\(\mathbb E[\xi^2]=v=(V/8)(1-x^2/E)\), and
\(\mathbb E[\xi^4]=12v^2/5\). The last identity is the fourth coordinate
moment of a uniform eight-dimensional unit direction. In particular the
expected determinant is \((7/8)V(E-\mathbb E[x^2])\). The fourth-order
registry entries follow by expanding the first four powers of \(kx+\xi\)
at each of the 52 stored axial atoms and averaging with exact rational
weights.
