# The first three coordinates at order four

Keep the [order-four frame](compact_d9_prism.md) with
\(A=(2\sqrt2+3)/\sqrt2\), \(B=\sqrt{5/2+2\sqrt2}\), and write
\(w=(x_1,x_2,x_3)\) for the first three orthonormal coordinates
of the actual Klein vector. Let \(S=\sum w_i=\sqrt3 X_3\).
No new farthest vertex is chosen. The [projection at \(Z\)](compact_d9_pure_leaf_chord.md#bounds-in-the-plane-of-the-two-leaves)
applies irrespective of the leaf openings. Indeed \(Z\) and the
last six coordinate vectors span the orthogonal complement of the
three retained normals. The negative square of the projection of the
normalized centre is
\((A-BS)^2-\sum_{i=4}^9 x_i^2\le.285\).
As the total energy is less than one, this gives
\[
        (A-BS)^2+w^\mathsf T w\le1+.285 .
\]
This applies also on the interior sequence by the same projection,
six-dimensional radius estimate and comparison with the original
maximum. In particular \(S>1.45\), as in the cited calculation.

Since \(A^2=1+3B^2\), completing the square gives
\[
 (w-\mu{\bf1})^\mathsf{T}(I+B^2{\bf1}{\bf1}^\mathsf{T})
                 (w-\mu{\bf1})\le.285,\qquad \mu=B/A .
\]
For every real three-vector \(v\), putting \(t=\sum v_i\), we obtain
\[
 v\cdot w\le\mu t+\sqrt{.285(v\cdot v-\mu^2t^2)}.
\]
This is Cauchy using the inverse matrix \(I-\mu^2{\bf1}{\bf1}^\mathsf{T}\).
The selected support directions in the [worker](compact_d9_four_radius.inc)
are fixed integers. Omitting the remaining directions only weakens the
test. The additional two-wall comparison uses
\(f=F(n_2),\,g=F(W_2)\). These walls meet at order four, so
the [seven-face projection](compact_high_second_hub.md#notation-and-two-bounds)
gives \(f^2+(\sqrt2 g+f)^2\le.2\). The worker uses Cauchy in this
two-dimensional disk. The identity
\(W_2=(bp+a d_2+e_3)/\sqrt2\) in the prism notation gives \(g\).

These comparisons apply without assumptions on any of the other
openings. All regional restrictions are on the same actual point,
with the fixed orientation of the original worker. A test on just
one numbered leaf makes a statement only for that numbered leaf
in this orientation. Independent author review is pending.
