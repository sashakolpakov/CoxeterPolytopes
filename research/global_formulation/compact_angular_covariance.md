# A Gram matrix of side heights

Fix any [completion](compact_angular_completion.md) on the sides
\(S\) of a maximal simplex of dimension at least two.
Continue using the projected normals **without normalization**.
Write \(A\) for their Gram and let \(f\) be the negatives of their
products with the projected centre. This is a nonnegative vector.
The projected simplex lies in the span of these normals since
the simplex is compact. For each completion take the matrix
\[
                          Q=\sum f f^\top/M
\]
over the occurrences with that completion. It is entrywise
nonnegative and positive semidefinite. Its order is at most five.
In particular the simplex calculations do not require an
independent distance variable for each vertex.

## All face heights from one matrix

The common squared height of the whole simplex is
\(-f^\top A^{-1} f\). For any nonempty \(J\subseteq S\),
the face with vertices indexed by \(J\) retains the side
normals \(B=S-J\). Its squared height is therefore
\[
                    Z_J=-f^\top A^{-1} f+f_B^\top A_B^{-1} f_B .
\]
The second term vanishes when \(B\) is empty. In the
[walk coordinates](compact_angular_groups.md) this means
\[
       w_\varnothing=\operatorname{tr}((-A^{-1})Q),\qquad
       w_B=\operatorname{tr}(N_B Q)\quad
          (\varnothing\ne B\subsetneq S),
 \qquad
       N_B=\sum_{D\subseteq B}(-1)^{|B-D|}[A_D^{-1}] .
\]
Brackets extend by zeros to \(S\) and the inverse of an empty
block contributes zero. Thus all corner and edge observations
are linear in the entries of a common matrix.

## Rational enclosures

Every entry of \(I-A\) is nonnegative. On a proper subset
the inverse expands in walks, so \(N_B\) sums exactly the
walks visiting the entire subset \(B\). In particular it is
entrywise nonnegative and increases if any entry of \(I-A\)
increases. The calculation evaluates the alternating sum
*after* putting all entries at the same endpoint of their
intervals. Taking a positive definite endpoint is checked
by exact elimination.

The constant term has the opposite monotonicity. The negative
inverse of the full Gram is entrywise positive by the dual
vertex argument in the [polar comparison](compact_angular_polar.md).
For matrices \(A_1\ge A_2\) entrywise with nonpositive inverse
entries one has
\[
           -A_1^{-1}+A_2^{-1}
                 =A_1^{-1}(A_1-A_2)A_2^{-1}\ge0
\]
entrywise. The sign of each computed inverse is checked directly.
No derivative or spectral gap is inferred from numerical samples.

For a triangle with a side bond of label at least seven,
the corresponding two diagonals are one. At the upper
endpoint of the bond its two by two principal Gram is singular.
Keep the lower bound on the corresponding two-node walk
and introduce an unrestricted nonnegative excess for that
one contribution. No other proper subset contains that bond.
When the full endpoint still has a nonpositive inverse, the
same comparison for the constant term continues to apply.
These choices keep the entire label tail.
