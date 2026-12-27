# One distinguished component for the angle and length estimate

This test is for the compact cases with only labels two and three
at meeting walls, as in the [least dimension argument](README.md#why-only-two-unrestricted-dimensions-remain).
It uses the same global angle price and edge weight as the
[Schur inequality](compact_angular_schur.md). The local estimates
allow a different support for each vertex. To test one choice
of global prices they must cover **every** vertex with that
choice. Independent successes with incompatible prices cannot
be combined.

Distinguish one component \(T\) of largest rank \(r\), breaking
ties arbitrarily. Write \(k=n-r\). For directions \(i,j\) in
different components the polygon weight at their corner is
\(Z^2=H^2-X_i^2-X_j^2\). Its two squared side distances in
the [angular support](compact_angular_perspective.md) are
\(X_i^2/Z^2,X_j^2/Z^2\), in a suitable order. After deducting
the polygon charge, the resulting lower bound is
\[
               bH^2-(b+p)X_i^2-(b+q)X_j^2 .
\]
Use the same support for any two directions outside \(T\) in
different components. For a pair across \(T\) and the
complement, let it depend on \(i\) in \(T\).

Within each component the original lower bound, including the
[edge term](compact_angular_length.md), is of the form
\(a_UH^2+ f_U^\top B_U f_U\).
For the cross pairs involving \(T\) add \(k\sum_i b_i\)
to \(a_T\), subtract the terms \(k(b_i+p_i)X_i^2\)
from its quadratic, and subtract
\(\sum_i(b_i+q_i)\) times each \(X_j^2\) outside \(T\).
For the remaining cross pairs a component \(U\) of rank \(l\)
receives \(l(k-l)b/2\) on \(H^2\) and
\(-(k-l)(b+p)\) on each of its squares. Here \(p=q\).
This counts each pair exactly once.

The resulting lower bound at the vertex is
\[
                 A\delta+\sum_U f_U^\top(B_U+A C_U) f_U,
                 \qquad A=\sum_U a_U.
\]
For the distinguished component minimize \(A\) at the
given number of components and the remaining rank. For each
other possible \(U\), reserve that occurrence also before
minimizing. To compute each minimum, start at zero at rank
zero. At each step add every remaining type of rank at most
\(r\), and at each rank retain the least accumulated cost.
After the prescribed number of steps take the entry at the
remaining rank. This covers arbitrary multiplicities.

Require each of these minima to be positive. At each occurrence
replace \(A\) by the corresponding minimum and check the
matrix by positive pivots after rounding entries down.
The replacement and rounding can only decrease its quadratic
on nonnegative wall heights. With these checks the
\(\delta\) term gives strict positivity. The [arithmetic test](../../scripts/check_compact_angular_leader.py)
uses real approximations only to select rational supporting
planes. A reported open case means that the selected planes
have given no conclusion.
