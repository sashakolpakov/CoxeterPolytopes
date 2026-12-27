# Following the edge leaving the marked facet

These are pointwise comparisons in the [existing LP](linear_program.md).
All directions refer to the same original linear functional. The
complete family, the alternative for every unresolved band and the
26 free potentials are unchanged. The inequalities and their
implementation require source review.

## A second direction of the proposed wall

Use the notation of the [turn calculation](gale_prices.md#following-the-same-wall-to-the-next-vertex).
At an actual vertex \(q\), the new wall in its positive scale is
\[
 zw=s q-\sum_k (R C_{ik}/\ell_i+z V_k)n_k,\qquad s=R t>0 .
\]
Its spatial slope in every direction \(j\) is
\[
 A_j=(R C_{ij}/\ell_i+z V_j)/\ell_j .
\]
The true closing wall on axis \(i\) differs from every known exterior
wall in this test. Each of those has strictly smaller slope than time
on \(i\).

When \(A_j>s\), the new wall closes direction \(j\) too. Indeed its
positive definite extension of the retained normals follows by
projecting the wall to the edge plane. The squared norm there is
\(A_j^2-s^2>0\). The entire set therefore meets by the
[acute projection argument](known_frontier.md). A different known
wall closing this direction excludes the candidate. The edge
tangent is \(s/A_j\). If \(A_j<s\), the actual closer is different.
Taking its scalar product with the new wall and using inverse
positivity after deleting \(j\) shows that the step is at least
\(A_j/s\). Equality \(A_j=s\) is impossible by compactness or the
same shadow comparison with the actual closer.

On an interval take any lower bound \(r_j\) for
\(\min(A_j/s,s/A_j)\), using zero if positivity cannot be certified.
The point of tangent \(r_j\) on the actual edge gives
\[
 F(q)-r_j F(U_j)\le\sqrt{1-r_j^2}.
\]
For a certified closing direction the upper row
\(F(U_j)\le (s/A_j) F(q)\) follows from the positivity of the new
wall height and the nonnegative contribution from the retained
normals. A direction of strict closure and one of strict nonclosure
have distinct opposite walls, so the [two-axis comparison](endpoints.md)
applies. At a maximum on a marked facet use these comparisons for
directions retaining the mark. Each compared point is on the
corresponding actual edge or in that two-face, and so it satisfies
every wall inequality.

## Crossing the mark

Choose a greatest wall \(d=n_m\), \(F(d)\ge b>1/\sqrt 8\), and
maximize \(F\) on its facet at the original vertex \(p\).
Write \(F'=F/F(p)\) and \(a=F'(d)\). Take any tested vertex \(q\)
on the facet. Write \(H=F'(q)\), \(Y=F'(U_m)\). Then \(H\le1\),
\(Y\ge a\), every point of the chamber satisfies \(F'\le a/b\),
and every unit wall satisfies \(F'\le a\).

The half-edge proof applies also at \(q\). If \(2Y/H\le t_m\),
evaluate \(F'\) at tangent \(2Y/H\) on that actual edge. With
\(X=Y/H\) this gives
\[
 b(1-2X^2)/\sqrt{1-4X^2}\le a/H\le X .
\]
This would imply \(b^2\le1/8\) by
\((1-2X^2)^2-8X^2(1-4X^2)=(1-6X^2)^2\).
Thus \(t_m H\le2Y\) is a valid closed row.

Use the complete [disjunction for the new wall](turn_projection.md)
with \(i=m\). The far endpoint now lies off the marked facet.
Use \(P\le za/b\) for its scaled height, and \(0\le W\le za\)
for the new scaled wall height. Apply the same factor \(a/b\)
to the right side of every global point and pair comparison there,
including those for the shorter segment and the shadows at the far
endpoint. A homogeneous row keeps its zero right side. The mark
is one of the original incident normals at \(q\), so each such row
is still linear in the incident heights before transport. At \(q\)
the other directions retain the sharper comparison on the facet.

The [implementation](continuation_lp.hpp) projects the bands back
to the original coordinates only when the set of alternatives is
complete. The [marked calculation](facet.hpp) may skip this test
entirely. The [eight-dimensional control](example.hpp) uses a
measured lower bound for the released height, and tests an edge
only when the real new wall is no higher than the released one.
The original maximum is global in this control, so all three
required inequalities hold. No new height estimate in dimension
eight is needed.

## Interchangeable leaves

For the marked test on an isolated node, take two other leaves
with the same unique neighbour and identical bond to it. Their
transposition preserves the full old Gram and fixes the mark. There
is no other orientation condition in this test. Choose the order
in which the reciprocal parameters of the two actual opposites
satisfy \(y_1\ge y_2\), where a finite opposite has parameter one.
The reciprocal definition uses the same incident Gram and contact
column after permutation. A shared opposite has just one parameter.
This relabelling makes no symmetry assumption on the chamber.
For independent intervals it only raises the first lower endpoint
to the second lower endpoint or lowers the second upper endpoint
to the first upper endpoint. The control checks both retained
endpoints on the measured example. This orientation is confined
to the marked calculation. It is never applied to an ambient
subdivision with numbered leaves.
