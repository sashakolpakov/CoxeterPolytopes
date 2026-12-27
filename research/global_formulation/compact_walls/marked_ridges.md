# One height on the marked facet and its multiple bonds

This is a conditional price in the [marked facet calculation](projections.md#a-maximum-on-the-facet-of-greatest-height).
It applies to all compact chambers in dimensions nine and ten. The
scientific input remains the [distance program](linear_program.md), with
all 26 free prices. Only a fully covered test may supply a height cap
for the original vertex comparison. The inputs and the deductions here
require independent review.

Fix the original normalized linear functional \(F\). Choose a unit
wall \(d\) maximizing \(F(d)\), and a vertex \(q\) maximizing \(F\)
on this facet. Suppose \(b\le F(d)\), with
\(.354\le b\le .55\). Set \(H=F(q)\), \(a=F(d)/H\).
The [single-wall estimate](../compact_marked_wall.md) gives \(a<11/20\)
at the maximum **on the facet**. We have \(0<H\le1\) and \(aH\ge b\).
In particular the two normalizations continue to refer to a single
centre. Use the full original Gram at \(q\). In the coordinates of
\(F/H\), write \(e_T\) for the squared norm on each component \(T\).
Their sum is strictly below one. The component containing \(d\)
contributes at least \(C_{dd}a^2\), by inverse positivity, where
\(C\) is the inverse incident Gram.

Consider any **other** component consisting of an isolated dihedral
pair of label at least four. Its two normals define a compact
Coxeter face of dimension \(n-2\). On the whole chamber \(F\le1\),
and the original centre projects to this face by inverse positivity
and the wall inequalities. The squared length of the projection of
the original centre vector onto the normal plane is \(H^2e_T\).
If the original vector has negative square \(-\delta\), the
projected timelike vector has square \(-(\delta+H^2e_T)\).
Its normalization is a centre on the face. The inherited radius
bound \(B=4/5\) for dimension seven or \(17/20\) for dimension
eight gives \(\delta+H^2e_T\le1-B\). Consequently
\[
          a^2\ \ge\ b^2\max\{1,e_T/(1-B)\}.
\]
The marked facet itself need not be Coxeter. The argument uses no
assumption on the ground field or the number of walls.

Take the complete [marked domain](../../../scripts/check_compact_marked_scope.py),
including its prior exclusion of old labels from 46 on. The new
[check](../../../scripts/check_compact_marked_heavy.py) keeps both
alternatives for the least unmarked dihedral. In thousandths use
90 for a least one and 267 for all others, or 230 for a least one
and 250 for all others, with the old-label lower bounds in either
case. These are the [unmarked comparisons](projections.md#which-diagrams-to-test)
and the [unbounded-label estimate](projections.md#a-six-dimensional-comparison).
In each alternative replace \(e_T\) on the right by its lower
bound for each eligible pair and take the largest resulting bound
\(A\) for \(a^2\). If \(A\ge (11/20)^2\) the alternative is
impossible. Otherwise add \(C_{dd}A\) to the lower bound on the
unmarked total in that alternative. A sum of at least one also
excludes it. An occurrence with a tie may use any least pair.
Discard a domain only when every alternative has been excluded.
All remaining cases require direct facet comparisons over all
possible closing labels, including the unbounded tails.
