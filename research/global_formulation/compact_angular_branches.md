# Removing one retaining wall

Let \(S,R\) be the sides and retaining walls of a maximal simplex
of dimension \(a\ge2\). Its [projected Gram matrix](compact_angular_completion.md)
is \(A\). The [intersection identity](compact_angular_intersection.md)
says more than the existence of two obstructions. For **each**
\(r\in R\) the intersection of \(S\cup(R-r)\) is empty.
This gives a useful inequality on each component separately.

## A rank-one test

Let \(D\) be the component of \(R\) containing \(r\), \(C=G_D^{-1}\)
and let \(B\) consist of the negatives of the products of the
sides with \(D\). Put \(b=B C_{*,r}\). On deleting \(r\)
the projected matrix becomes
\[
                       A' = A+ b b^\top/C_{rr}.
\]
This follows by taking the Schur complement of the single
coordinate in the inverse. There is a minimal empty intersection
among the remaining walls, so the full Gram still has a negative
eigenvalue. The retaining block is positive definite and therefore
\(A'\) has a negative eigenvalue. Each proper principal submatrix
of \(A'\) is positive definite. Both \(A\) and \(A'\) thus have
negative determinant. The determinant identity gives
\[
                   b^\top(-A^{-1})b<C_{rr}.                     \tag{1}
\]
The conditions for all the nodes of \(D\) involve only \(D\),
its contacts with the sides and the small common matrix \(A\).

Use lower bounds on the numerator of (1) and an upper bound
on its denominator. Indeed \(b\) is nonnegative and the
[common inverse bounds](compact_angular_covariance.md)
are entrywise nonnegative. All bonds on a component touching
the sides have label at most five, by sphericity after side
deletion. A component missing the sides altogether has
\(b=0\) and does not need a label.

## The component counts at the different vertices

A component touching the sides gives a record consisting of
its spherical type and, for each contact, the side, node and
bond label. One side can have only one contact with a given
component since all proper subsets of sides give forests together
with \(R\). Use the lexicographically first record over the
automorphisms of the component. At the vertex missing \(h\),
the same record occurs with the contact to \(h\) erased, unless
no contact remains. The latter record is invisible there.

These projected multisets are available from the
[connected marked components](compact_angular_completion.md)
of that vertex. In each component erase all marks and keep each
remaining component with its original contacts. If there are
several possible components for a marked block, take the minimum
and maximum of each multiplicity before adding over blocks.
This gives lower and upper demands at the deletion \(h\).

Every full record can be recovered from a record at deletion
zero by adding at most one contact to side zero. The label and
node of this contact, up to automorphism, already appear at
another deletion since there are at least three sides. Include
also records with only this contact. Test every visible projection
against its upper demand. Then test (1) for the full record.

The final test subtracts one record at a time from the remaining
multiplicities, charging its rank once. Choose a still unsatisfied
lower demand, and try every compatible record consuming a unit
of that demand. Reject negative remaining capacities or rank.
The answer depends only on the remaining capacities and rank
budget, so the recurrence can reuse earlier answers. It retains
only possible sums of ranks and numbers of components. Whenever
the lower demands are met and the upper demands differ, allow
arbitrary remaining rank and component count within the budget.
With identical margins every visible component has already been
counted, since each is visible at some deletion. The remaining
rank \(d\) allows from one to \(d\) untouched components if
\(d>0\), and zero if \(d=0\).

An actual chamber supplies a choice at every step, regardless
of which unmet demand is chosen. Hence an empty set of counts
excludes the completion. The calculation uses no specified
vertex forest. It makes no realization claim for the surviving
counts.
