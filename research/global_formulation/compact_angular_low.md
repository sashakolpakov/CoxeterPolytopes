# Paying for several groups with short edges

This test uses a higher threshold than the [one-wall lemma](compact_angular_unique.md).
Fix \(T=1/3\) or \(2/5\), and write \(t_i=\tanh L_i\). For a group
with at least one \(t_i^2<T\) record just the old components touched
by its entering wall \(h\) at the vertex. Use \(u,g,w_i\) as in that
lemma. Each record uses
\[
    g<T\max w_i,\qquad 1+g=u^\top C u<1/(1-T).
\]
Only the touched components enter either calculation. At most
four nodes are marks, by the [simplex argument](compact_angular_groups.md).
The other components need no prescribed types or ranks.

## The contact alphabet

There is normally one contact per touched component. Here is the
only exception. On a shortest path between two contacts, using
the vector of ones in the variational formula for the inverse
gives at least \(\sqrt2\) for the cost, since an all-simple
cycle is parabolic. An internal stronger bond gives at least
\(1+1/\sqrt2\). Indeed the residual \(u-G\mathbf1\) has
two entries at least \((\sqrt2-1)/2\) on that bond and the
two-node inverse already gives the additional amount
\(2((\sqrt2-1)/2)^2(2+\sqrt2)\). All other residuals on
the path are nonnegative. The cost is already too large.

For a simple path of rank \(d\ge2\) with one stronger contact
the minimum is obtained at labels three and four. It equals
\(\sqrt2+(\sqrt2-1)^2d/(2(d+1))\), at least
\(1+\sqrt2/3\). A label above four would give at least
\(2\cos(\pi/5)\) by the vector of ones. Two stronger contacts
would give at least \(2\sqrt2-1\). In the only remaining case,
deletion of the short mark must leave contact cost
\(q<1-3g/2\le1-\sqrt2/2<1/3\). Thus the node with the
double contact is deleted and the node with the simple contact
must be isolated after this deletion. In particular \(d=2\).
Even one additional node attached at the other end increases
the inverse cost by at least a quarter of the square of the
corresponding entry of \(Cu\) on the pair, exceeding the
remaining budget. Any additional contact would cost at least
\(1/4\). The resulting simple pair with contacts four and three
is retained for \(T=2/5\). For \(T=1/3\) even a residual
\(q\ge1/4\) gives \(g<3/8\), impossible in this case.

There are at most three distinct contacted components.
Four simple contacts would give an affine star. With a stronger
one and at least three others, deleting one node leaves \(q\ge3/4\)
while \(g\ge1/4\), also impossible. The old types are all
spherical types up to the ambient rank. For an old dihedral with
label six a simple attachment gives an affine triple. For a label
at least eight even a simple contact costs at least
\(1/(4\sin^2(\pi/8))>5/3\). A label seven therefore takes just
one more letter, with a simple attachment.

On each component allow all nodes up to symmetry and the labels
three through ten. Also take an interval for every higher label
and a continuous interval for a disjoint contact. Both have
squared weight above \(11/12\), so at most one interval occurs
and it has the largest cost. Its cost \(b\) obeys
\(1-c<b<(1-c)/(1-T)\) when the other costs total \(c\).
The upper inequality follows from \(g<Tb\).
Only outward bounds are used. Partial sums of costs and ranks
may be dropped if they already exceed the budget. If even the
largest contact cost times \(T\) is no greater than \(g>0\),
adding further positive costs cannot restore the strict inequality.
Singular principal subsets over the small field are excluded as in
the [one-wall test](compact_angular_affine.md).

## Pair test

Use the [mixed product comparison](compact_angular_tiny.md#adding-contacts-and-matching-occurrences).
For \(T=1/3\) the two entering walls must be orthogonal since
\(\sqrt{gg'}<1/2\). For \(T=2/5\) the only other possible negative
product is \(1/2\), since \(\sqrt{gg'}<2/3\). Try both products
and every partial matching of equal component occurrences with
disjoint compulsory marks. The matching must give the required
mixed product and its combined rank must fit. Uncertain tests
retain the pair. Two records both forcing a close wall are
incompatible. Three records forcing all three mutual products
to be \(-1/2\) give a parabolic triangle. These comparisons
remain necessary when the same record occurs several times.

## Total price

Let \(f\) be an increasing function of the squared speed. Fix
\(T\le x\le1\). Give each direction the baseline \(f(T)\).
For each recorded group \(s\) bound the following signed
deficit on its marks \(J_s\) from above,
\[
        D_s=\sum_{i\in J_s}(f(T)-f(\min(x,t_i^2))).
\]
On possible marks of uncertain status discard any negative
charge. Every group with no record has only nonpositive charges.
Separately lower bound the total
\(\sum_i [f(t_i^2)-f(x)]_+\) at the whole vertex, obtaining one
bound \(G_s\) for each chosen record. Use the known speeds on
compulsory marks and the [leg bounds](compact_angular_close.md#prices-and-measurements)
on unmarked nodes. A direction known to be unmarked satisfies
\(t_j^2\ge w_j/g\), and on an untouched component use the common
positive leg estimate. An undecided mark need contribute nothing
to \(G_s\).

If \(\mathcal S\) consists of the records with positive upper
deficit at a vertex, the loss from \(nf(T)\) is at most
\[
                    \sum_{s\in\mathcal S} D_s-\max_{s\in\mathcal S}G_s
\]
with the bounds just described and zero for the empty set.
Fix a threshold chosen among the computed gains, retain only
records with gain no larger than that threshold and maximize
the total upper deficit over pairwise compatible choices.
Each occurrence consumes its compulsory marks, at least one.
Retain records in nonincreasing index order, allowing a repeat
only after a successful self test. Keep the remaining mark budget,
the set of possible next records and the subsets forced to meet
each earlier choice by a simple bond. Delete forbidden triangles
using the last information. Subtract the threshold and take the
largest result over thresholds and zero. The actual list occurs
at the threshold of its largest gain, so this procedure gives
an upper bound. It is an exact recurrence over group prices and
does not prescribe or reconstruct any ambient vertex forest.

For each of \(f(u)=u,\sqrt u,\tanh^2(\tfrac12\operatorname{artanh}\sqrt u)\)
round values down on the common grid, allowing a unit of the grid
in each subtraction. Compare with the same global observations as
in the [one-group prices](compact_angular_close.md). The calculation
itself tests scalar inequalities, independently of an LP solver.
