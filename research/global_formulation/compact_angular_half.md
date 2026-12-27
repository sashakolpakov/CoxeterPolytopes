# Short edges up to the threshold one half

The [ordered length argument](compact_angular_order.md) can
use \(y=\tanh^2 L<1/2\). At a vertex \(p\), put \(I\) for its walls
and \(C\) for their inverse Gram. For an entering wall \(h\) write
\[
  u_i=-n_h\cdot n_i,\quad
  b=u^\top C u,\quad g=b-1,\quad
  w_i=(Cu)_i^2/C_{ii}.
\]
Here \(g=(-p\cdot n_h)^2\). A direction \(i\) acquires \(h\)
precisely when \(q_i=b-w_i<1\), by the Schur complement at the
retained walls. Equality would be parabolic. On each such mark
\(y_i=g/w_i\). Thus one mark below one half implies
\[
                         0<g<1-q_i,\qquad b<2.
\]
Retain every other mark of that wall, however long its edge may be.

## The possible contacts

This threshold leads to two cases, with no list of incident forests.

1. If two contacts are in the same old component, their contribution
   alone is at least \(\sqrt2\). Use a path between them and the
   all-ones test for the inverse as in the
   [smaller threshold](compact_angular_low.md). If there were no
   stronger bond on the cycle, its simple cycle submatrix with
   the two selected contacts would be parabolic. In the presence
   of a third contact, first choose a pair of minimum path length
   among contacts in a common component, so the path contains no
   other contact. The third contributes at least \(1/4\) more to
   \(b\), while deletion of any mark leaves at least \(1/2\).
   This contradicts \(g<1-q_i\). Thus there are exactly two
   contacts in all. Necessarily \(b<7/4\), so both labels are at
   most six by the all-ones test. A dihedral of label at least
   seven cannot have both contacts, since each would cost more
   than one even alone. Try every pair of nodes and both contact
   labels in the permitted range.
2. Otherwise each touched component contributes one contact. There
   are at most three. Four simple contacts give a parabolic
   star, and with a stronger bond the cost is at least \(5/4\)
   while the cost after any deletion is at least \(3/4\).
   An old dihedral of label six cannot have a simple contact
   by the parabolic triple. Anything larger than a simple
   contact costs at least two on that component. For old
   dihedrals of labels seven or eight allow a simple contact.
   For any higher label even the simple contact costs more
   than two. All other spherical types up to the ambient rank
   are available, with labels from three to ten, a common
   interval for the higher finite labels, and one for arbitrary
   disjointness. The last two intervals have squared contact
   greater than \(11/12\). Two such contacts would leave
   \(q_i>11/12\) and give \(g>5/6\), impossible. If there
   is one, it has greatest cost among the components, since
   \(g<b_{\max}/2\) requires the sum of all other costs to
   be less than \(1-b_{\max}/2\).

For a variable cost \(a\) and residual cost \(c\) retain
\(1-c<a<2(1-c)\). A zero-width interval cannot contain an
actual value since the variable contact was taken in an open
range, enlarged to a closed interval for computation. At a
partial list of costs, failure of \(g<b_{\max}/2\) persists on
adding another positive cost. Before pricing a list omit it
if the [exact test](compact_angular_affine.md) already finds a
parabolic principal submatrix using the contacts of labels at most
six on known components.

## Ordering the directions

If \(a\) is any one component's cost, put \(d_j=w_j/a\)
on it. The single-contact formula for \(d_j\) also follows
from the [path calculation](compact_angular_separation.md).
With two contacts use the defining formula for \(w_j\)
directly. The expression \(q_j=c+(1-d_j)a\) determines
compulsory, possible and excluded marks by intervals. On an
actual mark \(c<1\) and \(y_j=(1-(1-c)/a)/d_j\).
On a compulsory nonmark the other edge speed squared is at
least \(w_j/g\) by acuteness, using the reciprocal of that
same expression if \(c<1\). For untouched components use
the [positive return leg](compact_angular_legs.md).

Two distinct entering walls in this test have \(g_h g_k<1\).
Thus they meet, since
\[
 \sqrt{g_h g_k}=u_h^\top C u_k-n_h\cdot n_k.
\]
Try every partial matching of equal component types, including
all the placements of contacts and marks under the symmetries
of a type. The mixed term is the sum of contributions on matched
components. Its product test allows zero, every finite label
through ten and the closed interval for the higher labels.
For zero apply the [path condition](compact_angular_separation.md)
when there is only one match and each contact there is single.
Retain every uncertain choice. Exclude three compulsory simple
bonds and use the [unique close wall](compact_angular_unique.md)
also at this threshold.

The [checker](../../scripts/check_compact_angular_half.py)
then uses the common sorted bounds of the ordered length
argument. Each actual list is included, with repetitions permitted
whenever permitted by the same pair test. A compulsory nonzero
product gives \(g_hg_k\ge1/4\) as before. The calculation on the
known chamber matches actual contacts, marks, products and all
328 measured directions, and is separate from the unrestricted
inequalities in dimensions nine and ten. All prices concern
necessary conditions. Independent review is pending.
