# All positions of one pair of entering walls

An occurrence of two entering groups at \(p\) specifies \(n+2\)
walls \(J\). Keep the [two contact lists](compact_angular_squares.md)
on every old component touched by either entering wall. Consider
the two domains of the [paired model](compact_angular_margins.md),
now taking their union and requiring the two entering walls to
meet with label at most six. Leave all other pairs to the previous
inequalities. The group records in this union determine the
direct labels on the observed part of \(J\), including the
labels of all noncontacts.

The graph of nonorthogonality on \(J\) has one component
containing both exterior walls \(h,w\). Indeed if they were in
different components the mixed product identity would give
\(\sqrt{g_hg_w}=0\). This component is indefinite. Every other
component is orthogonal to it and consists of old walls. Deleting
two indices to obtain a vertex must delete them both from the
indefinite component. Otherwise the common
component of size \(r+2\) retains at least \(r+1\) normals
in a space of signature \((r,1)\), where \(r\) is the rank
of the old touched components. Thus the
untouched components are the same at every represented vertex.
Their labels, ranks and even their number need not be specified.

## Recovering the other vertices

Use the [omission graph](compact_angular_gale.md) on \(J\).
Its edges signify vertices of the chamber. The original edge
\(hw\) is the distinguished position. For an edge sharing a
node with it one needs only the marks of the other node.
For two old indices \(i,j\) retain \(S=I-\{i,j\}\).
The two by two [Schur test](compact_angular_squares.md#one-determinant)
on the exterior pair after eliminating \(S\) is necessary and
sufficient for \(ij\) to be an edge. Use it for **all** pairs
in the touched components, including pairs that did not give
a corner at the original position.

At every edge \(ij\) determine the new two contact lists on
the spherical complement, identifying symmetries on each
component simultaneously for both lists. Let the record be
\(r_{ij}\). Either group may now have just one mark or none.
The directions acquiring \(i\) are precisely the other neighbors
of \(j\). The list of records, with multiplicity, must be the
same when recovered from any one edge. In particular any
necessary single or paired test applicable at another edge
also applies to this occurrence of \(J\).

In particular each new group with two or more marks occurs
in the [multiple group catalogue](compact_angular_shared.md).
Indeed all labels in the touched part are at most six, and
no omitted wall meets an untouched component at a nonright
angle. The [simplex completion](compact_angular_completion.md)
therefore has no side bond outside the small field. At every
original catalogue entry the check requires a unique touched
component for each slot, up to the allowed symmetries. Thus
the contact data at a new position must occur verbatim in
that catalogue. The [leg](compact_angular_legs.md) and
[singular subset](compact_angular_affine.md) tests may discard
such an occurrence only by a necessary condition.

Write \(N_r\) for the number of positions with a given record
in this list. If \(r\) occurs once in a chamber, all positions
in the list occur for that same set \(J\). Conversely every
position carrying this record gives the same list since only
untouched components have been forgotten. Thus, grouped by
this list, the total ordinary weight at \(r\) is proportional
to \(N_r\). The same is true of the projection weight on the
untouched components. There is no connectivity requirement on
the omission graph. Each set \(J\) is counted once even when
several positions are in both domains of the parent calculation.

## The distances are fixed

A single exchange along an edge with squared speed \(u\)
has \(\cosh^2 L=1/(1-u)\). For a position omitting two old
walls, write the two by two Schur matrix above as
\[
        K=\begin{pmatrix}1-a&-\gamma\\-\gamma&1-b\end{pmatrix}.
\]
The squared norm after projecting the original vertex \(p\)
off the newly retained walls, with reversed sign, is
\[
 \cosh^2 d(p,p_{ij}) =
  1+\frac{g_h(1-b)+g_w(1-a)+2\gamma\sqrt{g_hg_w}}{\det K}.
\]
Indeed \(p\) is already perpendicular to \(S\) and its products
with the two remaining normals are
\(-\sqrt{g_h},-\sqrt{g_w}\). These products are unchanged by
clearing \(S\). The resulting timelike projection normalized
to square minus one is \(p_{ij}\), which proves the formula.
The mixed product is known in the same field. At record \(r\)
let \(k_{rs}(d)\) count the positions of type \(s\) at distance
\(d\) from this position. Counting in reverse gives
\(N_r k_{rs}(d)=N_s k_{sr}(d)\).

## Charging every position of a simplex

Fix a maximal simplex of dimension \(a\), including an edge on
no triangle when \(a=1\). The union \(K\) of the walls at its
vertices has size \(n+1\). The spherical deletions are exactly
its \(a+1\) vertices by the
[intersection criterion](compact_angular_intersection.md).
For an additional wall \(w\) take \(J=K\cup\{w\}\), and
let \(N\) denote neighbors in its omission graph. Then
\(\deg w=a+1\). Put
\[
             k(w)=\sum_{j\in N(w)}(\deg j-1).
\]
At the position \(wj\) there are \(\deg j-1\) directions
acquiring \(w\). Every direction outside the simplex at each
of its vertices acquires exactly one wall outside \(K\).
Consequently
\[
                   \sum_{w\notin K} k(w)=(a+1)(n-a).
\]
The identity holds with all labels and without size limits
on the total number of walls. It follows that even a position
where \(w\) has no marks may be charged the fraction
\(k(w)/((a+1)(n-a))\) of that position's weight for this
simplex. Multiplying by the vertex weight precedes summation.
Using only the observed \(J\)'s gives an inequality because
the charges are nonnegative.

The [check](../../scripts/check_compact_angular_represented.py)
uses all observed pairs with the required finite labels in
the known eight-dimensional chamber and the full star
identity at every measured maximal simplex. The recovered
multiplicities and distances are compared to original
vertices and rays. These are local consistency checks.
