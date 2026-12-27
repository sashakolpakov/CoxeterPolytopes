# At most one close wall

Here is a dimension-independent argument for the [short-edge test](compact_angular_tiny.md).
It also controls walls measured directly from the vertex.
Take a vertex \(p\) of a compact hyperbolic Coxeter chamber.
For a wall \(h\) missing \(p\) write \(g_h=(-p\cdot n_h)^2\),
the squared hyperbolic sine of its distance to the wall.
Call \(h\) close if
\[
     g_h\le1/4 \qquad\text{or}\qquad
     \tanh L_i\le1/2\ \text{on an edge acquiring }h .
\]
**At most one wall is close.** In particular, every short
edge at \(p\) belongs to the same group simplex. All labels and
all disjoint distances are allowed in the statement.

## The old components

Write \(I\) for the incident walls, \(G\) for their Gram,
\(C=G^{-1}\), \(u_i=-n_i\cdot n_h\) and \(g=g_h\). Put
\[
  1+g=u^\top C u,\qquad w_i=(Cu)_i^2/C_{ii}.
\]
A mark of \(h\) is an index \(i\) whose edge acquires \(h\).
It is characterized by \(w_i>g\), in which case
\(\tanh^2 L_i=g/w_i\). Equality \(w_i=g\) would give a
parabolic Gram after deleting \(i\), impossible by compactness.
See [the wall calculation](compact_angular_legs.md).

For a close wall \(g\le1/3\), every positive contact is a mark,
and each old component \(T\) has at most one such contact \(x\).
For the short-edge condition these are the first estimates of
[the short-edge calculation](compact_angular_tiny.md#why-the-label-range-is-small).
For \(g\le1/4\) use \(w_i\ge u_i^2\) and the very same path argument
excluding two contacts. Write \(b_T=u_x^2 C_{xx}\) for the cost of
a touched component. The principal minor inequality gives
\(\max_{i\in T} w_i=b_T\). Consequently
\[
   \sum b_T=1+g\le4/3,\qquad
           g\le1/4\quad\text{or}\quad 4g\le\max b_T.             \tag{1}
\]
In particular this argument applies before any knowledge of which
components are present at the vertex.

Suppose two distinct walls \(h,h'\) are close. Denote the second
column by \(u'\). The normal decomposition gives
\[
    \sqrt{gg'}=-n_h\cdot n_{h'}+u^\top C u'\le1/3.
\]
The first term is zero by the Coxeter gap. Thus the two lists
of touched components have a common member \(T\). In any such
component the two contacts \(x,y\) are distinct, since marks
are disjoint. In particular \(b_T\ge1/3\) on each side.

A label at least ten at a contact on a common component is
impossible. Its squared cosine exceeds \(8/9\), so \(C_{xx}<3/2\).
The only nonsingleton possibility is a simple pair. But
\(b_T>32/27\) leaves no other contact, and \(w_y=b_T/4\ge g\).
At a contact outside a common component even label eleven, with
squared cosine greater than \(11/12\), gives \(g>1/4\) and
\(4g>\max b_T\), since the common component costs at least
\(1/3\). These arguments apply also to a disjoint contact.
A touched old dihedral of label at least six has cost at least
one. If there is any other touched component, deletion of
its contact would leave a nonspherical triple. If there is
none, both nodes of the dihedral are marks since the smaller
drop is at least \(3b_T/4\). There can then be no common
component. An attachment of label six is itself impossible,
since a simple neighboring bond gives an affine triple.
A stronger neighbor in the contacted component would give
cost at least \(3/2\). A second contact of label at least
four must, if on the common component, cost at least \(2/3\),
and if the six is on that common component its own cost is
at least one. The
bounds on the two large cosines used above follow for example
from \(\sin t<t\) and \(\pi<22/7\).

## Why the common part is a path

The connected tree made of \(h\) and its touched components
has a label at least five. Otherwise it would be spherical or
contain an affine subtree. To see this, first recall the
[simply laced tree test](README.md#why-the-remaining-chamber-is-flag).
Two double bonds give an affine path by taking two consecutive
ones and the path joining them. One double bond and a fork
give the affine subtree from the bond to the first fork
with two additional leaves at the fork. In the remaining
path split at the double bond. The two simple paths of ranks
\(a,b\) give squared coupling
\(2ab/((a+1)(b+1))\) after clearing the other nodes.
If this is at least one, the arms contain lengths two and
three, for which it equals one. This proves the assertion.

No common component contains a five. For \(I_2(5)\) the drop
on deleting the other node is at least
\((1/\sin^2(\pi/5)-1)/4>1/3\). In \(H_3\) only one inverse
diagonal is at most \(16/3\), in \(H_4\) none is. Indeed
with \(a=\cos^2(\pi/5)=(3+\sqrt5)/8\), the three diagonals
on the path with labels \(5,3\) are \(3/4,1,1-a\) divided
by \(3/4-a\). Extension at the last end by a simple bond
changes its value \(c\) to \(c/(1-c/4)\) and adds a diagonal
\(1/(1-c/4)\), without decreasing the others.

At a common component either the contact is itself at least
five or some other branch \(F\) supplies that label. In the
first case \(C_{xx}\le4/(3a)<12/5\). In the second case
\(F+h\) is spherical by deleting \(x\). It is a dihedral,
\(H_3\) or \(H_4\) with \(h\) at an end. Its cost is at least
\(a>13/20\). Thus \(b_T<3/5\), since otherwise \(g>1/4\)
and the largest cost is at most \(4/3-3/5<1\), contrary to
(1). So the attachment in this second case is simple and
again \(C_{xx}<12/5\). The same holds at \(y\).

For convenience, the only ways to have two distinct nodes with inverse diagonals
below \(12/5\) in this family are
* a simple path with the two ends, allowing also the middle of \(A_3\),
* the double pair, or
* two leaves of \(D_4\).

Indeed in \(A_d\) the diagonals are \(2i(d+1-i)/(d+1)\).
In \(B_d\) they are \(2i\) for \(i<d\) and \(d\) at the short end.
In \(D_d\) they are \(2i\) before the two final leaves,
both \(d/2\) there. The four diagonals on \(F_4\) are
\(4,12,12,4\), by path elimination. A larger fork with two arms of length at
least two has a \(D_5\) with each specified leaf on a short
arm after truncating that leaf's arm to length one. Restoring
that arm cannot lower its terminal diagonal because
\(1/(1-c/4)\ge c\). A nonterminal node other than the middle
of a simple triple has a rooted subdiagram with diagonal at
least \(12/5\) by a four-node path or the centre of a fork.
All these comparisons increase inverse entries upon extension.

Except for contacts at opposite ends of a simple path each
listed pair has \(C_{xy}\ge1\). A heavy attachment gives a
mixed term at least \(\cos(\pi/5)/2>1/3\). With two simple
attachments (1) gives \(g,g'\le1/4\), since each common cost
is at least \(1/3\) and less than \(3/5\). A mixed term of at
least \(1/4\) therefore requires equality, \(C_{xy}=1\)
and \(g=g'=1/4\). One of these two nodes has diagonal two,
hence its branch costs \(1/2\). The remaining \(3/4\) must
be one heavy branch, since it costs more than \(13/20\).
In a dihedral this requires the excluded label six. For a path
\(H_3\) or \(H_4\) including the attaching node, the cost is
one minus the reciprocal of the inverse diagonal at its end.
Neither path has an end diagonal four. This excludes equality.

A common \(A_2\) cannot have an attachment of label at least
five. Its cost \(b_T\ge4a/3\) is maximal and \(w_y=b_T/4\),
so (1) forces \(g\le1/4\). If the other attachment is simple
then \(g'\le1/4\) as well, whereas the mixed term is at least
\(\cos(\pi/5)/3>1/4\). Two heavy attachments give more than
\(1/3\) directly. For a path of rank at least three a heavy
attachment costs at least \(3a/2>39/40\). A second common
component would then give \(g>37/120\) and \(\max b_T\le1\),
violating (1). Finally, if all common attachments are simple,
two common components and a separate heavy branch cost more
than \(2/3+13/20\), again violating (1). There is exactly one
common component, a path with the two contacts at opposite ends.

## The conjugate test

The normals of \(I,h,h'\) have a singular Gram, since there
are \(n+2\) of them. The untouched blocks are nonsingular.
We show that an algebraic conjugate of the remaining block is
positive definite. All cosines involved are in a cyclotomic
field. On roots of unity use the exponent \(u\) satisfying
\[
 u\equiv3\pmod{20},\quad u\equiv3\pmod{14},\quad
 u\equiv3\pmod{16},\quad u\equiv5\pmod{18}.
\]
These are compatible and prime to their moduli. Take an
automorphism of the field of roots of order the least common
multiple of these four moduli, treating \(1/2\) as rational.
For labels \(5,7,8,9\) the conjugate cosines have absolute
value less than \(1/2\). For ten the squared cosine becomes
\((5-\sqrt5)/8<1/2\). Only the touched block need be conjugated.

Eliminate the branches on either side of the common path.
On a side with a heavy attachment to that path the other
branches cost less than \(4/3-4a/3<1/2\) altogether, so they
are simple paths attached simply at an end, unchanged under
conjugation. For a simple attachment to the common path,
a separate branch supplies the heavy label. As noted above
it gives a dihedral, \(H_3\) or \(H_4\) including the attaching
node. In the conjugate the cost is less than \(1/2\). For
the exceptional paths this follows also by comparison with
a simple path using absolute values. If there is a further
branch, (1) and the costs force the heavy branch to be a
single node with label five, and the extra branch a singleton
with simple attachment. Indeed \(g>1/3+13/20+1/4-1=7/30\),
the largest cost is at most \(3/4\), so \(g\le1/4\). This leaves
less than \(2/3\) for the heavy branch and less than \(1/3\)
for the other. Their conjugate costs then sum to
\((3-\sqrt5)/8+1/4<1/2\). Every eliminated branch is positive
definite, by the same path comparison.

What remains is the common path extended at its two ends by
\(h,h'\). Each terminal diagonal is strictly larger than \(1/2\),
the interior diagonals are one and the bond magnitudes are
at most \(1/2\). The quadratic form dominates half the sum of
the squared consecutive differences of the absolute coordinates,
with strictly positive extra terms at both ends. This contradicts
singularity and proves the claim.

The [prism family](compact_angular_tiny.md#why-a-larger-cutoff-needs-care)
has two different outside walls with \(g=x/4,1/(4x)\),
where \(x\) tends to one from below. Thus no larger constant
works in every dimension.

The [separate arithmetic test](../../results/compact_agtiny1_data_20261223.json)
checked only the short-edge version in dimensions up to ten.
The argument above requires independent geometric review.
