# One opposite at several vertices

This is a pointwise refinement of the [edge LP](turn_projection.md).
All variables refer to the original farthest vertex and the original
centre. The conclusions apply to arbitrary compact hyperbolic Coxeter
polytopes in the two ambient dimensions tested here. The number of
facets, the field of definition and the types of the other vertices
are unrestricted. Source review is pending.

## An exact example with three Gale coordinates

In a test at \(D_9\), number the chain \(1,\ldots,7\) and join \(8,9\)
to \(7\). Consider the following **conditional** Gram data. The old
walls are \(N_i\). In each list the entries are the negatives of
scalar products of unit normals. Unlisted contacts of the four new
walls are zero. Write \(c=\cos(\pi/8)\), \(l=\sqrt2 c\).

| Wall | Contacts with old walls | Other contacts |
|---|---|---|
| \(W_1\) | \(c\) at 1 | \(l\) with \(W_5\) |
| \(W_3\) | \(c\) at 3 | \(l\) with \(W_5\) |
| \(W_4\) | \(1/2,1/\sqrt2,1/2\) at 1, 4, 5 | |
| \(W_5\) | \(1+1/\sqrt2\) at 5 | as above |

The [exact calculation](../../../scripts/check_compact_d9_gale_projection.py)
scales \(N_5\) by \(\sqrt2\) and \(W_1,W_3\) by \(1/c\). All entries
then belong to \(\mathbb Q(\sqrt2)\). Project off the last four old
walls, a \(D_4\). The projected \(N_5\) now has square one. Orthogonal
elimination preserves every relation on the remaining normals, with
the coefficients of the four eliminated normals recovered uniquely.
The nine remaining normals have rank six, so three coordinates suffice
for their Gale transform, as in
[McLeod, §§2–4](https://arxiv.org/pdf/2608.02894v2).

For each five-element set take the other four Gale rows. Their
alternating \(3\times3\) minors give the candidate relation. A
strictly positive relation up to overall sign is necessary at every
finite vertex. Indeed its four coefficients are the positive slacks
of the other walls, and the five incident normals are independent.
The finite test uses the positive definite Gram on the five incident
walls as well. This check matters. Before projection 32 additional
complements pass the strict sign test without positive definiteness.

In the five-dimensional section the
[exact result](../../../results/compact_d9galeid_20261225.json)
gives 21 finite vertices, 48 edges with both endpoints known and
nine sets of four walls with only one known endpoint.
The incidence sum is \(21\cdot5=2\cdot48+9\).
The faces supported on \(N_2,N_5,W_5\) are already closed in the
section. Each open edge needs a further wall, and several of them
may need the same wall. In particular the displayed Gram cannot be
used as a complete chamber.

On the edge retaining \(N_1,W_1,N_3,W_3\) together with the terminal
\(D_4\), the unknown opposite must be perpendicular to both order-eight
pairs. Joining even one member of either pair with a simple bond
would cost at least \(1/(4(1-c^2))>1\) in its Schur complement.
On \(D_4\) the alternatives are no contact or a single simple bond
to one of the three leaves. The central inverse diagonal is four
and the leaf diagonals are two. A second bond creates a cycle.
These necessary conditions hold without fixing the product with
the dropped wall. The calculation below uses the same principle
without assuming this particular Gram or rounding a dotted distance
to it.

## A lower contact bound from the same projection

Use the [Gale LP coordinates](gale_prices.md) at the maximum.
Suppose a new wall is first on a ray with positive coordinates on
\(I\) and zero coordinates on \(S=I^c\). It must meet the walls
in \(S\). Let \(D=G_{SS}^{-1}\), \(b_j=u_j/\ell_j\) and
\(\rho=1/s\). In the projected space its spatial vector has the form
\[
 v'=\sum_{i\in I}u'_i U_i,\qquad
 u'_i=u_i-\ell_i\sum_{j\in S}(G_{iS}D)_j b_j\ge0 .
\]
On these released coordinates the products \(a_i=U_i\cdot v'\)
are unchanged. Thus both bounds for \(Q'-a_i^2\) in the
[Gale price](gale_prices.md#a-small-lp-on-the-same-wall) hold with
\(Q'=\lVert v'\rVert^2\) and \(u'\) in place of \(Q,u\).
The inequality between correlations is inherited by restriction.

A trial slope \(L\) on a ray of squared norm \(B\) gives
\(Q'\ge g=\max(1,L^2/B)\), by Cauchy and positivity of the last
pivot for the retained face. Now
\[
 1+\rho^2=Q=Q'+b_S^\top D b_S,\qquad b_j=0\ \text{or}\ b_j\ge\rho/2.
\]
If \(d_j=D_{jj}\ge4\), the contact must be zero. For \(d_j<4\)
a positive contact requires
\[
 b_j\ge \mu_j=\sqrt{(g-1)/(4-d_j)} .
\]
Indeed \(\rho^2\ge g-1+d_j b_j^2\) and \(4b_j^2\ge\rho^2\).
The nonnegative off-diagonal entries also give the linear row
\[
 \sum_i t_i u_i\ \ge\ Q\ \ge\
      g+\sum_{j\in S,\ d_j<4}d_j\mu_j\,u_j/\ell_j .
\]
The [implementation](gale_price.hpp) resets the lower bounds at
each slope trial. It may lower \(d_j\) or enlarge \(4-d_j\).
Only a certified upper bound on the objective eliminates a slope.

## The general comparison

Record any certified set of finite vertices using the
[positive definite test and edge incidence argument](known_frontier.md).
At a vertex \(q\), choose an axis on which every recorded exterior
wall has slope strictly below time. Then the actual opposite \(w\)
is distinct from **every** recorded wall. Use the
[complete replacement disjunction](turn_projection.md) at \(q\).
For each interval retain the scaled form \(z w\) in the original
basis. All of its contacts, at every recorded vertex, are computed
from this form and from the retained contacts at \(q\). An original
contact is either zero or at least \(1/2\) in unit scale. In particular
a new wall perpendicular to every member of an already closed
incident set is impossible. Otherwise the augmented positive
definite Gram would witness a vertex of the closed face on the
new wall.

Take another recorded vertex \(r\), incident unit normals \(M_j\),
inverse Gram \(D\) and dual lengths \(\ell_j=\sqrt{D_{jj}}\).
Write \(U_j=MD e_j/\ell_j\), \(b_j=-M_j\cdot(zw)\) and
\(s=-r\cdot(zw)>0\). In the original basis
\(r=(p+\sum_j m_j M_j)/T\), so
\(s=(-p\cdot(zw)+m^\top b)/T\). Put \(A_j=(Db)_j/\ell_j\ge0\).

* If \(A_j>s\), the wall closes the edge on this axis with tangent
  \(s/A_j\). Projecting off the retained walls gives positive square
  \(A_j^2-s^2\) and the projection argument proves feasibility.
  No already recorded distinct wall can close that same edge.
* If \(A_j<s\), the tangent of the true closure is at least \(A_j/s\).
  In fact write the true unit wall as \(s' r-A'_j U_j-M_{-j}u\)
  with \(u\ge0\) by inverse positivity. Taking the product with
  \(zw\) gives \(A'_j A_j\le s's\). Equality \(A_j=s\) would require
  a tangent of at least one for any distinct closer, while \(w\)
  itself could not close at a finite point.
* Thus if a recorded distinct closer gives an upper tangent \(a\),
  impose \(A_j\le as\). In every case take a lower bound \(t\)
  for \(\min(A_j/s,s/A_j)\), using zero when \(A_j=0\).
  The point \((r-tU_j)/\sqrt{1-t^2}\) is on the actual segment and
  satisfies all original inequalities. Consequently
  \(F(r)-tF(U_j)\le\sqrt{1-t^2}\). For a strict closure we also
  have \(F(U_j)\le(s/A_j)F(r)\) by positivity of all wall heights.

A strict closure and a definite miss always have distinct opposites.
The [two-direction inequality](endpoints.md) therefore applies at
\(r\) with its actual height. No second vertex is assumed to
maximize the functional. At an original edge being assigned we may
use its actual interval directly. For a wall in scale \(a\) with
slope \(A_i\) and retained unit contact cost \(k\), the end has
\(\operatorname{sech} L=a\sqrt{1-k}/A_i\). The same spectrum and
endpoint inequalities apply on this interval.

The [comparison](across_corners.hpp) is optional. The
[selection procedure](shared_returns.hpp) uses the number of
large labels and sizes of intervals only to choose tests.
Every price projected back to a parent is required on the complete
union of remaining bands. Stopping a disjunction early yields no
price. The control in [the example checker](example.hpp) hides an
actual opposite at each directed edge of the eight-dimensional
chamber, omits that wall at the other recorded corners too, and
checks every new row at the same supplied centre.
