# How short can two edges from different groups be?

Use a compact Coxeter chamber of dimension at most ten. At one
vertex \(p\), put \(t_i=\tanh L_i\). A direction is called short in
this calculation when \(t_i\le1/2\), or equivalently
\(\sinh^2L_i\le1/3\). A group is the set of edges acquiring one
and the same wall, as in the [simplex argument](compact_angular_groups.md).
The following is an exact test of the possibility that two different
groups both have short edges.

## Why the label range is small

For the wall \(h\) entering on \(i\), denote the old spherical
diagram by \(I\), its inverse Gram by \(C\), and the column of
negative inner products with \(h\) by \(u\). Then
\[
 g=(-p\cdot n_h)^2=u^\top C u-1,\qquad
 w_j=(Cu)_j^2/C_{jj},\qquad w_i=g/t_i^2 .
\]
Deleting \(j\) from the inverse calculation subtracts \(w_j\).
Thus \(j\) belongs to this group precisely when \(w_j>g\), and
equality is forbidden by compactness. These assertions follow
also from the [wall projections](compact_angular_legs.md).

Suppose \(i\) is short. Write \(q=1+g-w_i\), the remaining
contact cost on deleting \(i\). Then
\[
                  0<3g\le1-q\le1 .
\]
Every positive contact of \(h\) belongs to its group. Indeed if
\(u_j>0\) and \(j\ne i\), then \(q\ge1/4\) and hence
\(w_j\ge u_j^2 C_{jj}\ge1/4\ge g\).

There is at most one contact of \(h\) per component of \(I\).
Otherwise choose a shortest path between contacts in that
component. If all the path bonds and both end contacts are
simple, there is a parabolic cycle. Otherwise, with \(v\)
the indicator of the path, completing a square gives
\[
         u^\top C u\ge2u^\top v-v^\top Gv\ge\sqrt2>4/3 .
\]
Here \(G=C^{-1}\), and replacing any one simple bond or end
contact by a larger one increases the lower bound of one by
at least \(\sqrt2-1\). Both alternatives contradict compactness
or the short length bound.

Now assume there is a second group with short edge \(j\) and
entering wall \(w\), with corresponding column \(v\) and cost
\(g'\). The decomposition at \(p\) gives
\[
            \sqrt{gg'}=-n_h\cdot n_w+u^\top C v .
\]
Both terms are nonnegative. The first is zero because every
positive contact is at least \(1/2\) and the left side is at
most \(1/3\). Consequently at least one component is touched
by both columns. Their marks are disjoint, so this must be a
component with at least two nodes.

* If an old dihedral with label at least six is touched by \(h\),
  no direction outside it can be in the group. Its two nodes
  and an attached wall are already nonspherical. Hence \(i\)
  belongs to this dihedral. Both nodes are marks since their
  correlation exceeds \(t_i\), by [the two-edge inequality](compact_angular_turn.md).
  All contacts of \(h\) are then there, making a shared component
  impossible. Untouched old labels remain unrestricted.
* If \(h\) has a contact of label at least seven outside \(i\),
  put \(a\) equal to its square. The opposite endpoint is
  spherical, so this is a finite contact. Then \(a>4/5\) and
  \(g\le(1-a)/3\). The contacted node must be isolated since
  otherwise \(g\ge4a/3-1>(1-a)/3\). But any contact in a
  shared component adds at least \(1/3\), giving
  \(g\ge a-2/3>(1-a)/3\) as well.
* At \(i\), let \(a=u_i^2\). By the Schur complement,
  \(a C_{ii}\le w_i=1+g-q\le4(1-q)/3\).
  If the exchange has label at least ten or is disjoint, then
  \(a>8/9\). It follows that \(C_{ii}<3/2\) and \(q<1/3\).
  The component of \(i\) is a singleton or a simple pair, since
  retaining a connected triple would already give \(C_{ii}\ge3/2\).
  All its nodes are marks because a neighbor has correlation at
  least \(1/2\) and any different group would need \(t_i t_j\)
  at least this large. In every other touched component the
  cost is at least \(1/3\) unless it is a singleton, also marked.
  Again no component can be shared.

## Adding contacts and matching occurrences

The [test](compact_angular_tiny.py) uses every spherical type of
available rank with \(I_2(5)\) for the dihedral beyond the double
bond. A letter consists of that type \(T\), a node \(a\) and the
label \(m=3,\ldots,9\) at the single contact. Its cost is
\(b=\cos^2(\pi/m) C_{aa}\). Use one representative up to labelled
symmetry. On each letter the largest \(w_j\) is \(b\), by the
two by two principal minor inequality. Accumulate costs to at
most \(4/3\), and ranks to at most ten. Every contact is a mark.
There are at most four by the ambient minimal empty intersection
bound. At a stop the sum must be \(1+g>1\), every \(b>g\), and
some \(b\ge4g\). Once either of these last two conditions fails
at a positive \(g\), further positive costs cannot repair it.
They increase the required value and no new individual cost can
reach that value. The [parabolic test](compact_angular_affine.md)
on the terms with labels through six may reject a stop. No
singular test involving a larger label is needed for coverage.

In a pair of stops take every partial matching of their letters
of equal type. On a matched occurrence allow every symmetry,
requiring disjoint compulsory marks. Subtract its rank once and
add \(\cos(\pi/m)\cos(\pi/m') C_{ab}\) to the mixed product
using the aligned contact positions. A positive product is
needed, its square must equal \(gg'\), and the used rank must
fit. Thus the recurrence permits arbitrary untouched components.
Giving it rank ten also covers dimension nine. Irrational
coefficients are enclosed outwards, using the quadratic radicals
of the spherical types and alternating cosine polynomials at
rational bounds on \(\pi/m\). An uncertain comparison is retained.

## Why a larger cutoff needs care

If a short edge belongs to a singleton group, the released and
entering nodes are isolated at their respective ends by the
strict [strip inequalities](compact_angular_strips.md).
Hence for every other edge \(j\),
\(\sinh L_i\sinh L_j\ge1/2\). Otherwise the
[plane comparison](compact_angular_speed.md) forces a quadrilateral
with all four successive ambient pairs orthogonal. The second
entering wall is then orthogonal both to the released node and
to the entering wall of the first edge, contradicting the positive
mixed product identity.

There are compact triangular prisms with two different groups
and both squared hyperbolic sines arbitrarily close to \(1/3\).
Take orthonormal spatial normals \(i,j,k\) at a unit vertex
\(p\), and take \(m\ge12\). Write
\[
 \mu=\cos(\pi/m),\quad x=4\mu^2-3,\quad
 \gamma=\sqrt{x}/2,\quad \eta=1/(4\gamma),\quad
 \nu=\sqrt{3/4+\eta^2}.
\]
The last two walls are
\(h=\gamma p-\mu i-k/2,\ w=\eta p-\nu j-k/2\).
Their product is zero and they are unit spacelike.
The only disjoint pair is \(j,w\). The two edges releasing
\(i,j\) have squared hyperbolic sines \(x/3,1/(3x)\).
In coordinates \(p-ai-bj-ck\) the inequalities are
\(a,b,c\ge0,\ \mu a+c/2\le\gamma,\ \nu b+c/2\le\eta\).
At the four corners with \(c=0\) the sum of squares is at
most \(x/(3+x)+1/(3x+1)<1\). At \(c=2\gamma\) it is at
most \(x+(1-x)^2<1\), since \(\gamma/\eta=x\) and
\(0<\sqrt3-1\le x<1\). This gives compactness. In particular
\(m=12\) contradicts the cutoff \(1/2\) on both squared
hyperbolic sines.

The [checker](../../scripts/check_compact_angular_tiny.py)
tests the prism at twelve and the actual incident edges in the
compact example of dimension eight. Only an empty final list
would give an exclusion of the tested event, conditional on
the geometry above.
