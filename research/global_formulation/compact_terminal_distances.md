# Terminal distances and component bounds

We continue the [shared distance argument](compact_face_distances.md)
with the same farthest vertex and the same vector. The estimates in
this file are under review.

## The long end of a chain or fork

Let \(D=B_r\) or \(D_r\), \(r\ge9\). Begin numbering the long
chain at its simple end, so the fork, when present, is at \(r-2\).
For an opposite wall \(c=sp-v\) closing the first direction, write
\(\gamma=-c\cdot n_1\) and \(Q=|v_{D^\perp}|^2\). There are just
two possible native contact patterns.

1. It contacts only 1, with \(\gamma>1/\sqrt2\).
2. It contacts 1 with \(\gamma\ge1/\sqrt2\), and 2 with weight
   \(1/2\).

Indeed, deleting 1 leaves a connected spherical diagram with
inverse diagonal 2 at position 2 and at least 4 elsewhere.
For \(D_r\) the spin diagonals in this deletion are \((r-1)/2\).
Spherical replacement therefore allows only the simple contact
to position 2. In the first case use \(2\gamma^2>1\) by the
[native norm bound](compact_projection.md#discarding-all-other-components-at-once).
In the second, if \(\gamma=0\) the native squared norm at position
2 would be exactly \(4/4=1\), and if \(\gamma=1/2\) the three walls
would make an affine triangle. This proves the alternatives.

For a **connected diagram**, \(Q=0\). In case 1 the wall normal
in the tangent space is parallel to the edge, so \(Z_1=T_1\).
In case 2 the squared projections along the edge and orthogonal
to it are \(2(\gamma+1/2)^2\) and \(1/2\). It follows that
\[
 \frac{Z_1^2}{T_1^2}
 \ \ge\ \frac{(1+\sqrt2)^2}{(1+\sqrt2)^2+1}
 =\frac{2+\sqrt2}{4}.
\]
Thus even the linear inequality \(25 Z_1\ge23T_1\) excludes
the [rational SDP minimizer](../../results/compact_distance_20261223/n9/facesdp/reference.json)
with \(Z_1=3/4\) and \(T_1=9/10\).

There is a further restriction on shared opposites, still for
a connected diagram. Among positions 2 through \(r\), the set
having the same opposite as 1 is one of
\[
                     \varnothing,\quad\{2\},\quad\{2,3,4\}.
\]
In the first contact pattern a finite weight is label five or
at least seven because six next to three is affine. Label five
gives a minimal nonspherical set on \(c,1,2,3,4\), with successive
spherical initial paths through \(H_4\). For any label at least
seven the minimal path consists of \(c,1,2\). In the second
pattern \(c,1,2\) is itself nonspherical. Deleting 2 leaves only
the contact \(\gamma\) on an isolated node, so this deletion is
spherical exactly for finite \(\gamma\). A dotted contact cannot
stay in a spherical replacement. The spherical deletions give
the actual edges cut by the wall, by projection and acuteness.

Writing \(\delta_{ij}\) for the indicator of distinct opposites,
this proves
\[
 \delta_{12}\le\delta_{13}=\delta_{14},\qquad
 \delta_{1j}=1\quad (j\ge5).
\]
The common label-five case has \(Z_1=T_1\). Consequently one can
also take \(T_1-Z_1\le (2/25)\delta_{13}\). These comparisons
are linear after taking expectations. In particular they separate
the former point even if the marginal of \(Z_1\) is changed
to equal that of \(T_1\).

## A short wall in ranks five and six

In dimension 9 or 10 let \(c=sp-v\) close a direction of a component
of rank at least three. If \(s^2<1/5\), then \(c\) is pure by
\(s^2>Q\) for the squared outside length \(Q\). Its native type
must be \(A_r\), \(r\ge4\), with just one contact of label five
at a terminal node. Here is a small verification of this statement.

Write \(d=\min C_{ii}\), where \(C\) is the inverse Gram of the old
component. Any dotted contact by itself contributes more than
\(d\ge1.5\) to \(|v|^2=1+s^2\). For two distinct contacts \(i,j\)
the contribution is at least \((d+C_{ij})/2\). In a simply laced
component one contact must have weight at least \(1/\sqrt2\), since
a wholly simple native union cannot be nonspherical in the compact
case. Using it in the pair raises the lower bound to
\(3d/4+C_{ij}/\sqrt2\). Each applicable bound exceeds \(6/5\).
For one finite contact, label eight or higher gives
\(d\cos^2(\pi/8)>6/5\). For labels three through seven test
\(1<C_{ii}\cos^2(\pi/m)<6/5\), excluding affine subdiagrams and
nonspherical unions with no spherical deletion. The
[short wall check](../../results/compact_shortwall1_20261223.json)
verifies these bounds and the listed contacts. All tests take
the old component as given, with no restrictions on the others.

The same calculation, now using the
[wall inequalities](compact_wall_prices.md) and requiring
\(s^2\ge 1/5\) on every axis, gives the following alternatives.

| Rank | Price unless there is a short wall | Exceptional squared height |
|---|---:|---:|
| [5](../../results/compact_shortwall1_20261223.json) | .56 | \((5/3)w-1\) |
| [6](../../results/compact_shortwall3_20261223.json) | .61 | \((12/7)w-1\) |

Here \(w=(3+\sqrt5)/8\). The two interval calculations are for
\(A,D\). The other types satisfy these prices without a height
restriction by the [individual bounds](compact_projection.md#component-estimates-in-dimensions-nine-and-ten).
In particular both exceptional squared heights are less than
\(.123\).

**No two components have short walls.** Such walls are pure and
belong to different components. Their product is the negative product
of heights and would lie strictly between \(-1/2\) and 0. In ranks
\(5,5\) the sum of the two prices is therefore at least
\(.56+.448>1\). This excludes the entire rank event.

The same wall severely limits a component beside it. In dimensions
9 and 10 the [partner check](../../results/compact_shortpartners1_20261223.json)
gives the following bounds. A rank-three or rank-four component
below \(.414\) has a pure selected wall of squared height less
than \(1.62\). Its product with the short wall is forbidden since
\(1.62\cdot.123<1/4\). A dihedral below \(2-\sqrt3\) also has
a selected wall of squared height less than \(1.62\), with
outside cost at most \(3/8\). This wall cannot contact the
short component because a contact would cost at least
\(5/12\) there. The same product gap therefore applies.
For a singleton of energy \(e<.138\) the contact inequality
\(Q<e(3+e)/(1+e)^2\) precludes a contact to this component too.
Its squared height is at most \(4e/(1-e)^2\), again giving a
product strictly between \(-1/2\) and 0.

Hence a short wall imposes prices \(.138,\ 2-\sqrt3,\ .414,\ .414\)
on partners of ranks one through four. These assertions refer
to each partner individually, regardless of any third component.
The arguments require neither a flag hypothesis nor an assumption
that two equal ranks have the same type.

### Larger partner prices from the same short wall

Two small improvements are useful when the target approaches
one. Every singleton beside a short wall of rank five through
eight costs at least \(.18\). Otherwise its outside cost is less
than \(.18(3.18)/(1.18)^2<5/12\), so it misses the short
component. But then the squared product of the two walls is
positive and at most \(.164\cdot4(.18)/(.82)^2<1/4\).

A dihedral beside a short wall on \(A_5\) costs at least
\(.284\), even with other components present. Write \(w=\cos^2(\pi/5)\)
and \(h=5w/3-1<.091\). If the dihedral costs less, any unit
opposite on it has height \(s\) and total retained cost \(q\)
satisfying
\[
 s^2\le H(.284)(1-q),\qquad s^2>Q,\qquad
 \frac{s^2}{1+s^2-q}<T(.284)<.69,
\]
where \(Q\) is its cost on \(A_5\). Its product with the short wall
must vanish since the nonnegative magnitude is bounded above by
\(s\sqrt h\), and \(H(.284)h<1/4\). Hence it must touch
the five, at exactly one node \(j\). In particular \(Q<.69\).
The inverse diagonal \(j(6-j)/3\) then allows only a simple
contact with \(j=1,2,4,5\).

Put \(f_j=h C_{jj}/(w C_{1j}^2)\), where the short wall touches
node one. Orthogonality gives \(s^2=Q/f_j\), including at
node five, which the wall does not close. But \(f_5>1\),
and \(f_1<.085\) would give \(s^2>(5/12)/.085>H(.284)\).
For \(j=2,4\) use \(Q=2/3\) and \(f_j\le f_4=6h/w<.84\).
This gives
\[
          \frac{s^2}{1+s^2-q}\ge\frac{2}{2+f_j}>.70 .
\]
Thus none of the contacts can occur. For example, if a short
wall occurs on the large component then the costs in ranks
\(2,2,5\), \(1,2,6\) and \(1,1,7\) are respectively at least
\(.448+2(.284)\), \(.56+.18+.2679\) and \(.70+2(.18)\).

### A singleton and rank three

Their combined price in dimensions 9 and 10 is at least
\(.44\). Otherwise the singleton costs \(e<.142\), which
excludes a contact to rank three by
\(.142(3.142)/(1.142)^2<3/8\). Below \(.414\) on the other
component apply the [perpendicular comparison](compact_face_distances.md#smaller-ranks-in-the-same-energy-range)
with its pure selected wall. For the remaining range \(e<.026\)
and the singleton opposite is pure. The [reciprocal inequality](compact_wall_prices.md#a-stronger-reciprocal-inequality)
gives \(X_i\ge z(e)=\sqrt{1+3T(e)}-\sqrt{3T(e)}\) in every
direction. For \(A_3,B_3\) the end correlation is at most
\(1/\sqrt3\), and
\[
              e+2z(e)^2/(1+1/\sqrt3)>.44 .
\]
Use the lower endpoint for the first term and the upper for
\(e\) in the second on each interval of width \(.001\).
For \(H_3\), every bond would be tied by the projection
inequality. Each common wall in the table below \(.44\) has
squared height \(h\) with \(h\,4(.026)/(.974)^2<1/4\).
It cannot contact the old singleton by the shadow inequality.
Its product with the pure singleton opposite is therefore
forbidden. The [check](../../results/compact_threesingle1_20261223.json)
includes the full common-wall list at this higher cap.

These comparisons prove exclusion at one on the following
events. Use the alternative at rank five or six,
using both components in the last row.

| Ranks | No short wall | Short wall |
|---|---|---|
| \(1,3,5\) | \(.44+.56\) | \(.138+.414+.448\) |
| \(1,4,5\) | \(.448+.56\) | \(.138+.414+.448\) |
| \(2,3,5\) | \(.448+.56\) | \((2-\sqrt3)+.414+.448\) |
| \(1,3,6\) | \(.44+.61\) | \(.138+.414+.56\) |
| \(5,5\) | \(2(.56)\) | \(.448+.56\) |

The prices \(.448\) on \(1,4\) and \(2,3\) are from the
[rank pair proof](compact_distance_marginals.md#pair-rows).
For ranks \(2,2,5\) one obtains at least \(.917\), since
two dihedrals cost at least \(.357\) together. Indeed if one
is not low they cost \(2-\sqrt3+.09\) or more, and if both
are low each costs more than \(1/4\). For \(3,6\) and \(4,6\)
one obtains \(.908\) and \(.919\) respectively using the
old floor \(.56\) on six with a short wall. For \(1,2,6\)
and \(2,2,6\) one obtains \(.927\) and \(.967\), respectively.

### Ranks seven and higher

The [rank-five check](../../results/compact_shortwall5_20261223.json)
increases the price in the absence of a short wall to \(.586\).
The [rank-seven check](../../results/compact_shortwall6_20261223.json)
gives \(.705\) for all four spherical types with the same
qualification. The only possible exception is \(A_7\), which
already costs at least \(.70\) without qualification.
In ranks \(1,2,7\) this gives \(.70+g>1\) with \(g=\sqrt3-\sqrt2\).
In ranks \(3,7\) we have \(.298+.705>1\), unless a short wall
occurs on the seven. In that case the three would cost below
\(.30\) and have a pure selected wall of squared height below
\(1.62\). The short wall has squared height \(7w/4-1<.146\)
with \(w=\cos^2(\pi/5)\). Their product is forbidden since
\(1.62\cdot.146<1/4\).

Similarly the [rank-eight check](../../results/compact_shortwall7_20261223.json)
gives \(.735\) unless a short wall occurs. This excludes
\(1,1,8\), since two singletons cost at least \(2-\sqrt3\).
For the exceptional \(A_8\) the squared height is
\(16w/9-1<.164\). A singleton of energy less than \(.16\)
cannot touch this component because \(.16(3.16)/(1.16)^2<4/9\).
It cannot avoid the component either, since its squared height is
at most \(4(.16)/(.84)^2\), whose product with \(.164\)
is below \(1/4\). Thus the two singletons and the eight cost
at least \(.16+.16+.70>1\).

### Applying a shared wall to the other component

Here is the extension of the [dihedral calculation](compact_face_distances.md#a-dihedral-and-one-other-component)
to any pure wall \(Hp-v\) on a component \(C\). Let \(\mathcal J\)
be the directions it closes. Put \(t_j=H/(v\cdot U_j)\) for every
direction, including those outside \(\mathcal J\). Off \(\mathcal J\)
use \(1/t_j\) as a lower bound on the actual tangent by shadow.
On \(\mathcal J\) the tangent equals \(t_j\). Suppose that the energy
of \(C\) belongs to \([a,b]\).

A wall associated to direction \(i\) on the other component
has at most one contact with \(C\). If there is one at \(j\)
of label \(m\), write \(Q=C_{jj}\cos^2(\pi/m)\) using the
old inverse Gram there. Since the rank is at least three,
sphericity requires \(m=3,4,5\). Use \(Q=0\) for no contact.
Equation (2) of the dihedral calculation is unchanged and holds
for **every** \(j\), with the new definition of \(t_j\).
In particular with scaled normal \(sp-V-z\sqrt Q U_j\)
the positive magnitude of the product with the shared wall is
\[
                    g=H(s/z-\sqrt Q/t_j).
\]
Use the full spectrum including zero if \(Q>0\), and the shadow
inequality on the actual direction \(j\). The wall inequality
gives \(x\cdot V<s-z\sqrt Q J(\min(t_j,1/t_j))\).
For \(k\in\mathcal J\) put \(B=\sqrt Q K_{jk}\). Use the
neighbouring vertex displacement in the dihedral calculation
with \(t_k\) and the same bound \(b\). In the polygon on
\(i,k\) the projected normals are proportional to
\[
         sp-\sqrt{D_i}U_i-zB U_k,\qquad t_kp-U_k.
\]
Thus in the [orthogonal comparison](compact_face_distances.md#one-remaining-component-of-rank-one)
use \(\sqrt b\) as an upper bound on \(X_k\). The corner
parameter and the tip parameter are, respectively,
\[
 \frac{B}{d},\qquad \frac{s t_k/z-B}{d\sqrt{1-t_k^2}},
                  \qquad d^2=1-q-Q+B^2.
\]
This gives the [calculation with a shared wall](../../scripts/compact_anchor_side.py).
For a given interval or product band, overestimating the set of
possible positions of the contact and then taking the weakest
of their bounds preserves the full lift.

For \(4,5\) and total energy below \(.90\), if \(e_4<.414\)
take the pure selected wall on the four. The [first check](../../results/compact_adjacent1_20261223.json)
excludes each possibility. If \(e_4\ge.414\), then \(e_5<.486\)
forces a short wall. The [reverse check](../../results/compact_shortwall2_20261223.json)
uses that wall on the five with \(e_5\in[.448,.486]\), including
all five types on the four. Hence the price in this event is at
least \(.90\).

## Three components with a rank four

We prove the price \(.90\) on \(1,4,4\), \(2,3,4\) and \(2,4,4\).
Suppose \(E<.90\). Each of the two larger components costs less
than \(.452\), since the [other pair](compact_distance_marginals.md#pair-rows)
costs at least \(.448\). The [calculation](../../scripts/check_compact_rank_four.py)
uses the [same selection rule](compact_projection.md#a-shared-wall-in-each-of-two-components)
at this higher cap on rank four.

**Selecting a shared wall.** The [component prices](compact_projection.md#component-estimates-in-dimensions-nine-and-ten)
already give \(.492\) for \(B_4,F_4\). For \(A_4,D_4\) the
[test without a pure shared wall](../../results/compact_puretie3_20261223.json)
deletes every wall of zero outside cost closing at least two
directions. When the outside cost vanishes the spherical deletions
on the component give the actual closed directions. Thus a chamber
with no pure shared wall would survive this restriction. The test
excludes both types below \(.452\). In \(H_4\) the two-direction
estimate forces a tie on every bond.

Include all shared walls, even those closing nonadjacent directions.
For two such directions, cut any bond on the path between them.
Each half has at most one contact, since it survives intact upon
deleting the closed direction in the other half. A label at least
six must be at a leaf isolated by deleting its neighbour, so these
labels are covered by the same leaf test. Select first by least
outside cost, then by least squared height, keeping the smallest
price over all occurrences of each selection. The preceding
argument guarantees a pure selection for \(A_4,D_4\). For \(H_4\)
there is a single native contact of label three at the end away
from the five. The outside cost is zero or \(1/4\). The latter
requires a simple contact to an old singleton. Call this selection
mixed.

### The first corner beyond a pure \(H_4\) edge

Release direction one at the five end of a pure \(H_4\) selection
and any direction in another component. Let the unit axes be
\(U,V\). The second opposite is orthogonal to the old \(H_4\),
since it joins that diagram in a spherical replacement and \(H_4\)
admits no connected spherical extension. In the plane of the
polygon the projected opposites therefore have normals
\(Hp-YU,\ H'p-Y'V\), with
\[
 H^2=\phi=(1+\sqrt5)/2,\qquad u=5/8,\qquad
 Y^2=H^2+u,\qquad t=H/Y,\qquad t'=H'/Y'.
\]
Suppose \(t^2+(t')^2>1\). These sides are disjoint. Following
the first side from its endpoint on \(U\) gives a further corner
with another actual wall \(d\), by compactness. We claim its
hyperbolic cosine \(C\) from the original vertex exceeds \(4.7\).
This estimate allows the other component to have arbitrary rank.

Use the [extra-side calculation](compact_face_distances.md#the-extra-side-forced-by-compactness).
Write \(sp-XU-ZV\) for the projection of \(d\), \(w\) for its
removed squared norm, and \(k\) for the negative product of the
two projected normals at the new corner. We have \(Z>0\), and
also \(X>0\). Indeed \(X=0\) would give \(Z^2=1-w+s^2>s^2\),
whereas acuteness against the other opposite requires
\(sH'\ge ZY'\) by inverse positivity on the retained normals.
Solving the first product equation and projecting onto the two
corner normals gives
\[
 s=X/t+k/H,\qquad
 C^2=1+\frac{H^2}{u}+
     \frac{(s+Hk/u)^2}{1-w-k^2/u}.
\]
The denominator is positive by sphericity. If \(d\) contacts
the released \(H_4\) node then \(X\ge R/2\), where
\(R=\sqrt{(G_{H_4}^{-1})_{11}}>7.4\) for the old Gram \(G_{H_4}\).
Otherwise \(X>0\) requires a contact to the retained \(A_3\).
Number its nodes \(j=1,2,3\) from the released end. For contact
weight \(\beta\) put
\[
 w_j=\beta^2j(4-j)/2,\quad
 r_j=\cos(\pi/5)(4-j)\beta/2,\quad o_j=j\beta/4 .
\]
The inverse of \(A_3\) gives \(X\ge Rr_j,\ k\ge o_j,\ w\ge w_j\).
All bounds are weakest at \(\beta=1/2\). Substitution, using
\(1.27<H<1.273,\ t<.85,\ \cos(\pi/5)>.809\), gives
\(C>4.7\) in each case. Thus the two components together cost
at least \(3.7/5.7\) by the farthest comparison.

We will also use the directional form of this comparison. Put
\(X_1=x\cdot U,\ X_2=x\cdot V\). If \(C\ge L\) and
\((1-t^2)L^2\ge2\), then
\[
 tX_1+\sqrt{1-t^2-L^{-2}}\,X_2\ \ge\ 1-L^{-1}.       \tag{*}
\]
Indeed the first Klein coordinate on this side is \(t\), and
the second is positive. This gives the inequality at \(C\).
The right side minus the left side is increasing for cosines
at least \(L\), by differentiation and \(X_2\le1\).

### A dihedral and the two larger components

If the dihedral costs at least \(p_0=2-\sqrt3\), each other
component costs less than \(.90-p_0-.298<.414\). Use the
two pure selections. Test the product of heights and all
perpendicular pairs at joint cap \(.90-p_0\). For every pair
left, the four is \(H_4\), and one of the second selection's
closed directions satisfies \(t^2+(t')^2>1\). The preceding
corner bound contradicts \(.90-p_0<3.7/5.7\).

Otherwise take the [low dihedral table](compact_projection.md#rank-two-below-p_0)
and a pure selection on a four. The only possible nonzero
outside cost in the table is \(3/8\) on a three. Thus neither
of these two walls contacts the other's component. Test the
positive product of heights and maximize the perpendicular
pair prices, \(.448\), and the sum of the individual prices.
For the cases still admitting a third component this maximum
exceeds \(.535\), so that component costs less than \(.414\).
Take its pure selection and test it against the four. For two
pure \(H_4\) selections also use the [joint price](compact_marked_wall.md#two-unmarked-components-of-rank-four)
\(.6975\), whose proof allows all other normals to be retained.
Test the third selection against the dihedral, subtracting the
outside spatial product for each possible contact of cost \(3/8\)
when present. With zero outside cost use the [simultaneous
projection comparison](compact_projection.md#three-components-of-rank-at-least-three)
on all three pure walls. These tests exhaust both dihedral cases.

### A singleton and the two larger components

For two pure selections use the [singleton intervals](compact_projection.md#heights-of-the-remaining-singletons).
An upper bound on the singleton energy is \(.90\) minus the
pair price of the fours, including \(.6975\) for two \(H_4\)'s.
Keep both product tests, the sums of a pair price and the third
individual price, and half the sum of the three pair prices.
For a pure singleton opposite use the simultaneous projection
comparison as well.

If the first selection is mixed, its price exceeds \(.4195\).
Then the singleton costs \(e_S<.90-.4195-.309=.1715\).
Its opposite must be pure since \(e_S(3+e_S)/(1+e_S)^2<2/5\)
and a contact to a four costs at least \(2/5\). Write \(s_S\)
for the height of this opposite and \(H_i,P_i\) for the height
and contact to the old singleton of selection \(i\). Test the
three contact magnitudes
\[
 H_1H_2-P_1P_2,\qquad H_i s_S-P_i\sqrt{1+s_S^2}
 \quad(i=1,2).
\]
For \(P_1=1/2,\ H_1^2=\phi+1/4\) the second expression at
\(i=1\) increases with \(s_S\) and is below \(1/\sqrt2\) at
\(s_S=2\sqrt{.1715}/(1-.1715)\). For its two possible values
\(g=0,1/2\) use
\[
 s_S=\frac{gH_1+P_1\sqrt{g^2+H_1^2-P_1^2}}{H_1^2-P_1^2}.
\]
Use the individual prices and, for a pure second selection,
the perpendicular comparison with the singleton.

**Two corners with the same centre.** The remaining cases have
two \(H_4\)'s and a pure singleton opposite. Here
\(P_i\in\{0,1/2\},\ H_i^2=\phi+P_i^2\). In either case
\(s_S^2\ge1/(4\phi)\), from the positive product when \(P_i=0\)
and from acuteness when \(P_i=1/2\). Consequently
\[
 e_S\ge\frac{\sqrt{1+s_S^2}-1}{\sqrt{1+s_S^2}+1}>.0359 .
\]
Release the two first directions, retaining the singleton and
both copies of \(A_3\). On side \(i\) the projected squared
norm is \(u_i=5/8-P_i^2\), so \(Y^2=H_i^2+u_i=\phi+5/8\)
is unchanged. The sides are disjoint since
\((H_1/Y)^2+(H_2/Y)^2>1\).

For the next corner on side one, denote the three retained
contact data above by \((w_i,r_i,o_i)\) on copy \(i\), using
zeros when absent. If \(d\) contacts the old singleton with
weight \(b_S\) and the first selection with weight \(g\), use
\[
 w=w_1+w_2+b_S^2,\qquad k=g+o_1+P_1b_S,\qquad
 1-w-k^2/u_1>0 .
\]
Thus \(g=0,1/2,1/\sqrt2\). For contact \(b\) on the released
first node compute \(X=R(b+r_1)\), then \(s,C\) from the
corner equations with \(t=H_1/Y,\ H=H_1,\ u=u_1\), and
\(Z=\sqrt{1-w+s^2-X^2}>0\). Require each of
\[
 Z/R-r_2,\qquad sH_2-ZY-o_2-P_2b_S,\qquad
 s s_S-b_S\sqrt{1+s_S^2}
\]
to belong to the actual contact spectrum. The last is positive
when \(b_S=0\). With a trial upper bound \(C<C_*\), the corner
equations give \(s<C_*\) and \(b<C_*/R\). As in the
[earlier calculation](compact_face_distances.md#the-extra-side-forced-by-compactness),
enclose all finite labels from ten onward together and include
the full bounded dotted interval for \(b\).

Apply this test in both orders. An initial upper bound for \(C\)
is \((1+e)/(1-e)\) where \(e\) bounds the sum on the fours.
Use the lesser of \(.90\) minus the singleton price and
\(2(.90-.448)\) by the two singleton pair prices. Either a
corner is already impossible or the [exact check](../../results/compact_rankfour3_20261223.json)
bisects between 3 and this upper bound nine times, increasing
the lower endpoint only upon exclusion. For the remaining
cases the lower endpoints exceed \(9.90\) on a pure first
side and \(9\) on a mixed one.

There is a short linear way to finish. In (*) use \(L=9.90\)
or \(L=9\) respectively and round the coefficients upwards.
This gives one of the two rows
\[
 .8494 X_1+.5182 X_2\ge89/99,\qquad
 .913 X_1+.394 X_2\ge8/9 .
\]
Use the row for the other side with the coordinates interchanged.
Add the rows and write the sum as \(aX_1+bX_2\ge c\).
For two pure sides, one of each or two mixed sides,
\(c^2>.8641(a^2+b^2)\) by rational arithmetic. Hence
\(e_1+e_2\ge X_1^2+X_2^2>.8641\), contrary to the singleton
price. The checker also tests (*) directly on intervals of
width \(1/2000\) for the first energy, using its complement
for the second. Both methods impose the two rows on a single
allocation of the energies.

## Covering an unrestricted tail

The following calculations concern hypothetical chambers in
dimensions 13 and 14 without any condition on their labels.
Excluding both would imply the bound 12 by descending from a
*least* example above 12, using the rank-two Coxeter face
and the flag bound as in the [scope argument](compact_projection.md#scope).
The logic of this descent requires both dimensions.

Apply the [bond estimate](compact_projection.md#component-estimates-in-dimensions-nine-and-ten)
with outside rank capacity \(14-r\) instead of \(10-r\).
The proof and the estimate for all labels at least 32 are
unchanged. In particular the minimum old inverse diagonal is still
at least \(3/2\) in ranks at least three. The
[calculation through rank 14](../../results/compact_ambient14_20261223.json)
gives prices
\[
 \begin{array}{c|rrrrrrrr}
 r&3&4&5&6&7&8&9&10\text{ to }14\\\hline
 b&.298&.309&.448&.505&.560&.613&.659&.700 .
 \end{array}
\]

### A stronger bond estimate

In the [second calculation](../../scripts/compact_bond_prices.py),
keep only the walls closing both directions of at least one
old bond. For each, take the smallest of **all** the indices
it closes, and use the [wall coordinates](compact_wall_prices.md#covering-the-wall-distances)
on that axis. The native part has a positive finite contact,
and at least one such contact survives on deleting one of
the two directions on the bond. Thus \(Q<3/4\), including
when the chosen index is the sole native contact. There is
no dotted native contact. A last interval covers all the
unbounded finite labels.

Allow every subset between the forced and the possible closed
directions, with the chosen minimum and at most four members.
Assign the wall to the first bond in the list whose ends it
closes. Process the bonds in order, choosing such a wall
or skipping that index. The chosen closed sets must be disjoint,
and the same opposite-wall comparisons hold for every pair of
chosen walls. Whenever no remaining wall can tie the ends
of a bond, apply the [distinct-wall estimate](compact_wall_prices.md#two-directions-on-different-walls),
the projection norm and the chord. Use these with the chosen
wall inequalities in the energy bound. Other opposite walls
have no individual restrictions in this calculation. Every actual
configuration gives one such choice, including when no bonds
are tied. Rejecting a partial choice by its current lower bound
is therefore valid.

In [this run](../../results/compact_bond1_20261223.json) the cap
was \(.82\). For a bound below that cap use the minimum over
the retained leaves and the cap. These are the last rational
values in the lines beginning with `bond proof`.
The boolean tests only exclusion at the cap. This gives at least
\(.722\) for \(A_{10}\), \(.762\) for all types in rank 11
and \(.799\) for all types in rank 12.

### Chain ends

In a component \(A_r\) one may reverse the chain so that
the first \(\lfloor(r+1)/2\rfloor\) coordinates of \(x\)
in its zero-sum realization carry at most half its energy.
Apply the [weighted estimate](compact_wall_prices.md) there.
Keep opposite-wall variables for the first five directions only,
retaining all the nodes of the original chain, its full inverse
Gram, all contacts and all outside costs. The
[prefix operation](../../scripts/check_compact_moved_rows.py)
only restricts the directions at which an opposite is required.
Each tested angle still uses the full correlation. The shorter
index set does not reassign any spatial coordinate.

* [Connected \(A_{13},A_{14}\)](../../results/compact_strips3_20261223.json)
  are excluded at the strict energy threshold one.
* [Any \(A_9\)](../../results/compact_strips6_20261223.json) in
  ambient dimension at most 14 costs at least \(.71\). Thus every
  rank-nine component costs at least \(.70\).

### From the rank prices to the remaining cases

Use \(p_0=2-\sqrt3\), \(g=\sqrt3-\sqrt2\). Every component
pair costs at least \(p_0\), improved to \(g\) if either rank
is at least two. The [proof](compact_projection.md#a-nonsingleton-costs-more-in-a-pair)
uses only the two components and applies in both dimensions here.

The [low-rank test](../../results/compact_shortpartners1_20261223.json)
with capacity 14 also gives
\[
                   e_4+e_1\ge .388,\qquad e_4+e_2\ge .44.
\]
Indeed, below \(.388\) the rank four must have one common
opposite, the pure end wall of \(A_4\) with label five or of
\(H_4\) with label three at the end away from the five. This
uses just the bond tests, including the empty choice of tied
bonds. The singleton would have cost below \(.079\), so its
wall cannot touch the rank four. With \(h\) the squared height
of the rank-four wall and \(f\) its largest squared edge tangent
use the perpendicular estimate
\(\min(2\sqrt5-4,F(f+1/(1+4h)))\) as before. Here
\(F(t^2)=J(t)^2\), extending \(F\) by one above one.
For the second estimate a rank-four price at least \(.388\)
suffices together with the dihedral floor \(.09\).
Otherwise the dihedral would cost below \(.131\). Every entry
of its low list in range has zero outside cost and an impossible
product with the rank-four wall.

There are [at most four components](compact_projection.md#excluding-five-or-more-components).
Four with maximum rank at least seven cost at least
\(.56+(2g+p_0)/2>1\) if another rank is at least two, by adding
the three smaller pair prices. With three singletons the large
rank is at least ten, so use \(.70+3p_0/2>1\).
If the maximum is five or six, another rank is at least three,
and \(.448+.298+p_0>1\). With maximum four, the smallest
possibilities are \(1,4,4,4\), \(2,3,4,4\), \(3,3,3,4\).
Use \(.388+2(.309)\), \(.09+.298+2(.309)\) and
\(3(.298)+.309\), respectively.

For three components it suffices to consider rank sum 13, since
the listed individual prices are nondecreasing. In sum 14 reduce a largest rank by one, reordering if needed. In particular the cheap pair prices
below are still valid. The comparisons at sum 13 are
\[
\begin{array}{c|l}
 (1,1,11)&p_0+.762\\
 (1,2,10),(1,3,9),(2,2,9)&g+.70\\
 (1,4,8)&.388+.613\\
 (1,5,7),(1,6,6)&.448+.560,\quad2(.505)\\
 (2,3,8),(2,4,7)&.09+.298+.613,\quad .44+.560\\
 (2,5,6)&.09+.448+.505\\
 (3,3,7),(3,4,6)&2(.298)+.560,\quad.298+.309+.505\\
 (3,5,5),(4,4,5)&.298+2(.448),\quad2(.309)+.448 .
\end{array}
\]
Every entry reaches one.

For two components with smaller rank at least three, the
[other rank-ten estimates](../../results/compact_bond3_20261223.json)
give at least \(.71\) there. At sum 13 we may therefore use
\[
 .298+.71,\qquad .309+.70,\qquad .448+.613,\qquad .505+.560 .
\]
All exceed one, so the same applies at sum 14 including \(7,7\).

This leaves just a connected component, a singleton and one
other component, or a dihedral and one other component. In each
case the larger type is a chain \(A,B\) or a fork \(D\). In
the dihedral case the larger rank is 11 or 12, so its cost is
at least \(.76\). In particular the dihedral is low, with
energy below \(.24\) and a pure common opposite, since every
positive outside cost in the low table requires an outside
component of rank at most three. The [triangle argument](compact_face_distances.md#a-dihedral-and-one-other-component)
uses no other restriction on the rank. For \(A_{11},A_{12}\)
the [same comparison on the first five directions](../../results/compact_tailcost1_20261223.json)
excludes every entry at threshold one.

For a singleton, the larger rank is 12 or 13. Combining the
[rank 13 check](../../results/compact_bond4_20261223.json)
at capacity 14 with the rank 12 result gives cost at least
\(.799\). Hence the singleton energy is below \(.201\).
Its contact inequality gives \(Q<.201(3.201)/(1.201)^2<6/13\),
whereas the smallest possible positive cost is at least \(6/13\)
by the three inverse Gram formulas. The singleton opposite is pure.

## Splitting an energy at an internal position

The same argument works for \(B_r,D_r\). Realize the normals as
\(n_i=(e_i-e_{i+1})/\sqrt2\) for \(i<r\), with last normal
\(e_r\) or \((e_{r-1}+e_r)/\sqrt2\), respectively. Write \(u\)
for \(\sqrt2\) times the spatial coordinates of the projection
of \(x\) on this component. Fix \(2\le k\le r-2\), a positive
rational \(L\) and \(S_0=\sum_{j\le k}u_j\). Split the energy as
\[
 2P=\sum_{j\le k}(u_j-L)^2,\qquad
 2T=2L S_0-kL^2+\sum_{j>k}u_j^2,\qquad P+T=e_D .
\]
To prove \(e_D\ge b\) it suffices to refute each of
\(P<p,\ T<b-p\) in the common domain \(e_D<b\). Both strict
inequalities need the *same* values of \(k,L,p\). No new choice
of the farthest vector is made. This is the
[flag splitting argument](compact_fork_bridge.md#the-two-local-energy-bounds)
in scaled coordinates, now with general contacts.

With \(P<p\), the squared projection onto the cone of the first
\(j\le k\) unit duals is below \((\sqrt p+L\sqrt{j/2})^2\) by
Cauchy. With \(T<t\), a nonzero vector in the cone of the last
duals with indices at least \(j\ge k\) can be scaled to have its
first \(k\) coordinates one. Its squared length \(M\) lies between
\(j\) and \(r\), replacing \(j\) by \(\min(j,r-1)\) in the fork.
Indeed the stem duals are initial indicators up to scale, and
the two spin duals are proportional to \((1,\ldots,1,\pm1)\).
Completing squares on the tail gives the bound
\[
              \frac{(t+L^2 M/2)^2}{2 L^2 M}
\]
on the squared projection along this vector. The maximum is at
one of the two endpoints by convexity. Use these caps on single
directions and on the plane of any two selected directions,
since the projection of \(x\) onto such a plane is in their cone.

### Imposing either inequality by linear tests

For a comparison \(\sum_i y_i(x\cdot n_i)\ge d\) in natural
order, one may increase any coefficient \(y_i\). On the left,
choose \(R\) at least every \(y_i\) from \(k\) to \(r-1\)
and at least \(\sqrt2 y_r\) for \(B_r\). For \(D_r\) take
\(R\) at least every \(y_i\) from \(k\) to \(r-2\) and at
least \(2y_{r-1},2y_r\). Increase those coefficients to
\(R\), using \(R/\sqrt2\) or \(R/2\) for the last coefficient
or two. The successive differences \(v\) in the list
\(0,y_1,\ldots,y_{k-1},R\) give
\[
             v\cdot(u_{\le k}-L{\bf1})\ge2d-LR .
\]
Test the squared norm against \(2p\).

On the right replace \(y_i\) by \(im\) on \(i\le k\), where
\(m\ge\max_{i\le k} y_i/i\). The row becomes
\(mS_0+w\cdot u_{>k}\ge2d\) by expanding the old normals.
For \(B_r\) one may round \(\sqrt2 y_r\) up because \(u_r>0\).
Split \(0\le S_0\le\sqrt{2kb}\) into closed intervals
\([a,c]\). Set \(A=(a+c)/2-kL\). Since
\((S_0-a)(S_0-c)\le0\),
\[
 \frac{(S_0-A)^2}{k}+|u_{>k}|^2
    < 2t+kL^2+\frac{A^2-ac}{k}.
\]
Subtract \(mA\) from the right side of the row and include
both interval inequalities. Thus the dual quadratic form on
the coefficients has diagonal \(k,1,\ldots,1\).
The [split checker](../../scripts/compact_energy_split.py)
uses integer multipliers of these rows, with an exact final
test of every sum as in the [wall calculation](compact_wall_prices.md).
All other comparisons retain the full native vector.

### A direct linear combination on the tail

There is a way to dispense with the split into intervals for
\(S_0\). For any nonnegative combination of the transformed rows
write \(mS_0+w\cdot u_{>k}\ge c\). If \(m>0\), completing the
square directly gives
\[
             2T\ge 2L c/m-L^2(k+|w|^2/m^2).
\]
In particular \(T<t\) is excluded if
\[
              2Lcm-L^2|w|^2\ge(2t+kL^2)m^2.
\]
The [multiplier procedure](../../scripts/compact_tail_support.c)
seeks a combination with \(m=1\). It proposes nonnegative integer
weights up to a common scale. The [integer check](../../scripts/compact_tail_support.py)
recomputes \(m,w,c\) on the input inequalities and checks both
conditions without dividing. An unsuccessful choice of weights
leaves the interval in the calculation.

### A simultaneous projection onto several walls

Work after clearing all outside components and, optionally,
a common set of retained old walls. For several distinct opposite
walls let \(d_i=s_i p-v_i\) be their projected normals, without
normalizing them, and \(G\) their Gram matrix. They are nonnegative
combinations of the respective actual normal and the retained
normals. Let \(R\le G\le U\) entrywise and \(0\le h\le s\).
The off-diagonals of \(U\) are nonpositive.

When \(U\) is positive definite, solve \(Uq=h\), so \(q\ge0\)
and \(Gq\le s\). The vector
\[
                         p+\sum_i q_i d_i
\]
has nonpositive products with the walls used, zero products
on the retained set and nonpositive products with every other
wall by acuteness. It is future timelike since its negative square
is \(1+2s^t q-q^tGq\ge1+s^t q\). Apply the original farthest
comparison to its normalization. With \(u=h^tq\) and \(d=q^tRq\)
we obtain
\[
                 x\cdot\sum_i q_i v_i
                 \ \ge\ 1+u-\sqrt{1+2u-d}.
\]
Indeed \(d\le u\), so increasing \(s^t q\) from \(u\) can
only increase this lower bound. When \(R=G=U,\ h=s\) this is
exactly projection of \(p\) onto the common face. The row is
valid even when the true walls have no common point.

If \(Uq\le0\) on a nonzero vector \(q\ge0\), the sum of
projected normals alone satisfies every wall inequality. It is
nonzero, with positive time coordinate. Compactness excludes
the null case. Normalizing it gives instead
\[
               x\cdot\sum_i q_i v_i\ge h^t q-\sqrt{-q^t Rq}.
\]
The [corner checker](../../scripts/compact_corner_products.py)
constructs these vectors by fixing one coefficient to one and
eliminating against a positive definite complementary minor.
These tests use only the original vector. They apply to actual
walls even when the retained face is not Coxeter.

## The same radius bound on every Coxeter face

The following observation extends the numerical range of the
[shared-distance matrices](compact_face_distances.md#a-distance-matrix-for-each-heavy-pair).
Subject to the geometric checks there, every compact Coxeter chamber
of dimension at least nine has
\[
              \tanh^2 R\ge 17/20
\]
for the radius \(R\) about **any interior centre**. Indeed, choose
a least dimension of failure. Dimensions nine and ten were treated
directly. If two incident walls have label at least four, project
the centre off their normals. Formula (1) of the shared-distance
argument gives a Coxeter chamber of dimension two less with radius
no larger, contradicting minimality. In the remaining case the
chamber is flag, and the [flag exclusions](compact_projection.md#scope)
apply. This is descent on a failure of the radius estimate. It does
not assume nonexistence in dimensions 9 and 10.

We can also increase the two smaller radius floors. The component
and short-wall proofs through rank eight allow fewer outside
contacts in smaller dimensions. In particular they hold in
dimensions seven and eight. For two components of ranks \(4,4\)
we use the [extra-side argument](compact_marked_wall.md#two-unmarked-components-of-rank-four)
at \(.6975\). That argument involves only the two components and
allows an empty set of other retained normals. At an ordinary
farthest vertex all of its unmarked comparisons hold directly.

In dimension seven use \(.66\) in the connected case. For two
components the estimates are at least
\[
 \min(.61,.56+.138),\qquad
 \min(.56+.09,.448+.2679),\qquad .298+.309 .
\]
Here and below take the short-wall alternative in the minimum.
In dimension eight use \(.70\) in the connected case. For two
components the lower bounds in order are
\[
 .70,\quad\min(.61+.09,.56+.2679),\quad
 .448+.298,\quad .6975.
\]
For three components in either dimension, a rank of at least
five suffices together with \(p_0\). With two ranks at least
three use \(.44+.298\) for a singleton. With a dihedral
the only such triple is \(2,3,3\) in dimension eight.
Use the [pair bound on ranks two and three](compact_distance_marginals.md#pair-rows)
to obtain \(.448+.298=.746\). The remaining triples in
dimension seven have bounds \(.309+g,.298+.357\) on
\(1,2,4\) and \(2,2,3\). In dimension eight on \(2,2,4\),
either both dihedrals are low, costing over \(1/4\) each,
or we can use \(p_0+.448\). Four components with any rank at least three
cost at least \(.298+3p_0/2\), and otherwise use
\(.357+g\) or \(2(.357)\). Five or more in dimension seven give \(5p_0/2\). Six
or more in dimension eight give \(3p_0\). For five in
dimension eight use \(.298+2p_0\) if there is a rank at
least three, and otherwise \(2g+.09\) on three dihedrals
and two singletons.
This proves
\[
                   b_7=.607,\qquad b_8=.6975 .
\]

Put \(b_d=.85\) for \(d\ge9\).
Suppose a wall \(c=sp-V-V'\), at scale \(z\), has native part
\(V\) and outside part \(V'\). Take a subset \(A\) of old native
normals, such that \(c\) and \(A\) give a connected spherical
diagram with a multiple edge. Thus the diagram has no \(A_j\) or
\(D_5\) component. If \(d=n-|A|-1\ge 7\), apply the radius bound
to the corresponding Coxeter face. Write
\(G=\operatorname{proj}_A V,\ \sigma=z^2-|G|^2>0\).
The normal \(c+G\) is perpendicular to \(A\). Hence a necessary
two by two principal restriction of the same distance matrix is
\[
 \begin{pmatrix}
 E-b_d & s-x\cdot(V-G)-x\cdot V'\\
 s-x\cdot(V-G)-x\cdot V' & \sigma
 \end{pmatrix}\succeq0 .
\]
With \(E\le e\) on the chamber and outside energy bounded by \(f\)
we therefore have
\[
 x\cdot(V-G)\ \ge\
       s-\sqrt{f\,|V'|^2}-\sqrt{\sigma\max(0,e-b_d)} .
\]
The [nested-face comparisons](../../scripts/compact_nested_faces.py)
use all such connected choices with one to three old normals. The
spherical sign is determined by the same minimal nonspherical subsets
as for a single opposite wall. Larger faces or disconnected choices
can be omitted since only necessary conditions are used. In particular
a single contact of label five at the initial node of a long simple
chain gives one test each from \(I_2(5),H_3,H_4\).

### Leaving a Coxeter face in a perpendicular direction

The same argument allows \(b_5=b_6=.448\). In dimension five
use the individual rank-five comparison, the prices on \(1,4\)
and \(2,3\), or the pair prices on three or more components.
In particular \(1,2,2\) gives \(3g/2\). For six, a single rank
six suffices, as do the individual prices in \(1,5\) and \(3,3\)
and the joint price in \(2,4\). The only triple without a rank
at least three is \(2,2,2\), with the same \(3g/2\) bound.
Here the price on \(1,4\) is needed only with two components.

Write \(N\) for the span of the normals defining a Coxeter
face of dimension \(d\). Let \(r\) be the norm of the projection
of \(z_0=p-x\) onto \(N\). At a vertex \(q\) maximizing \(F\)
on this face put \(h=F(q)\le1\). Before taking this last
inequality into account, the radius estimate gives
\[
                 1-E+r^2\le(1-b_d)h^2.                 \tag{1}
\]
Suppose there is an actual edge from \(q\), tangent to \(N\),
with hyperbolic tangent \(t\ge\sqrt f\). Its endpoint in the
whole chamber has \(F\)-value at least
\((h-tr)/\sqrt{1-t^2}\), by Cauchy. If \(f>1-b_d\), this
quantity increases with \(t\ge\sqrt f\) by (1). Thus
\[
                  h\le\sqrt{1-f}+\sqrt f\,r.
\]
Starting with \(D=e-b_d\) when \(E<e\), repeat
\[
 D\ \leftarrow\ \min\{D,\ \max(0,e-1+
               (1-b_d)(\sqrt{1-f}+\sqrt{fD})^2)\}.
\]
Each step gives an upper bound on \(r^2\) without needing to
solve a quadratic. For every \(V\in N\) this implies
\(F(V)\le\sqrt{D\,V^2}\). This is the same Gram comparison
with a smaller upper-left entry.

For \(H_4\) and \(I_2(m)\), \(m\ge6\), there is no larger
connected spherical type containing the diagram. Thus all
other incident normals at \(q\) are perpendicular to \(N\).
Every direction indexed by the defining diagram has tangent
in \(N\). Take one of these directions \(i\), and write
\(B\) for the squared length of the part in \(N\) of the
opposite's spatial vector at \(q\). Retain its cost \(u\)
on the old defining normals other than \(i\) and its cost \(v\)
on all other incident normals. Its squared tangent is
\[
                    t^2=(B-1+v)/(B-u).
\]
At least one defining normal has nonzero contact since the
opposite cuts this direction. In a dihedral this gives
\(B\ge1/(4\sin^2(\pi/m))\), so we can take
\(f=1-4\sin^2(\pi/m)\). At \(m=6\) a simple contact on
one node and zero on the other is affine, while two nonzero
contacts or one larger contact give \(B\ge2\). Use \(f=1/2\).

In \(H_4\) start at the label-five end and release direction 1.
Put \(w=\cos^2(\pi/5)\). The smallest inverse diagonal is
\[
                   d_4=\frac{3/4-w}{1/2-3w/4}.
\]
If any retained defining wall is contacted, \(u\ge3/8\)
by the inverse of \(A_3\). Also \(B\ge d_4/4\).
In the other case only node 1 is contacted in \(H_4\) and
\(B\ge(1/2)/(4(1/2-3w/4))\). Hence in both cases
\[
             f=1-\frac{5/8}{d_4/4-3/8}>.721 .
\]
At \(b_d=.85,\ e=1\) the [exit comparison](../../scripts/compact_face_exit.py)
reduces the available squared projection from \(.15\) to
less than \(.094\). The new inequalities use one edge at a
maximum on the face. They require no assumption about where
the maximum in the whole chamber is attained.

### Keeping all the simple contacts together

Every set of actual walls with only absent and simple bonds
is spherical. Otherwise it contains a minimal nonspherical set.
Compactness would make that set Lannér, whereas no simply laced
Lannér diagram exists. This argument applies to any number of
new walls simultaneously.

For a set of known distinct new walls use the upper product bounds
to ensure that all contacts in it are zero or \(1/2\).
Drop every old node at which one of the selected walls has a
different kind of contact. For every remaining old multiple bond
omit either endpoint and try both choices. Remove old components
having no contact with the new walls. In this set let \(G\)
be the Gram matrix with only **forced** simple contacts between
the new walls retained. Actual Gram entries are bounded above
by these entries. Consequently \(G\) is positive definite.
Indeed on a nonnegative vector its quadratic form dominates
the actual positive form. On an arbitrary vector replace its
coordinates by absolute values, which can only decrease the
form for \(G\).

Let \(h\) be the characteristic vector of the new walls and
\(q=G^{-1}h\ge0\). If \(d\) lists the actual heights in the same
order, projection of \(z_0\) onto their common face gives
\[
                       q^t d \le \sqrt{e\,q^t h}.
\]
This is (1) of the face comparison with the trivial radius
bound zero. In particular the comparison needs no Coxeter
property of the resulting face. Whenever the old and new
walls are contained in the same component space and its time
direction, \(d\) is affine in the original \(x\).
The [simple contact calculation](../../scripts/compact_simple_support.py)
uses a failed positive pivot as an exclusion. In other cases
it keeps this linear comparison when all needed coefficients are
bounded. Stopping at any fixed number of walls per comparison
only weakens the collection of necessary conditions.

### Two opposite walls on one Coxeter face

A useful further comparison is to take the **same face** for two
distinct new walls. For this version both walls have zero outside
part. Take either one or two old walls, keeping all their mutual
contacts. Use the row only if the contact between the two new walls
is forced to a single label by the full interval test, including
the possibility of a right angle. Require the whole diagram to be
a connected spherical tree with one edge of label four or five
and all other edges simple. These are \(B_3,H_3,B_4,F_4,H_4\),
so the Coxeter face theorem applies to the simultaneous intersection.

Let \(G\) be the Gram matrix in the order of the two new normals
and the retained old normals. Enclose it entrywise by \(L\le G\le U\).
Check positive definiteness of \(L\) by elimination. For each
of the three vectors \(a\) supported on the two new positions
with entries \((1,0),(0,1),(1,1)\), take \(q=U^{-1}a\). Inverse
positivity gives \(q\ge0\), so \(q^tGq\le q^ta\).
With \(D\) the squared projection budget on this face,
including the exit improvement when available, we have
\[
    \sum_{j=1}^2 q_j (s_j-x\cdot V_j)/z_j
       +\sum_{j>2} q_j (x\cdot n_j)
       \le \sqrt{D\,q^ta}.
\]
Here \(s_jp-V_j\) is the scaled wall with norm \(z_j>0\).
The signs of the old terms are important. The inequality follows
by applying Cauchy to the projection of \(p-x\) onto the defining
space and the sum of the normals with coefficients \(q\).

For instance, let the first wall \(c\) touch an old normal \(n\)
at label five. A second wall \(d\) perpendicular to \(n\) and
meeting \(c\) at label three gives \(H_3\). Writing
\(w=\cos(\pi/5)\), the projection of \(d\) off \(c,n\) gives
\[
 F(d)+\frac{F(c)+wF(n)}{2(1-w^2)}
 \le \sqrt{D\left(1-\frac{1}{4(1-w^2)}\right)}.
\]
The [two-wall test](../../scripts/compact_joint_faces.py) takes
all indicated choices, omitting an inequality if the contacts are
ambiguous. It uses only the same centre and the same opposite
distances as the single-wall test.

### A nested chain of Coxeter faces

There is also a face on which the original farthest vertex remains
farthest. Use the orthonormal coordinate convention of the energy
split. At a connected \(B_n\) delete the last \(j\ge2\) nodes
by restricting to their common face. At a connected \(D_n\)
use \(j=4\) or \(j\ge6\). The deleted diagram is \(B_j\) or
\(D_j\) respectively, so the face is Coxeter. Put \(k=n-j\).
The deleted normals span the last \(j\) coordinate directions.
In the face the first \(k-1\) normals are unchanged and the
\(k\)-th projects to \(e_k/\sqrt2\). Normalizing gives a
connected \(B_k\) at the original vertex \(p\).

The same projection of \(p-x\) used in the radius proof now gives
\(p-x_{\le k}\), where \(x_{\le k}\) denotes the first \(k\)
coordinates. It projects to a strict interior point of the face
after normalization. For every point of the face the value of
\(F\) is unchanged, and \(p\) itself belongs to the face. In
particular the projected vector satisfies the entire \(B_k\)
farthest comparison. If \(a_k\) is a lower bound for that connected
type and \(E<e\), then
\[
 |x_{\le k}|^2\ge a_k,\qquad
 |x_{\le k}|^2+(1+\rho)|x_{>k}|^2<e+\rho(e-a_k)
 \quad(\rho\ge0).
\]
In the [prefix test](../../scripts/compact_prefix_energy.py) the
bounds for \(k=3,\ldots,10\) are respectively
\(.298,.492,.586,.633,.705,.773,.85,.90\).
For \(k=5,7\) use the absence of a short wall on type \(B\).
For \(k=8\) use the [wall calculation](../../results/compact_wall30_20261223.json)
which allows the zero outside cost. For \(k=9,10\) use only
the [earlier connected bounds](compact_face_distances.md).
Thus none of these inputs depends on the proposed simultaneous
bound of \(.90\) in both dimensions.

To use the inequality, multiply the dual quadratic form by
\(f=1+\rho(e-a_k)/e\) on the first \(k\) coordinates and by
\(f/(1+\rho)\) on the rest. The normal crossing the cut has
half its squared length on each side. Inflate the diagonal by
the rounding errors of incident off-diagonals to get an upper
bound in positive semidefinite order. A certified price reaching
\(e\) in this metric excludes the cell. A smaller value in this
metric gives no new lower bound on the original energy.

### Combining the rows

The [active set calculation](../../scripts/compact_active_set.py)
uses only the following exact scalar test. Rows have the form
\(v_i\cdot a\ge b_i\), where \(a_j=x\cdot n_j\), and all
coefficients are integers. Include \(a_j\ge0\). A proposal is a
list of nonnegative integers \(\lambda_i\). Form \(v=\sum\lambda_i v_i\)
and \(b=\sum\lambda_i b_i\) from the original rows. If \(b>0\)
and \(G/S\) is an upper bound for the dual Gram, the resulting
price is \(Sb^2/(v^tGv)\). A zero denominator in this case is
already a contradiction. This is the same Cauchy inequality as
before. The [numerical routine](../../scripts/compact_active_set.c)
chooses multipliers using an active set and a small diagonal
perturbation. No perturbation enters the integer test. The local
checks include two independent directions and an incompatible pair
of parallel constraints.

### Charging the side displacement to its own component

Let \(D\) be the large component and let \(y\) be the norm
of the projection of \(x\) onto the other component, a singleton
or a low dihedral with a pure common opposite. Let \(v\) be
the list of numbers \(x\cdot n_i\) on \(D\) and \(B\) its Gram
matrix. There is only one \(y\) for all the walls. The budget
at a proposed cap \(e\) is
\[
                 v^t B^{-1} v + y^2 < e .
\]
If \(a^tv+cy\ge b>0\) is any nonnegative combination of
comparison rows, Cauchy gives
\[
                    b^2<e(a^t B a+c^2).
\]
Equality suffices for exclusion. This is a scalar test of a
single positive semidefinite matrix with diagonal blocks \(e\)
and \(\operatorname{diag}(B,1)\) and off-diagonal vector
\((v,y)\). The [joint calculation](../../scripts/compact_side_energy.py)
adds this last coordinate to the earlier projected comparisons.
A test on the original coordinates alone may still use the upper
bound on \(y\) in a row with \(c\ge0\).

Specifically, let \(t\) be an edge tangent on the smaller
component, with unit axis \(U\). The opposite there is pure.
For a wall \(sp-V-V'\) on the larger side closing direction
\(i\), put \(A=V\cdot U_i\), \(b=V'\cdot U\). The triangle
comparison with the vertex on \(U\) gives a feasible
displacement \(uU_i+tU\), where
\[
 c=(s-bt)/A,\qquad u=\min(c,(1-t^2)/c).
\]
All old normals on the large component stay at that vertex,
also for a singleton. In the plane they leave on releasing \(i\)
the projected wall is \((s-bt)(p-tU)/(1-t^2)-A U_i\).
Thus the same projection proof applies.
For \(0\le u_0\le u\) the displacement with \(u_0\) lies on
the feasible Klein segment. Consequently
\[
             u_0 X_i+t y\ \ge\ 1-\sqrt{1-t^2-u_0^2}.
\]
If \(V'=0\), interchange the two directions as well. Indeed
the old normals of the smaller component then stay at the vertex
on \(U_i\). No opposite other than the two actual ones is assumed.

For interval input use \(0\le b\le |V'|\) and a lower bound
on \(u\) over the entire interval for \(c\). We may lower
both coordinates of a displacement before writing its comparison.
Indeed \(u\le s/A\), and the other three corners of the rectangle
are on the two edges at \(p\). In the reverse comparison
the same reasoning applies with the roles interchanged.
The rectangle lies in the chamber by Klein convexity.
For a singleton we may first restrict the time to the interval
spanned by the [compatible slots](compact_face_distances.md#preserving-one-distance-in-every-comparison)
for the wall, including both endpoints. With lower endpoint
\(t_0\) we also have \(y\ge J(t_0)\). Finally round the right
side down and the left coefficients up. The extra wall
comparison \(x\cdot V+y|V'|\ge s-11z/20\) at wall scale \(z\)
uses the [marked-wall estimate](compact_marked_wall.md) only
in dimensions nine and ten. For applications in smaller
dimensions the code omits this row.

There is a further comparison for a large-component wall
\(d=sp-V\) with no outside part, at scale \(z\). Write \(H\)
for the time component of the pure unit opposite \(c\) of the
smaller component. Use \(c'=c\), or, when it has one simple
contact to an old dihedral node \(n\), also \(c'=c+n/2\).
Put \(\sigma=c'^2\), respectively \(1\) or \(3/4\). Then
\(g=-c'\cdot d=Hs\). The projection
\[
             d'=d+(g/\sigma)c',\qquad h=d'^2=z^2-g^2/\sigma
\]
is orthogonal to the retained normals, namely \(c\) and in
the second case \(n\). By the [projection comparison](compact_schur_distances.md)
we obtain
\[
  x\cdot V+\frac{g}{\sigma}\sqrt{H^2+\sigma}\,y
  \ge s+\frac{gH}{\sigma}-
       \begin{cases}
          \sqrt{(e-b)h}&h>0,\\
          \sqrt{-h}&h<0 .
       \end{cases}
\]
Indeed \(F(c')\ge H-\sqrt{H^2+\sigma}\,y\).
In the positive case use \(b=0\) unless \(2g>z\) is forced.
If forced, the face is Coxeter, either a multiple bond or
a spherical path with a multiple and a simple edge. Use the
radius floors above for its dimension. In the negative case
\(d'\) itself is a timelike feasible vector by acuteness and
\(d'\cdot d=h\). Zero would give a forbidden ideal point.
When the sign is uncertain take the larger loss. These
comparisons only use the floors through dimension eight.

### Projecting from the other end of an edge

The preceding test can also use a contact with the smaller
component. Keep its pure unit opposite \(c=Hp-W\) and a scaled
large-component wall \(d=sp-V-V'\). Choose any subset \(A\)
of the old normals of the large component. Let \(G\) be the
orthogonal projection of \(V\) onto their span. The inverse
Gram is nonnegative, so \(G\) is a nonnegative combination
of these normals. Put
\[
 g=-c\cdot d,\qquad Y=d+G+gc,\qquad h=Y^2=z^2-G^2-g^2,
 \qquad T=s+gH.
\]
The wall \(c\) is orthogonal to \(A\) and \(Y\) to both \(c\)
and \(A\). If the outside projection has length \(B\),
\(g=(st-B)/\sqrt{1-t^2}\) for a singleton. For a dihedral
\(g=H(s-B/t_j)\) where \(j\) is the axis of its outside
projection. An interval containing both tangents suffices.

If \(h<0\), the vector \(Y\) is timelike, future pointing and
feasible. Its product with \(d\) is \(h\), and acuteness
handles all remaining walls. Hence \(F(Y)\le\sqrt{-h}\).
The same signs would give a forbidden ideal point for \(h=0\).

Suppose \(h>0\). The normals of \(A,c,d\) span a positive
definite space, so \(F(Y)\le\sqrt{e h}\) by the original
projection comparison. We also have a second test. Put
\[
                  P=p+Hc,\qquad Q=P+(T/h)Y.
\]
The vector \(P\) is orthogonal to \(A,c\) and \(P\cdot d=-T\).
Hence \(Q\) is orthogonal to all of \(A,c,d\). Its product
with every other wall is nonpositive since it is a sum of
\(p\) and a nonnegative combination of original normals.
Its squared norm is \(-1-H^2-T^2/h\). Applying the same
farthest comparison to its normalization gives
\[
 F(Y)+(hH/T) F(c)
 \le \frac{h}{T}\big(\sqrt{1+H^2+T^2/h}-1\big)
 \le \frac{T}{1+\sqrt{1+T^2/h}}
       +\frac{hH^2}{2T\sqrt{1+T^2/h}} .
\]
The final estimate follows by rationalizing twice. The first
summand increases with \(T,h\), and the second decreases with
\(T\) and increases with \(H,h\). This gives endpoint bounds
even arbitrarily close to \(h=0\), using the first projection
test if the available lower endpoint for \(T\) vanishes.

Thus in each test we have \(F(d+G)+\rho F(c)\le L\).
Decrease \(\rho\) or increase \(L\) to enclose a whole interval,
using \(F(c)>0\). If \(h\) might have either sign take the
weaker coefficient and the larger loss. The function
\(H-\sqrt{1+H^2}\,y\) increases in \(H\) for \(0\le y<1\).
A lower bound \(H_0\) therefore gives the linear row
\[
 x\cdot(V-G)+(B+\rho\sqrt{1+H_0^2})y
                  \ge s+\rho H_0-L .
\]
The [two-step option](../../scripts/compact_side_energy.py)
uses \(A\) empty, the retained native normals, and sets obtained
by deleting a node of a minimal native obstruction. These
choices can only weaken the universal family of comparisons.

## One comparison for several distances

The useful finite-volume step is
[§3, Lemma 3.3](../../arxiv/linear_programming_dimension_bounds/main.tex).
Choose several comparisons at one fixed point before estimating
its squared norm. The following compact version permits the wall
distances and inner products to vary.

Let \(d_i=s_i p-V_i\) be positive multiples of actual opposite
walls. We can first project them off any common set of old
normals. This adds a nonnegative combination of those old normals
by inverse positivity. Write \(G_{ij}=V_i\cdot V_j\), and
\(X_i=x\cdot V_i\) in this paragraph. Choose \(w\) so that
\[
                w\ge0,\qquad s^t w\le1,\qquad G w\le s .
\]
Then \(y=\sum_i w_iV_i\) is a feasible Klein displacement.
Indeed
\[
                   p-y=(1-s^tw)p+\sum_i w_i d_i .
\]
Each projected-out wall has zero product with this vector.
For any selected wall the product has the sign of
\((G w)_i-s_i\). Every other original wall passes by
acuteness, including the old walls left in the face.
The chamber is compact, hence \(w^tG w<1\).
This reasoning permits repeated walls.

The farthest inequality at \(p\) gives a single matrix
\[
                   \begin{pmatrix}
                    1-w^t G w&1-w^tX\\
                    1-w^tX&1
                   \end{pmatrix}\succeq0.                 \tag{P}
\]
Indeed \(1-w^tX>0\), so this is precisely the squared
comparison. For fixed \(w\) the entries are affine in the
distance products and the projections of \(x\). In a common
interval of data take rational upper bounds for \(s,G\) in
the left sides of the weight conditions and lower bounds for
\(s\) on the right. Now the same \(w\) works throughout the
interval. On summing (P) over the interval, replace the three
constant ones by the interval mass. In particular, when using
the full spatial parts in the axial normalization,
\(G_{ij}=K_{ij}+B_{ij}+B_{ji}+C_{ij}\) and
\(X_i=x\cdot U_i+x\cdot R_i\) before averaging.
Rounding a Gram entry down in \(w^tG w\) is safe because
\(w\ge0\). The weights require a uniform justification on the
whole support of each sum. Feasibility of the weight conditions
only at the mean would not supply it.

For the LP, evaluate (P) on \((1,-a)\), obtaining
\[
                  2a\, w^tX\ge w^tG w-(1-a)^2 .
\]
Taking \(a\) near \(\sqrt{1-w^tG w}\) gives a sharp plane.
One may instead use \(w^tX\ge 1-\sqrt{1-L}\) directly
if \(L\) is a constant lower bound on \(w^tG w\). Several
resulting linear comparisons are combined on the **same**
\(x\) by the [projection test](README.md#the-scalar-certificate).
No optimization over \(w\) is necessary for validity.

For example, on the [two intervals of \(A_9\)](compact_projection.md#why-separate-edge-checks-can-miss-a-contradiction),
\(w=(.35,.70)\) gives \(|y|^2>1-.12^2\). The single
choice \(a=.12\) forces \(x\cdot y>.88\). The reflected
point \(y'\) gives the same bound, whereas
\(|y+y'|^2<2.8<1.76^2\). Two scalar planes and Cauchy
exclude this interval with \(x\) free.

For the [three-wall calculation](../../scripts/compact_shared_point.py)
keep the singleton and two directions \(i,j\) on the other
component, clearing all other old normals. The singleton
opposite is \(t p-U_S\) up to scale. The three spatial vectors
have nonnegative coordinates in \(U_i,U_j,U_S\), since their
products with the released old normals are nonnegative.
In particular, if \(V\cdot U_i=A,\ V\cdot U_j=B\) and
\(K=U_i\cdot U_j\), the two native coefficients are
\[
                b=(B-KA)/(1-K^2),\qquad a=A-Kb
\]
in the order \(a,b\) on \(U_i,U_j\). Bound \(t\) using
the common slots for these two walls. The program takes
pairs and triples of the three walls. On a support of size
\(k\) it solves each selection of \(k\) of the \(k+1\) upper
constraints on \(w\). It tests positivity and all the inequalities
on that support by exact substitution. The omitted wall passes
by acuteness or because it repeats a wall already tested. No completeness of
this choice is assumed. It evaluates the squared norm from
the lower coordinate bounds and rounds the left coefficients
of the comparison upwards. The third coordinate is charged
to the same singleton height as in the preceding test.

The slot test also makes a comparison before any of the
opposites has been fixed. Let \(X_i=x\cdot U_i,\ v=x\cdot U_S\).
For a pure singleton of tangent \(t\) with \(t^2\le2/3\), put
\(A(t)=\sqrt{(1+3t^2)/(1-t^2)}\). Then
\[
 J(t)\le v\le t,\qquad X_i\ge A(t)(1-tv)-\sqrt3\,t.
\]
Indeed in the [reciprocal argument](compact_distance_paths.md#a-reciprocal-lower-bound)
the mixed-contact and disjoint cases give
\(\sqrt{1+3t^2}-\sqrt3\,t\), sufficient since \(1-tv\le\sqrt{1-t^2}\).
The other case gives exactly the displayed formula. Only purity and
the stated bound on \(t^2\) are used up to this step.

For every axis take the union of its allowed closed time slots.
Intersect the unions over all axes. The true time belongs to the
intersection. In each surviving slot \([l,h]\) we have
\[
 X_i+c v \ge A(l)-\sqrt3\,h+
                   \big(c-h A(h)\big)v,\qquad c=0,6/5 .
\]
Take the smaller endpoint value over the allowed range of \(v\),
using \(J(l)\le v\le h\), and then the minimum over slots.
These rows and the least value of \(J(l)\) use the same singleton
as all the joint points. A difference between the two arm supports
of a fork can be ordered as in the connected case below, since
exchanging the arms fixes the singleton.

### From the walls to a symmetric LP

Here is one way to make the comparison principle exact before
estimating any distances. Take **any** subset of the walls.
Allow old walls by putting \(s_i=0,\ V_i=-n_i\). Use the
original normals in this argument. Let
\[
 W=\{w\ge0:s^tw\le1,\ Gw\le s\},\qquad
               Y(w)=\sum_i w_i V_i .
\]
The proof above shows that every \(w\in W\) represents a point
of the original chamber. This polytope is bounded. A recession
direction \(a\) would have \(a\ge0,\ s^ta=0,\ a^tGa\le0\), so
it would give a linear dependence of the old normals.

With **all** the walls, the image \(Y(W)\) is the entire closed
Klein chamber, in displacement coordinates. To see this let \(C\)
be the nonnegative cone of the original outward normals in
Lorentz space. Its polar for the Lorentz form consists of
vectors satisfying all the chamber inequalities. Every nonzero
vector of the polar is future timelike. Indeed, the time-one
slice lies strictly inside the ball by compactness and convexity.
A nonzero vector of time zero would give an unbounded direction
in that slice. A vector of negative time could be added to a
suitable positive multiple of an interior vector to give a nonzero
vector of time zero. Thus any two elements of the polar pair
nonpositively. By separation, the polar lies in its own polar
\(C\), since \(C\) is a closed finitely generated cone. In
particular each feasible \(p-y\) belongs to \(C\). Comparing time
and spatial parts gives \(s^tw=1,\ y=Y(w)\) for some \(w\ge0\),
and the chamber inequalities give \(Gw\le s\).

Only two kinds of linear solves are needed for the vertices of
\(W\). On a nonempty positive support \(I\), solve either
\[
 G_{II}w_I=s_I,\qquad\text{or}\qquad
 s_I^tw_I=1,\quad G_{I\setminus\{j\},I}w_I=s_{I\setminus\{j\}}
                      \quad(j\in I).
\]
Keep nonsingular solves that pass the inequalities. In fact a
row outside \(I\) is automatic by acuteness on the whole support
domain \(w_I\ge0,\ s_I^tw_I\le1\). An extreme point therefore
needs \(|I|\) independent tight rows from the displayed choices.
The zero vector may always be added. The function
\(1-\sqrt{1-|y|^2}-x\cdot y\) is convex, so these vertices suffice
for every comparison on \(W\).

For any retained list let \(y_i\) be its displacements,
\(b_i=1-\sqrt{1-|y_i|^2}\) and \(K_{ij}=y_i\cdot y_j\).
To test a squared energy threshold \(a\), use
\[
 M=\begin{pmatrix}a&-b^t\\-b&K\end{pmatrix},\qquad
 \max\{d:M(1,u)^t\ge d e_0,\ u\ge0\},\qquad
 \min\{h:M(1,v)^t\le h e_0,\ v\ge0\}.
\]
These are the finite-vertex programs of
[the height argument](../../arxiv/linear_programming_dimension_bounds/main.tex).
For the lift, minimize \(|X|^2\) subject to \(X\cdot y_i\ge b_i\).
The same original \(x\) is feasible. At the nearest point \(X\),
the active normals generate \(X\) with nonnegative coefficients
\(u_i\), by the supporting hyperplane condition for a polyhedron.
Thus \(Ku\ge b,\ b^tu=|X|^2\), giving \(d\ge a-|x|^2\).
The sublist with \(u_i>0\)
has \(Ku=b\) after restriction. On this sublist \(u=v\)
certifies both sides with \(d=h=a-|X|^2\). An unused inequality
can give \(Ku>b\) in its coordinate, so that \(v=u\) fails in
the dual on the full list. Selecting the sublist first avoids
this issue. Any sublist chosen before solving has the same lift,
even if it gives a weaker estimate.

For variable distances the list and the multipliers must be valid
pointwise or over an entire stated interval. The matrix \(M\)
above is for fixed data. Multiplying an unknown Gram entry by an
unknown coefficient is not a linear constraint. The interval
bounds and the moment matrices below address this distinction.
The identity for the whole chamber does not supply a bound on
the number of its walls or the number of comparison rows.

### Three nonorthogonal directions

For a connected diagram the
[three-wall calculation](../../scripts/compact_triple_support.py)
uses an arbitrary released triple \(I\), keeping the other old
normals \(J\) perpendicular to all displacements. Write \(B\)
for the old Gram matrix and \(d_i=\sqrt{(B^{-1})_{ii}}\).
If a scaled wall has spatial part \(V\) and
\(\beta_j=V\cdot n_j\), projection onto the released span gives
\[
 V^I=\sum_{i\in I} A_i U_i,\qquad
 A_i=d_i\left(\beta_i-
                  B_{iJ}B_{JJ}^{-1}\beta_J\right).
\]
Indeed this subtracts the orthogonal projection onto the
retained normals. Every coefficient multiplying a contact
\(\beta_j\) is nonnegative. Use outward intervals on these
coefficients and the unit-dual Gram \(K\) on \(I\).
For three such walls write \(L\le A\le H\) for their coefficient
matrices, one wall per row. In the test for the weights use
\(H K^+ H^t\) as the upper spatial Gram and the upper times
in \(s^t w\). Check only the walls with positive weight. The
squared length is at least \(w^t L K^- L^t w\). The coefficients
on the left of the farthest comparison may use \(H\) because
\(x\cdot U_i\ge0\). The [bounded test](../../scripts/check_compact_triple_support.py)
can omit any triple or pair. It retains the previous angular
and two-wall conditions and shares \(x\) among all the rows.

A closed interval \([l,h]\) on the squared tangent at a chosen
axis is imposed before the comparisons. At that axis, with
scaled variable \(z\), retained contact cost \(q\), and inverse
diagonal \(d_i^2\), the squared tangent is
\(1-(1-q)z^2/d_i^2\). Intersect the original range of \(z\)
with the outward enclosure obtained by solving this relation.
The endpoints \(0,1\) cover the entire range including limits.
No upper cutoff on a dihedral label or a dotted distance is used.

### The same polygon inequality at every vertex

Write \(F(Y)=-(p-x)\cdot Y\), with the maximum at \(p\)
normalized to one. Let \(q\) be **any** vertex, let \(f=F(q)\)
and take two unit duals \(u,v\) there with \(k=u\cdot v>0\).
Write \(X=F(u),\ Y=F(v)\). Whenever their opposites are
distinct, put
\[
 c(k)=\frac{1+k}{2\sqrt{k}},\qquad
 P(k)=\frac{(1+k)(1+k-\sqrt{2-2k})}{4k}.
\]
Then
\[
             X+Y\ \ge\ 2P(k)-2c(k)(1-f).                 \tag{M}
\]
The linear dependence on \(f\) lets all the rows at other vertices
use the same \(x\). No second farthest point is chosen.

Use the finite side in
[the polygon proof](../../arxiv/linear_programming_dimension_bounds/main.tex)
at \(q\). Write \(t\) for the tangent on \(u\) and \(w\) for
the ratio of the two axial wall products in the order \(v,u\).
Then \(k\le w<t<1\), and the displacement on the opposite
wall is
\[
   y=\frac{a u+b v}{t(1-kw)},\qquad
      a=t^2-w^2,\quad b=w-kt^2 .
\]
This construction only uses acuteness and the two actual sides.
The coefficient sum is at least \(1/c(k)\). Indeed
\[
 (1-k)t^2+w(1-w)\ge \frac{2\sqrt{k}}{1+k}\,t(1-kw).
\]
The difference is concave in \(w\). At \(w=k\) use \(t^2+k\ge
2t\sqrt k\) and at \(w=t\) use \(2\sqrt k\le1+k\).

Put \(h=c(k)(1-f)\). The height bound
\(f-F(y)\le\sqrt{1-|y|^2}\) becomes the comparison at unit
height with \(X,Y\) replaced by \(X+h,Y+h\).
For completeness, writing \(R^2=(1-k^2)(1-t^2)+(w-k)^2\)
and \(M^2=(1-k^2)b/k\), the finite-side calculation gives
\[
 a(1-X-h)+b(1-Y-h)
 \le\sqrt a\, R+(t-w)(w-k)\le\sqrt a\,M.
\]
Here \(M^2-R^2=(w-k)(1-kw)/k\), and
\(4k^2M^2(t-w)/(t+w)\le (1-kw)^2\) follows from
\(b\le w(1-kw)\), \(2w\le1+w\) and \(2k(1-k^2)\le1\).
These inequalities hold for every \(0<k<1\).

By inverse positivity at \(q\), each shifted value is at
least \(k\) times the other. For
\(r=(X+Y+2h)/(1+k)\) both lie in \([kr,r]\).
If \(r\ge1\) the result follows at once. Otherwise both
deficits are positive, so the arithmetic–geometric mean gives
\[
       (1-r)(1-kr)\le(1-X-h)(1-Y-h)\le(1-k^2)/(4k).
\]
The smaller root gives (M). A lower bound on \(k\) suffices
since \(c\) decreases and \(P\) increases. Indeed with
\(s=\sqrt{2-2k}\) one has
\(4P'=1+(s-1)/k^2+(1+1/k)/s>0\), using
\(1-s=(2k-1)/(1+s)\le k^2\) when \(s<1\).

The [implementation](../../scripts/compact_moved_pair_bound.py)
uses \(q\) across a single edge at \(p\). In the polygon through
this edge and another edge \(j\), the new direction at \(q\)
returns to \(p\). Its opposite differs from the one on \(j\)
whenever the two opposites differed at \(p\), since in either
description a coincidence means precisely a triangle.
Also, any path of five nodes at \(q\) has at least one bond
with distinct opposites. A common opposite on all five would
give a minimal nonspherical set with at least six walls.

For a certified lower value of \(k\), use a lower \(P_0\)
and upper \(c_0\) in (M), then rearrange it as
\[
        F(q)\le 1-P_0/c_0+(F(u)+F(v))/(2c_0).
\]
To express this in the old basis, write the scaled new wall
projected off the retained old normals as \(d=sp-V\), with
\(\sigma=d^2>0\). Then
\(q=(p+(s/\sigma)d)/\sqrt{1+s^2/\sigma}\).
Both duals at \(q\) are nonnegative combinations of the retained
normals and \(d\), by inverse positivity. Round their coefficients
upwards before using \(F(d)=s-x\cdot V>0\), as in the
[replacement calculation](../../scripts/compact_moved_rows.py).
In the path case take the coordinatewise largest left coefficients
and the smallest right side among the four alternative rows
written in the form \(a^t X\ge b\), where \(X\) here lists
the nonnegative products with the old normals at \(p\).
This row holds whichever bond has distinct opposites.

### Projecting onto faces at either end of a singleton edge

This is an additional check for a singleton with pure opposite.
Write \(U\) for its direction, \(t\) for its edge tangent,
\(v=x\cdot U,\ h=\sqrt{1-t^2}\). Use the two actual unit
walls \(U\) and \(c=(tp-U)/h\). For an opposite in the other
component, write its scaled normal as
\[
   d=s p-V-z\beta U,\qquad \gamma=-d\cdot c/z,\quad
   s t=z(\beta+h\gamma).
\]
Here \(z\) is its scale and \(V\) belongs to the large component.
Write \(E\le e_0,\ A=e_0-b_{n-2}\). The native projections
onto a Coxeter face formed by \(d\) and old normals of the
large component use the same restriction of the Gram matrix
as before. In the left side use \(x\cdot V+z\beta v\)
for the **whole** spatial product.

If \(\beta\ge1/\sqrt2\), the pair at the first end defines a
Coxeter face, since \(U\) is retained. Projecting off \(U\) gives
\[
           x\cdot V\ge s-z\sqrt{A(1-\beta^2)}.
\]
For the second end use
\[
   F(d+z\gamma c)=
     (s+z\gamma t/h)(1-tv)-x\cdot V .
\]
If \(0\le\gamma<1\), this is at most
\(z\sqrt{B(1-\gamma^2)}\), with \(B=A\) for a multiple
bond and \(B=e_0\) otherwise, by projecting onto the
intersection. If \(\gamma>1\), the vector on the left
is future timelike with nonpositive products against every
wall, giving the bound \(z\sqrt{\gamma^2-1}\).
In particular its product with \(d\) is \(z^2(1-\gamma^2)\).
Compactness rules out equality \(\gamma=1\).

For each allowed angular band the compatible intervals for
\(t\) are those of the shared segment calculation. Use the
corresponding lower bound \(L\) on \(s+z\gamma t/h\)
and the upper endpoint \(u\) for \(t\). With \(M\) the
upper bound just obtained this gives
\[
                      x\cdot V+L u v\ge L-M.
\]
Take the largest left coefficient and the smallest right side
over all surviving bands. The last band includes all sufficiently
large labels and all dotted products. The exact
[segment check](../../scripts/check_compact_paired_segment.py)
includes both alternatives there, using the actual upper bound
on \(z\gamma=(s t-z\beta)/h\) even when the angular band is
unbounded. All incidence and distance variables are as before.

### A comparison after replacing a fork tip, using only existing moments

Consider either short arm \(i\) of any \(D_n\) component of rank
nine or ten. The ambient dimension can be larger than the rank.
Write \(U=U_i\), \(X_i=x\cdot U\), \(t=\tanh L_i\),
\(h=\sqrt{1-t^2}=1-2Y_i\). The neighboring vertex
\(q=(p-tU)/h\) has \(F(q)=(1-tX_i)/h\). Scale the actual new wall
to \(tp-U-R_i\), with \(R_i\perp U\), and let its scale relative
to the unit normal be \(\ell\). Thus
\[
              \ell^2=h^2+|R_i|^2 .
\]

If \(R_i=0\), the new wall is orthogonal to all retained
normals. The remaining nodes of this fork form a detached
\(A_{n-1}\) at \(q\). Their unit duals are \(W_j\), the normalized
projections of the old duals perpendicular to \(U\), in chain
order. Choose three consecutive nodes at distance at least two
from both ends. The [interior triple lemma](compact_moved_analytic.md#interior-triples-at-any-vertex)
gives distinct opposites on at least one of the two bonds there.
For that bond \(j,j+1\) set
\[
 k_j=W_j\cdot W_{j+1},\qquad
 a_j=1-\frac{P(k_j)}{c(k_j)},\qquad
 D_j=\frac{W_j+W_{j+1}}{2c(k_j)}.
\]
Multiplying (M) by \(h/(2c(k_j))\) gives
\(1\le tX_i+h(a_j+x\cdot D_j)\).

When \(R_i\ne0\), at least one retained wall has a contact
of magnitude at least \(\ell/2\). Hence \(\ell^2\ge4h^2/3\)
and \(h\le(3+2\sqrt3)(\ell-h)\). The old residual duals are
nonnegative combinations of retained normals, so \(x\cdot D_j\ge0\).
Now \(1\le tX_i+h\) suffices. In both cases **some** bond
of the selected triple satisfies
\[
           1\le tX_i+h(a_j+x\cdot D_j)+\tfrac{13}{2}(\ell-h).
\]
The correction is exactly zero on a pure replacement.

Choose a fixed vector \(g\) in the original fork, set \(z=g\cdot U\),
and take \(b\ge0\). Bound \(a_j+g\cdot D_j\) above by \(A\),
and \(2k_j/(1+k_j)=|D_j|^2\) above by \(B\), for both choices
of the bond. Complete the square using \(g+b(tU+hD_j)\).
Since \(D_j\perp U\), the resulting inequality on the original
component is
\[
 e_D\ \ge\
  2x\cdot g-|g|^2+2b(1-zt-Ah)
              -b^2\big(t^2+B(1-t^2)\big)-13b(\ell-h).       \tag{S}
\]
Every term already has a coordinate in the distance LP. For example
\(t^2\) is the diagonal of the common time matrix. After summing
over a component type, replace each constant by that constant times
the mass, and \(h\) by the mass minus twice the corresponding
\(Y_i\). This is a pointwise lift before averaging. The chosen
bond and the opposite wall may vary with the occurrence.

To evaluate (S) in [rational arithmetic](compact_moved_spin.py),
orient the last coordinate so \(U=\mathbf1/\sqrt n\).
Put \(w_j=\mathbf1_{[1,j]}-(j/n)\mathbf1\). Then
\(W_j=w_j/|w_j|\), \(w_j\cdot w_l=\min(j,l)-jl/n\).
Expand \(g=zU+\sum r_j w_j\) with arbitrary rational \(z,r_j\).
For \(j\le n-2\), \(x\cdot w_j=\sqrt{j}X_j-jX_i/\sqrt n\).
At the last position replace \(\sqrt{j}X_j\) by
\(\sqrt n(X_i+X_{i'})/2\) with \(i'\) the other short arm.
Round the coefficients of the nonnegative \(X\)'s down and the
two maxima up. These choices weaken (S).

### A transverse correction and a path lemma

Here is a more local version of the interior triple argument.
At **any** vertex, on **any** simple path of seven nodes, the
middle three cannot have one common opposite. Here all six
bonds are simple. Extra branches are allowed.

Number the path \(-3,\ldots,3\), with \(J=\{-1,0,1\}\).
If \(d\) closes all three directions, a minimal nonspherical
set in the vertex together with \(d\) contains \(d,J\)
and at most one further node \(a\). Indeed deleting any member
of \(J\) makes the replacement spherical. There are no dotted
edges in the minimal set. Call a bond of label at least four heavy.

* A heavy bond from \(d\) to an outer node of \(J\) is impossible.
  Delete the other outer node. A heavy attachment to a node with
  two retained neighbors already violates positive definiteness.
  At the centre, label at least five fails on the retained simple
  path of four after one outer deletion. A double bond there
  fails on the star with the two outer nodes, a proper subset
  of the vertex plus \(d\) which would be affine if no other
  edges were present. An extra contact to either neighbor gives
  a cycle surviving the deletion of the opposite neighbor.
* Since a Lannér diagram requires a heavy bond, \(a\) exists and
  \(d,a\) is heavy. An old heavy bond from \(a\) into \(J\)
  is impossible by the same two-neighbor test. A simple contact
  of \(d\) to an outer node is also impossible. Deleting the other
  outer node leaves at least cost \(1/2\) there (inverse diagonal
  at least two) and at least \(1/2\) at \(a\). These costs add
  by inverse positivity.
* If \(d\) contacts 0, an edge from \(a\) to \(J\) creates a cycle
  surviving one outer deletion. Otherwise the double bond at
  \(a,d\) gives the affine diagram with centre 0, leaves
  \(-1,1\) and arm \(d,a\). At label at least five the costs
  after one outer deletion are at least \(2/5+\cos^2(\pi/5)>1\).
  Hence \(d\) has no contact with \(J\).
* Now \(a\) attaches to \(J\). At 0 the same affine diagram
  or the same cost test applies with \(a,d\) exchanged. At 1,
  delete \(-1\). If \(a=2\), its other neighbor 3 gives the
  two-neighbor test. Otherwise \(0,1,2,a\) contain the \(D_4\)
  star, with inverse diagonal two at \(a\), so its heavy
  attachment fails. The argument at \(-1\) is symmetric.

For a tilted spin replacement the entire old chain is still
present at \(q\). Put \(H=(tp-U)/h\), the returning unit
dual, and let \(L_j=R_i\cdot W_j\). The other unit duals
on the chain are
\[
                 \frac{h W_j+L_j H}{\sqrt{h^2+L_j^2}} .
\]
This follows by orthogonality to the new wall \(hH-R_i\).
In particular the correlation on a bond is at least the
old \(k_j\). To see this, write \(u=L_j/h,v=L_{j+1}/h\).
Inverse positivity gives \(u\ge k_j v,\ v\ge k_j u\) by
projecting away either chain dual. Thus
\(k_j(u^2+v^2)\le2uv\), and
\((k_j+uv)^2\ge k_j^2(1+u^2)(1+v^2)\).

Since \(F(H)\le1\), multiplying (M) by \(h\) in its
rearranged form shows that for **some** bond of the chosen
interior triple
\[
           1\le tX_i+h(a_j+x\cdot D_j)+R_i\cdot D_j .
\]
If the middle node is \(k\), the last term is at most
\[
  C_i=\tfrac12(1+1/\min(k_{k-1},k_k))\,
               \sqrt{n/(n-k)}\, B_{ik},
  \qquad B_{ik}=R_i\cdot U_k .
\]
Here \(U_k\) is the old unit dual at chain position \(k\).
Use \(L_k=\sqrt{n/(n-k)} B_{ik}\), the two ratio inequalities
and \(c\ge1\). Consequently (S) holds also with the last
subtraction replaced by \(2b C_i\). This involves just one
entry of the transverse matrix. It vanishes when the tilt
is entirely in a different component.

### An endpoint formula for a whole edge interval

Here is a variant useful in the local price calculations.
It keeps both the actual height and the returning direction in
the polygon inequality. Use the same \(H,t,h\) as above and set
\(X=x\cdot U\). At the two ends of the original edge we have
\[
          f=F(q)=(1-tX)/h,\qquad F(H)=(t-X)/h .
\]
In particular \(J(t)=t/(1+h)\le X\le t\), since \(f\le1\)
and \(F(H)\ge0\). Use this test only when the replacement
has no outside contact.

Let \(C\) be the Gram inverse on the retained nodes, with
the deleted position padded with zeros. Let \(\beta\) be the
magnitudes of the unit replacement's contacts on those nodes,
\(s=C\beta\), \(\sigma^2=1-\beta^t C\beta\). Thus the actual
wall is \(\sigma H-\sum s_j n_j\). The returning unit dual
is \(H\), and the others are
\[
      \frac{\sum_k C_{jk} n_k+(s_j/\sigma)H}
           {\sqrt{C_{jj}+(s_j/\sigma)^2}} .
\]
All the coefficients and the mutual angles in this basis depend
only on the retained contacts. For two directions with distinct
opposites, substitution in (M) therefore gives
\[
        f \le a+D\cdot x+B F(H)
\]
where \(D\) is a nonnegative combination of the retained
normals. Each coefficient may be increased, since \(F\) is
nonnegative there and on \(H\). If a positive lower bound on
\(\sigma\) or the correlation is unavailable, omit the test.

For any \(\mu>0\) and all \(t\) in a closed interval \([l,u]\),
\[
    \mu X+D\cdot x\ \ge\
    \min_{z\in\{l,u\}}\min\big\{1+(\mu-B)J(z),
                    \sqrt{1-z^2}+\mu z\big\}-a .             \tag{E}
\]
Indeed \(f-BF(H)+\mu X\) is affine in \(X\) for fixed \(t\).
At \(X=J(t)\) one has \(f=1,\ F(H)=J(t)\), and at
\(X=t\) one has \(f=h,\ F(H)=0\). The two functions of \(t\)
are monotone and concave, respectively. Their minima occur
at endpoints. The formula is continuous at \(u=1\) and works
on a singleton interval. No edge of infinite length is assumed.

In [the endpoint calculation](../../scripts/compact_moved_endpoints.py),
use any path of five, the middle triple of a simple path of
seven, or a separated returning pair. Divide each option by
its own positive \(\mu\). Take coordinatewise maxima for the
left coefficients in the old normal basis and the minimum
of the right sides. This is a valid row on the common old
centre since \(x\cdot n_j\ge0\). The same formula applies with
an additional isolated component when the new wall has no
contact there. On the other cells the previous comparisons
remain valid. The slopes merely select rows. The endpoint
values and all signs used in (E) are checked by outward
integer rounding.

### Symmetry of the two short arms

In the [connected check](../../scripts/check_compact_joint_faces.py)
one may label the two short arms of a fork in either order.
For each arm take the set of old nodes contacted by its opposite,
listing the node of the arm itself first if present, then the
other arm if present, then all remaining nodes in their fixed
order. Use indices \(-2,-1\) for the two relative positions.
Compare the two lists lexicographically, breaking a tie by the
height \(s/z\) of the actual unit wall. Interchanging the arms
interchanges these two keys. Thus we may label them in increasing
order. Equal keys are allowed. For equal lists an interval pair
is removed only if the smallest possible first height exceeds
the largest possible second height, tested by cross multiplication.
This also works when a lower bound on \(z\) vanishes. No bound
on the labels or on dotted distances enters this symmetry.

## A matrix of wall distances

The [face model](compact_face_distances.md) uses joint moments of
two opposite distances at a time. Here is a single extension that
records all directions of a component at once. It leaves all the
earlier variables and constraints in place.

For one occurrence of type \(D\), let \(x\) be the **whole**
farthest vector. Divide each opposite wall normal by the positive
axial coefficient of its spatial part. The result is
\[
 T_i p - V_i,\qquad V_i\cdot U_i=1,\qquad
 V_i=U_i+R_i,\quad R_i\perp U_i .
\]
The time coefficient is exactly the old \(T_i=\tanh L_i\). In
particular \(|V_i|=T_i/Z_i\). This normalization is bounded even
as a wall moves out along a ray. If \(k_*\) is the smallest lower
bound on a correlation and \(\lambda=1\) in full rank, \(1/2\)
otherwise, then \(|V_i|\le 1/(k_*\sqrt\lambda)\) by the
[distance inequalities](compact_distances.md#distance-variables).
Write \(M\) for a rational upper bound on this quantity.

Take the same marginal over all occurrences as before. Write
\(m=N_D,\ X_i=\langle x\cdot U_i\rangle,\ z_i=\langle x\cdot R_i\rangle\)
and
\[
 A_{ij}=\langle T_i T_j\rangle,\quad B_{ij}=\langle R_i\cdot U_j\rangle,
 \qquad C_{ij}=\langle R_i\cdot R_j\rangle .
\]
Here angle brackets mean sums. Put \(c_D=E_D+\sum_F V_{FD}\),
the sum of the **total** energies at those occurrences. The two
matrices
\[
 \begin{pmatrix}m&T^t\\T&A\end{pmatrix},\qquad
 \begin{pmatrix}
 c_D & X^t & z^t\\
 X & mK^+ & B^t\\
 z & B & C
 \end{pmatrix}
 \quad\text{are positive semidefinite}.
\]
Use the old rational Loewner majorant \(K^+\) in the second
matrix. The assertion is just the Gram identity on \((1,T)\)
and \((x,U,R)\), followed by addition of one positive semidefinite
matrix. In a displayed matrix or summed linear condition the
symbols \(T,Z,Y\) stand for their existing marginal sums.

All of the following comparisons give linear constraints or
two-dimensional blocks. To see them, evaluate them on **one**
occurrence and then add.

* Every \(R_i\) is a nonnegative combination of old normals
  other than \(n_i\), including those in other components. Indeed
  it is the projection off \(U_i\) in the spatial subspace,
  with nonnegative contacts and inverse-positive retained Gram.
  Thus \(z_i,B_{ij}\ge0,\ B_{ii}=0\), and interiority gives
  \(X_i+z_i\le T_i\).
* Write \(l=|V_i|\). Then
  \(C_{ii}=l^2-1\ge2(T_i-Z_i)\), since
  \(T_i-Z_i=T_i(1-1/l)\). Also
  \(C_{ii}\le M(1+M)(1-Z_i)\) and
  \(C_{ii}\le1/(k_*^2\lambda)-1\).
* Bounds on \(A_{ij}\) follow from \(0\le T_i,T_j\le1\) and
  \(A_{ii}=4Y_i(1-Y_i)\). In particular
  \(\left(\begin{smallmatrix}1&2Y_i\\2Y_i&4Y_i-A_{ii}\end{smallmatrix}\right)\)
  is positive semidefinite. Apply any fixed test vector to
  every positive semidefinite matrix to obtain a linear row.
* Let \(k\le K_{ij}\le u,\ \tau=1-\delta_{ij}\). For distinct
  walls use shadow and acuteness, and for common walls use
  \(|V_i|,|V_j|\le M\). This gives
  \[
  \begin{aligned}
  k+B_{ij}&\le\min(M,A_{ij}+M\tau),\\
  k+B_{ij}+B_{ji}+C_{ij}&\le A_{ij}
                          +\tau/(\lambda k_*^2).
  \end{aligned}
  \]
  If the wall is common, \(V_i\cdot U_j=T_i/T_j\).
  Hence \(u+B_{ij}\ge T_i-\delta_{ij}\) and
  \(B_{ij}+B_{ji}\ge2(1-u)\tau\) by the arithmetic-geometric
  mean inequality. Both are automatic for distinct walls.

For the connected \(B,D\) types we also use the terminal
constraints above. When the first wall closes the first four
directions, \(T_i=\sqrt{i(\sqrt5-2)}\) in one-based indexing.
Upper bounds in order are \(.486,.688,.843,.973\), with
\(T_1>.485\). When it closes just the first two, either
\(\cos^2(\pi/m)\ge\cos^2(\pi/7)>.81\) in the one-contact case
or \(\gamma\ge1/\sqrt2\) in the second case. Both imply
\(T_1>.61\). If only direction 1 is closed, the contact there
is dotted and \(T_1>1/\sqrt2>.707\). This explains the
additional linear bounds on the same distances.

### The first missing angle

In the [trial check](../../results/compact_crosswall1_20261223.json)
a point of energy \(9/10\) passes the wall Gram constraints
above in both dimensions. Its first two times in \(D_n\)
are \(2w/(1+w^2)\) for \(w=.52,.648\). Both transverse
norms vanish and the diagonal time moments are the squares
of the first moments. Thus in an actual lift the two scaled
wall normals would be \(T_i p-U_i\) with fixed \(T_i\).
Their negative product after normalization would be
\[
      \frac{T_1 T_2-1/\sqrt2}
           {\sqrt{(1-T_1^2)(1-T_2^2)}}\in(.16,.18).
\]
This cannot occur. Distinct unit walls have negative product
of magnitude zero or at least \(1/2\), and the axes are
different.

Here is a linear way to remove this defect for **every** type
and pair. Suppose \(k\le K_{ij}\le u\). Choose \(a,b,r>0\)
such that \([a-r,a+r]\) and \([b-r,b+r]\) lie in \((0,1)\).
Put \(t=a+r,\ v=b+r\) and test
\[
 (a-r)(b-r)>u,\quad
 4(tv-k)^2<(1-t^2)(1-v^2),\quad
 3r^2<1-\max(t,v)^2 .
\]
Whenever these hold impose
\[
 A_{ii}-2aT_i+A_{jj}-2bT_j+
     (a^2+b^2-r^2)m+C_{ii}+C_{jj}\ge0 .
\]
Indeed a violation at one occurrence puts both times
in the indicated intervals and gives \(|R_i|,|R_j|<r\).
A nonzero \(R_i\) requires a contact to a retained old
normal. Its magnitude before scaling is at least \(1/2\).
Thus \(4|R_i|^2\ge1+|R_i|^2-T_i^2\), contradicting
the last strict test. With both transverse vectors zero the
first two tests put the contact strictly between zero and
\(1/2\).

The [comparison](compact_angle_gap.py) starts near the middle
of the missing interval in squared time when both times are
equal. Its endpoints are \(k\) and \((1+2k)/3\) for
correlation \(k\). Vary their common time by reciprocal factors
\(19/20,20/19\) to test unequal times as well. The displayed
strict tests decide whether any proposed row is used.

The [exact comparison](../../results/compact_gapwall1_20261223.json)
rejects the first point on two pairs in dimension 9 and three in
dimension 10. A second rational point uses \(w_i\pm1/25\)
with equal mass, independently in each coordinate. Here \(w_i\)
is the original value of \(\tanh(L_i/2)\) in the first point.
Use first and second moments of the new edge times and products
of first moments in different coordinates. The resulting values
pass all the tested rows and Gram blocks. This gives a useful
limitation of the cut. The second point is a feasible array of
moments, with no implication that the supporting times can occur
simultaneously at a vertex.

### One quadratic inequality for the whole angle interval

A single polynomial can replace the small boxes when testing a new
pair. We retain the box inequalities in extensions of the earlier
model. Write \(u=T_i,v=T_j,\ x=(u+v)/2,\ y=(u-v)/2\), and choose
\(0<a<b<1\) such that \(K\le U\le a^2\) and \(3b^2\le1+2K\)
for the actual correlation \(K\). Choose \(r>0\) satisfying
\[
  2ar\ge b-a,\qquad 4(1-a)(1-b)r\ge(b-a)^2,
\]
and the following univariate cubic inequality on \(a\le x\le b\).
\[
 3(r(b+x)+x-a)
    \big[r(1-2U+x^2)-(x-a)(b-x)\big]\ge4r(x-a).
\]
Use the row
\[
       (x-a)(x-b)+r y^2+3r(|R_i|^2+|R_j|^2)\ge0.       \tag{2}
\]
After summation this is linear in the two time moments and the
transverse Gram diagonal.

Only \(a<x<b\) needs proof. Put \(D=(x-a)(b-x)\).
If either transverse vector is nonzero, say \(R_i\), a retained
contact gives \(3|R_i|^2\ge1-u^2\ge(1-u)(1-v)=(1-x)^2-y^2\).
The second test on \(r\) gives \(D\le r(1-x)^2\) by completing
a square.

With both transverse vectors zero the two walls are distinct.
Set \(q=uv=x^2-y^2\). A right angle gives \(q=K\), so
\(y^2\ge x^2-a^2\), and the first test on \(r\) suffices.
Otherwise \(q>K\) and the absolute product is at least \(1/2\).
This gives
\[
 4y^2\ge (1-q)^2-4(q-K)^2
       =(1+2K-3q)(1-2K+q).
\]
If \(r y^2<D\), then \(q>x^2-D/r\).
Put \(A=1-2U+x^2-D/r\). The cubic test says
\(3(r(b+x)+x-a)A\ge4(x-a)\), so \(A>0\). The last display
would imply \(4y^2\ge 3(b^2-x^2+y^2)A\), which contradicts
\(y^2<D/r\) after division by \(y^2\). For \(y=0\) the displayed
inequality is already impossible. This proves (2).

For every adjacent pair the following uniform choice suffices.
Write \(a=\sqrt K,\ b=\sqrt{(1+2K)/3},\ d=b-a,\ U=K\).
For \(K\ge1/2\) one can take **\(r=1/12\)**. Indeed
\(d\le a/6\) and \(1=a^2+6ad+3d^2\). For the second test use
\((1-a)(1-b)=6d^2(a+b)^2/((1+a)(1+b))\ge3d^2\).
Substitute \(x=a+td\) into the cubic, taking the difference of
its two sides and multiplying by \(48/d\). The result is
\[
  (2a+d+13dt)(6a+3d+(2a-12d)t+13dt^2)-16t .
\]
Its coefficients in order on
\((1-t)^3,t(1-t)^2,t^2(1-t),t^3\) are
\[
  3(2a+d)^2,\quad 24a^2-4ad-12d^2,\quad
       12a^2+8ad-176d^2,\quad 24ad+8d^2,
\]
all nonnegative. Rounding \(a\) up and \(b\) down preserves
the inequality, since it can only decrease the penalty \(D\)
on the reduced interval.

The [coefficient test](compact_angle_support.py) checks the two
scalar inequalities and the Bernstein coefficients of the cubic.
It accepts a coefficient only when each interval has nonnegative
coefficients. Either half may be subdivided again. Any uncovered
choice is omitted from the model.

### The scale of an opposite wall

The [wall-height argument](compact_marked_wall.md) bounds
\(F(c)\) by \(h=11/20\) for every unit wall, in both dimensions.
For an occurrence define \(l_i>0\) by
\(T_i p-V_i=l_i c_i\) with \(c_i\) the actual unit normal.
Then
\[
 \begin{split}
   0 \le T_i-X_i-z_i &\le h l_i ,\\
   l_i^2 &= 1-T_i^2+|R_i|^2,\\
   0\le l_i-(1-2Y_i) &\le |R_i|.
 \end{split}
\]
The last line is the triangle inequality since
\(1-2Y_i=\sqrt{1-T_i^2}\). Introduce one marginal \(L_i\)
for \(l_i\). Use the first line and \(L_i\ge m-2Y_i\),
and the two matrices
\[
 \begin{pmatrix}m&L_i\\L_i&m+C_{ii}-A_{ii}\end{pmatrix},
 \qquad
 \begin{pmatrix}m&L_i-m+2Y_i\\L_i-m+2Y_i&C_{ii}\end{pmatrix}
 \succeq0.
\]
These follow by summing the positive semidefinite matrices
on individual occurrences. Test each on vectors \((u,-1)\)
for rational \(u>0\) for the LP. Keeping the same variable
\(L_i\) in both blocks matters. For instance \(C_{ii}=0\)
forces \(L_i=m-2Y_i\), even when the edge time has variance.

### Normalizing the height bound by the radius

There is a further use for the [transfer at \(1/2\)](compact_marked_wall.md#optional-extension-of-the-transfer-to-age12).
Let \(E=|x|^2\) as before. In dimensions nine and ten we claim
for every actual unit wall \(d\) that
\[
                        F(d)\le(11/20)\sqrt E .             \tag{H}
\]
The factor \(\sqrt E\) belongs to the whole chamber, even if
\(d\) is selected from one component.

Indeed \(E\ge17/20\) by the previous face estimate. If (H) fails,
choose the maximum on the facet of \(d\) as in the marked-wall
argument. In its notation
\[
  H\le1,\quad e=1-(1-E)/H^2\le E,\qquad
  a=F(d)/H>.55\sqrt E>1/2 .
\]
The half-edge and native norm tests therefore still apply.
For a marked singleton use the unmarked price \(.6975\)
of the transfer at \(1/2\). It exceeds \(e-a^2<.6975 E\).
In every other marked component the transfer gives (3) there
on **all other components**, since its exceptional singleton
requires the marked wall itself to be isolated. Thus the same
unmarked price arguments apply with their original energies.

Here is why no marked-component comparison needs rescaling.
Whenever a projection of squared length \(P\) is orthogonal
to the marked subset of normals with inverse diagonal \(c\)
and to the other components of total energy \(L\), one has
\[
          P+L\le e-c a^2 < E(1-.55^2c)\le 1-.55^2c .
\]
If the parenthesis is nonpositive the preceding strict
inequality already gives a contradiction. Take \(P=0\) for
the full marked component. This recovers both the strict
energy cap in (2) and every cap in (10) of the marked-wall
proof. The charge of \(.55^2\) on the unmarked axis of the
marked dihedral is the same calculation with \(c=1\),
as is the charge in the rank-three label-seven case. The
remaining tests there use the unchanged lower bounds on
unmarked projections or the actual products of walls.
This proves (H) without assuming \(a\ge.55\) on the facet.

For a global cap \(E\le e_0\) the row for a wall of scale
\(\ell\) can therefore use \(.55\sqrt{e_0}\,\ell\) on the
right. The local endpoint check uses this cap also when the
wall has a contact to a singleton, retaining its projection
in the left side. Without imposing a cap, put
\(f=T_i-X_i-x\cdot R_i\). The following matrix is positive
semidefinite at each occurrence by (H):
\[
       \begin{pmatrix}
         (11/20)^2 E & f\\ f & 1+C_{ii}-A_{ii}
       \end{pmatrix}.
\]
The bottom entry is \(\ell^2\), and \(f\) is nonnegative
by interiority. After averaging, the top entry uses the
energy on the marked component plus the conditional energies
on its partners. Test the summed matrix on \((1,-s)\) for
any positive rational \(s\) to obtain an LP row.

### A sum of heights on two intersecting walls

The following additional comparison at the full cap is separate
from the individual wall-height check. It is a proposed consequence
of the same transfer estimates. For two **distinct walls meeting in
the chamber**, in dimension nine or ten,
\[
                    F(c)+F(d)\le 21/20 .                   \tag{W}
\]

Suppose the sum is larger. Both values exceed \(1/2\) by
the individual \(11/20\) estimate. Maximize \(F\) on the common
face, obtaining a vertex \(q\), and write \(F/H\) at \(q\) as
in the marked-wall proof. Put \(a=F(c)/H,\ b=F(d)/H\).
Then \(a,b>1/2,\ a+b>1.05\), and the total normalized energy
at \(q\) is less than one.

The marks are in different components. Otherwise take the path
joining them, say with \(m\) nodes. Replacing its weights by
\(1/2\) can only decrease the inverse Gram entries, by the
nonnegative series for the inverse. The cost just on the two
end coordinates is at least
\[
         (a+b)^2+\frac{m-1}{m+1}(a-b)^2>1
\]
from the inverse for \(A_m\). In particular \(c\perp d\).

**Transfer to the remaining components.** The
[marked-wall argument](compact_marked_wall.md#what-survives-at-a-facet-maximum)
through the native norm test uses only \(X_i>t_i/2\).
This holds for both marks by their size and on all other
axes by maximality on the common face. For a wall closing
an unmarked component project off **both** marks in (3)
of that argument. With products of magnitudes \(\beta,\gamma\)
on \(c,d\), the new squared norm parameter is
\(u^2=B-1+\beta^2+\gamma^2\), where \(B\) is the native
squared norm. The subtracted amount is \(a\beta+b\gamma\),
at least \(\sqrt{\beta^2+\gamma^2}/2\).
The projections satisfy every wall as before, since \(c,d\)
are perpendicular and all other off-diagonal products
are nonpositive. Thus use the
[transfer at \(1/2\)](compact_marked_wall.md#optional-extension-of-the-transfer-to-age12)
with contact \(\sqrt{\beta^2+\gamma^2}\). The only step using
discreteness before reducing to a single contact is that
a nonzero contact smaller than \(1/\sqrt2\) is \(1/2\).
This remains true. After reduction the only outside contact
is a simple one at an isolated mark.

For clarity about the two possible exceptions in that transfer,
a dihedral of the exceptional kind has energy above .31 and
can be counted as a high dihedral. An exceptional singleton
has energy above .08 and wall height \(s\) in \((.538,.625)\)
at \(q\). There cannot be two. Their common product magnitude
would be \(s_1s_2\) at different marks and \(s_1s_2-1/4\)
at the same mark, strictly between zero and \(1/2\) in either
case. The singleton is above every .077 purity test and has
no contact on another unmarked component. Thus we use precisely
the unmarked pair estimates justified at the end of the transfer.
Every ordinary two-axis comparison used there retains both marks.

For unmarked total rank \(r\) the following estimates on \(L\)
suffice.
\[
\begin{array}{c|rrrrrr}
 r&2&3&4&5&6&7,8\\\hline
 L\ge&.09&.298&.298&.388&.399&.45
\end{array}
\]
In particular the last column needs .45. With just two
components the smallest possible splits to check are
\(1,6\), \(2,5\), \(3,4\) and \(4,4\), all giving at
least .538. With three components a rank of at least three
is present since \(r\ge7\). This gives at least \(.298+p_0\).
With four or more the pair estimates give \(2p_0\).

For one component use the individual prices. For two use
\(p_0\) on two singletons, \(g\) on any other pair, .402
on \(1,4\), and the sum of individual prices elsewhere
when stronger. Three ranks of size at most two use \(3g/2\)
if at most one is a singleton, and otherwise \(3p_0/2\).
With a rank at least three use \(.298+p_0\).
Four or more give at least \(2p_0\).

**Location of the marks.** Write \(k\ge l\) for the two
marked ranks and \(u,v\) for their inverse diagonals.
The minimum diagonal in rank \(k\) is \(2k/(k+1)\).
Use
\[
                        ua^2+vb^2+L<1 .                  \tag{W1}
\]
The minimum of \(ua^2+vb^2\) under the weak size restrictions
is obtained by setting \(b=1.05-a\) and clipping
\(1.05v/(u+v)\) to \([.5,.55]\). Substitution in (W1)
leaves only \(k\ge6\), \(k=5,l\ge2\) or \(k=4,l=3,4\).
For example the lower bound at \(5,1\) is
\(5/12+.55^2+.298>1\), and at \(4,1\) it is
\(.4+.55^2+.298>1\).

If \(k\ge5\), the mark of rank \(k\) must be the first
node of \(A_k,B_k,D_k\), starting at a simple end.
Indeed \(u\ge2.8\) already costs at least
\(.7+.55^2>1\) together with the other mark.
The remaining nonterminal or exceptional possibilities
have \(u=5/2,8/3\) in rank five or \(8/3\) in rank six,
using the inverse diagonals in the
[marked-component calculation](compact_marked_wall.md#the-marked-component).
For \(l\ge2\) use \(u/4+(4/3)(.55)^2>1\).
At \(6,1\) add .09 to \(u/4+.55^2\).

**Large marked component.** Use only the unmarked axes
of this component. For a pair the squared projection \(P\)
satisfies \(P<1-a^2-b^2<.449\). For a pair starting at
3 or later the first two old normals give
\(P<1-(4/3)a^2-b^2<.365\).
Distinct opposites require \(P\ge J(K)\) as in (10) of
the marked argument. For \(k\ge6\) the adjacent cosine
on these latter bonds is at least \(\sqrt{5/12}\),
with \(J(\sqrt{5/12})>.365\). This includes the two fork
bonds. Hence 3 through \(k\) all tie, impossible at \(k\ge7\).
At \(k=6\) the bond \(2,3\) also ties. Its squared
correlation is at least \(8/15\). For \(l=1\) subtract
another .09 from the .449 cap, and for \(l\ge2\) use
\(P<1-a^2-(4/3)b^2<.365\). This gives five ties.

At \(k=5,l\ge2\) use .365 on \(2,3\), and on subsequent
bonds use \(P<1-4(a^2+b^2)/3<.266\). The squared
correlations are at least \(1/2\) and \(2/5\), respectively.
The resulting four ties are impossible by the
[rank-five fork and chain tests](compact_marked_wall.md#stem-and-fork).
The \(D_5\) test is combinatorial. In \(B_5\) the retained
cost at 4 is at least \(3/4\) with \(s^2\ge5/4+\sqrt2\),
forcing \(X_4^2>.266\). In \(A_5\) the terminal five
forces \(X_2^2>.41\). All these comparisons use axes on
the common face.

**Ranks four and three.** For \(4,3\) one has \(L\ge.09\);
hence either diagonal at least two violates (W1).
For \(4,4\) at least one diagonal is less than two.
Thus in both cases there is an \(A_4\) marked at an end.
On it \(P<.35\) on \(2,3\) and \(P<.267\) on \(3,4\)
by (W1) with the cost of the mark reduced to \(a^2\)
and \(4a^2/3\) respectively. Both pairs tie, since the
respective cosines are \(2/3,\sqrt{3/8}\).
The [three tied directions](compact_marked_wall.md#chains-of-ranks-three-and-four)
force a pure five at 4. Indeed two contacts would give
\(s^2>.48\) and retained cost at least \(5/6\) at 3,
so \(X_3^2>.267\). A single contact at 3 with label five
gives the stronger obstruction \(s^2\ge(12/5)\cos^2(\pi/5)-1\)
and retained cost at least \(3\cos^2(\pi/5)/2\) at 4.
A five at 1 gives \(X_4^2>.30\). The other exclusions in
that test are by spherical deletion or the native norm alone.

The pure wall has squared height less than .048. A second
such \(A_4\) gives a forbidden positive product magnitude
below \(1/2\). If the other rank four has diagonal at least
two then \(L<1-.5-1.6(.55)^2=.016\). The remaining
rank must be one. Its singleton is pure with squared height
at most \(H_0(.016)\), again giving a forbidden product.

In the case \(4,3\) the other mark is at an end of \(A_3\).
There \(P<1-.09-.55^2-1.6(.5)^2=.2075\) on \(2,3\).
On 3 alone \(P<1-.09-(4/3+1.6)/4<.177\).
Hence the two directions tie. In the corresponding \(A_3\)
test the two-contact lower bounds on \(X_2^2,X_3^2\)
respectively follow from \(s^2>.478,\ q_2\ge3/4\)
and \(s^2>.95,\ q_3\ge1/3\), both above the stated caps.
A lone five at 2 forces \(X_3^2>.29\). The only remaining
case, a seven at 3, gives a pure wall of squared height
below .218. Its product with the pure \(A_4\) wall is
again forbidden. This proves (W).

### A linear row for arbitrary pairs

For two opposite walls in a single old component, use their
scales \(l,r\) and write \(f_i,f_j\) for their scaled heights.
Set \(D=.55(l+r)-f_i-f_j\) and
\(\Delta=T_i T_j-V_i\cdot V_j\), so that
\(\Delta=\gamma lr\) with \(\gamma\) the negative inner
product of the unit walls. For distinct walls with
\(\gamma\le3/2\) we have \(D\ge\min(l,r)/20\).
For meeting walls this follows from (W). Otherwise the sum of
their two unit normals is future timelike, with nonpositive
product against every wall, including each summand since
\(1-\gamma<0\). Thus the sum of the unit heights is at most
\(\sqrt{2(\gamma-1)}\le1\). For larger products we simply use
\(\Delta\ge3lr/2\). In all cases \(D\ge0\).

For any \(\lambda>0\), completing a square gives
\[
       p=\lambda(l+r)-(\lambda^2+l^2+r^2)/2
            \le\min\{lr,\lambda\min(l,r)\}.
\]
The first bound follows from \((l+r-\lambda)^2\ge0\);
for the second use \((\max(l,r)-\lambda)^2\ge0\).
Consequently the following holds pointwise:
\[
        20\lambda D+\tfrac23\Delta+
        \tfrac53 M^2(1-\delta_{ij})\ \ge\ p .             \tag{W2}
\]
For equal walls \(\Delta=-lr\) and \(M\) bounds either scale,
explaining the last term. For distinct walls this is the preceding
two-case estimate. The averages of all entries are already LP
coordinates. Replace the constant one by mass and the two squared
scales by \(m+C_{ii}-A_{ii}\) and \(m+C_{jj}-A_{jj}\).
In \(\Delta\) round the old axis correlation down. No assumption
of independence between the two lengths is used.

### What the new moments exclude

The [height and angle check](../../results/compact_scalewall2_20261223.json)
rejects the earlier two-point array at \(9/10\) in both dimensions.
It violates the first angular support on \(D_n\) and several height
bounds. A different array at the same energy survives. For the first
\(n-2\) positions take that many entries of
\[
 (.52,.635,.69,.718,.741,.759,.772,.783)
\]
and take \(.742\) for both short arms. At each entry \(w\), use equal
masses at \(w-\delta,w+\delta\) with \(\delta=1/18\) on the first
axis and \(1/25\) elsewhere. For an atom \(u\), take
\(T=Z=2u/(1+u^2)\), \(Y=uT/2\) and \(l=1-2Y\). Use products of means
for off-diagonal time moments and the means of squares on the diagonal.
The transverse vectors vanish. The other coordinates are given by the
[transverse test](compact_transverse.py).

These data illustrate the difference between a moment certificate and
a construction. The independent product distribution includes the
pair of smaller atoms \(u=.52-1/18,\ v=.635-1/25\). There
\[
 \frac{2u}{1+u^2}\frac{2v}{1+v^2}<1/\sqrt2,
\]
violating acuteness of distinct pure opposites. The product of
the two mean times passes the corresponding linear row. A check
of the averaged inequalities gives no realization of this
distribution by chambers.

### Allocation of short walls in the LP

In a [sorted rank event](compact_distance_marginals.md) write
\(m\) for its mass and \(E_i\) for the energy in position \(i\).
When using the alternatives above in ranks five and six, give each
such position one extra variable \(a_i\). It is the mass on which
that position has a short wall. Two different positions cannot both
have one. Thus
\[
        a_i\ge0,\qquad \sum a_i\le m,\qquad
        E_i\ge l_i m-(l_i-b_i)a_i,
\]
where \(l_i=.586,.61\) and \(b_i=.448,.56\) respectively.
The remaining positions have rank at most four. Write \(A\) for the
larger of the sum of their ordinary individual prices and their
ordinary pair price when there are two. Here we include the
\(.44\) and \(.357\) comparisons above. Let \(S\) be their sum
of prices in the presence of a short wall. In ranks one to four
we take \(.18,.2679,.414,.414\), with the second entry raised
to \(.284\) next to a short five. Their energy sum is
at least
\[
                       A m+(S-A)\sum a_i.
\]
An empty sum contributes zero. These rows use unconditional
marginals of the same ranks as before, so no conditional counts
of the full vertex diagrams are needed.

A direct LP certificate adds the price rows and puts weight
\(d=\max(0,\max_i(l_i-b_i+A-S))\) on \(m-\sum a_i\).
Add \((d-l_i+b_i-A+S)a_i\) for each position. This gives a
lower bound \((A+\sum l_i-d)m\) on the energy of the event. One
may keep an earlier bound whenever it is stronger.

## Testing the angle against the neighboring edge

A further relaxation can distinguish the two atoms in the last
array. The following is a local strengthening for the next model.
It is separate from the certificates at \(9/10\).

At a single occurrence put \(w=W_i\), \(v=T_j\) and
\(t(w)=2w/(1+w^2)=T_i\). Let \(m\) denote the occurrence mass,
\(k\) the lower bound on \(U_i\cdot U_j\), and
\(\tau=m-\delta_{ij}\) the mass with a common opposite.
For distinct opposites we have \(t(w)v\ge k\). Weight the
comparison by the square of any linear polynomial in \(w\),
divided by \(1+w^2\). This tests the varying edge time in the
same occurrence as its neighbor.

Write \(y_s\) and \(u_s\) for the sums of \(w^s/(1+w^2)^2\)
and \(w^s v/(1+w^2)^2\), respectively. **One new variable per
axis** suffices through degree five. With \(g=y_3\) and
\(b=A_{ii}/4\) the six entries are
\[
       (m-Y_i-b,\ T_i/2-g,\ b,\ g,\ Y_i-b,\ W_i-T_i/2-g).
\]
Use **three new variables per ordered pair**, \(u_0,u_1,u_2\),
and put \(u_3=A_{ij}/2-u_1,\ u_4=T_j-u_0-2u_2\).
For a sequence \(h\) write \(M(h)=(h_{r+s})_{0\le r,s\le2}\)
and \(Sh=(h_{s+1})\). The [matrix extension](compact_conditional_moments.py)
uses
\[
 M(Sy),\quad M(y-Sy),\quad M(u),\quad M(y-u)
                 \succeq0
\]
and
\[
  \begin{pmatrix}A_{jj}&c^t\\ c&M(y)\end{pmatrix}\succeq0,
       \qquad c_s=u_s+u_{s+2},\quad 0\le s\le2 .
\]
The first four matrices sum rank-one matrices with respective
nonnegative factors \(w,1-w,v,1-v\). The last uses \(v\)
and the three functions \(w^s/(1+w^2)\). The angle comparison is
\[
  \left(2u_{r+s+1}-k(y_{r+s}+y_{r+s+2})\right)_{0\le r,s\le1}
                        + k\tau I_2\succeq0.             \tag{3}
\]
The correction for a common wall follows because
\((1,w)^t(1,w)/(1+w^2)\) is an orthogonal projector.
The argument includes both endpoints of every interval.

### Why the last array cannot extend

Use the ordered pair of first and second axes of \(D_n\).
Let \(a=.52-1/18,\ b=.52+1/18,\ P=(w-a)(w-b)\).
For the displayed two-atom measure both \(y(wP^2)\) and
\(y((1-w)P^2)\) vanish, where \(y\) acts by linearity on
polynomials. As functions of \(g\) their coefficients are of
opposite signs. Their nonnegativity fixes \(g\) at its given
value. Hence the coefficient vector of \(P\) lies in the
kernel of \(M(y)\), and so in the kernel of \(M(u)\) as well.
The resulting second-order recurrence expresses the \(u_s\) as
a combination of \(a^s,b^s\). Its two coefficients are fixed
by \(T_j,A_{ij}\) since \(t(a)\ne t(b)\). The array has
\(A_{ij}=T_iT_j\), so \(u_s=T_j y_s\) for \(0\le s\le4\).
Testing (3) on \((-b,1)\) gives
\[
                \frac{(a-b)^2}{2(1+a^2)}(t(a)T_j-k)<0.
\]
This rules out all extensions of the given moments, including
dependent choices of the two times. The
[rational check](../../results/compact_condmoment1_20261223.json)
also evaluates these matrix identities on 92 local tests in
dimension nine and 101 in dimension ten.

### A linear test on the original coordinates

There is also a [supporting inequality](compact_conditional_shadow.py)
requiring no extra coordinates. Write
\(J=2w(w-b)^2,\ H=(1+w^2)(w-b)^2\), and write \(y(fv)\)
for the analogous weighted sum involving \(v\). Then
\[
            y(Jv-kH)+k(1+b^2)\tau\ge0
\]
by the same pointwise angle argument. Interpolate at \(a,b\) to get
\[
 J=(\alpha(1+w^2)+2\beta w)(1+w^2)+P R
\]
with \(R\) quadratic. Let \(\rho\) be the sum of the absolute
values of its coefficients. For any \(r>0\), use
\[
 P R(v-\mu)\le rP^2+\frac{\rho^2}{4r}(1+w^2)^2(v-\mu)^2.
\]
Thus a valid linear comparison is
\[
 \begin{aligned}
 0\le{}&y(\mu J-kH+rP^2)
 +\alpha(T_j-\mu m)+\beta(A_{ij}-\mu T_i)\\
 &+\frac{\rho^2}{4r}(A_{jj}-2\mu T_j+\mu^2m)
                   +k(1+b^2)\tau .
 \end{aligned}
\]
Add a nonnegative multiple of \(y(wP^2)\) or \(y((1-w)P^2)\)
to cancel the coefficient of \(g\). This yields an inequality
in the original variables only. With \(\mu=.9,\ r=64\), its
[exact value](../../results/compact_condshadow1_20261223.json)
on the array is between \(-.000073\) and \(-.000072\) in
both dimensions. This calculation separates one point. It does
not give an improved optimum by itself.

## Keeping the transverse vectors in the old basis

A positive semidefinite Gram block alone permits extra orthogonal
directions. The wall coordinates give a short test that prevents
the extreme case in which all the transverse vectors are invisible
on the old directions. Write \(d_j=(B^{-1})_{jj}\) here for the
inverse diagonal of the old normal Gram \(B\), and continue to
write \(B_{ij}^{\rm tr}=R_i\cdot U_j\) for the transverse data.

At one occurrence expand \(R_i\) in the basis of **all** old
unit normals, using the unit duals \(U_j\). This gives
\[
      R_i=\sum_{j\ne i} a_{ij} n_j,\qquad
      a_{ij}=\sqrt{d_j}\,B_{ij}^{\rm tr}\ge0.
\]
The nonnegative coordinates follow from projection off \(U_i\)
as before. For \(j\ne i\) we have
\(R_i\cdot n_j=V_i\cdot n_j\ge0\), hence
\[
 a_{ij}\ge\sum_{k\sim j}\cos(\pi/m_{jk})a_{ik},\qquad
 C_{ij}+B_{ij}^{\rm tr}=R_i\cdot V_j\ge0.
\]
Only the neighbours of \(j\) in its own component occur in the
first sum, with \(a_{ii}=0\). In the second comparison every
coefficient in the old normal expansion is nonnegative, and
\(V_j\cdot n_k\ge0\) for every \(k\), including \(k=j\).

In a connected diagram all these coordinates are available.
Put \(S_i=\sum_{j\ne i}a_{ij}\) and
\(M_j=1/\min_k L_{jk}\), where \(L\) bounds the axis correlations
from below. The normalization \(V_j\cdot U_j=1\) and the positive
dual expansion of \(V_j\) give \(|V_j|\le M_j\). Thus
\[
 x\cdot R_i\le(11/20) S_i,\qquad
 C_{ij}+B_{ij}^{\rm tr}\le M_j S_i
\]
including \(j=i\). Here the first row uses the bound on each
actual old wall. In particular \(S_i=0\) forces \(C_{ii}=0\).

There is another bound with no dependence on the other
transverse coordinates. At a connected vertex in dimension
nine or ten, every unit opposite \(sp-v\) has \(s^2\ge1/8\).
For \(B_n,D_n\) all diagonals are at least two and the only
diagonal strictly between four and five is \(9/2\).
Two contacts already cost at least \(3/2\), since the
off-diagonals of the inverse are at least one in these ranks.
For a single simple contact use the fact that \(d_j/4>1\).
For a double, \(d_j/2>1\) requires \(d_j\ge4\). For all larger
weights \(d_j\cos^2(\pi/5)>9/8\). On \(A_n\) one contact
must be heavier than simple, since otherwise the whole union
would be simply laced. Two contacts therefore cost at least
\(3(1.8)/4\). A single double must be at an interior position
with \(d_j\ge3.2\), and a five or heavier costs at least
\(1.8\cos^2(\pi/5)>9/8\). The norm is \(1+s^2\) in each case.

It follows that \(Z_i\ge1/3\). From \(T_i=Z_i|V_i|\) and
\(1+|R_i|^2=|V_i|^2\) we get the additional linear row
\[
                 C_{ii}\le 3(M_i+1)(T_i-Z_i).
\]
The [basis checks](../../results/compact_basis2_20261223.json) separate a proposed array in both dimensions. The [basis inequalities](compact_basis.py) are summed over
occurrences exactly as for the other distance rows. For the
unbounded dihedral type omit the first comparison involving
\(d_j\), and use only the cross-product lower bound.

### Which components of a tilt can be nonzero

Delete \(i\) from the old spherical diagram, with normal Gram
\(G\). Write \(K\) for the inverse of the restricted Gram. In
terms of \(A=G^{-1}\),
\[
             K_{jj}=A_{jj}-A_{ji}^2/A_{ii}.
\]
Put \(b_j=R_i\cdot n_j\) on the retained nodes. In the notation
above this is \(a_{ij}-\sum_{k\sim j}\cos(\pi/m_{jk})a_{ik}\).
All \(b_j\) are nonnegative. For a nonzero contact
\(b_j\ge\ell_i/2\), since \(\ell_i\) is the length of the
scaled opposite normal. On the other hand
\[
    \sum_{j\ne i} K_{jj} b_j^2 \ \le\ |R_i|^2
       =\ell_i^2-h_i^2 <\ell_i^2,\qquad h_i=\sqrt{1-T_i^2}.
\]
Indeed \(K\) is entrywise nonnegative, and the norm may include
additional terms from other components. Consequently
\[
               K_{jj}\ge4\quad\Longrightarrow\quad b_j=0.
\]
This also covers equality. In particular, releasing a short arm
of \(D_n\) leaves \(A_{n-1}\), with \(K_{jj}=2j(n-j)/n\).
Only its two outermost positions at each end can have a contact
when \(n=9,10\).

For all remaining contacts at once use the linear inequality
\[
     \ell_i-h_i\ \ge\
        \sum_{K_{jj}<4}2\left(1-\sqrt{1-K_{jj}/4}\right)b_j .
\]
To prove it, let \(g(s)=1-\sqrt{1-s}\) on \([0,1]\).
It is increasing and convex with \(g(0)=0\). Thus
\(g(\sum s_j)\ge\sum g(s_j)\) for nonnegative inputs
of sum at most one. Apply this with
\(s_j=K_{jj}(b_j/\ell_i)^2\). For \(u=b_j/\ell_i\ge1/2\)
convexity gives \(g(K_{jj}u^2)\ge4u^2g(K_{jj}/4)
\ge2u g(K_{jj}/4)\). This proves the claim, also when every
listed \(b_j\) is zero. Both tests are linear in the **same**
wall scale, edge moment and transverse products used before.
The [rational implementation](compact_terminal_model.py) uses
lower bounds on \(K_{jj}\), on the nonnegative coefficients
and on \(b_j\). A negative rounded lower bound on \(b_j\)
only weakens the test. Omit these two rows for the variable
dihedral type.

The [fork test](../../results/compact_spin1_20261223.json) shows
why all these quantities matter. For the array with zero
transverse products described above, (S) on either arm requires
an energy of at least \(1.140053191\) in dimension nine and
\(1.092291283\) in dimension ten, holding the other entries
fixed. A tilted replacement at the **fourth** retained position
passes the fork and normalized height tests at \(9/10\).
Specifically, that array uses the mean vector
\(R_i=.06\,w_4\), up to directed rounding. But
\(K_{44}\ge4\), while the implied contact has size
\(.06/\sqrt2\) before rounding. The zero-contact test
detects this incompatibility. This calculation separates
arrays of moments. It gives no example of a compact chamber.

## The complete angle spectrum in one pair of directions

The [product test](compact_label_moments.py) uses one matrix of
order eight for a pair of axes, independently of their rank and
the number of possible labels. We give both a matrix version
and a scalar consequence. This is a separate extension of the
wall-distance relaxation. The [pair checks](../../results/compact_labelmoment2_20261223.json) include a selected gap at label \(10^{10}\) and a separate test for each dimension. The uniform argument below covers unbounded labels.

### Two products

In one occurrence put \(t=T_i,\ u=T_j,\ l=l_i,\ r=l_j\).
Choose the usual rational lower and upper bounds \(k,K^+\)
on \(U_i\cdot U_j\) and the common bound \(M\) on \(|V_i|,|V_j|\).
Set
\[
 d=V_i\cdot V_j-k,\qquad P=tu,\qquad H=lr,\qquad Q=P-k-d .
\]
Here \(d\ge0\) since \(V_i=U_i+R_i\), the coefficients of
\(R_i\) on the old normals are nonnegative, and \(V_j\) has
nonnegative products with all the old normals. Similarly
\(U_i\cdot R_j\ge0\). Thus \(0\le d\le M^2-k\). By direct
substitution,
\[
                         Q/H=-c_i\cdot c_j .
\]
In particular a common wall gives \(-1\), a right angle gives
zero, and disjoint walls give a value greater than one.
Let \(a_1=-1,\ a_j=\cos(\pi/j)\) for \(j\ge2\).
For every \(a_m\le a<b\le a_{m+1}\) we have
\[
                 \langle (Q-aH)(Q-bH)\rangle\ge0.        \tag{2}
\]
This includes the open intervals between consecutive
nonzero labels, in addition to the first missing angle.

Take the matrix of second moments of
\[
                         (1,t,u,l,r,P,H,d).
\]
Keep all the known entries including \(\langle l^2\rangle
=m_D+C_{ii}-A_{ii}\), with \(m_D\) the occurrence mass.
Use the entries \(tu,lr\) for the first moments of \(P,H\).
Put \(B=B_{ij}+B_{ji}+C_{ij}\). Then
\[
 B\le\langle d\rangle\le B+(K^+-k)m_D,\qquad
 \langle d^2\rangle\le(M^2-k)\langle d\rangle .
\]
Impose (2) and \(\langle QH\rangle\ge-\langle H^2\rangle\).
These inequalities are linear in entries of the same matrix.
For \(x,y,R=t,u,1\) and \(l,r,M\), in either order of the
first two variables, also impose
\[
 \big\langle(R^2-y^2)(1,x)^t(1,x)\big\rangle\succeq0 .
\]
All entries are already present since \(xy=P\) or \(H\).
The lift for a polytope uses its actual products. At a
deterministic pair of times and scales, these last blocks
force deterministic products as well. Indeed testing on
\((-x_0,1)\) gives
\(\langle(xy-x_0 y)^2\rangle\le R^2\langle(x-x_0)^2\rangle\).
If the latter vanishes the corresponding columns agree up to
the factor \(x_0\) by positive semidefiniteness.

### One possible violated gap, including the infinite tail

Write \(A=\langle Q^2\rangle,\ B=\langle QH\rangle,\ C=\langle
H^2\rangle\) here only. The product Gram gives \(AC\ge B^2\).
If \(C=0\) then \(B=0\) and every test passes. Otherwise let
\(\mu=B/C\). The largest forbidden interval for a given \(m\)
gives the row
\[
              A-B^2/C+C(\mu-a_m)(\mu-a_{m+1})\ge0.
\]
Only the gap containing \(\mu\) can fail. If \(\mu\ge1\) or
is an endpoint, every row holds. For \(-1\le\mu<1\) away
from endpoints, doubling the index and then bisecting finds
the gap in finitely many comparisons.

Here is why this is an exact test on **rational** candidates.
The first three endpoints are rational. All others are irrational,
since \(2\cos(\pi/j)\) is an algebraic integer strictly between
one and two for \(j\ge4\). If one endpoint is irrational,
\((\mu-a_m)(\mu-a_{m+1})\) is irrational whenever \(\mu\)
lies in the gap. For the gap starting at \(1/2\) this follows
immediately. For \(m\ge4\), take the cyclotomic field generated
by the two roots of unity of orders \(2m,2(m+1)\). There
is an automorphism fixing the first and acting on the second
by a unit different from \(\pm1\) modulo its order. Indeed the
moduli have gcd two, so the two odd exponents lift by the
Chinese remainder theorem, and the second modulus has more
than two units. This changes just the second cosine, proving
irrationality. Equality in the displayed row is therefore
impossible in this case. Rational intervals for the endpoints
obtained by alternating series for Machin's formula and the
cosine eventually certify its sign. For a negative sign they
supply a strictly violated rational inner interval in (2).

This procedure checks an entire infinite family on one
candidate. A finite list in a frozen SDP gives only those
selected inequalities. Every additional separation requires
a new registration before a production optimization.

### Exact projection onto the three angle moments

There is a short way to enforce the missing limit point as
well. Compactness excludes parallel distinct walls and every
actual wall scale is positive. Introduce **one** additional
variable \(z\) for this pair and impose
\[
 \begin{pmatrix} C&m_D\\m_D&z\end{pmatrix},\quad
 \begin{pmatrix} A-2B+C&m_D\\m_D&z\end{pmatrix},\quad
 \begin{pmatrix} B+C&A+2B+C\\A+2B+C&z\end{pmatrix}
                         \succeq0.
\]
Use \(z=\langle H^{-2}+(Q-H)^{-2}+(Q+H)^3/H\rangle\).
For the third block the product of \(H(Q+H)\) and
\((Q+H)^3/H\) equals \((Q+H)^4\). Each block therefore
lifts before summing. No common upper bound on \(z\) is
needed. In particular assigning \(Q/H=1\) everywhere at
positive mass would violate the middle block.

For positive mass these three blocks, the product Gram,
\(B\ge-C\) and **all** the gap inequalities characterize
the three moments \((A,B,C)\) in isolation. More precisely
they are equivalent to membership in the cone of nonzero
finite positive combinations of \((x^2,x,1)\), with
\[
                   x\in\{a_j:j\ge1\}\ \cup\ (1,\infty).
\]
For necessity use \(x=Q/H\) and weights proportional to
\(H^2\). Any finite combination can be given the prescribed
positive occurrence mass by rescaling the positive \(H\)'s.
This assertion concerns no other entries of the pair matrix.

For sufficiency \(C>0\). Divide by \(C\), so the desired
distribution has mean \(\mu=B/C\) and second moment \(A/C\).
When \(\mu=-1\), the last block forces \(A=C\), as required.
When \(-1<\mu<1\), the two consecutive permitted values
bracketing the mean attain the smallest possible second moment
by the gap inequality, with a single atom at an endpoint.
When \(\mu>1\), the single atom at \(\mu\) suffices for the
minimum. At \(\mu=1\) the middle block requires strictly
positive variance. Mixing an allowed value below one tending
to one with an allowed value above one tending to one gives
mean one with arbitrarily small positive variance.
For every \(\mu>-1\), mixing \(-1\) and an arbitrarily large
\(X>\max(1,\mu)\) at this mean gives arbitrarily large variance
\((\mu+1)(X-\mu)\). Interpolating at fixed mean attains all
the asserted moments. At zero mass in the full lift all three
moments vanish, by the bounded scale and product rows.
This exact projection makes no assertion about simultaneous
realization of different pairs.

### A linear inequality without new variables

For \(0\le a<b\) in (2), take trial times \(t_0,u_0\in[0,1]\)
and trial scales \(l_0,r_0\in[0,M]\). Suppose
\[
 c=\min(t_0u_0-k-a l_0r_0,\ b l_0r_0-t_0u_0+k)>0 .
\]
In either allowed half-space for \(Q,H\) the triangle inequality
gives
\[
 c\le d+|t-t_0|+|u-u_0|+bM(|l-l_0|+|r-r_0|).
\]
Square the positive part of \(c-d\), use Cauchy and sum.
With \(S\) the sum of the four mean squared deviations
in the same unnormalized measure, we get
\[
 (2+2b^2M^2)S+2c\big(B_{ij}+B_{ji}+C_{ij}+(K^+-k)m_D\big)
                         \ \ge\ c^2m_D.
\]
Here \(t^2+l^2=1+|R_i|^2\), so \(S\) uses only existing
linear coordinates. This cut is applicable even in the LP.

### Five consecutive positions give one linear angle test

Here is a way to exploit the angle spectrum without adding any
moment variables. It applies to every \(B_n\) of rank at least
five and every \(D_n\) of rank at least seven, also with additional
components. Number the first five positions starting at the long
end. In the fork omit the two short arms. For these positions
\(k_{ij}=U_i\cdot U_j=\sqrt{i/j}\) if \(i<j\).
Write \(t_i=T_i\) at a single occurrence, \(V_i=U_i+R_i\) and
\(d_{ij}=V_i\cdot V_j-k_{ij}=B_{ij}+B_{ji}+C_{ij}\).
By the old-basis comparison \(d_{ij}\ge0\).

With \(\epsilon=10^{-5}\) we have
\[
 \sum_{i=1}^{5}|R_i|^2
 +\sum_{i=1}^4 (t_it_{i+1}-k_{i,i+1})
 +\sum_{i=1}^3 d_{i,i+2}
 +2\!\!\sum_{\substack{1\le i<j\le5\\j-i\le2}}\!(1-\delta_{ij})
                           \ \ge\ \epsilon .               \tag{F}
\]
Indeed for a pair of distinct walls the adjacent difference is
nonnegative by acuteness. A repeated wall among the indicated
pairs already suffices, since each negative term has magnitude
at most one and requires its own repetition. Sum over occurrences
using the component mass on the right. In the LP subtract the
lower enclosure of each fixed \(k_{i,i+1}\).

Suppose the left side is smaller than \(\epsilon\). Each of
the seven pairs is distinct and all the summands are nonnegative.
Every adjacent product lies between \(k_{i,i+1}\) and
\(u k_{i,i+1}\), where \(u=1+2\epsilon\). Set \(r=t_2^2\).
By division the successive squared tangents are in
\[
 \frac{[1,u^2]}{2r},\qquad r,\qquad
 \frac{2[1,u^2]}{3r},\qquad
 \frac{9r}{8}[u^{-2},u^2],\qquad
 \frac{32}{45r}[u^{-2},u^4].
\]
The last two give
\[
        .711<32/(45u^2)<r<8u^2/9<.89.
\]
For one pair \(i,i+2\) in each interval below, the negative
inner product of the actual unit walls lies strictly between
\(\cos(\pi/m)\) and \(\cos(\pi/(m+1))\).

| Interval for \(r\) | \(i\) | \(m\) |
|---|---:|---:|
| \([.711,.7564]\) | 2 | 2 |
| \([.7564,.7566]\) | 1 | 8 |
| \([.7566,.7776]\) | 2 | 3 |
| \([.7776,.7788]\) | 1 | 4 |
| \([.7788,.784]\) | 2 | 4 |
| \([.784,.813]\) | 1 | 3 |
| \([.813,.815]\) | 3 | 2 |
| \([.815,.89]\) | 1 | 2 |

To check an entry let \([a,A],[b,B]\) be the displayed
ranges for the two squares evaluated over the interval, and
write \(k=k_{i,i+2}\). Since \(d_{i,i+2}<\epsilon\) and
\(\ell_j^2=1-t_j^2+|R_j|^2\), the magnitude lies between
\[
   \frac{\sqrt{ab}-k-\epsilon}
        {\sqrt{(1-a+\epsilon)(1-b+\epsilon)}}\quad\text{and}\quad
   \frac{\sqrt{AB}-k}{\sqrt{(1-A)(1-B)}}.
\]
The [rational calculation](compact_terminal_model.py) checks
the lower expression above the left cosine and the upper
expression below the right cosine, with \(A,B<1\) in the
selected pair. This contradicts the Coxeter angle condition.
The intervals cover the remaining continuous parameter. The
argument never caps a finite label, and dotted products are
outside every open gap tested here.

## Two \(H_4\)'s and a singleton at full energy

The following calculation excludes this triple under the strict
energy cap one. None of the preceding prices uses this section.

Consider a farthest vertex \(p\) with components \(H_4,H_4,A_1\).
Write \(F(y)=-(p-x)\cdot y\), so \(F(p)=1\) and \(|x|^2<1\).
The [pair prices](compact_distance_marginals.md#pair-rows) put
both rank-four energies below \(.552\). Number each \(H_4\)
from the five end. Every bond must be tied since its dual
correlation is at least \(\cos(\pi/10)\), by inversion of the
old Gram. Thus all four directions have a common opposite.

Here are the only possible selections. Set
\(\phi=(1+\sqrt5)/2,\ Y^2=\phi+5/8\).
The native contact is a simple bond to node four. The only
possible outside contact is to the old singleton, with weight
\(P=0\) or \(1/2\). In the notation of the [two corners](compact_terminal_distances.md#three-components-with-a-rank-four)
the squared height, projected norm and first tangent are
\[
       H^2=\phi+P^2,\qquad u=5/8-P^2,\qquad t=H/Y.
\]
To check the selection, the old inverse diagonals exceed
\(54,82,37,10.47\), respectively. Nodes one and two would give
squared height above \(4(.552)/(1-.552)^2\). A contact to node
three would already cost at least \(1/2\) on deleting one,
and the squared height divided by the remaining norm again
exceeds that bound. A multiple bond to four would cost at least
\(3/4\) in the same deletion, and a simple bond there together
with a multiple bond to the singleton would cost at least
\(7/8\). Substituting the fourth diagonal gives the same
contradiction in both cases. The diagonal is \(4(\phi+1)\). No old \(H_4\) admits a connected
spherical extension.

Let \(n\) be the old singleton normal. Its opposite is
\(c=s_0p-L_0n,\ L_0=\sqrt{1+s_0^2}\), by the last observation.
The contact with a selection is \(Hs_0-P L_0\). For \(P=0\)
this is at least \(1/2\), and for \(P=1/2\) it is nonnegative.
Both imply
\[
        s_0^2\ge1/(4\phi),\qquad e_S\ge (L_0-1)/(L_0+1)>.0359.
\]
Use \(p_*=p\), with one additional choice only if both selections
are pure and both contacts with \(c\) are simple. Then
\(s_0^2=1/(4\phi)\) and we also use \(p_*=L_0p-s_0n\).
At this endpoint \(c\) is the singleton normal and the same
two walls are mixed selections. Indeed their heights become
\(L_0\sqrt\phi\), and both have contact \(1/2\) to \(c\).
They still close the first directions since their costs in
those spherical deletions are \(3/8+1/4<1\). The centre stays
fixed, with \(F(p_*)=L_0-s_0 x\cdot n\) at this endpoint.

Let \(X_1,X_2\) be the products of \(x\) with the two first unit
duals. The duals do not change on moving along the singleton.
The following two inequalities hold in either order at each
chosen endpoint, according to the first selection there.
\[
\begin{array}{rl}
 .850 X_1+.528 X_2 &\ge F(p_*)-.057\qquad(P=0),\\
 .913 X_1+.409 X_2 &\ge F(p_*)-.060\qquad(P=1/2).
\end{array}                                                    \tag{1}
\]

First see why (1) suffices. If either selection is mixed at \(p\),
add the two rows there and use Cauchy. This gives
\(X_1^2+X_2^2>.9641\), contrary to the singleton bound.
If both are pure, the two pure rows give \(X_1^2+X_2^2>.933\).
Any larger contact than \(1/2\) to \(c\), including a dotted
bond, would imply \(s_0^2\ge1/(2\phi)\) and \(e_S>.067\),
again impossible. In the remaining case add the four rows at
both endpoints. They give
\[
  2.700(X_1+X_2)+2s_0 x\cdot n \ \ge\ 2(.943+L_0-.060).
\]
The square of the right side exceeds \(2(2.700)^2+4s_0^2\),
contradicting \(|x|^2<1\).

**Checking (1).** Use the next corner on the first side in the
same two-direction polygon. Let \(C\) be its cosine from \(p_*\),
\(\delta=\sqrt{1-t^2}=\sqrt u/Y\), and denote the coefficients
and loss in the applicable row by \(a,b,\epsilon\).
We have \(a>t,\ b>\delta\). The farthest inequality at this
corner gives
\[
 tX_1+\sqrt{\delta^2-C^{-2}}\,X_2\ge F(p_*)-1/C.
\]
Thus (1) holds for every \(C\ge1/\epsilon\).

For \(C\le1/\epsilon\) write \(d\) for the extra wall at the
corner, \(s\) for its height at \(p_*\), \(X,Z\) for its projected
spatial coordinates, and \(w,k\) for the retained cost and negative
product as in the [two-corner calculation](compact_terminal_distances.md#three-components-with-a-rank-four).
Set \(D=1-w-k^2/u\), which must be positive by sphericity.
Solving the corner equations gives
\[
 V=\sqrt{C^2-\delta^{-2}},\quad
 s=\sqrt D V-Hk/u,\quad X=t\sqrt D V-kY/u,\quad
 Z=\delta\sqrt D\,C .
\]
Take all retained contact choices on the two copies of \(A_3\)
and the singleton, and all three possible labels to the first
selection. With \(R=\sqrt{(G_{H_4}^{-1})_{11}}\), contacts
to the released nodes are \(X/R-r_1,\ Z/R-r_2\).
Both are increasing functions of \(C\). Invert their label
intervals and intersect in \(C\). Include zero, labels through
twelve, the whole interval from \(\cos(\pi/13)\) to one, and
the dotted interval from one up to the value allowed by the
cosine cap. The singleton contact is finite. Discard any band
for which \(s\) cannot be positive or the product with the
second selection misses the spectrum.

Write \(p-x=F(p_*)p_*-x_*\) with \(x_*\perp p_*\). Then
\(|x_*|^2\le|x|^2\) since \(F(p_*)\le1\). The original edge
comparisons and prices give \(.555<X_i<.81\) in both orders,
using \(.309\) and \(.0359\) on the other two components for
the upper bound. The norm of \(x_*\) off these two
directions is at most
\[
 r=\sqrt{\min\{1-2(.555)^2,\,2/(1+C)\}} .
\]
Indeed, writing \(h=F(p_*)\), its square is at most
\(h^2-\max(0,Ch-1)^2/(C^2-1)\) by Cauchy on the direction
to the corner. This expression increases for \(0<h\le1\).

Bound \(sF(p_*)-XX_1-ZX_2\) from above by \(B\). One choice is
\(B=.55+r\sqrt w\) by the [single wall bound](compact_marked_wall.md).
A second choice uses a connected spherical diagram containing \(d\)
and a multiple bond. Let \(q\) be the squared norm removed from \(d\)
by projection off the other \(j\) normals of this diagram.
Let \(q_{\rm ret}\) be the cost removed using only a subset of
these normals retained in the polygon. The
[face estimate](compact_terminal_distances.md#the-same-radius-bound-on-every-coxeter-face)
gives
\[
 B=\sqrt{(1-b_{8-j})(1-q)}+
 r\sqrt{w-q_{\rm ret}},\qquad b_7=.607,\quad b_6=b_5=.448 .
\]
Indeed, clearing the larger set adds at least the coefficients
on the subset by inverse positivity. The remaining spatial
correction in the retained space has squared norm \(w-q_{\rm ret}\)
by orthogonal projection.

Use the following choices whenever \(q<1\).

* Take a single old node at a multiple contact, or the two
  initial nodes of either \(H_4\) when one has a simple
  contact and the other no contact. The costs are the squared
  contact and \(1/(4\sin^2(\pi/5))\), respectively. The
  singleton can also be included at a positive contact, or used
  alone at a multiple contact.
* On the second copy the fourth node is perpendicular to
  both initial nodes. It can be added to their test at the
  cost of its squared contact. When the second node is
  contacted, one can count its squared contact in \(q_{\rm ret}\)
  even though the first node is released.
* Use the first selected wall and the released node on the
  other side if \(d\) contacts both and one bond is multiple.
  These two normals are perpendicular, so the costs add.

It remains to check
\[
             B+(X-as)X_1+(Z-bs)X_2\le\epsilon s.
\]
Use \(X-as=(t-a)s-k/Y\) and
\[
 Z-bs=(\delta-b)s+
        \frac{\sqrt D}{\delta(C+V)}+\frac{\delta H k}{u}
\]
for upper bounds at the lower end of each cosine interval.
Take \(.555\) on negative coefficients and \(.81\) on positive
ones. All tests in the [checker](../../scripts/check_compact_opposite_corners.py)
use rational outer enclosures. The [recorded check](../../results/compact_opposite2_20261223.json)
closed all four ordered cases. Each order beginning with a pure
selection had 37 bands to check, and each order beginning with
a mixed selection had seven. The calculation awaits independent review.

## High dihedral energy at the full cap

Suppose the ranks are \(2,3,4\) or \(2,4,4\), with
\(e_2\ge p_0=2-\sqrt3\) and \(|x|^2<1\). The other two energies
sum to less than \(1-p_0<.733\). A four costs less than
\(1-p_0-.298<.435\), so use the [selection at .452](#three-components-with-a-rank-four).
There is no singleton for a mixed selection. The other component
beside a four costs less than \(1-p_0-.309<.424\). We first
exclude \(H_4\) and the short \(A_4\) selection, then use the
existing product tables.

### A pure \(H_4\) and another component

Let \(B\) be the other component of rank three or four. Use
\(U\) at the five end of \(H_4\) and any direction \(V_j\)
on \(B\). Write \(c=Hp-v_H\) for the pure \(H_4\) selection,
so \(H=\sqrt\phi,\ |v_H|^2=\phi+1\). As in the
[first corner calculation](#the-first-corner-beyond-a-pure-h_4-edge),
write \(t=H/Y,\ Y^2=\phi+5/8,\ u=5/8\). Call \(j\) disjoint
if its actual opposite has squared tangent \(t_j^2>1-t^2\).
The corner on the first side then satisfies
\[
                  4.7<C<(1+.733)/(1-.733)<6.5 .
\]
The upper bound uses only the energies on these two components.
We claim the extra wall at the corner has to be
\[
                  d_j=\phi^{3/2}p-v_H-\phi V_j .               \tag{2}
\]

For the projection \(sp-XU-ZV_j\) of the extra wall recall
\[
 s=X/t+k/H,\qquad
 C^2=1+H^2/u+(s+Hk/u)^2/(1-w-k^2/u),\qquad X,Z>0.
\]
First suppose this wall contacts node one of \(H_4\). Then
\(X>3.7,\ s>4.35,\ w<.512\). No retained \(H_4\) contact
is possible. Such a contact would increase the lower bound on \(X\)
to \(7.4(.5+.809/4)\) and require \(w\ge3/8\).
A multiple contact at node one gives \(s>6.15\) and hence
\(w<1/4\), forcing \(w=0\).

Use the [face comparisons](#two-h_4s-and-a-singleton-at-full-energy)
at \(p\). Set \(X_1=x\cdot U,\ X_2=x\cdot V_j\).
The norm of \(x\) off the two axes is at most
\(\sqrt{2/(1+C)}<.6\). For \(w=0\) a multiple contact gives
\[
 s-XX_1-ZX_2=F(d_j)\le\sqrt{.393/2}<.444 .
\]
A simple contact gives the stronger bound \(.391\) from the
\(H_3\) on \(d_j\) and the two initial nodes, of cost
\(1/(4\sin^2(\pi/5))\). For \(w>0\) choose any retained
contact outside \(H_4\). If it is simple, add its node to the
\(H_3\), obtaining \(H_4\). Otherwise use that multiple bond alone.
Accounting for the remaining retained projection gives
\[
 s-XX_1-ZX_2\le
 \max\{.121+.6\sqrt{.512-.25},\ .444+.6\sqrt{.512-.50}\}<.510 .
\]
But \(X^2+Z^2=1+s^2-w\). In both cases Cauchy gives
\[
 X_1^2+X_2^2\ge
 \min\left\{\frac{(4.35-.444)^2}{1+4.35^2},
             \frac{(4.35-.510)^2}{1+4.35^2-.25}\right\}>.733 ,
\]
since the fractions increase with \(s\ge4.35\). This excludes
a contact to node one.

There must therefore be one contact on the retained \(A_3\).
In its order from node one, a simple contact in position \(i\)
gives
\[
  X=R\cos(\pi/5)(4-i)/4,\quad k\ge i/8,\quad
  w\ge i(4-i)/8,\qquad R>7.4 .
\]
With \(t<.85,\ 1.27<H<1.273\), substitution gives \(C>6.5\)
in the first two positions. In the last position a multiple
contact makes \(1-w-k^2/u\) negative. A nonzero contact
to \(c\) also makes it negative, and an additional retained contact
would give \(w\ge5/8,\ C>6.5\). Thus \(d_j\) is perpendicular
to \(c\) and has exactly the same contacts on the old \(H_4\)
as \(c\). Its remaining spatial part is \(ZV_j\).
Perpendicularity gives \(s=(\phi+1)/H\) and normalization
gives \(Z=\phi\), proving (2).

Two adjacent directions \(i,j\) cannot both be disjoint. The
walls (2) are distinct and their product is
\[
              d_i\cdot d_j=\phi^2 K_{ij}-\phi,\qquad
                    K_{ij}=V_i\cdot V_j.
\]
The possible types of \(B\) are \(A_3,B_3,H_3,A_4,H_4\).
Indeed the [four catalogue](../../results/compact_rankfour3_20261223.json)
excludes \(D_4\) below \(.424\), and \(B_4,F_4\) already
cost \(.492\). On the listed types every adjacent \(K_{ij}\)
is at least \(1/\sqrt3\) and none equals \(1/\phi\), by the
old inverse matrices. Thus the displayed product is greater than
\(-1/2\) and nonzero.

Take a direction \(k\) that is not disjoint. Its opposite
\(c_k\) misses the old \(H_4\) by sphericity. If its height is
\(s_k\), then
\[
  0<Hs_k\le \sqrt{5/8},\qquad
  s_k^2\in\{1/(4\phi),1/(2\phi)\}.
\]
Indeed \(s_k^2\le t_k^2/(1-t_k^2)\le u/H^2\) and \(Hs_k\)
is a positive contact magnitude. Since both squared heights
are below \(1/3\), the wall cannot contact the dihedral, by
[the foreign cost bound](compact_wall_prices.md). Consequently
its native squared norm is \(1+s_k^2\).

Here is the small native calculation. The only old inverse diagonals
below \(5.24\) in these types are
\[
\begin{array}{c|ccccc}
 &A_3&B_3&H_3&A_4&H_4\\ \hline
 &3/2,2&2,3,4&2+\phi&8/5,12/5&\varnothing .
\end{array}
\]
A single contact requires its squared weight times the diagonal
to be \(1+1/(4\phi)\) or \(1+1/(2\phi)\). The weight is below
\(.935\), so labels through eight suffice. Only the second
value occurs, with a five at a node of diagonal two. With two
contacts, the minimum occurs at two simple bonds. On the ends
of \(A_3,A_4\) it is one and increasing either bond gives more
than \(1.31\). Every other pair costs at least \(1.375\) by the
same inverses. Thus the only cases are a five in the middle
of \(A_3\) and a five at the end of \(B_3\) away from the four.

Each of these walls closes every axis. Let \(j\) be a neighbour
of the contacted node. Project \(c_k\) onto the plane generated by
\(p,V_j\), writing \(s_kp-Y_jV_j\). We obtain
\(Y_j=\cos(\pi/5)/\sqrt{3/2}\) for \(A_3\), and \(\cos(\pi/5)\)
for \(B_3\). In either case \(s_k^2/Y_j^2>1-t^2\). Yet
\(\phi^{3/2}s_k-\phi Y_j\) is strictly between zero and \(1/2\)
in the first case and negative in the second. It cannot be
the negative product with (2).

The disjoint-direction argument also applies when a specified
pure wall on \(B\) closes all directions and there are additional
singletons. In that case a direction that is not disjoint already
has the required pure opposite. No bound on the cost of contact to
a singleton is needed.

### The short \(A_4\) selection

Suppose the pure wall on \(A_4\) has a five at one end, with
\(a=(8/5)\cos^2(\pi/5)-1\) its squared height. Write \(s\)
for the height of any opposite on \(B\), with \(q\) its
total contact cost to the old \(A_4\). Its squared tangent
is at least \(s^2/(1+s^2-q)\) and less than
\(4(.424)/(1+.424)^2<.837\). A positive product magnitude
with the short wall would give \(s^2\ge1/(4a)\) and a
squared tangent above \(.84\).

It follows that this opposite is perpendicular to the short wall
and contacts exactly one node on \(A_4\). Let \(\beta\) be its
weight, \(C_A\) the inverse on \(A_4\), and number from the
five. Then
\[
 s^2=\frac{\beta^2\cos^2(\pi/5)(C_A)_{1j}^2}{a},\qquad
 q=\beta^2(C_A)_{jj}.
\]
The first row is \((8,6,4,2)/5\). Substituting \(\beta\ge1/2\)
at the first three positions, or \(\beta\ge1/\sqrt2\) at the
last, gives a squared tangent above \(.84\). With a simple bond
at the last node, \(q=2/5,\ s^2=2/5+1/(4\phi)\).
The remaining foreign cost is below \(1/(4\phi)\) so there is
no dihedral contact. The native norm squared would be
\(1+1/(4\phi)\), excluded in the preceding calculation.

### The remaining products

If both larger components cost below \(.414\), the
[small pair calculation](compact_projection.md#a-shared-wall-in-each-of-two-components)
requires \(H_4\). Otherwise the lower energy is less than
\(.586-p_0\). The [small selections](../../results/compact_anchors1_20261223.json)
in this range are the short \(A_4\), the pure \(H_4\), and the
following rank-three choices.
\[
\begin{array}{c|c|c|c}
 A_3\text{ end labels }3,4 & B_3\text{ five at far end}&
 B_3\text{ simple at both ends}& H_3\text{ four at far end}\\ \hline
 (2\sqrt2+1)/8&2\cos^2(\pi/5)-1&(1+2\sqrt2)/4&(2+\phi)/2-1
\end{array}
\]
The second row gives squared heights. Beside one of the threes
the four has price below \(.435\). After the two exclusions
above, its remaining selections are \(A_4\) with an end label
\(m=7,8,9\) and \(D_4\) with a seven at a leaf. The respective
squared heights are
\[
                  (8/5)\cos^2(\pi/m)-1,\qquad 2\cos^2(\pi/7)-1.
\]
Multiplying the squared heights across the two ranks never
gives an allowed squared contact. Indeed the products lie in
\[
 (.09,.199)\ \cup\ (.24,.246)\ \cup\ (.28,.41)\
 \cup\ (.503,.61)
\]
and all are strictly below \(\cos^2(\pi/5)\). This exhausts
both rank triples with \(e_2\ge p_0\).

## Low dihedral energy at the full cap

Keep the same two rank triples, now with \(e_2<p_0\). The
[low dihedral table](compact_projection.md#rank-two-below-p_0)
gives a common opposite. Its only possible foreign cost is zero
or \(3/8\) on \(A_3\). Write \(h\) for its squared height
and \(f\) for the greater of the two squared tangents.

A pure \(H_4\) selection would give (2) on the direction attaining
\(f\), since \(e_2+e_{H_4}<1-.298<.733\) and every entry in
the table has \(f>.30>1-t^2\). The required negative product
on this direction would be
\[
                \phi\sqrt h\,(\sqrt\phi-1/\sqrt f).
\]
It is negative for every entry with no foreign cost, since
\(f<.604\) there. For cost \(3/8\) we have
\(.65<f<.66,\ h<.71\), so the expression lies strictly between
zero and \(1/2\). This excludes the pure \(H_4\) selection.

### Products for one small component

For reference, the possible values of \(h\), before using any
product comparisons, are
\[
\begin{array}{c|c}
 (k;\text{labels})& h\\ \hline
 (3;m),\ m=7,8,9 &4\cos^2(\pi/m)/3-1\\
 (m;3),\ m=7,8,9 &1/(4\sin^2(\pi/m))-1\\
 (4;5),\ (5;4)& 2\cos^2(\pi/5)-1,\ 1/(2\sin^2(\pi/5))-1\\
 (3;3,4),\ (4;3,3)&\sqrt2/3,\ 1/\sqrt2
\end{array}
\]
For \((7;3)\) also allow the second value obtained by adding
\(3/8\). In the following comparisons one can enclose
\(\cos^2(\pi/m)\), for \(m=5,7,8,9,10\), by truncating
downwards at
\[
 .654508,\quad .811744,\quad .853553,\quad .883022,\quad .904508
\]
and adding \(10^{-6}\) for the upper endpoint. The
[alternating series bounds](../../scripts/check_compact_component.py)
give these intervals.

**A four below \(.452\).** Its selection is pure. After
excluding \(H_4\) the squared heights in the
[selection list](../../results/compact_rankfour3_20261223.json) are
\[
\begin{array}{c|l}
 A_4 & (8/5)\cos^2(\pi/m)-1,\quad m=5,7,8,9\\
     & (2+3\sqrt2)/5\\
 D_4 & 2\cos^2(\pi/m)-1,\quad m=6,7.
\end{array}
\]
Multiply by each \(h\) and compare with the positive squared
contact spectrum. The only possible product is above one,
with \((9;3)\) and the second line of \(A_4\). In particular
the product of that line with \(1/\sqrt2\) is below \(.882844\),
strictly below the nine label. The four costs at least \(.4405\),
so the other component and the dihedral together cost less than
\(.560\).

**A three below \(.414\).** If neither four under consideration
has energy below \(.452\), this three and the dihedral cost less
than \(.548\). If a four has already been selected in the preceding
paragraph, \((9;3)\) costs more than \(.226\), so the remaining
component costs less than \(.334\). For a remaining four this
gives just \(H_4\) or the short \(A_4\), both excluded above.
A three is therefore the only case to consider, and in both
situations its energy plus \(e_2\) is below \(.560\). The dihedral
has zero foreign cost, since the other entry costs more than
\(.258\) and in that situation the cap is \(.548\).

Use the [three catalogue](../../results/compact_light1_20261223.json).
Its squared heights and products with the table are as follows.
The last column keeps only permitted products under the price
cap, using the individual lower bounds from the catalogue and
\(e_2>.226\) for \((9;3)\).
\[
\begin{array}{c|l|l}
 & \text{squared height}&(k;\text{labels})\\ \hline
 A_3 & (3/2)\cos^2(\pi/m)-1,\quad m=7,8,9,10 & \varnothing\\
     & (1+2\sqrt2)/8,\ (1+2\sqrt2)/4 &\varnothing\\
 B_3 & 2\cos^2(\pi/5)-1 &\varnothing\\
     & (1+2\sqrt2)/4 &(9;3)\\
 H_3 & 3\cos^2(\pi/5)-1 & \varnothing\\
     & \phi/2 &(4;5)
\end{array}
\]
For the last row the squared tangents at the five end of \(H_3\)
and the contacted direction of the dihedral exceed \(.708,.236\)
and sum to less than one. Their meeting vertex costs more than
\((1-\sqrt{1-.944})/(1+\sqrt{1-.944})>.560\).

It remains to check \(B_3\) with two simple contacts. Number
from the four end and let \(X_1,X_3\) denote the two end
projections of \(x\). Let \(Y_1\) be its projection at the
contacted direction of the dihedral. Their squared tangents
\(a,c,b\), in this order, satisfy
\[
 .588<a<.590,\quad c>.656,\quad .532<b<.533 .
\]
Indeed the squared native coefficients at the ends of \(B_3\)
are \((3+\sqrt2)^2/12\) and \((2+\sqrt2)^2/8\).
The [common perpendicular comparison](compact_projection.md#a-shared-wall-in-each-of-two-components)
at the first end gives
\[
  \sqrt a X_1+(1-a)Y_1/\sqrt b
       \ge 1-\sqrt{(a+b-1)(1-a)/b}>.691 .
\]
Now \(Y_1<\sqrt{.560-.298}<.512\), and the two coefficients
on the left are below \(.769,.565\). Hence \(X_1>.522\).
The third edge gives \(X_3>.510\). The end correlation is
\(1/\sqrt3\), so the sum of the two energies exceeds
\[
                .226+\frac{( .522+.510 )^2}{2+2/\sqrt3}>.560 .
\]
This completes the exclusion whenever a four costs below \(.452\)
or a three costs below \(.414\).

## A singleton between two fours at the full cap

Write \(s\) for the height of the singleton opposite and \(q\)
for its cost on the fours. A nonzero cost is at least \(2/5\).
We use the [contact bound](compact_wall_prices.md#two-consequences-of-the-same-projection)
\[
              q< e_S(3+e_S)/(1+e_S)^2,\qquad
              q+e_S/(1-e_S)<s^2 .
\]
In particular \(e_S<1-.6975=.3025\).

The short \(A_4\) selection is impossible. In its previous
argument replace the cap \(.424\) by \(.3025\), using the
singleton in place of \(B\). The same product and tangent tests
force \(q\ge2/5,\ s^2=2/5+1/(4\phi)\). But then the edge
estimate gives \(e_S>.16\) and the second contact bound fails.

### One \(H_4\)

Suppose the other four is not \(H_4\). It costs more than \(.388\)
by the selection list below \(.452\) and the short-wall exclusion.
At energy below \(.552\) all \(H_4\) directions are tied and
only a simple terminal contact survives, as in the two-\(H_4\)
calculation. Its foreign cost \(Q\) must satisfy
\[
        (\phi+Q)/(5/8-Q)<4(.552)/(1-.552)^2 .
\]
Thus a contact to the other four requires \(Q=2/5\), a simple
bond at an \(A_4\) end. This forces
\(e_H\ge J(\sqrt{(\phi+2/5)/(\phi+5/8)})^2>.518\).
Then \(e_S<.094\) and \(q=0\). If the other four costs below
\(.430\), its selected squared height is at most \(.413\),
forcing \(s^2\ge1/(4\cdot .413)\) and \(e_S>.11\).
Otherwise \(e_S<.052\), and the product with the \(H_4\) wall
requires \(s^2=1/(4(\phi+2/5))\). Its first squared tangent
is \((\phi+2/5)/(\phi+5/8)\), so the sum with
\(s^2/(1+s^2)\) lies between one and \(1.011\). The common
perpendicular formula below gives a pair cost above \(.8\),
impossible. The two remaining selections have \(Q=0,1/4\).

If the \(H_4\) selection is pure, apply the first corner bound to
its first axis and the singleton. Their energy sum is below
\(.612<3.7/5.7\). Hence the squared singleton tangent is at most
\(1-t^2<.279\), so \(q=0\) by \(s^2>q\).
The product with the selection gives \(s^2=1/(4\phi)\) or
\(1/(2\phi)\). In the latter case the sum of squared tangents
exceeds \(.957\), forcing energy above \(.612\) by the meeting
vertex estimate.

For a mixed selection the other four must cost more than \(.430\).
Indeed the alternatives below that value are the \(A_4\) labels
\(7,8,9\), and none of their squared heights times \(\phi+1/4\)
is in the squared contact spectrum. Thus \(e_S<.151\), since
the mixed selection costs more than \(.4195\). Again \(q=0\).
The negative product with that selection is
\[
             s\sqrt{\phi+1/4}-\tfrac12\sqrt{1+s^2}.
\]
This is below \(1/\sqrt2\) by the singleton cap. At zero it gives
\(s^2=1/(4\phi)\). At \(1/2\) it gives
\(s^2=(\phi+1/4)/\phi^2\), with \(e_S>.133\). Then the
other four costs less than \(.448\). Only the \(A_4\) selection
of squared height \((2+3\sqrt2)/5\) or the \(D_4\) seven remains.
Their squared heights times \(s^2\) lie respectively in
\((.889,.893)\) and \((.443,.447)\), both forbidden.

It remains to use a pure singleton opposite with \(s^2=1/(4\phi)\).
Let \(L=\sqrt{1+s^2}\) and let \(d\) be any opposite on the
other four, of height \(a\) and contact \(\beta\) to the old
singleton. There is no spherical extension of the old \(H_4\),
so the entire outside cost of \(d\) is \(\beta^2\). Impose
the two actual contact magnitudes
\[
        as-\beta L,\qquad a\sqrt{\phi+P^2}-\beta P,
              \qquad P=0,\ 1/2
\]
with the choice \(P\) of the \(H_4\) selection. One may relax
the test by allowing either choice separately at each \(d\).
The first magnitude gives \(a\ge\beta L/s\). Hence
\(\beta\ge\cos(\pi/5)\) is impossible because it would give
\(a^2/(1-\beta^2)>4(.552)/(1-.552)^2\).

The [fixed-height check](../../scripts/check_compact_vertical_h4.py)
therefore uses \(\beta=0,1/2,1/\sqrt2\), and for each possible
first magnitude \(g\) takes \(a=(g+\beta L)/s\). Include zero
only for \(\beta>0\), labels through ten, and the full intervals
from the eleven label to one and from one to the edge cap.
For native retained cost \(q_i\) intersect the original wall
range with
\[
                  z^2=C_{ii}/(a^2+1-q_i-\beta^2).
\]
On these ranges use the two displayed products and the original
[component inequalities](compact_wall_prices.md). The
[recorded check](../../results/compact_verticalh4a_20261223.json)
excludes all of \(A_4,D_4,B_4,F_4\) at \(.552\), the cap from
the \(H_4\) and singleton pair price.

### Two fours of types other than \(H_4\)

Both energies exceed \(.388\), so \(e_S<.224\) and \(q<.49\).
In fact \(q=0\). To see this, a nonzero contact could only be
a single simple bond at an \(A_4\) end, costing \(2/5\).
If a four costs at least \(.440\) then \(e_S<.172\), too
little for that contact. Thus on the contacted four there is an
end label \(m=7,8,9\) with \(\beta=\cos(\pi/m)\) and squared
height \(h=(8/5)\beta^2-1\). A singleton contact gives
\(s^2\le(3/5)4(.224)/(1-.224)^2<.894\). The negative product
with the selection is \(s\sqrt h-\beta C_{1j}/2\), where
\(C_{1j}=2/5\) or \(8/5\). It is less than \(1/2\), hence
zero. The smaller entry forces \(s^2<2/5\), the larger
\(s^2>.894\). Both are impossible.

If both energies are below \(.452\), positive products of the
pure selections leave just the following cases.
* Two \(D_4\) sixes have price above \(2(.4485)\), so
  \(e_S<.103\). The product with either wall then requires
  \(s^2=1/2\). The squared tangents at the central node and
  singleton sum to \(2/3+1/3=1\), impossible by compactness.
* Two \(A_4\) selections have squared height
  \(h=(2+3\sqrt2)/5\). We treat this wall below.

Suppose only one energy is below \(.452\). Then the sum on that
four and the singleton is below \(.548\).

**End labels and \(D_4\) leaves.** For a pure selection of
squared height \(h\) we have \(s^2\ge1/(4h)\). This alone
excludes the \(D_4\) six. On the \(A_4\) labels \(7,8,9\)
or the \(D_4\) seven, any larger product magnitude would give
\(s^2\ge1/(2h)\) and violate the cap after adding the individual
price. Set \(b=1/(4h+1)\), the squared singleton tangent. At
the neighbour of the contacted leaf the squared tangent is
\[
               a=h/(h+1-\cos^2(\pi/m)).
\]
In all four cases \(a+b>1\). Project onto these two directions.
The common perpendicular endpoint on the first side has squared
cosine from \(p\) equal to
\[
                      \frac1{1-a}+\frac1{a+b-1}.
\]
This follows by using the displacement
\((\sqrt a,(1-a)/\sqrt b)\), which is feasible by the
[projection comparison](compact_projection.md#a-shared-wall-in-each-of-two-components).
For \(A_4\) labels seven and eight and the \(D_4\) seven the
display exceeds \(((1+.548)/(1-.548))^2\), excluding these cases.

For the \(A_4\) nine write \(X_i=x\cdot U_i\), numbering from
that end, and \(X_S=x\cdot n\) on the singleton. Then
\[
 .779<a<.780,\quad .377<b<.378,\quad
 X_S<\sqrt{.548-.4218}<.356,\quad e_A<.431 .
\]
The same displacement gives
\[
 \sqrt a X_2+(1-a)X_S/\sqrt b
       \ge 1-\sqrt{(a+b-1)(1-a)/b}>.695 .
\]
It follows that \(X_2>.640\). Projecting onto \(U_2\) and its
orthogonal complement now gives \(X_3<.537,\ X_4<.396\),
using \(K_{23}=2/3,\ K_{24}=1/\sqrt6\). The energy on the
last two axes is at most
\[
        .431-(X_2-K_{23}X_3)^2/(1-K_{23}^2)<.29 ,
\]
since \(K_{24}=K_{23}K_{34}\). The axes must be tied, as
[distinct walls](compact_projection.md#releasing-two-directions)
require at least \(J(K_{34})>.34\).

Write their common wall as \(s'p-v'\), with \(Y_i=v'\cdot U_i\).
Its tangents satisfy \(t_3<.835,\ t_4<.686\), by the bounds
on \(X_3,X_4\). Thus \(s'<1.53\). Its negative product with
the nine selection is
\[
                s'\sqrt h-\sqrt{1+h}\,Y_1 .
\]
Inverse positivity gives \(Y_1\ge K_{13}Y_3=Y_3/\sqrt6\),
so this product is less than \(.1\), hence zero.
Therefore \(Y_1/Y_3<.453\). A contact at either node one
or two would contribute at least
\[
        \frac{1}{2\sqrt{C_{11}}}\min_{i=1,2}
          (C_{1i}-C_{13}C_{3i}/C_{33})>.26
\]
to \(Y_1-K_{13}Y_3\), impossible since \(Y_3^2\le1+(s')^2\).
Thus \(Y_1=K_{13}Y_3\) and
\(.753<t_3=K_{13}\sqrt{(1+h)/h}<.756\).

Let \(\gamma,\eta\) be the contacts of this wall to three and
four. If \(\gamma>0\) and \(\eta\le1/\sqrt2\), the inverse gives
\[
       \frac{Y_4}{Y_3}=\sqrt{3/2}\,
           \frac{1.2\gamma+1.6\eta}{2.4\gamma+1.2\eta}<1.04,
\]
contrary to \(t_3/t_4>.753/.686\). For \(\gamma>0\) and
\(\eta>1/\sqrt2\) the retained cost on releasing three
is at least \(1/2\). This gives \(Y_3^2\le.5/(1-t_3^2)<1.18\),
contrary to \(Y_3=(2.4\gamma+1.2\eta)/\sqrt{2.4}\).
Finally \(\gamma=0\) would give \(s'<.756(1.2)/\sqrt{2.4}<.59\),
since \(\eta<1\). The product against the pure singleton opposite
requires \(s'\ge1/(2s)>.64\) with no contact to \(n\), and
\(s'\ge1/(2\sqrt b)\) with one.

**Labels four and three at consecutive \(A_4\) nodes.**
Take \(h=(2+3\sqrt2)/5\). Either the pair with the singleton
costs below \(.548\), or this same selection occurs on both
fours and \(e_S<.119\). In either case \(e_S<.119\).
A contact of label four to the singleton opposite would give
\(s^2=1/(2h)\) and squared tangents summing to one on axis two
and the singleton. A higher label forces \(e_S\ge.104\);
under the cap only labels five and six remain, since for label
at least seven \(s^2\ge\cos^2(\pi/7)/h\) and \(e_S<.119\).
For labels five and six the common perpendicular formula with \(a=h/(h+.5),\ b=s^2/(1+s^2)\)
gives a pair price above \(.56\), impossible in either case.

It remains to use \(s^2=1/(4h)\). The following linear rows
involve the same singleton coordinate throughout.
\[
\begin{aligned}
 .8166 X_1 + .4086 X_S &\ge .591,\\
 .8452 X_2 + .4086 X_S &\ge .654,\\
 1.4143 X_2+X_3 &\ge 1.376,\qquad X_3\ge .488 .
\end{aligned}
\]
The first two rows are the meeting vertices with squared
tangents \(h/(h+5/8), h/(h+1/2)\), respectively. For the last
two use the [projected wall comparison](compact_wall_prices.md)
on the closed second and unclosed third directions. The native
coefficients are \(A=\sqrt{h+.5}\) and \(2A/3\), with
\(d=h-4A^2/9=\sqrt2/3\). The exact third row is
\[
           \sqrt2 X_2+X_3\ge
           (5/3)\sqrt{h(h+.5)}-\sqrt{5d/2}.
\]
The fourth is the shadow at \(2A/(3\sqrt h)\).

For a single occurrence use row multipliers
\((.375,.345,.055,.066)\). Squaring the combined right
side and dividing by the squared length of the combined
direction gives more than \(.548\). For two occurrences
use \((.355,.052,.188,0)\) on each side and add before
squaring. The same calculation gives more than one. In both
computations upper bounds on \(K_{12},K_{13},K_{23}\) are
\(.6124,.4083,.6667\). Thus this selection is also excluded.

### A pure shared wall if both fours cost at least \(.452\)

Continue with neither four of type \(H_4\). Now \(q=0\),
\(e_S<.096\) and \(b=s^2/(1+s^2)<.32\). Each four and
the singleton together cost less than \(.548\). We show neither
four admits any pure wall closing two or more axes.

Suppose such a wall has squared height \(h\). On a closed
axis \(i\) let \(u_i=1-q_i\), with \(q_i\) the cost on the
retained old nodes. The squared tangent is \(a=h/(h+u_i)\).
We must have \(a+b<1\), since equality is impossible and for
\(a+b>1\) the common perpendicular estimate gives
\[
           C^2=\frac1{1-a}+\frac1{a+b-1}
            \ \ge\ \frac4b>12.5>
                \left(\frac{1+.548}{1-.548}\right)^2 .
\]
The positive product with the singleton opposite gives
\(hs^2\ge1/4\), so \(h>.53\). The meeting vertex requires
\[
               \frac{h}{h+u_i}+\frac1{4h+1}
                   \le a+b<T(.548)<.915 .                    \tag{3}
\]
Consequently \(q_i<.65\). Indeed substituting \(u_i=.35\)
gives an increasing function for \(h>.53\) already above
\(.92\) there.

There are at most two native contacts by the cut between the
closed directions. Every contact is retained on some closed
axis, so the only possible labels are three and four. For
a pure wall, every deletion with cost below one closes its
direction. In particular the restriction \(q_i<.65\) applies
to *every* such deletion.

If a label four is present, its node must be isolated in
each closed deletion retaining it. Otherwise the cost would be
at least \(2/3\). Thus it is a leaf and the only possible closed
directions are that leaf and its neighbour. A second contact can
only be a simple one at the neighbour, since any additional
retained contact would bring the cost to \(3/4\) or more and
a second label four would also need an isolated leaf.

* For the single label four, \(h>.53\) requires an old diagonal
  above \(3.06\). The corresponding leaves are the four end of
  \(B_4\) and the ends of \(F_4\). They give affine subpaths
  \(4,4\) and \(4,3,4\), respectively.
* With the additional simple contact, \(A_4\) is already
  excluded by the linear rows above. For \(B_4\) at the four
  end we have \(h=11/2\). At the other end and on \(D_4\)
  we have \(h=1+\sqrt2\). In each case \(u_i=1/2\) on deleting
  the neighbour, violating (3). In \(F_4\) deleting the leaf
  costs \(3/4\).

For a single simple contact the largest possible \(h\) is
\(1/2\), except at a middle node of \(F_4\). There the
contact with that node and its two neighbours gives an affine
star with labels \(3,3,4\). With two simple contacts the path
between them must contain a multiple bond to avoid an affine
cycle. Using letters \(a,b,c,d\) in path order and numbering
\(B_4\) from the four end gives the following list up to symmetry.

| Type | Contacts | Test |
| --- | --- | --- |
| \(B_4\) | \(a,b\) | \(h=3/2+3/\sqrt2,\ u_a=5/8\) violate (3) |
| \(B_4\) | \(a,c\) | \(h=1+\sqrt2,\ u_a=1/2\) violate (3) |
| \(B_4\) | \(a,d\) | \(q_d=3/4\) |
| \(F_4\) | \(a,c\) | The affine star at \(c\) |
| \(F_4\) | \(b,c\) | \(h>10\) violates (3) even at \(u_i=1\) |
| \(F_4\) | \(a,d\) | \(h=1+\sqrt2,\ u_a=1/2\) violate (3) |

This leaves only the case of no pure shared wall. At least
one of the two fours must cost less than \(.497\). Otherwise
\(e_S<.006\) gives \(s^2<.025\). Any opposite on a four
has squared height at least \(1/(4s^2)\) by its positive
product with the singleton opposite if it misses the singleton,
and at least \(1/(4b)\) by acuteness if it contacts it. Thus
both fours would have squared tangents above \(10/11\),
costing more than \(1/2\) each.

### The remaining two low triangles

Return to \(2,3,4\) or \(2,4,4\) with the four costing at
least \(.452\) and the other large component at least \(.414\).
Then \(e_2<.134\), leaving only the ordered pairs \((3;7)\)
and \((7;3)\) in the low dihedral table. Both cost more than
\(.09\) by their larger squared tangent above \(.304\).
Hence the four costs less than \(.496\). An \(H_4\) must have
the terminal selection. Its foreign cost is below \(3/8\),
since \((\phi+3/8)/(\phi+5/8)>T(.496)\). Thus the only
possible foreign contact would be simple on the old \(A_2\)
of \((3;7)\). The product of heights then lies between \(.40\)
and \(.41\). Subtracting either \(2\cos(\pi/7)/3\) or
\(\cos(\pi/7)/3\) gives a negative value or one strictly
between zero and \(1/2\), both impossible for a negative
product magnitude. The pure \(H_4\) was already excluded beside
a low dihedral.

Suppose there is any pure shared wall on the four, with squared
height \(h\). Write \(\alpha=\cos^2(\pi/7)\). The dihedral
squared height is
\[
       h_D=\tfrac43\alpha-1\quad\text{or}\quad
             h_D=\frac1{4(1-\alpha)}-1 .
\]
The two normals have negative product \(\sqrt{h h_D}\)
in magnitude. Thus \(h>.76\) since \(h_D<.328\).

No native contact of the shared wall has label divisible by
seven. Such a label \(m\) requires a leaf and its neighbour
as the two closed directions. Deleting the neighbour must isolate
the leaf, and a second contact can only be at that neighbour.
The edge bound gives
\[
         h\le\frac{4(.496)}{(1-.496)^2}\sin^2(\pi/m)
                <7.82\sin^2(\pi/m).
\]
This is too small for \(m\ge14\), and below \(1.48\) for seven.
A single seven gives \(h=C_{ii}\alpha-1\) with leaf diagonal
\(C_{ii}=8/5,2,4\), none in the remaining range. With another
contact the squared height is at least
\((8/5)\alpha+(12/5)/4+(6/5)\sqrt\alpha-1>1.48\),
using the old diagonals and the adjacent inverse entry.

Every native contact is finite since it is retained in at least
one of the two deletions. Thus \(h=\beta^t C\beta-1\) belongs to
a cyclotomic field of conductor prime to seven. If \(h h_D\)
were a squared finite contact, take a common cyclotomic field
containing its bond, the native and old bonds, and a seventh
root of unity. Apply a power automorphism that is the identity
on the part of the conductor prime to seven and raises seventh
roots to their squares. Such an exponent exists by the Chinese
remainder theorem. It fixes \(h\) and sends \(\alpha\) to
\(\cos^2(2\pi/7)\), making both displayed expressions for \(h_D\)
negative. This is impossible since the image of a squared cosine
is nonnegative.

It follows that \(h h_D\ge1\). For \((3;7)\) this contradicts
\(h<7.82\). For \((7;3)\) the contacted dihedral direction has
squared tangent \(b=h_D/(1+h_D)<1/4\). Any closed direction of
the pure wall has squared tangent \(a\ge h/(1+h)\), so \(a+b\ge1\).
Equality is impossible, and otherwise the common perpendicular
bound gives \(C^2\ge4/b>16\), requiring an energy sum above
\(.6\) instead of below \(.586\). This leaves only a four of
energy below \(.496\) without a pure shared wall.

### Closing the cases with no pure shared wall

For \(A_4,B_4,F_4\) the [check at .497](../../results/compact_puretie5_20261223.json)
already rules out this event. For \(D_4\) retain the same small
component on each of its four axes. In \(1,4,4\) use the cheaper
four. Both four prices are at least \(.452\) in this remaining
case, so \(e_S<.096\), the singleton is pure and its tangent
\(t\) is less than \(.57\) by the edge estimate. If \(t\le.15\)
its squared height is below \(1/40\), which was excluded above.
On any interval \([l,h]\) the cheaper four costs less than
\(\min(.497,(1-J(l)^2)/2)\).

On the two dihedral cases use \(.496\) and both tangent ranges of
the common low triangle. For any wall of the four put \(s\) for
its height and \(B\) for the length of its part in the small
component. Let \(H\) be the height of the common opposite there.
The negative inner product
\[
                       H(s-B/t)
\]
must be an allowed contact. For a dihedral the relevant \(t\)
is the tangent at the node contacted, since the retained
projection is a multiple of its unit dual. Include both choices.
If \(B=0\) the contact is positive.

The outside cost is below \(.78\) by the
[contact bound](compact_wall_prices.md#two-consequences-of-the-same-projection).
For the singleton the possible \(B^2\) are zero and the squared
cosines for labels three through six. For the small triangle they
are zero or, on the old label three, \(1/3,2/3\).
On the other rank four take \(0,2/5,1/2,3/5\), also allowing
\(3/8,3/4\) if it could be a three. These lists follow by
multiplying the old inverse diagonals by the squared label
cosines and imposing the cap. For instance the next singleton
label already costs more than \(.81\).
The [eight checks](../../results/compact_narrowfour1_20261223.json)
in [the shared-height calculation](../../scripts/check_compact_narrow_four.py)
retain the full contact spectrum, in six closed intervals from
\(.15\) through \(.57\) and the two specified triangles.

## A short \(A_4\) beside rank six

Assume just two components, of ranks four and six. Suppose
the four has a pure contact of label five at node one, with
squared height \(a=(8/5)\cos^2(\pi/5)-1\).
Write \(C\) for the old inverse on \(A_4\). We show that
the six costs more than \(.691\), contradicting the price
\(.309\) on the four. No hypothesis on short walls of the
six is needed.

Consider a leaf \(i\) of the six and let \(d\) be its
opposite, of height \(s\). Let \(w\) be its contact cost
on the old four, \(q\) the native retained cost, and put
\[
        Y^2=1+s^2-w-q,\qquad X=x\cdot U_i\ge J(s/Y).
\]
The negative product with the pure selection has magnitude
\[
      g=s\sqrt a-\cos(\pi/5)\,\beta C_{1j},
      \qquad w=\beta^2 C_{jj}
\]
for a single contact on the four. Use \(\beta=0\) for none.

**Positive product magnitude.** We claim \(X>.737\).
For \(g\ge1/\sqrt2\) use \(s^2\ge1/(2a)>10.58\).
For \(g=1/2\) and \(\beta>0\) we have
\(s^2\ge(.5+.2\cos(\pi/5))^2/a>9.27\) and \(w\ge.4\).
Both claims follow by the edge estimate.

For \(g=1/2,\ \beta=0\) we have \(5.29<s^2=1/(4a)<5.30\).
If \(q\ge1/2\) the edge estimate again suffices. Otherwise
consider the \(H_3\) formed by \(d\), the selected wall and
the first old \(A_4\) node. When \(q=0\), the
[face estimate](#the-same-radius-bound-on-every-coxeter-face)
gives \(s-YX=F(d)<.391\). For \(0<q<1/2\) there is just
one simple retained contact, to a node \(n\), since deleting
a leaf leaves a connected rank-five diagram. Thus \(q\ge5/12\)
and the edge estimate gives \(X>.72\). Adding \(n\) to the
\(H_3\) gives \(H_4\), with cost removed from \(d\) equal to
\(1/(4\sin^2(\pi/5))+1/4\). Clearing the contact to \(n\)
and using Cauchy on the remaining native projection gives
\[
       s-YX\le .121+\sqrt{.691-.72^2}\sqrt{q-1/4}<.34 .
\]
In either case \(Y\le\sqrt{6.30}\) proves the claim.

**Zero product.** Numbering from the five contact gives
\(C_{1j}=2(5-j)/5\). Consequently
\[
 s^2=\lambda(5-j)^2(2\beta)^2,\qquad
 \lambda=\frac25+\frac1{4\phi}.
\]
Only simple contacts and double contacts at ends have \(w<1\).
The simple contact at the far end would require a squared
native norm of \(1+s^2-w=1+1/(4\phi)\), which is impossible.
Indeed two native contacts cost more than \(1.2\) by the
[short-wall estimates](#a-short-wall-in-ranks-five-and-six).
The possible old diagonals below \(4(1+1/(4\phi))\) are
\(12/7,20/7,24/7,2,3,4,8/3\). None times a squared contact
weight gives the required value, by checking labels three
through six. Larger diagonals already cost too much.

For contacts to nodes one and two the edge estimate gives
\(X>.737\). The two remaining possibilities have
\[
    (s^2,w)=(4\lambda,3/5),\quad(2\lambda,4/5).
\]
Both give \(X>.661\). Since \(w\ge3/5\), no native retained
contact is possible by the cost \(5/12\). Thus \(Y^2\) is
\(\phi^2\) or \(\phi^2/2\), and the squared contact with
the released node must be \(Y^2/D_i\) for its inverse
diagonal \(D_i\). For \(D_i=3,6,8/3\) none belongs to the
spectrum. The only value above \(\cos^2(\pi/9)\) is
\(3\phi^2/8\), strictly between the squared weights of
labels 23 and 24. The same [cosine enclosures](../../scripts/check_compact_component.py)
suffice for these two labels. Hence \(X>.737\) on such a leaf.

On \(A_6\) use both ends, of correlation \(1/6\). On \(B_6\)
use both ends, and on \(D_6\) use the long end and a short
end. These pairs have correlation \(1/\sqrt6\) and one
diagonal six or three. On \(E_6\) use the ends of the two
long arms, of correlation \(1/2\) and diagonal \(8/3\).
Cauchy gives the following common lower bound on the six.
\[
  \min\left\{\frac{2(.661)^2}{1+1/6},
             \frac{(.661+.737)^2}{2+2/\sqrt6},
             \frac{2(.737)^2}{1+1/2}\right\}>.691 .
\]

## A pure \(H_4\) beside rank six

Suppose the six has no short wall. It costs at least \(.61\),
so the other four costs less than \(.39\). In type \(H_4\)
the selection is pure. Write \(l=\sqrt{e_H}\), so
\(.555<l<.6245\). We prove that certain projections \(X_j\)
on the six satisfy
\[
                    X_j\ge m(l)=.682+1.4(.6245-l).             \tag{4}
\]
The relevant directions, numbered from the long simple end of a
chain or fork, are as follows. In \(E_6\) use the two long ends.

| Six | Directions tested | Old inverse diagonals |
| --- | --- | --- |
| \(A_6\) | two neighbours of the ends | \(20/7,20/7\) |
| \(B_6\) | 1, 2 and the four end | \(2,4,6\) |
| \(D_6\) | 1, 2 and the two short ends | \(2,4,3,3\) |
| \(E_6\) | both long ends | \(8/3,8/3\) |

On \(B_6,D_6\) we require (4) at just one of 1 and 2 and
at all the other indicated directions. For \(A_6,E_6,B_6\)
respectively the two required projections have correlation at
most \(2/5,1/2,1/\sqrt3\). For \(D_6\) the correlations
among the three are at most \(1/\sqrt3,1/\sqrt3,2/3\).
The [component prices](compact_projection.md#component-estimates-in-dimensions-nine-and-ten)
give \(l<.606\) for \(B_6\) and \(l<.619\) for \(E_6\).
Consequently (4) suffices by adding the projections. For the
pairs with correlation bound \(K\), the total energy is at least
\(l^2+2m(l)^2/(1+K)\). For the triple it is at least
\[
                   l^2+\frac{9m(l)^2}{3+4/\sqrt3+4/3}.
\]
Each expression decreases up to the indicated upper endpoint
of \(l\), where it is still greater than one.

### All directions are disjoint

Use the [first \(H_4\) side](#a-pure-h_4-and-another-component)
with the same \(t,Y,H,u,R\) as there. A direction that is not
disjoint would have an opposite of squared height \(1/(4\phi)\)
or \(1/(2\phi)\). The native contact calculation for the short
\(A_4\) excludes the first value. For the second, two contacts
cost more than \(1.31\). Indeed on \(A_6\) use a double bond
and a simple one, and in every other type even the two simple
contacts cost more than \(1.31\) by the old inverses. For a
single contact the only diagonal and weight giving \(1+1/(2\phi)\)
are two and \(\cos(\pi/5)\), respectively. This leaves a five
at the simple end of \(B_6\) or the long end of \(D_6\).

It closes the first four directions, with squared tangents
\(f_1=(1/(2\phi))/(2\cos^2(\pi/5))\) and \(f_4=4f_1\)
at the first and fourth. Thus \(X_4>.786\). On the first
direction the meeting vertex gives
\[
       t X_H+\sqrt{f_1}X_1\ge1-\sqrt{1-t^2-f_1}>.793,
\]
where \(X_H\) is the first projection on \(H_4\).
As \(K_{14}=1/2\), projecting off direction four gives a total
energy bound
\[
        X_4^2+(.793-.243 X_4)^2/.900>1 ,
\]
using \(\sqrt{f_1}/2<.243,\ t^2+3f_1/4<.900\).
This proves disjointness on every direction.

### Bounding the first corner

Use the corner wall \(d\) in the polygon on the first \(H_4\)
axis and direction \(j\) of the six. Keep the notation
\(sp-XU-ZV_j\) for its projection, and write \(w=w_H+w_6\)
for the cost on the retained old nodes of the two components.
Let \(g=-c\cdot d\) be its contact with the selected \(H_4\)
wall. Recall
\[
 s=X/t+k/H,\quad Z^2=1-w+s^2-X^2,\quad
 C^2=1+H^2/u+(s+Hk/u)^2/(1-w-k^2/u),
\]
where \(k\) adds the retained \(H_4\) product to \(g\). We use
\(7.404<R<7.406,\ .849<t<.8494,\ 1-t^2<.2787\).
For \(C\ge8.6\) the first-side comparison already gives
\[
 X_j\ge \frac{1-1/8.6-.8494l}{.515} > m(l).
\]
Assume \(C<8.6\). The following details show (4) unless \(d\)
is exactly the wall (2). We use the [face estimates](#two-h_4s-and-a-singleton-at-full-energy)
with the ambient dimension now ten. In particular the factors
multiplying the residual squared norm of a wall after clearing
one, two or three other normals are
\(.3025,.393,.552\), respectively, whenever the connected
spherical test contains a multiple bond.

**Contact at the released \(H_4\) node.** No second \(H_4\)
contact is possible. To check this, add \(R/2\) to each of
the three lower bounds for \(X\) from the retained \(A_3\)
in the first corner calculation. With their corresponding
lower bounds on \(w_H,k\), each gives \(C>8.6\).
For \(g>0\) only the case of two simple contacts is possible,
one at node one and one to \(c\), with \(w=0\).
Indeed \(g\ge1/\sqrt2\), a multiple bond to node one,
or \(w\ge1/4\) each forces \(C>8.6\) when \(g\ge1/2\).
Here \(4.75<s<4.76,\ X<3.703,\ Z<3.16\).
The path through \(c,d\) and the first two old nodes has labels
\(3,3,5\), giving \(F(d)<.121\). Hence
\(X_j\ge(4.75-.121-3.703l)/3.16>m(l)\).

For \(g=0\) we have \(X=ts\). First suppose the released
bond is simple, so \(4.358<s<4.365\) and \(w<.74\).

* If \(w=0\), use \(H_3\) on \(d\) and the first two old
  nodes. This gives \(s-XX_H-ZX_j<.330\).
* A simple contact to any retained node of the six would add
  that node to the preceding \(H_3\), giving \(H_4\).
  Clear those three old normals from \(d\). The squared
  projection costs on the four and six are respectively
  \(1/(4\sin^2(\pi/5))\) and \(1/4\). The remaining spatial
  norms are therefore below \(3.608\) and \(2.470\), from
  \(X<3.703\) and \(1+s^2-X^2\) before clearing.
  Cauchy would give
  \[
               4.358<s<.121+3.608 l+2.470\sqrt{1-l^2}<4.31 ,
  \]
  where the right side increases up to \(.6245\).
* With a multiple contact to the retained six, its node must
  be isolated after deleting \(j\). Every nonsingleton left
  at the indicated deletions has rank at least four, so such
  a contact there would cost at least \(.8\). Hence \(w\ge1/2\)
  is exactly the cost of this one contact. Clearing it gives
  \(s-XX_H-ZX_j<.389\).

If the released bond is multiple, then \(s>6.15\).
The corner formula gives \(C>6.4,\ w<.463\). Without further
contact the multiple bond gives \(F(d)<.389\).
Otherwise take the simple retained contact. Together with the
multiple bond it removes at least \(3/4\) in a rank-three
test. The residual retained correction is bounded by
\(\sqrt{2/(1+C)}\sqrt{w-1/4}\). Thus
\[
       s-XX_H-ZX_j
            < .314+.521\sqrt{.463-.25}<.555 .
\]

For clarity, the three inequalities required in these cases
are all of the form
\[
 X_j\ge\frac{s_0(1-.8494l)-B}
                  {\sqrt{1-w_0+.2787s_0^2}}>m(l)
\]
with triples \((s_0,w_0,B)\) equal to
\((4.358,0,.330),(4.358,.5,.389),(6.15,0,.555)\).
The expression increases in \(s_0\), and both endpoints
\(.555,.6245\) suffice for the affine comparison in \(l\).

**Only a retained \(H_4\) contact.** Number the retained
\(A_3\) from the released end. The contact at position \(i\)
must be simple and \(g=0\). Indeed a multiple bond or
\(g\ge1/2\) makes the denominator nonpositive or gives
\(C>8.6\), using
\[
 X=R\cos(\pi/5)(4-i)\beta/2,\quad
 k=g+i\beta/4,\quad w_H=i(4-i)\beta^2/2
\]
at weight \(\beta\). At \(i=1,2\) even \(w_6\ge1/4\)
would give \(C>8.6\). Thus the only spatial coefficient on
the six is \(Z\). At \(i=1\) clear the first two old \(H_4\)
nodes in an \(H_3\) test. At \(i=2\) clear the first three
in an \(H_4\) test. Denote the cleared spatial norm squared
by \(q\). Substitution gives the following bounds.

| \(i\) | \(q\) | \(s\) lower | \(Z\) upper | \(\sqrt{X^2+w_H-q}\) upper | Face loss upper |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | \(1/(4\sin^2(\pi/5))\) | 5.38 | 3.103 | 4.462 | .330 |
| 2 | \((2+\phi)/4\) | 3.72 | 2.335 | 2.929 | .230 |

Thus \(X_j\ge(s-\text{loss}-l\sqrt{X^2+w_H-q})/Z>m(l)\)
in both rows, again checking the two endpoints in \(l\).

At \(i=3\), the corner bound leaves \(w_6=0\) or \(1/4\).
The latter requires node one isolated by deleting two.
Then \(Z^2=\phi^2-1/4\), and the released contact must equal
\(Z/\sqrt{D_2}-1/4\), with \(D_2=20/7\) or 4. Both values
are strictly between \(1/2\) and \(1/\sqrt2\).
With \(w_6=0\) this is precisely (2), so \(Z=\phi\).
The squared contact \(\phi^2/D_j\) is forbidden at the two
indicated \(A_6\) nodes, the four end of \(B_6\), and the
short \(D_6\) and long \(E_6\) ends, by the listed diagonals.
For the first of these it lies between the ten and eleven labels.
For the last it lies between the 23 and 24 labels as before.
Finally the walls (2) cannot occur on both nodes 1 and 2
of \(B_6,D_6\), because \(K_{12}=1/\sqrt2\) gives positive
mutual product. This proves (4) where required.

### The last four beside a six with no short wall

Below \(.39\), the [complete lists of shared walls](../../results/compact_light1_20261223.json)
on a four leave the short \(A_4\), the pure \(H_4\), and a
pure eight at one \(A_4\) end. Only the last remains.
It closes the first two directions. Its native coefficients
on directions two and three have ratio \(1:2/3\), and its
squared tangent on two is
\[
       \frac{(8/5)\cos^2(\pi/8)-1}
            {(3/5)\cos^2(\pi/8)}
          =\frac{h}{h+1/2},\qquad h=(2+3\sqrt2)/5 .
\]
Thus the projected wall on these two directions is proportional
to the one in the [consecutive-label calculation](#two-fours-of-types-other-than-h_4).
It gives the same inequality \(\sqrt2 X_2+X_3>1.376\).

If the last two directions have distinct opposites then their
plane has energy \(P\ge J(\sqrt{3/8})>.34\). The projection
of \(\sqrt2 U_2+U_3\) to this plane equals
\((1+2\sqrt2/3)U_3\), by \(K_{24}=K_{23}K_{34}\).
Consequently
\[
   \sqrt2 X_2+X_3\le(1+2\sqrt2/3)\sqrt P+
                    \sqrt{10/9}\sqrt{.39-P}<1.37 ,
\]
where the right side decreases for \(P\ge.34\). Hence the
last two directions must also be tied. The complete lists
contain no such pair of ties. This excludes ranks four and
six at the strict cap one whenever the six has no short wall.

## The remaining comparisons at \(9/10\)

Write \(E=\sum e_D\), and suppose \(E<9/10\). The connected
possibilities are \(A_n,B_n,D_n\). For \(A_9\) and \(B_{10}\)
use the [two earlier bounds](compact_face_distances.md#a-distance-matrix-for-each-heavy-pair).
The [nested-face calculation](../../results/compact_nested4_20261223.json)
excludes \(A_{10},D_{10}\). Only these two affirmative lines are
used from that run. For \(B_9,D_9\) use the
[simultaneous check for \(B_9\)](../../results/compact_triple1_20261223.json)
and the following closed intervals for the squared long-end tangent
in \(D_9\). They cover all of \([0,1]\), with common endpoints.

| Squared tangent | Exact local check |
|---|---|
| \([0,.34]\) | [Three walls](../../results/compact_triple2_20261223.json) |
| \([.34,.50]\) | [Endpoint comparison](../../results/compact_ep5_20261223.json) |
| \([.50,.62]\) | [Endpoint comparison](../../results/compact_ep6_20261223.json) |
| \([.62,.76]\) | [Endpoint comparison](../../results/compact_ep7_20261223.json) |
| \([.76,1]\) | [Endpoint comparison](../../results/compact_ep8_20261223.json) |

Use the [height bound](compact_marked_wall.md) throughout and
(E), (H) on the latter four intervals. The earlier
[interrupted run](../../results/compact_triple3_failure_20261223.json)
on \([.34,.76]\) supplies no price. In each case the
energy cap applies to the entire vertex, with no outside component.
No price at \(9/10\) in a lower dimension is used.

When the smaller of two components has rank two, the other has
rank seven or eight. Both cost at least \(.70\), in rank seven by the
[short-wall comparison](#ranks-seven-and-higher), and in rank eight by the
[individual bounds](compact_distance_marginals.md#individual-rows).
This leaves strictly less than \(.20\) on the dihedral, below
\(2-\sqrt3\). The common opposite in the
[low list](compact_projection.md#small-components-with-a-common-opposite)
has outside cost at most \(3/8\). A contact to the other component
would already cost at least \(7/16\). Hence use the
[triangle comparisons](compact_face_distances.md#a-dihedral-and-one-other-component)
over this entire range. The checks with
[rank seven](../../results/compact_livecost1_20261223.json) and
[rank eight](../../results/compact_tailcost3_20261223.json)
use all the entries of the low list below the corresponding cap.

When the smaller component is a singleton, use the
[price \(.773\)](compact_face_distances.md#one-remaining-component-of-rank-one)
on the other component. Then \(v=X_S\) satisfies \(v^2<.127\).
Its opposite is pure since
\[
          Q<.127(3.127)/(1.127)^2<4/9,
\]
whereas a single outside contact costs at least \(4/9\).
On each closed band \(a\le v\le b\), use one common edge
tangent \(t\) on
\[
             a\le t\le\sqrt{T(\min(b^2,.127))}.
\]
These limits follow from \(J(t)\le v\le t\). On bands with
\(b^2\le.077\) use also the earlier small-singleton estimates.
Elsewhere the [shared-height test](../../scripts/compact_singleton_pair.py)
uses only the ordinary wall and polygon comparisons, keeping
the full range of \(v,t\) with the same large-component energy
cap \(9/10-a^2\). The checks cover
[\(A_8,A_9\)](../../results/compact_tailcost4_20261223.json),
[\(B_8\)](../../results/compact_point1_20261223.json),
\(D_8\) in [the first](../../results/compact_segment2_20261223.json),
[second](../../results/compact_segment3_20261223.json)
and [last three](../../results/compact_segment4_20261223.json) bands,
[\(E_8\)](../../results/compact_segment5_20261223.json),
[\(B_9\)](../../results/compact_segment6_20261223.json)
and [\(D_9\)](../../results/compact_segment7_20261223.json).
The last four keep the simultaneous comparison with the singleton
and also use (E) when the replacement has no outside contact.
The bands share the endpoints
\(0,.195,.245,.277,.313,.357\). The receipt checker
verifies consecutive coverage. The two interrupted
[combined](../../results/compact_ep1_failure_20261223.json)
and [unsubdivided](../../results/compact_segment1_failure_20261223.json)
checks are retained separately and contribute no rows.

## Checking the LP and SDP

Keep the [face model](compact_face_distances.md#collecting-the-comparisons-in-the-lp-and-sdp)
in full, including all 26 free feature multipliers. Each new scalar
row is first a comparison at one vertex. Each matrix is a Gram
inequality there. Sum over occurrences, keeping common variables
for the same distances. The [extension](compact_terminal_model.py)
uses the sorted rank masses, giving zero to nonexistent components.
Here is the lower certificate in terms of the energy in each event.

* Three ranks at least three have zero mass by the projection
  argument. Use the previous price and its difference from one
  times the row that the mass is nonpositive.
* The connected event, the two-component events with smaller
  rank one or two, and ranks \(4,5\) have price \(9/10\) by
  the checks above. Use the same price for \(1,4,4\), \(2,3,4\)
  and \(2,4,4\).
* For \(3,7\), \(1,1,8\) and \(1,2,7\) use price one.
  For \(1,1,7\) use \(.66+2-\sqrt3\), rounded down.
  All remaining events have a rank five or six and use the
  short-wall allocation, taking the stronger of this and the
  earlier comparison.

For each event subtract the excess price over \(9/10\) by
adding the same multiple of its nonnegative mass to the
inequality in the form “cost minus price times mass”. Sum
and use the energy and total-mass equations. The result is
\(\sum E_D-9/10\ge0\). This uses only scalar rows, so it works
for both relaxations. For the reverse inequality use the following
array supported on the connected \(D_n\) event with zero short-wall
masses. Increase the first six Euclidean coordinates of the
original trial centre by .005 before taking its axis projections.
Use deterministic half-lengths for this new array so the conditional
moments can all be evaluated at one atom. To specify them put
\(t(w)=2w/(1+w^2)\), and let \(j_*(t)\) be \(J(t)\)
with the square root rounded down to twelve decimal places
and the resulting ratio rounded down to ten. Start at
\(w_2=j_*(.887)\). Set \(w_1\), then \(w_3,\ldots,w_{n-2}\),
by applying \(j_*\) to the midpoint of the adjacent correlation
enclosure divided by the previously assigned neighbor time.
Use \(w=.742\) at both short arms.

Before the following small change, every adjacent product
along the stem is in its correlation enclosure. The first
five transverse vectors vanish. Thus (F) fails. Replace
\(w_1\) by \(j_*(t(w_1)+1/40000)\), use mean transverse vector
\(e_2/70000\) there, and set the squared moment to \(1/25000\).
Increase the first wall scale from \(1-2Y_1\) by \(3/250000\)
and decrease \(Z_1\) from \(T_1\) by \(1/100000\).
The two short arms have transverse means \(.21 w_1\) in their respective
chain charts, with squared transverse moments .064, scale means
\(1-2Y_i+.085\) and \(Z_i=T_i-.027\). Use inner products
of the prescribed mean vectors for the off-diagonal entries.
The function `feasible` specifies the rational roundings.
The no-contact check allows position 1, although the full
set of moment entries need not come from any chamber. The [checker](../../scripts/run_compact_terminal_model.py)
expands the multipliers and tests the point on the original
rational equations and blocks, including the full SDP matrices.

This gives a proposed lower bound on \(\tanh^2 R\) at any
interior centre. The same least-dimension argument used at
\(17/20\) transfers it to all dimensions at least nine.
A dimension exclusion by this objective requires a lower bound of one. An array of moments attaining \(9/10\) cannot
settle that question.

## Further inequalities at the full energy cap

These are additional geometric comparisons for the next relaxation.
They do not enter the coefficients or certificates at \(9/10\).
All the proofs use the same centre \(p-x\) and the normalizations
of (M) and (F).

### Separating a trial point by two time thresholds

For two axes let \(K=U_i\cdot U_j\in[k,k']\). Write \(t,u\) for
the two edge tangents and \(l,r\) for the scales of the opposite
unit normals. Put \(B=U_i\cdot R_j+R_i\cdot U_j+R_i\cdot R_j\).
Thus \(\Delta=tu-K-B=\gamma lr\), with \(B\ge0\). Choose a
forbidden open interval \((a,b)\) with \(0\le a<b\) and numbers
\(0\le x<T<1,\ 0\le y<U<1\) satisfying
\[
              TU-k < b\sqrt{(1-T^2)(1-U^2)}.
\]
For every \(w>0\),
\[
 tu-k'-B \le
 \frac a2\left(wl^2+\frac{r^2}w\right)
 +(1-k)\left(\frac{(t-x)^2}{(T-x)^2}
                 +\frac{(u-y)^2}{(U-y)^2}\right).             \tag{T}
\]
Indeed inside the rectangle \(t\le T,\ u\le U\), we have
\(\Delta\le TU-k<b lr\), since \(l^2\ge1-t^2,\ r^2\ge1-u^2\).
Thus \(\gamma\le a\). Outside the rectangle one square
is at least one, and \(\Delta\le1-k\). This includes repetitions
and dotted edges. Replacing both squared scales as in (W2) and
averaging gives a linear comparison on the original moments.

For the first and third positions of the trial fork use
\((a,b)=(1/2,1/\sqrt2)\), \(x=.7972,\ y=.9205,\ T=.8,\ U=.922\)
and \(w=.65\). The [local test](../../scripts/check_compact_time_rectangle.py)
checks these constants and the original arrays separately from
the optimization. Cutting off one assignment does not determine
the minimum over the other assignments.

### Five positions with exact propagation

Consider a \(B_n\) component of rank at least five or a \(D_n\) component
of rank at least seven, with any other components present. Number from
the long end, using only the stem in type \(D\). For the first five
unit duals \(U_i\) one has \(k_{ij}=U_i\cdot U_j=\sqrt{i/j}\) for
\(i<j\), by the prefix realization of the duals. Write
\[
 t_i=\tanh L_i,\qquad h_i=\sqrt{1-t_i^2},\qquad
 \ell_i c_i=t_ip-U_i-R_i,\qquad R_i\perp U_i,\quad
 \ell_i^2=h_i^2+|R_i|^2 .
\]
Here \(c_i\) is the outward unit wall across the edge of length \(L_i\).
The residual \(R_i\) includes all other components. Set
\(\delta_{ij}=1\) for distinct opposites and zero otherwise.

A stronger form of (F) is
\[
 \boxed{\displaystyle
 \sum_{i=1}^{5}|R_i|^2+
 \sum_{i=1}^{4}
 \left(t_it_{i+1}-k_{i,i+1}+2(1-\delta_{i,i+1})\right)
 \ \ge\ \frac1{100}.}
\]
Only adjacent products and adjacent repetition indicators are used.
The old normal-product diagonals give the five squared residuals.
On summing over occurrences, constants multiply the component mass.
Replacing \(k_{i,i+1}\) by a lower enclosure weakens the comparison.

To prove this, write \(V_i=U_i+R_i\). In the old normal basis on
deleting \(i\), \(R_i\) has nonnegative coefficients. Indeed
\(R_i\cdot n_j=-\ell_i c_i\cdot n_j\ge0\) for \(j\ne i\), and the
inverse Gram matrix of the retained normals is nonnegative. The
coefficient at \(i\) vanishes since \(R_i\perp U_i\). Also
\(V_j\cdot n_k\ge0\) for every old normal, including \(k=j\).
Consequently
\[
 V_i\cdot V_j=k_{ij}+U_i\cdot R_j+R_i\cdot V_j\ge k_{ij}.
\]
For distinct opposites \(t_it_j\ge V_i\cdot V_j\) by acuteness.
A repeated adjacent opposite already contributes more than one in
its own parenthesis.

Suppose the boxed left side is below \(1/100\). Then all adjacent
opposites are distinct, all adjacent products are in
\([k_{i,i+1},k_{i,i+1}+.01)\), and \(|R_i|^2<.01\).
If \(R_i\ne0\), some retained contact is at least \(\ell_i/2\).
Thus \(|R_i|^2\ge\ell_i^2/4\) and \(h_i^2\le3|R_i|^2<.03\).
In particular \(t_i^2\le.97\) forces \(R_i=0\) exactly.

The adjacent products, using \(t_j<1\), give
\[
 t_1<.718/.816<.88,\qquad
 t_2<.827/.866<.956,\qquad
 t_3<.877/.894<.981 .
\]
Each numerator bounds \(t_it_{i+1}\) above, and each denominator
bounds \(t_{i+1}t_{i+2}\) below. Hence the first three residuals
vanish, and \(h_1>.47,\ h_2>.29,\ h_3>.19\).
For two such adjacent positions the unit contact is
\[
 \gamma_{ij}=-c_i\cdot c_j=\frac{t_it_j-k_{ij}}{h_i h_j}.
\]
In particular \(\gamma_{12},\gamma_{23}<.01/(.29\cdot.19)<1/2\),
so both vanish.

Put \(r=t_2^2\). We now have \(t_1^2=1/(2r)\),
\(t_3^2=2/(3r)\), so \(2/3<r<1\) and
\[
 \gamma_{13}=\frac{\sqrt2(1-r)}{\sqrt{(2r-1)(3r-2)}}>0 .
\]
In particular these walls are distinct. The requirement
\(\gamma_{13}\ge1/2\) gives \(r\le(9-\sqrt{33})/4<.814\).
Then \(t_4^2<.877^2(3\cdot.814/2)<.94\).
Thus \(R_4=0,\ h_4>.24\), and \(\gamma_{34}=0\) by the same gap.
Now \(t_4^2=9r/8\) and
\[
 \gamma_{24}=\frac{3r-2}{\sqrt{(1-r)(8-9r)}}>0 .
\]
The lower bound \(1/2\) gives \(r\ge(31+\sqrt{97})/54>.7564\).
It follows that \(t_5^2<.905^2\,8/(9\cdot.7564)<.964\).
Again \(R_5=0,\ h_5>.18,\ \gamma_{45}=0\).
This yields \(t_5^2=32/(45r)\) and
\[
 \gamma_{35}=\frac{8-9r}{\sqrt{(3r-2)(45r-32)}}>0 .
\]

Only three alternatives for \(\gamma_{24}\) need be considered.

* If \(\gamma_{24}=1/2\), then \(r=(31+\sqrt{97})/54\).
  We have
  \[
   \gamma_{13}^2-1=\frac{r(3-4r)}{(2r-1)(3r-2)} .
  \]
  This is negative at \(r\), but positive at its conjugate
  \((31-\sqrt{97})/54\in(0,1/2)\). No square of a finite
  Coxeter cosine can have a conjugate greater than one.
  Indeed its conjugates are squares of cosines obtained by
  replacing a root of unity by another root of the same order.
* If \(\gamma_{24}=1/\sqrt2\), then \(r=7/9\), giving the
  forbidden parallel contact \(\gamma_{35}=1\).
* Otherwise \(\gamma_{24}\ge\cos(\pi/5)>.8\). Its formula
  increases in \(r\), with value less than \(.8\) at \(.784\).
  Thus \(r>.784\), and the decreasing \(\gamma_{13}\) is below
  \(1/\sqrt2\). It must equal \(1/2\), so
  \(r=(9-\sqrt{33})/4>.813\). But the decreasing
  \(\gamma_{35}\) is then positive and below \(1/2\).

This proves the boxed inequality without an angular subdivision.
In fact the coefficient two on each repetition can be reduced to
\(1.01\), since \(k_{i,i+1}<1\).

### Disjoint walls and scaled heights

Let \(c,d\) be actual outward unit walls,
\(\gamma=-c\cdot d,\ a=F(c),\ b=F(d)\), and \(s=a+b\).
For \(\gamma>1\) the vectors \(\gamma c+d\) and \(c+\gamma d\)
are timelike, each of square \(1-\gamma^2\). They are future
because \(F\) is positive on each. Their products with \(c,d\)
are zero or \(1-\gamma^2\), and all other wall products are
nonpositive. Their normalizations therefore lie in the chamber.
It follows that
\[
 \gamma a+b\le\sqrt{\gamma^2-1},\qquad
 a+\gamma b\le\sqrt{\gamma^2-1},\qquad
 \gamma\ge g(s):=\frac{4+s^2}{4-s^2}.
\]
Indeed addition gives \(s\le2\sqrt{(\gamma-1)/(\gamma+1)}<2\).

For meeting walls use any vertex \(q\) of the intersection.
In \(q^\perp\) the spatial part of the normalized centre has
squared norm \(F(q)^2-1+E\le E\), and \(c+d\) has square
\(2(1-\gamma)\). Thus \(s^2\le2(1-\gamma)E\).
This also holds for identical walls with \(\gamma=-1\).
Together these arguments give, **without any marked-wall estimate**,
\[
              |\gamma-1|\ \ge\ (a+b)^2/2 .
\]
In the pair matrix put \(l,r>0\) for the two scales,
\(f=la,\ g_1=rb,\ Q=\gamma lr,\ H=lr\). We obtain
\[
 |Q-H|\ge\frac{(rf+lg_1)^2}{2H}\ge2fg_1 .
\]
This controls the limiting angle from both sides. For any
\(\delta,\tau>0\) take the tangent to the square at \(\delta\)
and use \((rf+lg_1-\tau H)^2\ge0\). Summation gives the linear row
\[
 A-2B+C\ge
 2\delta\left(\tau\langle rf+lg_1\rangle-\frac{\tau^2}2\langle H\rangle\right)
 -\delta^2 m ,
 \quad A=\langle Q^2\rangle,\ B=\langle QH\rangle,\ C=\langle H^2\rangle .
\]
Here \(m\) is the total mass. When the cross moments of the heights are
unavailable, for any \(v>0\) and fixed \(r_0\) use
\[
 rf\ge r_0 f-v(r-r_0)^2-\frac{\alpha^2 l^2}{4v}
\]
and the analogous inequality for \(lg_1\). One may take \(\alpha=1\)
by the common-vertex argument for a single wall, or \(11/20\)
using the marked-wall estimate.

#### A sharper coefficient in (W2)

This consequence uses the two earlier geometric bounds
\(a,b\le11/20\) and \(s\le21/20\) for distinct meeting walls.
Let \(D=.55(l+r)-f-g_1\), let \(M\) bound both scales, and
let \(\eta=1\) for distinct walls and zero otherwise.
For every \(\lambda>0\),
\[
 \boxed{\displaystyle
 20\lambda D+\frac{279}{521}Q+
 \frac{800}{521}M^2(1-\eta)\ \ge\
 p=\lambda(l+r)-\tfrac12(\lambda^2+l^2+r^2).}
\]
Indeed \(p\le\min(lr,\lambda\min(l,r))\) by completing squares.
For distinct walls put \(\xi=20(1.1-s)\ge0\).
We have \(20\lambda D\ge \xi\lambda\min(l,r)\).
If \(\xi\ge1\) this suffices. Otherwise the walls are disjoint.
Since \(g\) is convex on \([0,1.1]\),
\(g(1.1)=521/279\) and \(g'(1.1)<20g(1.1)\), its tangent
at \(1.1\) gives \(g(s)\ge (1-\xi)521/279\).
Thus the second term pays at least \((1-\xi)lr\).
For identical walls \(Q=-lr\), and the compensation gives at
least \(lr\). All terms are available in the original distance LP.
As in (W2), using a lower enclosure of the old axis correlation
only increases the left side.

### A two-sided correction to (E)

Return to an edge at \(p\) with unit dual \(U\), tangent \(t\)
and \(h=\sqrt{1-t^2}\). Let \(q=(p-tU)/h,\ H=(tp-U)/h\).
The retained normals \(n_j\) can include **all** other components.
Let \(C\) be their inverse Gram matrix and let \(\beta_j\) be
the nonnegative unit contacts of the new wall \(c\) with them.
Set \(s=C\beta,\ \sigma=\sqrt{1-\beta^TC\beta}>0\).
Sphericity at \(q\) gives the strict sign. The exact unit normal is
\[
 c=\sigma H-\sum_j s_jn_j .
\]
Write \(X=x\cdot U,\ y=F(H),\ f=F(q)\) and
\(R=\sum_j s_j(x\cdot n_j)/\sigma\). Then
\[
 y=(t-X)/h,\qquad X=t-hy,\qquad f=h+ty,\qquad
 0\le R\le y\le J(t)=\frac{t}{1+h},\qquad
 y-R=F(c)/\sigma .
\]
The upper bound on \(y\) follows from \(f\le1\). The lower
bound uses positivity of the wall heights. The important point
is that the lower endpoint for \(y\) retains the old coordinates
of the contacts.

The returning unit dual is \(H\). For the other nodes the duals
are the normalizations of \(\sum_k C_{jk}n_k+(s_j/\sigma)H\).
Consequently, for a pair with distinct opposites and positive
correlation \(k\), (M) has the form
\[
               f\le a+D\cdot x+B y .
\]
Here \(a=1-P(k)/c(k)\), and \(D+B H\) is the sum of the two
unit duals divided by \(2c(k)\), with \(D\) in the span of the
retained normals. It is a nonnegative combination of them.
No assumption that the new wall misses a different component
is needed when its contacts are retained in these formulas.

Suppose \(t\in[l,u]\), and let \(m_c\) be any valid upper bound
for \(F(c)\), for example one, or \(11/20\) using the marked-wall
estimate. For every \(\mu>0\) and real \(d\),
\[
\boxed{\begin{aligned}
 \mu X+D\cdot x-dR
 &\ge \min_{z\in\{l,u\}}\min\left\{
       1+(\mu-B-d)J(z),\quad \sqrt{1-z^2}+\mu z
       \right\}\\
 &\hspace{1cm}-a+\min(0,d)\,m_c/\sigma .
\end{aligned}}
\]
Indeed the left side is bounded below by
\[
 h+\mu t+(t-B-d-\mu h)y-a+d(y-R).
\]
The last term is at least \(\min(0,d)m_c/\sigma\). Minimize
the affine part over \(0\le y\le J(t)\), then minimize the two
resulting functions over the interval for \(t\). The first is
monotone and the second concave. This proves the formula even
when the upper endpoint is the limiting value one.

The case \(d=0\) is (E). If
\(d=l-B-\mu\sqrt{1-l^2}\ge0\), the coefficient of \(y\)
is nonnegative throughout the interval, giving the simpler row
\[
 \mu X+D\cdot x-dR\ge
       \min_{z\in\{l,u\}}(\sqrt{1-z^2}+\mu z)-a .
\]
A simple contact with an old isolated node contributes at least
\((x\cdot n_j)/\sqrt3\) to \(R\). In an interval implementation
round each **combined** coefficient of \(x\cdot n_j\) upwards
and lower bounds downwards. This remains valid with negative
combined coefficients, since every old product \(x\cdot n_j\)
is nonnegative. If the retained contacts are unknown, use
uniform bounds on the coefficients and a positive lower
bound on \(\sigma\), or omit that comparison.

### Two dihedrals beside a component of rank at least five

In ranks \(2,2,r\) with \(r=5,6\), write \(D,B\) for the two
dihedrals, ordered by energy. We claim
\[
                    S=e_D+e_B\ge .414 .
\]
Suppose \(S<.414\). Use the notation of the
[projection argument](compact_projection.md#one-point-one-energy-budget).
For an opposite \(s p-v\), let \(q\) be its total retained cost on
the chosen edge and \(Q\le q\) its cost outside the native component.
Then \(t^2=s^2/(1+s^2-q)\) and \(s^2\le(1-q)H(e)\) on a component
of energy \(e\). A contact to an outside component is unique there
by spherical replacement. At a node of that component with squared
tangent \(f_j\) its cost \(w\) satisfies \(w\le s^2 f_j\) by the
shadow bound. In another dihedral of label \(l\) this cost is at
least \(1/(4\sin^2(\pi/l))\). In rank at least five it is at least
\(5/12\), by taking a connected five-node subtree through the
contact and reducing its labels to three. The smallest inverse
diagonal in \(A_5,D_5\) is \(5/3\), and enlarging the diagram or
its bond weights only increases the inverse entries by the
nonnegative series for the inverse.

Whenever two chosen opposites miss each other's components, put
\(R=t_D^2+t_B^2\) for these two directions. The feasible displacement
in [(3)](compact_projection.md#releasing-two-directions) gives
\(\min(R,1/R)\le T(S)\), with \(R=1\) excluded by compactness.
Here \(R\le2T(S/2)\) by concavity and
\(2T(.207)T(.414)<2(.569)(.829)<1\). This rules out \(R>1\),
so **every** such pair satisfies \(R\le T(S)<.829\).

**A small table of common walls.** Below \(p_0=2-\sqrt3\) both
directions of a dihedral have one opposite by (2) of the projection
argument. Write \(k\) for its old label, \(c=\cos(\pi/k)\), and
\(a,b\) for the contact weights on its two old nodes. Each is
zero or the cosine of a finite Coxeter angle since each node is
retained in one replacement. The squared native length \(m\),
squared height \(h\) and larger squared tangent \(f\) are
\[
 m=\frac{a^2+2cab+b^2}{1-c^2},\qquad
 h=m+Q-1,\qquad f=\frac{h}{h+1-Q-\max(a^2,b^2)} .
\]
Here \(m>1\). To see this, write \(v=u+v'\) for its native and
outside parts. Since \(Q<1\), the projection \(s p-u\) is spacelike.
Projecting \(p\) onto its hyperplane gives the Klein displacement
\(s u/m\). The old walls pass by the dual cone, the chosen wall
has product zero, and every other nonincident wall passes since
\(s p-u\) adds a nonnegative combination of old normals to the
chosen wall. Thus the farthest-point comparison gives
\(x\cdot u>s/2\). If \(m<1\) the same argument on \(v'\) gives
\(x\cdot v'>s/2\), contrary to interiority \(x\cdot v<s\).
If \(m=1\), then \(s p-v'\) is a feasible future null vector by
the same wall tests, contrary to compactness.
As \(f<T(p_0)=2/3\), we get
\[
                 Q<h<2(1-Q-\max(a^2,b^2)).
\]
If \(Q>0\), it is at least \(1/3\), so both contact weights are
strictly below \(1/\sqrt2\). All nonzero contacts are simple.
Two require \(k\ge4\), one requires \(k\ge7\) by \(m>1\).
Two, or one with \(k\ge8\), give \(m-1\ge1/\sqrt2\), too large.
At \(k=7\) one has \(m-1>.327\), which excludes \(Q\ge5/12\).
Thus the only mixed possibility is \(k=7\), one simple contact,
and \(Q=1/3\) at an \(A_2\) node. It has \(h<.663\) and \(f>.60\).

For \(Q=0\) and \(f<.569\) the complete list is as follows.
The first two rows of unordered pairs allow either order.

| Old label and contact label(s) | \(f\) | \(h\) |
|---|---|---|
| \(\{3,7\}\) | \((.304,.305)\) | \(<.329\) |
| \(\{3,8\},\{4,5\}\) | \((.47,.486)\) | \(<.708\) |
| \(3\,;\,3,4\) or \(4\,;\,3,3\) | \((.485,.486)\) | \(<.708\) |

Indeed for one contact \(f=(c^2+a^2-1)/(c^2a^2)\) increases
in each squared cosine. The first excluded upper pairs are
\((3,9),(4,6),(5,5)\). For two contacts \(f\) increases with
each label, the all-simple triangle has \(m=1\), and
\((3;3,5),(3;4,4),(4;3,4),(5;3,3)\) all give \(f>.66\).
The displayed bounds follow by substitution, using
\(.81174<\alpha=\cos^2(\pi/7)<.81175\) and
\(\cos^2(\pi/9)>.88\). For the first inequality bracket the
root above \(3/4\) of \(64x^3-80x^2+24x-1\). For the second,
\(\cos(2\pi/9)\) is the root above \(1/2\) of \(8x^3-6x+1\)
and exceeds \(.76\).

**Identifying the smaller dihedral.** Since \(e_D<.207\), its
common wall has \(f\le T(e_D)<.569\). Thus it is pure and in the
table. If \(e_B<p_0\), the mixed possibility on \(B\) would
require \(1/3\le h_B f\), but \(.663(.486)<1/3\). If pure, it
has \(f_B<.829-f<.525\) by the two-direction comparison, so the
same table applies. The two larger tangents cannot both have
squares above \(.47\). Thus \(h_D h_B<.329(.708)<1/4\), giving
a forbidden product strictly between \(-1/2\) and zero for the
two pure walls.

It follows that \(e_D<.414-p_0<.147\). As \(T(.147)<.45\)
only \(\{3,7\}\) remains, with \(f=4-3/\alpha\). In particular
\(f>.304>T(.09)\), so \(e_B<.324\), \(T(e_B)<.74\) and
\(H(e_B)<2.84\).

**All opposites on \(B\).** Fix any one of them, of height \(s\)
and squared native length \(m_B\). Write \(h=h_D\).

* If \(D\) has old label seven, no wall on \(B\) can contact it
  since that would cost more than one. Here
  \(h=1/(4(1-\alpha))-1\) lies between \(.327\) and \(.329\).
  The product with the pure wall gives \(s^2\ge1/(4h)>.75\),
  and \(t^2<.829-f<.525\). A contact to rank \(r\) would give
  \(t^2>.75/(1+.75-5/12)>.56\). Hence \(Q=0\).
  Since \(s^2\le t^2/(1-t^2)<21/19\), the positive magnitude
  \(s\sqrt h\) is below \(1/\sqrt2\), so equals \(1/2\).
  Thus \(m_B=1+1/(4h)\).
* If \(D\) has old label three, then \(h=4\alpha/3-1<.083\).
  Missing \(D\) would require \(s^2\ge1/(4h)>3\), impossible.
  For a contact of cost \(w\) at node \(j\) one has
  \(w/f_j\le s^2<2.84(1-w)\). This excludes \(w\ge2/3\)
  and the smaller tangent square \(f/4\). Hence \(w=1/3\)
  at the unique node with square \(f\). A further contact to
  rank \(r\) would give \(s^2<2.84(1-1/3-5/12)=.71\), below
  \(w/f\). Thus \(Q=1/3\). The wall product has magnitude
  \(\sqrt h(s-\sqrt{w/f})\), by taking the dot product of the
  two spatial vectors on \(D\). It is below
  \(\sqrt{.083(2.84)}<1/2\), so vanishes. We obtain
  \(s^2=1/(3f)\) and \(m_B=1+1/(3f)-1/3\).

In either case every opposite on \(B\) has the same outside
vector and the same squared native length
\[
               m_B=1+\frac{1-\alpha}{4\alpha-3}
                    \ \in\ (1.75,1.78).
\]
Two distinct opposites are impossible. Their native vectors are
in the cone of the two dual directions, of mutual cosine at least
\(1/2\), so their spatial dot product is at least \(m_B/2+Q\).
This exceeds \(s^2=m_B+Q-1\), contradicting acuteness.

Finally a common wall on \(B\) cannot realize this length. With
two contacts on \(A_2\) the labels \(3,5\) give \(m_B<1.746\)
and the next possibilities \(3,6\) and \(4,4\) give \(m_B>1.91\).
For old label four, two simple contacts give \(m_B<1.708\)
and raising either label gives \(m_B\ge 2.5\). From old label
five on, even two simple contacts give \(m_B>2.61\).
With just one contact and old label \(l\le5\) the larger
squared tangent is
\[
                \frac{m_B+Q-1}{m_B\cos^2(\pi/l)} .
\]
This is greater than \(.525\) if \(Q=0\), and greater than
\(.74\) if \(Q=1/3\), violating the respective bounds above.
For \(l\ge6\) only a simple contact could give \(m_B<2\).
Then \(m_B=1/(4\sin^2(\pi/l))\) is below \(1.708\) through
\(l=8\) and above \(2\) from \(l=9\). This proves the claim.

With no short wall on rank five or six we now have
\(.414+.586=1\) or \(.414+.61>1\). With a short wall the
individual partner bounds give \(.448+2(.284)>1\) or
\(.56+2(2-\sqrt3)>1\). These exhaust \(2,2,5\) and \(2,2,6\).
