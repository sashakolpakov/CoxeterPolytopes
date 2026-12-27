# A distance bound for walls missed by the first edges

At a vertex \(p\) of a compact Coxeter chamber, release a nonempty
set \(J\) of directions and keep the other incident walls \(S\).
Write \(F\) for this face. An **omitted wall** here is a wall cutting
out a facet of \(F\) which neither contains \(p\) nor enters at the
other endpoint of any edge of \(F\) at \(p\). We bound its distance
in \(F\) using only the incident diagram at \(p\). In particular
the bound also applies when that wall enters along some edge
**outside** \(F\).

## Statement

Let the diagram at \(p\) be \(T\) or \(T+A_1\), and require
\(J\subseteq T\). Thus in the second case the extra singleton
belongs to \(S\). Put
\[
              a=\cos^2(\pi/5)=(3+\sqrt5)/8.
\]
The following constants work for every indicated \(J\).

| \(T\) | \(Q\) |
|---|---:|
| \(D_8\) | \(8a\) |
| \(D_9\) | \(17a/2\) |
| \(D_{10}\) | \(9a\) |
| \(B_8,B_9,E_8\) | \(10a\) |

For every omitted wall \(h\),
\[
                    \cosh^2 d(p,h\cap F)\ \ge\ Q.                 \tag{1}
\]
No other meeting label or disjoint distance is restricted. In
particular, we do not assume that \(F\) is Coxeter. This is a
proposed local comparison. It leaves open the choice of the
incident type and the exclusion of dimensions nine and ten.

## What the old diagram measures

Denote the incident walls by \(I\). Use unit normals, writing \(h\)
also for the outward normal to the new wall. Put
\[
 C_R=G_R^{-1},\qquad
 \beta_i=-n_i\cdot h,\qquad q_R=\beta_R^\top C_R\beta_R,\qquad
 q=q_I,\quad b=q_S.
\]
Use zero for the empty quadratic. The coefficients are nonnegative,
and every positive \(\beta_i\) is \(1/2\), \(1/\sqrt2\) or at least
\(\sqrt a\). This includes disjoint walls. Write \(C=C_I\), let
\(\omega_i\) be the duals to the old normals, and put
\[
            h=A p-V,\qquad V=\sum_i\beta_i\omega_i,\qquad
            A=-p\cdot h>0,\qquad A^2=q-1.
\]

The Gram on \(S+h\) is positive definite, so \(b<1\). For every
\(i\in J\) the Gram on \(I-i+h\) is **not** positive definite.
Otherwise projecting an interior point off those normals gives
a point of all those walls. Indeed the projection adds a
nonnegative combination of the normals by inverse positivity,
so every other original wall inequality stays strict. The point
after normalization would be the endpoint acquiring \(h\).
A singular positive semidefinite Gram is impossible as well.
A nonzero nonnegative null combination, obtained by taking
absolute values of kernel coefficients, would give a feasible
ideal ray. Its product with an interior point is negative and
all unused wall products are nonpositive. Thus
\[
                   q_{I-i}>1\qquad(i\in J).                    \tag{2}
\]
These projection facts also show that every wall meeting \(F\)
without containing it gives a facet there.

Project \(h\) off \(S\). The result
\(h'=h+\sum_{i\in S}(C_S\beta_S)_i n_i=A p-V'\)
has square \(1-b\). The perpendicular foot from \(p\) is the
normalization of \(p+A h'/(1-b)\). Its products with \(S,h\)
vanish and every other wall inequality holds by acuteness.
It is future timelike. Thus
\[
   Q_h=\cosh^2 d(p,h\cap F)
       =1+\frac{q-1}{1-b}\ \ge\ q,\qquad
   \frac{\|V'\|^2}{A^2}=\frac{Q_h}{Q_h-1}.                     \tag{3}
\]
All lower estimates below are on \(Q_h\).

## Two elementary diagram facts

An induced cycle with all bonds simple is impossible, since
the sum of its normals is a feasible ideal vector. Also, in a
compact chamber a tree with only labels three and four has
positive definite Gram. For only simple bonds use the
[path and fork calculation](README.md#why-the-remaining-chamber-is-flag).
Two double bonds give an induced path with a double at each
end, choosing two consecutive doubles. Its Gram has a positive
kernel vector with entries one at the endpoints and \(\sqrt2\)
on the interior. One double and a branch give the path from
the double to a nearest branch, with two further leaves at
that branch. Give the path value two, except for the outer
end of the double which has value \(\sqrt2\), and give the two
leaves value one. Again the Gram has a positive kernel vector.
Finally a path split by a single double into simple paths of
orders \(k,l\) has positive definite Gram precisely when
\(2kl/((k+1)(l+1))<1\), by the end inverse diagonals.
Otherwise it contains the equality case \(k=2,l=3\) up to
reversal. The corresponding positive kernel follows by
solving down the two simple paths. This proves the tree fact.
In particular, **if a deletion in (2) leaves a forest, at least
one contact still present at \(h\) is \(\ge\sqrt a\)**, since
the old diagram has no label above four. The same conclusion
holds for a forest on all \(I+h\), as \(q>1\).

The following inverse entries refer to \(T\). Number the stem of
\(D_r\) from its long end by \(1,\dots,r-2\), and that of \(B_r\)
by \(1,\dots,r-1\), with the double bond at the other end. For
stem nodes \(C_{ij}=2\min(i,j)\). For either short leaf of
\(D_r\) the diagonal is \(r/2\), the entry at stem \(i\) is
\(i\), and the entry between the two leaves is \((r-2)/2\).
For the last node of \(B_r\) the diagonal is \(r\) and the
entry at stem \(i\) is \(\sqrt2\,i\). These formulas follow by
multiplying by the unit Gram, with off-diagonal entries
\(-1/2\) on simple and \(-1/\sqrt2\) on double bonds.

For \(E_8\) the three arms have lengths \(4,2,1\). The central
inverse diagonal is \(60\) by the fork complement. At position
\(k\) from the centre on an arm of length \(l\), set
\(v_k=1-k/(l+1)\). The diagonal is
\(2k v_k+60v_k^2\), the entry at the centre \(60v_k\),
and entries on distinct arms are \(60v_i v_j\).
On the same arm add \(2\min(i,j)v_{\max(i,j)}\) to
\(60v_i v_j\). This is block inversion of the three simple
paths. The three least diagonals are \(4,8,12\), and every
off-diagonal entry is at least four.

## Proof by number of contacts in \(T\)

Count only positive entries of \(\beta\) on \(T\). In \(T+A_1\)
write \(\gamma\) for the contact on the singleton, and use
\(\gamma=0\) if absent. It contributes \(\gamma^2\) both to
\(q\) and to \(b\). For rational comparisons below,
\[
            .654<a<.655,\qquad .809<\sqrt a,\qquad
            1.414<\sqrt2.
\]
All decimal endpoints here are rationals. There must be a
contact in \(T\), since otherwise \(q=b\).

### At least three

Use any three contacts and discard all other nonnegative
terms. With coefficients \(1/2\) the contribution is one
quarter of the sum of the corresponding three-by-three
inverse entries.

* Three stem nodes cost at least \(28/4=7\). In \(B_r\) two
  stem nodes and the last node cost at least
  \((6+r+4+6\sqrt2)/4\), smallest at \(1,2,r\).
  Even for \(r=8\) this exceeds \(6.62>10a\). For \(r=9\)
  it exceeds \(6.87\).
* In \(D_r\), two stem nodes and one short leaf cost at least
  \((16+r/2)/4\). One stem node and both leaves cost at least
  \((4+2r)/4\). These minima use the first available stem nodes.
  There is a contact on \(T\) greater than \(1/2\), for otherwise
  two nearest touched nodes and their path with \(h\) give an
  induced simple cycle. Include such a contact in the chosen
  three. Raising its coefficient from \(1/2\) to at least
  \(1/\sqrt2\) adds at least
  \(2/4+2(1/\sqrt2-1/2)>.914\), using a diagonal at least
  two and two off-diagonal entries at least one. The resulting
  bounds exceed \(8a,17a/2,9a\) in ranks eight, nine and ten.
* In \(E_8\) the three diagonal terms alone cost at least
  \(24/4\) and the off-diagonal terms add at least six.

### Exactly two

Call the two indices \(i,j\). The least value of
\(C_{ii}+2C_{ij}+C_{jj}\) is
\[
       P_D=4+r/2,\qquad P_B=10,\qquad P_E=20
\]
in the respective types. For two stem nodes the minimum is
ten. For stem and leaf in \(D_r\) it is \(4+r/2\), for the
two leaves \(2r-2\), and for stem and last node in \(B_r\)
it is \(2+2\sqrt2+r\). In \(E_8\) take the tips of the two
longer arms. Write \(P\) for the applicable minimum.

* If \(\gamma\ge\sqrt a\), then \(b\ge a\) and
  \(q\ge a+P/4\). Hence \(Q_h\ge P/(4(1-a))\ge Pa\)
  by \(4a(1-a)\le1\).
* Now take \(\gamma<\sqrt a\). If both indices are in \(J\),
  delete them one at a time. In each case the remaining graph
  is a forest, so the other contact is at least \(\sqrt a\).
  This gives \(q\ge Pa\).
* If exactly one is in \(J\), delete it. The same forest
  argument forces the retained contact to be at least
  \(\sqrt a\). Thus \(b\ge a\) and
  \(q\ge2a+4/4+\sqrt a>3.117\) using the two least diagonals
  and an off-diagonal at least one. Formula (3) gives
  \(Q_h>7\).
* If both are retained, they belong to different components
  of \(S\), since \(S+h\) is spherical and contains no cycle.
  Some \(k\in J\) separates them on the old path. Deleting
  \(k\) leaves a forest, so one of the two contacts is at
  least \(\sqrt a\). Thus \(b\ge a+1/4\) and
  \(q>3.117\) as above. This also covers the path across
  the double bond of \(B_r\).

### Exactly one

Let \(i\) be the unique touched node of \(T\).
If \(i\in J\), deletion leaves \(q_{I-i}=\gamma^2\le b<1\),
contrary to (2). Thus \(i\in S\). The full graph with \(h\)
is a forest, so at least one of \(\beta_i,\gamma\) is
\(\ge\sqrt a\).

The first stem node in \(B_r,D_r\) is impossible. If any stem
node is released, delete the first such node. The component
containing \(h\) then consists of \(h\), the preceding stem
and possibly the singleton. This was already spherical in
\(S+h\), contradicting (2). If no stem node is released,
at least the first four are retained. A contact
\(\beta_i\ge\sqrt a\) would cost \(8a/5>1\) there. With
\(\gamma\ge\sqrt a\) the cost is at least \(a+2/5>1\).

It remains that \(C_{ii}\ge4\).

* With \(\gamma>0\), \(b\ge a+1/4\) and \(q\ge1+a\).
  Thus \(Q_h\ge1+a/(3/4-a)>7\).
* With \(\gamma=0\), we have \(\beta_i\ge\sqrt a\).
  If \(\beta_i^2\ge3/4\), then \(b\ge3/4,\ q\ge3\)
  and \(Q_h\ge9\). Otherwise \(\beta_i^2=a\). For
  \(C_{ii}\ge9/2\), (3) gives
  \(Q_h\ge (7/2)a/(1-a)>10a\).
* Suppose \(C_{ii}=4,\ \gamma=0,\ \beta_i^2=a\).
  The node is stem two in \(B_r,D_r\), a short leaf in
  \(D_8\), or the long tip in \(E_8\). It cannot be isolated
  in \(S\). For a leaf, deleting its sole neighbour would
  leave the finite pair with \(h\), contrary to (2).
  For stem two, deletion of node three would leave the path
  \(h,2,1\) with labels five and three, spherical since
  \(a+1/4<1\). Again this contradicts (2).
  Thus a retained neighbour gives \(b\ge4a/3\) by the
  two-node inverse and \(Q_h\ge1+(4a-1)/(1-4a/3)>10a\).

This proves (1) in all the stated cases.

### A higher price if any retained wall is touched

For the same table, if \(b>0\), then
\[
                           Q_h\ge 4Q/3 .                        \tag{R}
\]
Here \(b\ge1/4\), so \(q\ge Q+1/4\) suffices. In particular
this covers three or more contacts on \(T\). The only small
three-contact estimate requiring improvement is the one in
\(B_r\) with the last node. At least two stem nodes are
touched. Two consecutive touched stem nodes, in their order
along the path, cannot both have simple contacts, by the
cycle test. Include a heavier contact in the chosen triple.
The same increase of at least \(.914\) as for \(D_r\) suffices.

For two contacts put \(P_0=Q/a\), so \(P_0\le10\).

* With \(\gamma\ge\sqrt a\), the two native terms together
  with their cross term cost at least \(P_0/4+.7\). If either
  is heavier than simple the gain is at least
  \(2/4+(1/\sqrt2-1/2)>.7\). Otherwise the path must
  traverse the double bond in \(B_r\). The cost is then
  at least \((2+r+2\sqrt2)/4>10/4+.7\). Thus
  \(Q_h\ge(P_0/4+.7)/(1-a)\ge4Q/3\), using
  \(P_0/4+.7\ge .32P_0\) and \(4a(1-a)/3<.32\).
* With \(\gamma<\sqrt a\) and both contacts released,
  \(q\ge Q+\gamma^2\), and \(b>0\) means \(\gamma^2\ge1/4\).
* Otherwise a retained contact on \(T\) has size at least
  \(\sqrt a\), by the preceding forest arguments. In \(D_r\)
  the least two-contact estimate is
  \(q\ge2a+r/8+\sqrt a\), attained in the estimate by placing
  the larger weight at node one and the smaller one at a short
  leaf. Two stem nodes cost at least \(2a+1+2\sqrt a\),
  and the two leaves cost still more. With \(b\ge a\),
  \[
      Q_h\ge1+(2a+r/8+\sqrt a-1)/(1-a)\ge4Q/3.
  \]
  Indeed equality in the last comparison holds at \(r=10\)
  by \(\sqrt a=2a-1/2,\ a^2=3a/4-1/16\), and the left side
  has smaller slope in \(r\). In \(B_r\) use
  \(q\ge2a+1+2\sqrt a\), since a pair containing the last
  node costs at least \(2a+r/4+\sqrt{2a}\). The same weaker
  bound holds in \(E_8\), and it gives \(Q_h>9\).

With just one contact \(i\) in \(T\), recall \(C_{ii}\ge4\).
If \(\gamma>0\), the bound \(b\ge a+1/4\) gives \(Q_h>9\)
as soon as \(q\ge9/8+a\). The only remaining possibility is
\(C_{ii}=4,\ \beta_i=1/2,\ \gamma=\sqrt a\). If \(i\) were
isolated in \(S\), delete its neighbour for a leaf or node
three for stem two. The component containing \(h\) would be
\(H_3\) or \(H_4\) respectively, contradicting (2).
Hence \(b\ge a+1/3\), which gives \(Q_h>9\).
If \(\gamma=0\), the previous estimates give \(Q_h\ge9\)
except possibly when \(\beta_i^2=a\) and \(C_{ii}<6\).
Such \(i\) is a leaf or stem two and, as before, cannot be
isolated in \(S\). The bound \(b\ge4a/3\) again gives
\(Q_h>9\), finishing (R).

## A uniform version for arbitrary incident diagrams

For **every** compact Coxeter chamber, vertex and nonempty
selection \(J\), a facet omitted at that vertex satisfies
\[
                               Q_h>3/2.
\]
Suppose otherwise. Put \(g=q-1\). By (2), (3) and block inversion,
\[
    0<g\le(1-b)/2,\qquad
    (C\beta)_i^2/C_{ii}=q-q_{I-i}<g\quad(i\in J).                 \tag{U}
\]
In particular any contact of size at least \(1/\sqrt2\) is
retained, since its drop is at least \(C_{ii}\beta_i^2\).

### One contact per component

If two contacts belong to the same old component, consider
the path between a nearest such pair. Its interior has no
contact. The contribution from the path alone is a lower
bound on \(q\) by inverse positivity and the Schur complement.
On a simple path of order \(l\) both contacts cannot be simple,
by the induced cycle. With one at least \(1/\sqrt2\), the
two end inverse diagonals \(2l/(l+1)\) and off-diagonal
\(2/(l+1)\) give \(q\ge(3l/2+\sqrt2)/(l+1)>11/8\).
But the larger contact is retained, so \(b\ge1/2\) and
\(q\le5/4\).

On a path with a heavier bond the two contacts of size at
least \(1/2\) already cost more than \(3/2\). Indeed the
spherical path types with such a bond are \(B_l,F_4,H_3,H_4\)
and the dihedrals. For \(B_l\) the cost is at least
\((2+l+2\sqrt2)/4\), including \(B_2\). For a dihedral of
label at least four use the same bound as at four, since
increasing a bond increases the inverse entries. In \(F_4\)
both end diagonals are four. In \(H_3,H_4\) the end diagonals
are above three by the path determinants below. This proves
the claim.

### The possible costs in one component

Write \(c_T=C_{ii}\beta_i^2\) at the one contact of a touched
component \(T\). Then \(q=\sum c_T\), each \(c_T\ge1/4\),
and if \(i\in J\), (U) gives \(c_T<g\). If \(c_T\ne1/4\)
then \(c_T\ge1/3\), since any neighbour gives inverse diagonal
at least \(4/3\). An inverse diagonal below two occurs only
at an end of a simple path, including the singleton. In fact
two neighbours give at least two by eliminating them. From
an end, start at the first branch with two further neighbours
or at the nearer node of the first bond of label at least four.
Either gives at least two there in the remaining subtree.
Propagate the bound back along the simple path by
\(d\mapsto1/(1-d/4)\), which stays at least two by sphericity.

The graph of \(h\) and the touched components is a tree,
so it has a label at least five, allowing a disjoint contact.
If all contacts are below \(\sqrt a\), a touched component
itself has such a label. By the spherical list it is
\(I_2(m)\) with \(m\ge5\), \(H_3\) or \(H_4\).
The successive leading determinants on the path with a
five first and all further bonds simple are
\[
            1,\quad 1-a,\quad 3/4-a,\quad 1/2-3a/4 .
\]
The inverse diagonal is the product of the determinants
of the paths remaining on deletion, divided by the full
determinant. Thus at contact \(1/2\) the costs at most \(5/4\)
in these components are precisely

* \(1/(4(1-a))\in(.72,.73)\) on \(I_2(5)\),
* \(1\) on \(I_2(6)\),
* \((1-a)/(4(3/4-a))\in(.90,.91)\) at the end of \(H_3\)
  opposite the five.

The middle possibility gives the forbidden affine path
with bonds six and three. For \(m\ge7\) the cost is at least
\(1/(4\sin^2(\pi/7))>5/4\), using
\(\sin(\pi/7)<\sin(.45)<.44\) by the alternating series.
At a contact \(1/\sqrt2\) all these costs double.

### Finishing the uniform bound

If just one component is touched, its positive contact is
retained by (2). With a contact at least \(\sqrt a\),
\(C_{ii}\le(1+(1-a)/2)/a<2\), so the component is a
simple path touched at an end. The first released node
on this path exists since \(b<q\). Deleting it leaves
the component containing \(h\) spherical in \(S+h\), in
contradiction to (2). With a smaller contact the old
component must contain the label at least five. A dihedral
is impossible since deleting the other node leaves a
spherical pair, and some node of the dihedral must be
released. For \(H_3,H_4\) an attachment \(1/\sqrt2\)
costs more than \(3/2\). With the simple attachment the
one small cost is below one and the others exceed \(3/2\)
by the same determinants.

Suppose there are at least two touched components and a
contact at least \(\sqrt a\). Then \(b\ge a\) gives
\(g<1/4\), so all positive contacts are retained by (U).
Now \(b\ge a+1/4\), \(q<1.048\). There are exactly two
contacts, of sizes \(\sqrt a,1/2\), since increasing either
or adding a third would give \(b\ge1\). The first component
is a singleton by the \(4/3\) neighbour bound. The second
cost lies in \((1-a,1.048-a)\), forcing the end of \(A_3\)
by the simple path costs \(l/(2(l+1))\). Some node of that
path must be released, but deleting any node leaves a total
cost at most \(a+1/3<1\).

Finally suppose there are at least two contacts, all below
\(\sqrt a\). Fix a touched component \(T\) containing a bond
of label at least five. Its cost is at most \(5/4\), since
the others cost at least \(1/4\). The two possibilities
above have \(c_T>.72\), so its contact is retained by
(U), and \(q\le11/8\). There are at most three contacts.

* With two, the other contact is retained, since deleting
  it leaves cost \(c_T<1\). Hence \(b\ge1/2\) and \(q\le5/4\).
  Every node of \(T\) is retained. Indeed deleting any of them
  leaves a contribution at most \(1/3\) from \(T\) and less
  than \(5/4-.72\) from the other component. Thus
  \(b\ge c_T+1/4\), ruling out \(H_3\) and forcing
  \(q<1.015\). But \(q>1\) requires the other cost to
  exceed \(1-.73>1/4\), hence to be at least \(1/3\).
* With three, \(H_3\) already gives \(q>.90+1/2>11/8\).
  If either other contact is retained then \(b\ge1/2\)
  and \(g\le1/4\), so all three are retained. This gives
  \(q\le1+1/8\), contrary to \(q>.72+1/2\).
  Otherwise deleting each of those contacts in turn shows
  that the other cost exceeds \(1-.73\), hence both cost
  at least \(1/3\). This contradicts \(q\le11/8\).

This proves the general estimate, including unbounded labels.

## A linear test with the original centre

Let \(z\) be an interior vector, \(H_v=-z\cdot v\) and
\(Z_F\) its [projection height on \(F\)](compact_all_vertices.md).
Put \(R_v=\operatorname{arcosh}(H_v/Z_F)\) for \(v\) in \(F\).
If \(w\) is **any** vertex of an omitted facet, then
\[
   \operatorname{arcosh}\sqrt Q\ \le d(p,w)\le R_p+R_w.
\]
The second inequality uses the common projected centre.
Consequently, for every \(u,v>0\),
\[
  (u+v) H_p^2+(1/u+1/v)H_w^2
                  \ge (2\sqrt Q+u+1/u) Z_F^2.                  \tag{4}
\]
Indeed expand \(\cosh(R_p+R_w)\) and use Young's inequality
with \(u\) on the product of the square roots of
\(H_p^2-Z_F^2,H_w^2-Z_F^2\), and \(v\) on \(H_p H_w\).
On a polygon with at least five sides the corner two steps
ahead is on an omitted side. This gives (4) in each orientation
at qualifying corners. Summing only over a subset of corners
does not in general preserve the height marginal under translation.

If \(p\) is farthest on \(F\), put \(x=p-z/H_p\). Write \(x_J\)
for its orthogonal projection onto the span of the released
unit duals \(U_i=\omega_i/\sqrt{C_{ii}}\). Then
\[
     \|x_J\|^2=1-Z_F^2/H_p^2=\tanh^2 R_p,\qquad
     \|x_J\|^2\ \ge\
             \frac{\sqrt Q-1}{\sqrt Q+1}                         \tag{5}
\]
whenever any omitted facet exists. In fact \(2R_p\ge R_p+R_w\).
The same result follows from (4) with \(u=v=1\)
after inserting \(H_w^2\le H_p^2\). Thus if the conditional
energy is **strictly** below the last price, every facet of
\(F\) is either incident to \(p\) or acquired on a released edge.
For \(Q=3/2\) this also holds at equality by strictness of
the uniform bound.

For the table there is an extra test at an **ambient** maximum.
Assume \(0<-z\cdot h/H_p\le\lambda\) for all original unit
walls. The [proposed wall comparison](compact_marked_wall.md)
gives \(\lambda=11/20\) in dimensions nine and ten.
If \(b=0\), then \(V=V'\) belongs to the released subspace.
Thus \(A-x_J\cdot V\le\lambda\), giving
\(\|x_J\|\ge(\sqrt{q-1}-\lambda)/\sqrt q\), increasing
as a function of \(q\). If \(b>0\), apply (R) in (5).
Together they give the strengthened necessary condition
\[
 \|x_J\|\ge
 \min\left\{\frac{\sqrt{Q-1}-\lambda}{\sqrt Q},
            \sqrt{\frac{\sqrt{4Q/3}-1}{\sqrt{4Q/3}+1}}\right\}.
\]
This uses the separate wall comparison only in this paragraph.

## When the whole face is a product

Under this energy cap the same conclusion holds in **every
subface through \(p\)**. The projected energy can only decrease
on a smaller tangent space, the same \(p\) is still farthest,
and the constant \(Q\) still applies. Consequently \(F\) is
combinatorially the product of the
[group simplices](compact_angular_groups.md) at \(p\).

Indeed take any partial selection \(C\subseteq J\) of directions
with distinct arriving walls \(h_i\), and consider the face
releasing just \(C\). All its facets are the old and arriving
ones. In the subface retaining the extra old wall \(j\in C\),
the wall \(h_j\) is absent. Otherwise it would be an omitted
facet there, since the remaining directions acquire different
walls. The zero-dimensional case just says \(h_j\) misses \(p\).
By induction on \(|C|\), replace all directions except \(i\)
and take the edge releasing \(i\). It cannot recover an old
wall \(j\ne i\), since \(h_j\) is still present. Hence it must
acquire \(h_i\). This supplies every partial replacement.
Changing one omission in a group gives all the edges at the
constructed vertices, so they exhaust the connected graph
of \(F\), as in the [product proof](compact_angular_product.md).

### A price without selecting a farthest vertex

At an arbitrary vertex of a nonproduct face take any minimal
failed selection \(C\) as in the
[last-edge argument](compact_angular_poles.md). For each \(i\in C\)
the replacement of \(C-i\) exists. The subface retaining \(i\)
is a cube, since all its partial replacements exist. On the
edge now releasing \(i\) the last vertex \(r_i\) cannot lie
on \(h_i\) by failure of the full replacement. Nor can it
recover an old wall \(j\ne i\). The cube retaining \(j\)
has no \(h_j\) among its facets, whereas \(h_j\) is still
present on the edge. Thus \(r_i\) lies on an omitted wall
of the \(C\)-face \(D\), giving \(\cosh d(p,r_i)\ge\sqrt Q\).
Here \(Q=3/2\) always works, and use the table whenever
\(C\subseteq T\) in one of its stated types.

Put \(E_{p,D}=H_p^2-Z_D^2\). For \(0<\rho<1\),
\[
 \boxed{\quad
 (1-\rho)E_{p,D}+\rho E_{r_i,D}\ \ge\
   \frac{\sqrt{1+4\rho(1-\rho)(Q-1)}-1}{2}\ Z_D^2 .
 \quad}                                                       \tag{9}
\]
Use distances \(R_p,R_{r_i}\) from the common projected
centre on \(D\). Write \(s=2R_p,\ t=2R_{r_i}\). Then
\[
 \begin{split}
 ((1-\rho)\cosh s+\rho\cosh t)^2
   &-((1-\rho)\sinh s-\rho\sinh t)^2\\
   &=1+2\rho(1-\rho)(\cosh(s+t)-1)\\
   &\ge1+4\rho(1-\rho)(Q-1).
 \end{split}
\]
Drop the subtracted square and use
\(\cosh(2R_p)=1+2E_{p,D}/Z_D^2\) and likewise at \(r_i\).
This proves (9). A rational lower bound on its coefficient
gives a linear row. The same two energies occur in the
[speed bound](compact_angular_poles.md#charging-higher-dimensional-faces)
with \(\rho=u/(1+u)\). Take the larger demand for a fixed
observation before summing. For a containing face \(F\)
one may enlarge \(E_{p,D}\) to \(E_{p,F}\) and decrease
\(Z_D^2\) to \(Z_F^2\). Averaging over \(i\) uses the same
injection from sources to oriented edges in \(D\). Thus
the two tests share the target budget when the same
selection and the same \(\rho\) are used.

### Paying for the other walls at the last vertex

Let \(d=|C|\). In the \(C\)-face \(D\), the vertex \(r_i\)
also lies on the \(d-1\) arriving walls \(h_j\) for \(j\ne i\).
Project all these walls and the omitted wall off \(I-C\)
and normalize to unit normals. Their Gram \(G'\) is positive
definite, with nonpositive off-diagonal entries. The vector
\(s\) of their negative products with \(p\) has positive
entries. Inverting \(G'\) gives
\[
 \cosh^2 d(p,r_i)
   =1+s^\top (G')^{-1}s
   \ge Q+\sum_{j\in C-i}
               \frac{(-p\cdot h_j)^2}{1-q_{I-C}(h_j)} .
\]
In this formula \(q_{I-C}(h_j)\) uses the contact vector of
\(h_j\). The equality is projection onto the intersection
of the \(d\) walls in \(D\). The inequality keeps the unit
diagonal contribution of each wall and uses (3) on the
omitted one. The inverse dominates the identity entrywise.

By [uniqueness of a close wall](compact_angular_unique.md),
at most one \(j\) has \((-p\cdot h_j)^2\le1/4\).
Thus every \(r_i\) permits the price \(Q+(d-2)/4\), and at
least one permits \(Q+(d-1)/4\). At a maximum use the latter
in (5) for the failing selection. In the average of (9) put
\(\phi(q)=(\sqrt{1+4\rho(1-\rho)(q-1)}-1)/2\). The right
side coefficient may be increased to
\[
        \frac{(d-1)\phi(Q+(d-2)/4)+\phi(Q+(d-1)/4)}{d}.
\]
This is an average of valid prices on the same \(d\) targets.

## Testing a ray before all the walls are known

Use the [simultaneous-direction comparison](compact_walls/projections.md#moving-in-several-directions-with-some-walls-still-unknown).
Choose \(u=\sum_{i\in J}\alpha_i U_i\ne0\), \(\alpha_i\ge0\).
For a wall cutting \(F\) and missing \(p\) the slope is
\(V'\cdot u/A\). Thus the contribution of **all omitted walls**
to the maximum slope is at most
\[
                         \sqrt{Q/(Q-1)}\,\|u\|.                 \tag{6}
\]
Take the maximum \(L\) of this and the bounds for the walls
acquired on \(J\). One may leave out (6) if (5) excludes all
omitted facets. To check the other walls, the ray from \(p\)
in direction \(-u\) lies in the old half-spaces by duality.
It meets a first new wall before the ideal sphere by compactness.
This wall meets \(F\), so is among those bounded. Its slope is
greater than \(\|u\|\). Therefore \(L>\|u\|\) and \(Lp-u\),
after normalization, lies on the segment up to this first
intersection. This checks even those walls disjoint from \(F\).
For \(H_*=\max_{w\in F}H_w\) the resulting row is
\[
                    L H_p-(-z\cdot u)
                         \le H_*\sqrt{L^2-\|u\|^2}.              \tag{7}
\]
At a maximum take \(\|u\|=1,\ y=x\cdot u\). A first stopping
wall must have slope at least \((1+y^2)/(2y)\) by (7) at the
actual slope. Thus even when (5) does not exclude omitted
facets on all of \(F\), (6) excludes them as first walls on
each ray with \(y^2<(\sqrt Q-1)/(\sqrt Q+1)\). Also
\(A^2\le4y^2/(1-y^2)^2\) since the unprojected slope is at
most \(\sqrt{1+A^{-2}}\).

### An additional LP for any incident type

Here the incident diagram can be arbitrary. Let \(K\) be
the Gram of the released unit duals and
\(b_i^h=V'_h\cdot U_i/A_h\). The vector \(d^h=K^{-1}b^h\)
is nonnegative, since the projected normal adds nonnegative
multiples of retained normals. Its negative products with
the released old normals are therefore nonnegative, giving
the claimed coefficients of \(V'_h/A_h\) in the dual basis.
For two distinct new walls \(j,h\), acuteness after clearing
\(S\) gives \((d^j)^\top b^h\le1\). Indeed the projected
product equals the product of one original wall with the
projection of the other, hence is nonpositive.

Let \(t_i=\tanh L_i\) on a released edge. If \(h\) is omitted,
then \(0\le b_i^h\le t_i\). For the upper bound project the
actual closing wall off \(I-i\). This gives a positive multiple
of \(t_i p-U_i\) with nonpositive product against \(h\).
For any selection of known acquired walls \(j\), use all
their inequalities at once. A bound for the omitted slope is
\[
      \sum_j\lambda_j+\sum_i t_i
               \left(\alpha_i-\sum_j\lambda_j d_i^j\right)_+,
                      \qquad\lambda_j\ge0.                     \tag{8}
\]
This follows by multiplying the inequalities by \(\lambda_j\)
and bounding the residual with the box on \(b^h\). Minimizing
(8) is an LP after introducing a nonnegative variable for each
positive part. Any nonnegative multipliers certify a bound.
One may decrease \(d^j\) entrywise and increase \(t_i\) to
use directed rational bounds. Take the smaller of (8) and
(6) whenever the latter applies. For an acquired wall the
separate slope comparison is still needed. No optimality,
solver run or dimension exclusion is asserted here.

## A shorter proof of the last-edge inequalities

There is a useful duality in the Klein coordinates at \(p\).
For each wall \(j\) acquired on \(J\) put \(w_j=V'_j/A_j\)
and form the Euclidean polytope
\[
  L=\left\{v=\sum_{i\in J}c_i U_i:\ c_i\ge0,\
                         w_j\cdot v\le1\ \text{for all such }j\right\}.
\]
The coordinate inequalities are exactly those of the old walls
on the slice \(p-v\), and the remaining ones are those of the
acquired walls. The set is bounded, since each \(i\) has a
wall with slope \(1/t_i\) on \(U_i\) and all slopes are
nonnegative. By the same projected acuteness as in (8), **each
omitted wall has \(w_h=V'_h/A_h\in L\)**. Formula (3) says
that \(\|w_h\|>1\).

For an immediate bound on any such \(h\), write \(w_h=\sum d_i U_i\)
with \(d\ge0\). Define
\[
 B=\max_{c\ge0,\ c\ne0}\frac{(c^\top t)^2}{c^\top Kc}.
\]
Since \(Kd=b^h\le t\), we have
\[
      \|w_h\|^2=d^\top Kd\le d^\top t\le\sqrt B\,\|w_h\|.
\]
Every point \(r\in h\cap F\) therefore satisfies
\[
  \tanh^2 d(p,r)\ \ge\ \tanh^2 d(p,h\cap F)
     =\|w_h\|^{-2}\ \ge\ 1/B .                                  \tag{10}
\]
For example \(B\le |J|\) by \(K_{ij}\ge0,\ K_{ii}=1\).
If \(|J|\ge2\), this gives \(Q_h\ge |J|/(|J|-1)\)
independently of type. The same forest upper bounds on \(B\)
apply as in the [product test](compact_angular_product.md).
Taking \(J=C,\ r=r_i\) proves the
[last-edge estimate](compact_angular_poles.md) directly.

To retain the stronger denominator there, put
\(R=\max_{v\in L}\|v\|\). If \(C\) is a minimal failure,
we have just found an omitted wall, so \(R>1\). On each
coordinate boundary \(c_i=0\) the actual face retaining \(i\)
is a cube. Every facet of this cube is given by an old or
acquired wall. Its image in the Klein slice is a Euclidean
polytope contained in the open ball, hence equals the
intersection of these facet half-spaces in its affine span.
Consequently every point of \(L\) on this boundary has norm
strictly below one. Take a vertex of \(L\) maximizing the
norm. All its coordinates are positive, so the \(|C|\)
acquired walls must all be tight and independent there.
In particular their equations \(w_j\cdot d^*=1\) have a
unique solution, with \(R=\|d^*\|\). In (10) we may therefore
use \(\|d^*\|^{-2}\) as a lower bound as well. Both arguments
use the last vertex itself and require no directional
monotonicity along the last edge.

For arbitrary \(J\), if \(R\le1\) no omitted wall exists.
The whole face then has just the facets defining \(L\), and
compactness forces \(R<1\). If \(R>1\), take any maximizer
\(v\). Then \(v/R^2\) is an actual Klein displacement.
It satisfies the old and acquired inequalities by scaling,
and \(w_h\cdot v/R^2\le1\) for every omitted wall by Cauchy.
As above these are all the facets of \(F\), so every original
wall inequality holds. More generally scale any \(v\in L\) by
\(1/\max(1,R\|v\|)\). At a maximum of the height on \(F\),
the first choice gives \(x\cdot v\ge R^2-R\sqrt{R^2-1}\).
