# A diameter with one \(D_9\) end and one \(E_8+A_1\) end

For the [selected diameter pair](compact_diameter_pair.md), suppose
the link at \(p\) is \(D_9\) and that at \(q\) is \(E_8+A_1\).
Then
\[
                       \cosh^2\Delta>375/2 .
\]
The proof uses the two complete sets of incident walls and the
previously derived endpoint estimates. It allows every facet count
and is conditional on the geometric inputs and independent review.

## The two diagrams and the common heights

Use \(D_9\) numbering from one, with hub 7 and leaves 8 and 9.
Use \(E_8\) numbering from zero, with hub 0 and arms
\((1,2,3,4),(5,6),(7)\). Write \(S\) for the common physical walls,
\(I\) for the missing nodes of \(D_9\) and \(J\) for the missing
nodes of \(E_8\), relative to \(S\). The singleton at \(q\) is absent
at \(p\) by its strictly positive height. Thus \(|I|=|J|+1\).
The two induced diagrams on \(S\) are isomorphic. Write \(C,G\)
for the inverse unit Gram matrices of \(D_9,E_8\), respectively.
The [stem entries](compact_high_second_hub.md#notation-and-two-bounds)
are \(C_{il}=2\min(i,l)\) on \(1,\ldots,7\), \(C_{ij}=i\) for
stem \(i\) and leaf \(j\), with diagonal \(4.5\) and off-diagonal
\(3.5\) on the leaves. We use the [arm formula for \(G\)](compact_e7_side_packing.md#a-gap-for-every-other-exterior-wall).

Set \(d=\cosh\Delta\), \(H=q/d-p\), and \(h_i=-q\cdot n_i\) for
the nine original normals at \(p\). Then \(h_i=0\) precisely on
\(S\), and
\[
                  d^2=1+Q(h),\qquad Q(h)=h^\top C h .
\]
Suppose \(d^2\le187.5\), so \(Q(h)\le186.5\).
Every lower bound on \(Q\) below uses just the listed coordinates,
since all omitted terms are nonnegative. Put
\[
                         b=2.414,\qquad l=1.27.
\]

1. Every node of \(I\) has height greater than \(l\), except
   possibly the opposite singleton wall at \(q\). Call these
   nonexceptional nodes active. As in the
   [two exceptional diagrams](compact_e8_overlap.md#heights-from-the-other-end),
   an active wall must have a contact of magnitude at least
   \(1/\sqrt2\) with a node \(j\in J\). Call such a contact heavy.
   Conversely **every** \(j\in J\) must have a heavy contact with
   some \(i\in I\). Indeed its wall together with the \(D_9\) at
   \(p\) has indefinite Gram, since the wall misses \(p\) and
   \(D_9\) spans the entire tangent space there. The
   [simply laced affine obstruction](compact_hub_circuit.md#the-actual-closer-at-the-fork)
   applies. Contacts with shared nodes are at most simple.
2. A node of \(I\) adjacent to \(S\) is called a boundary node.
   It is active and \(h_i>b\). More precisely, if the shared neighbor
   is \(s\) in the numbering at \(q\), and \(j\) supplies a heavy
   contact, then
   \[
       h_i^2\ge L(s,j):=G_{ss}/4+G_{jj}/2+G_{sj}/\sqrt2-1 .       \tag{1}
   \]
   This follows by resolving the normal at \(q\). With no shared
   neighbor one still has \(h_i^2\ge G_{jj}/2-1\). With two shared
   neighbors \(h_i^2>17\), since the three diagonal contributions
   total at least 7, and the three cross terms at least
   \((4+6)/\sqrt2+8/2\). Indeed among the three pair entries in
   any triple the smallest is at least 4, the next at least 6,
   and the largest at least 8 since at least one pair avoids node 4.
3. If \(|J|\ge3\) some heavy contact uses \(G_{jj}\ge12\).
   Its active height has square at least 5, or greater than
   \(10.24\) for a boundary node by (1). If \(|J|\ge4\) some
   active height has square at least 7, since \(G_{jj}\ge16\)
   for some \(j\in J\).

Let \(H_i\) be the orthonormal coordinates in the
[stem frame](compact_high_second_hub.md#notation-and-two-bounds)
and \(X_i\) the inward edge projections. We need
\[
      H_1\le\sqrt{79/128}<.786,\qquad X_2=(H_1+H_2)/\sqrt2>.716 .
\]
The first is containment in the [pure first closer](compact_d9_opening_rows.md).
For the second the [initial edge comparisons](compact_tip_circuits.md#all-eighteen-first-edges-have-sinh-l800)
give \(\sqrt{64/79}-.42\sqrt{15/79}>.716\) in the pure case,
and the half-angle with \(\cosh L_2\ge\sqrt8(1/\sqrt2+1/2)\)
in the tilted cases. Hence \(I\) contains some \(i\le3\), since
otherwise \(H_1=H_2=H_3=H_4\) contradicts \(\|H\|<1\).
It also contains some \(i\ge5\). Otherwise \(H\) is supported
in the first four coordinates, giving \(X_7\le\sqrt{4/7}\)
and \(X_8,X_9\le2/3\), contrary to the
[fork dichotomy valid also for disjoint openings](compact_second_pair.md#the-long-attachment).

If \(S\) is empty then at least six stem heights exceed \(l\),
so \(Q\ge 2l^2\sum_{i=1}^6 i^2>186.5\). Henceforth \(S\ne\varnothing\).

## When the hub is missing

Suppose \(7\in I\). It has at most one shared neighbor, since
\(14\cdot17>186.5\).

If 6 is shared, both leaves are missing. Besides 7 there is an
earlier boundary node and at least one active leaf. Using index 1
for the earlier node gives
\[
                      Q>20b^2+16bl+4.5l^2>172 .
\]
Here \(|J|\ge3\). If an additional node is active it adds at least
\(2l^2+4bl>15\) from its diagonal and its product with 7.
Otherwise the height required by item 3 above increases this lower
bound by at least
\[
 \min\{4.5(5-l^2),\ 2(3.2^2-b^2)+4b(3.2-b)\}>15.
\]
The second term uses the product of the two boundary nodes.

Now suppose \(6\in I\) and let \(u,\ldots,7\) be the maximal
consecutive run of missing stem nodes ending at 7. If \(u\le2\)
at least five stem nodes are active. With a boundary node in
that run the lower bound is \(110l^2+2(b^2-l^2)\), with additional
positive cross terms of at least \(4l(b-l)\), exceeding 186.5.
For \(u=1\) there are at least six active stem nodes anyway.
For \(u=3\) there are four active stem nodes at indices at least
3, including the boundary node 3. Their contribution is at least
\(6(b+3l)^2>186.5\).

For \(u\ge4\), both \(u\) and some earlier node are boundary nodes.
If either leaf is shared, 7 is a boundary node and \(u,7\) alone
give at least \((6u+14)b^2>186.5\). Otherwise at least two nodes
among \(7,8,9\) are active. Using the lower entries for two leaves
and putting the earlier node at 1 gives
\[
              Q>(6+2u)b^2+16l^2+4(1+u)bl .
\]
This exceeds 186.5 for \(u\ge5\). At \(u=4\) another active node
among 5 and 6 adds at least \(10l^2+16bl\) by using its product
with 4.

## When the hub is shared but 5 or 6 is missing

Take the rightmost missing stem node \(v\ge5\) and the maximal
consecutive missing run \(u,\ldots,v\). If \(u=v\), its two
shared neighbors give \(h_v^2>17\), and an earlier boundary node
gives \(Q>10(17)+2b^2+4b\sqrt{17}>186.5\).
If \(u\ge3,\ u<v\), the two boundaries give
\((6u+2v)b^2\), sufficient except for \(u=3,\ v=5,6\).
In both exceptions the cost is at least \(28b^2\). Another active
node adds at least \(2l^2+8bl\), which suffices. At \(v=6\) one
of 4 and 5 must be active. Otherwise \(v=5\), 4 is the unique
exceptional node, \(I=\{3,4,5\}\) and \(S=A_2+D_4\).
At \(q\) the \(D_4\) must use 0 and its three neighbors, leaving
only \(3,4\) for the disjoint \(A_2\). Thus \(J=\{2,6\}\).
The heavy contact to 2 gives one boundary height squared at least
\(24/2+4/4+8/\sqrt2-1>17\), more than enough.

For \(u=2\) at least one interior node is active, giving
\(Q>22b^2+6l^2+20bl>186.5\). For \(u=1\) at least three interior
nodes are active. Putting them at \(1,2,3\) and the boundary at 5
gives
\[
                        Q>28l^2+24lb+10b^2 .
\]
Since \(|J|\ge4\), one height squared is at least 7. The gain is
at least \(\min\{2(7-l^2),10(7-b^2)\}\) from a diagonal alone,
bringing the sum above 186.5.

## When 5, 6 and 7 are shared

At least one leaf is missing. The missing stem nodes now lie in
\(\{1,2,3,4\}\). First suppose two of them, \(i<j\), are boundary
nodes. Together with a missing leaf they contribute at least
\((8i+4j+4.5)b^2\), sufficient for \(i\ge2\). If \(i=1\),
then 2 is shared. If both 3 and 4 are missing use those two
boundaries. Otherwise \(j\ge3\) has two shared neighbors, giving
at least \(6(17)+6.5b^2+10b\sqrt{17}>186.5\).

If there is just one stem boundary, the missing stem is either
an isolated node or an initial segment \(1,\ldots,u\). An isolated
node \(i=2,3\) has two shared neighbors. With two missing leaves
this costs at least \(4(17)+16b^2+8b\sqrt{17}>186.5\).
With one missing leaf, \(i=3\) leaves \(A_2+A_5\), absent from
the [single-node deletions](compact_e8_overlap.md#one-missing-wall)
of \(E_8\). At \(i=2\) the shared \(A_1+A_6\) requires deletion of
node 5 at \(q\). Thus \(h_i^2\ge14-1+1+4/\sqrt2>16\) and the
same holds at the missing leaf. Together with the two-neighbor
bound \(h_i^2>17\), this gives
\(Q>4(17)+4.5(16)+4\sqrt{17\cdot16}>186.5\).

For \(u=1\) we have \(H_2=\cdots=H_8\). With one missing leaf,
\(H_9=\pm H_8\). Thus
\(\|H\|^2\ge H_1^2+8(\sqrt2\cdot.716-H_1)^2>1\),
where the quadratic decreases up to .786. With two missing leaves,
\(H_2=(h_8+h_9)/(\sqrt2 d)>.249\).
Then \(\|H\|^2\ge(\sqrt2\cdot.716-H_2)^2+7H_2^2>1\)
by evaluation at .249 and monotonicity beyond it. Here \(H_1\ge
H_2\) and \(H_2<1/\sqrt7\).

With two missing leaves and \(u\ge3\), the two leaves and \(u\)
give \((16+6u)b^2>186.5\). At \(u=2\) they give \(28b^2\).
An active node 1 adds at least \(2l^2+8bl\). Otherwise some
boundary height exceeds 3.2 by \(|J|\ge3\), and its diagonal
and one cross term add at least
\(4(3.2^2-b^2)+4b(3.2-b)\). Either increment suffices.

There remains one missing leaf \(j\) and the initial segment
\(1,\ldots,u\) with \(u=2,3,4\). At \(u=4\) at least two
earlier nodes are active. Putting them at 1 and 2 gives
\[
                  Q>20.5b^2+10l^2+18bl>186.5 .
\]

## Two short shared paths

For \(u=2,3\) the common diagram is a path of length \(7-u\)
in edges. Its first node, in the order starting at \(u+1\), is a
shared neighbor of \(u\). Its penultimate node 7 is the shared
neighbor of \(j\). If their images at \(q\) are \(s,t\), use
lower bounds \(x,z\) on \(h_u^2,h_j^2\), initially from
\[
             x=\min_{k\in J} L(s,k),\qquad z=\min_{k\in J} L(t,k).
\]
The tables use (1) rounded
down. They cover both orientations of every possible path.
Indeed every path of four or five edges in \(E_8\) uses the hub,
and its ends are determined by the lengths used on two arms, or
by taking the entire long arm from the hub.

For \(u=3\) an earlier active node contributes at least what
node 1 would at height \(l\). Consequently
\[
             Q\ge 6x+4.5z+6\sqrt{xz}+2l^2+2l(2\sqrt x+\sqrt z).
\]

| Path at \(q\), from first to last | lower \(x\) | lower \(z\) |
|---|---:|---:|
| \(4\) to \(0\) | 5.82 | 18 |
| \(0\) to \(4\) | 18 | 8.24 |
| \(5\) to \(3\) | 12.65 | 12.65 |
| \(7\) to \(3\) | 9.24 | 12.65 |
| \(3\) to \(5\) or \(7\) | 8.24 | 24 |
| \(6\) to \(2\) | 5.82 | 18 |
| \(2\) to \(6\) | 12.65 | 13.65 |

Substitution in every row gives \(Q>186.5\).

For \(u=2\) use
\[
                       Q\ge 4x+4.5z+4\sqrt{xz}.                   \tag{2}
\]

| Path at \(q\), from first to last | lower \(x\) | lower \(z\) |
|---|---:|---:|
| \(4\) to \(5\) or \(7\) | 6.82 | 32 |
| \(5\) to \(4\) | 19.89 | 11.65 |
| \(7\) to \(4\) | 14.07 | 11.65 |
| \(3\) to \(6\) | 8.24 | 13.65 |
| \(6\) to \(3\) | 5.82 | 12.65 |

In the \(7\) to \(4\) row node 5 at \(q\) is missing.
If its heavy contact is at 1 add
\(2(13)+2\sqrt{13}(2\sqrt x+\sqrt z)\) to (2).
Otherwise (1) gives at least \(13+3+8/\sqrt2>21\) at one of
the boundaries. Both choices suffice. The first two rows suffice
directly.

In the last two rows \(J=\{4,7\}\).
For the heavy contact required by 7, a double bond would yield
an affine fork on its owner
and \(7,0,1,5\), unless the owner contacts one of \(0,1,5\).
For these two path orientations the only possible shared contacts
of \(1,2,j\) are respectively none, \(3\) or \(6\), and \(5\) or
\(2\). Thus in the direction \(3\) to \(6\) use the double-bond
lower bound alone at the leaf \(j\). With \(G_{75}=20\), even
that lower bound is \(7+28/4+20/\sqrt2>28\) at \(j\).
At node 2 the double-bond lower bound is \(7+12/4+12/\sqrt2>18\),
so (2) suffices in both cases. For an owner at 1 use
\(h_1^2\ge7\) and add
\(14+2\sqrt7(2\sqrt x+\sqrt z)\) to (2).

For the direction \(6\) to \(3\), the shared contacts avoid
\(0,1,5\), so the order-five lower bound applies at every owner.
At 2 this gives \(x\ge16(.809)^2+2+10(.809)-1>19\),
and at \(j\) already the double-bond value gives
\(z\ge7+24/4+18/\sqrt2>25\). Either change suffices in (2).
For an owner at 1 we get \(h_1^2>16(.809)^2-1>9.47\).
In this case \(h_2^2\ge6.85\) as well. In fact if 2 has a heavy
contact with 7 the preceding estimate applies. If its heavy contact
is with 4, a double bond would give an affine fork on its owner
and \(4,3,2,1,0,5,7\) in the other frame unless it also contacts
7. A positive contact with 7 adds at least \(16/4\) to (1).
Otherwise order at least five or a dotted contact gives
\(h_2^2\ge4(.809)^2+2+4(.809)-1>6.85\).
Substituting \(6.85,12.65\) into (2) and adding
\(2(9.47)+2\sqrt{9.47}(2\sqrt{6.85}+\sqrt{12.65})\)
again gives \(Q>186.5\).

This exhausts the shared paths, proving the claimed mixed bound.
The proof changes no registered model or accepted bound.
