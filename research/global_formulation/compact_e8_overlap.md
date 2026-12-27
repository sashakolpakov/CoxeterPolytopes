# Overlap of the two \(E_8\) diagrams at a diameter pair

Suppose both ends \(p,q\) of the [selected diameter](compact_diameter_pair.md)
of a compact Coxeter nine-polytope have type \(E_8+A_1\). Then
\[
                  \cosh^2\Delta>174+2\sqrt5 .
\]
Thus this pair contributes only observations with
\(D=\operatorname{sech}^2\Delta<1/(174+2\sqrt5)\). The conclusion
is conditional on the cited geometric inputs. It allows arbitrary
additional facets and does not exclude all positive values of \(D\).

## Heights from the other end

Let \(\mathcal A,\mathcal B\) be the sets of eight physical walls
at \(p,q\) in their respective \(E_8\) components, and let \(n,e\)
be their singleton normals. Write \(n',e'\) for the opposite
singleton normals. Use outward unit normals for all walls.
We number each \(E_8\) independently by the hub 0 and arms
\((1,2,3,4),(5,6),(7)\), in order from the hub. For their common
walls \(S=\mathcal A\cap\mathcal B\), identification as physical
walls gives an isomorphism of the two induced subdiagrams.
Put \(I=\mathcal A\setminus S,\ J=\mathcal B\setminus S\).

Use \(r=\operatorname{sech}\Delta\), \(H=rq-p\), \(F(T)=-rq\cdot T\)
and \(y=F(n)\). The [singleton comparison](compact_tip_lengths.md)
gives \(y\ge\tanh(K_p/2)>0\), where \(K_p\) is the length of
the edge retaining \(\mathcal A\). Also \(y\le.42\) by the
[marked height bound](compact_surviving_openings.md). Both assertions
hold with the ends exchanged. Thus \(n\) is absent from the walls
through \(q\), and \(e\) from those through \(p\). If \(S\) were the
full diagram, the two vertices would be the two ends of the same
edge. This would give \(y=\tanh\Delta>.42\) since
[\(\cosh\Delta\ge11\)](compact_angular_contact_balance.md#the-smaller-set-at-both-ends-of-a-diameter).
Consequently \(I,J\) are nonempty.

For \(i\in I\) let \(N_i\) denote its normal and put \(h_i=-q\cdot N_i\).
Let \(C\) be the inverse unit Gram of \(E_8\). Resolving \(q\)
against the full frame at \(p\) gives
\[
          \cosh^2\Delta=1+(-q\cdot n)^2+
                       \sum_{i,l\in I} C_{il}h_i h_l .                \tag{1}
\]
For each \(i\), write \(\beta_j=-N_i\cdot M_j\), where the \(M_j\)
are the normals in \(\mathcal B\). Resolving \(N_i\) at \(q\) gives
\[
           h_i^2=\beta^\top C\beta+(-N_i\cdot e)^2-1 .             \tag{2}
\]
The following two facts hold in both orientations.

* A wall outside the eight walls and the singleton at the other
  end, perpendicular to all eight, must be its opposite singleton.
  Indeed it lies in the Lorentz plane of the edge, on which just
  the two end walls can occur. Equivalently the
  [uniqueness calculation](compact_diameter_pair.md#heights-of-external-walls)
  permits only one exterior normal in that plane. Thus at most one
  \(N_i\) equals \(e'\). Call that wall exceptional.
* Every nonexceptional \(N_i\) has \(h_i\ge\sqrt\varphi>1.27\),
  where \(\varphi=(1+\sqrt5)/2\), and some \(\beta_j\ge1/\sqrt2\).
  These are the [exterior-wall estimates](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8).
  In particular an exterior wall touching \(E_8\) cannot extend it
  by simple bonds alone, since a nonspherical simply laced extension
  contains an affine subdiagram. Such a heavy contact must be with
  \(j\in J\), since every contact with \(S\) is zero or simple.

Call \(i\) a boundary node if it is in \(I\) and adjacent to \(S\).
It is nonexceptional since \(e'\) is perpendicular to \(S\). It has
a simple contact with some shared node \(s\) and a heavy one with
some \(j\in J\), using the numbering at \(q\) for \(s,j\). Hence
\[
         h_i^2\ \ge\
         C_{ss}/4+C_{jj}/2+C_{sj}/\sqrt2-1\ \ge\ 3+2\sqrt2.       \tag{3}
\]
For the last comparison use \(C_{sj}\ge4\) and the two smallest
diagonals \(4,8\). We use the
[inverse entries and arm formula](compact_e7_side_packing.md#a-gap-for-every-other-exterior-wall)
throughout. The diagonal in order is \((60,40,24,12,4,28,8,16)\).

## Two or more missing walls

In this case the right side of (1) exceeds 180. If \(S\) is empty,
at least seven nonexceptional heights occur and all \(C_{il}\ge4\),
which suffices. Otherwise the tree has a boundary node.

If there are two boundary nodes, every pair except \(\{4,6\}\)
and \(\{4,3\}\) satisfies \(C_{ii}+C_{ll}+2C_{il}\ge32\).
Indeed away from 4 the off-diagonals are at least eight, and row
4 is \((12,10,8,6,4,8,4,6)\). Thus (3) suffices for every such
pair. The pair \(\{4,3\}\) is impossible since 4 needs 3 in \(S\).
For the remaining pair \(\{4,6\}\), these two leaves alone form
\(I\), since any other component of the complement would supply
another boundary node. The shared graph is \(D_6\), with arms
\((3,1,1)\) in lengths. In either \(E_8\) its trivalent node is
necessarily 0 and the arm of length three is on the long arm.
Hence \(J=\{4,6\}\), the neighbor 3 of 4 is fixed, and the
neighbor 5 of 6 maps to 5 or 7.

Formula (3) gives \(h_4^2\ge1+3+6/\sqrt2>8\) and
\(h_6^2\ge1+4+6/\sqrt2>9\). The remote 6 is itself a boundary
node. In the other orientation it must have a heavy contact with
4 or 6 at \(p\). In the first case (3) improves to
\(h_4^2\ge3+3+8/\sqrt2>11\). In the second it gives
\(h_6^2\ge3+4+10/\sqrt2>14\). In either case
\(4h_4^2+8h_6^2+8h_4h_6>180\).

Suppose there is just one boundary node \(i\). It cannot be a leaf
since \(|I|>1\). Deleting \(i\) leaves components each wholly in
\(S\) or wholly in \(I\). For \(i=0,1\), the term \(C_{ii}h_i^2\)
alone suffices.

* For \(i=2,5\) and \(|I|\ge3\), some other \(l\) is nonexceptional.
  Then \(C_{ii}\ge24,\ C_{il}\ge8\), so
  \(24(1+\sqrt2)^2+16(1+\sqrt2)(1.27)>180\) suffices.
  For \(|I|=2\) only \(i=5\) is possible since 2 has no leaf
  neighbor. Then \(I=\{5,6\}\). Its shared neighbor 0 has degree
  two in \(S\) and therefore diagonal at least 12 in the other
  \(E_8\). Now \(28(1+3+4/\sqrt2)>180\) suffices by (3).
* For \(i=3\), either \(S=\{4\}\), giving six or more nonexceptional
  heights, or \(I=\{3,4\}\). In the latter case \(S=E_6\) has arm
  lengths \(2,2,1\). Its only embedding as an induced subtree uses
  0 as hub and both two-node arms along the two longer arms of
  \(E_8\). Thus \(J=\{3,4\}\) and the neighbor 2 maps to 2 or 6.
  Write \(a=-N_3\cdot M_3\). At \(a=0\) the two extra nodes
  on \(E_6\) give an affine subdiagram. Opposite tips give arms
  \(3,3,1\), while at the same tip the two forks have a path
  between them with two single leaves each, trimming the unused arm.
  At \(a=1/2\) the path between the attachments gives a simple
  cycle. Thus \(a\ge1/\sqrt2\). When 2 maps to 2, (2) gives
  \(h_3^2\ge6+6+16/\sqrt2-1>16\).
  When 2 maps to 6, order four would yield an affine fork in
  the remote numbering on \(N_3,M_3,M_2,M_1,M_0,M_5,M_7\), with
  null coefficients \(1/\sqrt2,1,1,1,1,1/2,1/2\).
  Therefore \(a\ge\cos(\pi/5)>.809\), giving
  \(h_3^2\ge12a^2+2+8a-1>15.32\).
  In either case \(h_3h_4\ge1/2\). This follows from the ordinary
  height floor unless \(N_4=e'\). In that case \(h_4=\sinh K_q\)
  and \(1/2=-N_3\cdot e'=h_3h_4-\cosh K_q(-N_3\cdot e)\).
  Thus \(12h_3^2+12h_3h_4>12(15.32)+6\).

## One missing wall

The deleted nodes have the same index at both ends. Indeed in order
from 0 to 7 the deletion types are
\[
 A_4+A_2+A_1,\quad A_4+A_3,\quad D_5+A_2,\quad E_6+A_1,\quad
 E_7,\quad A_6+A_1,\quad D_7,\quad A_7 .
\]
Thus the heavy contact required in (3) is between the two missing
nodes. For \(C_{ii}\ge16\) use \(C_{is}\ge6\) in the other frame
to obtain \(h_i^2\ge8+6/\sqrt2\), sufficient in (1). For \(i=3\)
the two shared neighbors are the isolated node 4 and one of the two
tips 2 or 6 of \(E_6\) in the other frame. Their combined contribution
to (2) is at least \((4+8+2\cdot4)/4=5\). Including the heavy
contact and its products with both gives \(h_3^2\ge5+6+14/\sqrt2-1>19\).

On the remaining two cases (1) implies
\[
                 F(N_i)^2=(1-r^2-y^2)/C_{ii}.
\]
At 4 this exceeds \(.42^2\), impossible. At 6 it exceeds \(1/10\),
using \(r\le1/11,\ y\le.42\). If the heavy bond between the two
missing nodes were finite, the [seven-face estimate](compact_d9_second_bond_gap.md#projection-onto-the-physical-ridge)
would give \(F(N_6)^2\le1/10\). It is therefore dotted. The shared
\(D_7\) has one long arm and two interchangeable short arms, so
the neighbor 5 at \(p\) maps to 5 or 7 at \(q\). The corresponding
diagonals are 28 and 16, and the inverse entries against 6 are
14 and 10. Equation (2) gives
\[
                 h_6^2>8+16/4+10-1+(-N_6\cdot e)^2 .
\]
Already \(\cosh\Delta>13\) follows.

## The two singleton walls in the \(D_7\) case

At \(p\) the \(E_8\) component of \(H\) is parallel to the inward
unit dual \(d_6\). Thus \(X_4=H\cdot d_4\le1/\sqrt2\). If
\(y\le.08\), then \(a=\sqrt{1-y^2}>.996\) and
\(v=\sinh K_p\le2y/(1-y^2)<.162\).
The [long-tip estimate](compact_tip_lengths.md#three-tip-bounds-at-an-e_8a_1-end)
would give
\[
 X_4\ge\min\{(a-.84v)/\sqrt{1+4v^2},\ a\sqrt{1+v^2}-v\}>.8 ,
\]
a contradiction. This excludes \(n=e'\), since that coincidence
would give
\[
              y=r\sinh K_q\le\frac{2(.42)}{13(1-.42^2)}<.08 .
\]
Likewise \(e\ne n'\). As \(n\) is perpendicular to the entire
shared diagram, its only possible contact with the other \(E_8\)
is at 6. It must occur, since otherwise \(n=e'\). The contact is
heavy and cannot have order four. Indeed on the nodes
\(n,6,5,0,1,7\) of that frame the positive coefficients
\((1/\sqrt2,1,1,1,1/2,1/2)\) give an affine null vector.
Thus \(-n\cdot M_6\ge b=\cos(\pi/5)\), and by symmetry
\(-N_6\cdot e\ge b\).

Equation (2) applied to \(n\) gives \((-q\cdot n)^2\ge8b^2-1\).
Keeping both singleton contributions in (1) now yields
\[
            \cosh^2\Delta>1+(8b^2-1)+8(21+b^2)
                         =174+2\sqrt5 .
\]
All heights and contacts here use the same pair of vertices and the
same two physical singleton edges. No SDP input or accepted bound
is changed by this geometric argument. Independent review is pending.
