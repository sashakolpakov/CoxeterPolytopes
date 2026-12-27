# Two incident walls with a simple bond

This is a proposed local price for the [distance model](../README.md).
It uses the [single-wall estimate](../compact_marked_wall.md#a-height-bound-for-every-wall)
and the indicated parts of the [projection argument](../compact_projection.md).
It is pending independent source review.

Let \(n=9,10\). Write \(F(Y)=-(p-x)\cdot Y\) with \(p\) a vertex
farthest from the chosen interior point, so \(F(p)=1\) and
\(E=|x|^2<1\). For every two actual unit walls \(d,e\) with
\(d\cdot e=-1/2\), put \(a=F(d), b=F(e)\). Then
\[
        Q=\frac43(a^2+ab+b^2)\le\frac{49}{80}.                 \tag{1}
\]
This is a bound on the squared projection of \(p-x\) onto their
span. The ridge need not be Coxeter.

## Moving the maximum to the ridge

Suppose \(Q>49/80\). We have \(0<a,b\le 11/20\) from the
single-wall estimate. Choose a vertex \(q\) maximizing \(F\) on the
ridge and write \(H=F(q)\le1,\ F(Y)/H=-(q-y)\cdot Y\). In particular
\(|y|^2<1\). Use the old Gram \(G\) at \(q\), inverse \(C\), unit
duals \(U_i\), and put \(X_i=y\cdot U_i\).
Call \(d,e\) the marked nodes. Their normalized heights are \(a/H,b/H\).
All other incident heights are positive. Since \(C_{dd}\ge4/3\) and
\(C_{de}/C_{dd}\ge1/2\), we have
\[
 X_d^2\ge \frac43(a+b/2)^2=Q-b^2>\frac{31}{100}.
\]
For the inverse ratio use the block inverse after deleting \(d\).
The summand contributed at \(e\) is already at least \(1/2\).
The same argument applies to \(X_e\).

Here are the precise lower bounds we need on the components disjoint
from the marks. Write \(L\) for the sum of their energies.

* Each pair of these components costs at least \(p_0=2-\sqrt3\).
* Each such component of rank at least three costs at least \(p_0\).
  At rank at least five it costs at least \(\sqrt2-1\).

To check their applicability, the ordinary edge inequality \(X_i\ge
J(t_i)>t_i/2\) holds on all unmarked axes because these edges lie on
the ridge. It holds in the weaker form \(X_i>t_i/2\) at both marks
by the preceding estimates. This is enough to preclude a common opposite
in two components. Indeed either closing axis contributes more than
\(s/2\) to the scalar product with the spatial part of that opposite,
whose time coordinate is \(s\). The scalar product is less than \(s\)
by strict interiority. As in the [facet comparison](../compact_marked_wall.md#what-survives-at-a-facet-maximum),
a foreign contact of squared cost \(w\) contributes at least \(w/(2s)\)
by the shadow inequality. Thus \(s^2\) exceeds the sum of all foreign
costs, and the native norm squared exceeds one.

All the test points in the following comparisons retain both marks.
The two-component bound is [(4)–(6)](../compact_projection.md#inequalities-on-different-components).
For ranks three and four use the distinct-axis comparison (2) or
the [common-wall calculation](../compact_projection.md#ranks-three-and-four).
For larger ranks use the [rank-five threshold](../compact_projection.md#a-rank-five-threshold),
including the middle of the five-node chain. These use the just verified
half-edge and native inequalities, the unmarked edge and two-axis tests,
spherical classification and acuteness. They do not use an upper comparison
from a point off the ridge.

## How large can the marked component be?

Let \(k\) be its order and \(M\) its energy. Always \(M\ge Q\).
If \(k\ge3\), delete all the nodes other than the two marks by Schur
complementation. Every remaining branch of the original tree attaches
at just one mark. A branch with \(m\) nodes decreases the corresponding
unit diagonal by at least \(m/(2(m+1))\). Indeed the attachment weight
is at least \(1/2\), and the diagonal of the inverse of any such rooted
tree at its root is at least \(2m/(m+1)\). This follows by induction
from the same elimination and
\(\sum m_i/(m_i+1)\ge(\sum m_i)/(1+\sum m_i)\) for the child sizes.

If both diagonals decrease, each decreases by at least \(1/4\).
Inverse positivity then gives \(M\ge2(a+b)^2>1\). To see the last
inequality, \(a+b\le3/4\) would give \(Q\le
(4/3)((11/20)^2+(11/20)(1/5)+(1/5)^2)=181/300<49/80\).

If only the diagonal at \(d\) decreases, the decrease is at least
\(\delta=(k-2)/(2(k-1))\). The rank-one inverse formula gives
\[
 M\ \ge\ Q+\frac{4\delta/3}{1-4\delta/3}(Q-b^2)
 \ >\ \frac{49}{80}+\frac{2(k-2)}{k+1}\frac{31}{100}.           \tag{2}
\]
Interchange the two marks in the other case. At \(k=7\) the right side
is one, excluding every \(k\ge7\). For \(3\le k\le6\) we have
\(M>307/400\). At least three ranks remain, so \(L\ge p_0\), contradicting
\(M+L<1\).

At \(k=2\), at least seven ranks remain. A component of rank at least
five suffices since \(\sqrt2-1>31/80\). Otherwise two remaining
components must both have rank at least three, or there are at least
three components. In the latter case sum the pair prices to get
\(L\ge3p_0/2>31/80\). This proves (1).

## Linear rows

For every rational \(u\ge0\) the same two heights therefore satisfy
\[
               a+u b\le\sqrt{(49/80)(1-u+u^2)} .
\]
This is Cauchy on the span of the two unit normals. It applies to old
walls, opposite walls and mixed pairs, with the original scales restored.
Only pairs forced to have the simple bond receive this price. The
single-wall and two-wall arguments use the same centre throughout.
