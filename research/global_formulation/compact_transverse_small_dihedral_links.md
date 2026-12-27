# The labels four and five at a transverse maximum with seven orthogonal factors

The links \(A_1^7+B_2\) and \(A_1^7+H_2\) also cannot occur at a vertex farthest from a complete line in a compact hyperbolic Coxeter nine-polytope. Together with the [large dihedral labels](compact_transverse_dihedral_links.md), this excludes \(A_1^7+I_2(m)\) for every \(m\ge4\). Here one must allow a singleton closer to make a non-right angle with a dihedral wall.

## Stronger seven-axis cost

The arithmetic comparisons in the two dihedral proofs have separate rational checks. [Sixteen strict margins and the trigonometric enclosures for the large labels](../../results/compact_transverse_dihedral_costs_20261226.json) · [Twenty strict margins for labels four and five](../../results/compact_transverse_small_dihedral_costs_20261226.json)

The seven-dimensional corner estimate in the linked proof strengthens to \(E_7>4/5\). Its argument for \(E_7\le41/50\) still puts every wall height above \(1/2\). At \(E_7\le4/5\) the shortest length now has \(x<77/100\), since \(7g(77/100)>4/5\). The cutoff on retained square sum is still less than \(3/5\). The released-coordinate exclusion at \(S=1/2\) still holds because \(1/2+(77/100)^2/2<4/5<\cos^2(\pi/7)\).

If the shortest closer has one simple retained contact, \(S=1/4\), its height is \(a=\sqrt3 x/2\). The exceptional supported axis \(k\) in the old proof satisfies \(x_k\ge1/\sqrt{4a^2-1}\), and the other five satisfy \(x_j\ge1/(2a)\). For \(x\le7/10\) the old bound \(g(1/\sqrt3)+6g(10/(7\sqrt3))>4/5\) already suffices. For \(x>7/10\) the improved bound is
\[
 g(7/10)+g\!\left(1/\sqrt{3(77/100)^2-1}\right)
                 +5g\!\left(100/(77\sqrt3)\right)>4/5 .
\]
In the perpendicular closure case \(S=0\), the first two old estimates \(6g(5/6)+g(1/2)\) and \(3g(1)+4g(3/5)\) exceed \(4/5\). When \(1/\sqrt2<a<77/100\) and \(x_j<4/5\), one still has \(\sqrt{1+a^2}/(\sqrt3a)>4/5\), \(1/(\sqrt2a)>4/5\), and \(2/5<d^2=1/(4a^2)<1/2\). Thus at most one such sibling is possible, and the same \(5g(4/5)+2g(1/\sqrt2)>4/5\) concludes the argument.

## Intrinsic face and triangle reduction

The two dihedral walls bound a compact seven-dimensional face \(F\). For \(B_2\) and \(H_2\) the hypothesis on the components of its supporting diagram in Borcherds' face theorem holds, so \(F\) is a Coxeter polytope. The seven remaining walls at \(v\) are orthogonal to the dihedral plane. Their sections bound a right vertex of \(F\) with the same seven lengths. Therefore \(E_7>4/5\). This step concerns these two named face types. [Borcherds' face theorem, Allcock §2](https://web.ma.utexas.edu/users/allcock/research/doubling.pdf#page=8)

Write \(c=\cos(\pi/m)\). If the two dihedral edges close on distinct facets, the two-face side bound gives \(x_i>\cot(\pi/m)\). On their two-dimensional tangent subspace, the sum of the two unit-direction projectors has top eigenvalue \(1+c\). Applying the [weighted orthogonal-edge inequality](compact_transverse_orthogonal_edges.md#an-additive-inequality-for-edges-of-different-lengths) with weight \(1/(1+c)\) on both edges and one on the seven singleton directions therefore gives
\[
 E_7+\frac{g(x_1)+g(x_2)}{1+c}\le1.
\]
For \(m=4\) the second term exceeds \(2g(1)/(1+1/\sqrt2)>1/5\). For \(m=5\) even one of the two perpendicular-to-\(F\) directions costs more than \(1/5\).

In the triangle case put \(b_i=-W\cdot n_i\) for the contacts of the common closer with the two dihedral walls. Put \(S=\sum_{k=1}^7 b_k^2\) on the singleton axes, and write \(p=\max(b_1,b_2)\) for the maximum of the two dihedral contacts (the singleton sum uses a separate coordinate list). From the previous note
\[
 B=(b_1^2+b_2^2+2c b_1b_2)/(1-c^2),\qquad
 a^2=B+S-1,\qquad
 \max(x_1^2,x_2^2)=a^2/(1-S-p^2).
\]
At least one \(b_i\) is positive. The denominator must be positive and the displayed squared length must be at most \(5/4\), since an individual cost greater than \(1/5\) gives a contradiction. The latter threshold follows from \(g(\sqrt{5/4})=1/5\).

For any singleton closer \(U\) with spatial singleton entries \(t_j\), write \(h\) for its pair of dihedral contacts, \(C\) for the inverse dihedral wall Gram, and \(d=-v\cdot U\). Its squared spatial projection onto that plane is \(h^\top C h\). The condition that the retained walls be elliptic implies \(h^\top C h<1\); if nonzero this permits only one simple contact for \(m=4,5\). The scalar product restriction gives
\[
 ad\ge b^\top C h+\sum_{k=1}^7 b_k t_k,\qquad
 x_j=\frac{d}{\sqrt{1-h^\top C h-\sum_{k\ne j}t_k^2}}\ge d.
\]
Consequently nonzero dihedral attachments can be bounded directly without supposing \(U\) belongs to the intrinsic face-normal space.

## The five-bond case

Put \(c=(1+\sqrt5)/4\). Two positive dihedral contacts give \(B\ge 1/[2(1-c)]>5/2\). A single bond of order at least five gives \(B\ge c^2/(1-c^2)>9/5\) and \(1-p^2\le1-c^2<7/20\). Both give a squared length above \(5/4\).

A single simple dihedral bond gives \(B=(5+\sqrt5)/10\). Positivity of \(a^2\) and of the denominator forces \(1-B<S<3/4\). The allowed sums are \(S=1/2\) or \(S=c^2\). The latter already gives squared length above \(5/4\). At \(S=1/2\) one has \(a^2=\sqrt5/10\). Two simple singleton bonds close both corresponding axes, since each coefficient \(1/2>a\). Their lengths have \(x_j^2=a^2/(1/4-a^2)>8\), so each costs at least \((1-1/8)/2=7/16\) by the [sharpened long-edge cost](compact_transverse_orthogonal_edges.md#an-additive-inequality-for-edges-of-different-lengths). The longer dihedral edge has squared length \(4a^2> 8/9\) and cost greater than \(1/8\). These three directions are mutually orthogonal and exceed unit budget.

If instead there is one order-four singleton bond on \(k\), it closes that axis with \(x_k^2=a^2/(1/2-a^2)>4/5\). Every other singleton direction has \(x_j>6/7\). To see this, a dihedral attachment gives \(ad\ge c/[4(1-c^2)]>1/2\), and any negative \(W\cdot U\) gives \(ad\ge1/2\). Otherwise \(U\) is orthogonal to \(W\), has no dihedral contact, and necessarily \(d=t_k/(\sqrt2 a)\). Since \(t_k\ge1/2\) on this overlap, the retained coordinate gives \(x_j\ge1/(\sqrt6 a)>6/7\). Now \(6g(6/7)+g(\sqrt{4/5})+g(\sqrt{8/9})>1\).

A single order-four dihedral contact gives \(B=1+1/\sqrt5\). Any \(S\ge1/4\) violates the \(5/4\) squared-length bound. At \(S=0\), \(a^2=1/\sqrt5\). Any singleton closer with a dihedral attachment has \(ad\ge c/[2\sqrt2(1-c^2)]>4/5\), thus \(x_j>1\). Other singleton closers have \(ad\ge1/2\). For a singleton edge with \(x_j<1\) it must equal \(1/2\), since \(1/(\sqrt2a)>1\). Then \(d^2=\sqrt5/4\in(1/2,1/\sqrt2)\) and the retained square sum is less than \(1-d^2<1/2\). Its wall has a dotted closing entry and at most one retained simple. Each pair of these short closers must overlap one dotted entry with the other's simple one: disjoint support gives forbidden product \(d^2\), and a shared simple alone gives the forbidden product \(d^2-1/4\). Consequently at most three such edges occur. Four singleton edges cost at least \(g(1)\), the others cost at least \(g(7/10)\), and the dihedral edge of squared length \(2/\sqrt5>8/9\) costs more than \(1/8\). Their sum exceeds one.

## The four-bond case

Now \(c=1/\sqrt2\). For one simple dihedral contact, \(B=1/2\) gives \(1/2<S<3/4\), so \(S=\cos^2(\pi/5)\) is forced and the resulting squared length exceeds \(5/4\). A single contact of order four gives a forbidden affine \((4,4)\) triangle with the two old walls; one of order at least six gives \(B\ge3/2\) and \(1-p^2\le1/4\). For orders \(5\) and \(3,3\) any positive \(S\ge1/4\) makes the squared length exceed \(5/4\). Any two contacts with one of order at least four give \(B\ge5/2\). Thus only two cases remain, both with \(S=0\).

For one bond of order five one has \(a^2=(\sqrt5-1)/4\). Each singleton closer without a dihedral attachment has \(ad\ge1/2\), and one with an attachment has \(ad\ge c\cos(\pi/5)/(2(1-c^2))>1/2\). Thus all seven \(x_j\ge1/(2a)\), giving \(7g(1/(2a))>1\).

For two simple bonds, \(a^2=1/\sqrt2\). A singleton closer with a dihedral attachment has \(ad\ge(1+c)/2>a^2\) and hence \(d>a\). For the other singleton closers \(ad\ge1/2\). As in the [label-eight argument](compact_transverse_dihedral_links.md), a singleton edge with \(x_j<a\) forces \(ad=1/2\); its wall has one dotted coordinate and at most one simple retained bond. Two such walls cannot have spatial overlap exactly \(d^2=1/(2\sqrt2)\). At least six singleton lengths have \(x_j\ge a\) and the seventh has \(x_j\ge1/(2a)\). Their cost exceeds \(87/100\). The larger dihedral edge has squared length \(4a^2/3\) and costs more than \(13/100\).
