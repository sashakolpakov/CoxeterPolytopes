# Seven orthogonal directions and a dihedral component at the transverse maximum

A vertex farthest from a fixed complete geodesic in a compact hyperbolic Coxeter nine-polytope cannot have link \(A_1^7+I_2(m)\) for **any integer \(m\ge6\)**. There is no restriction on facet count or on the other angles of the chamber. The argument uses the actual two-face on the dihedral directions and the wall that closes each of its edges.

Write \(x_j=\sinh L_j\) for an outgoing edge and
\[
 g(x)=\min\left(\frac{\sqrt{1+x^2}-1}{\sqrt{1+x^2}+1},\frac13\right).
\]
At the selected maximum, the sum of these costs over any mutually orthogonal outgoing directions is at most one. For checking constants, \(g(x)>c\) for \(0<c<1/3\) is equivalent to \(x^2>4c/(1-c)^2\). [Common tangent vector and additive bound](compact_transverse_orthogonal_edges.md)

## Seven-dimensional corner estimate

At an all-right vertex of a **compact hyperbolic Coxeter seven-polytope** the seven incident lengths satisfy
\[
                       E_7=\sum_{j=1}^7g(x_j)>39/50.
\]
We will also use the following implication. If \(E_7\le41/50\), every nonincident wall has height \(a=\sinh d(v,W)>1/2\). Both statements are local: the proof requires the seven closing walls, their Coxeter products with one another and the seven old walls, and absence of parabolic subdiagrams.

Choose the orthonormal outgoing axes. Write a unit outward normal \(W=a v+\sum b_j u_j\). Its positive entries are order-\(m\) cosines or dotted entries greater than one, and \(\sum b_j^2=1+a^2\). For another normal \(U=d v+\sum c_j u_j\) one has \(b\cdot c\le ad\). On an axis closed by \(U\),
\[
                x_j=d/\sqrt{1-\sum_{k\ne j}c_k^2}\ge d.
\]
If \(W\perp U\) and the walls overlap on a coordinate \(k\ne j\), then
\[
 x_j\ge b_k c_k/(a\sqrt{1-c_k^2})\ge b_k/(\sqrt3 a).
\]
These formulas and the contact restrictions are the same in any rank. [Wall coordinates, small-height classification and pair overlaps](compact_transverse_orthogonal_edges.md#a-distance-bound-for-all-mirrors-at-an-all-right-vertex-in-dimension-nine)

Here are the seven-axis counts in that small-height classification. If \(0<a<1/2\), all its positive coordinates close their own axes. Their orders range over the following list.

| Positive coordinates of \(W\) | Lower bounds on the seven lengths |
|---|---|
| One dotted | Six exterior axes have \(x_j>1\). |
| \((3,7)\) | Five exterior axes have \(x_j>1\), since \(a^2=1/4-\sin^2(\pi/7)<1/12\). |
| \((3,8)\) | Five exterior axes have \(x_j>\sqrt7/3\). The weak owned axis has \(x_j^2=a^2/(1/4-a^2)>2/3\), since \(a^2=(\sqrt2-1)/4>1/10\). |
| \((4,5)\) | Five exterior axes have \(x_j>1\). |
| \((3,m),\ m\ge9\) | At most one of the five exterior axes has \(x_j<1\); the owned order-three axis has \(x_j>1\). |
| \((3,3,5)\) | At most two of the four exterior axes have \(x_j<1\). Each owned weak axis has \(x_j^2=a^2/(1/4-a^2)>3/2\); the strong one has \(x_j^2=2a^2>3/10\), where \(a^2=(\sqrt5-1)/8\). |

For the last two rows the [overlap argument](compact_transverse_orthogonal_edges.md#a-distance-bound-for-all-mirrors-at-an-all-right-vertex-in-dimension-nine) gives at most one exterior axis with \(x_j<1\) per weak coordinate, independently of dimension. Such a closer must be orthogonal to \(W\), overlap on just one weak coordinate with entry \(1/2\), and have height \(1/(4a)\). Its squared height lies strictly between \(1/4\) and \(1/2\), so two such walls sharing a retained weak coordinate cannot have an allowed scalar product. A single such closer cannot close two short exterior axes. Each row therefore gives \(E_7>41/50\). Useful comparisons are \(5g(1)>41/50\), \(5g(\sqrt7/3)+g(4/5)>41/50\), and \(2g(1)+2g(\sqrt{3/2})+g(\sqrt{3/10})>41/50\).

At \(a=1/2\) no coordinate equals \(a\), since no other closer could then close its axis. The only possibilities are one dotted coordinate or \((4,6)\). In the first case the six exterior axes have \(x_j\ge1\). In the second at most one exterior axis has \(x_j<1\) by the same-height pair argument in the cited proof, and the owned order-four axis itself has \(x_j=1\). Thus five axes have \(x_j\ge1\). This proves the implication on heights.

Suppose now \(E_7\le39/50\). Every height is strictly greater than \(1/2\). Choose a shortest edge with length parameter \(x<151/200<19/25\), since \(7g(151/200)>39/50\). For its closing wall \(W\) let \(a\) be its height and \(S=1-a^2/x^2\) the sum of the six retained squared contacts. This is less than \(1-(25/38)^2<3/5\), so only \(S=0,1/4,1/2\) are possible. At \(S=1/2\) the released coordinate has square \(1/2+a^2=1/2+x^2/2\) strictly between \(3/4\) and \(1/2+(19/25)^2/2<4/5<\cos^2(\pi/7)\). This is the gap between orders six and seven.

For \(S=1/4\), the wall has a dotted released coordinate and one simple retained coordinate \(k\). Here \(x=2a/\sqrt3\), and all six other edges satisfy \(x_j\ge1/(2a)\). On axis \(k\) this follows from \(ad\ge c_k/2\), giving \(x_k\ge1/\sqrt{4a^2-1}>1\). For a different axis a nonorthogonal closer has \(ad\ge1/2\). An orthogonal closer either overlaps the dotted coordinate, or has \(d=c_k/(2a)>1/2\), hence \(c_k\ge1/\sqrt2\) and the retained-coordinate formula gives \(x_j\ge1/(2a)\). If \(x\le7/10\), use \(x>1/\sqrt3\) and \(1/(2a)\ge10/(7\sqrt3)\). If \(7/10<x<151/200\), use \(1/(2a)>200/(151\sqrt3)\). The two lower bounds \(g(1/\sqrt3)+6g(10/(7\sqrt3))\) and \(g(7/10)+6g(200/(151\sqrt3))\) both exceed \(39/50\).

For \(S=0\), the shortest edge has \(x=a\) and its only coordinate is dotted. Each other edge has \(x_j\ge1/(2a)\), and a closer orthogonal to \(W\) gives the stronger bound \(x_j\ge\sqrt{1+a^2}/(\sqrt3 a)\). If \(a\le3/5\), then \(6g(5/6)+g(1/2)>39/50\).

For \(3/5<a\le1/\sqrt2\), every other edge with \(x_j<1\) must have a closer of height \(d=1/(2a)\), attached to \(W\) at order three with no shared coordinate. Its own axis is dotted, and it has at most one retained simple entry. Since \(1/2\le d^2<25/36<1/\sqrt2\), distinct such closers must overlap one wall's dotted entry with the other's simple entry. Disjoint supports have a forbidden product or give an affine triangle with \(W\); a shared retained simple alone leaves the forbidden \(d^2-1/4\). Thus \(q\) such short edges require \(\binom q2\le q\), giving \(q\le3\). Three edges have \(x_j\ge1\), and all seven have \(x_j>3/5\), yielding \(3g(1)+4g(3/5)>39/50\).

Finally suppose \(1/\sqrt2<a<19/25\). For another edge with \(x_j<4/5\) the orthogonal-closer bound exceeds \(4/5\), and any product with \(W\) of magnitude at least \(1/\sqrt2\) gives \(d\ge1/(\sqrt2 a)>4/5\). Thus this closer has the same simple contact as before and \(d=1/(2a)\), with \(2/5<d^2<1/2\). Its retained square sum is less than \(1-(2/5)/(4/5)^2<1/2\). It must have one retained simple entry, since otherwise \(x_j=d<a\) violates shortestness. Its own coordinate is dotted. Two such different closers cannot have spatial overlap exactly \(d^2\), since the overlap is zero, \(1/4\), or greater than \(1/2\). No nonzero negative product is possible either since \(d^2<1/2\). Hence five edges have \(x_j\ge4/5\), and all seven have \(x_j>1/\sqrt2\), yielding \(5g(4/5)+2g(1/\sqrt2)>39/50\). This proves the corner estimate.

## Applying the estimate to the dihedral directions

At the rank-nine link, the singleton edge directions are orthonormal and orthogonal to the two-dimensional dihedral plane. Put \(\theta=\pi/m\). A closer on a singleton edge retains both dihedral walls. A nonzero contact with either dihedral wall would make the corresponding three-wall Gram fail positive definiteness: eliminating the dihedral block already costs at least \(1/(4\sin^2\theta)\ge1\) when \(m\ge6\). Thus each singleton closer is orthogonal to both dihedral walls, and its normal lies in the Lorentz space on the seven singleton axes and \(v\). The seven closing walls have exactly the coordinates and Coxeter restrictions used above. Hence the seven costs sum to more than \(39/50\), and if they sum to at most \(41/50\) their closing heights exceed \(1/2\). The two additional edge directions are both orthogonal to the seven, so each must cost less than \(11/50\).

If the two dihedral edges have distinct closing facets, their two-face is a nonobtuse polygon with at least four sides. The [short-side inequality](compact_angular_diameter_edges.md#three-local-facts) gives \(x_j>\cot\theta\ge\sqrt3\) on both edges. Each therefore costs at least \(1/3\). It remains to consider a single closer \(W\). Its contacts with the two old dihedral walls are \(b_1,b_2\ge0\); at least one is positive, since otherwise it would miss both edge rays. Write \(S\) for the sum of its seven squared singleton contacts. Its height and the two edge lengths satisfy
\[
 B=\frac{b_1^2+b_2^2+2b_1b_2\cos\theta}{\sin^2\theta},\quad
 a^2=B+S-1,\qquad
 x_i^2=\frac{a^2}{1-S-b_{3-i}^2}.
\]
These formulas are the squared length of the spatial projection of the normal and its squared projection perpendicular to the edge. Both denominators are positive because the two endpoints are finite. In particular \(S<1\), each \(b_i<1\), and one contact is at least \(1/2\).

For \(m\ge9\) the larger squared length is at least \(\frac43(1/(4\sin^2\theta)-1)\). This gives \(g(x)>11/50\), using \(\sin(\pi/9)<69/200\). For the explicit bounds used here, \(3/16<\sin^2(\pi/7)<19/100\) and \(\sin(\pi/9)<69/200\) follow from \(3.14<\pi<22/7\) and the Taylor bounds \(t-t^3/6<\sin t<t-t^3/6+t^5/120\).

At \(m=6\) one simple contact and one zero would give a forbidden affine triangle with the dihedral pair. A contact of order at least four gives \(B\ge2\) and a larger \(x_i^2\ge2\), whose cost exceeds \(11/50\). Two positive contacts give \(B\ge1/[2(1-\cos\theta)]>3\) and also cost more than \(11/50\).

For \(m=7,8\), one contact of order at least four gives \(B>2\), or two positive contacts give \(B>3\). The same bounds eliminate them. Only a single simple dihedral bond remains. Then \(a^2=a_0^2+S\), where \(a_0^2=1/(4\sin^2\theta)-1\), and the larger squared edge length is \(a^2/(3/4-S)\).

* At \(m=8\), \(a_0^2=1/\sqrt2\). If \(S\ge1/4\), the larger squared length is at least \(2(a_0^2+1/4)\), of cost greater than \(11/50\). At \(S=0\) every singleton closer \(U\) pairs with \(W\) with negative product \(ad>0\). For a singleton edge with \(x_j<a=2^{-1/4}\), necessarily \(ad=1/2\), since the next allowed value would give \(d\ge a\). Now \(d^2=1/(2\sqrt2)\), and the retained square sum is less than \(1-d^2/a^2=1/2\). Each such wall has one dotted entry and at most one retained simple entry. Two such walls would require overlap exactly \(d^2\), whereas these supports give zero, \(1/4\), or more than \(1/2\), an impossibility. Thus six singleton edges have \(x_j\ge a\) and the seventh has \(x_j\ge1/(2a)\). Their cost exceeds \(6(53/400)+3/40=87/100\); the larger dihedral edge has cost greater than \(13/100\).
* At \(m=7\), \(6/19<a_0^2<1/3\). If \(S\ge1/2\), the larger squared length exceeds three, so its cost is \(1/3\). At \(S=0\), each singleton height is at least \(1/(2a)>\sqrt3/2\). The larger dihedral edge has squared length greater than \(8/19\), and \(7g(\sqrt3/2)+g(\sqrt{8/19})>1\).
* The remaining possibility is \(m=7,S=1/4\), with a single simple bond on a singleton axis \(k\). Now \(43/76<a^2<7/12\). The larger dihedral edge has squared length \(2a^2>43/38\) and cost greater than \(9/50\), so the singleton cost must be less than \(41/50\). The height implication above gives \(d>1/2\) for each singleton closer. On axis \(k\), \(ad\ge c_k/2\) gives \(x_k\ge1/\sqrt{4a^2-1}>\sqrt3/2\). Consider an axis \(j\ne k\) with \(x_j<17/20\). If \(W\perp U\), then \(d=c_k/(2a)>1/2\), so \(c_k>a>3/4\) and the next permitted contact is at least \(\cos(\pi/5)>4/5\). The retained-coordinate formula gives \(x_j>2/(3a)>17/20\). A product with \(W\) of magnitude at least \(1/\sqrt2\) likewise gives \(d>17/20\), and a simple product with an overlap gives \(ad\ge3/4\). Thus a short axis has \(ad=1/2\) and no overlap. Here \(3/7<d^2<19/43<1/2\), so its retained square sum is less than \(1-(3/7)/(17/20)^2<1/2\). Two such short closers would need overlap exactly \(d^2\), impossible for a dotted entry and at most one retained simple per wall. At least six singleton edges have \(x_j\ge17/20\); all have \(x_j>1/2\). Thus the seven costs exceed \(6g(17/20)+g(1/2)>41/50\), the final contradiction.

The [label-four and label-five argument](compact_transverse_small_dihedral_links.md) uses the intrinsic seven-face to extend this exclusion.

## Several dihedral components at one maximum

There is a bound on arbitrarily many dihedral factors with no assumption on the other link components. In a factor \(I_2(m)\) with \(\theta=\pi/m,\ m\ge7\), one of its two edges has squared hyperbolic sine at least
\[
D_m=\frac43\left(\frac1{4\sin^2\theta}-1\right).
\]
For distinct closing walls both edges have \(x^2>\cot^2\theta>D_m\). For a common closing wall, use the preceding formula for \(B\), with \(S\) now the squared spatial projection on the entire orthogonal complement of this factor. One dihedral contact has size at least \(1/2\); thus \(B\ge1/(4\sin^2\theta)\) and the smaller denominator in the squared edge formulas is at most \(3/4\). These statements require only orthogonality of the factor to the remaining components.

Choose one such edge from each factor. They are mutually orthogonal, so the sum of their costs is at most one. The [pointwise inequality](compact_transverse_orthogonal_edges.md) gives a monotone lower cost
\[
 b(D)=
 \begin{cases}
 (\sqrt{1+D}-1)/(\sqrt{1+D}+1),&D\le3,\\
 (1-1/D)/2,&D>3 .
 \end{cases}
\]
In particular \(\sum_{m} b(D_m)\le1\), summing over the specified dihedral components with multiplicity. Three factors of order at least twelve are impossible: \(D_{12}=\tfrac43(1+\sqrt3)>3\), so each costs strictly more than \(1/3\). Four factors of order at least ten are also impossible: \(D_{10}=\tfrac{2}{3}(1+\sqrt5)>16/9\), so each costs strictly more than \(1/4\). Both exclusions allow additional link components of arbitrary spherical type in the remaining rank.
