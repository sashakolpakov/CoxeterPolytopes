# Orthogonal edges at a vertex farthest from a line

Let \(v\) be a vertex of a compact hyperbolic Coxeter chamber that maximizes distance to a fixed complete geodesic. Only comparisons with the immediate neighbors of \(v\) enter the proofs. Eight mutually orthogonal edges cannot all have closing facets perpendicular to their retained walls. In dimension nine the entire all-right vertex type \(A_1^9\) is impossible at this maximum. The line can be the diameter line, and the chamber may have any number of facets.

## An additive inequality for edges of different lengths

For an orthogonal family of outgoing unit edge directions \(u_i\) with lengths \(L_i\), put \(x_i=\sinh L_i\). Then

\[
 \sum_i g(x_i)\le 1,\qquad
 g(x)=\min\left\{\frac{\sqrt{1+x^2}-1}{\sqrt{1+x^2}+1},\frac13\right\}.
\]

To verify this, use the tangent vector \(F\) of norm \(s=\tanh d(v,\mathrm{line})<1\) and the perpendicular axial unit vector \(e\) from the projection calculation. Set \(f_i=F\cdot u_i\), \(b_i=e\cdot u_i\), and \(z_i^2=f_i^2+(1-s^2)b_i^2\). Orthogonality gives \(\sum_i z_i^2\le s^2+(1-s^2)=1\). Full dimensionality gives \(s>0\) in dimension at least two. The comparison with the neighbor at length \(L_i\) gives

\[
 2\coth L_i\,f_i\ \ge\ 1+f_i^2-(1-s^2)b_i^2\ >0.
\]

If \(z_i^2<1/3\), the function \(2f/(1+2f^2-z_i^2)\) is increasing for \(0\le f\le z_i\), since \(1-z_i^2-2f^2>0\). Consequently

\[
 \tanh L_i\le \frac{2f_i}{1+2f_i^2-z_i^2}
 \le\frac{2z_i}{1+z_i^2},
 \qquad \tanh^2(L_i/2)\le z_i^2 .
\]

For \(z_i^2\ge1/3\) the cap gives \(g(x_i)\le z_i^2\) directly. Summation proves the claim. In particular six orthogonal edges with \(x_i\ge1\) are impossible, since \(6g(1)=6(3-2\sqrt2)>1\). Seven orthogonal edges with \(x_i>\sqrt7/3\) are also impossible, since \(g(\sqrt7/3)=1/7\). [Common tangent comparison](compact_transverse_extrema.md#a-third-vertex-selected-by-hyperbolic-distance-to-the-diameter-line)

For any spherical link, including links with no pair of orthogonal edges, choose \(\lambda_i\ge0\) satisfying \(\sum_i\lambda_i u_iu_i^\top\preceq I\). Then \(\sum_i\lambda_i z_i^2\le1\) by applying this operator inequality to \(F,e\) separately. Thus \(\sum_i\lambda_i g(x_i)\le1\). For the full linearly independent edge basis, this weight condition is \(K^{-1}-\operatorname{diag}(\lambda)\succeq0\), where \(K_{ij}=u_i\cdot u_j\). It follows by congruence with the inverse of the matrix whose columns are the \(u_i\).

The cap can be sharpened for long edges in either inequality. For \(x_i>\sqrt3\) one necessarily has \(z_i^2>1/3\), by the first case of the calculation and continuity at \(1/3\). When \(1/3<z_i^2<1\), maximizing \(2f/(1+2f^2-z_i^2)\) on \(0\le f\le z_i\) gives \(1/\sqrt{2(1-z_i^2)}\), attained at \(f=\sqrt{(1-z_i^2)/2}\). Therefore \(z_i^2\ge 1-1/(2\tanh^2 L_i)=(1-x_i^{-2})/2\). The same lower bound is immediate when \(z_i^2=1\). On \(x_i>\sqrt3\) this expression may replace \(1/3\).

A common vector bound retains the full edge Gram matrix \(K\). Write \(M=K^{-1}\). The matrix \(K\) is the spherical inverse wall Gram matrix rescaled to unit diagonal, so \(M\) is a positive diagonal congruence of the spherical wall Gram matrix and its off-diagonal entries are nonpositive. Put \(f=(f_i)\), \(b=(b_i)\), and \(z=(z_i)\) with nonnegative entries \(z_i\). Then

\[
 z^\top Mz\ \le\ f^\top Mf+(1-s^2)b^\top Mb=1 .
\]

Indeed \(f_i f_j+(1-s^2)b_i b_j\le z_i z_j\) by Cauchy–Schwarz, with equality on the diagonal. Multiplying by the off-diagonal entries of \(M\) reverses the inequality. The two quadratic forms on the right recover \(\|F\|^2=s^2\) and \(\|e\|^2=1\) since the edge directions form a tangent-space basis. Therefore, for any proved lower bounds \(m_i\le \sqrt{g(x_i)}\) with \(m_i\ge0\),

\[
  (\lambda^\top m)^2\le \lambda^\top K\lambda
  \qquad\text{for all }\lambda\ge0 .
\]

Each such weight is a certificate if the numerical order is reversed strictly for a proposed branch with those edge floors. Together these tests characterize whether some \(z\ge m\) satisfies \(z^\top Mz\le1\). Indeed, strict separation of the compact ellipsoid from a disjoint closed translated positive orthant supplies a separating functional \(\lambda\ge0\), and the support function of the ellipsoid is \(\sqrt{\lambda^\top K\lambda}\). This criterion tests the projected edge floors. It does not enforce all the conditions on \(F,e\) and the walls.

## Eight orthogonal edges cannot all close perpendicularly

Write \(W_i\) for the outward unit normal of the facet entering at the other end of edge \(i\). Suppose it is perpendicular to all old walls that contain that edge. Their common Lorentz orthogonal plane is spanned by \(v,u_i\). Orthogonality to the far endpoint and the choice of outward sign give

\[
 W_i=x_i v+\sqrt{1+x_i^2}\,u_i .
\]

For orthogonal \(u_i,u_j\), these closing walls are distinct and \(-W_i\cdot W_j=x_ix_j>0\). Hence each product is either \(\cos(\pi/m)\) for an integer \(m\ge3\), or greater than one. Compactness rules out parallel mirrors. There is no allowed product strictly between \(1/2\) and \(1/\sqrt2\). Three products \(1/2\) on a triangle would give a parabolic diagram of type \(\widetilde A_2\), also excluded in a compact chamber. [Coxeter wall and missing-face conditions](compact_angular_diameter_edges.md#three-local-facts)

Suppose eight such directions occur, with \(x=x_1\le x_2\le\cdots\le x_8\).

1. If \(x\le 2^{-3/4}\), all other \(x_j\ge1/(2x)\). For \(x\le1/2\) at least seven exceed or equal one. On \(1/2\le x\le 2^{-3/4}\) the function \(g(x)+7g(1/(2x))\) is decreasing. Both arguments lie in \((0,1]\), where the cap is inactive. The logarithmic derivative \(t g'(t)=2g(t)/\sqrt{1+t^2}\) is positive and increasing there, and \(1/(2x)>x\). Indeed, putting \(y=\sqrt{1+t^2}\), the derivative of \((y-1)/(y(y+1))\) has numerator \(1+2y-y^2>0\) on \(1\le y\le\sqrt2\). Thus the smallest bound on this interval is at \(2^{-3/4}\). One has \(g(2^{-3/4})>3/40\) and \(g(2^{-1/4})>53/400\), giving total \(>401/400\). Both rational comparisons follow by substituting in \(g(t)>c\) iff \(t^2>4c/(1-c)^2\) for \(0<c<1/3\).
2. If \(2^{-3/4}<x<1/\sqrt2\), an index \(j>1\) with \(x_j<1/(\sqrt2 x)\) must have \(xx_j=1/2\). Two such indices would have product \(1/(4x^2)\) strictly between \(1/2\) and \(1/\sqrt2\). At \(x=1/\sqrt2\), two such indices give the forbidden parabolic triangle with index 1. Thus at least six other edges have \(x_j\ge1/(\sqrt2 x)\ge1\).
3. If \(x>1/\sqrt2\), every pair has product at least \(1/\sqrt2\). In particular \(x_2^2\ge x_1x_2\ge1/\sqrt2\). The sum is at least \(g(1/\sqrt2)+7g(2^{-1/4})>1/10+7(53/400)>1\).

All three alternatives violate the additive inequality. This rules out the stated kind of closure regardless of the other edge directions and of the remaining mirrors.

## A distance bound for all mirrors at an all-right vertex in dimension nine

Assume all nine outgoing directions \(u_j\) are orthogonal. At an all-right vertex the old outward wall normals are \(-u_j\). Every nonincident outward unit normal can therefore be written

\[
 W=a v+\sum_j b_j u_j,\qquad a=-W\cdot v>0,\qquad \sum_j b_j^2=1+a^2 .
\]

Here \(a\) is the hyperbolic sine of the distance to the supporting mirror. Each \(b_j\) is zero, an allowed angle cosine of order at least three, or greater than one. For a distinct nonincident wall \(U=d v+\sum c_j u_j\), acuteness gives \(\sum b_jc_j\le ad\). In particular, if \(b_j>a\), then \(c_j<d\) for every such \(U\). On the old edge ray \(v\cosh t+u_j\sinh t\), the wall \(W\) is reached when \(\tanh t=a/b_j\), so \(W\) closes this edge. Compactness supplies a closing wall on every axis. If \(U\) closes axis \(j\), its length satisfies

\[
 x_j=\sinh L_j=\frac{d}{\sqrt{c_j^2-d^2}}
 =\frac{d}{\sqrt{1-\sum_{k\ne j}c_k^2}}\ \ge d . \tag{1}
\]

Suppose \(a<1/2\). Every positive \(b_j\) is then at least \(1/2>a\), so \(W\) closes precisely the axes in its support. Since \(1<\sum b_j^2<5/4\), its positive entries fall into the following complete list. Finite entries are given by their orders \(m\), with entry \(\cos(\pi/m)\).

| Size | Positive entries |
| --- | --- |
| 1 | One dotted entry \(\sqrt{1+a^2}>1\) |
| 2 | \((3,m)\) with \(m\ge7\), or \((4,5)\) |
| 3 | \((3,3,5)\) |

Indeed a dotted entry with any additional positive entry exceeds \(5/4\) in the sum of squares. For a pair of finite entries, \((3,6)\) sums to one, \((4,6)\) to \(5/4\), and two orders at least five exceed \(5/4\). In a triple, \((3,3,4)\) gives one while \((3,3,6)\) and \((3,4,4)\) give \(5/4\). Four positive entries are all order three or give at least \(5/4\). Five positive entries already give at least \(5/4\).

For an axis \(j\) outside this support, let \(U\) close its edge. If \(W\cdot U<0\), then \(ad\ge1/2\) and \(x_j\ge d>1\). Otherwise \(W\cdot U=0\), and some positive \(b_k,c_k\) overlap since \(\sum b_kc_k=ad>0\). Here \(k\ne j\) and \(0<c_k<1\) by (1). This yields

\[
 x_j\ge \frac{d}{\sqrt{1-c_k^2}}
 \ge\frac{b_k}{a}\frac{c_k}{\sqrt{1-c_k^2}}
 \ge \frac{b_k}{\sqrt3\,a}. \tag{2}
\]

The one-entry case gives eight exterior edges with \(x_j>1\), using (2) in the orthogonal case. For \((3,7)\) and \((3,8)\) one has \(a^2\le(\sqrt2-1)/4<3/28\), so all seven exterior edges satisfy \(x_j>\sqrt7/3\). For \((4,5)\) one has \(a^2=(\sqrt5-1)/8<1/6\) and \(b_k\ge1/\sqrt2\), giving all seven \(x_j>1\). Each contradicts the additive inequality.

It remains to handle \((3,m)\) with \(m\ge9\) and \((3,3,5)\). Call the order-three coordinates weak and the remaining coordinate strong. Both cases satisfy

\[
 \frac18<a^2<\frac14,\qquad b_{\mathrm{strong}}^2>3a^2.
\]

For the pair \(b_{\mathrm{strong}}^2=a^2+3/4\), and \(\sin^2(\pi/9)<(22/63)^2<1/8\) gives \(b_{\mathrm{strong}}^2>7/8\). For the triple \(a^2=(\sqrt5-1)/8\), \(b_{\mathrm{strong}}^2=a^2+1/2\).

If an exterior edge has \(x_j<1\), its closer \(U\) is perpendicular to \(W\). It has no overlap in the strong coordinate by (2). At any weak overlap, \(c_k\ge1/\sqrt2\) in the middle inequality of (2) would give \(x_j\ge1/(2a)>1\). Thus each overlap has \(c_k=1/2\). Two weak overlaps would give \(ad\ge1/2\), also impossible. There is exactly one overlap, and \(d=1/(4a)\) satisfies \(1/2<d<1/\sqrt2\).

Two distinct such closing walls \(U,U'\) cannot overlap \(W\) on the same weak coordinate \(k\). Their negative scalar product is

\[
 -U\cdot U'=d^2-\tfrac14-B,\qquad B=\sum_{\ell\ne k}c_\ell c'_\ell .
\]

It is less than \(1/2\) and must thus be zero. But \(B\) is zero or at least \(1/4\), whereas \(0<d^2-1/4<1/4\). Also one such \(U\) cannot close two exterior edges of length \(x<1\). Both closing coordinates would exceed \(d>1/2\), hence be at least \(1/\sqrt2\). Together with the weak overlap at \(k\), the second closing coordinate would bound the denominator of (1) for the first edge by \(1/2\), giving \(x\ge2d>1\).

There is therefore at most one exterior edge with \(x_j<1\) per weak coordinate. For the pair this leaves at least six exterior \(x_j\ge1\). For the triple at least four exterior \(x_j\ge1\), and each of the two original weak edges closed by \(W\) has \(x^2=a^2/(1/4-a^2)>1\). Again six orthogonal edges are too long. This exhausts every \(a<1/2\) and proves the distance bound. It also gives \(x_j\ge1/2\) on every edge by (1).

Equality \(a=1/2\) is impossible as well. First, no coordinate can satisfy \(b_k=a\). Its edge would require a different closer with \(c_k>d\), contradicting \(b_k c_k\le ad\). Thus at \(a=1/2\) there are no simple bonds. The squared entries must sum to \(5/4\), leaving a single dotted entry or the pair \((4,6)\). Indeed three nonzero entries would already contribute \(3/2\), while two orders at least five would exceed \(5/4\). In the single-entry case all eight other lengths have \(x\ge1\) by (1) and (2).

For \((4,6)\), any exterior edge with \(x_j<1\) requires \(W\cdot U=0\). By (2) it may overlap \(W\) only on the order-four coordinate, where \(c_k=1/2\) is required by the middle bound of (2). Consequently \(d=1/\sqrt2\). The squares of the retained coordinates of \(U\) sum to \(1-d^2/x_j^2<1/2\). One contributes \(1/4\), so all others are zero. The axis-\(j\) entry is dotted, since \(c_j^2=1+d^2-1/4=5/4\). Thus each such \(U\) closes only one exterior edge with \(x<1\), and there cannot be two distinct such walls. Their negative product would be \(d^2-1/4=1/4\). At least six of the seven exterior edges then have \(x_j\ge1\). This proves \(a>1/2\) for every nonincident mirror.

## Exclusion of the all-right maximizing vertex

Choose an edge of smallest length, with \(x=\sinh L\). The common tangent comparison at nine orthogonal directions gives \(\tanh L<6/10\), so \(x<3/4\). For completeness, if \(h=\min_i \tanh L_i\) and \(y^2=\sum f_i^2\le s^2<1\), summing the nine comparisons gives

\[
 6y\ge 2\sum f_i\ge h\left(9+y^2-(1-s^2)\sum b_i^2\right)
 \ge h(8+2y^2).
\]

Here the \(b_i\) are the axial projections in the first section. The ratio \(6y/(8+2y^2)\) is strictly increasing up to \(y=1\). [Short orthogonal edge inequality](compact_transverse_extrema.md#a-third-vertex-selected-by-hyperbolic-distance-to-the-diameter-line)

Let \(W\) close the chosen edge, on axis 1. Return to the wall coordinates \(a,b_j\) above. The sum \(S\) of squared entries retained on this edge satisfies

\[
 S=\sum_{k\ne1}b_k^2=1-\frac{a^2}{x^2}<\frac59,\qquad a>\frac12 .
\]

The only possibilities are \(S=0,1/4,1/2\), since the square of an order-five entry already exceeds \(5/9\). If \(S=1/2\), then \(a^2=x^2/2<9/32\) and \(3/4<b_1^2=1/2+a^2<25/32\). There is no such contact between orders six and seven, since \(\sin^2(\pi/7)<(22/49)^2<7/32\). Thus \(S=0\) or \(1/4\). In either case \(b_1>1\).

Suppose \(S=1/4\), with retained simple bond on axis \(k\). Then \(x=2a/\sqrt3\) and \(1/2<a<3\sqrt3/8<1/\sqrt2\). The \(k\)-th edge has a distinct closer \(U\). From \(ad\ge c_k/2\) and (1), \(x_k=d/\sqrt{c_k^2-d^2}\ge1/\sqrt{4a^2-1}>1\). On any other exterior axis \(j\), if \(W\cdot U<0\) then \(x_j\ge d\ge1/(2a)\). If \(U\) is perpendicular to \(W\) and overlaps the dotted coordinate, (2) gives \(x_j\ge b_1/(\sqrt3 a)>1/(2a)\). If \(U\) is perpendicular to \(W\) and overlaps only the simple coordinate, \(d=c_k/(2a)>1/2\) by the wall-height bound. Thus \(c_k>a>1/2\), so it is at least \(1/\sqrt2\), and \(x_j\ge c_k/(2a\sqrt{1-c_k^2})\ge1/(2a)\).

Consequently the sum in the additive inequality is at least \(g(2a/\sqrt3)+8g(1/(2a))\). This is decreasing in \(a\) on this interval by the same logarithmic derivative calculation as before, since \(2a/\sqrt3<3/4<1/(2a)\le1\). At its upper endpoint the value is \(g(3/4)+8g(4/(3\sqrt3))>1\). Indeed \(g(3/4)=1/9\) and \(4/(3\sqrt3)>3/4\). This eliminates \(S=1/4\).

The shortest edge therefore has \(S=0\), \(x=a\), and \(b_1=\sqrt{1+a^2}\). For every other edge, its closer \(U\) either gives \(x_j\ge1/(2a)\) when \(W\cdot U<0\), or \(x_j\ge\sqrt{1+a^2}/(\sqrt3 a)>1/(2a)\) by (2) when \(W\cdot U=0\). If \(a\le3/5\), all eight have \(x_j\ge5/6\), violating the budget since \(g(5/6)>1/8\). Two intervals remain.

### From \(3/5<a\le1/\sqrt2\)

Consider another edge with \(x_j<1\). By (2), \(U\) cannot be perpendicular to \(W\), since \(\sqrt{1+a^2}/(\sqrt3 a)\ge1\). Its contact \(-W\cdot U\) must be \(1/2\), since any larger value gives \(d\ge1/(\sqrt2 a)\ge1\). There is no overlap on coordinate 1, since such an overlap gives \(ad\ge1/2+b_1/2>1\), whereas \(d\le x_j<1\). Therefore

\[
 d=\frac1{2a},\qquad \frac12\le d^2<\frac{25}{36}<\frac1{\sqrt2},\qquad
 \sum_{k\ne j}c_k^2=1-\frac{d^2}{x_j^2}<\frac12 .
\]

Thus \(U\) has at most one positive retained entry, of size \(1/2\). Its own closing entry satisfies \(c_j>\sqrt2 d\ge1\), so is dotted. In particular distinct edges with \(x_j<1\) have distinct closers. Two such closers with disjoint supports would have negative product \(d^2\). This is forbidden by the gap in the contact values if \(d^2>1/2\). At equality they would form a parabolic triangle with \(W\). If their only overlap were a common retained simple entry, their product would be \(d^2-1/4\), strictly between zero and \(1/2\). Hence one of their retained simple entries must meet the other's dotted coordinate.

If there are \(q\) such other edges, every pair requires one such overlap. Each wall has at most one retained simple entry and so can supply this overlap with at most one other wall's dotted coordinate. This gives \(\binom q2\le q\), hence \(q\le3\). At least five of the nine edges have \(x_j\ge1\), and all edges have \(x_j>1/2\). The budget fails since \(5g(1)+4g(1/2)>1\). For example \(g(1)>1/6\) and \(g(1/2)>1/20\).

### From \(1/\sqrt2<a<3/4\)

Consider any other edge with \(x_j<4/5\). If \(U\) were perpendicular to \(W\), (2) would give \(x_j\ge\sqrt{1+a^2}/(\sqrt3a)>5/(3\sqrt3)>4/5\). Any contact greater than \(1/2\) gives \(d\ge1/(\sqrt2a)>4/5\). Thus the contact is \(1/2\), with no overlap on coordinate 1 by the same argument as above. Now

\[
 d=\frac1{2a}<a,\qquad \frac49<d^2<\frac12,\qquad
 \sum_{k\ne j}c_k^2=1-\frac{d^2}{x_j^2}<\frac{11}{36}.
\]

There must be a retained entry, as otherwise \(x_j=d<a=x\) contradicts minimality of the chosen edge. Hence exactly one retained entry equals \(1/2\), and the closing entry is dotted since \(c_j^2=3/4+d^2>1\). Such a closer accounts for only one edge with \(x_j<4/5\). Two distinct such closers would have negative product \(d^2-B\), where the sum \(B\) of spatial coordinate products is zero, \(1/4\), or greater than \(1/2\). The last possibility holds whenever one of the dotted entries meets the other wall's support. Since \(4/9<d^2<1/2\), none gives a permitted product. Thus at most one other edge has \(x_j<4/5\). The seven remaining edges and the minimum \(x>1/\sqrt2\) give total at least \(7g(4/5)+2g(1/\sqrt2)>1\), using \(g(4/5)>3/25\) and \(g(1/\sqrt2)>1/10\).

This excludes the all-right rank-nine maximizing vertex. The argument leaves other spherical links at the maximum open. It is a geometric branch exclusion and supplies no global dimension-nine SDP certificate.
