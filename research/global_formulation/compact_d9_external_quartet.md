# Four marked walls seen from the same diameter endpoint

Let \(p\) be a diameter endpoint with the \(D_9\) link and first opening of the [fixed-nine reduction](compact_d9_opening_rows.md). For a facet with outward unit normal \(w\), write \(d=-p\cdot w\). A facet at \(p\) has \(d=0\). A facet outside its frame has \(d>0\) and its contact vector \(c_i=-n_i\cdot w\) with all nine incident normals is nonnegative. Write \(C\) for the inverse of the unit \(D_9\) Gram. Projecting \(w\) to \(p^\perp\) gives \(d^2+1=c^TCc\).

## A height gap for pairs

The pure first opposite \(w_1\) has a single dotted contact of size \(1/y_1\) at the long tip, where \(7/8\le y_1<1\). Since the inverse diagonal there is two, \(d^2=2/y_1^2-1>1\). Every other external wall contacts the retained \(D_8\). Indeed a wall perpendicular to that frame would contain the projection of a point of its facet to the edge. The projection stays in the chamber by inverse positivity and acuteness, and the two ends of the edge account for both its exterior walls by simplicity. For every wall contacting the retained diagram, its squared spatial projection on the span of that diagram is at least \(4\cos^2(\pi/5)=\varphi^2\). This bound applies to every exterior facet of the chamber at this particular \(D_9\) diameter endpoint. It follows that \(d^2\ge\varphi^2-1=\varphi\). [Retained-edge calculation](compact_walls/joint_returns.md#a-disjoint-opening-at-the-long-tip-of-d_9)

Consequently all positive heights exceed one, and at most one wall can have height in \((0,\sqrt\varphi)\). A quadratic inequality for the scaled heights \(s=-rp\cdot w,\ t=-rp\cdot w'\) of any two distinct facets is

\[
 s^2+t^2-\tfrac{127}{100}r(s+t)+10^6(s-t)^2\ge0.
\]

Divide by \(r^2\) and put \(x=s/r,\ y=t/r,\ H=127/100\). If \(x(x-H)\) and \(y(y-H)\) are both nonnegative the assertion follows. Otherwise, say \(0<x<H\). Either \(y=0\) or \(y\ge\sqrt\varphi>1271/1000\), since there is only one exceptional facet. Hence \(|x-y|\ge1/1000\). Both scalar quadratics together are bounded below by \(-H^2/2>-1\), proving the row. It holds for arbitrary pairs of differently numbered facets at the selected vertex, including shared facets and pairs joined by a bond. It uses second moments of \(r,s,t\). Any pair with identical deterministic positive height \(d<127/100\) violates the row. For the rotated repair, four marked normals have the same deterministic height \(d=(760760000/402008107)(4000/399)t\). In that expression \(t\) is the time parameter in the [radius repair](../../scripts/repair_compact_transverse_mark_time.py).

## Larger rational heights

Suppose \(d\) is positive and rational. If all \(c_i\) are finite Coxeter contacts, every \(2c_i\) is an algebraic integer since it is the sum of a root of unity and its inverse, or zero. The matrix \(2C\) has integral entries. Therefore \(8(d^2+1)=(2c)^T(2C)(2c)\) is a rational algebraic integer. A reduced rational \(d\) must have denominator one or two. At any other rational height every external wall must have a dotted contact. This is a pointwise implication for a deterministic rational height.

Four pairwise orthogonal distinct walls at the same positive height have spatial projections of norm squared \(1+d^2\) and mutual scalar products \(d^2\). Hence all six differences have squared length two. The [quartet checker](../../scripts/check_compact_d9_external_quartet.py) encloses their nine nonnegative contact coordinates on a rational grid. It includes zero, every finite Coxeter cosine, and every dotted distance allowed by \(c^TCc\le1+d_{\max}^2\). Each box is tested against the height interval and retained-edge condition. In the standard simple-root realization the coordinates of \(\sqrt2\) times a projected spatial vector, up to overall sign, are

\[
 2\sum_{j=i}^6 c_j+c_7+c_8\quad (0\le i\le7),
 \qquad c_8-c_7.
\]

The sum is empty for \(i=7\). The checker bounds the difference in each of these coordinates, tests all six squared lengths and the common height interval, and requires a clique of four boxes. Each single box has squared diameter strictly less than two in physical units. The optional dotted branch has the additional rationality premise above. A surviving clique represents intervals that require further constraints.

## From the quartet test to an affine moment inequality

For walls at distinct positive heights \(d_i,d_j\) with zero Gram product, their spatial components at \(p\) satisfy
\[
 \|u_i-u_j\|^2=2+(d_i-d_j)^2.
\]
The checker's width parameter \(\delta\) allows the squared distance to range from \(2\) to \(2+\delta^2\). For heights in \([0,B]\) differing by at most \(\delta\), their squared norms differ by at most \(2B\delta\). Both enlargements are used in its pair test. Every realization lies in a four-clique because all six measurements concern the same four vectors.

For \(B=247/100,\ H=123/50,\ \delta=1/1000\), a zero-clique certificate on that enlarged search implies the following quadratic inequality. Let \(l_i=-rp\cdot w_i\) for any four distinct marked facets and \(C_{ij}=-w_i\cdot w_j\) for \(i<j\). Write \(\bar l=(l_1+l_2+l_3+l_4)/4\). Then
\[
 (\bar l-r/4)(\bar l-Hr)
 +2{,}000{,}000\sum_{i<j}\big((l_i-l_j)^2+C_{ij}^2\big)\ \ge 0.
\]

The first term is bounded below by \(-(H-1/4)^2r^2/4>-2r^2\). If it is negative and all six height differences have absolute value below \(\delta r\), all four unscaled heights are in \((1/4-\delta,H+\delta)\subset(0,B)\). They would have to form a four-clique if all the walls were mutually orthogonal. Hence either a height difference pays at least \(2r^2\) or a nonzero Coxeter Gram magnitude \(\ge1/2\) pays at least \(2r^2\) using \(r\le1\). This proof also applies at an arbitrary \(D_9\) vertex if the checker omits the retained-edge filter. Each term is affine in the second moments. At the original mark the [elementary external height bound](compact_diameter_pair.md#heights-of-external-walls) excludes every common deterministic height strictly between zero and \(7/20\), covering the lower endpoint of the displayed product.

A variant covers the entire interval \(0<d<H\) with one row:
\[
 \sum_i(l_i^2-Hrl_i)
 +7{,}000{,}000\sum_{i<j}(l_i-l_j)^2
 +28\sum_{i<j} C_{ij}^2\ \ge0 .
\]
The sum of unpenalized terms is at least \(-H^2r^2>-7r^2\). A spread of \(\delta r\) or a nonzero bond pays at least \(7r^2\). Otherwise, if any unpenalized term is negative then its unscaled height lies between zero and \(H\) and is at least \(7/20\). Every one of the four heights is therefore positive and below \(B\), triggering the same quartet test.

For the entire time repair at \(r=1/10000\) with the rotated \(D_6+3A_1\) marked frame, let \(a=b,\ t^2=a^2-r,\ t>0\). Its squared tube radius satisfies
\[
 (1-r^2)\sinh^2 R=2a^2(1/r-1)-1+r^2.
\]
The marked-link [upper bound \(\sinh^2R<302\)](compact_d6_singleton_cycle_review.md) yields \(t^2<r(301+303r)/2\). Each of the four mutually orthogonal facets numbered \(0,2,4,5\) has deterministic common height \(d<20t\). Thus \(0<d^2<3010303/500000<(123/50)^2\). Larger times already violate the marked radius bound. These conclusions concern this entire fixed-orientation family, with no assumption that its time parameter is rational.
