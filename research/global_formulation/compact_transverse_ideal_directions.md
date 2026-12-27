# Two ideal directions at a vertex farthest from a geodesic

Let \(v\) be a vertex of a compact hyperbolic Coxeter polytope farthest from a complete geodesic. Let \(p_+,p_-\) be the two unit tangent directions at \(v\) to the ideal endpoints of that geodesic. In the notation of the [transverse comparison](compact_transverse_extrema.md#a-third-vertex-selected-by-hyperbolic-distance-to-the-diameter-line), they equal \(F\pm\sqrt{1-\lVert F\rVert^2}\,e\). Indeed, writing \(v=\cosh R\,z+\sinh R\,w\), where \(z\) is the foot on the line, the ideal tangents are \((z\pm e)/\cosh R-v=-\tanh R\,N\pm e/\cosh R\).

For an actual edge with length \(L\) and unit direction \(u\), put \(A=p_+\cdot u\) and \(B=p_-\cdot u\). The original cap states
\[
 \tanh L\,(1+AB)\le A+B.
\]
Since \(v\) has positive transverse distance in a full-dimensional chamber of dimension at least two, \(p_+,p_-\) are not antipodal, so \(1+AB>0\). The function \((A+B)/(1+AB)\) is increasing in each argument on its domain. With \(m=\max(A,B)\) one therefore has
\[
 \tanh L\le\frac{2m}{1+m^2},\qquad
 \max(p_+\cdot u,p_-\cdot u)\ge\tanh(L/2).
\]
Each actual edge therefore makes a projection at least \(\tanh(L/2)\) toward one of the **same two ideal endpoints**.

In the [pure singleton collar](compact_short_edge_collar.md#eight-remaining-directions-at-a-maximum-in-dimension-nine), if \(h=\sinh L_i\), every other edge has \(\sinh L_j\ge1/(2h)\). Each therefore has projection to one of these two directions at least \(1/(\sqrt{1+4h^2}+2h)\). Let \(D\) be the certified two-class capacity for the rank-eight complement, recorded as `two_cover_capacity` by the [Gram checker](../../scripts/check_compact_short_edge_collar_grams.py). For any assignment to the two ideal dots, one class has capacity at least \(D\). Its weights test this common unit vector and yield
\[
  h\ge\frac{D-1}{4\sqrt D}.
\]
All certificates recorded by the checker can thus be inserted directly in this sharper comparison. The whole-capacity lower bound and the \(21/100\) truncation for edges whose closing normal is impure continue to apply. In particular, if \(D\ge3\), then \(h\ge1/(2\sqrt3)\), and every axis at that transverse maximum has \(\tanh L_i\ge21/100\).

## A hand bound covering every rank-eight complement

Every spherical rank-eight complement contains three axes with pairwise inner products at most \(19/20\). The following choices include every arbitrarily labeled dihedral component.

- For three or more components, take one direction in each of three components.
- For two components, take any one direction in the smaller component and two in the larger, which has rank at least four. In \(A_r\) the extreme tips have product \(1/r\). In \(B_r,D_r\) the long-end and last or spin tip have product \(1/\sqrt r\). The tips on the two longest arms in \(E_6,E_7\) have products \(1/2,1/\sqrt3\). The two ends in \(F_4,H_4\) have squared products \(1/2,(7+3\sqrt5)/16\), both smaller than \((19/20)^2\). For a four-node path with successive cosine weights \(a,b,c\), this squared product is \(a^2b^2c^2/[(1-a^2-b^2)(1-b^2-c^2)]\).
- A single rank-eight component is \(A_8,B_8,D_8\) or \(E_8\). In the first three take the first, third and last fundamental-weight rays, numbering the chain from its long end and using one spin tip for \(D_8\). In \(A_8\) the products for \(k<l\) are \(\sqrt{k(9-l)/(l(9-k))}\), and in the indicated \(B_8,D_8\) triple they are \(\sqrt{k/l}\). All three are at most \(\sqrt{3/8}\). For \(E_8\), use the tips of the three arms of lengths \(4,2,1\). In the inverse Cartan Gram the three diagonal entries are \(2,4,8\) and the off-diagonal entries are \(2,3,5\). The correlations are \(1/\sqrt2,3/4,5/\sqrt{32}\). To verify the exceptional-type entries, for arm lengths \(a,b,c\) the central inverse diagonal is \(H=(2-\sum_l l/(l+1))^{-1}\). The inverse diagonal at an arm tip of length \(l\) is \(l/(l+1)+H/(l+1)^2\), and distinct tip pairs have inverse entries \(H/[(l+1)(l'+1)]\). This is the Schur complement of the three Cartan path blocks.

Two of the three chosen directions share a cap. From the [two-cap distance bound](compact_short_edge_collar.md#eight-remaining-directions-at-a-maximum-in-dimension-nine) one obtains \(h\ge(1-19/20)/8=1/160\) for every pure edge. Every edge of every transverse maximum in dimension nine therefore satisfies \(\tanh L>1/161\). The Gram calculation retains more of the same directions and yields stronger link-specific bounds.
