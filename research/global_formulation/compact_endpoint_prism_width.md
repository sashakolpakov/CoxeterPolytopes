# How wide is the chamber at a shared-wall diameter endpoint?

Let \(L=pq\) denote the complete line through the marked diameter endpoints and let \(R\) be the largest distance of any chamber vertex from \(L\). Convexity of the metric tube implies the same upper bound for every point in the chamber. At \(p\) write the tangent to \(L\) as \(e\), of Euclidean norm one in \(p^\perp\). For a chamber point \(Y=T p+X\), the hyperboloid distance formula gives
\[
 \sinh^2 d(Y,L)=\|X\|^2-(e\cdot X)^2.
\]
The same unit vector must therefore fit all the points of the shared-wall prism and its outward edges. The prism supplies eighteen compulsory chamber points on each of the two possible labels. They are the endpoint \(p\), the five other prism vertices and twelve endpoints of certified edge subsegments. Their construction checks containment against every possible further wall. [Prism and edge proof](compact_shared_wall_prism_edges.md)

## A two-point bound valid for every axis

For two spatial vectors \(X,Y\) of compulsory points set \(x=X\cdot X,\ y=Y\cdot Y,\ z=X\cdot Y\). Then
\[
                    \sinh^2 R\ \ge\ \frac{xy-z^2}{x+y+2|z|}.
\]
If the two nonzero vectors are linearly dependent the numerator is zero. Otherwise project \(e\) into their plane and normalize its projection to a unit vector \(t\). When the projection vanishes take any unit vector in the plane. The normal component of either vector relative to \(t\) is at most its normal component relative to the original \(e\). Take a unit normal \(n\) to \(t\) in this plane. Then
\[
 |\det(X,Y)|\le \sinh R\,(|t\cdot X|+|t\cdot Y|)
             \le \sinh R\,\max(\|X+Y\|,\|X-Y\|).
\]
Squaring proves the comparison. For each label \(m=4,5\), the checker evaluates every pair of nonzero points and takes the largest certified rational lower bound \(c_m\). The checker certifies the rational floors by multiplication against a positive denominator with 256-bit outward interval arithmetic. The input permits additional chamber walls and any transverse link type or numbering.

## Coupling the two marks in the fixed-nine model

Select an endpoint uniformly from the two marked ends, as in the diameter-pair lift. Both endpoints give the same line and the same maximal radius. Let \(I_m\) indicate that the selected endpoint is \(D_9\) with a shared second/third closer of label \(m\). Its expectation is the retained coordinate \(a_m\). All other endpoint types and patterns lie in the complement. The previous marked moments include \(B=\mathbb E[tt^\top]\) for \(t=(1,u,W)\), where \(u=\operatorname{sech}^2\Delta\), \(W=(1-u)\sinh^2 R\). [Diameter-pair lift](compact_diameter_pair.md) · [Transverse mark](compact_diameter_transverse_mark.md)

Add two symmetric matrices \(B_m=\mathbb E[I_m tt^\top]\), fixing their upper-left entries to \(a_m\). Require
\[
 B_4\succeq0,\quad B_5\succeq0,\quad B-B_4-B_5\succeq0,\qquad
 (B_m)_{13}+c_m(B_m)_{12}-c_m a_m\ge0\quad(m=4,5).
\]
The three positive semidefinite conditions follow by integrating squares on the three disjoint events. The two scalar inequalities integrate the pointwise bound \(W\ge c_m(1-u)\) on the corresponding event. The construction takes ten new coordinates and preserves every previous coordinate and all 26 intrinsic potentials. A chamber whose endpoints both avoid the shared closer contributes only to the complementary matrix.

If the supplied full point has \(B=tt^\top\) of rank one with \(t_1=1\), positivity forces \(B_m=a_m tt^\top\). Indeed vectors in the kernel of \(B\) kill every positive semidefinite summand. Thus for such a point each scalar slack is exactly \(a_m(W-c_m(1-u))\). A negative value proves that no extension to the new constraints exists. In a general moment solution the three matrices can have higher rank.
