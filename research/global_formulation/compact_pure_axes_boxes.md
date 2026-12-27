# Common-line comparison for any lengths on several pure singleton edges

At a transverse maximum of a compact hyperbolic Coxeter polytope in dimension nine, suppose a named group of \(k\) isolated singleton axes has perpendicular closing walls. In the Klein chart of the vertex \(v\), write \(e_i\) for their orthonormal inward unit directions, \(t_i=\tanh L_i\), \(s_i=\sinh L_i\), and \(c_i=\cosh L_i\). The unit closing normals are \(w_i=s_iv+c_i e_i\). The remaining spherical factors and all other walls are unrestricted.

Every timelike point represented by \(v+x\), where \(x=\sum x_i e_i\) and
\[
 0\le x_i\le t_i,\qquad \sum t_i x_i\le1,
\]
belongs to the chamber. The closing and incident walls satisfy their inequalities explicitly. For every other wall use \(v+x=(1-\sum t_i x_i)v+\sum_i(x_i/c_i)w_i\) and the nonpositive mutual products of chamber normals. Moreover \(\|x\|^2\le\sum t_i x_i\le1\); if a test point is null, scalar multiples approaching it from inside give the same limiting Klein comparison. The bound at a maximum among the vertices bounds every chamber point. Along a geodesic segment a future unit point is a combination of its two ends with nonnegative coefficients summing to at most one; taking the norm of the projection perpendicular to the line proves the assertion. This includes compulsory points in two-faces whose entering walls are ultraparallel.

For a trial shape \(y=(y_1,\ldots,y_n)\) in any block of \(n\) axes, suppose that all coordinate permutations are compulsory. Write \(Q=\sum y_i^2\) and \(S=\sum y_i>0\). Give the permutations equal weights of total mass \(n\beta/S^2\), where \(0\le\beta\le1\). Their second moment \(A\) and first moment \(b\), in the sense of the [line obstruction](compact_stencil_actual_line.md), satisfy
\[
 \lambda_{\max}(A)=\beta,\quad
 \operatorname{tr}(A)=n\beta Q/S^2,\qquad
 b^\top(I+A)^{-1}b=\frac{n\beta^2}{(1+\beta)S^2}.
\]
Indeed the symmetric matrix \(A\) has nonnegative entries and all row sums equal \(\beta\); \(b\) is constant on the block. Contributions on disjoint blocks add. Thus an actual transverse maximum requires the sum of block values \(n[\beta Q-\beta^2/(1+\beta)]/S^2\) to be at most one. One more edge in the orthogonal complement is available in rank nine when \(k\le8\). The [short-edge collar](compact_short_edge_collar.md) for a pure edge of length \(L_{\min}\) gives \(\sinh L_{\rm other}\ge1/(2\sinh L_{\min})\), without any shortness hypothesis. Hence this direction supplies a single compulsory point of squared Klein length at least \((1-t_{\min}^2)/(1+3t_{\min}^2)\).

The [cover checker](../../scripts/check_compact_pure_axes_boxes.py) sorts the positive lengths and dyadically subdivides the entire ordered cube, allowing the endpoints zero and one in its enclosures. In a block \(\ell\le t_i\le h\) it tries each \(m\)-coordinate shape with equal positive coordinates \(a=\min(\ell,1/(mh))\). Whenever \(a=\ell\), it also tries appending the largest remaining coordinate up to \(\ell\) allowed by \(hS\le1\). The dual coefficient is chosen from a rational grid and each contribution rounded down. A dynamic program compares contiguous partitions of the sorted axes. Independently, each product \(s_i s_j\) of two distinct pure axes must be a positive finite Coxeter cosine or exceed one. The squares of all such products lie in \(\{1/4,1/2,3/4\}\cup[13/20,2/3]\cup[4/5,\infty)\); for the last range, \(\cos^2(\pi/7)>4/5\) follows from \(\cos(\pi/7)\ge1-(22/49)^2/2\). A triple of mandatory simple bonds is parabolic and impossible in a compact chamber. Every uneliminated box is recorded with its common dyadic denominator.
