# The distance to one actual line at the 24 comparison vertices

Use the [twenty-four points](compact_stencil_ideal_caps.md) of the sixteen-wall configuration in the Klein chart centered at its original vertex \(v\). Denote their tangent-space Klein vectors by \(x_j\), with metric the inverse incident Gram \(C\). Any two distinct, nonantipodal unit directions \(p,q\) determine a complete hyperbolic line with ideal endpoints \(v+p,v+q\). At the comparison vertex \(y=c(v+x)\), \(c=(1-\lVert x\rVert^2)^{-1/2}\), its squared hyperbolic cosine of the distance to this line divided by that at \(v\) equals
\[
 c^2(1-p\cdot x)(1-q\cdot x).
\]
Indeed, for two future null vectors \(a,b\) representing the line endpoints, the squared hyperbolic cosine of the distance from a future unit \(y\) is \(2(a\cdot y)(b\cdot y)/(-a\cdot b)\). Orthogonal projection onto the Lorentz plane of \(a,b\) gives this identity. Consequently the comparison requires
\[
  (p+q)\cdot x_j-\lVert x_j\rVert^2-(p\cdot x_j)(q\cdot x_j)\ge0
\]
on every one of the 24 points. A strict positive witness exhibits one line making \(v\) the unique farthest vertex among these 25 points. Further vertices of a possible completion and whether that line passes through diameter endpoints are separate conditions.

For an exclusion test put \(F=(p+q)/2\), \(D=(p-q)/2\). Then \(\lVert F\rVert^2+\lVert D\rVert^2=1\). In orthonormal coordinates, a nonnegative weighted sum of the comparisons gives
\[
 \operatorname{tr}A\le 2F\cdot b-F^\top A F+D^\top A D,
 \qquad A=\sum_j\lambda_j x_jx_j^\top,\qquad b=\sum_j\lambda_jx_j.
\]
If \(A\preceq I\), the right side is at most \(1+2F\cdot b-F^\top(I+A)F\le1+b^\top(I+A)^{-1}b\). A strictly positive difference between the trace and this upper bound would exclude every line.

The [bounded checker](../../scripts/check_compact_stencil_actual_line.py) tries unit directions then, if needed, nonnegative weights. Numerical optimization supplies proposals. The direct verification normalizes two integer vectors with the exact Gram metric, checks the two resulting endpoints are distinct and nonantipodal, and checks all 24 strict signs in outward arithmetic. The weight verification uses rational weights, positive interval elimination pivots for the Gram-congruent Loewner difference, and an outward bound for the trace gap. Either certificate, or the absence of a verified decision in the specified attempts, is recorded explicitly.
