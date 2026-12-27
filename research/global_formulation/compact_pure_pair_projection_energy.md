# The projection cost of two perpendicular closing walls

Let \(v\) be a vertex farthest from a complete line in a compact hyperbolic Coxeter chamber. Let \(p,q\) be its two ideal endpoints in the Klein chart centered at \(v\), both Euclidean unit vectors. Put \(F=(p+q)/2\), \(D=(p-q)/2\). For a tangent subspace \(U\) define the additive quantity
\[
 B(U)=\|\operatorname{proj}_U F\|^2+\tfrac32\|\operatorname{proj}_U D\|^2.
\]
Suppose two incident edges are orthogonal and have closing normals \(s_iv+\sqrt{1+s_i^2}\,d_i\) along their respective outgoing unit tangents \(d_i\), where \(s_i=\sinh L_i\). If \(s_1s_2\ge1/\sqrt2\), then
\[
             B(\operatorname{span}(d_1,d_2))\ge\sqrt2-1.
\]
Consequently **any triple of mutually orthogonal edges with perpendicular closing walls costs strictly more than \(\sqrt2-1\)** on its span. The result applies in every dimension admitting such a triple. It requires neither a chosen diagram on the complement nor an upper bound on the diameter. Here perpendicular means that each closing wall is perpendicular to its own edge.

For the proof suppose \(B(U)=B\le b=\sqrt2-1\). A compulsory point \(x=\rho e\) with \(e\) unit in \(U\) satisfies the [tube inequality](compact_stencil_actual_line.md). Set \(f=F\cdot e\), \(d=D\cdot e\). Then
\[
   \rho(1+f^2-d^2)\le 2 f,\qquad
   0\le f\le\sqrt B,\qquad d^2\le\tfrac23(B-f^2).
\]
The denominator is positive. The ratio \(2 f/(1-2B/3+5 f^2/3)\) is increasing for \(0\le f\le\sqrt B\) because \(B\le b<3/7\). Hence \(\rho\le 2\sqrt B/(1+B)\). Applying this on each edge separately gives \(s_i\le 2\sqrt{B_i}/(1-B_i)\), where \(B_i=B(\mathbb R d_i)\). For \(U=\operatorname{span}(d_1,d_2)\) and \(c=s_1s_2\), orthogonality gives
\[
 c\le\frac{4\sqrt{B_1B_2}}{(1-B_1)(1-B_2)}
   \le\frac{2B}{1-B}\le\sqrt2 .
\]

Write \(t_i=\tanh L_i\), \(y=t_1d_1+t_2d_2\), \(R=\|y\|^2\). The point \(x=y/\max(1,R)\) is compulsory. Indeed the coefficients of \(v\) and the two closing normals in the [clipped-box construction](compact_pure_axes_boxes.md) are nonnegative, which checks every other wall. The coordinate upper bounds check the two closing walls themselves. If \(R=1\), the same construction gives an ideal ray, already contrary to compactness. Otherwise
\[
 R=1+\frac{c^2-1}{(1+s_1^2)(1+s_2^2)},\qquad
 \|x\|^2=\min(R,R^{-1}).
\]
The denominator in the first identity is at least \((1+c)^2\). For \(1/\sqrt2\le c\le1\) this gives \(\|x\|^2\ge 2c/(1+c)\ge2b\). For \(1<c\le\sqrt2\) it gives \(\|x\|^2\ge (1+c)/(2c)\ge (1+1/\sqrt2)/2>2b\). But if \(B<b\), the tube bound gives \(\|x\|^2<4b/(1+b)^2=2b\). This proves the pair claim.

In a triple all three products \(s_i s_j\) are positive Gram magnitudes between distinct closing walls. Each is at least one half. If all three equal one half, the three walls form the parabolic diagram \(\widetilde A_2\), impossible in a compact chamber. Thus at least one pair has product at least \(1/\sqrt2\). The remaining edge has positive length, and the single-edge tube inequality forces it to have positive projection cost. Additivity gives the strict triple bound.

## Application with arbitrary singleton orientation

Consider the saved central \(D_6+3A_1\) data with the \(D_6\) coordinate sums held fixed and the three singleton directions allowed to vary. At an actual mark with these data, the two scaled finite endpoint vectors are \(av+U,av+V\). Their squared norms are \(-r^2\) and their inner product is \(-r\). Thus their two null linear combinations give
\[
 F=(U+V)/(2a),\qquad D=\sqrt{(1+r)/(1-r)}\,(U-V)/(2a).
\]
In particular \(\|D\|^2=2r(1+r)/(2a)^2\). Let \(S_D\) be the six coefficients of \(U+V\) on the negatives of the old \(D_6\) normals, with Gram matrix \(G_D\). Since \(\|U+V\|^2=(2a)^2-2r(1+r)\), the singleton span \(W\) obeys
\[
 B(W)\le 1+\frac{r(1+r)- S_D^tG_D S_D}{(2a)^2}.
\]
The [exact checker](../../scripts/check_compact_pure_pair_projection_energy.py) reads the original first and second moments and verifies zero variance of the Gram entries, the two times, \(r\) and each \(D_6\) coordinate sum. In any genuine representing measure these quantities would therefore be constant almost surely. Their values force the displayed upper bound below \(.406\). This excludes three pure singleton edges throughout this central marked family, even after arbitrary changes to the singleton directions that preserve these data. Marks with mixed closing walls need separate comparisons.
