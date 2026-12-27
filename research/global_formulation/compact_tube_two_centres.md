# Two ordinary farthest-point comparisons at a transverse maximum

Let \(v\) be a vertex farthest from a fixed complete geodesic in a compact hyperbolic Coxeter chamber. The geodesic can be the line of a diameter. Suppose \(R=d(v,\text{line})>0\), as holds for the positive maximum in a full-dimensional chamber. Each actual comparison point \(x_i\) in the chamber has Lorentz decomposition \(x_i=T_i v+H_i\), with \(H_i\in v^\perp\), \(T_i=\cosh d(v,x_i)\). Throughout take \(x_i\ne v\). This argument treats every collection of comparisons at the same \(v\), with any spherical link there. [Geometry of the transverse maximum](compact_transverse_extrema.md)

## Partitioning the comparisons

Write \(v=\cosh R\,z+\sinh R\,w\), where \(z\) is the foot on the line and \(w\) is transverse. Let \(F\) be its inward radial unit tangent times \(\tanh R\), and \(e\) a unit tangent to the line at \(z\). Thus \(F,e\in v^\perp\), \(F\cdot e=0\) and \(z=\cosh R(v+F)\). The unit directions \(d_\pm=F\pm\operatorname{sech}R\,e\) point toward the two ideal ends of the line. For each \(x_i\), the inequality \(d(x_i,\text{line})\le R\) gives
\[
 (T_i-H_i\cdot d_+)(T_i-H_i\cdot d_-)\le1.
\]
In fact \(\cosh^2d(x_i,\text{line})=(x_i\cdot z)^2-(x_i\cdot e)^2\); division by \(\cosh^2 R\) gives the displayed product. Both factors are strictly positive.

Put indices with \(H_i\cdot e\ge0\) in the positive class, those with \(H_i\cdot e\le0\) in the negative class, and include ties in both. In either class its designated \(d_\pm\) gives the smaller factor and satisfies \(d_\pm\cdot H_i\ge T_i-1\). This inequality is strict if \(H_i\cdot e\ne0\), because the two factors then differ. For any finite list one may move each \(d_\pm\) a sufficiently small distance toward \(F\) while preserving all these inequalities. The ties are preserved exactly. The resulting two vectors \(y_\pm\) have norm strictly less than one. They are the Klein tangent coordinates of two finite centres on the line: in this chart its points have coordinates \(F+\operatorname{sech}R\,\tanh t\,e\) for \(-\infty<t<\infty\).

Thus **each class simultaneously passes the ordinary finite-centre test** \(y_\pm\cdot H_i\ge T_i-1\) for its own single centre. This includes equality obstructions: an ordinary certificate requiring the centre to have norm at least one excludes a monochromatic set. Given a family of ordinary obstruction supports, put its comparisons at the vertices of a hypergraph and its supports at the hyperedges. Every hyperedge must have comparison vectors strictly on both sides of the *same* hyperplane \(H\cdot e=0\). In particular the hypergraph admits a two-colouring with no monochromatic hyperedge. This test by itself does not require that the two centres belong to the chamber. [Ordinary finite-centre criterion](compact_diameter_farthest_vertex_cone.md)

## Pair comparisons using only the three mutual distances

Define \(D(x,y)=\sqrt{\cosh d(x,y)-1}\). Join indices \(i,j\) when
\[
                  D(x_i,x_j)\ \ge\ D(v,x_i)+D(v,x_j).
\]
Then the graph is bipartite at every transverse maximum. Indeed for \(u_i=H_i/\sinh d(v,x_i)\), \(k_i=\tanh(d(v,x_i)/2)\), the centre comparison is \(y\cdot u_i\ge k_i\). For a centre of norm strictly below one, these two comparisons hold precisely when the open caps on the unit sphere with centres \(u_i,u_j\) and angular radii \(\arccos k_i,\arccos k_j\) intersect. The angular separation must be strictly less than the sum of those radii. Hence the pair is an obstruction precisely when
\[
 u_i\cdot u_j\le k_i k_j-\sqrt{(1-k_i^2)(1-k_j^2)} .
\]
Multiply by \(\sqrt{(T_i^2-1)(T_j^2-1)}\) and use \(\cosh d(x_i,x_j)=T_iT_j-H_i\cdot H_j\). The obstruction becomes
\(\cosh d(x_i,x_j)-1\ge(\sqrt{T_i-1}+\sqrt{T_j-1})^2\), as claimed. An odd cycle is therefore a certificate excluding \(v\) for *every* choice of geodesic line. The conclusion also applies when the comparison points are only known to be no farther from the line than \(v\).

### The 26-wall silver corner and its two reflections

Among the 32 finite vertices of the 26-wall silver corner, 15 admit a certified odd cycle using only these same 32 vertices. Consider, for example, the marked vertex with incidence mask `0x3fe`. The three witnesses `0x80ff`, `0x2811d5` and `0x20007f4` form a triangle. In that cyclic order the lower bounds for \(D(x_i,x_j)-D(v,x_i)-D(v,x_j)\) are \(1.640,0.040,2.124\). Whatever line one chooses, at least one of those three vertices is strictly farther from it than the marked vertex. Each exclusion persists in a Coxeter completion retaining its four vertices.

Using all 64 finite vertices in either of the two reflected 52-wall chambers excludes 23 of the 32 vertices on each half, or 46 vertices in all. At the original marked \(D_9\) vertex `0x1ff`, take its two near-side witnesses `0xdf3` and `0x41bf` and the reflected `0x1ff`. In that order their three margins exceed \(1.735,70.438,12.435\) for the atomic reflection and \(1.735,67.519,7.710\) for the radial projection of the mean. The inequalities use certified positive lower endpoints of interval arithmetic. Reflection supplies the identical certificates on the other side. This strengthens the earlier ordinary-centre obstruction at that vertex to one valid for *every axis*. These finite configurations do not exhaust the possible geometry of an arbitrary dimension-nine chamber. [All witnesses](../../results/compact_tube_two_centres_20261226.json) · [Checker](../../scripts/check_compact_tube_two_centres.py) · [Bounded run](../../results/compact_tube_two_centres_run_20261226.json)

Explicit geodesics also certify positive instances on these finite convex hulls. Five marks in the 26-wall corner and three marks on each half in both 52-wall configurations are strict maxima for some line. For instance, in the atomic configuration take the line through the near-side `0x5fb` and the far-side `0x1ff`. The near-side `0x10040bf` exceeds every other finite vertex by more than \(26.31\) in squared distance cosine to that line. For a line through actual \(a,b\), with \(s=-a\cdot b\) and \(c_{xa}=-x\cdot a\), this squared cosine is \((2s c_{xa}c_{xb}-c_{xa}^2-c_{xb}^2)/(s^2-1)\). The product test also supplies axes with ends directed toward specified vertices. A bound at all finitely many points extends to their convex hull because the tube about a geodesic is convex. The axes here are allowed to vary freely. Every finite set has at least one maximum for any selected axis; additional forced comparisons beyond that set are needed to exclude a mark that actually attains such a maximum. [Certified axes and margins](../../results/compact_tube_possible_maxima_20261226.json) · [Checker](../../scripts/check_compact_tube_possible_maxima.py) · [Bounded run](../../results/compact_tube_possible_maxima_run_20261226.json)

Two additional silver marks, `0x5fd` and `0x7fc`, are excluded on the single 26-wall configuration by their forced colour classes. At either mark, paths of pair conflicts force `0x80ff`, `0x1017f`, `0x2811d5` and `0x3811d1` to have the same colour. Write \(P_i=H_i/(T_i-1)\). A finite centre \(y\) for that colour would have \(y\cdot P_i\ge1\) for all four points and \(\|y\|<1\), forcing every convex combination of their \(P_i\) to have norm greater than one. Normalize the integer weights \((236384398,229884230,55830055,477901316)\) by their sum at the first mark. The resulting vector has squared norm less than \(1-0.00517\). At the second mark the normalized weights \((237387490,226371345,59342941,476898224)\) give squared norm less than \(1-0.00212\). Thus a colour class can also fail when its pair-conflict graph contains no odd cycle. Together the tests exclude 17 of 32 marks on the single half, certify five as possible, and leave ten undecided. On each reflected configuration they exclude 46 of 64, certify six as possible, and leave twelve undecided. [Pair paths and certified weights](../../results/compact_tube_forced_colours_20261226.json) · [Checker](../../scripts/check_compact_tube_forced_colours.py) · [Bounded run](../../results/compact_tube_forced_colours_run_20261226.json)

## A single tangent vector for all comparisons at a Coxeter vertex

Let \(u_j\) be the nine unit edge directions at the selected vertex \(v\), let \(U\) have those directions as columns in an orthonormal tangent frame, and write \(K=U^\top U\). The off-diagonal entries of \(K^{-1}\) are nonpositive. Indeed the edge basis is dual, up to positive rescaling and a common minus sign, to the outward normals of the spherical link. Their Gram matrix has nonpositive off-diagonals.

Define the linear map \(A u=(F\cdot u,\sqrt{1-\|F\|^2}\,e\cdot u)\). Put \(z_j=\|A u_j\|\) and \(w=U^{-\top}z\). Then
\[
\|w\|^2=z^\top K^{-1}z\le
\sum_{j,k}(K^{-1})_{jk}\langle A u_j,A u_k\rangle
=\operatorname{tr}(AA^\top)=1 .
\]
The inequality follows from Cauchy–Schwarz and the signs of the off-diagonal coefficients. For an irreducible link the inequality is strict. The edge comparison gives \(F\cdot u_j>0\) for each \(j\). Equality would force the nonzero vectors \(A u_j\) to be positive multiples of each other along every bond, hence on the entire connected diagram. They span the image of \(A\), which has rank two since \(0<\|F\|<1\) and \(e\perp F\).

Every direction from \(v\) to another chamber point has \(u=Uc\) for some \(c\ge0\), since the nine edges span its tangent cone. The triangle inequality gives \(w\cdot u=z^\top c\ge\|A u\|\). The pointwise lower bound from the [edge comparison](compact_transverse_orthogonal_edges.md) applies to *any* such point \(x=T v+H\) satisfying \(d(x,\mathrm{line})\le d(v,\mathrm{line})\). Multiplication by \(\|H\|=\sinh d(v,x)\) gives
\[
w\cdot H\ \ge\ b(T),\qquad
b(T)=\begin{cases}
T-1,&1\le T\le2,\\
\sqrt{T^2/2-1},&T\ge2 .
\end{cases}
\]
The same \(w\) works for every point, including vertices reached after two or more edges. In particular the ordinary farthest-point inequalities hold together, without assigning colours, for all comparisons within distance \(\operatorname{arcosh}2\). For points farther away the displayed second branch gives the joint lower bound.

For fixed comparison data this is a single unit-ball feasibility condition. An obstruction is any \(\lambda_i\ge0\) with
\[
\left(\sum_i\lambda_i b(T_i)\right)^2>
\sum_{i,j}\lambda_i\lambda_j\bigl(T_iT_j-\cosh d(x_i,x_j)\bigr).
\]
This follows by applying \(w\cdot\sum_i\lambda_i H_i\le\|\sum_i\lambda_i H_i\|\). Only mutual hyperbolic distances enter. For irreducible links equality with positive left side also excludes the mark by strictness. The two-centre graph can retain obstructions from long-distance comparisons which this one-vector condition relaxes.

On the 32 finite marks of the 26-wall silver chamber, this single-vector condition excludes seven. For each of the other 25 an explicit vector satisfies every row with strictly positive margin after normalization. The counts are the same on each half when all 64 comparison points of either reflected chamber are used. All seven exclusions on each half were already detected by the preceding tests. This calculation verifies the reduced condition on actual joint data and also exhibits its remaining freedom. [Weights for every mark](../../results/compact_tube_folded_comparisons_20261226.json) · [Checker](../../scripts/check_compact_tube_folded_comparisons.py) · [Bounded run](../../results/compact_tube_folded_comparisons_run_20261226.json)

## A single weighted certificate

The exact product inequalities give two affine semidefinite constraints for ruling out all axes on a fixed joint data set. Choose nonnegative weights \(\lambda_i\), let \(C=\sum_i\lambda_iH_iH_i^\top\) and \(b_0=\sum_i\lambda_i T_i H_i\). A sufficient certificate is a scalar \(\eta\) with
\[
 \eta I-C\succeq0,\qquad
 \begin{pmatrix}\operatorname{tr}C-\eta&-b_0^\top\\-b_0&C+\eta I\end{pmatrix}\succ0 .
\]
Indeed \(F=(d_++d_-)/2\), \(E=(d_+-d_-)/2\) satisfy \(\|E\|^2=1-\|F\|^2\). The weighted sum of the products minus one is
\[
 \operatorname{tr} C-2 b_0\cdot F+F^\top CF-E^\top CE,
\]
since \(T_i^2-1=\|H_i\|^2\). The first matrix inequality bounds \(E^\top CE\le\eta(1-\|F\|^2)\), so the positive quadratic form of the second matrix at \((1,F)\) is a lower bound on this sum. It contradicts the weighted tube inequalities. All coefficients are linear in the unknown weights and \(\eta\) once the joint comparisons have been specified. This is a sufficient certificate on those data. No uniform choice of weights over all nine-dimensional chambers has been established.

There is a sufficient condition involving a weighted family without a choice of colours. Let \(r=\|F\|\in(0,1)\). The product inequality gives
\[
 T_i-1 \le H_i\cdot F+\tfrac12(1-r^2)(H_i\cdot e)^2
\]
by \(\sqrt{1+t}\le1+t/2\). Choose nonnegative weights \(\lambda_i\) and put \(b=\sum_i\lambda_i(T_i-1)>0\), \(h=\sum_i\lambda_iH_i\), \(S=\sum_i\lambda_iH_iH_i^\top\). If
\[
            \|h\|\le b,\qquad S-hh^\top/b\preceq b I ,
\]
the marked vertex cannot be a transverse maximum. To see this, put \(t=(e\cdot h/b)^2\in[0,1]\). The weighted necessary inequality and \(e\perp F\) give
\[
 1\le r\sqrt{1-t}+(1-r^2)(1+t)/2.
\]
Over \(0\le r\le1\) the right side has maximum \(1-t(1-t)/(2(1+t))\), strictly below one in the interior of the \(t\) interval. At \(t=0\) equality requires \(r=1\); at \(t=1\) it requires \(r=0\). Both contradict the hypotheses. The first certificate inequality is the ordinary farthest-point obstruction, and the second controls the one free axial direction.
