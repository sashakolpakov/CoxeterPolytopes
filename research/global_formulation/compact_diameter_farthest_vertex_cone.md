# Finite vertex distances at a diameter endpoint

Let \(p,v_1,\ldots,v_k\) be distinct future unit vertex vectors in hyperbolic space with Lorentz signature \((n,1)\). Write \(c_{ij}=-v_i\cdot v_j=\cosh d(v_i,v_j)\) and \(c_{pi}=-p\cdot v_i\). Suppose some finite point \(q\) satisfies \(d(q,v_i)\le d(q,p)\) for every \(i\). For every probability vector \(\lambda\) on these vertices one has

\[
  2\sum_i\lambda_i c_{pi}-1-\sum_{ij}\lambda_i\lambda_j c_{ij}>0. \tag{1}
\]

Indeed \(w=\sum_i\lambda_i(v_i-p)\) satisfies \(q\cdot w\ge0\) and \(-p\cdot w=\sum_i\lambda_i(c_{pi}-1)>0\). If \(w^2\le0\), this second inequality makes \(w\) future causal and nonzero. Its product with every future timelike \(q\) is strictly negative. Hence \(w^2>0\). Expanding this square gives (1). If a list includes \(p\), omit it and renormalize the other weights. All mass at \(p\) gives the identity \(0=0\).

For a fixed finite list, these inequalities characterize the existence of a farthest point comparison with **some centre in hyperbolic space**. To see the converse, write \(p=(1,0)\), \(v_i=(T_i,H_i)\) in an orthonormal Lorentz frame, with future time first. The Klein coordinate \(x\) of a possible centre must satisfy
\[
       H_i\cdot x\ge T_i-1,\qquad \lVert x\rVert<1. \tag{2}
\]
For weights \(\lambda\), put \(b=\sum_i\lambda_i(T_i-1)>0\) and \(h=\sum_i\lambda_iH_i\). Equation (1) says \(\lVert h\rVert>b\). The probability simplex is compact, so the continuous positive difference has a positive minimum. By the finite-dimensional bilinear minimax theorem,
\[
 \max_{\lVert x\rVert\le1}\min_i [H_i\cdot x-(T_i-1)]
   =\min_{\lambda}\{\lVert h\rVert-b\}>0.
\]
Moving a maximizing \(x\) slightly towards zero yields (2). Requiring the centre to be in a specified chamber also requires its individual wall inequalities. An obstruction to (2) alone excludes every centre, wherever the opposite vertex might be.

If the distance \(\Delta=d(p,q)>0\) is fixed, then (2) also gives \(b\le\tanh\Delta\,\lVert h\rVert\). In particular
\[
 w^2=\lVert h\rVert^2-b^2\ \ge\ \frac{b^2}{\sinh^2\Delta}.
\]
More precisely, a possible centre of Klein norm **at most** \(\tanh\Delta\) satisfying the point comparisons exists if and only if \(b\le\tanh\Delta\,\lVert h\rVert\) for all probability weights. The same minimax identity on this smaller closed ball proves sufficiency. This last characterization does not impose membership in a specified chamber or the remote wall basis.

## What the first nine edge inequalities already imply

At a diameter end let \(u_i\) be its inward unit edge directions, \(L_i\) their edge lengths and \(v_i=\cosh L_i\,p+\sinh L_i\,u_i\) their neighbors. The rows (2) then read \(u_i\cdot x\ge\tanh(L_i/2)\). An *individual geometric* vector \(x\) of norm less than one satisfying those nine rows already implies every instance of (1) on the nine neighbors. This follows either from the proof or by taking \((T_i,H_i)=(\cosh L_i,\sinh L_i\,u_i)\). Thus rows for a vertex reached beyond an incident edge, or for vertices reached from opposite ends, supply additional comparisons. In an averaged SDP, per-axis moments do not by themselves provide a single pointwise vector and a single tuple of all the lengths. Independence from the registered relaxation would require exhibiting a violated row after identifying its actual distance coordinates. [Existing single-edge diameter inequalities](compact_angular_diameter_edges.md) · [Registered endpoint Gram marginals](compact_diameter_pair_marginals.md)

One form of the same first-edge test dispenses with distance cosines on pairs. For any nonnegative \(\mu\ne0\) and the finite tangent Gram \(B_{ij}=u_i\cdot u_j\), the actual joint first-edge lengths satisfy
\[
   \sum_i\mu_i\tanh(L_i/2)
       \le \tanh d(p,q)\sqrt{\mu^\mathsf TB\mu}
       <\sqrt{\mu^\mathsf TB\mu}.
\]
This follows by summing the single-edge rows against \(\mu\) and applying Cauchy–Schwarz to the one vector \(x\), with \(\lVert x\rVert=\tanh d(p,q)\). In (1) take \(\lambda_i\) proportional to \(\mu_i/\sinh L_i\) to obtain the strict inequality. Conversely the family of strict upper bounds is equivalent to the complete family of first-star inequalities after eliminating a free centre of norm less than one. For the three directions \(3,5,9\) of \(D_9\), the three off-diagonal entries in increasing pair order are \(\sqrt{3/5}\), \(1/\sqrt3\) and \(\sqrt5/3\). The equal-weight negative square below supplies a specific violated first-edge inequality by taking \(\mu_i=\sinh L_i\) at the three recorded lengths. Using this last choice at *variable* chamber lengths would require joint measurements.

For either allowed end type this gives a finite exact test on **any** proposed nine actual lengths. Set \(a_i=\tanh(L_i/2)\). For a nonempty subset \(J\) of the nine edges, solve \(B_{JJ}\lambda=a_J\) and check \(\lambda\ge0,\ B_{\cdot J}\lambda\ge a\). At least one of the 511 systems passes, since the minimum-norm point of the feasible edge halfspaces satisfies the convex projection optimality conditions. The system of nine halfspaces is feasible without the ball bound because the directions form a basis. Every passing \(J\) gives the same squared minimum \(\delta^2=a_J^\mathsf{T}\lambda\). The minimizing point is \(\sum_{j\in J}\lambda_j u_j\), which also lies in the actual tangent cone at the vertex. If \(\delta^2\ge1\), no finite opposite point exists for those edge lengths. For prescribed diameter \(\Delta\), the necessary threshold is \(\delta^2\le\tanh^2\Delta\). Other chamber walls and vertices can impose further conditions.

For the three directions killing the silver star, there is also a one-variable formula showing how the lengths must change. Set \(A=\sqrt{3/5}\) and \(B=\sqrt5/3\). The identity \(u_3\cdot u_9=AB\) makes the components of \(u_3,u_9\) perpendicular to \(u_5\) mutually orthogonal. With \((y)_+=\max(y,0)\), a finite point passing the three first-edge comparisons exists precisely when
\[
 \min_{a_5\le m\le1}\left\{m^2+
    \frac{(a_3-Am)_+^2}{1-A^2}+
    \frac{(a_9-Bm)_+^2}{1-B^2}\right\}<1 .
\]
Indeed \(m=x\cdot u_5\), and at fixed \(m\) the other two summands are the smallest squared norms of the respective orthogonal components. The minimum can be computed from the two breakpoints and the stationary point in each resulting interval. This supplies a quantitative target for moving a closer on any of the three released edges.

Here are the exact pair distances needed for prescribed near and remote neighbors. Let \(s=-p\cdot q=1/r\). For directions at \(p,q\) write \(u_i,v_j\), put \(t_i=\tanh L_i, h_i=\operatorname{sech}L_i\), and mark the analogous remote quantities by primes. Define \(X_i=r\,u_i\cdot q\), \(Y_j=r\,v_j\cdot p\) and \(K_{ij}=-r\,u_i\cdot v_j\). The endpoints \(p_i=(p+t_i u_i)/h_i\), \(q_j=(q+t'_jv_j)/h'_j\) satisfy
\[
\begin{aligned}
c_{p,p_i}&=1/h_i, &c_{p,q_j}&=s(1-t'_jY_j)/h'_j,\\
c_{p_i,p_k}&=(1-t_it_k\,u_i\cdot u_k)/(h_i h_k), &
c_{p_i,q_j}&=s(1-t_iX_i-t'_jY_j+t_it'_jK_{ij})/(h_i h'_j).
\end{aligned}
\]
The same-end formula applies at \(q\) after swapping the ends. If \(p,q\) give the chamber diameter then all these quantities are at most \(s\). These formulae require a common Lorentz realization of the two ends. In the unit outward wall bases with inverse finite Grams \(C,D\) and cross array \(Z_{ab}=-r n_a\cdot e_b\), one has \(K_{ij}=(CZD)_{ij}/\sqrt{C_{ii}D_{jj}}\). [Endpoint Gram identities](compact_diameter_pair.md)

A necessary-data model can integrate (1) with fixed rational weights for any uniformly specified list of actual vertices. It must preserve the joint distance measurements on that list and its marked vertex. When \(s\) is unbounded, use \(r c_{ij}\le1\) and multiply the constant in (1) by the same \(r\). Replacing \(>\) by \(\ge\) gives a valid linear closed-cone row. Nonpositive Lorentz square at one fixed deterministic point refutes that geometry, even when the failure is an equality. Strictness alone on an unbounded family does not supply a positive uniform margin.

## The 26-wall silver corner

The complete census has 32 finite vertices on this side. At the marked \(D_9\) vertex \(p\) (mask \(\mathtt{0x1ff}\)), take just the neighbors releasing directions 3, 5 and 9, numbered from one. Their masks are \(\mathtt{0x5fb},\mathtt{0x21ef},\mathtt{0x80ff}\). With all three weights equal to \(1/3\), the left side of (1) lies between \(-0.270\) and \(-0.269\). Together their supports use just the original nine mirrors and mirrors 10, 13 and 15 (zero-based mirror IDs). These twelve mirrors, at these actual Gram products, forbid \(p\) as a diameter endpoint for **every** possible opposite vertex. The two vertices with masks \(\mathtt{0xdf3},\mathtt{0x41bf}\) also suffice with weights \(1/2,1/2\). Their value in (1) lies between \(-15.563\) and \(-15.562\). Both belong to the 14 finite vertices forced by retaining the 17 mirrors on the nine first edges. [Source census](../../results/compact_nine_silver_geometric1_audit_20261225.json) · [Equal-weight witnesses from the three edges and from the two vertices](../../results/compact_silver_minimum_diameter_star_20261226.json) · [Execution receipt](../../results/compact_silver_minimum_diameter_star_run_20261226.json)

Every acute Coxeter extension retaining one of these supporting sets must keep its finite vertices. Project a strict interior vector to the orthogonal complement of an elliptic support. This adds a nonnegative combination of its outward normals, so all other wall inequalities stay strict. Thus changing the position or even the diagram of the far end cannot rescue \(p\) while those actual near-side supports are kept. The restriction concerns the role of \(p\) as a diameter endpoint. The corner may occur elsewhere in a compact chamber.

The original reflected atom-48 example has \(c_{pq}=10{,}000\). The vertex with mask `0x10040bf` and its reflected copy already have distance cosine exceeding \(101{,}064\). Thus the two marked \(D_9\) vertices in that 52-facet chamber cannot represent a diameter pair even among its 64 finite vertices. The corresponding value for the reflected, radially projected mean exceeds \(94{,}874\). [Two reflected shapes](compact_radial_pair_shapes.md) · [Checked vertex pairs](../../results/compact_silver_diameter_stars_20261226.json)

## Constructing replacement mirrors from edge lengths

Let \(u_i\) be the inward unit dual directions at \(p\), and \(n_i\) its original outward unit normals with Gram \(G\). Put \(C=G^{-1}\) and \(B_{ij}=C_{ij}/\sqrt{C_{ii}C_{jj}}\). An entering mirror perpendicular to the eight retained walls has unit normal
\[
   w_i=(t_i p+u_i)/h_i,\qquad t_i=\tanh L_i,\quad h_i=\sqrt{1-t_i^2}.
\]
It contains the endpoint \(p_i=(p+t_i u_i)/h_i\). Its product with \(n_i\) is \(-1/(h_i\sqrt{C_{ii}})\), and its product with \(w_j\) is \((B_{ij}-t_it_j)/(h_i h_j)\). Thus the dotted pair condition for two caps is the open inequality \(\arccos(t_i)+\arccos(t_j)<\arccos B_{ij}\). The equality \(t_it_j=B_{ij}\) makes the caps perpendicular. These tests use all the original and cap mirrors in one copy.

Choose \(q=s(p+x)\), with \(x\) a tangent vector of squared norm \(1-1/s^2\). Put \(e=(q-p)/\sqrt{2(s-1)}\) and reflect in \(e^\perp\). In these constructions \(p\cdot n_i=0,\ q\cdot n_i<0\), and \(p\cdot w_i<0\). The bisector test for \(w_i\) gives \(x\cdot u_i<(1-1/s)t_i\), whence \(q\cdot w_i<0\). If every original or cap unit normal \(N\) has \(-N\cdot e>1\), every plane in the first copy lies strictly to one side of the bisector and every pair of planes from opposite copies is strictly ultraparallel. Indeed \(N\cdot R_e(M)=N\cdot M-2(N\cdot e)(M\cdot e)\), including \(N=M\). The midpoint \(o=(p+q)/\sqrt{2(1+s)}\) lies in every halfspace strictly. The projection of each \(N\) onto \(e^\perp\) is timelike because \(|N\cdot e|>1\), and future because \(N\cdot o<0\). Hence all wall inequalities are strict over the whole bisector. Projection of \(o\) to the orthogonal complement of each individual wall proves it defines a genuine facet. More generally the elliptic projection argument above proves existence of every listed finite vertex. In Klein coordinates let \(V=(p+z)/\sqrt{1-z^2}\) be any near-side finite vertex other than \(p\). It belongs to the open ball of radius \(d(p,q)/2\) about \(o\) precisely when
\[
    x\cdot z > (1+1/s)(1-\sqrt{1-z^2}).
\]
For an edge neighbor this is \(x\cdot u_i>(1+1/s)\tanh(L_i/2)\). Its reflected vertex lies in the same ball. If all finite vertices other than \(p,q\) pass, their compact geodesic convex hull really has \(p,q\) as its unique diametrical pair. The intersection of the Coxeter halfspaces still contains the whole hyperbolic eight-dimensional bisector. This distinguishes what a completed first star can achieve from the transverse closure still required of a compact example.

When every pair of entering walls in a copy is dotted, the full finite-vertex list is \(p,p_1,\ldots,p_9\). A rank-nine elliptic support can contain at most one entering wall. With \(w_i\) it must contain precisely the eight original walls other than \(n_i\). If just \(w_1,w_2\) are perpendicular and all other entering pairs are dotted, one further support contains both and the seven original walls other than \(n_1,n_2\). The corresponding Klein vector \(z\) has coefficients \(B_{\{1,2\}}^{-1}(t_1,t_2)^\mathsf{T}\) in the first two unit edge directions. Its timelike norm and ball membership can therefore be checked separately. In either case the reflections exhaust the opposite side's finite vertices. [Reflected corner and acute projection proofs](compact_radial_pair_shapes.md) · [Construction and exact midpoint-ball checker](../../scripts/construct_compact_nine_diameter_cap_stars.py)


At each of the two allowed types, if every entering wall is distinct the [short-side inequality](compact_angular_diameter_edges.md) requires \(L_i>\max_{j\ne i}\operatorname{artanh} B_{ij}\). Testing the half-length thresholds corresponding to these lower limits gives a single Klein vector of squared norm \(999/1000\) with all nine directional slacks exceeding \(0.24447\) at \(D_9\) and \(0.16378\) at \(E_8+A_1\). The lengths can therefore be increased strictly above those limits without losing this necessary diameter comparison.

The actual mirror construction succeeds for **both** types at \(s=10^{12}\).

| Diagram at both marked ends | Facets | Finite vertices | Lower bound for the nine midpoint-ball edge margins |
|---|---:|---:|---:|
| \(D_9\) | 36 | 22 | \(0.04677\) |
| \(E_8+A_1\) | 36 | 20 | \(0.02783\) |

At \(D_9\), \(t_2=B_{12}/t_1\) gives the right-angled cap pair and the extra vertex in each copy. Its separate midpoint-ball margin also exceeds \(0.04677\). At \(E_8+A_1\) every pair of different caps in the same copy is strictly ultraparallel. The complete rational inputs for \(t_i\) and the unnormalized axial coefficients specify both configurations. All incident face Grams, cap conditions and midpoint-ball inequalities follow from the displayed formulae. Exact outward intervals verify all the strict comparisons. The only nonrational input needed for a \(D_9\) time is the displayed rule for \(t_2\).

Both chambers contain the entire totally geodesic \(\mathbb H^8=e^\perp\cap\mathbb H^9\). More strongly, every lightlike future direction within \(e^\perp\) pairs strictly negatively with the future timelike projection of every wall normal. Finiteness of the wall set gives a relatively open ideal neighborhood of each such direction in the ambient ideal sphere. The chambers consequently have infinite volume. Each is a first-star construction whose original and all other finite vertices have the asserted joint diameter. [Exact parameters for both chambers](../../results/compact_nine_diameter_cap_stars_20261226.json) · [Bounded execution receipt](../../results/compact_nine_diameter_cap_stars_run_20261226.json)

## How many mirrors must cross between the two ends

Let \(H\) cut the interior of a compact hyperbolic Coxeter \(n\)-polytope \(P\), with \(n\ge6\). If each open side contains at least two vertices of \(P\), then the section \(P\cap H\) has at least \(n+1\) facets. No general-position or Coxeter-angle assumption on the section is needed.

Indeed a bounded \((n-1)\)-polytope with only \(n\) facets is a simplex. Choose one inducing facet of \(P\) for each of these \(n\) facets. Every proper subset of the chosen facets meets in the section. If the whole set had empty intersection in \(P\), it would be a minimal nonface of order \(n>5\), contrary to the Lannér bound. Hence all meet, at a vertex \(v\) by simplicity. This vertex lies strictly on one side of \(H\).

In the Klein affine chart, intersect the halfspaces of the \(n\) chosen facets alone. They form a simplicial cone with apex \(v\). Each extreme ray runs from \(v\) through the corresponding vertex of the section simplex, where the other \(n-1\) inequalities are equalities. Thus the portion of the cone on the closed \(v\)-side of \(H\) is exactly the pyramid over the simplex with apex \(v\). This whole pyramid lies in \(P\) by convexity, and \(P\) lies in the cone. It follows that \(v\) is the only vertex of \(P\) strictly on that side, a contradiction. [Face intersections and the Lannér order bound](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls)

In each of the two 36-wall constructions, at least two of the finite vertices strictly on each side persist in any compact Coxeter completion that retains the mirrors. Their elliptic supports force them, by the projection argument above. The original 36 hyperplanes all miss the bisector. Consequently **at least ten additional facet hyperplanes must induce distinct facets on the bisector section**. This applies to tilted mirrors as well as mirrors perpendicular to the bisector.
