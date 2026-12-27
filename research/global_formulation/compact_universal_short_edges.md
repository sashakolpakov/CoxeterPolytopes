# A lower bound for short edges at every finite vertex of a compact Coxeter polytope

Let \(v\) be any vertex of a compact hyperbolic Coxeter polytope, \(I\) its incident walls, and \(w\) any other facet with outward unit normal. Write \(s=-v\cdot w=\sinh d(v,H_w)>0\), where \(H_w\) is its mirror. Put
\[
  \lambda=\frac{\sqrt5-2}{8},\qquad
  t_*=\sqrt{\frac{\lambda}{1+\lambda}}
      =\sqrt{\frac{\sqrt5-2}{6+\sqrt5}}>\frac16 .
\]
Either \(s^2\ge\lambda\), or \(w=s v-\sqrt{1+s^2}\,n_i\) for an isolated \(A_1\) wall \(i\) of the vertex diagram. In the latter case the perpendicular from \(v\) to \(H_w\) is exactly the edge releasing \(i\). For actual edges the stronger sharp cutoff is
\[
  t_{\rm edge}=\sqrt{\frac{\sqrt5-2}{3+\sqrt5}}>\frac{21}{100}.
\]
At most one edge at each vertex has \(\tanh L<t_{\rm edge}\), and that edge is a pure dotted singleton edge. Every edge on a nonisolated axis has \(\tanh L\ge t_{\rm edge}\). These statements apply to any vertex, independently of its distance from the diameter line.

## From a missing face to the height of its wall

The set \(I\cup\{w\}\) has empty intersection. Choose an inclusion-minimal nonface \(T\cup\{w\}\) inside it. It contains \(w\) because \(I\) meets at \(v\). In a compact hyperbolic Coxeter polytope this is a Lannér diagram of order at most five, with all proper principal subdiagrams positive definite. The incident normals at \(v\) form a basis of \(v^\perp\). Write \(w=sv+u\), \(u^2=1+s^2\), and \(\beta_i=-u\cdot n_i\ge0\). Projection onto the Euclidean span of the normals in \(T\) gives
\[
  1+s^2\ge\beta_T^\top G_T^{-1}\beta_T,\qquad
  s^2\ge -\frac{\det G_{T\cup\{w\}}}{\det G_T}.
\]
The second inequality follows by taking the Schur complement. A wall realizing a missing pair is treated separately below. For all other sizes the determinant ratio has the lower bound \(\lambda\). [Missing-face argument](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls)

**Triangles.** Sort the three finite edge labels \(p\le q\le r\), including 2 for an orthogonal pair. The hyperbolicity inequality \(1/p+1/q+1/r<1\) forces the triple to dominate one of \((2,3,7),(2,4,5),(3,3,4)\) coordinatewise. If \(p=2\), \(q\) is 3, 4 or at least 5. If \(p\ge3\), the all-three triple is affine. For bond cosines \(a,b,c\), the negative determinant \(a^2+b^2+c^2+2abc-1\) increases in all three. Every rank-two principal determinant is at most one, so the same lower bounds apply for every choice of deleted node. For \((2,3,7)\) use \(\cos(\pi/7)\ge1-(22/49)^2/2\), for \((2,4,5)\) use \(\cos(\pi/5)>4/5\), and for \((3,3,4)\) the mixed term alone exceeds \(1/4\). All three lower bounds exceed \(1/20>\lambda\). This covers unbounded finite dihedral labels.

**Orders four and five.** Any bond of order at least six in such a connected diagram has an adjacent bond of order at least three. The resulting proper three-node Gram has determinant at most \(1-3/4-1/4=0\). Thus the only nontrivial labels are 3, 4 and 5. A proper cycle is impossible: its all-ones vector has nonpositive square, already zero for a chordless simple-bond cycle. Consequently each connected graph is a tree or a chordless cycle on all its nodes. The tree shapes on four nodes are a path and a star. On five nodes there are a path, a star and a trivalent tree with arms of lengths \(1,1,2\).

The checker generates every labeling of these seven shapes, tests the determinant and every proper principal determinant, and identifies isomorphism classes by all permutations. The bounded run tested 621 labelings, recovered the nine rank-four and five rank-five representatives in the stored Lannér catalogue, and checked all 61 distinguished deletions. It uses exact arithmetic on \(\det(2G)\) in the integral basis \(1,\phi,\sqrt2,\sqrt2\phi\), \(\phi=(1+\sqrt5)/2\). In these units the ratio is \(-\det(2G)/(2\det(2G_T))\). Its minimum occurs for the path labeled \(3,3,3,5\) with the node next to the order-five end deleted. There \(\det G=(2-\sqrt5)/16\) and \(\det G_T=1/2\). This gives precisely \(\lambda\), and the associated compact hyperbolic simplex realizes the vertex-to-opposite-mirror distance. [Classification input](../../src/coxeter_polytopes/combinatorics/h9_14_coxeter_labels.py) · [Checker](../../scripts/check_compact_universal_short_edges.py) · [Exact marked minima](../../results/compact_universal_short_edges_20261226.json) · [Bounded execution](../../results/compact_universal_short_edges_run_20261226.json)

## Missing pairs and the unique exception

If \(T=\{i\}\), the nonintersecting facets are ultraparallel and \(\beta_i>1\). Write \(C=G_I^{-1}\); it is entrywise nonnegative. If \(i\) has a bond to \(j\), projection onto the two old normals gives \(\|u\|^2\ge\beta_i^2/(1-G_{ij}^2)\ge4/3\). The first bound uses \(\beta_j\ge0\). If \(i\) is isolated but another contact is nonzero, \(C_{jj}\ge1\) and \(\beta_j\ge1/2\) give \(\|u\|^2\ge5/4\). Both cases give \(s^2>\lambda\). If no other contact occurs and \(i\) is isolated, then \(u=-\beta_i n_i\) and \(\beta_i=\sqrt{1+s^2}\).

The unit point \((v+s w)/\sqrt{1+s^2}\) is the perpendicular foot on \(H_w\). It lies on the other old incident walls. It satisfies every other chamber halfspace because \(v\) does and all outward normals other than \(w\) have nonpositive product with \(w\). It is the actual neighboring vertex on that ray. A pure wall on \(i\) cannot close any other outgoing edge, since those edges remain in \(H_{n_i}\), which is disjoint from \(H_w\).

Two different pure walls on the same isolated normal have product \(\sqrt{1+s^2}\sqrt{1+s'^2}-ss'\ge1\), incompatible with distinct outward chamber normals. For different isolated normals their product is \(-ss'\). If \(s^2,s'^2<\lambda\), it lies strictly between \(-1/2\) and zero, outside the Coxeter spectrum. Thus at most one exterior wall can be so close to \(v\). Every edge length is at least the perpendicular distance to its closing mirror. This gives the preliminary edge threshold \(t_*\), which exceeds \(1/6\).

## Project both ends of the edge into one compact simplex

Let the edge from \(v\) release \(i\) and end at \(v'\) on its entering wall \(w\). Choose a minimal nonface \(J=T\cup\{w\}\) as above. Every wall in \((I\setminus\{i\})\cup\{w\}\) meets at \(v'\), so \(i\in T\). For \(|J|\ge3\), the Lorentz span \(U\) of its normals has signature \((|J|-1,1)\). Its Coxeter simplex in \(\mathbb H(U)\) is compact. Orthogonal Lorentz projection to \(U\), followed by unit normalization, takes \(v\) to the simplex vertex opposite \(w\), and \(v'\) to the simplex vertex opposite \(i\). Indeed orthogonality to the corresponding \(|J|-1\) normals survives projection, and the future ray is unique.

This projection does not increase distances. Write the original vertices as \(A x+y\) and \(B x'+y'\), where \(x,x'\) are the two projected future unit points, \(y,y'\in U^\perp\) and \(A=\sqrt{1+\lVert y\rVert^2}\), \(B=\sqrt{1+\lVert y'\rVert^2}\). For \(c=-x\cdot x'\ge1\),
\[
    ABc-y\cdot y'\ \ge\ c+(AB-1)-\lVert y\rVert\lVert y'\rVert\ \ge\ c.
\]
The last inequality follows by squaring \(AB\ge1+\lVert y\rVert\lVert y'\rVert\). Thus the original edge length is at least the length \(\ell_{iw}\) of this particular simplex edge.

The normalized dual vectors of the simplex Gram \(G\) give \(\cosh^2\ell_{iw}=(G^{-1}_{iw})^2/(G^{-1}_{ii}G^{-1}_{ww})\). The two-row complementary minor identity gives
\[
 \sinh^2\ell_{iw}
 =\frac{-\det(G)\det(G_{-i,-w})}{\det(G_{-i})\det(G_{-w})}.
\]
For a triangle this is \(-\det G/(\sin^2 B\sin^2 C)\ge-\det G>1/20\), for every choice of the two incident angles \(B,C\). Hence every edge in each unbounded triangle range exceeds the required bound. For ranks four and five the sharp lower bound over the 104 pairs is \(\mu=(\sqrt5-2)/5\). It occurs for the vertices opposite the two nodes of the order-five bond in the \(3,3,3,5\) path. The complementary three-node diagram is \(A_3\) with determinant \(1/2\), and the two deleted diagrams have determinants \(1/2,5/16\). The compact simplex itself realizes this length. [Marked-pair checker](../../scripts/check_compact_universal_simplex_edge_gap.py)

If instead the minimal set is a dotted pair, the two nonexceptional cases above both give \(s^2\ge1/4>\mu\). Finally, any two true exceptions with \(\tanh L<t_{\rm edge}\) would have \(ss'<\mu<1/2\), again impossible for their distinct outward normals. This proves the sharp edge statement and its rational version \(21/100\).
