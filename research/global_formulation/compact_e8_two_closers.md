# Three distinct closing facets at each endpoint of the \(E_8\) edge

Fix either endpoint \(p\) of the \(E_8\) edge of a compact nine-dimensional Coxeter polytope and its incident singleton wall \(s\). Each of the eight normal directions along \(s\) reaches an exterior facet. Suppose two distinct exterior facets \(u,v\) together close all eight directions. Each closes four by the Lannér size bound, so their four-element masks are disjoint. The [exhaustive label calculation](../../results/compact_e8_exterior_cover_20261225.json) found exactly one unordered pair of old label arrays covering all eight axes. This count precedes the two-wall arc tests, so additional facets may close every intervening arc.

Number the hub 0 and the arms \(1,\ldots,4\), \(5,6\), and 7 outwards. With \(\varphi=(1+\sqrt5)/2\), the outward unit normals have \(E_8\) contacts

\[
 \beta_u=2^{-1/2}e_6+\tfrac12 e_7,\qquad
 \beta_v=\tfrac{\varphi}{2}e_4 .
\]

The unrestricted deletion masks are \(\{0,5,6,7\}\) and \(\{1,2,3,4\}\). For neither mask can all four deletions remain spherical when \(s\) has nonzero contact with its closing facet, by the [nonorthogonal-end mask test](compact_e8_exterior_cover.md). Thus \(u,v\) are both perpendicular to \(s\). In the Lorentz plane orthogonal to \(E_8\), the vector \(p\) spans the line perpendicular to \(s\). With \(C=G_{E_8}^{-1}\) and \(D_w=\beta_w^{\mathsf T}C\beta_w-1\), the projection of each \(w\in\{u,v\}\) to that plane is \(+\sqrt{D_w}\,p\), since \(p\cdot w<0\). In tip order \(4,6,7\) the inverse block is

\[
 \begin{pmatrix}4&4&6\\4&8&10\\6&10&16\end{pmatrix}.
\]

Consequently \(D_u=7+5\sqrt2\), \(D_v=\varphi\), and

\[
 u\cdot v
 =\tfrac{\varphi}{2}(3+2\sqrt2)-\sqrt{\varphi(7+5\sqrt2)}
 \quad\in\quad (-\tfrac12,0).
\]

The [exact checker](../../scripts/check_compact_e8_two_closers.py) certifies both strict inequalities by squaring positive rational endpoints of intervals for \(\sqrt2,\varphi\). Distinct physical Coxeter facets have mutual unit product zero or at most \(-1/2\), which excludes this last pair. At least three distinct exterior facets therefore occur among the eight axes of each endpoint. The sixteen-axis cover independently requires at least four among the union of the two endpoint lists. Existence of a nine-dimensional chamber attaining either lower bound remains open. In the known compact eight-dimensional control both actual \(E_8\) vertices individually have three closing facets.
