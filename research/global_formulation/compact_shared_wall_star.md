# The triangle and further points forced by the shared \(D_9\) wall

Use the original \(D_9\) diameter-endpoint event established in the [two-label classification](compact_d9_shared_opening_atoms.md). With one-based stem labels its second and third incident edges have the same closing wall \(w\). The first, pure closing wall \(w_1\) is perpendicular to \(w\). The computations use zero-based wall indices \(0,\ldots,8\) for the old walls, 9 for the rescaled first closer and 10 for \(w\).

Let \(G_0\) be the old Gram and \(C=G_0^{-1}\). For label \(m=4,5\), write \(g=\cos(\pi/m)\), \(D=4g^2+4g+1/2\), \(k=2g+1\), \(t_1=k/\sqrt{2D}\). Rescale \(w_1\) by \(\sqrt{2(1-t_1^2)}\). In this scale wall 9 has squared norm \(2(1-t_1^2)\), product \(-1\) with wall 0 and zero product with each other wall. The outward unit wall 10 has old contact column \(-\beta\), with \(\beta_1=g,\ \beta_2=1/2\). Every Gram entry lies in \(\mathbb{Q}(\sqrt2)\) or \(\mathbb{Q}(\sqrt5)\), respectively.

Write each wall as \(A p/\sqrt D-\sum_j c_j n_j\). The old walls have \(A=0\), \(c=-e_j\); walls 9 and 10 have \((A,c)=(k,C_{0*})\) and \((D,C\beta)\). The checker recovers all 66 scalar products from these physical coordinates and independently compares them with the contact Gram.

## Actual vertices and forced edge points

For an elliptic set \(S\) of nine walls, projecting \(p\) away from their span gives a timelike vector perpendicular to them. The projection adds a nonnegative combination of the walls in \(S\) to \(p\), since the inverse of an elliptic unit-sign Gram is entrywise nonnegative. This argument includes positively rescaled normals. Any other wall of the chamber pairs nonpositively with every added wall and with \(p\). Normalizing the projected vector therefore gives an actual finite vertex, for any total number of facets.

In particular the vertices \(p_2\) and \(p_3\) reached along the shared-wall edges replace old wall 1 or 2, respectively, with wall 10. They share eight walls with one another, so \(p,p_2,p_3\) bound a triangular two-face. Their nine-wall elliptic diagrams also determine which other finite vertices are already forced. The program visits all elliptic subsets of the eleven walls by exact Schur updates. Its ordered traversal reaches every elliptic set because every principal subset of a positive definite Gram is elliptic.

There are further forced points even when an edge's terminal wall is unknown. For each elliptic \(S\), project a further wall \(n_j\) orthogonally off its span. The result has the form \(V=n_j+\sum_{i\in S}u_i n_i\), with all \(u_i\ge0\). When \(V^2<0\), \(V\) is future pointing, belongs to the hyperplanes in \(S\), and pairs negatively with \(n_j\) and nonpositively with all remaining walls. Its unit normalization therefore lies in the chamber. Taking eight walls through \(p_2\) or \(p_3\) gives a point on the corresponding incident edge. Zero coefficients give a repeat of a smaller support. The enumeration also tests nine-wall supports, lower-dimensional supports and subsets at further forced vertices. It deduplicates projected points by exact Klein coordinates. This applies the [positive-normal projection argument](compact_star_compulsory_hulls.md) separately on each of the two mandatory shared-wall labels.

## Pricing against the saved heights

Write a compulsory normalized point as \(Y=T p-\sum c_j n_j\). If \(q\) is the other diameter endpoint, \(f_j=-\operatorname{sech}\Delta\,q\cdot n_j\). Then

\[
\operatorname{sech}\Delta\,\cosh d(q,Y)=T-c^\top f\le1 .
\]

For the shared-wall occupation \(a_m\) and conditional height integral \(h_m\), this gives \((1-T)a_m+c^\top h_m\ge0\). At the repaired assignment \(a_4=M,\ h_4=h_M\) and label five has zero occupation, by the [same-centre calculation](compact_shared_wall_repair.md). The 256-bit outward enclosures give signed rational bounds on the resulting slacks. A strict failure can be rounded to a separating rational row by rounding each coefficient upwards, since the original height integrals and occupations are nonnegative.

The checker also prices angles at every forced **vertex** \(V\). At a finite simple acute-angled vertex its tangent cone has edge generators with nonnegative mutual products, by inverse Gram positivity. The directions from \(V\) toward \(q\) and toward any compulsory point \(Y\) make a nonobtuse angle. In Lorentz terms this is \((-q\cdot V)(-Y\cdot V)\ge -q\cdot Y\). Both evaluations are linear in the same conditional heights after division by \(\cosh\Delta\). The test covers the two other corners of the triangle and the outgoing edges there. [Exact enumeration module](compact_shared_wall_star.py) · [Fixed-point checker](../../scripts/check_compact_shared_wall_star.py)
