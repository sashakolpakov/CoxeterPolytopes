# A uniform length cap on the third \(D_9\) edge

Let \(p\) be a selected \(D_9\) diameter endpoint and \(x\) the Klein direction of its far endpoint, with \(\|x\|<1\). Number the old nodes \(0,\ldots,8\) starting at the long tip, and write \(d_i\) for their unit edge duals. Then \(\|x-d_2\|>1/64\). In particular the third edge has \(\sinh L_2<8192\). This holds for every assignment of the other closers and every facet count.

Suppose \(\|x-d_2\|\le1/64\). The true half-edge lengths obey \(\tanh(L_i/2)\le x\cdot d_i\). For the edge on 6 and the two fork leaves the resulting bounds are

\[
 x\cdot d_6\le\sqrt{3/7}+1/64< \frac{\sqrt6}{\sqrt7+1},\qquad
 x\cdot d_7,\ x\cdot d_8\le 1/\sqrt3+1/64<\frac{\sqrt7}{3+\sqrt2}.
\]

The first right-hand side is \(\tanh(\operatorname{artanh}(d_5\cdot d_6)/2)\), because \(d_5\cdot d_6=\sqrt{6/7}\). The second is the same half-angle tangent for \(d_6\cdot d_s=\sqrt{7/9}\), \(s=7,8\).

In a compact nonobtuse hyperbolic polygon of four or more sides, a side \(L\) at a corner of cosine \(k\) has \(\tanh L>k\). Indeed the supporting lines of the two neighboring sides have positive distance. Nearest projection of any chamber point onto either line lies on its side segment because the endpoint angles are nonobtuse. A closest pair therefore gives the common perpendicular. Resolving the two normals about \(L\) gives negative inner product \(\cosh L\sqrt{1-k^2}\sqrt{1-k'^2}-kk'>1\) for the other corner cosine \(k'\). Consequently each of the pairs \(5,6\), \(6,7\), \(6,8\) bounds a triangle at \(p\). The two rays of a triangular two-face end on the same entering facet. By transitivity all four directions share one wall \(W\).

Any minimal nonface inside the incident walls together with \(W\) contains \(W\) and each old wall of those four directions: deleting any one of the four gives a set incident to a finite vertex. The order-five bound on Lannér diagrams therefore makes precisely \(5,6,7,8,W\) a Lannér diagram. The four old nodes form \(D_4\) with center 6. If \(W\) has two bonds to them the path between the attachments and \(W\) gives a proper cycle of at most four nodes, contradicting ellipticity. If it has only one bond, its label is at most four: delete an unattached fork leaf, leaving an \(A_8\) chain and \(W\) incident to a finite vertex. Every diagonal of the inverse unit \(A_8\) Gram is at least \(16/9\), so even one order-five bond exceeds its unit Schur bound. At the center 6 the \(A_8\) inverse diagonal is \(28/9\), allowing at most a simple bond there. The \(D_4\) inverse diagonals are 4 at its center and 2 at its leaves. The squared projection of \(W\) to this \(D_4\) is therefore at most one, contradicting its negative Schur pivot. Zero bonds give the same contradiction.

Finally \(\|x-d_2\|^2\le2(1-x\cdot d_2)\) gives \(x\cdot d_2<1-1/8192\). Applying \(\sinh L=2u/(1-u^2)<1/(1-u)\) for \(u=\tanh(L/2)\) proves the stated finite cap. This quantitative version of the [three-face exclusion](compact_angular_diameter_edges.md#one-more-direction) settles the third-axis escape on every branch of the [long-edge analysis](compact_d9_unbounded_length.md), including the entire infinite second-label range.
