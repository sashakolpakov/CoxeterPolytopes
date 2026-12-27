# Three neighbours at the same transverse maximum

Fix precisely dimension nine and use the diameter ends \(p,q\) and the transverse maximizing vertex \(v\) of the [registered three-frame construction](compact_diameter_transverse_mark.md). Use the same \(p,q,v\) for all the outgoing edges. Write \(G\) for the numbered spherical link Gram at \(v\), \(D=G^{-1}\), \(r=1/(-p\cdot q)\), \(a=-rp\cdot v\), \(b=-rq\cdot v\). The parent carries \(X=Dl,Y=Dm\) with \(l_j=-rp\cdot\nu_j,m_j=-rq\cdot\nu_j\). These coordinates are nonnegative. All comparisons below hold for every choice of numbering of the nine incident normals \(\nu_j\).

## The actual endpoint of every edge

Let \(T=\operatorname{span}(p,q)^\perp\), with projection \(P_T\), and let \(d_i=-\sum_jD_{ij}\nu_j/\sqrt{D_{ii}}\) be the unit edge tangent releasing facet \(i\). Then \(p\cdot d_i=X_i/(r\sqrt{D_{ii}})\) and \(q\cdot d_i=Y_i/(r\sqrt{D_{ii}})\). The genuine neighbour at distance \(L_i\) has unit representative \(v_i=v\cosh L_i+d_i\sinh L_i\). Expanding \(\|P_Tv_i\|^2\le\|P_Tv\|^2\) gives
\[
 \tanh L_i\le\frac{-2P_Tv\cdot P_Td_i}{\|P_Tv\|^2+\|P_Td_i\|^2}=
 \frac{2\sqrt{D_{ii}}[(b-ra)X_i+(a-rb)Y_i]}
 {D_{ii}(2ab-r(a^2+b^2))+2X_iY_i-r(X_i^2+Y_i^2)}.
\]
The denominator on the left is positive since \(\|P_Tv\|>0\), and the denominator on the right is its positive multiple \(r(1-r^2)D_{ii}\). Both endpoints enter every comparison through the same projection operator. In the compact eight-dimensional control the registration recomputes the transverse norm from the two endpoints, identifies the farthest vertex among all 41, and verifies the expanded inequality along all eight of its actual edges directly in the Lorentz model.

## Three short sides would give one impossible closing wall

Suppose the marked Gram contains the \(D_6\) component with consecutive chain \(0,1,2,3\) and fork tips \(4,5\) at node 3. Inverse diagonals at nodes \(2,3,4,5\) are \(6,8,3,3\). Normalization of inverse entries gives squared edge cosines \(K_{32}^2=3/4\) and \(K_{43}^2=K_{53}^2=2/3\). Thus the three inequalities
\[
 \tanh^2 L_3\le 3/4,\qquad \tanh^2 L_4\le2/3,\qquad
 \tanh^2 L_5\le2/3
\]
force one closing wall \(W\) for edges \(2,3,4,5\). Indeed a nontriangular two-face has each incident side's hyperbolic tangent strictly greater than its corner cosine. Apply this first to \((3,2)\) and then to \((4,3),(5,3)\). A triangular two-face has the same closing wall on the two edges. The argument uses the original chamber's polygonal faces and simple vertices. [Short-side and missing-face proofs](compact_angular_diameter_edges.md#three-local-facts)

A minimal nonface among the nine old walls and \(W\) must contain \(W\) and those four old walls since deleting each of the four leaves an actual neighbouring vertex in the intersection. The compact Lannér order bound makes these five walls the full minimal nonface. In the induced \(D_4\) on \(2,3,4,5\), a closing wall with two bonds would create a three- or four-cycle on a proper subset. Its Gram cannot be positive definite since the cycle with simple bonds already has null all-ones vector. With zero attachments the five-wall Gram stays positive definite. With a single attachment of cosine \(c\) at node \(k\), the negative determinant requires \(c^2(D_{D_4})_{kk}>1\). If \(k\) is the center, this requires a label at least four. The center with two old leaves and \(W\) then has total incident cosine-square sum at least \(1/4+1/4+1/2=1\), contradicting ellipticity of a proper subset. At any \(D_4\) tip its inverse diagonal is 2, so the attachment must have order at least five.

If its tip is 2, release old tip 4. The neighbouring link retains the star on \(W,1,2,3\), with cosine-square sum at node 2 greater than one. If its tip is 4 or 5, release the other tip. The neighbouring link retains the five-node path \(W,k,3,2,1\). With first bond cosine \(c\) and three simple bonds, its determinant is \(5/16-c^2/2<0\) since \(c^2\ge(3+\sqrt5)/8>5/8\). Any additional bonds only worsen the obstruction. Indeed the smallest eigenvalue of a symmetric Coxeter Gram is \(1-\rho(I-G)\) and the spectral radius of a nonnegative matrix increases weakly when entries increase. Thus a spherical neighbouring link is impossible in all cases. The same obstruction to a common closer at a terminal \(D_4\) is used at other marks in the [diameter-edge proof](compact_angular_diameter_edges.md).

## A row in the frozen moment coordinates

Put \(r_0=1/10000, a_0=(1+r_0)/2,\epsilon=1/1000\), \(t=(X_4+Y_4)/2\), and \((s_3,s_4,s_5)=(2,1,1)\). Let \(C_{ij}=-G_{ij}\) for \(i<j\), and let \(C^*_{ij}=1/2\) on the five named \(D_6\) bonds and zero elsewhere. Define
\[
 B=25(t-1/6)^2+
 \epsilon^{-2}\left[(a-a_0)^2+(b-a_0)^2+(r-r_0)^2+
 \sum_{i=3}^5\big((X_i-s_it)^2+(Y_i-s_it)^2\big)\right]
 +100\sum_{i<j}(C_{ij}-C^*_{ij})^2 .
\]
Every actual marked chamber satisfies \(B\ge1\). Indeed \(B<1\) implies every bond cosine is within \(1/10\) of its specified value. The gap from zero to \(1/2\) and the gap from \(1/2\) to \(\cos(\pi/4)>7/10\) force precisely the named \(D_6+3A_1\) link. This inference tests all 36 pairs and allows every other spherical link and all Coxeter labels in the model. It also gives \(0\le t<11/30\), \(|a-a_0|,|b-a_0|,|r-r_0|<\epsilon\), and \(|X_i-s_it|,|Y_i-s_it|<\epsilon\).

The checker covers this whole interval by 110 equal closed intervals. For each interval \([u,v]\) and each of the three axes, put \(l=\max(0,s_i u-\epsilon),h=s_i v+\epsilon\), \(a_{\pm}=a_0\pm\epsilon\), \(r_+=r_0+\epsilon\), \(j=D_{ii}\). The squared edge cap is bounded above by
\[
 \frac{j(4 a_+h)^2}
 {[2j(a_-^2-r_+a_+^2)+2(l^2-r_+h^2)]^2}.
\]
For every interval the denominator before squaring is positive. The routine checks, as rational inequalities, that all these bounds are strictly below their respective three squared edge cosines. This would force the impossible common closer. Averaging \(B-1\) supplies one affine nonnegative scalar in each parent pair cell, with the mass of that cell multiplying constants. The row is invariant under exchanging \(p,q\), and the other labelings of the walls also satisfy it. Its coefficients depend only on existing joint first and second moments.

## Testing the two marked assignments

The D6 fork coordinates in the original shared-wall point have \(X_i=Y_i=0\) for \(i=3,4,5\); thus \(B-1=-11/36\). The earlier [strict coverage repair](compact_transverse_bond_coverage.md) has \(X_i=Y_i=s_i(1-r_0)/3\) and all other penalty terms zero except \(25(t-1/6)^2\). This also violates the row. Testing these expressions on the saved point files establishes separation at the level of exact SDP moments, without assuming a particular atomic realization.

For a new completion keep all parent endpoint coordinates and the shared-wall law. In the third frame let \(d=(1-r_0)/2\). Put the common height \(d/3\) on each of node 3 and isolated node 6, using column \((2,4,6,8,4,4)^T\) for the inverse \(D_6\) Gram at node 3. The common energy stays \((d/3)^2+8(d/3)^2=d^2\); the axis 7 and 8 fluctuations stay as in the original point. At equal distances from the two diameter ends, \(X_i=Y_i\) gives squared cap \(4z/(1+z)^2\) with \(z=X_i^2/(D_{ii}a_0^2)\). At this new assignment all three squared caps strictly exceed the corresponding thresholds. The full checker prices all original and appended rows and cones. A moment assignment passing this test does not provide the walls and the lengths of a compact completion.
