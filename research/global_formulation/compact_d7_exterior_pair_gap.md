# Three exterior facets at a marked \(D_9\) diameter endpoint

Let \(F=P\cap K^\perp\) be the distinguished polygon at the marked endpoint in a hypothetical compact nine-dimensional chamber. The seven unit normals in \(K=D_7\) are numbered \(1,\ldots,5\) along the stem from its long tip to its hub, and \(6,7\) at the fork leaves. Write \(G\) for their Gram matrix, \(C=G^{-1}\), \(z_j\) for the negative unit dual of the \(j\)-th normal, and \(m\) for the number of sides of \(F\). Then at least three original facets are disjoint from \(F\). In particular the chamber has at least \(m+10\) distinct original facets at this endpoint.

The [escape-ray construction](compact_d7_polygon_completion.md) forces an exterior first wall for all seven axial directions, except in the stated \(D_8\) quadrilateral where it forces the six other than the long tip. Assume there are at most two exterior walls. The [complete label test](compact_d7_exterior_cover.md) gives the same sole pair of masks covering either set. Before any cross-direction test there are exactly two labeled pairs realizing the cover, exchanged by the fork symmetry, as recorded by the count of covering pairs in the [exact output](../../results/compact_d7_exterior_cover_20261225.json). Write \(A\) for the wall with label five only at node 1, and \(B\) for the wall with labels three and four at nodes 6 and 7 and orthogonality elsewhere. The available deletions for \(A\) are \(1,2,3,4\), and those for \(B\) are \(5,6,7\). Thus, at any polygon anchor giving escape from the polygon and \(K\) in directions \(z_4,z_5\), the actual first walls in these two directions must respectively be \(A,B\). This step requires the two labeled pairs already before the cross-direction test, since some branches only provide a common anchor for selected arcs.

## One anchor for the arc from 4 to 5

Take the whole unit arc \(z\) in the positive span of \(z_4,z_5\). On a nonexceptional polygon the common-perpendicular foot \(y\) on \(w_1\) serves every negative-chamber unit direction by the escape-ray construction. In the exceptional quadrilateral put \(g=-n_2\cdot v\), where \(v\) is the sole return side. The \(w_1\) side has length \(s\). At distance \(t\) from its \(v\)-corner, the normalized heights against \(v,n_2\) are \(\sinh t,\sinh(s-t)\). These heights must dominate the normalized projections of \(z\) against the respective walls. The two other polygon normals are orthogonal to \(K\).

In orthonormal coordinates on the span of \(K\), choose the stem duals \(z_j=(f_1+\cdots+f_j)/\sqrt j\), \(1\le j\le5\), with \(f_i\) the coordinate unit vectors. The first four coordinates of \(z\) are equal and only its first five coordinates can be nonzero. Its required height against \(n_2\) is \(z\cdot f_1\le1/2\).

* For a \(D_8\) attachment the return side needs that same height. Since \(\cosh s=1+2g\), the midpoint gives both heights \(\sqrt g\). Here \(g\ge1/\sqrt2\), so the midpoint works throughout the arc.
* For an \(E_8\) attachment the return side needs \(z\cdot(f_1+\cdots+f_6\pm f_7)\le\sqrt5\), by its support and Cauchy–Schwarz. Here \(\cosh s=1+4g\ge 2+\sqrt5>4\), including the finite label five. Choose \(t=\operatorname{arsinh}\sqrt5\). Since
  \[
  \cosh\!\left(\operatorname{arsinh}\sqrt5+\operatorname{arsinh}(1/2)\right)
     =(\sqrt{30}+\sqrt5)/2<4,
  \]
  the other height exceeds \(1/2\) and the anchor is on the side.

Thus one point \(Y\in F\cap w_1^\perp\) serves the two endpoints and the full intervening arc in every branch. All rays \(X_z(t)=(\cosh t)Y+(\sinh t)z\) satisfy all \(K\) and polygon-side half-spaces for \(t\ge0\).

## Quantitative obstruction to the two labeled walls

Put \(\alpha=\cos(\pi/5)=(1+\sqrt5)/4\), \(\beta=\cos(\pi/4)=1/\sqrt2\), and let \(a,b\) be the contact columns of \(A,B\) with \(K\), equal to minus their pairings with the ordered normals. Thus \(a_1=\alpha\), \(\{b_6,b_7\}=\{1/2,\beta\}\), with all other entries zero. With the unit-root normalization \(C_{ij}=2\min(i,j)\) on the stem, \(C_{i6}=C_{i7}=i\) there, \(C_{66}=C_{77}=7/2\) and \(C_{67}=5/2\). Consequently
\[
  M_A^2=a^TCa-1=2\alpha^2-1,\qquad
  M_B^2=b^TCb-1=21/8+5\beta/2-1,\qquad
  k=a^TCb=\alpha(1/2+\beta).
\]
The projections \(\bar A,\bar B\) to the Lorentzian three-space \(K^\perp\) have squares \(-M_A^2,-M_B^2\), both negative. They are future timelike since they pair strictly negatively with the future unit \(Y\), a point of \(F\) disjoint from both exterior facets. Their respective heights \(h_A=-Y\cdot A\) and \(h_B=-Y\cdot B\) obey the strict bounds
\[
   h_A<z_4\cdot A=\frac{2\alpha}{\sqrt8},
   \qquad
   h_B<z_5\cdot B=\frac{5(1/2+\beta)}{\sqrt{10}} .
\]
Indeed the corresponding wall is reached at a positive finite parameter, when \(h=(\tanh t)z\cdot w\). Compactness supplies the finite parameter and the masks identify the wall at each endpoint.

In the rest frame at \(Y\), the spatial lengths of \(\bar A,\bar B\) are \(\sqrt{h_A^2-M_A^2}\), \(\sqrt{h_B^2-M_B^2}\). The reverse timelike Cauchy inequality and ordinary spatial Cauchy inequality yield
\[
  M_A M_B-k
    \ \le\ -A\cdot B\
    \le h_Ah_B+\sqrt{(h_A^2-M_A^2)(h_B^2-M_B^2)}-k .
\]
All decimal bounds in the following arithmetic are exact terminating rationals. From \(0.809<\alpha<0.810\) and \(0.707<\beta<0.708\), verified by squaring, one has
\[
 M_A>0.555,\quad M_B>1.840,\quad 0.975<k<0.980,\quad
 h_A<0.574,\quad h_B<1.912 .
\]
For the two mass bounds, \(2(0.809)^2-1>(0.555)^2\) and \(21/8+5(0.707)/2-1>(1.840)^2\). For \(k\) use \(0.809(1.207)>0.975\) and \(0.810(1.208)<0.980\). For the heights use \(2(0.810)^2/4<(0.574)^2\) and \(25(1.208)^2/10<(1.912)^2\). It follows that
\[
  -A\cdot B>0.555(1.840)-0.980>0.04 .
\]
For the upper bound, \(0.574(1.912)<1.10\), \((0.574)^2-(0.555)^2<0.022\), \((1.912)^2-(1.840)^2<0.28\), and \(0.022(0.28)<(0.08)^2\). Therefore
\[
     -A\cdot B<1.10+0.08-0.975=0.205<1/2 .
\]
Distinct physical walls in an acute Coxeter chamber have negative contact magnitude zero or at least \(1/2\), including ultraparallel walls. This excludes both labeled wall pairs.

## A second exclusion by spherical links

If the two walls are perpendicular, the Schur complement over \(K\) in their common Gram is \(\left(\begin{smallmatrix}-M_A^2&-k\\-k&-M_B^2\end{smallmatrix}\right)\). Its determinant is positive by \(M_A M_B>k\), and it is negative definite. Two negative directions cannot occur in the ambient Lorentz space.

For \(q=-A\cdot B\ge1/2\), the first-wall scores \(z\cdot A/h_A,z\cdot B/h_B\) swap their strict order between \(z_4,z_5\). Their maximum exceeds one on the entire arc by compactness. At an equality point both walls are reached at the same finite parameter, retaining all of \(K-\{4,5\}\). The original normals at nodes \(2,1,A,B\) consequently lie in a spherical link. Their Gram is the four-node path with successive negative contacts \(1/2,\alpha,q\). Its determinant is
\[
    (1-1/4)(1-q^2)-\alpha^2
       \le 9/16-\alpha^2<0,
\]
which excludes such a link. Together the two exclusions exhaust the Coxeter possibilities for \(A,B\). The resulting lower bound concerns the facet count at this marked endpoint; chambers with more exterior facets require additional constraints.
