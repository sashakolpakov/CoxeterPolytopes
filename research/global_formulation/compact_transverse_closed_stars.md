# Closed vertex neighborhoods at both diameter ends and in sixteen transverse directions

There are two infinite-volume Coxeter chambers in \(\mathbb H^9\) with the following properties. The marked diameter ends and all sixteen vertices \(\{v_i^+,v_i^-\}_{i=1}^8\) have nine edges with finite endpoints. Among all finite vertices the marked ends are the unique diameter pair, and the sixteen transverse vertices are precisely those farthest from the diameter line. At each transverse vertex all nine neighbors are strictly closer to that line. Moreover, all sixteen [transverse supporting inequalities](compact_transverse_extrema.md#eight-simultaneous-supports-from-actual-walls) hold on the whole chamber, certified by nonnegative combinations of actual walls. One construction uses \(D_9\) at all eighteen marked sites, and the other uses \(E_8+A_1\). Neither chamber is compact.

## Radial placement of the original closed neighborhoods

Use the eighteen walls and full list of finite vertices in one half of the corresponding [two-endpoint construction](compact_diameter_farthest_vertex_cone.md#constructing-replacement-mirrors-from-edge-lengths). Its vertex is \(v\), and \(h\in v^\perp\) is the inward unit direction toward the other end supplied there. Fix a future unit midpoint \(o\) and an orthonormal basis \(e_1,\ldots,e_9\) of \(o^\perp\). Put copies at the sites
\[
 V_d=C o+S d,\qquad S=\sqrt{C^2-1},\qquad
 (d,C)=
 \begin{cases}
 (\pm e_9,\sqrt{(1+10^{12})/2}) &\text{at the diameter ends},\\
 (\pm e_i,10{,}000),\quad 1\le i\le8 &\text{at the transverse sites}.
 \end{cases}
\]
Take the isometry sending \(v\) to \(V_d\) and \(-h\) to \(So+Cd\). All rotations on the remaining eight coordinates are allowed; choose the original reflected orientations at the two ends to retain their exact old mirrors. For a source vector \(W\), write \(a=-v\cdot W,\ b=-h\cdot W\). Its transported vector is
\[
 W'= A o+B d+U,\quad A=Ca+Sb,\quad B=Sa+Cb,\quad
 U\perp o,d,\quad H=\|U\|.
\]
For every wall normal in all eighteen copies the common estimates are \(A>50,\ 0<B/A<101/100,\ H/A<1/50\). If two wall normals belong to different copies, their radial directions have nonpositive mutual product. Their Lorentz product divided by \(A_1 A_2\) is at most
\[
 -1+(B_1/A_1)(H_2/A_2)+(B_2/A_2)(H_1/A_1)+(H_1/A_1)(H_2/A_2).
\]
The upper bound plus \(1/(A_1A_2)\) is strictly negative, so all the cross pairs are ultraparallel. All \(324\) walls are genuine and have \(o\) strictly inside. Indeed the sum of unit normals in a cross pair is future timelike, so a point on one mirror satisfies the other halfspace strictly. Every finite supporting intersection in a copy survives, and a finite supporting intersection uses walls from just one copy. Thus copying the previously complete local list gives all \(198\) finite vertices for \(D_9\), or \(180\) for \(E_8+A_1\).

All other finite vertices in each copy satisfy \(A<C\), hence belong to the open ball about \(o\) through the central vertex of that copy. This proves the diameter claim with \(\cosh\Delta=10^{12}\). Let \(R=\operatorname{arcosh}10{,}000\), \(r=\tanh R\), and \(T=\operatorname{span}(e_1,\ldots,e_8)\). At a transverse site the hyperbolic distance to the diameter line is \(R\). Any other vertex of its copy has distance to the line bounded by its strictly smaller distance to \(o\). At a diameter-end copy the transverse length of every noncentral vertex is \(H<\sinh R\), uniformly on the recorded list. All sixteen sites are therefore transverse maxima among the finite vertices. The later steps of the successive transverse-maximum selection on those vertices can use sites on the remaining orthogonal axes. All other vertices then remain bounded by their first transverse distance. [Exact estimates for the two chambers](../../results/compact_orthogonal_stars_20261226.json) · [Checker](../../scripts/check_compact_orthogonal_stars.py)

## The actual supporting wall combinations

Write \(w_x=\Pi_T x/(-o\cdot x)\) for the transverse Klein coordinates. All finite vertices satisfy \(\|w_x\|\le r\); equality occurs only at the sixteen sites with \(w_{v_i^\pm}=\pm r e_i\). For transverse copies this follows from \(A<C\). For the diameter-end copies the checked inequality is \(H<r A\). The eight positive sites maximize the absolute transverse determinant of the finite vertices by Hadamard's inequality. Their dual basis is \(h_i=e_i/r\), and the negative sites are the lower supporting points with \(\beta_i=1\).

There is a direct positive combination of actual wall normals proving \(h_i\cdot w_x\le1\) on the **entire chamber**, and another for \(-h_i\). At \(v_i^\pm\),
\[
      o\pm h_i=\frac{So+C(\pm e_i)}{S}.
\]
The numerator is precisely the outward radial tangent, the transported vector \(-h\). If \(u_j\) are the nine source edge directions and \(G^{-1}\) is the inverse of the incident unit-normal Gram, \(n_j\cdot u_k=-\delta_{jk}/\sqrt{(G^{-1})_{jj}}\). Hence
\[
      -h=\sum_{j=1}^9 (h\cdot u_j)\sqrt{(G^{-1})_{jj}}\,n_j .
\]
Every coefficient is strictly positive in both constructions. Dividing by \(S\) supplies the claimed supporting weights, with the prescribed evaluations at all eight positive sites and the two diameter endpoints.

## Directions at infinity and a two-column test

Every unit \(z\in T\) with \(\max_i|z\cdot e_i|\le19/20\) gives a strict ideal direction \(o+z\). Indeed its product with a normal divided by that normal's \(A\) is at most \(-1+(19/20)(101/100)+1/50<0\). An open subset of the full ideal sphere survives, so the chamber has infinite volume. In fact each outward wall cap on the ideal \(8\)-sphere has threshold \(t=A/\sqrt{1+A^2}\), with \(1-t<1/5000\). Its normalized measure is \((35/32)\int_t^1(1-x^2)^3\,dx\le(35/16)(1-t)^4\). Even the sum over all \(324\) walls is smaller than \(324\cdot35/(16\cdot5000^4)\).

In a compact chamber a globally maximal transverse determinant also bounds every **two-column** exchange by one in absolute value. Fix \(i,j\) and two arbitrary chamber points \(x,y\). In dual coordinates this gives
\[
 \left|(h_i\cdot w_x)(h_j\cdot w_y)-(h_i\cdot w_y)(h_j\cdot w_x)\right|\le1 .
\]
It holds at every pair of vertices by replacing columns \(i,j\) of the maximal basis, and then at all chamber points by bilinearity on their Klein convex hull. A basis that is only locally maximal under single replacements need not have this property.

Both constructed chambers violate this inequality on their full set of points for **every finite projected-vertex basis**, even with only one pair \(i,j\) specified. For such a basis \(w_1,\ldots,w_8\), its dual satisfies \(\langle h_i\wedge h_j,w_i\wedge w_j\rangle=1\), so \(\|h_i\wedge h_j\|\ge1/r^2\). Choose an orthonormal basis \(a,b\) of the plane spanned by \(h_i,h_j\) with both vectors having every coordinate of magnitude at most \(19/20\). Such a choice exists in every transverse two-plane. The sum of the squared lengths of the eight coordinate-axis projections onto the plane is two, so at most two projections have norm above \(19/20\). On the angle circle modulo \(\pi/2\), each such projection rules out an interval of length at most \(2\arccos(19/20)\). Two intervals cannot cover the circle since \(19/20>\cos(\pi/8)\).

The geodesics from \(o\) in directions \(a,b\) lie in the chamber all the way to infinity. Taking one point on each ray with transverse Klein coordinates \(t a,t b\) for \(r<t<1\), the absolute two-column determinant is \(t^2\|h_i\wedge h_j\|>1\). Restricting this exchange test to the existing finite vertices would miss the violation. These computations identify the distinction between finitely many closed vertex neighborhoods and the full-chamber comparison; they give no exclusion of dimension nine.

## Prescribing any finite set of transverse directions

Let \(\mathcal A\subset S(T)\) be any nonempty finite set. Keep both signs of its directions, omitting duplicates, and the two axial directions \(\pm e_9\). Put the same calibrated stars on these rays at radius \(R\) transversely and \(R+c\) axially, for a fixed \(c>0\). At every wall \(a+b>0\): this follows from the positive inward axis coefficients for the incident walls, and from \(h\cdot u_i<t_i\) for the entering walls. The latter strict sign follows from the certified positive bisector margins in the source construction. Thus \(A\to\infty,\ B/A\to1,\ H/A\to0\) uniformly across the finitely many source normals as \(R\to\infty\). The Lorentz product of normals from sites \(d,d'\), divided by their respective time coordinates, tends to \(d\cdot d'-1<0\). All mixed pairs are consequently ultraparallel for sufficiently large \(R\).

For a noncentral source vertex the limiting ratio of its midpoint time to the site's time is \(a+b=-Y\cdot(v+h)<1\). Indeed the source midpoint-ball check gives \(h\cdot z>1-\sqrt{1-\|z\|^2}\) in the source Klein coordinates \(Y=(v+z)/\sqrt{1-\|z\|^2}\). All such vertices therefore have smaller distance to \(o\) than their own site, and the axial copies' distances to the diameter line stay bounded. The two ends give the unique diameter on the finite-vertex hull, while precisely the transverse sites attain its largest distance to that line. For every \(d\in\mathcal A\), the true incident walls on its two sites certify \(|d\cdot w_x|\le\tanh R\) throughout the chamber. Fix any other unit direction \(z\) different from all sites. Each normalized wall slack at \(o+z\) tends to \(1-d\cdot z>0\) with the inward sign. An open ideal patch survives. Thus an arbitrarily large **fixed finite list** of directions can have globally supported slabs and fully closed neighborhoods at the prescribed maxima in a single infinite-volume Coxeter chamber. The required radius depends on the list.

## Keeping the whole projected polytope and every column exchange

A different construction satisfies every transverse determinant exchange on the entire chamber, as well as the diameter and transverse-maximum comparisons on the finite vertices. Begin with the matched 111-wall chamber. Write \(e\) for the unit normal to its middle section. Its eleven belt normals are perpendicular to \(e\) and cut out Bugaenko's compact \(P_8\) there. For **each** of the 41 middle vertices \(y_k\), the chamber has the two actual finite vertices
\[
     X_k^\pm=\sqrt{1+t_k^2}\,y_k\pm t_k e .
\]
There is a base point \(o\) in the strict interior of \(P_8\) such that **both** \(o+e\) and \(o-e\) satisfy every old wall strictly. Indeed, the recorded uncovered edge point has strict end and cap inequalities on both signs. Perturb its base point towards the interior to make every belt inequality strict, preserving all the finitely many strict inequalities. Their midpoint \(o\) is then strictly inside all 111 halfspaces. [Finite poles and strict escape](compact_nine_midpoint_bridge.md#closing-the-normal-geodesics-over-all-41-middle-vertices) · [Source bounds](../../results/compact_nine_midpoint_polar_caps_20261226.json)

Let \(T=(o,e)^\perp\), let \(f_1,\ldots,f_8\) be an orthonormal basis of \(T\), and write \(K\) for the Klein image of \(P_8\) at \(o\). Every chamber point \(x\) satisfies \(w_x=\Pi_T x/(-o\cdot x)\in K\). This follows by dividing the eleven belt inequalities by \(-o\cdot x>0\); they only see \(o+w_x\). Each extreme point of \(K\) is the projection \(w_{X_k^+}=w_{y_k}\) of a finite vertex. Consequently the full projected chamber equals \(K\), by convexity of its Klein image and of linear projection.

To make the axis \(\mathbb H^9\cap\operatorname{span}(o,e)\) the diameter line of the finite vertices, insert two of the calibrated 18-wall stars at distance \(R+c\) on directions \(\pm e\) for fixed \(c>0\). Also insert sixteen stars at radius \(R\) on distinct directions
\[
      d_i^\pm=\cos\theta\,e\ \pm\ \sin\theta\,f_i,\qquad i=1,\ldots,8 .
\]
Choose one fixed \(0<\theta<\pi/2\) sufficiently small that all sixteen directions give strictly surviving old ideal points. Keep one more distinct direction in the same open escape patch. For each new wall normal transported to direction \(d\), its vector divided by its midpoint time \(A\) tends to \(o+d\), with \(A\to\infty\). Thus every mixed new–old product tends to minus infinity. For different new sites the product divided by both midpoint times tends to \(d\cdot d'-1<0\). For sufficiently large \(R\), every mixed wall pair has product below \(-1\), and \(o\) satisfies all the halfspaces strictly. Their normal sum is future timelike. Each wall of a mixed pair therefore lies strictly inside the other halfspace. Every facet and finite vertex of each of the nineteen groups survives. A finite vertex cannot use walls from different groups, so the entire finite-vertex set is their union.

The old finite vertices form a fixed finite set. At every new site the other finite vertices in its star have smaller midpoint time for sufficiently large \(R\), by the strict source inequality \(a+b<1\). The two axial central sites are antipodal on the sphere of radius \(R+c\) and every other finite vertex lies strictly inside it. They give the unique diameter pair of finite vertices. At the sixteen tilted sites the transverse length is \(\sinh R\sin\theta\). For a noncentral vertex \(Y\) in a tilted star, the boost formula gives
\[
   \frac{\Pi_T Y'}{\sinh R}
           \longrightarrow (a+b)\Pi_T d_i^\pm,\qquad
   0<a+b<1 .
\]
The transverse lengths of all old vertices and both axial stars remain bounded. Hence the sixteen tilted sites are precisely the finite vertices farthest from the diameter line, with all nine neighbors strictly closer. Orthogonality of the \(f_i\) also lets the successive residual-subspace maxima choose central sites in unused directions. The separately reserved ideal direction survives strictly for sufficiently large \(R\), since its normalized products with new normals tend to \(d\cdot d'-1<0\). The resulting 435-wall chamber has infinite volume.

All 41 finite pole pairs and all eleven belt walls still occur, so the full transverse projection is still exactly \(K\). Select eight projected base vertices maximizing the absolute determinant among base-vertex tuples, and choose finite poles over them. They are independent since \(K\) has interior in \(T\). Replacing **any number** of columns by projections of arbitrary points of the entire 435-wall chamber cannot increase this determinant. Multilinearity expresses each replaced determinant as a convex combination of determinants of base-vertex tuples. These maximizers may differ from the farthest vertices for hyperbolic tube distance: the first comparison uses \(\Pi_T x/(-o\cdot x)\), whereas the second uses \(\|\Pi_T x\|\). The construction thus passes all orders of projected exchange with the same axis as its actual finite-vertex diameter. Points on a surviving tilted ray have unbounded hyperbolic distance to that axis. Imposing a tube bound on **all chamber points** or an angular covering in the full nine-dimensional tangent space detects this escape. This last construction is a large-radius existence proof using the checked source chambers, without a numerical choice of the gluing radius.

## Two conditions that detect the remaining escape

The first is combinatorial. Each marked central site has 36 incident two-faces, one for each unordered pair of its nine edge directions. In the \(E_8+A_1\) star all nine entering walls are pairwise ultraparallel. The first neighbors have only the central site as a finite neighbor; all 72 outward edge germs at those neighbors are unfinished. In the \(D_9\) star precisely the first two entering walls meet. The one additional finite vertex closes the quadrilateral on these directions; the other 70 outward germs remain unfinished. Indeed distinct first neighbors share only seven incident walls, whereas the extra vertex shares eight with each of the first two neighbors and at most seven with the others. No mixed-group wall can close any of these germs, by ultraparallelism. Thus a requirement of finite endpoints for every edge out of **each first neighbor** rejects each marked star in both constructions. [Complete incident supports for the source stars](compact_diameter_farthest_vertex_cone.md#constructing-replacement-mirrors-from-edge-lengths)

The second is metric. Write a homogeneous chamber vector as \(x=x_0 o+x_1 e+y\), \(y\in T\). For future timelike \(x\), bounding the hyperbolic distance to the axis by \(R>0\) is equivalent to
\[
     x_1^2+\coth^2 R\,\|y\|^2\le x_0^2 .
\]
The axial end tangent supports in a compact chamber with diameter \(\Delta\) give \(|x_1|\le\tanh(\Delta/2)x_0\). To see this, the outgoing tangent of the axial line at either end supports the chamber: differentiating the distance to the opposite end on every inward edge gives the required sign. The chamber lies in its tangent cone at that vertex. Hence if the tube inequality holds throughout the chamber, its Klein squared norm is bounded above by
\[
     \tanh^2 R+(1-\tanh^2 R)\tanh^2(\Delta/2)<1 .
\]
The closed intersection of the wall halfspaces in hyperbolic space is then compact. The 435-wall example distinguishes checking the tube on the finite vertices from checking it throughout the chamber.
