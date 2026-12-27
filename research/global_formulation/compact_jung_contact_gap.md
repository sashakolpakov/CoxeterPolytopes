# A quantitative gap in the nine-dimensional diameter bound

Under the nine-dimensional all-center radius and vertex-type reductions, every compact Coxeter nine-chamber satisfies
\[
 \cosh\Delta>1101/100,\qquad
 D=\operatorname{sech}^2\Delta<10000/1212201.
\]
Here \(D\) is the existing positive diameter deficit. The improvement comes from testing the nine directions from one supporting vertex of the smallest enclosing ball against the same Coxeter tangent cone.

## Choosing the supporting vertices

Let \(\mathcal A\) consist of vertices that maximize distance from some strictly interior center of the chamber. The distance maximum over \(\mathcal A\) equals the maximum over the full chamber at every interior center, and hence at every point of the chamber by continuity. The smallest ball containing \(\mathcal A\) has center \(z\) in its convex hull, since nearest projection to the convex hull would otherwise strictly reduce all its vertex distances. Thus it contains the full chamber. The inherited unrestricted-center estimate gives \(M=\cosh^2 R\ge10\) at its radius \(R\). By the same unrestricted-center reduction, every member of \(\mathcal A\) contains a \(B_8,D_8\), or \(E_7\) simple-root subdiagram in its link. Indeed the seven allowed vertex types are \(B_9,D_9,B_8+A_1,D_8+A_1,E_8+A_1,E_7+A_2,E_7+I_2(7)\). In particular any ball center on the boundary is covered. [All-center hypotheses and enclosing-ball construction](compact_angular_contact_balance.md) · [Unrestricted-center case record](../../results/compact_energy9audit7_20261223.json) · [Radius comparison](compact_walls/projections.md#choosing-one-centre-near-a-diameter-endpoint)

At most ten contact vertices \(v_i\in\mathcal A\) have positive weights of sum one with \(\sum\lambda_i v_i=\sqrt M z\), by the center first variation and Carathéodory. Put \(d=\cosh\Delta\) and \(d_{ij}=-v_i\cdot v_j\). Taking scalar products with each \(v_i\) gives \(\sum_j\lambda_j d_{ij}=M\). The resulting weighted average, including \(d_{ii}=1\), gives the usual \(d\ge11\). Suppose \(d\le1101/100\). For every \(i\),
\[
 \lambda_i\le(d-M)/(d-1)\le1009/10000 .
\]
There must be ten vertices, and therefore \(\lambda_i\ge919/10000\).

For \(i\ne j\) write \(b_{ij}=d-d_{ij}\ge0\). The total pair deficit \(B=\sum_{i<j}b_{ij}\) satisfies
\[
 2(919/10000)^2 B
 \le d-M-(d-1)\sum_i\lambda_i^2
 \le9/1000 .
\]
Choose the contact with greatest weight as \(v_0\), so \(\lambda_0\ge1/10\). Its row of the same identity gives \((919/10000)b_0\le9/1000\) for \(b_0=\sum_{j\ne0}b_{0j}\). Consequently \(B<534/1000,\ b_0<98/1000\), and every off-diagonal distance cosine lies in \([1046/100,1101/100]\).

## The tangent Gram at the selected contact

Let \(u_j\) be the unit tangent at \(v_0\) pointing to \(v_j\), for \(1\le j\le9\). For distinct \(j,k\) its Gram entry is
\[
  K_{jk}=\Phi(d_{0j},d_{0k},d_{jk}),\qquad
  \Phi(a,b,t)=\frac{ab-t}{\sqrt{(a^2-1)(b^2-1)}} .
\]
At \((d,d,d)\) this is \(c=d/(1+d)\). On the stated cube each absolute partial derivative is at most \(1/100\). For example the first is \(|at-b|/[(a^2-1)^{3/2}\sqrt{b^2-1}]\), and the third is \(1/\sqrt{(a^2-1)(b^2-1)}\). Thus the error from \(K_0=(1-c)I+c\mathbf1\mathbf1^\top\) has off-diagonal magnitude at most \((b_{0j}+b_{0k}+b_{jk})/100\); its diagonal vanishes.

The matrix \(b\mathbf1^\top+\mathbf1 b^\top\), \(b=(b_{01},\ldots,b_{09})\), has operator norm at most \(6b_0\) by the rank-one norm bound. The symmetric matrix of deficits on the other nine vertices, with zero diagonal, has norm at most \(B-b_0\) by summing the individual off-diagonal pair matrices. Comparing quadratic forms on the vector of entrywise absolute values gives
\[
 \|K-K_0\|_{\rm op}\le(B+5b_0)/100<41/4000 .
\]
In particular \(K\) is positive definite. Let \(U\) have columns \(u_j\) in an orthonormal tangent frame, and use its polar decomposition \(U=QK^{1/2}\). The unit vector \(y=Q\mathbf1/3\) then gives
\[
 UU^\top=(1-c)I+9cyy^\top+E,\qquad \|E\|_{\rm op}<41/4000 .
\]

For each unit outward facet normal \(n_i\) at \(v_0\), all products \(n_i\cdot u_j\) are nonpositive because all nine target vertices belong to the chamber. Therefore \(n_i^\top UU^\top n_k\ge0\) for every pair. For every bond of the chosen spherical subdiagram \(n_i\cdot n_k\le-1/2\), so \(x_i=n_i\cdot y\) obeys
\[
 x_i x_k\ \ge\ \frac{(1-c)/2-41/4000}{9c}
 \ >\ 3/800 .
\]
The subdiagram is connected, hence all \(x_i\) there have the same sign.

## Three explicit spherical contradictions

For Gram matrix \(G\) of the selected unit normals let \(a=G^{-1}\mathbf1\). All \(a_i>0\). By the norm of \(\sum_i a_i n_i\) and the common sign just proved,
\[
 \sum_i a_i |x_i|\le\sqrt{\sum_i a_i}.
\]
Put \(h=3/800\). Each bonded pair satisfies \(|x_i|+|x_j|>2\sqrt h\).

* For \(D_8\), put the fork at node 5 in zero-based order. The weights are \((14,26,36,44,50,54,28,28)\) of sum 280. The two color classes have total weights 156 and 124. On edges \(01,12,23,34,45,56,57\), place \((434,580,536,1180,370,868,868)\). Their node sums are \(31a_i\) on the first color and \(39a_i\) on the second. Each edge thus contributes its listed weight times \(|x_i|/31+|x_j|/39>2\sqrt{h/(31\cdot39)}\) toward the left side. Its square exceeds \(4\cdot156\cdot124\,h>280\).
* For \(B_8\), put the heavy bond last. The first seven weights are \(a_i=i(15-i+\sqrt2)\) in one-based indexing, and the last is \(8+28\sqrt2\). Their sum is \(288+56\sqrt2<368\). The four successive disjoint pairs admit respective lower weights \(15,40,57,47\) at each end, of sum 159. The squared lower bound is \(4\cdot159^2 h>368\).
* For \(E_7\), the center has weight 96, with weights \(75,52,27\) along the long arm, \(66,34\) along the middle arm, and 49 on the short arm. Their sum is 399. Use weights 30,17,49 on the three edges from the center, 25,27 down the long arm and 34 down the middle arm. Every node has edge-weight sum at most its listed \(a_i\). The squared lower bound is \(4\cdot182^2h>399\).

All three contradict the unit-vector upper bound. This proves the stated diameter gap using the all-center reductions. In a convex occupation the weak inequality \(1212201D\le10000\) follows and uses only the existing total-energy coordinates. The [rational checker](../../scripts/check_compact_jung_contact_gap.py) verifies each coefficient, the permitted support list, and the three spherical weight calculations. The diameter gap alone leaves positive values of \(D\).
