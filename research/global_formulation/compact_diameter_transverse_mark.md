# A joint transverse maximum in dimension nine

Use the two diameter endpoints of the registered compact dimension-nine parent and the same scaled Gram data as in [Both ends of a diameter](compact_diameter_pair.md). Write \(p,q\) for their future unit vectors, \(r=1/\cosh d(p,q)\), and \(L\) for the complete geodesic through them. Choose a vertex \(v\) maximizing \(R=d(v,L)\). A metric tube about a geodesic is convex, so it contains the convex hull of its enclosed vertices. Therefore every chamber point has distance at most \(R\) from \(L\). Full dimension gives \(R>0\). The same maximizing vertex and the same numbering of its incident walls work for either ordering of the diameter ends. Average over the two orientations in an equal-type cell. The parent uses the unordered mixed-type cell with the specified orientation. In all cases keep the original parent variables, constraints and 26 free potentials.

## Three frames for the same vertex

With parent outward wall frames \(n_i,e_j\), put \(a=-rp\cdot v,\ b=-rq\cdot v,\ h_i=-rn_i\cdot v,\ k_j=-re_j\cdot v\). Since every vertex pair has distance at most the diameter, \(r\le a,b\le1\). Each \(h_i\) lies in \([0,a]\), by containment and the squared norm \(a^2-r^2\) of the projection of \(rv\) to \(p^\perp\). The analogous interval at \(q\) is \([0,b]\). Taking the inner products of that projection with itself, with the projection of \(rq\), and with the whole other wall frame gives
\[
 h^TA^{-1}h=a^2-r^2,\qquad h^TA^{-1}f=a-rb,\qquad
 Z^TA^{-1}h+rk=ag .
\]
Use all three equations after exchanging the endpoints as well. The projection of \(v\) to \(\operatorname{span}(p,q)\) has squared norm \(-(2ab/r-a^2-b^2)/(1-r^2)\), from the inverse two-endpoint Gram matrix. Consequently \(u=r^2,\ c=a^2+b^2,\ W=(1-r^2)\sinh^2 R\) satisfy
\[
 rW=2ab-r(c+1-u).
\]
The cone with diagonal \(W,1/W\) and off-diagonal 1 encodes strict positivity in every actual lift.

Give the nine incident outward normals at \(v\) any fixed numbering. Write \(G\) for their positive definite Gram matrix and \(C_{ij}=-G_{ij}\) for distinct indices. Put \(l_i=-rp\cdot\nu_i,\ m_i=-rq\cdot\nu_i,\ X=G^{-1}l,\ Y=G^{-1}m\). The vectors \(l,m,X,Y\) are nonnegative because all original wall inequalities hold and a positive definite matrix with nonpositive off-diagonal entries has nonnegative inverse. The two projected vectors \(-rp+av,-rq+bv\) in \(v^\perp\) have respective squared norms \(a^2-r^2,b^2-r^2\) and mutual inner product \(ab-r\). Their expansions in the wall frame give \(l^TX=a^2-r^2,\ m^TY=b^2-r^2,\ l^TY=m^TX=ab-r\ge0\). The Gram matrix of these two vectors together with all nine original normals is positive semidefinite.

For each pair introduce indicators \(e,s\) of a nonright bond and a simple bond respectively. Then \(0\le s\le e\le1\) and
\[
 \tfrac12s+\tfrac7{10}(e-s)\le C_{ij}\le\tfrac12s+e-s .
\]
The [all-right exclusion](compact_transverse_orthogonal_edges.md) and the exclusions for a single heavy bond [at orders four and five](compact_transverse_small_dihedral_links.md) and [at larger orders](compact_transverse_dihedral_links.md) imply \(\sum_{i<j}(e_{ij}+s_{ij})\ge2\). The inequality allows a single simple bond. These are geometric inputs to the uniform lift, whose independent source review is pending.

## A maximality comparison for every subset of either endpoint frame

For any nonempty subset \(S\) of the walls at \(p\), write \(z=f_S^TA_S^{-1}f_S\). The correction \(t=\sum_i(A_S^{-1}f_S)_in_i/r\) is a nonnegative combination of the selected normals. Thus \(Q=q+t\) is orthogonal to the selected walls. Every other original outward normal has nonpositive scalar products with them, and hence \(Q\) still satisfies every original wall inequality. Its squared norm is \(-1-z/r^2\), and \(p\cdot Q=p\cdot q<0\). Normalize to a future unit chamber point \(Q_0\). Along \(L\) the unit spatial direction at \(p\) is \((rq-p)/\sqrt{1-r^2}\). The squared norm of \(t\) is \(z/r^2\), and its inner product with this direction is \(-z/(r\sqrt{1-r^2})\). Subtracting the squared axial component gives the squared norm of the projection of \(Q\) to \(L^\perp\). Normalization yields
\[
 (u+z)(1-u)\sinh^2 d(Q_0,L)=z(1-u-z),\qquad 0\le z\le1-u .
\]
For the upper bound on \(z\), one can also use that \(z\) is the squared norm of the orthogonal projection of the tangent projection of \(rq\) to the selected normal subspace. Since \(Q_0\) belongs to the same chamber, the same maximizing vertex gives \((u+z)W\ge z(1-u-z)\) for every subset and at both endpoints. The three endpoint-type cells consequently supply 3,066 oriented comparisons. The complete subset is included. Equal-type exchange identifies reverse moments and can give identical rows.

Record first and second moments in the common endpoint frame augmented by the marked vertex data and \(u,c,W\), in the new wall frame, and on each tuple \((1,u,W,z)\). Shared entries refer to the very same moments. Every actual evaluation gives positive semidefinite outer products. Integrating preserves the equations and the cone conditions. This relaxation enforces the first moment of each quadratic expression defining \(z,u,c\). Full higher-order identities for their products have not been imposed.

## Exact controls and primal extension

The registration checks the three frame decompositions in the compact eight-dimensional Bugaenko example and tests every nonempty subset of each of its two selected eight-wall frames. For each of the 510 resulting projections it checks the identity, the maximum inequality, and containment against every original wall over the example field.

The primal replay extends a supplied all-\(D_9\) parent point with fixed \(r=1/10000\). Put \(a=b=(1+r)/2\), use constant \(u,c,W\) from the displayed identities, and set each \(z\) to the parent expectation of its defining quadratic form. In the endpoint moments take \(h=(1/2+\eta)f,\ k=(1/2+\eta)g\), with independent centered \(\eta\) of variance \(r/[2(1+r)]\). For the marked frame choose a \(D_6\) diagram and three isolated normals, and put \(X=l,\ Y=m\) on the three isolated coordinates. Both vectors have constant coordinate \((1-r)/2\) on the first axis. With probability \(r(1-r)/a^2\) they each acquire a coordinate of size \(a\) on distinct other axes, averaged over their exchange. The resulting rational moments define a candidate for this relaxation. The replay evaluates it against every equation and every cone of the frozen input, including the complete parent. The coordinates represent moments and supply no realization of a nine-dimensional polytope.
