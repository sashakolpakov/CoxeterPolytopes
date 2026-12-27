# Ideal endpoints along Conway chamber edges

Shimada's first 23 Leech hole records represent the deep holes and the next 284 represent the shallow holes, modulo lattice translations and lattice isometries. His basis gives the Leech lattice minimum squared length four. In the upper half-space model the Conway chamber is exterior to the open hemispheres of squared radius two based at all lattice points. [Shimada's source data](https://home.hiroshima-u.ac.jp/ichiro-shimada/preprints/LeechHoles/newcompdataLeechHoles.txt)

At a shallow hole with center \(c\), squared radius \(R^2<2\) and 25 affinely independent nearest points \(v_i\), the corresponding chamber vertex is \((c,\sqrt{2-R^2})\). Dropping wall \(v_j\) leaves an edge. Let \(f_j\) be the affine barycentric coordinate dual to that lattice point and \(n_j\) its gradient in the lattice metric. The line of equidistant centers of the other 24 points is \(c+t n_j\). The squared distance to \(v_j\) minus the squared distance to a retained point is \(-2t\). The outgoing ray thus uses \(t<0\), and its unique prospective ideal endpoint satisfies

\[
 x=c+t n_j,\qquad \|n_j\|^2 t^2+2 f_j(c)t+R^2-2=0.
\]

The candidate lies in the chamber closure exactly when the open radius-\(\sqrt{2}\) ball at \(x\) contains no lattice point. In this case it is a deep hole. Convexity gives the entire geodesic from the finite vertex toward \(x\). The distinguished cusp at infinity lies outside every retained hemisphere's wall.

## Exact completion

All deep centers in the table are rational. Their orders modulo the lattice are invariant under affine lattice isometries. This excludes all irrational candidates and all orders absent from the deep records.

For a remaining candidate write \(u_i=v_i-x\) for the retained points. Their Gram matrix \(K\) is their spherical Cartan matrix, with diagonal two and off-diagonal entries zero or minus one. Hence these 24 vectors form a basis. A further lattice point \(w\) on the sphere has pairings \(-b_i\) with the \(u_i\), where \(b_i\) is zero, one or two because the squared lattice distance between distinct sphere points is an even integer between four and eight. Thus

\[
 b^\mathsf T K^{-1} b=2,\qquad w=x-\sum_i(K^{-1}b)_i u_i .
\]

The inverse Cartan matrix is nonnegative entrywise and its diagonal entries are at least one half. Indeed, for the finite diagram's adjacency matrix \(A\), the inverse of \(2I-A\) has a convergent geometric series with first term \(I/2\). The possible \(b\) therefore comprise a single two or up to four ones. The checker enumerates those supports, checks their squared norms and tests integrality of the resulting point.

One integral completion suffices. The nonnegative coefficients in the identity for \(w-x\) put \(x\) in the convex hull of \(w\) and the retained sphere points. A closer lattice point \(z\) would have squared distance at least four from each hull point used in this combination. Their convex weighted average squared distance equals \(\|z-x\|^2+2<4\), a contradiction. Conversely each deep hole in the table has a full-dimensional Delaunay polytope with at least 25 nearest points, which ensures an additional sphere point exists.

## Counts at the finite representatives

Of the 7,100 outgoing ambient edges, 773 reach an ideal endpoint. These occur at 275 of the 284 representatives. The other rays yield 5,846 irrational candidates, 378 candidates with orders absent from the deep-hole table and 103 rational candidates with an admissible order but no integral sphere completion. In particular, 22 of the 25 edges at shallow hole 299 reach cusps. Every nine-face through that vertex contains at least six of those edges. [Endpoint checker](../../scripts/check_conway_shallow_edge_cusps.py) · [Endpoint counts and positive witnesses](../../results/conway_shallow_edge_cusps_20261225.json)

At a finite simple vertex, the nine tangent edges of a rank-16 marking are the ambient edges obtained by releasing one of its nine unmarked walls. Thus every index opposite a deep edge must be marked for an incident compact nine-face. Forcing the corresponding original wall labels in each connected component gives 8,288,788 exclusions among 15,340,614 locally admissible all-A markings. The remaining 7,051,826 incidences occur at 222 representatives. They pass these immediately adjacent cusp tests. [Joint checker](../../scripts/check_conway_shallow_cusp_local_joint.py) · [Joint counts and small surviving supports](../../results/conway_shallow_edge_cusp_local_joint_20261225.json)
