# The compact polyhedron forced by retained wall normals

In each calibrated eighteen-wall corner the retained walls determine a compact nine-dimensional polyhedron that any Coxeter completion must contain. The original \(D_9\) vertex cannot be farthest from any point of hyperbolic space on this polyhedron. It can be farthest from a geodesic. The \(E_8+A_1\) vertex can be farthest from either. Both polyhedra have an actual pair of facet normals with a forbidden scalar product, so neither gives a compact Coxeter example. [Source corners](compact_diameter_farthest_vertex_cone.md)

## Points that survive every compatible additional wall

Write \(N=(n_1,\ldots,n_m)\) for the retained unit outward normals, \(G=(n_i\cdot n_j)\), and \(P_N\) for the intersection of their hyperbolic halfspaces. Define
\[
 K_N=P_N\cap\operatorname{cone}(n_1,\ldots,n_m)
\]
in the hyperboloid model. Every additional Coxeter wall normal \(w\) has \(w\cdot n_i\le0\) for all retained walls, hence \(w\cdot x\le0\) throughout \(K_N\). This applies even when the additional walls remove vertices of \(P_N\).

The coefficient cone for \(K_N\) is \(\{\lambda\ge0:G\lambda\le0\}\). Every nonzero vector it represents is future causal, since its square is \(\lambda^\top G\lambda\le0\) and it pairs negatively with an interior chamber point. A null vector would pair to zero with every generator in its positive support. Their Gram is then positive semidefinite since all those normals lie in the orthogonal hyperplane of a null vector. In the two source stars every subset without a dotted pair is elliptic. A null vector is therefore impossible. The projective slice of the coefficient cone is compact and entirely timelike. Its hyperbolic image is a compact convex polyhedron.

There is a finite description of all its generators. On an extreme ray of the coefficient cone let \(T\) be the positive support. An active inequality indexed outside \(T\) puts no restriction on variations within \(T\): all cross entries are nonpositive and must vanish separately. At least \(|T|-1\) independent equalities must therefore come from inside \(T\). At least one evaluation within \(T\) is strictly negative, since the vector is timelike. Write \(j\) for that unique index, and \(S=T\setminus\{j\}\). The normals in \(S\) are perpendicular to the timelike vector and are linearly independent. Indeed, a mixed-sign dependence of normals of nonpositive mutual products would give a nonnegative combination of square at most zero in this Euclidean perpendicular space. A nonzero nonnegative combination cannot vanish, by pairing with an interior chamber point. Consequently \(G_S\) is positive definite and the ray is the normalization of
\[
             n_j-\sum_{s\in S}(G_S^{-1}G_{Sj})_s\,n_s .
\]
Conversely each timelike projection in this formula, with positive correction coefficients and future orientation, is a forced chamber point. Its pairing with the other walls is nonpositive, and \(n_j\cdot x=x\cdot x<0\) for the unnormalized projection \(x\). The extreme rays of the image of the coefficient cone are among these points. Several coefficient rays can map to the same point.

For the source stars the positivity test on \(S\) has a simple exhaustive implementation. One may use any subset of the nine old spherical walls, along with zero or one entering wall, or the first two mutually perpendicular entering walls in the \(D_9\) case. Each chosen entering wall excludes its own released old wall from \(S\), since that pair is dotted; it is perpendicular to all the other old walls in \(S\). The remaining choices either repeat a zero coefficient or contain a dotted pair. The checker obtains 1,314 noncentral generator records for \(D_9\) and 1,081 for \(E_8+A_1\). Every source edge's first neighbor lies in \(K_N\). For example, project the released old normal onto the orthogonal complement of its eight retained walls and its entering wall. These nine spherical normals meet at the neighbor. The correction coefficients are nonnegative, since the inverse of the spherical Gram is entrywise nonnegative. The projection is a positive multiple of the neighbor. The original vertex follows by projecting an entering wall onto its nine old walls. These ten vertices span a full-dimensional simplex, and each of the nine original walls supports an eight-dimensional face of it.

## A farthest point and a farthest line give different answers

Use \(v\) for the central vertex and write a forced point as \(Y=T v+H\), \(H\perp v\). An ordinary farthest-centre comparison requires one open-unit-ball vector \(u\) satisfying \(u\cdot H\ge T-1\) at every comparison. In the \(D_9\) corner two forced points already exclude such a vector. They are the foot of entering wall \(8\) on entering wall \(7\), and the foot of entering wall \(3\) on entering wall \(2\), numbering the nine entering walls from one. Average their vectors \(H/(T-1)\) with weights \(5300798912/10^{10}\) and \(4699201088/10^{10}\). The squared norm is less than \(0.991261\), whereas a common centre would require this average to have norm at least one. In particular, in any compact completion retaining these walls the original vertex cannot be a diameter endpoint, whatever opposite endpoint is chosen.

For \(E_8+A_1\) there is a unit direction whose dot product with every noncentral \(H/(T-1)\) exceeds one by \(0.0119\). It can be shortened to an open-ball vector that satisfies every comparison strictly. A hyperbolic ball is convex, so the resulting finite centre makes \(v\) farthest on the whole forced polyhedron. [Weights and ball arithmetic](../../results/compact_star_forced_points_20261226.json) · [Checker](../../scripts/check_compact_star_forced_points.py)

For each family we also found two distinct unit directions \(a,b\) whose ideal points determine a complete geodesic. At each noncentral generator, the necessary and sufficient tube comparison
\[
                      (T-H\cdot a)(T-H\cdot b)<1
\]
holds with least gap greater than \(0.1485\) for \(D_9\) and \(0.00233\) for \(E_8+A_1\). At \(v\) there is equality. Convexity of the tube extends the comparison to all of \(K_N\), with strictness away from \(v\). These lines were selected freely and can differ from the prescribed diameter line in the 324-wall construction. [Exact poles and margins](../../results/compact_star_forced_axes_20261226.json) · [Checker](../../scripts/check_compact_star_forced_axes.py) · [Tube product formula](compact_tube_two_centres.md)

## Trying the forced polyhedra themselves as compact examples

In each case take nine independent source normals. Their Lorentz perpendicular is a spacelike vector \(w\) with all nine other source normals strictly on its negative side. A positive combination of the nine selected normals pairs strictly negatively with all eighteen source normals. It is timelike, lies in the relative interior of the conical face \(w^\perp\), and remains a relative interior point after imposing the old chamber inequalities. Thus \(w\) supports an actual facet of \(K_N\). Original wall one also supports an actual facet by the simplex argument above.

The two unit normals have scalar product between \(-0.257058\) and \(-0.257057\) in \(D_9\), and between \(-0.499448\) and \(-0.499447\) in \(E_8+A_1\). Both lie strictly between the order-three value \(-1/2\) and the right-angle value zero. This rejects both specific compact shapes as Coxeter chambers. A larger polyhedron between \(K_N\) and \(P_N\) can have different facets. [Supporting walls and interior witnesses](../../results/compact_star_forced_facets_20261226.json) · [Checker](../../scripts/check_compact_star_forced_facets.py)

As a further test let \(p\) start a second edge, with unit tangent \(y\). At a possible finite endpoint \(X=(p+t y)/\sqrt{1-t^2}\), \(t=\tanh L\), any two forced points \(Y,Z\) must be seen at a nonobtuse angle. Put \(A_Y=-p\cdot Y,\ B_Y=y\cdot Y,\ C=-Y\cdot Z\). The necessary inequality is
\[
              (A_Y-tB_Y)(A_Z-tB_Z) - (1-t^2)C\ \ge\ 0 .
\]
Its quadratic coefficient \(C+B_Y B_Z\) is positive by projection to \(y^\perp\). A negative value at both ends of a proposed interval excludes the entire interval. Testing pairs from the computed generators produced no certified increase over the [second-edge floors](compact_second_edge_floors.md) in either fixture. [Results](../../results/compact_second_edge_angles_20261226.json)
