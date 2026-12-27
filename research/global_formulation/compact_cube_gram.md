# Distances between opposite facets of a compact cube

Consider a compact cubical three-face whose six quadrilaterals each have exactly one acute plane angle. Some pair of opposite facet planes satisfies
\[
\cosh d\le\sqrt{3/2}.
\]
The proof applies at every ambient dimension. Project off the positive definite supporting block and normalize its six facet normals to square one. Their dihedral angles are nonobtuse.

Each of the three direction classes of cube edges contains an acute dihedral edge. Otherwise the pairs of opposite lateral normals span orthogonal indefinite spaces. Opposite compact facets are ultraparallel by the elliptic face test and the parabolic common-point test. [Cube counting proof](three_face_cube_flags.py)

At a finite trivalent vertex, the spherical cosine rule gives respectively zero, one, three and three acute plane angles when the number of acute dihedrals is zero, one, two and three. There are six acute plane angles on the cube and at least six acute edge ends. Equality forces exactly three acute edges and excludes a vertex incident with exactly two. Thus the three edges are pairwise disjoint or meet at one vertex.

**Disjoint acute edges.** Each facet contains exactly one of these three edges. Nonzero off-diagonals of the Gram matrix form a six-cycle, the union of the matching of opposite facets and the matching of adjacent facets along acute edges. Its bipartition puts the Gram matrix in the form
\[
\begin{pmatrix}I&-M\\-M^T&I\end{pmatrix}.
\]
Row \(i\) of \(M\) contains an opposite entry \(x_i=\cosh d_i>1\) and an acute entry \(c_i\in(0,1)\). The normals span a Lorentz four-space, so the Gram matrix has three positive eigenvalues, one negative eigenvalue and two zeros. By the Schur complement, \(MM^T-I\) is positive semidefinite of rank one. Its diagonal entries are \(D_i=x_i^2+c_i^2-1\). Its three off-diagonals are cyclic products of opposite and acute entries. Rank one gives
\[
D_1D_2D_3=\prod_{i=1}^3 x_ic_i.
\]
For some \(i\), \(D_i\le x_ic_i\), so \(3x_i^2/4+(c_i-x_i/2)^2\le1\). One distance is therefore at most \(\operatorname{arcosh}(2/\sqrt3)=\log\sqrt3\). The two transverse facets at the endpoints of an acute edge also have equal acute plane angles by the spherical cosine rule.

**Concurrent acute edges.** Place the opposite all-right vertex at the origin of the Klein ball with its incident facets in the coordinate planes. Each remaining facet is orthogonal to the other two coordinate planes and has equation \(u_i=t_i\), with \(t_i=\tanh d_i>0\). The common vertex is finite, giving \(\sum t_i^2<1\). For some index this implies \(\cosh d_i<\sqrt{3/2}\).

## What the distance says about the original walls

Choose a pair attaining the least projected distance and let \(u,v\) be its original unit normals. Write \(h=-\langle u,v\rangle\), let \(B\) be the spherical supporting Gram matrix, and let \(c,d\) be the negatives of the columns pairing the original normals with its walls. Set \(a=c^TB^{-1}c\) and \(b=d^TB^{-1}d\). Each is less than one because either facet individually extends the support to a spherical diagram. Schur complementation gives

\[
x=\cosh d_{\rm proj}
  =\frac{h+c^TB^{-1}d}{\sqrt{(1-a)(1-b)}}.
\]

The coefficients of \(c,d,B^{-1}\) are nonnegative. Each nonzero contact is at least \(1/2\), and each diagonal entry of \(B^{-1}\) is at least one. At a nonisolated supporting node the diagonal entry is at least \(4/3\), by restricting to its two-node principal submatrix and using Schur complementation. A contact at a multiple bond has squared magnitude at least \(1/2\).

If \(h\ge1\), the strict general bound \(x<\sqrt{3/2}\) gives \((1-a)(1-b)>2/3\). Contacts on both walls would give at most \((3/4)^2\). Two contacts on the same wall, a single multiple bond, or a contact at a nonisolated node would also violate the bound. Thus at most one wall attaches to the support, by a single simple bond to an isolated \(A_1\) node. In the disjoint acute-edge case, \(x\le2/\sqrt3\). If \(h>1\), even one contact is impossible. Both walls are then orthogonal to the support. The projected opposite planes are ultraparallel, while their original walls may intersect outside the supporting three-space.

## Charging a cube to a physical edge

Fix the axis through the chosen opposite facets, say \(X_0,X_1\). The unique acute edge in each of the other two direction classes disqualifies exactly one lateral facet of the complementary class from being perpendicular to both \(X\)-facets. The remaining two lateral facets are adjacent and perpendicular to both. Their intersection inside the cube is a physical edge \(e\) perpendicular to \(X_0,X_1\). When the three acute edges are disjoint, \(e\) is the acute edge parallel to this axis. When they are concurrent, \(e\) is the parallel right edge furthest from their common vertex.

If both original \(X\)-walls are orthogonal to \(B\), their orthogonality to the two lateral facets also holds before projection. Each endpoint diagram of \(e\) is therefore its spherical edge diagram plus an isolated \(A_1\). There is an explicit bound on how often such an edge can receive these charges. A containing three-face releases an unordered pair of its \(n-1\) walls. Write \(r_i\) for the ranks of the connected components of the spherical edge diagram. The projected dihedral is acute precisely when the released pair lies in one component, since the corresponding entry of the inverse spherical Gram matrix is positive precisely within components. Thus at most \(\sum_i\binom{r_i}{2}\) disjoint-pattern cubes or \(\sum_{i<j}r_i r_j\) concurrent-pattern cubes can charge the edge. This bounds the multiplicities for axes with the stated original orthogonality. Counting cubes whose closest original walls intersect still requires a separate argument.

The same edge is triangle-free. In every incident two-face, its two finite endpoints have right angles because their deleted nodes are isolated in the original vertex diagrams. A hyperbolic triangle has angle sum strictly less than \(\pi\). Thus an edge charged in this way is unavailable to any of the triangle counts. A complete count must also handle the allowed simple contact with an isolated supporting node when \(h\ge1\), and the original intersecting-wall cases \(h<1\).
