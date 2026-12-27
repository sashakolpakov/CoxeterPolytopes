# The \(D_6\) edge inside the seven-section at the two finite return labels

Use the [marked \(D_9\) finite second-opening argument](compact_d7_finite_return.md). At \(m=4,5\) the section \(B=P(n_2,v)\) is itself a compact Coxeter seven-polytope with twelve facets. Six section walls \(T=D_6\) define an edge. Its two singleton end walls are the normalized section images of \(n_1,w_1\), both perpendicular to \(T\). Four section facets remain.

Set \(\gamma=\cos(\pi/m)\). The two auxiliary sides of the original polygon give \(c=\cosh s=1+2\gamma\), and the Lambert quadrilateral gives \(\sinh^2s=1/(2(\chi^2-1))\) with \(\chi=-n_1\cdot w_1\). In sectioning, \(w_1\) is unchanged; the projection of \(n_1\) has square \(r=1-1/(4(1-\gamma^2))\). Thus the section edge length has cosine
\[
 h=\frac{\chi}{\sqrt r},\qquad
 \chi^2=1+\frac{1}{2(c^2-1)} .
\]
The [checker](../../scripts/check_compact_d6_fixed_ends.py) encloses \(h\) separately for each \(m\) by outward-rounded rational arithmetic. [Original side length](compact_d7_polygon_completion.md#attached-common-perpendicular-return-in-a-quadrilateral) · [Lambert quadrilateral](compact_d7_polygon_return.md)

At either endpoint, releasing a \(D_6\) node \(j\) while retaining the singleton defines a polytope edge. The other endpoint has exactly one closing section wall \(w\). It is characterized by sphericity of \(T-j+s_e+w\), since a spherical diagram of that rank defines a vertex and this edge has exactly two endpoints. Thus the two six-bit masks of the exterior facets partition twelve positions. There may be one, two, three or four active walls. A wall whose combined masks use only one distinct axis is allowed all three nonempty presence patterns at the two ends with its metric ignored. This relaxation includes dotted old contacts.

For a wall serving at least two distinct axes, every contact on \(T\) is finite. If an old bond \(w,i\) has order at least six, any spherical deletion keeping \(i\) must isolate the dihedral component \(w,i\). It follows that \(i\) is an old leaf, the deletion is its unique neighbor, and \(w\) has no other old contact outside these two nodes. The other deletion removes \(i\), so the bond at its neighbor then has order at most five. The finite list therefore consists of all \(4^6\) old label arrays in \(\{2,3,4,5\}^6\) and the three leaf families with symbolic high orders. Every minimal nonspherical subset of \(T+w\) or \(T+s_e+w\) must be Lannér, of order at most five. For labels through five the checker uses exact determinant signs; for high bonds it also rejects the affine \(2,3,6\) triangle. The upper symbol for all finite orders at least seven is used for spherical classification, and its metric interval is \([9/10,1]\).

Let \(C=G_T^{-1}\), \(\beta_w=(-n_i\cdot w)_{i\in T}\), \(D_w=\beta_w^{\mathsf T}C\beta_w-1\), and \(b_e=-s_e\cdot w\). These are the intrinsic section products. Since an exterior section wall misses the entire edge, \(T+w\) is nonspherical and the compact chamber has no affine subdiagram. Therefore \(D_w>0\). Its projection to the orthogonal Lorentz plane is future timelike and its normalized point lies between the end walls. At least one \(b_e\ge1/2\): if both vanished, the normal would lie in \(\operatorname{span}T\), where its coefficients \(-C\beta_w\) contradict pairing with a strict interior point. The identity \(b_e=\sqrt{D_w}\sinh x_e\), \(0\le x_e\le\operatorname{arcosh}h\), gives the section-specific bound \(D_w\ge1/(4(h^2-1))\). No \(E_8\) energy bound is used.

For each retained assignment the two end contacts must give the specified \(h\) by addition of the two foot distances. For each pair of tracked normals \(u,v\) the two endpoint expressions
\[
 \beta_u^{\mathsf T}C\beta_v+b_{u,e}b_{v,e}
      -\sqrt{(D_u+b_{u,e}^2)(D_v+b_{v,e}^2)}
\]
must enclose the same permissible section Coxeter product. The reused [interval calculations](compact_e8_four_closers.md) use only the Lorentz plane and positive definiteness of the retained Gram. All section bonds are allowed to take their own ordinary order or a dotted weight. A surviving partition satisfies these necessary tests at their declared resolution and retains the stated relaxation for single-axis walls.
