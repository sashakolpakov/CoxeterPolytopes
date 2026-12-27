# Divisor lattice obstruction at a marked section vertex

No real hyperplane section of the 90-wall chamber in
\(U\oplus D_4(-1)\oplus A_1(-1)^5\) can have a finite Coxeter vertex
of type \(D_9\) or \(E_8+A_1\). The same assertion holds for the 22-wall
chamber in \(U\oplus D_4(-1)^2\oplus A_1(-1)\). Applying the project's
marked-diameter endpoint lemma therefore excludes a compact Coxeter
nine-polytope obtained as a hyperplane section of either chamber.
The finite-vertex obstruction itself is independent of the diameter
lemma. [Marked endpoint hypothesis and scope](compact_diameter_coupling.md) · [90-wall numerical lattice and walls](../../data/enumerations/roulleau_r11_ud4a1x5_90_denominator.json)

Let \(x\) be such a finite vertex and choose one original root wall
inducing each of its nine section facets. In the convention with spacelike
normals of positive square, let \(a_i\) be their unit outward normals
and \(h\) the spacelike unit pole of the cutting hyperplane. Write
\(s_i=\langle a_i,h\rangle\). The chosen normals lie in the Euclidean
space \(x^\perp\). They are linearly independent because their projections
give independent section normals. Every original root has divisor square
\(-2\), and distinct walls have nonnegative integral divisor products.
Strict Cauchy–Schwarz gives
\[
 b_{ij}=-\langle a_i,a_j\rangle\in\{0,\tfrac12\}\qquad(i\ne j).
\]
Consequently the old diagram on these nine walls is simply laced and
contains no cycle. In fact, the sum of its unit normals around a cycle
would have squared norm at most zero. This argument uses only the nine
chosen walls. It covers an edge crossed by the hyperplane, an inherited
old finite vertex, and a supporting facet.

Each chosen projection is nonzero. Its normalized cosine with another is
\[
 b'_{ij}=\frac{b_{ij}+s_i s_j}
 {\sqrt{1-s_i^2}\sqrt{1-s_j^2}} .
\]
If three tilts \(s_i\) have the same strict sign, they form a triangle
in the section diagram. This is impossible for either proposed endpoint.
If two tilts have each sign, then every oppositely signed pair must have
been an old simple bond, since otherwise \(b'_{ij}<0\). Those four
bonds would form a cycle in the old diagram. Thus at most three tilts
are nonzero.

Both proposed section diagrams have only simple bonds. For a tilted
and an untilted wall, an old simple bond would give \(b'_{ij}>1/2\).
An old right angle stays right. Hence there is no bond between the
tilted and untilted walls in either diagram. Every connected component
of the section diagram with more than three nodes lies entirely among
the untilted walls and retains its old Gram matrix. In particular, an
old \(D_9\) block or an old \(E_8\) block, respectively, must be present.

For an integral coordinate matrix \(R\) of the chosen roots and lattice
matrix \(B\), the integral wall Gram matrix is \(RBR^\top\). Reducing
this identity modulo two shows that every wall Gram submatrix has rank
at most \(\operatorname{rank}_{\mathbb F_2} B\). The \(D_9\) and
\(E_8\) root Grams both have binary rank eight. The former has Smith
invariants \(1^8,4\), and the latter is unimodular. The 90-wall
lattice has Smith invariants \(1^4,2^7\), giving binary rank four.
The 22-wall lattice has binary rank six, contributed by \(U\) and the
two \(D_4\) factors. Both ambient ranks rule out the required old block.
The pole and all projected wall normals may have arbitrary real
coordinates. Integrality enters only for the original wall classes.
[Exact matrix checker](../../scripts/check_compact_nine_k3_endpoint_mod_two.py) · [Full parent Gram hashes and vertex counts](../../data/enumerations/k3_rank11_14_literal_vinberg_volume.json)

The exact binary row reductions give ranks 4 and 6 for the respective 90-wall and 22-wall parents and rank 8 for both required endpoint blocks. With the project's sixteen-facet lower bound excluding the 12- and 14-wall parents, this accounts for all four members of the rank-eleven finite-automorphism K3 inventory. [Verified ranks and wall coordinate checks](../../results/compact_nine_k3_endpoint_mod_two_20261226.json)
