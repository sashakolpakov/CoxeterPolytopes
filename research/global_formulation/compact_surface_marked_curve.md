# A nef section that recovers the facets and their intersections

## One smooth curve per facet, with the full face incidence

Let \(P\) be a compact convex polytope in \(\mathbb H^9\), with homogeneous facet inequalities \(\ell_i\ge0\). There is a smooth complex projective surface \(Y\), a real linear isometry \(J\) from the Lorentz space of \(P\) into \(\mathrm{NS}(Y)_{\mathbb R}\), and smooth irreducible curves \(C_i\) on \(Y\) satisfying
\[
 J^{-1}(\operatorname{Nef}(Y))\cap\mathbb H^9=P,
 \qquad (Jx)\cdot C_i=\delta\ell_i(x)\quad(\delta>0).
\]
A collection of facets has a common face exactly when its marked curves have a common point. For a Coxeter polytope the restricted intersection form therefore recovers every dihedral angle, including irrational Gram entries. We can prescribe \(\delta=1\), even with unit-normal facet inequalities. The surface, marked curves and real subspace may depend on \(P\).

**Realizing the incidence.** Start on a [projective K3 surface with no classes of square minus two](compact_nine_surface_nef_sections.md#realizing-a-compact-chamber-without-an-arithmetic-assumption). Choose a distinct point \(p_v\) for each vertex. In a sufficiently high common very ample system \(|H|\) choose a smooth irreducible divisor \(D_i\) through exactly the prescribed points belonging to facet \(i\). At each prescribed point take distinct tangent directions for the curves through it. Finite first jets are independently prescribable in a high tensor power, by the ideal-sheaf exact sequence and Serre vanishing. Away from these finite base points the system separates points and tangents. General members are smooth and irreducible by Bertini. Choose successive members transverse to the preceding curves and avoiding all their previous intersections outside the marked points. This leaves only transverse pairs elsewhere. [Bertini with a prescribed base locus](https://stacks.math.columbia.edu/tag/0FD4) · [Irreducibility of general sections](https://stacks.math.columbia.edu/tag/0G4C)

Blow up each intersection outside the prescribed points once, then enough additional distinct points private to each curve to make every strict transform \(C_i\) have self-intersection \(-b\). We may choose the same arbitrarily large integer \(b\) for all curves. Leave the points \(p_v\) intact. The off-diagonal intersections \(R_{ij}=C_i\cdot C_j\) count the vertices common to the two facets. Any common point of two or more distinct marked curves is a prescribed point, and every nonempty face of a compact polytope contains a vertex. Thus all minimal nonfaces, including ones of order greater than two, are recovered from common intersections of the curves. If \(h=H^2\), these curves have genus \(1+h/2\) and \(K_Y\cdot C_i=b+h\) by adjunction.

**Recovering the metric and nef cone.** Set \(R_{ii}=0\), \(M=bI-R\), and \(C(a)=\sum_i a_i C_i\). For \(b>\max_i\sum_jR_{ij}\), the matrix \(M\) is positive definite and \(M^{-1}=b^{-1}\sum_{s\ge0}(R/b)^s\) is entrywise nonnegative with positive diagonal. The marked curves have intersection matrix \(-M\). For the blow-down map \(\pi:Y\to S\), the projection of a pullback perpendicular to all the \(C_i\) is
\[
 P_M(L)=\pi^*L+C\big(M^{-1}\mathbf1(L\cdot H)\big),\qquad
 Q_M(L,L')=L\cdot L'+(\mathbf1^\top M^{-1}\mathbf1)(L\cdot H)(L'\cdot H).
\]
Write \(Q\) for the Lorentz form of the chamber and \(\ell(x)\) for its column of slacks. Choose a real map \(T\) with \(T^*Q_M=Q+\delta^2\ell^\top M^{-1}\ell\), tending to a fixed identification of the positive components when \(b\to\infty\) and \(\delta\to0\). Such congruences exist near the original forms by continuity of a square root near the identity. Then
\[
 Jx=P_M(Tx)-\delta C(M^{-1}\ell(x))=\pi^*Tx+C(u_x),\quad
 u_x=M^{-1}\big((Tx\cdot H)\mathbf1-\delta\ell(x)\big).
\]
The orthogonal decomposition proves \(J^*(\cdot_Y)=Q\), and multiplying the coefficient vector by \(-M\) gives \((Jx)\cdot C_i=\delta\ell_i(x)\). At each of the finitely many timelike vertices \(v\), take \(b\) sufficiently large and \(\delta>0\) small enough to make \(Tv\) ample and every entry of \(u_v\) strictly positive. Alternatively, fix \(\delta=1\) at the outset. For the initial isometry \(T_0\), enlarge the ample multiple \(H\) before choosing the curves until \(T_0v\cdot H>\max_i\ell_i(v)\) at every vertex. With this \(H\) fixed, \(b\to\infty\) still gives \(T\to T_0\) and preserves the strict inequalities. Every exceptional curve meets at least one \(C_i\), so it pairs positively with \(Jv\). Every irreducible curve on \(Y\) other than an exceptional curve or a marked curve is a strict transform \(B'\); it satisfies \(Jv\cdot B'\ge Tv\cdot B>0\), since distinct irreducible curves intersect nonnegatively. The marked curves have the required nonnegative evaluations. Convexity gives nefness on the entire cone over \(P\); outside \(P\) in the hyperboloid some marked curve pairs negatively. This proves the claimed equality.

**Implication for an SDP.** The Hodge constraint on the full span of the marked curves and the section is visible in this formula. With wall Gram \(G=-\ell Q^{-1}\ell^\top\), the Schur complement of \(Q\) is \(-M+\delta^2 G\). Its required sign is equivalent to \(bI-R-\delta^2G\succeq0\). Even with the scale fixed, every finite real symmetric \(G\) admits a completion: any integer \(b>\|R\|_\infty+\delta^2\|G\|_\infty\) makes the matrix positive definite. The geometric construction also realizes the curve genera, canonical intersections and incidence simultaneously at a suitable scale. Fixing the self-intersections, prescribing a rational section or constraining the ratio \(b/\delta^2\) needs a new geometric proof before it can be imposed on every chamber.

The nine-fold intersection at a simple vertex also determines which logarithmic surface inequalities apply. If the marked curves at that point have boundary coefficients \(a_i\), the exceptional divisor in its blow-up has discrepancy \(1-\sum_{i\ni v}a_i\), by the canonical divisor formula and the simple vanishing of each curve. Log canonicity requires \(\sum_{i\ni v}a_i\le2\). Thus an assignment of coefficients at least \(1/2\) at a nine-wall vertex fails this hypothesis before any logarithmic Chern inequality could be used.

A compact Coxeter polygon gives a quantitative check on this freedom. In a right-angled hexagon let one side have arbitrary length \(L>0\). The two sides perpendicular to its endpoints are disjoint and their supporting lines are distance \(L\) apart. Their principal Hodge block has diagonal \(b-\delta^2\) and off-diagonal \(\delta^2\cosh L\). Thus \(b/\delta^2\ge1+\cosh L\) already in a single six-facet Coxeter combinatorial type. A general bound on this ratio would require information distinguishing the proposed dimension-nine chambers. [Existence of right-angled hexagons with prescribed alternating lengths](https://people.reed.edu/~ormsbyk/341/hyperbolic_notes.pdf#page=56)

## An exact surface infeasibility certificate at a vertex

Suppose a compact simple \(d\)-polytope is realized by a real nef section with irreducible integral facet curves and their full common-point nerve as above. Write \(I(v)\) for the \(d\) facets at a vertex. Choose a common marked point for each set \(I(v)\). These points are automatically distinct: if two coincided, the union of the two different maximal sets of incident facets would itself have a common point, contrary to the nerve. For \(i,j\in I(v)\), the intersection of the two facets is a \((d-2)\)-polytope with at least \(d-1\) vertices. Positivity of local intersections of distinct curves gives \(n_{ij}=C_i\cdot C_j\ge d-1\).

Set \(D_v=\sum_{i\in I(v)} C_i\). It pairs strictly positively with any ample divisor and is therefore a nonzero numerical class. It is orthogonal to the timelike nef class \(Jv\), hence \(D_v^2<0\) by Hodge index. Integrality gives \(D_v^2\le-1\). [Huybrechts, Hodge index theorem for surfaces](https://www.math.uni-bonn.de/people/huybrech/K3Global.pdf#page=11)

Write \(b_i=-C_i^2\). The necessary linear row is
\[
 \sum_{i\in I(v)} b_i -2\sum_{i<j\in I(v)} n_{ij}\ \ge 1.
\]
In dimension nine consider the proposed surface condition that all nine \(b_i\le64\). Add the nine rows \(64-b_i\ge0\) and twice the 36 rows \(n_{ij}-8\ge0\) to the displayed row. All variables cancel, and \(9\cdot64-2\cdot36\cdot8=0\) gives **\(0\ge1\)**. This is an exact infeasibility certificate for the bounded self-intersection model. In general some incident curve at every vertex must have \(-C_i^2\ge(d-1)^2+1\). In particular a model using only smooth rational \((-2)\)-curves on an unblown K3 surface cannot provide this full-incidence correspondence for a compact simple nine-polytope. The universal blow-up realization supplies the required larger negative squares.

Consequently, if every facet curve in such a realization satisfies \(-C_i^2\le B\), then **\(d\le\lceil\sqrt B\rceil\)**. In particular \(B=64\) gives the dimension bound eight for this class of surface realizations. The unbounded self-intersections in the general correspondence are outside this class.

There is also a global counting row. If \(N_i\) is the number of vertices of facet \(i\) and \(N_{ij}\) the number shared by facets \(i,j\), then \(n_{ij}\ge N_{ij}\). Sum the Hodge row over the vertices to obtain \(\sum_i N_i b_i\ge f_0(P)+2\sum_{i<j}N_{ij}^2\). Even the known compact Coxeter eight-polytope of Bugaenko forces some incident \(b_i\ge170\) at a verified vertex. For the nine-box every pair at a vertex shares 128 marked points, giving a common \(b\) of at least 1,025. [Exact 46-row certificate, control vertices and pair counts](../../results/compact_surface_incidence_farkas_20261226.json) · [Independent row expansion](../../scripts/check_compact_surface_incidence_farkas.py)

## How large must the surface Picard number be?

With the unit facet normalization \(\delta=1\), any full-incidence isometric realization of a compact Coxeter \(d\)-polytope as above requires **\(\rho(Y)\ge 2d\)** for \(d\ge2\). In dimension nine this rules out every surface of Picard number at most 17 for this particular correspondence.

Indeed, decompose \(C_i=u_i+w_i\) into its projection onto the Lorentz section and its component in the orthogonal complement \(W\). Give \(W\) the positive inner product obtained by negating the surface intersection form. At a vertex, two distinct incident curves meet at the marked point, while the unit projected normals have \(u_i\cdot u_j=-G_{ij}=\cos(\pi/m_{ij})<1\). Thus
\[
 \langle w_i,w_j\rangle_W=-G_{ij}-C_i\cdot C_j<0
\]
for every such pair. A family of \(k\) Euclidean vectors with all distinct mutual inner products strictly negative spans dimension at least \(k-1\). In a dependence with coefficients of both signs, the positive and negative parts would represent the same vector, but their inner product would be negative. A positive dependence supported on a proper subset is also impossible by taking its inner product with any omitted vector. Every nonzero dependence therefore has all its coefficients of one strict sign, so the kernel has dimension at most one. Apply this to the \(d\) incident curves. The section already has dimension \(d+1\), giving the bound.

The same proof applies to any family of \(k\) pairwise intersecting facets, even when the whole family has empty intersection. It gives \(\rho(Y)\ge d+k\). In particular the unit-scale estimate also holds for compact simple hyperbolic polytopes with unrestricted angles: the unit-normal inner product of two walls meeting along a finite ridge still has absolute value strictly less than one.

If the vertex graph has an odd cycle, equality \(\rho(Y)=2d\) is impossible. Indeed at equality the \(d\) vectors at each vertex form a simplex in \(W\) with the origin strictly in its interior, by the sign and uniqueness of the dependence just proved. Map the boundary of the simplicial dual polytope to \(W\) by assigning each marked facet its \(w_i\) and extending affinely on each simplex. Two neighboring maximal simplices have their opposite image vertices on the same side of the affine hull of the shared ridge, on the side containing the origin. Coherent orientations on the dual boundary induce opposite orientations on the ridge. The resulting orientation signs of the affine maps thus change across each ridge and give a bipartition of the original vertex graph. An odd cycle forces \(\rho(Y)\ge2d+1\).

There is a scale-independent version. Draw an edge between two incident facets if their spherical Gram entry is nonzero. A cycle would make the quadratic form on the vector equal to one on its nodes and zero elsewhere nonpositive, because each bond has Gram entry at most \(-1/2\). The graph is a forest and has an independent set of at least \(\lceil d/2\rceil\) nodes. Their projected normals are mutually orthogonal at every choice of positive wall scales. The same inner-product argument yields \(\rho(Y)\ge d+\lceil d/2\rceil\), or at least 14 for \(d=9\). The construction permits blow-ups that increase \(\rho(Y)\); a dimension bound from either rank obstruction would require an upper bound on the Picard number of a realization of every chamber.

## Marking an additional face by one curve

Let \(P\subset\mathbb H^d\) be a full-dimensional compact polytope, \(d\le 9\), with Lorentz form \(Q\) positive on timelike vectors. Write its facet inequalities as \(\ell_i(x)\ge0\). Fix a face \(A\) and let \(\phi\) be the sum of the facet slacks containing \(A\). Its zero set in \(P\) is exactly \(A\). We can realize \(P\) as an **isometric real section of the full nef cone** of a smooth projective surface \(Y\), and \(A\) as the locus of zero intersection with a smooth irreducible curve of positive genus on \(Y\). The chosen face can be a marked diameter vertex. More generally the same construction realizes any one homogeneous linear functional \(\phi\) nonnegative on \(P\) as a curve evaluation up to a positive scalar.

## The surface and the isometry

Take the [root-free K3 surface used for the exceptional-divisor construction](compact_nine_surface_nef_sections.md#realizing-a-compact-chamber-without-an-arithmetic-assumption). Fix a very ample divisor \(H\) with \(h=H^2\) and a smooth irreducible member \(C\in |H|\). Blow up one distinct point off \(C\) for each facet and \(k>h\) distinct points on \(C\). Write \(E_i\) and \(F_j\) for the respective exceptional curves, \(\pi:Y\to S\) for the blow-up and \(C'=\pi^*H-\sum_j F_j\) for the strict-transform class. Put \(b=k-h\). Then \((C')^2=-b\), \(C'\cdot E_i=0\) and \(C'\cdot F_j=1\). Adjunction gives \(K_Y\cdot C'=k\) and \(g(C')=1+h/2\).

For a class \(L\) on the K3 surface, its projection perpendicular to \(C'\) is
\[
 P_b(L)=\pi^*L+\frac{L\cdot H}{b}C',\qquad
 Q_b(L,L')=P_b(L)\cdot P_b(L')=L\cdot L'+\frac{(L\cdot H)(L'\cdot H)}{b}.
\]
This is again a Lorentz form. Identify the original Lorentz space with a subspace of the real divisor space of the K3 surface, respecting the positive component. For large \(b\) and sufficiently small \(\epsilon,\delta>0\), choose \(T\) close to that identification with
\[
 T^*Q_b=Q+\epsilon^2\sum_i\ell_i^2+\frac{\delta^2}{b}\phi^2.
\]
Such a map exists by continuity of real congruence for nondegenerate forms of fixed signature, applied in the chosen subspace. Set
\[
 Jx=P_b(Tx)-\epsilon\sum_i\ell_i(x)E_i-\frac{\delta\phi(x)}{b}C'.
\]
Orthogonality gives \(J^*(\cdot_Y)=Q\), \(Jx\cdot E_i=\epsilon\ell_i(x)\) and \(Jx\cdot C'=\delta\phi(x)\). Thus the restricted intersection form recovers the original metric, including the angles between the facets.

## Checking every curve

For each vertex ray \(v\) put \(s_v=\sum_i\ell_i(v)\) and \(u_v=(Tv\cdot H-\delta\phi(v))/b\). There are finitely many vertices. We can take \(b\) large, then \(\epsilon,\delta\) small, so that \(Tv-\epsilon s_vH\) is ample and \(u_v>0\) at all of them. At the limit each \(v\) is future timelike on a root-free K3, and the ample cone is open. Each \(Jv\cdot F_j=u_v>0\).

Every other irreducible curve apart from \(C'\) and the exceptional curves is the strict transform \(B'\) of a curve \(B\ne C\). Its intersection with \(C'\) is nonnegative. Very ampleness gives \(\operatorname{mult}_{p_i}B\le H\cdot B\) at each original facet point. Hence
\[
 Jv\cdot B'=Tv\cdot B-\epsilon\sum_i\ell_i(v)\operatorname{mult}_{p_i}B+u_v C'\cdot B'
 \ \ge\ (Tv-\epsilon s_vH)\cdot B>0.
\]
Convexity of the nef cone now gives \(J(P)\subseteq\operatorname{Nef}(Y)\). Outside \(P\) on the future sheet, at least one exceptional intersection is negative. This proves equality of the section and the given polytope. At a point of \(A\), the indicated nonexceptional curve is orthogonal as prescribed.

## Exact controls for both constructions

The full incidence calculation was checked on Bugaenko's compact Coxeter eight-polytope (11 facets, 41 vertices) and on the compact nine-dimensional box \(|x_i|\le t/4\) in the Klein model (18 facets, 512 vertices, unrestricted angles). Write \(m\) for the number of facets, \(h=H^2\), \(D=\max_i\sum_j R_{ij}\). The checker takes \(b=(m+1)M^2h+D+(m-1)h\) and \(\delta=1/(M\sqrt h)\). Strict diagonal dominance bounds \(\|M_{\rm curve}^{-1}\|_\infty\le 1/(b-D)\), where \(M_{\rm curve}=bI-R\). Choosing an interior \(z\) and aligning \(Tz\) with \(H\) gives finite sufficient bounds for \(Tv\) to stay ample and \(Tv\cdot H-\delta\ell_i(v)>0\) at every vertex. Exact arithmetic gives \(M=8\) and \(M=32\) for the two controls respectively. The nine-box has 9 opposite pairs and 144 other pairs sharing 128 vertices each. The scale estimates hold for every \(h\ge1\); realizing the prescribed points uses a sufficiently ample \(H\) as in the proof. [Inputs and exact vertex margins](../../results/compact_surface_marked_curve_20261226.json) · [Checker](../../scripts/check_compact_surface_marked_curve.py)

## What this permits in a divisor SDP

There is a second SDP on the actual curve evaluations at both diameter endpoints. Each nonnegative evaluation vector contributes a completely positive matrix, and normalized third moments give positive semidefinite slices. The witness for the 182,539-cone model admits an exact 715-term completely positive completion on all twenty scalar and height coordinates. [Divisor moments and exact certificates](compact_divisor_radial_moments.md)

The sphere equations supply a condition that complete positivity misses. At a \(D_9\) endpoint the nine evaluations satisfy \(f^\top C f=1-r^2\). A rational quadratic bound on the reference sphere was checked on all 511 nonempty supports and independently replayed using the original wall-height coordinates. The lifted inequality for variable \(r\) excludes the preceding SDP assignment by more than \(0.00019970\). A weaker consequence depending only on the first and second height moments excludes seven of the nine archived \(D_9\) profiles tested. [Independent spherical certificate](../../results/compact_divisor_spherical_faces_review_20261226.json) · [Radius-independent profile check](../../results/compact_spherical_donor_hulls_20261226.json)

The six oriented versions of the sphere inequality admit a new rational solution obtained by changing the second moments. An independent substitution checked every one of the enlarged model's 182,545 cone constraints and 12,940 equalities. [Registered sphere inequality](compact_d9_radial_sphere_cut.md) · [Full rational replay](../../results/compact_distance_20261223/n9/radialSphere1sdp/literal1/result.json)

There is also a full solution whose endpoint heights are supported on 52 rational points of the nonnegative \(D_9\) sphere. Each atom satisfies the radius equation exactly. All height-only moment inequalities valid on that sphere hold at this solution, including those obtained by adjoining higher moments of the same heights. [Atomic law and full SDP check](../../results/compact_distance_20261223/n9/radialSphere1sdp/sphereSupported1/result.json)

Every hypothetical compact Coxeter nine-polytope admits the surface lift, even when its walls have irrational Gram entries. It supplies the index condition on all real divisors, nefness against every irreducible curve, and integral adjunction data for an actual curve meeting the prescribed face with zero intersection. Every other compact real nine-polytope also admits it. An exclusion could still come from coupling the divisors to the Coxeter angles, the spherical links, and the incidences at different marked vertices. A restriction to one fixed K3 nef chamber requires its own coverage argument.
