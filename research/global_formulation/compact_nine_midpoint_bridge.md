# Joining two finite \(D_9\) vertices to a compact middle section

Start with an atom \(f\) of the registered 52-point height law, with \(f^\top C f=E_0=1-r_0^2\), where \(r_0=10^{-4}\) and \(C=A^{-1}\) for the unit-normal \(D_9\) Gram matrix \(A\). Keep the direction of \(f\) and write \(f'=f\sqrt{(1-r^2)/E_0}\). The value \(r=r_0\) keeps the original heights. Other choices change the distance between the two marked vertices. This is an individual chamber construction from the direction of an atom. [Original law and full primal replay](../../results/compact_distance_20261223/n9/radialSphere1sdp/sphereSupported1/result.json)

Use the hyperbolic sign convention. At the unit timelike point \(p\), place nine unit normals \(n_i\) with Gram matrix \(A\). There is a unique future unit vector \(q\) with \(p\cdot q=-1/r\) and \(q\cdot n_i=-f'_i/r\), by the sphere identity. Let \(o\) be the unit normalization of \(p+q\), and \(e\) the unit spacelike normalization of \(q-p\). Reflection \(S\) in \(e^\perp\) exchanges \(p,q\). The nine opposite normals are \(Sn_i\), with
\[
 n_i\cdot Sn_j=A_{ij}-\frac{1+r}{r E_0} f_i f_j .
\]
The construction requires all these products to be strictly below \(-1\). The two marked points are then vertices of a chamber with 18 distinct mirrors. Their distance is \(\operatorname{arcosh}(1/r)\).

## One wall completing two edges

A normal \(w\) fixed by \(S\) has equal products \(-s_i\) with both \(n_i\) and \(Sn_i\). Write
\[
 D=C-\frac{1+r}{E_0(1-r)}(Cf)(Cf)^\top,\qquad
 w=t p-\sum_i(Cs)_i n_i,\qquad
 t=\sqrt{\frac{1+r}{E_0(1-r)}}(Cf)^\top s .
\]
The choice of \(t\) is precisely \(w\cdot(q-p)=0\). The unit-normal equation is \(s^\top D s=1\). Omit one axis \(k\) and let \(I\) be the other eight. Prescribe \(s_I=0\), or give one entry the value \(1/2\) and set the rest to zero. The unit-normal equation is now quadratic only in \(s_k\). Require \(s_k>1\) and \(1-s_I^\top A_I^{-1}s_I>0\). The latter inequality is positive definiteness of the new nine-wall vertex Gram. In the inward unit direction \(-\sum_i C_{ki}n_i/\sqrt{C_{kk}}\) of the old edge, the new endpoint has
\[
 \tanh d(p,x)=\frac{t\sqrt{C_{kk}}}{(Cs)_k}\in(0,1).
\]
It satisfies every opposite-end inequality because its eight supporting near-end walls are ultraparallel to every opposite-end wall. Reflection gives the second new finite endpoint \(Sx\). The two endpoints lie on the same mirror. They are distinct since a common point would lie on a near-end wall and its strictly ultraparallel reflection.

## Using that wall as a side of Bugaenko's eight-polytope

In the perpendicular bisector \(e^\perp\), the signed distance of \(o\) from the bridge has hyperbolic sine
\[
 \delta=-o\cdot w=\sqrt{\frac{2r}{E_0(1-r)}}(Cf)^\top s>0.
\]
In a model of Bugaenko's compact \(P_8\), choose a unit facet normal \(b_0\), and let \(z\) be the unit normalization of the sum of its incident archived vertex representatives. The point \(o'=\sqrt{1+\delta^2}\,z-\delta b_0\) has \(o'\cdot b_0=-\delta\). The checker verifies \(o'\) is interior. Therefore an isometry of hyperbolic eight-space takes the ordered point and wall \((o',b_0)\) to \((o,w)\). Transport the other ten facets under this isometry and extend their mirrors perpendicularly to the bisector.

For each other belt wall \(b\), put \(d=-b\cdot o\). Its component perpendicular to \(e,o\) has length \(\sqrt{1+d^2}\). The corresponding component of \(n_i\) has length \(V_i=\sqrt{1-f_i^2/E_0}\), and \(-o\cdot n_i=T_i=f_i\sqrt{(1-r)/(2rE_0)}\). Hence
\[
 b\cdot n_i=b\cdot Sn_i\le -T_i d+V_i\sqrt{1+d^2}.
\]
When these upper bounds are strictly below \(-1\), the remaining choice of transverse rotation is arbitrary. The ten added mirrors preserve the two finite endpoints on the bridge because each added wall is ultraparallel to all eight near-end supports and to all eight reflected supports. If \(T_i>V_i\) for every \(i\), the projections of every end normal into the bisector are future timelike. All end inequalities are then strict on the entire bisector, so its section by the 29-wall chamber is exactly \(P_8\).

For a vertex \(y\) of that section outside the shared facet, all eight active belt walls are ultraparallel to every end wall. The entire geodesic \(\cosh(t)y+\sinh(t)e\) lies in those eight walls and in all belt halfspaces. At \(t=0\) it satisfies every end inequality strictly, and it cannot cross an end mirror while it lies on any of the eight active walls. Its two ideal directions \(y\pm e\) therefore survive. This gives an explicit obstruction to compactness, along with the closed eight-dimensional middle section and the two edges connected by the bridge. [Construction checker](../../scripts/construct_compact_nine_midpoint_bridge.py)

## Closing the normal geodesics over all 41 middle vertices

Write \(y_i\) for the unit future vectors of the 41 base vertices. For positive scales \(t_i\) put \(a_i^\pm=t_i y_i\pm\sqrt{1+t_i^2}\,e\). These are unit outward wall normals, strictly negative on the whole middle section. Their intersections with the normal geodesic over \(y_i\) are the finite points \(X_i^\pm=\sqrt{1+t_i^2}\,y_i\pm t_i e\). Each cap is orthogonal to the eight walls through \(y_i\). For every nonincident side \(b\) the checker requires \(-t_i y_i\cdot b>1\). At a marked end vertex it requires
\[
 t_i(-o\cdot y_i)>\sqrt{1+t_i^2}\tanh(d(p,q)/2).
\]
To verify that a cap is ultraparallel to both copies of an end wall \(n\), write \(k=|e\cdot n|\). It suffices to prove \(t_i(-y_i\cdot n)-k\sqrt{1+t_i^2}>1\). This comparison is uniform over the residual rotation of the two frames. For any nonbridge belt side \(b\) containing \(y_i\), the previous construction supplies \(-b\cdot n\ge\kappa>1\). Project \(n\) perpendicular to both \(e\) and \(b\). This is a future timelike vector of squared norm \(1-k^2-(b\cdot n)^2\). Reverse Lorentz Cauchy gives
\[
 -y_i\cdot n\ge\sqrt{k^2-1+\kappa^2}>k.
\]
Such a side exists at every base vertex. Hence sufficiently large common scales always satisfy the end-wall tests. The checker also uses the known component along the bridge wall to sharpen this bound at individual vertices.

Put \(c_{ij}=-y_i\cdot y_j\). Opposite-sign caps have Gram entry strictly below \(-1\). The same-sign entry for distinct vertices is \(-t_it_jc_{ij}+\sqrt{(1+t_i^2)(1+t_j^2)}\). The checker first tries equal scales with minimum-distance pairs at order \(m=2,\ldots,16\), followed if needed by a strictly ultraparallel common scale. It also tests matched base edges with both endpoint scales given by \(t^2=(1+\cos(\pi/m))/(c_{ij}-1)\). The contact is exact by construction. Remaining caps must have strictly ultraparallel products. Over this whole matched edge at least one cap excludes each ideal direction: the nearest endpoint distance \(h\) satisfies \(\cosh^2h\le(1+c_{ij})/2<1+1/t^2\). On each sign the two meeting caps produce a finite vertex with the seven belt walls common to the edge.

To verify existence of these vertices, let \(I\) be the proposed nine mirrors and \(\Gamma\) their positive definite Gram matrix. Its off-diagonal entries are nonpositive, so \(\Gamma^{-1}\) is entrywise nonnegative. Subtract from the strict interior point \(o\) its orthogonal projection onto the span of the normals in \(I\). The resulting vector is future timelike. The operation adds a nonnegative combination of these normals to \(o\), so all other wall products remain strictly negative. Normalization gives the vertex with exactly the claimed supports. This applies both to the two caps on a matched edge and to every individual pole \(X_i^\pm\). The old bridge endpoints persist because a previously active end wall through each endpoint is ultraparallel to each new cap and the old endpoint vertex \(p\) or \(q\) lies strictly inside every cap.

For an uncovered edge point, the checker gives positive weights \(u_i\) and the unit vector \(y=(\sum u_i y_i)/\sqrt{\sum u_i u_j c_{ij}}\). It verifies \(t_h(-y_h\cdot y)>\sqrt{1+t_h^2}\) for all 41 centers and the preceding strict end bound on a nonbridge facet through \(y\). Both \(y+e\) and \(y-e\) then obey all 111 halfspaces. [Polar-cap checker](../../scripts/extend_compact_nine_midpoint_polar_caps.py)

On the positive ideal boundary above the bisector, this problem is an explicit ball covering. The normal \(a=t y+\sqrt{1+t^2}e\) excludes the open ball of radius \(R=\operatorname{arsinh}(1/t)\) centered at \(y\), since \((x+e)\cdot a>0\) precisely when \(-x\cdot y<\cosh R\). A relevant end normal also has this form, with \(t=\sqrt{k^2-1}\). The closures of two such balls are disjoint when their wall product is below \(-1\): substituting the radii gives exactly \(d(y_i,y_j)>R_i+R_j\). An attempted covering with this family must therefore connect its contributing groups of balls by genuine angle contacts. If two disjoint groups each contain a base vertex outside all the other groups, their finite union cannot cover the connected middle section. When the checker gives a strict escape on an edge or lower-dimensional face, moving the base point slightly toward the strict interior makes every belt inequality strict as well. An open patch of the ideal boundary survives and the chamber has infinite volume.

## A finite continuation over all 164 complete edges

The 111-wall construction gives a simultaneous extension over the entire one-skeleton. Write \(R_i=\operatorname{arsinh}(1/t_i)>0\) for the radius of the previously installed ball over base vertex \(i\). If the two endpoint caps of edge \(ij\) meet at a finite angle, their open balls already cover that edge. Otherwise \(L=d(y_i,y_j)>R_i+R_j\). Choose \(n\ge2\) new sites along the edge at successive distances
\[
 l_i(s),\quad \lambda(s),\ldots,\lambda(s),\quad l_j(s),\qquad
 \cosh l_h(s)=\frac{\sqrt{1+s^2}\sqrt{1+t_h^2}}{s t_h},\qquad
 \cosh\lambda(s)=1+1/s^2 .
\]
Here the first and last distances are measured from the endpoint centers and there are \(n-1\) intermediate steps. Install a polar cap of scale \(s\) on each sign at every new site. All successive walls of one sign meet at right angles. Each orthogonal separation between two centers is strictly greater than either radius and strictly smaller than their sum. Thus nonconsecutive caps in this chain are strictly ultraparallel, and consecutive open balls cover the whole intervening arc.

All new sites lie in the closed middle subinterval \([R_i,L-R_j]\), contained in the relative interior of the edge. Distinct edges have different seven-side supports. Pick a side containing one edge but missing the other as a whole. Its height is strictly positive on the compact trimmed interval of the latter. This bounds the distance between the two trimmed intervals below by a positive number. The same argument gives positive distance to every nonincident belt side. For any old cap at a vertex outside this edge, there is a supporting side of the edge missing that vertex. That side is strictly ultraparallel to the cap, hence its hyperplane in the middle has a positive distance from the closed old ball. For every relevant end ball the same argument applies to any nonbridge support. The sum of two new radii, or a single new radius for a fixed old object, can therefore be chosen below the relevant distance bounds. These conditions hold simultaneously because the number of edges is finite. The marked vertices \(p,q\) lie strictly inside all sufficiently large-scale caps since \(\tanh(d(p,q)/2)<1\).

Fix a sufficiently large lower scale \(S\) for an edge. Choose \(n\) so that \(l_i(S)+(n-1)\lambda(S)+l_j(S)>L\). The left side is continuous and strictly decreasing as a function of \(s\), with limit \(R_i+R_j<L\). The unique root at which the sum equals \(L\) is the required exact scale, and exceeds \(S\). This gives a finite chamber that retains all 111 walls and every previous finite vertex, with both ideal directions excluded over every point of all 164 edges. Its additional finite vertices are given by each pair of consecutive caps and the seven supporting belt walls.

The [finite subdivision checker](../../scripts/extend_compact_nine_midpoint_full_skeleton.py) computes separate lower scales and site counts on each edge, together with two-sided brackets for their unique roots. To bound heights it minimizes \(A\cosh t+B\sinh t\) on each closed trimmed interval. It checks inter-edge separation using the supporting sides, the old vertex balls and end balls using the preceding distance comparisons, and the marked vertices by a bound on \(-o\cdot y\) along the trimmed edge. The output specifies the chains by these equations and counts. The old point certified against *every* one-skeleton center is checked separately against the 18 distinguished end walls in the polar receipt.

The certified middle uses donor atom 45, rescaled from \(r_0=10^{-4}\) to \(r=10^{-8}\). The first shared two-edge wall occurs at \(r=10^{-5}\). In the 29-wall construction the omitted axis is 4, the order-three wall is 0 and the shared Bugaenko facet is 0. [Midpoint construction and precise parameters](../../results/compact_nine_midpoint_bridge_20261226.json)

The common-scale branch fits all 82 vertex caps at \(t\approx8.017629\), with four order-three pairs on each sign. The matched branch covers 12 complete edges directly, with ten right contacts and two order-three contacts per sign. It admits all 82 pole vertices, 24 additional finite vertices above those edges and both original \(D_9\) vertices with their two bridge endpoints. The six-vertex combination previously certified against every possible one-skeleton-centered Coxeter cap also has strict end slack greater than 16.43 on both signs in this construction. [111-wall chamber, common and matched prescriptions](../../results/compact_nine_midpoint_polar_caps_20261226.json)

Starting with the matched branch, the explicit subdivision has 152 chains on each sign, with 2 to 1,448 interior sites per chain. The 28,242 additional walls give a 28,353-wall chamber. They realize 28,546 further finite vertices, one for each consecutive pair in each signed chain. Its ideal directions have been removed over every point of every one of the 164 base edges. The named six-vertex combination remains an ideal direction on both signs. The finite set of walls is specified by its indices and unique bracketed roots. The verification uses the separation inequalities for whole intervals. [All site counts, brackets and source bindings](../../results/compact_nine_midpoint_full_skeleton_20261226.json)

## An optimal cap over the surviving five-face point

Let \(y_*\) be the unit normalization of the six-vertex combination in the one-skeleton certificate. Its three incident belt sides are \(5,6,7\), so it lies in the relative interior of a five-face. Put \(\beta_j=-y_*\cdot b_j\). The exact scale
\[
 t=\frac{\cos(\pi/6)}{\beta_1}=22.5245932168\ldots
\]
gives two new caps \(t y_*\pm\sqrt{1+t^2}\,e\). Each meets belt sides \(5,6,7\) orthogonally and belt side 1 at \(\pi/6\). All other old wall products are strictly below \(-1\). The checker reconstructs the scale of each of the 152 chains by a bracketed root and verifies the 14,121 interior cap sites on each sign. The amount by which each targeted null vector violates its new wall exceeds 0.022187.

The resulting radius \(\operatorname{arsinh}(1/t)=0.04438134717\ldots\) is the largest possible for this center with these walls. Any larger radius gives a smaller positive scale at side 1, requiring order 3, 4 or 5. The cosines then forced at side 2 fall respectively between the orders \((3,4),(5,6),(8,9)\). Each interval is strict. Lower scales below the order-three value give a cosine strictly between zero and one half at side 1. This optimality is local to the specified center.

On each new mirror the common face supported by that mirror and sides \(1,5,6,7\) is a complete copy of \(\mathbb H^4\). Its normal Gram matrix is \(I_2(6)\oplus A_3\), since side 1 is orthogonal to sides \(5,6,7\). The positive-Gram projection produces a point satisfying all other inequalities strictly. Every other wall is strictly ultraparallel to the new mirror and therefore misses the entire common four-space.

The 28,355-wall chamber still admits both ideal directions above the unit normalization of \(y_0+y_1+y_2\). Their strict slack exceeds 0.117776 on every end wall, 0.540932 on every original vertex cap, 0.223382 on every chain of caps and 33.44328 on the two new walls. The remaining belt inequalities follow from membership in the base face. Perturbing towards the interior gives an open boundary patch. [Full-wall cap parameters and next ideal escape](../../results/compact_nine_midpoint_six_vertex_cap_20261226.json) · [Checker](../../scripts/cap_compact_nine_midpoint_residual.py)

## Two seven-dimensional faces forced in every compact completion

Let \(a_\pm=t y_*\pm\sqrt{1+t^2}e\) be the two last caps. In any compact completion retaining these walls and the belt, each pair \(\{a_\pm,b_1\}\) supports a compact seven-face \(Q_\pm\). The two supporting normals have diagram \(I_2(6)\), so the pair is elliptic and the face is nonempty. Each facet of \(Q_\pm\) comes from a spherical extension of this pair by one further wall. In rank three a spherical triangle with one angle \(\pi/6\) has its other two angles equal to \(\pi/2\). Indeed, even \(\pi/2+\pi/3+\pi/6=\pi\) is too small. Thus every bounding wall is perpendicular to both original supports, the intrinsic dihedral angles are their ambient angles, and \(Q_\pm\) is Coxeter. Among the existing walls only \(b_5,b_6,b_7\) can bound either face. They have diagram \(A_3\). [Old finite contacts](../../results/compact_nine_midpoint_six_vertex_cap_20261226.json)

For a compact Coxeter polytope \(Q\) of dimension at least five, let \(U\) be the wall set incident to finite dihedral bonds of order at least three. Then \(U\) contains a missing face. Otherwise \(U\) would be spherical. The Coxeter presentation would give a retraction of \(W_Q\) to the finite group \(W_U\) killing the other generators, since all mixed orders are two or infinity. The finite-index kernel is generated by conjugates of those outside reflections. Every finite subgroup of \(W_Q\) fixes a point, so it is contained in a conjugate of a spherical special subgroup. Such a special subgroup splits into its \(U\)-part and commuting outside involutions. Its intersection with the kernel is elementary abelian. Thus the kernel is a cocompact reflection group whose ridge stabilizers force right angles throughout its chamber, contrary to the dimension-four bound for compact right-angled polytopes. The missing face in \(U\) is a Lannér diagram, allowing a dotted pair. [Earlier retraction argument](compact_nine_ball_cover_constructions.md) · [Davis, Corollary 6.11.7](https://people.math.osu.edu/davis.12/second_edition.pdf#page=125)

Apply this to each \(Q_\pm\). Its new bounding walls must participate in nonright bonds whose collective set of endpoints, including the old endpoints, contains a Lannér diagram. This rules out any continuation adding only right-angle contacts and ultraparallel pairs, however many walls it uses. The face criterion also applies to every \(I_2(m)\) with \(m\ge6\) in a compact Coxeter nine-polytope. For \(H_4\) and \(F_4\) the same argument gives a compact five-face with this property, because each has only orthogonal spherical extensions.

The centers of all possible new bounding walls can be located explicitly. Write \(w=v+h e\) for any new unit outward normal. With \(v\in e^\perp\) we have \(v\cdot b_j\le0\) for every belt facet. This cone consists of zero and the future timelike rays over \(P_8\). Indeed, any spacelike vector in the cone would yield a future null vector there by adding a positive multiple to an interior timelike vector, contradicting compactness. A nonzero null vector or a past timelike vector is also excluded by compactness and pointedness. The possibility \(v=0\) gives \(\pm e\), incompatible with the old opposite caps. Hence uniquely
\[
 w=s u+\epsilon\sqrt{1+s^2}e,\qquad s>0,\quad u\in P_8,\quad \epsilon\in\{+1,-1\}.
\]
To bound \(Q_\epsilon\), \(w\) must have the indicated sign, its center \(u\) must lie on the compact belt facet \(b_1^\perp\cap P_8\), and its scale satisfies
\[
 s^2=\frac{1+t^2}{t^2\sinh^2 d(u,y_*)-1},\qquad
 d(u,y_*)>\operatorname{arsinh}(1/t).
\]
These equations come from \(w\cdot b_1=w\cdot a_\epsilon=0\). New walls of opposite signs are strictly ultraparallel. Thus the new bounding wall sets of the two compact seven-faces must be disjoint, and on each side the scale is determined by the center. Simultaneous realizations must also satisfy the remaining old wall inequalities.

## A field obstruction to completing the matched caps

Suppose a finite-covolume lattice in \(\mathrm{Isom}(\mathbb H^9)\) contains the two reflections in the positive caps at sites \(0\) and \(1\) of the matched branch. Its adjoint trace field has a nonreal embedding. In particular, any compact Coxeter completion retaining these reflections is outside the pseudo-arithmetic class. The calculation is independent of the relative rotation of the middle and end frames. It applies already to the matched 111-wall construction and hence to both of its full-skeleton descendants. Pseudo-arithmetic lattices have totally real adjoint trace field, whereas finite-volume Coxeter reflection groups with nonreal trace-field embeddings are known in dimension four. [Emery and Mila](https://arxiv.org/abs/1810.12837) · [Kolpakov](https://arxiv.org/abs/2611.05795)

Let \(c=c_{12}\). In the matched branch the caps at \(1,2\) meet orthogonally. The unmatched site \(0\) takes the common scale originally calibrated to order three on the same edge. The only rescaling allowed for unmatched sites was repeated doubling, and both recorded scale enclosures lie in \((8,9)\). Consequently
\[
 t_1^2=\frac{1}{c-1},\qquad t_0^2=\frac{3}{2(c-1)},\qquad
 c^2=\frac{3+\sqrt5}{5}.
\]
Write \(\phi=(1+\sqrt5)/2\). Since \(c=\phi\sqrt{10}/5\), the automorphism of \(\mathbb Q(\sqrt5,\sqrt{10})\) that reverses \(\sqrt5\) and fixes \(\sqrt{10}\) sends \(c\) to \(c'=-\sqrt{(3-\sqrt5)/5}\in(-1/2,0)\). Extend it to the algebraic numbers. For the unnormalized vertex rays \(v_i\), exact projection gives
\[
 c_{01}^2=\frac{(v_0\cdot v_1)^2}{(v_0\cdot v_0)(v_1\cdot v_1)}
 =\frac{9+4\sqrt5}{5}.
\]
Thus \(c_{01}=1+2/\sqrt5\), with positive conjugate \(1-2/\sqrt5\). [Cap prescriptions](../../results/compact_nine_midpoint_polar_caps_20261226.json) · [Exact three-vertex calculation](../../scripts/check_compact_nine_midpoint_cap_trace.py) · [Verification output](../../results/compact_nine_midpoint_cap_trace_run_20261226.json)

Let \(g\) be the Gram entry of the two positive caps. It equals
\[
 g=-t_0t_1c_{01}+\sqrt{1+t_0^2}\sqrt{1+t_1^2}.
\]
Since \(c'\in(-1/2,0)\), the conjugate of \(t_1^2\) is in \((-1,0)\) and that of \(t_0^2\) is less than \(-1\). Thus the first summand of the conjugated Gram entry is real and nonzero. The second is purely imaginary and nonzero. It follows that \(g^2\) has a nonreal conjugate.

For the product \(h\) of these two reflections, the trace on their two-dimensional normal span is \(4g^2-2\), the determinant there is one, and the remaining eight dimensions are fixed. The adjoint representation is the exterior square of the ten-dimensional Lorentz representation. Hence
\[
 \operatorname{tr}(\operatorname{Ad}h)
 =1+\binom{8}{2}+8(4g^2-2)=13+32g^2.
\]
This element belongs to the adjoint trace field of every containing lattice. Its nonreal embedding extends to that number field. The conclusion still allows a non-pseudo-arithmetic compact completion, and replacing one or both reflections changes the construction to which the obstruction applies.

The same two-reflection trace formula restricts the free transverse rotation already at 29 walls. Fix algebraic frames for the ends and the middle. Such frames exist by diagonalizing the given algebraic Gram forms and matching the algebraic point and bridge wall by orthogonal bases. Suppose a lattice of finite covolume contains all 29 reflections. Its adjoint trace field is a number field in this dimension, so every end–belt product \(g_{ij}\) is algebraic by the formula for \(13+32g_{ij}^2\). The near-end normals span \(p^\perp\). At least one reflected normal has nonzero product with \(p\), since \(p\cdot Sn_i=q\cdot n_i=-f_i'/r\ne0\). The two ends therefore span the ten-dimensional ambient space. Solving in this algebraic basis recovers all coordinates of each transported belt normal from the end–belt products. As the belt normals span \(e^\perp\), the entire isometry transporting the middle section has algebraic entries in the chosen frames. In particular only countably many of the \(O(7)\) transverse rotations can admit a finite-covolume completion. This excludes each nonalgebraic rotation even when the lattice sought has a nonreal conjugate place. The algebraic rotations remain candidates. [Number-field property for lattices in dimension at least four, §1](https://arxiv.org/abs/1810.12837)
