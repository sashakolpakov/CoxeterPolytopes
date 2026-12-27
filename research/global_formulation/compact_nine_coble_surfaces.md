# Real hyperplane sections of Coble surfaces

**No real hyperplane section of the full nef cone of an unnodal Coble surface gives a compact Coxeter nine-polytope.** The obstruction applies to every orientation of the hyperplane. A finite vertex can have at most one nonright pair of facets. Any nonright ridge would then be a compact right-angled seven-polytope. This uses the published compact right-angled dimension bound and is independent of the repository's proposed diameter estimates.

On a special nodal Coble surface, an explicit cubic and conic give a real nine-dimensional nef section with **two finite \(E_8+A_1\) vertices joined by a whole edge**. For the explicit ample divisor below the full section is compact. A different ridge has angle strictly between \(\pi/4\) and \(\pi/3\). Allowing the two endpoints to move independently still gives no compact Coxeter section with this perpendicular \(E_8\) tree and these two configurations of zero curves.

For nodal Coble surfaces with irreducible boundary, the proposed diameter-endpoint lemma gives a further necessary test. Both selected endpoints must have type \(E_8+A_1\), their two curve configurations must have odd cross-intersection determinant, and the K3 double cover must have Picard number at least 19. The two constructed vertices share their \(E_8\) component, so the project's diameter selection would require a different pair. [Selection of the two diameter ends](compact_diameter_coupling.md)

## The surface and its actual walls

Work over \(\mathbb C\). Blow up the ten distinct ordinary nodes of an irreducible plane sextic. In the basis of the pullback of a line \(H\) and exceptional curves \(E_i\), the surface \(Y\) has intersection form \(\operatorname{diag}(1,-1,\ldots,-1)\). The strict transform \(C\) of the sextic represents \(-2K_Y=6H-2\sum_i E_i\) and has square \(-4\). The positive unit sheet is \(\mathbb H^{10}\), so a linear Lorentzian hyperplane gives \(\mathbb H^9\). Unnodal means that the *blown-up surface* has no smooth rational curves of square \(-2\). Cantat and Dolgachev's Theorem 3.2 characterizes its open locus by finite incidence conditions on the ten points. Their Remark 3.3 identifies it as the general Coble locus. [Cantat and Dolgachev, §3](https://perso.univ-rennes1.fr/serge.cantat/Articles/Coble-web.pdf#page=18)

If an irreducible curve \(D\ne C\) has negative square, then \(K_Y\cdot D=-C\cdot D/2\le 0\). Adjunction gives \(D^2+K_Y\cdot D=2p_a(D)-2\ge-2\). The possibilities are smooth rational curves with \((D^2,C\cdot D)=(-1,2)\) or \((-2,0)\).

Near a timelike nef class \(x\), the whole nef cone is defined by finitely many curve inequalities. Indeed \(x\) is big, and Kodaira's lemma gives a numerical decomposition \(x=A+B\) with \(A\) ample and \(B\) an effective real divisor. For every sufficiently small perturbation \(u\), the class \(A+u\) is ample, so \(x+u\) pairs positively with each irreducible curve outside the finite support of \(B\). Every facet of a full-dimensional section at \(x\) is consequently induced by an actual curve orthogonal to \(x\). Inequalities identically zero on the section can be discarded. The Hodge index theorem makes \(x^\perp\) negative definite. [Bauer, Küronya and Szemberg, local structure of the nef cone, §1](https://arxiv.org/abs/math/0312211)

On an unnodal surface, \(C\) and a \((-1)\)-curve \(D\) cannot both be orthogonal to \(x\), since the nonzero effective divisor \(C+2D\) has square zero. Two distinct \((-1)\)-curves orthogonal to \(x\) must be disjoint, since their sum otherwise has nonnegative square. At a finite section vertex there are at least nine inducing curves. They must therefore all be mutually disjoint \((-1)\)-curves.

## A nonright ridge would be right-angled

Use the negative of the divisor intersection product as Lorentz form \(\langle\ ,\ \rangle\), so outward unit curve normals \(a_i\) have square one. Write \(h\) for the unit spacelike pole of the section and \(s_i=\langle a_i,h\rangle\). At a finite vertex, choose one inducing curve per incident facet. The projected normals are nonzero, independent and perpendicular to the timelike vertex. Compact Coxeter polytopes are simple because their finite vertex links are spherical Coxeter simplices. For mutually disjoint curves the cosine of the angle of two section facets is
\[
 b'_{ij}=\frac{s_i s_j}{\sqrt{1-s_i^2}\sqrt{1-s_j^2}} .
\]
All pairs meet at a ridge through the vertex, so all these cosines are nonnegative. Thus the nonzero tilts have one sign and give a nonright angle for each pair. Three such facets would have all three cosines at least \(1/2\), since their angles are Coxeter angles. The sum of their three normalized projected normals would have squared norm at most zero, contrary to independence in the positive definite tangent space. Hence at most one pair at each vertex is nonright.

If a compact section has a nonright ridge \(R=F_1\cap F_2\), consider any ridge of the seven-polytope \(R\) and choose a vertex on it. By simplicity the two incident facets *of* \(R\) are cut there by two further original facets \(F_3,F_4\). Their normals are perpendicular to each other and to both normals of \(F_1,F_2\), since the only nonright pair at the vertex is \(F_1,F_2\). They give a right intrinsic angle in \(R\). This holds at every ridge of \(R\), so \(R\) is a compact right-angled hyperbolic seven-polytope. If the section has no nonright ridge, it is itself compact and right-angled in dimension nine. Both cases contradict the published upper bound of four. The same argument excludes compact Coxeter hyperplane sections of dimension at least seven in any surface nef cone for which every set of curves inducing a finite section vertex is mutually orthogonal. [Potyagailo and Vinberg, §2](https://ems.press/journals/cmh/articles/457)

## Ten ideal points in the canonical section

The special section \(K_Y^\perp\) can be tested directly even on a nodal surface. For each omitted node \(j\), the class
\[
 f_j=3H-\sum_{i\ne j} E_i=-K_Y+E_j
\]
is nef and has square zero. On the blow-up of the other nine nodes, take any cubic through them, which exists by the dimension of the vector space of cubics. It has no common component with the irreducible sextic. Bézout's total intersection of 18 is exhausted by multiplicity two at each of these nine points. Hence the cubic is simple at each, the strict transforms are disjoint, and it misses the omitted node. The sextic and twice the cubic define a base-point-free pencil of class \(2f_j\) on the nine-point blow-up. Its pullback to \(Y\) is nef. In particular \(K_Y\cdot f_j=0\) and \(f_i\cdot f_j=1\) for \(i\ne j\). The Gram matrix of the ten nef rays has eigenvalues \(9,-1,\ldots,-1\), so their positive span contains timelike rays in this section. A segment from one of these rays to any \(f_j\) reaches the ideal boundary. [Halphen description of the Coble blow-down, Cantat and Dolgachev, Proposition 3.1](https://perso.univ-rennes1.fr/serge.cantat/Articles/Coble-web.pdf#page=17)

The canonical-section obstruction also covers classical Coble surfaces with \(K_Y^2=-1\) and irreducible boundary whose plane presentation uses infinitely near points. Cantat and Dolgachev's Proposition 3.1 writes each as the blow-up of the singular point of an irreducible fiber of a Halphen surface of index two. The pulled-back fiber class is nef, isotropic and perpendicular to \(K_Y\). Its segment to any hypothetical timelike nef point in \(K_Y^\perp\) proves noncompactness. The adjunction and curve arguments above use only the irreducible boundary and the Picard rank eleven. [Cantat and Dolgachev, Proposition 3.1](https://perso.univ-rennes1.fr/serge.cantat/Articles/Coble-web.pdf#page=17)

## Two finite Coxeter vertices on one edge

Start with the plane cubic \(F=y^2z-x^3+xz^2=0\), with flex origin \(O=[0:1:0]\) and nonzero point of order two \(P=[0:0:1]\). The smooth conic \(D=y^2+xz=0\) meets it only at \(P\) with multiplicity six. In the affine chart \(z=1\), restriction of \(D\) to the cubic gives \(x^3\), and \(x\) vanishes to order two at \(P\). Blow up nine successive points along the cubic above \(P\), starting with \(P\) itself. Write \(e_i\) for total exceptional divisor classes, \(A=3H-\sum_{i=1}^9e_i\) for the strict cubic, \(T_i=e_i-e_{i+1}\) for \(1\le i\le8\), and \(D'=2H-\sum_{i=1}^6e_i\) for the strict conic. The \(T_i\) form a chain of \((-2)\)-curves. The conic \(D'\) has square \(-2\) and meets this chain once at \(T_6\).

The two plane sextics \(F^2,D^3\) give the following effective divisors in \(|2A|\) after removing the nine assigned double points:
\[
 2A,\qquad 3D'+T_1+2T_2+3T_3+4T_4+5T_5+6T_6+4T_7+2T_8 .
\]
Their supports are disjoint, by the blow-up construction. They define a base-point-free genus-one pencil. For connectedness, the class \(A\) is primitive and \(|A|\) has just one member. In fact its restriction to the smooth cubic is \(\mathcal O_A(9O-9P)\), nontrivial of order two, so \(h^0(A)=1\) by the divisor exact sequence. A disconnected generic fiber in the pencil would give a moving divisor of class \(A\) by Stein factorization, since the surface is rational and \(2A\) has divisibility two. The reducible fiber displayed above has affine \(E_8\) diagram and multiplicities of Kodaira type \(II^*\). Removing \(T_1\) gives the finite \(E_8\) tree \(S=\{T_2,\ldots,T_8,D'\}\).

One can locate another singular fiber directly. Take \(a^2=-1/3\) and \(\lambda=16/(9a)\). In the chart \(z=1\), \(F^2/D^3\) has a critical point at \((a,0)\) with value \(\lambda\). Its restriction to \(y=0\) is \((1-x^2)^2/x\). At \((a,0)\) the mixed derivative vanishes by evenness in \(y\), and the two diagonal second derivatives are \(-8/a\) and \(-16/(3a^2)\). Hence \(F^2-\lambda D^3\) has an ordinary node there. Every other fiber has irreducible support because \(A^\perp/\mathbb R A\) is negative definite of rank eight, exhausted by the components of \(S\). A component of a different reducible fiber would give a nonzero vector there perpendicular to \(S\). The displayed node is away from the nine blow-ups, on a reduced fiber. An irreducible genus-one fiber with one node has smooth rational normalization and no further singularity.

Blow up this node. The exceptional curve \(E\) has square \(-1\) and the strict transform \(C\) of the fiber has square \(-4\). Here \(C+2E=2A\), using the same symbol for the pullback of \(A\). Thus \(C=-2K_Y\), and \(-K_Y=A-E\) is ineffective since the unique member of \(|A|\) misses the node. In fact \(|2A|\) is the displayed pencil: the divisor exact sequence from \(A\) to \(2A\) gives \(h^0(2A)\le2\) and the two members give equality. The nodal fiber is the unique member passing through the chosen point. This gives a Coble surface with irreducible boundary. All eight curves of \(S\) remain disjoint from both \(C\) and \(E\). The Halphen blow-up also occurs in the literature on Coble surfaces. Kondō classifies the cases of finite automorphism group. Constructing this edge requires no identification of its surface with an entry of that classification. [Kondō, Proposition 3.8 and Theorem 1.1](https://arxiv.org/abs/2102.00591)

Choose an ample integral divisor \(L\) on \(Y\). Project it orthogonally off the curves \(S\cup\{E\}\) to get \(p\), and off \(S\cup\{C\}\) to get \(q\). Both are timelike. Each projection adds strictly positive multiples of its nine curves to \(L\). Indeed the negative intersection block is the \(E_8\) Cartan matrix plus one positive diagonal entry. The inverse Cartan matrix has positive entries by the series \((2I-T)^{-1}=\frac12\sum_{k\ge0}(T/2)^k\) for its connected adjacency matrix \(T\). The coefficients on the singleton are \(L\cdot E\) and \(L\cdot C/4\), respectively. It follows that the only zero curves at \(p\) and \(q\) are their designated nine. All other irreducible curves intersect the starting ample class positively and the added distinct curves nonnegatively.

The space \(V=\operatorname{span}(S,p,q)\) has signature \((1,9)\): the independent timelike classes \(p,q\) are perpendicular to \(S\), with \(p\cdot E=q\cdot C=0\) and \(p\cdot C,q\cdot E>0\). The eight walls \(S\) cut out a hyperbolic line in \(V\). On that line the inequalities defined by \(E,C\) give precisely the segment between the two normalized rays \(p,q\). Convexity places the entire segment in the nef cone. At each end the projected singleton normal is nonzero and perpendicular to \(S\), so the rank-nine local chamber really has type \(E_8+A_1\). The local finiteness proved above rules out other walls cutting the corner. The isotropic ray \(A=(C+2E)/2\) is perpendicular to \(S\) and \(E\). If it belonged to \(V\), it would belong to \(\operatorname{span}(p,q)\), where orthogonality to \(E\) singles out the timelike ray \(p\). This proves that this fiber direction misses the section. The following calculation determines compactness for the chosen ample divisor and tests a ridge away from this edge.

The edge lengths vary explicitly. Let \(B\) be the projection of \(L\) off \(S\) alone, and write \(b=B^2,\ e=B\cdot E,\ c=B\cdot C\). Then \(p=B+eE,\ q=B+cC/4\), giving
\[
 \cosh d(p,q)=
 \frac{b+e^2+c^2/4+ec/2}{\sqrt{(b+e^2)(b+c^2/4)}} .
\]
Replace \(L\) by \(L+tA\), for real \(t\ge0\). This class stays ample since \(A\) is nef. The two singleton intersections stay fixed, and \(b\) increases by \(t(c+2e)\), since \(2A=C+2E\). The edge remains finite with its two \(E_8+A_1\) vertices for every finite \(t\); its length tends to zero as \(t\) grows. At either vertex every other edge is perpendicular to this edge, by the direct-product tangent cone. Moving a positive distance on such an edge increases the hyperbolic distance to the other endpoint, so these adjacent vertices cannot be the two diameter vertices of a compact completion.

For exact coordinates take \(L=47H-\sum_{i=1}^9(10-i)e_i-e_{10}\). It is ample: the ten multiplicity weights sum to 46, and an irreducible plane curve of degree \(k\) has multiplicity at most \(k\) at each point of its successive strict transforms. Thus \(L\) pairs positively with its final strict transform. It also pairs positively with every prime exceptional curve, and \(L^2>0\). In this section \(\cosh^2 d(p,q)=194481/152240\). The Halphen pencil and the two line pencils through the first blow-up point and the node each have nonzero product with the computed pole. [Divisor coordinates, pole and exact pencil checks](../../results/compact_coble_edge_coordinates_20261226.json)

## Compactness and a non-Coxeter ridge of the explicit section

Scale the recorded pole by 95 to obtain
\[
 h=(-9,163,-29,-29,-29,-29,-29,-29,-29,-29,95),\qquad h^2=-42241 .
\]
Normalize positive rays by \(H\cdot v=1\), writing \(v=H-\sum_{i=1}^9m_i e_i-zE\). The section equation is
\[
 163m_1-29\sum_{i=2}^9m_i+95z=9 .
\]
The eight exceptional chain curves, \(e_9\) and \(E\) imply \(m_1\ge\cdots\ge m_9\ge0\) and \(z\ge0\). The conic \(D'\) and the boundary curve \(C\) give \(\sum_{i=1}^6m_i\le2\) and \(\sum_{i=1}^9m_i+z\le3\). The line through \(P\) and the node has equation \(y=0\) and class \(H-e_1-E\) after the blow-ups. The tangent line \(x=0\) at \(P\) has contact order two with the original smooth cubic and misses the node. Its strict transform has class \(H-e_1-e_2\). Their inequalities give \(m_1+z\le1\) and \(m_1+m_2\le1\).

These inequalities define a bounded outer polytope, since all ten coordinates are nonnegative and their sum is at most three. Every vertex is the unique solution of the section equation and nine independent active inequalities. Solving every such system and checking all fourteen inequalities gives 38 distinct vertices. The convex function \(\sum m_i^2+z^2\) has maximum \(36083/36963<1\) there. Thus the entire outer polytope lies strictly inside the open unit ball in Klein coordinates. The full nef section is closed in this compact polytope. It has dimension nine by the finite local chamber at \(p\), and local finiteness of the walls then makes it a compact hyperbolic polytope. [Exact vertex enumeration and ridge calculation](../../results/compact_coble_section_ridge_20261226.json)

To test the angle, put \(J=H-E\), the nef pencil of lines through the node. Both \(A\) and \(J\) are isotropic and \(A\cdot J=3\). Their intersections with \(h\) are \(-96\) and \(86\), so \(x=43A+48J\) belongs to the section and has square \(12384\). A curve orthogonal to \(x\) must be orthogonal to both pencils. Orthogonality to \(A\) places it in a fiber of the Halphen pencil. Apart from the eight chain curves, the components of reducible fibers on the final blow-up are \(D',E,C\), whose products with \(J\) are \(2,1,4\). The irreducible fibers have support numerically proportional to \(A\). Hence the only zero curves at \(x\) are precisely \(T_1,\ldots,T_8\).

Their projections to \(h^\perp\) are independent, since their span has zero \(H\)-coordinate and \(h\) has nonzero \(H\)-coordinate. All are perpendicular to the timelike point \(x\), so their eight inequalities are independent on its nine-dimensional hyperbolic tangent space. Local finiteness now implies that \(T_1,T_2\) give actual facets meeting in a ridge. For \(u_i=T_i-(h\cdot T_i)h/h^2\), the products \((u_1^2,u_1\cdot u_2,u_2^2)\) are \((-47618/42241,1,-2)\). Consequently the ridge angle satisfies
\[
 \frac14 < \cos^2\theta=\frac{42241}{95236}<\frac12 .
\]
It lies strictly between the consecutive allowed angles \(\pi/4\) and \(\pi/3\).

This obstruction persists when the ample divisor is replaced by \(L+tA\) for any finite \(t\ge0\). The unnormalized endpoints become \(p+tA,q+tA\), since \(A\) is orthogonal to all of the curves in the projections. The recorded coordinates give \(A\cdot p=A\cdot q=96\), hence a new pole is \(h_t=h+tA\). Its products with \(A,J\) are \(-96,86+3t\), so \((86+3t)A+96J\) still exposes the eight-chain face. The projected curves remain independent since \(h_t\cdot A=-96\) while \(A\) is orthogonal to their span. Write \(X=-h_t^2=42241+192t\). Only \(T_1\) has nonzero pole product, equal to \(-192\), and the same ridge has
\[
 \cos^2\theta_t=\frac{X}{4X-73728}.
\]
Since \(X>192^2\), this expression is strictly between \(1/4\) and \(1/2\). The angle tends to \(\pi/3\) but never reaches it for finite \(t\). This family therefore supplies no compact Coxeter nine-polytope.

## All ample choices giving the same two endpoint configurations

In this surface model the choice of ample class cannot repair the Coxeter angles. Keep the curves \(S,E,C\) above, take any ample real \(L\), and form the section from its two projections \(p,q\). This statement concerns the whole two-parameter set of edge poles and does not use a diameter hypothesis.

Put \(\eta=A\cdot p=A\cdot q\). In the projection formulas above \(\eta=e+c/2\), so \(0<k=1-e/\eta<1\) and \(p-q=\eta(E-kA)\). The pole \(h\) therefore satisfies \(h\cdot E=k(h\cdot A)\). Its product with \(A\) is nonzero. Otherwise \(h\) would lie in the Lorentzian plane perpendicular to \(S,E\) and be perpendicular there to the isotropic vector \(A\), hence a multiple of \(A\). Normalize \(h\cdot A=-1\). Orthogonality to \(S\) gives
\[
 h=(-1-3r,r+2,r,\ldots,r,k),\qquad X=-h^2=3-2r+k^2 .
\]
Likewise \(p\cdot S=p\cdot E=0\) and \(p\cdot A=\eta\) give
\[
 p/\eta=(1+3u,-2-u,-u,\ldots,-u,0),\qquad u=3-r ,
\]
where the last equality uses \(p\cdot h=0\).

A quartic bounds the allowed interval of \(r\). With \(D=y^2+xz\) and the cubic polynomial \(F=zD-x^3\), take
\[
 M=y^2D+x^4=D^2-xF .
\]
It is irreducible, being a primitive linear polynomial in \(z\) over \(\mathbb C[x,y]\). At \(P\) it has multiplicity three. After setting \(x=vy,z=1\), its strict transform has equation \(v+y+v^4y=0\), smooth at the infinitely near point in the cubic's tangent direction. The restriction of the quartic to the cubic is \(D^2\), of order twelve at \(P\). The first blow-up removes three units of intersection multiplicity and each blow-up along the remaining smooth branch removes one. The next eight centers on the cubic thus have multiplicity one on the quartic. Its value at the node is \(a^4\ne0\), so its strict transform has class \(4H-3e_1-\sum_{i=2}^9 e_i\). It is distinct from the nine zero curves of \(p\), whence
\[
 0 < (p\cdot M)/\eta = u-2 = 1-r .
\]

Let \(B=H-e_1-e_2\) be the actual tangent line of square \(-1\). It is disjoint from \(E\), and \(h\cdot B=1-r\). If \(0<r<1\), orthogonal projection off the two disjoint curves \(E,B\) takes a nef class \(v\) to the nef class \(v+(v\cdot E)E+(v\cdot B)B\). The projection of \(p\) pairs positively with \(h\), since \(p\cdot B>0\). The projection of \(A\) equals \(A+B\) and pairs to \(-r<0\). Perturb each input by a sufficiently small positive multiple of an ample divisor before projecting. The two strict signs persist, both resulting classes are timelike, and each is positive on every irreducible curve other than \(E,B\). Their appropriate positive combination in \(h^\perp\) has exactly these two zero curves. The projected curve normals are independent: a pole in \(\operatorname{span}(E,B)\) perpendicular to \(T_2\) must be proportional to \(E\), contrary to \(h\cdot A=-1\). We have thus exposed an actual ridge. With the divisor form the product of its projected normals is \(-k(1-r)/X<0\), giving an obtuse angle.

If \(r\le0\), the class \(J=C/2+B\) is nef and isotropic. It vanishes on \(C,B\), and every other irreducible curve has nonnegative product with both summands. Here \(A\cdot J=1\) and \(h\cdot J=k-r>0\), so a positive combination of \(A,J\) is timelike in the section. Among the vertical curves for \(A\), precisely \(T_1,T_3,\ldots,T_8,D',C\) vanish on \(J\). The support of every remaining irreducible fiber pairs positively with \(J\), as do \(T_2,E\). The eight members from the original affine fiber are independent since they form a proper subset of its affine \(E_8\) diagram. The additional curve \(C\) has nonzero \(E\)-coordinate. Projection preserves independence because all nine curves are perpendicular to \(A\) and \(h\cdot A=-1\). Thus \(T_1\) gives a true facet at this section vertex.

Both \(E,C\) already give true facets at the two original endpoints. Select \(E\) if \(s=\min(k,1-k)=k\) and \(C\) otherwise. Against the projected \(T_1\), the normalized product in the divisor form is strictly positive, with square
\[
 \frac{2s^2}{(X-2)(X-s^2)}
 \ \le\ \frac{2(1/4)}{(3-2)(3-1/4)}
 \ =\ \frac{2}{11}\ <\ \frac14 ,
\]
using \(X=3-2r+k^2\ge3\). This violates the pairwise Gram condition for a hyperbolic Coxeter chamber. In this sign convention any two distinct facet normals have normalized product \(0\), \(\cos(\pi/m)\ge1/2\) for \(m\ge3\), or a value at least one for disjoint supporting mirrors. This excludes a compact Coxeter section in both intervals covering all allowed \(r\). [Vinberg’s Gram and face criteria, as stated by Tumarkin in §2.3](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v14i1r69/pdf#page=6) [Exact divisor, normal and angle identities](../../results/compact_coble_edge_poles_20261226.json)

### Choosing the two endpoints independently

The common ample divisor can be dropped. Suppose the section contains timelike nef vertices \(p,q\) whose zero curves on the surface are exactly \(S\cup\{E\}\) and \(S\cup\{C\}\), respectively, and that its pole is perpendicular to \(S\). Normalize each vertex by \(A\cdot p=A\cdot q=1\). Their difference belongs to \(S^\perp\cap A^\perp=\operatorname{span}(A,E)\); products with \(E\) give \(p-q=E-kA\) for a real \(k\). The preceding normalization of \(h\) applies. In particular
\[
 h=T_1-B+kE-rA,\qquad X=-h^2=3-2r+k^2,\qquad r<1 .
\]
The quartic at \(p\) proves the last strict inequality as before. The same coordinate calculation for \(q\) gives \(q=(1+3v,-2-v,-v,\ldots,-v,-1)\) with \(v=3-r+k\). Then \(q^2=2(1-r+k)>0\), so \(k>r-1\). These endpoints make \(S,E,C\) true section facets. For example \(E\) projects independently of \(S\) at \(p\) because it pairs nontrivially with \(q\); the argument at \(q\) uses \(p\cdot C>0\).

The previous two cases handle \(0<k<1\). For other values of \(k\), two tests for an actual \(T_1\) facet suffice. The pencil \(J=C/2+B\) used above gives it whenever \(k>r\). When \(r<0\), the nef class \(A+B\) also pairs positively with \(h\). A positive combination of \(A+B,A\) in the section then has exactly the nine zero curves \(T_1,T_3,\ldots,T_8,D',E\). Their independence follows from the proper subset of the affine diagram and the separate exceptional curve. Thus \(T_1\) is again a facet. In either test write \(b(U,V)\) for the product of the projections of two facet normals in the divisor form, divided by the square roots of the negatives of their squares. If \(k>1\), the pair \(T_1,C\) has \(b<0\). If \(k<0\) and \(r<0\), the pair \(T_1,E\) has \(b<0\). If \(k=1\) and \(r\le0\), the two squared products for \((T_1,T_2)\) and \((T_1,E)\) are
\[
 \frac{X}{4(X-2)},\qquad \frac{2}{(X-2)(X-1)} .
\]
For \(X>4\) the first lies in \((1/4,1/2)\). For \(X=4\) the second is \(1/3\). When \(k=1\) and \(r>0\), the preceding obtuse \(E,B\) ridge applies.

For \(k<0\) and \(0<r<1\) that same real ridge exists, with positive squared product
\[
 b(E,B)^2=\frac{k^2(1-r)^2}{(3-2r)(2+k^2-r^2)} .
\]
Since \(|k|<1-r\), this gives \(0<b(E,B)<(1-r)^2/(3-2r)\le1/3\). At \(r=0\) the calculation persists, but ridge existence needs a separate argument. The timelike class \(A+B\) has exactly the ten zero curves \(T_1,T_3,\ldots,T_8,D',E,B\). They are independent since the first nine are independent and \(A\cdot B=1\). Thus their products \(y_D\) are independent local coordinates for the ambient hyperbolic tangent cone, cutting out its nonnegative orthant. Its section is \(y_{T_1}=y_B-k y_E\), so \(E,B\) are distinct true facets meeting at a ridge when \(k<0\). The same equation at \(k=r=0\) gives a single facet induced by both \(T_1,B\). The three true facets \(T_1,T_2,T_3\) then have bonds of orders six and three on a path. Their Gram matrix is affine, impossible in a compact hyperbolic Coxeter chamber.

It remains to consider \(k=0\), \(r\ne0\). For \(r<0\), both \(T_1\) and \(C\) are true facets, and the same two expressions above now give \(b(T_1,T_2)^2\) and \(b(T_1,C)^2\). Here \(X>3\). The tests for \(X\ge4\) apply directly. In \(3<X<4\), the first squared product lies strictly between \(1/2\) and \(3/4\), so it must equal \(\cos^2(\pi/5)=(3+\sqrt5)/8\). This forces \(X=1+\sqrt5\), where the second is \((5+\sqrt5)/10\), strictly between \(\cos^2(\pi/5)\) and \(\cos^2(\pi/6)\).

Finally suppose \(k=0\) and \(0<r<1\). The genuine \(B\) facet gives
\[
 b(B,T_2)^2=\frac{3-2r}{2(2-r^2)} .
\]
It decreases strictly from \(3/4\) to \(1/2\), and at \(r=1/3\) it equals \(21/34<\cos^2(\pi/5)\). Thus the only allowed bond has order five and requires \(0<r<1/3\).

The facet on \(E^\perp\) is the corresponding section of the nef cone on the nine-point Halphen surface before blowing up the node. Indeed a pullback divisor is nef precisely when its source divisor is nef. The negative curves on that surface are the nine components of the reducible Halphen fiber and the three curves \(e_9,B,M\). To see exhaustiveness, apply adjunction with \(K=-A\) on that surface. A negative curve outside the vertical components must have square \(-1\) and \(A\)-degree one. Its intersections with the components of the unique reducible fiber have multiplicity-weighted sum two. Therefore it meets \(T_1\) twice, \(T_2\) once, or \(T_8\) once, with all other products zero. These profiles occur on \(M,B,e_9\), respectively. For fixed profile the difference of two classes is perpendicular to the nine independent fiber-component classes, hence proportional to \(A\). Square \(-1\) and \(A\)-degree one determine that multiple uniquely. Two distinct irreducible curves could not share the resulting negative class.

On \(E^\perp\) in the section one has \(v\cdot T_1=v\cdot B+r(v\cdot A)>0\) at every timelike nef point. Also \(M\) is perpendicular to \(S,E\), so its projection to \(E^\perp\cap h^\perp\) is proportional to \(p\), with positive coefficient by \(p\cdot M>0\). Only \(S,B,e_9\) can bound this eight-dimensional facet. If it is compact and \(e_9\) does not bound it, its nine available facets force an eight-simplex. Its five facets \(B,T_2,T_3,T_4,T_5\) would have to meet. Their Gram matrix within \(E^\perp\) is a path with first bond five and all others three, because each is orthogonal to \(E\). Its determinant \(5/16-\cos^2(\pi/5)/2\) is negative. Thus \(e_9\) must bound the facet on \(E^\perp\). At a relative interior point of this new face, the only orthogonal curves upstairs are \(E,e_9\). Indeed distinct possible curve walls downstairs do not coincide with that of \(e_9\): its projection has a nonzero product with \(T_8\) and zero products with \(T_2,\ldots,T_7,D'\), except for its own intersections with the tree as specified by this profile. None of \(B,S\) has a proportional list of products. The curve \(e_9\) misses the node. Every curve upstairs other than \(E\) pushes forward to an irreducible curve downstairs, which must have negative square if it is orthogonal to a timelike point. Local finiteness and the orthogonal, independent projected normals of \(E,e_9\) show that \(e_9\) gives a true facet in the full nine-dimensional section. Its product against \(T_8\) satisfies
\[
 \frac12 < b(e_9,T_8)^2 =\frac{3-2r}{2(3-2r-r^2)}
 < \frac{21}{40} < \cos^2(\pi/5)
 \qquad(0<r<1/3).
\]
This eliminates the last interval. Consequently no pole perpendicular to this \(S\) carrying these two specified endpoints gives a compact Coxeter section of this surface. Other endpoint trees and other surfaces remain possible. [Exact incidence and angle checks for independent endpoints](../../results/compact_coble_independent_poles_20261226.json)

## The complete face lattice at the explicit pole

The compact section for \(L=47H-\sum_{i=1}^9(10-i)e_i-e_{10}\) has **12 facets and 38 vertices**. Its face lattice cannot support any compact hyperbolic Coxeter metric. To determine the full nef section, it suffices to check finitely many numerical curve classes, without assuming that the surface has finitely many curves.

In the chart \(H\cdot x=1\), let \(m\) be the vector of the ten multiplicities of \(x\). The fourteen curve inequalities in the compactness calculation give a bounded outer polytope \(Q\) with \(\|m\|^2\le R=36083/36963\). Each of its points is future timelike, so it intersects any effective curve of nonnegative square positively. The exceptional curves and the boundary have already been included. For any other irreducible curve capable of cutting \(Q\), write its class as \(dH-\sum b_i e_i\), with square \(-k\). Adjunction gives \(k\in\{1,2\}\) and
\[
 \sum b_i^2=d^2+k,\qquad \sum b_i=3d+k-2 .
\]
Here \(d\ge1\), every \(b_i\) lies between zero and \(d\), and \(b_1\ge\cdots\ge b_9\) along the chain of infinitely near points. If \(m\cdot b\ge d\) somewhere on \(Q\), Cauchy–Schwarz gives \((1-R)d^2\le Rk\). Thus the largest possible degree is six for \(k=1\) and nine for \(k=2\). Each further prime curve has nonnegative intersection with every one of the fourteen named prime curves. Enumerating **all** integer vectors with these properties, allowing even those without an effective representative, gives no strict cut at any vertex of \(Q\). Consequently \(Q\) equals the entire section. [Exact enumeration and vertex incidences](../../results/compact_coble_section_face_lattice_20261226.json) · [Checker](../../scripts/check_compact_coble_section_face_lattice.py)

The two line inequalities are redundant. The twelve facets come from \(T_1,\ldots,T_8,e_9,E,D',C\). Among them, \(\{T_1,\ldots,T_5,E\}\) and \(\{T_1,\ldots,T_8,D'\}\) are minimal nonfaces of orders six and nine. In a compact Coxeter chamber each minimal nonface is a Lannér diagram, of order at most five. This rules out reassigning the dihedral angles while keeping this face lattice. [Missing faces and the order bound](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls)

The nine-member obstruction survives every finite \(t\ge0\) in the pole family \(h_t=h+tA\). If \(y\) is timelike and nef in \(h^\perp\), then
\[
 y_t=y+\frac{t(A\cdot y)}{96}A
\]
is timelike and nef in \(h_t^\perp\). This linear map is injective since \(A^2=0\), and it preserves products with the nine components \(T_1,\ldots,T_8,D'\) of the reducible fiber. It therefore preserves a full-dimensional subset of each of their facets and a witness to every proper subintersection. A positive linear combination of the nine components equals \(2A\), and no timelike vector is perpendicular to \(A\). The whole intersection remains empty. Every section in this family consequently retains a face-lattice obstruction even if one allows a different metric.

For the explicit metric the ridge also prevents a finite dissection into Coxeter polytopes. If \(\theta/\pi\) were rational then \(2\cos(2\theta)=4\cos^2\theta-2\) would be an algebraic integer. Here it is rational and strictly between \(-1\) and zero. At a generic point on the relative interior of a ridge, a finite geodesic dissection gives a subdivision of the transverse angle into dihedral angles of the tiles. A sum of rational multiples of \(\pi\) cannot equal this \(\theta\). The same argument applies to each rational \(t\ge0\).

## The configurations required on a nodal surface

Suppose a finite section vertex has type \(D_9\) or \(E_8+A_1\). Choose its nine actual inducing curves as before. At the vertex all ambient unit normals are independent and lie in a positive definite space. Thus two \((-2)\)-curves have intersection at most one, and a \((-1)\)-curve meets a \((-2)\)-curve at most once. The boundary \(C\) is disjoint from all \((-2)\)-curves and cannot occur alongside a \((-1)\)-curve. Writing \(b_{ij}=-\langle a_i,a_j\rangle\), the only positive entries are \(1/2\) for a pair of \((-2)\)-curves and \(1/\sqrt2\) for a mixed pair. The graph of positive entries is a forest, because the sum of unit normals on any cycle would have nonpositive square.

For these curves, the numerator in the formula for \(b'_{ij}\) is \(b_{ij}+s_i s_j\). Three tilts of one strict sign would form a triangle in the section diagram. Two tilts of each sign would require all four opposite-sign pairs to be bonded in the original diagram, to keep the projected cosines nonnegative. This would give an original four-cycle. Thus at most three tilts are nonzero. If one tilt is zero and the other is nonzero, an original bond projects to a cosine strictly greater than \(1/2\), impossible in either of the two specified simply laced diagrams. An original right angle stays right for such a pair. The tilted and untilted nodes therefore have no bonds between them in the section. Every connected component of more than three nodes is entirely untilted. Its bonds retain their original cosine \(1/2\), including both curves' original square \(-2\). The isolated \(A_1\) may tilt. This supplies an actual tree of eight or nine \((-2)\)-curves orthogonal to both \(K_Y\) and \(h\). [Related pole argument for equal-length K3 walls](compact_nine_k3_endpoint_mod_two.md)

Assume now the [project's marked diameter-endpoint lemma](compact_angular_contact_balance.md#the-smaller-set-at-both-ends-of-a-diameter), which gives two distinct endpoints of these types. Compactness excludes \(h\parallel K_Y\) by the nef isotropic fiber in the canonical section. Hence \(U=K_Y^\perp\cap h^\perp\) has real dimension nine. If one endpoint \(p\) is \(D_9\), its nine untilted curves span \(U\). Each curve in the other endpoint's large component belongs to \(U\), so its corresponding section facet also contains \(p\). Nine shared facets would give the same vertex. Eight shared facets of type \(E_8\) are also impossible at \(D_9\). In the latter graph the trivalent vertex has arms of lengths \(1,1,6\), so no induced subtree has the three arms of lengths \(1,2,4\) of \(E_8\). Consequently both endpoints must have type \(E_8+A_1\).

Let \(\pi:X\to Y\) be the double cover branched over \(C\). Its canonical bundle is trivial since \(C\sim-2K_Y\), and \(\pi_*\mathcal O_X=\mathcal O_Y\oplus\mathcal O_Y(K_Y)\) gives \(h^1(\mathcal O_X)=0\). It is smooth because \(C\) is smooth. Each curve in the \(E_8\) tree is disjoint from \(C\). Its inverse image consists of two copies of \(\mathbb P^1\), and the absence of cycles lets one label the sheets consistently along all edges. The differences of corresponding curve classes in the two copies give a negative definite lattice with Gram matrix twice the negative \(E_8\) Cartan matrix. The covering involution negates it and fixes the independent rank-eleven pullbacks from \(Y\). Hence \(\rho(X)\ge 19\). In the marked K3 period domain, orthogonality to a fixed rank-19 lattice of signature \((1,18)\) leaves at most one complex dimension. Varying the integral marking gives at most a countable union of such loci. This constrains the K3 covers of candidates and leaves their full nef chambers to be determined. [Coble double covers and their periods, Dolgachev and Kondō, §3](https://arxiv.org/abs/1201.6093)

### The two endpoint trees have an odd cross determinant

For any \((-2)\)-curve \(D\) on \(Y\), label its two lifts arbitrarily and put \(\delta_D=D^+-D^-\). For any two such curves,
\[
 \frac{\delta_D\cdot\delta_B}{2}=D^+\cdot B^+-D^+\cdot B^-
 \equiv D\cdot B\pmod 2 .
\]
Indeed the sum of the two products on the right is \(D\cdot B\) by the projection formula. This includes a repeated curve. Thus the differences generate an integral lattice for the product \((u,v)=-u\cdot v/2\), with each generator of norm two. It is positive definite because it is orthogonal to the pullback of an ample class of \(Y\), and its rank is at most \(20-11=9\). All its norm-two vectors form a finite simply laced root system. Integrality makes reflection in such a vector preserve the lattice.

The eight coherently labelled differences at either endpoint generate an \(E_8\) root system with 240 roots. In rank at most nine, each irreducible component of type \(A\) has at most 90 roots and each of type \(D\) at most 144. The finite ADE list therefore forces both endpoint systems to be the same complete \(E_8\) component. Each tuple of eight differences is an integral basis of its root lattice. In particular their cross-pairing matrix in this divided form has determinant \(\pm1\), by unimodularity of \(E_8\). [Finite root systems and the 240 roots of \(E_8\), MIT lecture notes, §§23–24](https://ocw.mit.edu/courses/18-755-lie-groups-and-lie-algebras-ii-spring-2024/mit18_755_s24_lec_full.pdf#page=125)

Consequently the ordinary \(8\times8\) matrix \((D_i\cdot B_j)\) of the two tree configurations **must have odd determinant**. This is an exact test on divisor classes on \(Y\), independent of how the two sheets were labelled. The test permits trees sharing some curves. An odd determinant alone certifies neither endpoint incidence nor compactness.

## A nodal surface with a branching configuration

For a general plane Desargues configuration, its ten points are the ten double points of an irreducible sextic. Label the points by the pairs of a five-element set and the lines by its triples, with containment giving incidence. The ten strict transforms of the lines are smooth \((-2)\)-curves. Two lines meet once on the blown-up surface precisely when their complementary pairs are disjoint, giving the Petersen graph. Its vertices \(12,34,35,45\) form a \(D_4\) with centre \(12\). [Dolgachev, *Salem Numbers and Enriques Surfaces*, §5.3](https://sites.lsa.umich.edu/idolga/wp-content/uploads/sites/1334/2024/08/salem.pdf#page=12)

The four curves do occur together on the boundary of the full nef cone. If \(A\) is ample, add positive multiples of the four curves to kill their intersections with the result. The coefficients solve the \(D_4\) Cartan system with positive right-hand side \((A\cdot D_i)_i\). Its inverse is positive, as follows from \((2I-T)^{-1}=\tfrac12\sum_{k\ge0}(T/2)^k\) for the adjacency matrix \(T\) of this connected positive definite diagram. The resulting class is timelike by orthogonal projection off the negative definite tree, is orthogonal to the four curves, and intersects every other irreducible curve positively. Thus this surface supplies a genuine branching face. Within these ten lines alone, removing two vertices from the cubic Petersen graph leaves at least nine of its fifteen edges, while \(E_8\) has seven. Further \((-2)\)-curves would be needed for the required endpoint.
