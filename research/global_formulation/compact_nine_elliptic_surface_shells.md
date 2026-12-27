# Divisor mirrors from a rational elliptic surface

Take a rational elliptic surface with section \(O\) and irreducible fibers, for example the blow-up of the nine base points of a general plane cubic pencil. Let \(F\) be the fiber class. Then \(F^2=0,\ O^2=-1,\ O\cdot F=1\), and the orthogonal frame lattice is \(E_8(-1)\). Its sections are indexed by the Mordell–Weil lattice \(E_8\) and have classes \(S_x=O+x+\|x\|^2F/2\). Here norms and inner products on \(E_8\) are Euclidean. This follows from the Mordell–Weil identification, the intersection with \(F\), and the square \(-1\) of a section. [Oguiso–Shioda, Theorem 3.1](https://www.researchgate.net/publication/240320684_The_Mordell-Weil_lattice_of_a_rational_elliptic_surface) · [Oguiso–Shioda, existence and frame lattice](https://projecteuclid.org/journals/proceedings-of-the-japan-academy-series-a-mathematical-sciences/volume-68/issue-9/Existence-of-a-rational-elliptic-surface-with-a-given-Mordell/10.3792/pjaa.68.251.pdf)

Write \(B=O+F/2\). A positive class in the chart \(X\cdot F=1\) is
\[
 X(z,t)=B+z+(\|z\|^2+t^2)F/2,\qquad t>0.
\]
For a center \(x\) and radius \(r>0\) take \(D_x(r)=B+x+(\|x\|^2-r^2)F/2\). Its square is \(-r^2\). The halfspace \(X\cdot D_x(r)\ge0\) is the exterior of the hemisphere with center \(x\) and radius \(r\), since \(2X\cdot D_x(r)=\|z-x\|^2+t^2-r^2\). These formulas also define numerical rational or real divisor classes at centers outside the Mordell–Weil group. A negative-degree class \(-D_0(R)\) imposes the inside of the radius-\(R\) hemisphere and removes the isotropic fiber ray. The resulting intersection uses chosen orientations and need not be a nef cone.

## A nonintegral reflection in a mixed Coxeter chamber

Set \(\phi=(1+\sqrt5)/2\) and take the roof \(-D_0(\phi)\). Each section of height two meets it at angle \(\pi/3\) because \((\phi^2-1)/(2\phi)=1/2\). Let \(y=2e_1\) in the usual coordinate model of \(E_8\). The integral class \(D_y(\sqrt5)=S_y-2F\) has square \(-5\) and meets the roof at \(\pi/3\) as well. Its reflection sends \(F\) to \(F+2D_y(\sqrt5)/5\), which has nonintegral intersection \(2/5\) with \(F\). This reflection escapes the integral Picard isometry group. The root sections perpendicular to \(y\) in Euclidean \(E_8\) meet this new mirror at right angles.

Use the seven simple vertical mirrors \(z\cdot\alpha=0\) of \(D_7\) acting on coordinates 2 through 8, with inward directions \(e_2-e_3,\ldots,e_7-e_8,e_7+e_8\). These seven walls together with the roof and shifted wall define a finite vertex with diagram \(D_7+A_2\). Its coordinates have \(z=(\phi/4)e_1\) and \(t^2=\phi^2-\|z\|^2\). The true section \(S_{e_2+e_3}\) can also be included: it meets one vertical side at \(\pi/4\), the others perpendicularly, the roof at \(\pi/3\), and the shifted wall perpendicularly. The point \(t=3/2,\ z=0\) is strict at the three hemispheres and can be perturbed into the vertical chamber. These ten halfspaces give actual facets since they have a strict interior and pairwise nonpositive outward Gram products. The ideal point \(z=-e_1\) remains.

## Deciding all selections from two section shells

Take the following hemispheres together with the 240 oriented vertical root mirrors through zero.

| Class and orientation | Centers | Radius | Number |
|---|---|---:|---:|
| Interior roof | \(0\) | \(\phi\) | 1 |
| Exterior zero section | \(0\) | 1 | 1 |
| Exterior sections | \(x\in E_8,\ \|x\|^2=2\) | 1 | 240 |
| Exterior rational center class | \(h=v/2,\ v\in E_8,\ \|v\|^2=4\) | 1 | 2,160 |
| Exterior real center class | Same \(h\) | \(\phi\) | 2,160 |
| Exterior shifted sections | \(y\in E_8,\ \|y\|^2=4\) | \(\sqrt5\) | 2,160 |

These radii are determined by angular identities. At \(\|h\|=1\), both 1 and \(\phi\) give a contact of order five with the roof. At \(\|y\|=2\), radius \(\sqrt5\) gives a contact of order three with the roof and order two with every perpendicular height-two section. Thus the family includes options that cut the fiber, the origin, or the holes left by the height-two sections. There are 6,962 oriented candidate walls.

For two exterior hemispheres the required nonnegative cosine or distance value is
\[
 c=\frac{\|x-x'\|^2-r^2-s^2}{2rs}.
\]
For a vertical inward direction \(\alpha\) it is \(\alpha\cdot x/(\sqrt2\,r)\). The check tests the allowed orders \(2,3,4,5,6,10\) whenever the fourfold squared cosine lies in \(\mathbb Q(\sqrt5)\). The list follows from the degree of \(\mathbb Q(\cos(2\pi/m))\), excluding the quadratic fields at orders 8 and 12. Separation is checked by \(c>1\). Parallel pairs may safely be admitted in the necessary contact screen.

Every selection giving a Coxeter chamber has an ideal point or a parabolic subdiagram, as follows.

* Without the roof, \(F\) satisfies every wall.
* A radius-\(\phi\) exterior hole wall is incompatible with every other exterior hemisphere. Any compatible vertical is perpendicular to its center \(h\), so \(-h\) is an ideal point inside the roof and outside that hemisphere.
* For \(k>0\) selected radius-\(\sqrt5\) walls, the center vectors \(y_j\) satisfy \(y_i\cdot y_j=-1\) for \(i\ne j\). Their mirrors are mutually perpendicular. If \(k\ge4\), four together with the roof give an affine \(\widetilde D_4\) diagram. For \(k=1,2,3\) put \(s=\sum y_j\), whose square is \(k(5-k)\), and \(z=-\phi s/\|s\|\). The roof contains \(z\) on its ideal boundary. Since \(s\cdot y_i=5-k>0\), this \(z\) is outside every shifted hemisphere. Every compatible root section or vertical wall has center or direction perpendicular to every \(y_i\). The central section and large hole walls are incompatible. Every compatible unit hole center \(h\) satisfies \(h\cdot s=-k/2\), so \(\|z-h\|^2-1=\phi^2-\phi\sqrt{k/(5-k)}>0\). This checks every possible wall.
* With no shifted or large hole wall, omitting the central section leaves \(z=0\). Including the central section precludes the unit hole walls. The point \(z=e_1\) is at distance at least one from every root center since its first coordinate is at most one. Every translate of \(e_1\) by the finite \(E_8\) Weyl group has the same property. Any feasible collection of vertical root halfspaces has an interior Euclidean Weyl chamber, so some such translate satisfies them all. Its norm one puts it inside the roof.

[Exact shell and contact checker](../../scripts/check_compact_nine_elliptic_surface_shells.py) · [Complete contact tables and finite vertex](../../results/compact_nine_elliptic_surface_shells_20261226.json)

### All fiber translates of the vertical walls

Allow every real degree-zero translate \(-\alpha-kF\), giving the halfspace \(\alpha\cdot z\ge k\). In a hypothetical compact chamber with the roof, a vertical facet that meets it has \(0\le k<\sqrt2\,\phi\) and \(k=\sqrt2\,\phi\cos(\pi/m)\). A disjoint vertical with \(k\le-\sqrt2\,\phi\) is redundant on the roof halfspace, and a vertical with \(k\ge\sqrt2\,\phi\) leaves no strict common interior. A negative \(k\) in the meeting range gives a positive outward Gram entry.

For \(k>0\), \(k\ge\phi/\sqrt2>1\). The central center and every hole center have \(\alpha\cdot x\le1\) by integrality of \(\alpha\cdot(2h)\) and Cauchy–Schwarz, and are therefore incompatible. A section or shifted section must satisfy \(\alpha\cdot x=2\), again by integrality and Cauchy–Schwarz. Its normalized cosine is then
\[
  \frac{\sqrt2-\phi\cos(\pi/m)}r,\qquad r=1\ \text{or}\ \sqrt5 .
\]
At \(r=1\) the only possible values are \(0,1/2\); at \(r=\sqrt5\) only zero is possible. The zero equation would require \(\cos(\pi/m)=\sqrt2/\phi\), strictly between \(\cos(\pi/6)\) and \(7/8<\cos(\pi/7)\). The half equation would require \((\sqrt2-1/2)/\phi\), strictly between \(\cos(\pi/3)\) and \(\cos(\pi/4)\). For the order-seven bound, \(1-(22/7)^2/98>7/8\). Thus a positive-offset vertical is incompatible with every available exterior hemisphere. The roof and verticals alone retain the ideal point directly below any interior point. This proves the same scoped obstruction for all real vertical offsets.

Further search variables include distinct exterior radii or higher-height sections satisfying \(\alpha\cdot x\ge k\) at a shifted wall. For a prescribed order at a roof and another at a vertical or section wall, the two displayed cosine equations constrain the center and its radius before any compactness test. The shell decision uses the \(E_8\) surface lattice and its specified orientable hemispheres. The Hodge index theorem by itself does not make these restrictions universal for nine-dimensional Coxeter chambers.

## Simultaneous mirrors over a compact triangular face

In the real divisor space reverse the intersection sign and split the ten-dimensional space as a Lorentz three-plane and the Euclidean span of the seven \(D_7\) normals. Choose three unit normals \(n_i\) in the first plane for a compact triangle of orders \(3,3,4\). Their Gram matrix \(B\) has off-diagonal entries \(-1/2,-1/2,-1/\sqrt2\). Set \(K=-B^{-1}\). For nonzero \(p\ge0\) and a nonzero dominant \(D_7\) weight \(h\), choose \(A>0\) and define
\[
 N=-\sqrt A\sum_i(p^\top B^{-1})_i n_i+\sqrt S\,h,\qquad
 S=(1+A\,p^\top Kp)/\|h\|^2.
\]
This gives an actual unit spacelike normal. Its pairings with the three triangle walls are \(-\sqrt A\,p_i\). If \(\delta_j h\) runs over consecutive differences and the final sum defining the \(D_7\) chamber, the vertical pairings are \(-\sqrt{S/2}\,\delta_j h\). A timelike point in the interior of the triangle pairs strictly negatively with \(N\). A sufficiently small perturbation into the \(D_7\) chamber remains strict for any finite family of these mirrors.

There are twenty-one initial ideal directions, pairing a triangle vertex with a generating ray of the \(D_7\) chamber. For \(q\) a coordinate vector in the triangle basis and \(u\) one such generating ray, the corresponding future null vector is
\[
 x(q,u)=-\sum_i(q^\top B^{-1})_i n_i/\sqrt{q^\top Kq}+u/\|u\|.
\]
The new wall excludes this ray exactly when
\[
 S(h\cdot u)^2(q^\top Kq)>A(p^\top Kq)^2\|u\|^2 .
\]
The two quantities compared before squaring are nonnegative. For two new normals, the Gram entry is
\[
 -(p^\top Kp')\sqrt{AA'}+(h\cdot h')\sqrt{SS'} .
\]
Its sign and its comparison with a prescribed cosine or with \(-1\) follow by two squared comparisons in \(\mathbb Q(\sqrt2)\), taking account of the sign before each squaring. This makes it possible to check whether mirrors aimed at different unfinished directions can belong to the same chamber. A surviving ideal direction rules out compactness for the selection tested. Covering the twenty-one directions would still require testing the intervening ideal points or certifying a closed cycle of actual finite vertices. [Cap construction and exact compatibility checks](../../scripts/check_compact_nine_divisor_cap_cover.py)

The finite recipe produced 6,424 individually frame-compatible caps.
Sixteen mutually compatible caps exclude all 21 distinguished rays.
Together with the ten frame walls they have 33 finite vertices and
binary boundary rank 33. The intervening ideal ray
\(x((1,1,1),(7,6,5,4,3,2,0))\) satisfies these 26 halfspaces.
[Selected cap data](../../results/compact_nine_divisor_cap_cover_20261226.json) · [Finite vertices and null direction](../../results/compact_nine_divisor_vertex_cycle_20261226.json)

There is also a common ideal direction for **all 6,424 caps**. In the
same coordinates it is \(x(q,u)\) with
\[
 q=(33568,78975,79167),\qquad
 u=(297957,297190,207190,192190,162190,162190,17810).
\]
The nonnegative vector \(q\) and dominant \(u\) place this null ray in
the base chamber. Exact comparisons in \(\mathbb Q(\sqrt2)\) verify
\(S(h\cdot u)^2(q^\top Kq)\leq A(p^\top Kq)^2\|u\|^2\) for each cap.
Thus every selection of these oriented halfspaces retains this ray.
For fixed \(p,h\), \(A/S=A\|h\|^2/(1+A p^\top Kp)\) is increasing
in \(A\), so the 532 smallest admissible scales suffice for a search
for such a direction. The final check tested all 6,424 scales
individually. [Complete-library certificate](../../results/compact_nine_divisor_library_20261226.json) · [Exact checker](../../scripts/check_compact_nine_divisor_library.py)

The same 19 triangle directions and 28 transverse directions fail for **every positive real scale** compatible with the ten frame walls, allowing every finite Coxeter order. Their common ideal direction is
\[
 q=(319183,340409,340409),\qquad
 u=(1000001,821471,396548,396548,396548,396548,0).
\]
For a fixed pair \((p,h)\), the nonzero squared wall products are increasing affine functions \(A p_i^2\) and \((1+A p^\top Kp)(\delta_j h)^2/(2\|h\|^2)\). Starting at \(A=0\), whenever such a function falls below the next permitted squared cosine, advance to the scale at which it reaches a certified lower bound for that cosine. This discards only impossible scales. The computation encloses the squared cosines for orders 3 through 16 and allows the entire interval from the lower endpoint for order 16 to infinity. This includes arbitrarily large finite orders and all ultraparallel contacts. There are at most 25 updates on any direction pair. By monotonicity of \(A/S\), verifying the null-ray inequality at the resulting lower scale covers every admissible larger scale. Exact comparisons give strict slack for all 532 pairs. Thus a compact extension of this ten-wall frame must use a wall that cuts this ray and whose direction pair is outside the Cartesian product of the two lists. [All 532 scale bounds and common ray](../../results/compact_nine_divisor_scale_continuum_20261226.json) · [Continuum checker](../../scripts/check_compact_nine_divisor_scale_continuum.py)

A second construction fits new normals directly to pairs of open
edges of the 26-wall chamber. Forty-four of these new normals can be
added simultaneously. The resulting 70-wall chamber has 122 finite
vertices, 189 edges with two finite endpoints and 720 with one finite
endpoint. It closes 89 formerly open edges, including all 88 prescribed
by the selected fitted pairs. The 720 one-ended edges give a direct
obstruction to compactness of this chamber.
[Paired mirror construction](../../results/compact_nine_divisor_exposed_edges_20261226.json) · [Simultaneous chamber and full edge incidence](../../results/compact_nine_simultaneous_divisor_chamber_20261226.json)

## Two additional divisor mirrors close a quadrilateral

Retain the ten-wall \(D_7+A_2\) example above. Add an exterior hemisphere \(J\) centered at \(-e_1/3\) with radius \(2/3\). Add a second exterior hemisphere \(A\) centered at \(-q e_1\) of radius \(r\), with
\[
 r=(3\phi^2-1-2q)/(3\phi),\qquad q^2-r^2=(2q+1)/3,\qquad 1.40<q<1.41.
\]
The difference of the two sides of the middle equation is strictly increasing on this interval and changes sign. The definitions give right angles between \(J\) and both \(A\) and the shifted wall \(Y=D_{2e_1}(\sqrt5)\). The roof \(R=-D_0(\phi)\) meets \(A\) at \(\pi/3\). The original true section meets \(J\) at \(\pi/3\) and is ultraparallel to \(A\).

On the \(D_7\) fixed plane the roof bounds the possible ideal points to the interval \([-\phi,\phi]e_1\). The three open intervals cut out by \(A,J,Y\) cover this entire closed interval. The resulting compact hyperbolic quadrilateral has angles \(\pi/3,\pi/2,\pi/2,\pi/3\). In the full chamber the ideal vector at \(z=6e_2/5\) still satisfies every hemisphere strictly, and nearby ideal points can be chosen in the open vertical chamber.

The ideal point \(z=e_2\) has a stronger property. Write \(\alpha_1=e_3-e_4,\ldots,\alpha_5=e_7-e_8,\ \alpha_6=e_7+e_8\) for the \(D_6\) simples and \(V_i=-\alpha_i\) for their numerical divisor normals. Halfspaces in this convention have \(X\cdot V_i\ge0\). There is an exact positive identity
\[
 X(e_2,0)=S_{e_2+e_3}-e_3
         =S_{e_2+e_3}+V_1+V_2+V_3+V_4+(V_5+V_6)/2 .
\]
It already satisfies every old halfspace. Any new Coxeter-compatible wall \(N\) has nonnegative divisor intersection product with each of these seven normals, hence \(X(e_2,0)\cdot N\ge0\) too. Every compact completion must therefore exchange one of the seven specific walls. This gives the reason for exchanging the section in the prism construction.
[Quadrilateral coordinates and ideal-point check](../../results/compact_nine_divisor_quadrilateral_20261226.json) · [Checker](../../scripts/check_compact_nine_divisor_quadrilateral.py)

## Fitting mirrors to the unfinished divisor edges

Of 13,161 scale and direction choices, 6,424 mirrors pass the exact contact test against the ten original walls. Sixteen mutually compatible mirrors cover all 21 corner directions simultaneously. The resulting 26-wall chamber has 33 finite vertices. Their edge-boundary vectors have rank 33 over \(\mathbb F_2\). In the coordinates above, \(q=(1,1,1)\) and \(u=(7,6,5,4,3,2,0)\) give a future null point satisfying every wall and strict at all sixteen caps. [Cap choices](../../results/compact_nine_divisor_cap_cover_20261226.json) · [Exact spherical vertices, boundary test and ideal ray](../../results/compact_nine_divisor_vertex_cycle_20261226.json)

The 33 vertices have 189 edges with only one finite end. To find a new mirror, prescribe its scalar products on the union of two eight-wall edge supports sharing seven walls. A nondegenerate nine-row Gram matrix determines the projected normal; its one-dimensional orthogonal complement and the unit norm determine at most two choices. The search fitted 96 new real divisor mirrors. Seventy-four are individually compatible with all 26 original walls. Forty-four can be added **simultaneously**, giving a 70-wall Coxeter chamber in \(\mathbb H^9\) and closing 88 distinct previously open edges. Over the entire 122-mirror pool, including incompatible choices, an outer approximation contains 267 possible spherical nine-frames. Two rounds of edge-parity elimination remove 250 and then all 17 others. Thus no subset of these oriented halfspaces is a compact Coxeter chamber. [Paired divisor mirrors and full pool certificate](../../results/compact_nine_divisor_exposed_edges_20261226.json)

## A compact three-dimensional face from an exchange

Keep the roof \(R\), shifted wall \(Y\), and seven \(D_7\) verticals. On the \(D_7\) plane, use unit outward normals and take a third side \(T\) so \(R,Y,T\) bound the compact hyperbolic triangle with orders \(3,3,4\) on \(RY,RT,YT\). Its Gram matrix is \(G\). Given the actual divisors \(R,Y\), the products of \(T\) with them fix its projection to their span. Adding a multiple of their future unit perpendicular fixes its squared norm to one and gives the orientation containing the \(RY\) vertex. Thus \(T\) is an explicit real numerical divisor class on the same marked surface.

Write \(w\) for the vector in the Lorentzian span of the three sides with products \((-1/\sqrt2,0,0)\). The inverse Gram matrix gives \(w^2=-1/\sqrt2\) in the spacelike-positive convention. Put \(\beta=\sqrt{1+1/\sqrt2}\) and take the new unit wall \(U=w+\beta e_2\). Its product with the normalized vertical \(e_3-e_2\) is \(-\beta/\sqrt2=-\cos(\pi/8)\), and it is perpendicular to the six \(D_6\) verticals. It meets \(R,Y,T\) at orders \(4,2,2\).

In the perpendicular \(H^3\) of these six verticals, write points over the triangle as \(p\cosh d+e_2\sinh d\), where \(d\ge0\). The wall condition is \(\tanh d\le-\langle p,w\rangle/\beta\). This quantity is positive, and its maximum is achieved at a triangle vertex by geodesic convexity of hyperbolic cosine distance. All three vertex values are strictly less than one. Hence the whole \(H^3\) face is a compact triangular prism with six finite vertices. In the ambient \(H^9\), take \(p\) the unit-normalized sum of the three bottom vertices, and \(u=(8,7,6,5,4,3,2)/\sqrt{203}\) on coordinates \(2,\ldots,8\). The null ray \(p+u\) satisfies all eleven walls strictly.
The verified bounds at the three base vertices are below \(0.644,0.898,0.898\), respectively. The explicit ambient ideal witness has top-wall product below \(-0.221\). [Explicit prism normals and ideal witness](../../results/compact_nine_divisor_prism_20261226.json) · [Checker](../../scripts/check_compact_nine_divisor_prism.py)

Two numerical searches tried to extend this single-cap construction to larger faces. The first took bottom triangles of orders \(3,p,q\) with \(2\le p,q\le12\) and tested 1,800 choices of a single nonright top-to-side contact. Closing the adjacent \(D_5\) face with the top in direction \(e_2\) requires the maximum of the three vertex ratios to be strictly less than \(1/\sqrt2\). No tested candidate with compatible transverse contact passed. A second test allowed all seven \(D_7\) fundamental-weight directions and triangle/contact orders from \(\{2,3,4,5,6,7,8,9,10,12,14,16,18,20\}\). For each cap it selected every extreme transverse ray whose cosine to the top direction exceeds the largest vertex ratio. This suffices for compactness on the positive cone generated by those rays. Six cap designs passed its numerical contact and ratio screens, each giving only one such ray and hence a three-dimensional face. These are bounded numerical searches, with independent exact verification recorded above for the specified \((3,3,4)\) prism. [1,800 single-cap tests](../../results/compact_nine_single_vertex_prisms_20261226.json) · [Seven fundamental directions](../../results/compact_nine_divisor_weight_faces_20261226.json)
