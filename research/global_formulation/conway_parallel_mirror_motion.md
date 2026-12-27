# Moving the parallel mirrors of the one-cusped nine-polytope

Removing **one** wall of the Conway nine-face gives a reflection group
with a deformation in which its former parallel cusp walls meet at
\(\pi/m\), for every integer \(m\ge4\). The nine other mirrors stay
fixed. All these eleven-wall Coxeter chambers have infinite volume.
There is also a twelve-wall deformation that closes the cusp while
keeping 62 of the 63 original meeting angles. These are two sides
of the same calculation. The analogy is with Kerckhoff and Storm's
deformation after removing mirrors from the ideal hyperbolic 24-cell.
[Kerckhoff and Storm](https://arxiv.org/abs/0805.4537) · [Original wall indices and Gram matrix](../../results/conway_nine_a14_a2_20261225.json)

## An exact deformation of the two cusp mirrors

Delete original wall 3. Keep walls \(8,6,0,9,2,11,7,4,10\), in that
order. Their normals \(\alpha_j\), indexed here by \(1\le j\le9\),
have squared norm two and form \(A_9\). Let \(z\) be the future unit
timelike vector perpendicular to them and let \(\omega_j\) be the dual
basis of their Euclidean span. With the original outward orientations,
the two moving normals are
\[
  n_5=-\sqrt q\,\omega_1+h z,\qquad
  n_1=-\sqrt q\,\omega_9+h z,\qquad
  h=\sqrt{9q/10-2}.
\]
The inverse \(A_9\) Cartan matrix has entries
\((\omega_i,\omega_j)=\min(i,j)(10-\max(i,j))/10\). Thus both normals
have squared norm two, and their mutual product is \(2-4q/5\).
They are perpendicular to eight old walls apiece. Each pairs with
its remaining old wall by \(-\sqrt q\), giving disjoint mirrors for
\(q>4\). At \(q=5\) the two moving walls are parallel.

Set \(c=\cos(\pi/m)\) and \(q=5(1+c)/2\). For \(m\ge4\), we have
\(4<q<5\) and \((n_1,n_5)=-2c\), so these walls meet at \(\pi/m\).
The choices converge to the original cusp configuration as \(m\)
grows. The continuous motion preserves the original finite reflection
relations of the eleven-wall subgroup. At these parameter values all
meeting angles are Coxeter. The vertex \(z\) lies on the nine fixed
walls and is strict at the two moving walls. A small displacement
into the \(A_9\) chamber gives a strict interior point. Projection
from there onto either a single mirror or an elliptic pair gives an
actual facet or ridge because the off-diagonal products are nonpositive.

The exact linearization at the source gives zero infinitesimal degrees
of freedom modulo ambient isometries for all twelve walls, and two
after deleting wall 3. The two surviving degrees of freedom integrate:
the coefficients of \(\omega_1\) and \(\omega_9\) can be varied
independently, keeping each moving normal of squared norm two. The
equal-coefficient family above is the symmetric choice.

Let \(\rho=\sum_{j=1}^9\omega_j\). The ideal point
\(x=z-\rho/\|\rho\|\) is strict at all nine \(A_9\) walls. Since
\(\rho^2=165/2\) and \((\omega_1,\rho)=(\omega_9,\rho)=9/2\),
the two remaining tests both reduce to
\[
 h^2-\frac{q(\omega_1,\rho)^2}{\|\rho\|^2}
       =\frac{36q}{55}-2>0 .
\]
There is an open patch of ideal directions. Thus turning the original
parallel pair into a Coxeter ridge leaves an infinite-volume chamber.
[Exact source Gram, motion and tangent-space calculation](../../results/conway_parallel_mirror_motion_20261225.json)

## The face inserted by filling the cusp

The original cusp has Euclidean link \(\Delta^7\times I\). Its two
affine components are \(\widetilde E_7\) and \(\widetilde A_1\).
Lee, Marquis and Riolo fill the analogous \(\Delta^2\times I\) link in
their four-dimensional construction by inserting a triangular ridge.
The same incidence change here would insert a seven-dimensional simplex
as the intersection of the former parallel walls. This is impossible
in a compact hyperbolic Coxeter polytope, even allowing all its angles
to change. A missing face of any face lifts to a Lannér diagram of at
least the same order in the ambient diagram. The eight facets of a
seven-simplex form a missing face, whereas a Lannér diagram has at
most five nodes.
[Lee–Marquis–Riolo, Remark 2.14](https://arxiv.org/pdf/1910.11649#page=16) · [Felikson–Tumarkin, Corollary 3.1](https://arxiv.org/pdf/math/0510238#page=12)

On the eleven-wall sequence the restriction is stronger. Suppose that
we add walls to obtain a compact Coxeter polytope, retaining these
eleven as facets. Its ridge \(F\) cut out by \(n_1,n_5\) is itself a
compact Coxeter seven-polytope, by the face theorem applied to
\(I_2(m)\), \(m\ge4\). The seven inner nodes of the fixed \(A_9\)
chain are perpendicular to both retainers. They cut facets of \(F\)
and give an induced \(A_7\) there, since their normals are already
tangent to the supporting seven-space. The two end nodes of \(A_9\)
are each ultraparallel to one retainer and miss \(F\).
[Borcherds’ face theorem and Allcock’s angle rule, Propositions 1.10–1.11](https://arxiv.org/html/math/0510238#S1)

Any compact Coxeter seven-polytope has at least eleven facets. With
exactly eleven it is Bugaenko’s \(P_7\). In the published diagram the
simple bonds form a tree with arms of lengths \(3,3,1\), together with
isolated nodes. Its only seven-node simple path, in the CoxIter numbering,
is \(10,2,3,4,5,6,11\). Its ends are joined by a dotted edge. Thus
\(P_7\) has no induced \(A_7\), and \(F\) must have at least twelve
facets. Only seven can come from the retained walls, so **at least five
new facets must meet the ridge**, giving at least sixteen facets in the
completed chamber. The count applies to every integer \(m\ge4\) on
the sequence, with arbitrary angles and distances for the added walls.
[Small facet classifications](https://arxiv.org/pdf/2201.03437#page=39) · [Tumarkin, Lemma 4.2](https://arxiv.org/pdf/math/0406226#page=14) · [Felikson–Tumarkin, Theorem 3 and Figure 7](https://arxiv.org/pdf/math/0510238#page=26) · [Indexed diagram](https://github.com/rgugliel/CoxIter/blob/b800be48d8240fbabd2d1c9542e61054584ad7fe/graphs/cocompact/7-Bugaenko.coxiter)

The other seven-dimensional Bugaenko example is the double of
\(P_7\) across a facet. It also lacks an \(A_7\) vertex. Off the
doubling wall, a vertex has its original link. On the wall, its
spherical link consists of two congruent original vertex chambers.
If this link were of type \(A_7\), the original vertex group would
therefore have order \(2\lvert W(A_7)\rvert=80{,}640\), by spherical
volume. It would be irreducible because its reflection representation
contains the irreducible \(W(A_7)\). The irreducible finite groups of
rank seven have orders \(40{,}320\), \(645{,}120\), \(322{,}560\),
and \(2{,}903{,}040\) for types \(A_7,B_7,D_7,E_7\), respectively.
Consequently neither of the two published Bugaenko examples gives
the ridge needed for this filling.
[Felikson–Tumarkin, §8.1, identifying the double](https://arxiv.org/pdf/0906.4111#page=27)

One can try to build a new ridge from \(P_7\) itself. The nodes
\(10,2,3,4,5,6,8\) give an \(E_7\) vertex, as do their left–right
images. An \(A_7\) root subsystem has index 72 in the sense of Weyl
group orders. Take the 72 copies of \(P_7\) at this vertex whose
tangent chambers tile a fundamental \(A_7\) cone. Some two copies
are internally adjacent across a facet of type 2. Otherwise each
type-2 mirror of each tile would lie on the cone boundary, so
\(w s_2 w^{-1}\in W(A_7)\) for every left coset representative
\(w\) of \(W(A_7)\) in \(W(E_7)\). Conjugating by \(W(A_7)\) puts
every \(W(E_7)\)-conjugate of \(s_2\) in \(W(A_7)\), impossible
since the reflections in the connected simply laced \(E_7\) diagram
are conjugate and generate \(W(E_7)\). At this adjacency consider
the ridge of types 2 and 1, whose original angle is \(\pi/5\).
At an interior point of that ridge, the chambers containing the point
are indexed by a translate of \(\langle s_2,s_1\rangle\). Among
the chambers in the vertex star only the two just glued can occur:
\(W(E_7)\cap\langle s_2,s_1\rangle=\langle s_2\rangle\), by the
standard parabolic intersection formula. The 72 copies therefore
expose a boundary angle \(2\pi/5\). This rules out the direct star
construction. Additional chambers away from the vertex could change
this boundary angle and remain untested.
[Published diagram](https://arxiv.org/html/math/0510238v2/p7.png) · [Indexed diagram](https://github.com/rgugliel/CoxIter/blob/b800be48d8240fbabd2d1c9542e61054584ad7fe/graphs/cocompact/7-Bugaenko.coxiter)

## An asymmetric opening with a label five

The two cusp mirrors can instead meet at \(\pi/3\) while one old
ultraparallel pair meets at \(\pi/5\). Replace the two copies of
\(\sqrt q\) in \(n_5,n_1\) by \(a=2\cos(\pi/5)\) and \(b\),
respectively, using time coefficients \(h(t)=\sqrt{9t^2/10-2}\).
Put \(A=a^2\). Take \(b=x/a\), where \(x\) is the unique positive
root of
\[
        (4A-9)x^2-Ax+15A-9A^2=0 .
\]
This is the squared equation \(h(a)h(b)=1+ab/10\). At \(b=2\)
the left side is below one, since \(5/2<A<8/3\). At infinity the
left side grows faster than the right since \(A>9/4\). The equation
therefore has a solution \(b>2\), and the signs of the leading and
constant terms of the quadratic give uniqueness. All eleven mirrors
have Coxeter contacts. Removing the sole dotted edge \(n_1,\alpha_9\)
leaves the path \(n_1,n_5,\alpha_1,\ldots,\alpha_9\), with a label
five between \(n_5,\alpha_1\) and all other path bonds simple. No
irreducible affine diagram contains this label or a dotted edge, and
the remaining subdiagrams are disjoint unions of finite paths.

This chamber still has an open patch at infinity. For the ideal
direction \(z-\omega_5/\|\omega_5\|\), both moving walls give strict
inequalities: \((\omega_i,\omega_5)^2/\|\omega_5\|^2=1/10\) for
\(i=1,9\), and \(h(t)^2/t^2>1/10\) for \(t=a,b\). Replacing
\(\omega_5\) by \(\omega_5+\varepsilon\rho\) and normalizing gives
strict inequalities at all eleven walls for small \(\varepsilon>0\).
The \(\pi/5\) ridge is itself Coxeter in any compact completion and
contains the induced \(A_7\) on \(\alpha_3,\ldots,\alpha_9\). Hence
the two seven-dimensional Bugaenko polytopes also fail to supply the
ridge of this affine-free asymmetric opening.

## Restoring the central wall

Restore wall 3 perpendicular to both moving walls and to eight of the
nine \(A_9\) mirrors. Its only possible \(A_9\) contact is with the
central node, old wall 2. Its norm-two normal has the form
\[
     -\sqrt k\,\omega_5+\sqrt{5k/2-2}\,z .
\]
Its product with \(n_5\) vanishes exactly when
\[
   k=\frac{9q-20}{10q-25}.
\]
At \(q=5\) this gives \(k=1\) and restores the original twelve-wall
Gram. On the eleven-wall discrete sequence it gives
\(k=(9c+1)/(10c)>1\), so the angle between walls 2 and 3 is
strictly between \(\pi/4\) and \(\pi/3\). On the other side \(q>5\),
one has \(9/10<k<1\). Here the full polytope is compact with 26 finite
vertices, and the angle at walls 2 and 3 is strictly above \(\pi/3\).
For example \(q=15/2\) gives \(k=19/20\).
[Compact interval and vertex proof](conway_one_angle_motion.md) · [Verified compact specimen](../../results/conway_single_angle_mirror_motion_20261225.json)

On this compact interval the reflections in walls 3, 2 and 9 already
generate a nondiscrete subgroup. Their connected rank-three Gram block
is positive definite (diagonal two, consecutive bonds
\(-\sqrt{k},-1\)). A discrete stabilizer here would be a finite
irreducible real reflection group of rank three, hence \(A_3,B_3\), or
\(H_3\). Its rotations have orders at most five. But
\(\pi/3<\theta_{23}<2\pi/5\), an interval containing no multiple of
\(\pi\) with reduced denominator at most five. This also excludes
parameters where the exceptional angle is a rational multiple of
\(\pi\) on this compact interval.
[Finite reflection groups in dimension three](https://sites.math.rutgers.edu/~goodman/pub/monthly.pdf#page=8)

A more general restriction applies to a proposed cap on the
eleven-wall discrete sequence. Suppose its norm-two normal pairs
with the nine \(A_9\) normals in rational nonpositive numbers
\(-b_j\). This includes a cap meeting all nine only at right or
\(\pi/3\) angles. Set \(\lambda=\sum b_j\omega_j\). Its normal
has spatial part \(-\lambda\) and time coefficient \(s\), with
\(s^2=\|\lambda\|^2-2\). Perpendicularity to \(n_5\) would give
\[
   \frac{q}{9q/10-2}
      =\frac{\|\lambda\|^2-2}{(\lambda,\omega_1)^2}.
\]
The right side is rational and its denominator is positive since all
entries of the inverse Cartan matrix are positive and the cap is
spacelike. This would make \(q\) rational. But \(\cos(\pi/m)\) is
irrational for integer \(m\ge4\), since \(2\cos(\pi/m)\) is an
algebraic integer strictly between one and two. Thus no such cap
is perpendicular to even one of the moving mirrors. The same proof
uses \(\omega_9\) at the opposite end.

## Additional mirrors after two deletions

Deleting walls 1 and 3 instead leaves a ten-wall family. One may move
the remaining cusp wall to meet the end of the fixed \(A_9\) chain at
\(\pi/5\). Five explicit additional Coxeter mirrors then give finite
endpoints on all nine edges leaving the \(A_9\) vertex. Testing all
15 wall inequalities still gives an open set at infinity.
[Exact 15-wall construction, finite neighbours and ideal direction](../../results/conway_nine_moving_caps_20261225.json)

There are 16 choices of two deletions with one wall from each affine
cusp component. On the nonsingular ten-wall families through these
choices, at most three new mirrors can be mutually compatible if
each meets all ten retained walls at \(\pi/2\) or \(\pi/3\). The
check allows arbitrary Coxeter angles and ultraparallel distances
between the new mirrors. Four would be necessary for a compact
completion. Thus such a completion must introduce at least one
ultraparallel pair or an angle \(\pi/m\), \(m\ge4\), between a new
and a retained wall.
[Cap equations and coverage](conway_nine_polar_caps.md) · [Exact compatibility counts](../../results/conway_nine_oblique_caps_20261225.json)

A further test allows five possible contacts between each new normal
and an old wall. In norm-two normalization their magnitudes are
\(0,1,x,1+x,2x\), with \(x=2\cos(\pi/m)\) for \(m=4,5,6\).
For each choice of the two deleted walls it tests four old bond
parameters in each field and a fifth in the golden field. Of the 208
labeled cases, 24 have the wrong inertia, 46 have fewer than four
candidate mirrors, and 120 leave a common escape even before enforcing
mutual compatibility. In the last 18 no mutually compatible subset
covers the escape directions. The conclusion is confined to the
specified parameters and contact sets.
[Per-case results](../../results/conway_heavy_cap_cover_20261225.json)

Allowing the old free weight to vary across its admissible range
also permits an exact polynomial test. For each new wall, at most four
old contacts are nonzero. Their magnitudes are chosen from \(1,3\),
from \(\sqrt2,2\sqrt2\), or from \(\sqrt3,2\sqrt3\), using a single
scale on that wall. The calculation treats 12,907 possible parameter
values counted across the eight inequivalent deletions; none gives a
compact completion with these contacts.
[Variable-weight results and per-parameter records](../../results/conway_variable_heavy_cap_cover_20261225.json)
