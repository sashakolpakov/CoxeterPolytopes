# Looking for a compact nine-face in higher-dimensional Coxeter chambers

Conway's chamber in dimension 25, its 210-wall Borcherds face in
dimension 21, and Vinberg's 40-wall nonarithmetic chamber in dimension
18 all contain ordinary nine-faces. None contains a compact nine-face
whose intrinsic dihedral angles are all Coxeter angles. The
calculations test the final face directly, allowing
all intervening faces in a descending flag. These conclusions concern the
specified ambient chambers and give no unrestricted dimension bound.
[Borcherds, Example 5](https://math.berkeley.edu/~reb/papers/al/al.pdf) · [Vinberg, §8](https://sfb701.math.uni-bielefeld.de/preprints/sfb14047.pdf)

## All compact nine-faces of the Borcherds chamber

Every compact nine-face has a finite vertex. At such a vertex there are
21 independent active walls, with positive definite Gram matrix. Choosing
12 of them specifies a nine-face through the vertex. Taking every choice
at each representative of the 377 finite vertex orbits covers all compact
nine-faces. The same face can occur at many vertices.

For a 12-wall set \(S\), the associated face contains a given cusp exactly
when all 12 walls contain it. The source is finite-sided and has finite
volume, so the only ideal points in its closure are its ideal vertices.
A face through a finite vertex is therefore compact exactly when its
support is contained in none of the 1,095,990 cusp wall sets. The calculation
expands the 18 cusp representatives using the source symmetries. A second
implementation checks the same mask family separately at every finite
vertex representative.
[Complete source corner walk](../../results/fresh_h21_source_corner_walk_20261013.md) · [Compact incidences by vertex](../../results/borcherds_nine_cusp_incidence_20261225/result.json) · [Independent compactness replay](../../results/borcherds_nine_cusp_incidence_independent_20261225.json)

| Test | Number |
|---|---:|
| Vertex and support choices examined, \(377\binom{21}{12}\) | 110,811,610 |
| Choices whose nine-face is compact | 429,631 |
| Compact choices with a forbidden angle at the chosen vertex | 429,236 |
| Further compact choices with a forbidden angle elsewhere | 395 |
| Compact Coxeter nine-faces | 0 |

Let \(G\) be the integer Gram matrix and write \(D(T)=\det G_T\).
For each compact incidence the checker supplies two further walls \(i,j\).
The four determinants for \(S,Si,Sj,Sij\) are positive. They show that
\(Sij\) is elliptic by the two bordered positive-definiteness tests.
It defines an actual ridge of the nine-face. For instance, project a
strict timelike interior vector orthogonally to the complement of these
normals. The inverse of the elliptic Gram matrix is entrywise nonnegative,
so the projection remains strict at every other wall. It is timelike and
satisfies the marked equalities. The intrinsic ridge angle satisfies
\[
 4\cos^2\theta=4\left(1-\frac{D(Sij)D(S)}{D(Si)D(Sj)}\right).
\]
Every recorded value lies strictly between 0 and 4 and is rational
and nonintegral. If \(\theta/\pi\) were rational,
\(4\cos^2\theta=2+e^{2i\theta}+e^{-2i\theta}\) would be an algebraic
integer. A rational algebraic integer is an integer. This rules out
every recorded angle. An independent implementation recomputed all
429,631 witnesses directly from the original Lorentz coordinates by
integer determinants. For example, at vertex representative 16 with
support \(\{5,8,9,14,17,21,22,23,24,39,46,164\}\), walls 25 and 28 give
\(4\cos^2\theta=3/2\). Wall indices start at zero.
[Angle witnesses](../../results/borcherds_nine_angles_20261225/result.json) · [Independent determinant check](../../results/borcherds_nine_ridges_independent_20261225.json)

The irrational angle also rules out any finite dissection of that compact
face into hyperbolic Coxeter polytopes. At a generic point of the bad
ridge, a transverse two-plane cuts the pieces into sectors. Their angles
are rational multiples of \(\pi\) and have to sum to \(\theta\). This
argument only uses an actual dissection of the whole face. Arithmeticity
of a Coxeter face would require a separate argument. Quasi-arithmeticity
alone does descend under the hypotheses of Bogachev and Kolpakov.
[Face inheritance theorem](https://arxiv.org/abs/2002.11445)

The symmetry group has order 241,920. To identify repetitions among
the compact incidences, join supports in each finite vertex stabilizer
orbit and transport the retained twelve walls across every edge of the
face to the representative of the next vertex. The connectedness of the
vertex graph of a compact face shows these operations identify precisely
the incidences belonging to one face orbit. This leaves **11,636 compact
nine-face orbits** for geometric construction experiments.
[Orbit representatives and transport counts](../../results/borcherds_nine_face_orbits_20261225.json)

## Vinberg's nonarithmetic eighteen-dimensional chamber

Vinberg glues two arithmetic eighteen-dimensional chambers along an
isometric facet, called the seam. Its 40 resulting supporting mirrors
comprise 19 common mirrors, 17 from the first side only and 4 from the
second side only. An elliptic nine-wall support cannot contain exclusive
mirrors from opposite sides. Every nine-face therefore occurs once in
one of the following three rows. The scan tests cusp incidence or an
actual forbidden intrinsic angle, stopping at the first obstruction.

| Location of the supporting walls | Nine-faces | Ideal point found | Forbidden angle found |
|---|---:|---:|---:|
| All common | 92,376 | 61,488 | 30,888 |
| At least one exclusive to the first side | 2,021,966 | 1,789,828 | 232,138 |
| At least one exclusive to the second side | 352,673 | 307,683 | 44,990 |
| Total | 2,467,015 | 2,158,999 | 308,016 |

The total equals the published ninth face number in Guglielmetti's Table 6.
An angle rejection need not decide whether that face also has an ideal
point. The computations for the two sides retain aggregate counts and
their exact generating programs. The seam scan retains individual
case codes.
[Guglielmetti, Table 6](https://doi.org/10.1112/S1461157015000273) · [Seam calculation](../../results/vinberg_mixture_nine_faces_20261225.json) · [One-sided calculations](../../results/vinberg_mixture_nine_sides_20261225.json)

## Descendants and changes of metric

The two conclusions also apply to every valid finite sequence of convex
mirror doubles of either chamber. A compact Coxeter face of a double
would supply a compact Coxeter face of the same dimension in one half.
A face crossing the symmetry mirror is itself preserved by reflection,
and the cut is perpendicular to an invariant facet or bisects a dihedral
angle. Asymmetric gluings require their own test.
[Proof of descent through mirror doubling](compact_face_mirror_doubling.md)

For the Borcherds chamber we also tested gluing **two different compact
nine-faces**. If a whole facet is to be the interface, every irrational
ridge of each piece must lie in that facet. Otherwise a generic point of
the offending ridge keeps its dihedral angle in the union. Only 37 of
the 11,636 compact face orbits admit such a facet, one choice per orbit.
Every candidate interface has ten ridges, and the largest value of
\(4\cos^2\alpha\) along any of them is \(16/9<2\). Thus every angle
at which a piece meets its interface exceeds \(\pi/4\), and each
interface has at least one nonright angle. Under any identification,
the angle at that ridge in the union lies strictly between \(\pi/2\)
and \(\pi\). It can neither form a Coxeter ridge nor flatten into a
facet. The exact search checked all 703 unordered pairs with repetition.
This exhausts two whole compact pieces from this parent glued along an
entire facet, including identifications using symmetries of the facet.
[Two-piece constructions and exact seam angles](../../results/borcherds_nine_mixed_gluing_20261225.json)

An explicit example is a compact nine-dimensional prism with 11 facets
and 18 vertices. Its only irrational ridges meet wall 23; their values of
\(4\cos^2\theta\) are \(4/5\) and \(4/3\). The certificate gives its
full projected Gram matrix, every vertex, and both offending pairs.
[Prism coordinates and incidences](../../results/borcherds_nine_wall_changes_20261225/best_face.json) · [Source review of the Vinberg calculation](vinberg_nine_face_review.md)

## Can a Borcherds face carry a different compact Coxeter metric?

Even allowing every hyperplane and dihedral angle to change, none of
the 11,636 compact face orbits has the face lattice of a compact Coxeter
nine-polytope. There are 10,523 orbits with 11 facets, 438 with 12 and
523 with 13. The classifications for \(d+2,d+3,d+4\) facets exclude
all three possibilities in dimension nine.
[Classifications by facet count](https://www.sciencedirect.com/science/article/abs/pii/S0195669824000428) · [Tumarkin](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v14i1r69) · [Felikson and Tumarkin, §4](https://arxiv.org/pdf/math/0510238#page=17)

The remaining 152 compact face orbits have 14 to 16 facets and give
54 different face lattices. In 53 of them, some collection of at least
six facets has empty intersection while every proper subcollection meets.
Such a collection must give a Lannér diagram in a compact Coxeter
realization, and Lannér diagrams have at most five nodes.
[Orbit and face counts](../../results/borcherds_nine_face_types_20261225/result.json) · [Exact vertex incidences](../../results/borcherds_nine_face_types_20261225/types.json)

The last face lattice, type 19, has 14 facets and 108 vertices. Give its
facets the local indices in the incidence file. The two sets
\[
A=\{0,5,6,10,12\},\qquad B=\{1,2,4,9,11\}
\]
are the only minimal nonfaces on their union. One can read this directly
from the vertices. Neither five-set is contained in a vertex, and each
of the 25 sets obtained by deleting one element of \(A\) and one of
\(B\) from the union is contained in a vertex. In a compact Coxeter
realization the ten corresponding nodes would therefore give a
zero-lifting of the missing-face diagram \(\lfloor5,5\rfloor_1\).
Proposition 3.1 of Felikson and Tumarkin excludes it. A separate
labelling calculation checked 75 candidate assignments against spherical
vertex links and then returned infeasible.
[Felikson and Tumarkin, Proposition 3.1](https://arxiv.org/pdf/math/0510238#page=13) · [Labelling calculation](../../results/borcherds_nine_last_type_20261225.json)

The same proposition gives a constraint at arbitrary facet count. For
disjoint minimal nonfaces \(A,B\) with \(|A|\ge3\) and \(|B|\ge4\), their
union must contain a third minimal nonface. It necessarily meets both.
This incidence condition applies to every hypothetical compact
nine-polytope. More explicitly, let \(p_{ab}\) count ordered pairs of
disjoint minimal nonfaces of sizes \(a,b\). Let \(t_{abc}\) count the
ordered triples consisting of such a pair and a third minimal nonface
of size \(c\) in its union. Counting by the first two entries gives
\[
        p_{ab}\le \sum_{c=2}^{5}t_{abc},
        \qquad 3\le a\le5,\quad 4\le b\le5 .
\]
Both sides have the same normalization if the counts are scaled.
Using this inequality in a global relaxation would require relating
these counts to its other incidence marginals. The computation here
uses the proposition directly on the last candidate face lattice.

## Conway's chamber in dimension 25

A compact nine-face has a finite vertex and is supported there by
16 of the 25 simple walls. A branched spherical marking contains a
\(D_4\) subdiagram. The chamber symmetry group acts transitively on the
\(D_4\) subdiagrams, and the face cut out by one of them is Borcherds'
21-dimensional chamber. A nine-face with this marking is a face of
that chamber. The preceding census therefore leaves only markings
whose connected components are paths of type \(A_n\). The whole vertex
diagram can still have type \(D\) or \(E\) components.
[Allcock, Example 2.6](https://web.ma.utexas.edu/users/allcock/research/doubling.pdf#page=11) · [Borcherds, Example 5](https://math.berkeley.edu/~reb/papers/al/al.pdf)

Shimada's 284 shallow-hole representatives give all finite corner
orbits. Counting all \(284\binom{25}{16}=580{,}204{,}900\) choices at
those representatives leaves **15,340,614** with a path marking and
Coxeter angles at the chosen corner. This counts incidences. A single
face can be represented at several vertices. The test takes Schur
complements in the positive definite corner diagram, factors the
counts over its connected components, and keeps the coefficient for
nine released walls. For example, no choice at the \(A_{25}\) corner
passes, while every choice at the \(A_1^{25}\) corner passes this local
test.
[Corner counts for all 284 representatives](../../results/conway_shallow_ade_corner_nine_angles_20261225.json) · [Path calculation](../../results/conway_shallow_a_corner_nine_angles_20261225.json) · [Shimada's hole data](https://home.hiroshima-u.ac.jp/ichiro-shimada/preprints/LeechHoles/newcompdataLeechHoles.txt)

In the upper half-space model the Conway mirrors are hemispheres of
radius \(\sqrt2\) about the Leech points. A finite vertex projects to
a vertex of the lattice Voronoi tessellation of radius below \(\sqrt2\).
Its 25 nearest points are precisely the walls through the vertex.
The published classification of the full-dimensional Delaunay cells,
and Shimada's coordinate recheck, give the coverage used here.
[Borcherds, Conway and Queen, Theorem 1](https://math.berkeley.edu/~reb/papers/shallow/shallow.pdf) · [Shimada's enumeration check](https://home.hiroshima-u.ac.jp/ichiro-shimada/preprints/LeechHoles/noteLH.pdf)

Of the 7,100 outgoing ambient edge incidences at these vertices, 773
reach a deep hole. The computation solves the squared-distance-two
equations for the 24 walls retained on each edge. At an actual cusp it
exhibits a further lattice point on the same sphere so that the centre
is in the convex hull of the contact points. If a lattice point lay
strictly inside that sphere, its mean squared distance to the contact
points, using these convex coefficients, would be strictly below four.
This contradicts the Leech minimum. Removing markings containing one
of the certified ideal edges leaves 7,051,826 of the 15,340,614 local
incidences at 222 corner representatives.
[Edge centres and contact points](../../results/conway_shallow_edge_cusps_20261225.json) · [Independent verification of the 773 convex combinations](../../results/conway_nine_ideal_edge_witnesses_20261225.json) · [Intersection with the local angle test](../../results/conway_shallow_edge_cusp_local_joint_20261225.json) · [Edge calculation and proof](conway_shallow_edge_cusps.md)

### The regular shallow corner

One can decide all 2,042,975 choices through the \(A_1^{25}\) corner
without tracing their full boundaries. In Shimada's Leech coordinates
let \(c\) be the shallow-hole centre, \(e\) its first basis vector,
and \(q=5c-2e\) the 21st of its 25 lattice vertices in source order.
Put \(x=e/2\). The 24 remaining vertices \(v_i\) satisfy
\(\|v_i-x\|^2=2\), and the vectors \(v_i-x\) are pairwise orthogonal.
The point \(x\) is an actual deep hole. For a lattice point \(z\)
different from \(0,e\), the Leech minimum gives
\[
  8\le \|z\|^2+\|z-e\|^2=2\|z-x\|^2+4 .
\]
The endpoints \(0,e\) themselves have squared distance two from \(x\).
Consequently the 735,471 markings omitting \(q\) contain the ideal
point at \(x\).

For a marking that retains \(q\), choose two omitted vertices
\(v_i,v_j\). The reflected lattice points \(e-v_i,e-v_j\) supply
two more walls. In the 18-wall diagram each new node is joined
only to \(q\), forming \(A_3+15A_1\). This is elliptic and cuts an
actual ridge of the marked face. Eliminating the marked walls gives
diagonal entries \(3/2\) and off-diagonal \(-1/2\), hence
\(\cos\theta=1/3\). This excludes all 1,307,504 markings containing
\(q\). The certificate checks the coordinates and all 276 reflected
pairs directly against Shimada's file.
[Regular-corner certificate](../../results/conway_regular_shallow_nine_faces_20261225.json) · [Shimada's coordinate conventions](https://www.math.sci.hiroshima-u.ac.jp/shimada/preprints/LeechHoles/LeechHolesnewcompdata.pdf)

This particular corner belongs to no compact Coxeter face of any
dimension at least two. The same cusp works whenever the marking omits
\(q\), and two omitted \(v_i\) suffice whenever it retains \(q\).

### Corners with a single candidate

Exactly one marking at each of the shallow corners \(A_{23}+A_2\),
\(D_{21}+A_4\) and \(D_9+A_{16}\) passed the corner test. For each
candidate we searched for two more Leech mirrors giving an actual
ridge. All three searches succeeded using integral coordinates already
present in Shimada's tables. The two added walls together with the 16
marked walls have a positive definite Gram matrix. The exact intrinsic
angles exclude all three candidates.

| Shallow corner | Source number | Determinant on 16 walls | Determinant on 18 walls | \(4\cos^2\theta\) at the ridge |
|---|---:|---:|---:|---:|
| \(A_{23}+A_2\) | 28 | 6,561 | 5,103 | \(1/2\) |
| \(D_{21}+A_4\) | 30 | 10,240 | 1,024 | \(8/7\) |
| \(D_9+A_{16}\) | 60 | 17 | 19 | \(17/9\) |

For instance, the first candidate retains eight disjoint \(A_2\)
components, obtained by releasing every third node of the \(A_{23}\)
chain and both nodes of the separate \(A_2\). This specifies a face
with Coxeter angles at the initial vertex. The ridge with
\(4\cos^2\theta=1/2\) is away from that vertex.
[Leech coordinates, supports and ridge determinants](../../results/conway_nine_distant_ridges_20261225.json)

More generally, 82 corners have between one and 100 locally admissible
markings. Exact tests account for all 2,712 of them. On 2,635 faces
the calculation identifies an irrational ridge. On the other 77 it
exhibits an ideal point, using one or two additional simple walls.
[Coordinates and certificates for all 2,712 incidences](../../results/conway_nine_low_count_ridges_20261225.json)

### Completing the face descent

The coordinate tables contain 263 distinct Leech vectors among the
vertices of the 307 representative holes. Each vector supplies a
genuine Conway mirror. For each locally admissible marking \(S\), take
the Gram matrix of these mirrors projected to \(S^\perp\). A positive
definite two-wall extension gives an actual ridge. A positive
semidefinite singular extension on one or two extra walls gives an
ideal point: the singular block supplies a nonnegative null
combination of the original simple roots orthogonal to \(S\).
It is nonzero because a strict chamber vector pairs negatively with
the combination. Every other simple root pairs nonpositively with it.
The resulting ideal point thus satisfies *all* Conway inequalities.

The following rows are disjoint. The regular corner is accounted for
first, so the second row omits its 735,471 incident-cusp certificates.

| First obstruction credited | Markings |
|---|---:|
| Regular-corner cusp or forbidden ridge | 2,042,975 |
| An ambient edge incident to a certified deep hole | 7,553,317 |
| One further mirror gives a singular extension | 3,494,778 |
| Two further mirrors give a singular extension | 1,155,549 |
| Two further mirrors give a forbidden ridge | 1,093,992 |
| Requiring mirrors outside the 263-vector list | 3 |
| Total passing the initial corner test | 15,340,614 |

An independent determinant implementation regenerated the admissible
markings at all 284 corner representatives. It checked each marking
exactly once against the reported obstruction or the three remaining
cases, using the separate coordinate proof for the regular corner.
For the other marked obstructions it used determinants on the original
roots and also verified the 773 ideal-edge witnesses.
[Independent coverage and exact determinant audit](../../results/conway_nine_wall_pool_independent_audit_20261225.json)

The remaining three markings are at shallow corners 79, 82 and 83.
Each retained diagram is \(A_{14}+A_2\) with determinant 45. Two
further Leech vectors yield bordered determinants \(18,18,0\) at
each marking. The two projected normals have negative inner product;
their mirrors are parallel and meet at the ideal point. On the 18
original walls the independent checker finds the primitive nullvector
\((1,\ldots,1)\) in all three cases. The sum of the 18 outward roots
therefore gives an explicit ideal point in the closure.
Thus every possible compact Coxeter nine-face in Conway's chamber is
excluded. This also excludes any obtained by successively taking faces
and convex mirror doubles of that chamber.
[Full count by corner](../../results/conway_nine_wall_pool_20261225.json) · [The three remaining markings](../../results/conway_nine_wall_pool_survivors_20261225.txt) · [Complete lists of their walls](../../results/conway_nine_last_three_20261225.json) · [Direct nullvector certificates](../../results/conway_nine_direct_remaining_certificates_20261225.json) · [Mirror doubling lemma](compact_face_mirror_doubling.md)

### The one-cusped Coxeter nine-face

The three markings are three actual finite vertices of **the same
face**. The 16 supporting Leech vectors agree as sets in Shimada's
coordinates. All three computations find the same 12 facet mirrors.
Among their 66 pairs, 54 meet at \(\pi/2\), nine meet at \(\pi/3\),
one pair is parallel and two are ultraparallel. Thus the face itself
is Coxeter. Its projective cone has 24 finite vertex rays, one ideal
ray and no spacelike extreme ray. It has finite volume, 116 edges,
and exactly one cusp. The link of the cusp is an affine \(E_7\)
alcove times an interval.
[Facet coordinates, complete Gram matrix, cone rays and cusp diagram](../../results/conway_nine_a14_a2_20261225.json)

This gives a concrete constraint on compact constructions that reuse
these walls. The cusp contains two **disjoint** affine diagrams,
\(\widetilde E_7\) on eight walls and \(\widetilde A_1\) on two.
Retaining either entire diagram as facets retains an ideal point in
any Coxeter chamber with the same outward normals. A compact modification
must therefore remove or move at least one wall from each diagram.
At most ten of the twelve original oriented mirrors can be retained.
Since a compact Coxeter nine-polytope needs at least 14 facets, any
such construction requires **at least four new supporting mirrors**.
This gives 16 possible pairs of old walls if exactly two are replaced.

Moving the mirrors gives two explicit results. Deleting wall 3 permits
the parallel pair to meet at any \(\pi/m\), \(m\ge4\), in an
eleven-wall infinite-volume Coxeter chamber. Keeping twelve walls and
varying the angle between 2 and 3 gives a compact nine-polytope with
one non-Coxeter dihedral angle and 26 finite vertices.
[Mirror motion and cusp filling](conway_parallel_mirror_motion.md)

### A missing-face test for descent from rational mirrors

For any face cut out by rational normals in a rational Lorentz space,
the projected facet normals \(u_i\) are rational. Write
\(h_{ij}=(u_i,u_j)\) and \(b_{ij}=2h_{ij}/\sqrt{h_{ii}h_{jj}}\).
Then \(b_{ij}^2\) is rational. The product of the \(b_{ij}\) around
any cycle is also rational, since its denominator is the product of
the \(h_{ii}\) on the cycle. These statements apply to both the
Conway and Borcherds faces. They impose no rationality assumption on
an arbitrary compact nine-polytope.

If the face is compact Coxeter, its meeting labels are \(2,3,4,6\)
by the rational algebraic-integer test. Four of the five order-five
Lannér diagrams contain a label 5. The fifth is a cycle with four
simple bonds and one label 4, whose absolute cyclic product is
\(\sqrt2\). Thus **no minimal nonface can have five facets** in
such a realization. Of the order-four Lannér diagrams only the square
with alternating labels \(3,4,3,4\) passes the two rationality tests.
For an order-three minimal nonface the possible unordered triples are
\((2,4,6),(2,6,6),(3,4,4),(3,6,6)\). These follow by applying the
cycle product test when all three labels exceed two and requiring
the sum of the reciprocal labels to be strictly below one.
[Lannér tables, Table 5.1.7](https://homeweb.unifr.ch/kellerha/pub/PhD_thesis_Dotti.pdf#page=64) · [The five order-five diagrams, Figure 1](https://homeweb.unifr.ch/kellerha/pub/Bredon-Kellerhals.pdf#page=5)
