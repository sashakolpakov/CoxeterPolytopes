# Source review of the nine-faces of Vinberg's eighteen-dimensional mixture

Vinberg glues two arithmetic chambers in \(\mathbb H^{18}\) along
isometric seventeen-dimensional facets. Their common chamber has 19
walls; each ambient wall that meets the gluing hyperplane in hyperbolic
space is perpendicular to it. In the 40-wall mixture these become 19
walls common to the two halves. Seventeen additional walls come from the
left and four from the right.
[Vinberg, §§3–8](https://sfb701.math.uni-bielefeld.de/preprints/sfb14047.pdf) · [Recorded Gram construction](../../scripts/explore_vinberg_h18_mixture_faces.py)

## Coverage of the literal faces

By the face criterion for an acute-angled Coxeter chamber, a
positive-dimensional face of codimension nine is supported by exactly
nine facets. Their normals form a positive definite system. Conversely,
every such nine-wall system determines its face. A positive-dimensional
face has a relative interior in hyperbolic space even when some of its
vertices are ideal. This permits enumeration directly at codimension nine,
including faces reached through intermediate faces with non-Coxeter
angles.

Each pair consisting of a left-exclusive and a right-exclusive wall has
nonpositive inner product whose square is at least the product of the two
wall norms. Such a pair cannot belong to a positive definite marking.
For a marking with an exclusive wall the face lies in the corresponding
half. Indeed, this wall has no intersection with the seam in hyperbolic
space, and all points of the mixture on that wall belong to its original
half. Consequently a boundary facet or cusp of the marked parent face
remains a boundary facet or cusp of that face in the mixture. A
nine-wall marking consisting entirely of shared walls gives the third
class considered by the seam search.

For an elliptic marking with Gram block \(A\), let \(Q\) be the Gram
matrix of the remaining normals projected perpendicular to the marking.
For another wall \(i\), \(Q_{ii}>0\) means that its one-wall extension
is elliptic and gives a boundary facet. When two such walls satisfy
\(Q_{ij}^2<Q_{ii}Q_{jj}\), both projected normals span a positive
definite plane, so their two-wall extension is elliptic. This proves
that the recorded projected angle actually occurs on a ridge.
All off-diagonal projected products are nonpositive: the original Gram
has nonpositive off-diagonal entries and the inverse of an elliptic
Gram block of this kind is entrywise nonnegative.

## The seam

Among \(\binom{19}{9}=92{,}378\) markings the recorded search gives 2
nonelliptic selections, 61,488 incident to a verified seam cusp and
30,888 with a forbidden projected angle. The seam eliminations use
integer Bareiss updates on the rational marking columns; the radical
part of an off-diagonal entry is unchanged in the ordinary Schur
complement because every marked column is rational. The finite
normalized squared cosines in \(\mathbb Q(\sqrt2)\) are precisely
\(0,1/4,1/2,3/4,(2+\sqrt2)/4\): the degree of
\(2\cos(2\pi/m)\) limits the cyclotomic orders to those of degree at
most two, and the quadratic orders contributing \(\sqrt3\) or
\(\sqrt5\) lie outside this field. The result binds the input Gram
matrix and gives one output code for each lexicographically ordered
marking.
[Seam checker](../../scripts/search_vinberg_mixture_nine_faces.py) · [Counts and individual witness codes](../../results/vinberg_mixture_nine_faces_20261225.json)

The seam also gives a short geometric obstruction. A compact Coxeter
nine-face crossing the seam would cut out a compact eight-dimensional
polytope in it. The nine marking normals are shared, so at most ten of
the 19 shared mirrors remain to bound this section. Perpendicularity
to the seam survives projection off the marking. At a section ridge the
two incident facet mirrors both contain the seam-normal tangent
direction, so their intrinsic dihedral angle is the one in the
nine-face. The section would therefore be a compact Coxeter
eight-polytope with at most ten facets. Compact Coxeter simplices have
dimension at most four, and the compact polytopes with two more facets
than dimension have dimension at most five.
[Few-facet classification, introduction](https://www.sciencedirect.com/science/article/abs/pii/S0195669824000428)

## The two sides

The driver reconstructs the rational Gram matrix of each parent by
adding its seam normal back. Its inner products are fixed by the
rank-one Gram residual from projection onto the common mirror and the
original inward halfspace orientation. The code checks the residual
factorization for all pairs. Exact rational double description gives
the extreme rays of each parent cone. Each nonspacelike ray is
rechecked against all original walls; the recorded cusp masks are
precisely the reported rays of zero norm.

The C++ recursion appends wall indices in increasing order, keeping
positive one-wall pivots after each elliptic prefix. A subset with a
failed pivot cannot become elliptic by adding further walls. The branch
also drops prefixes with too few available later indices to reach nine.
At a terminal marking it tests containment in a cusp mask, then checks
all actual projected facet pairs until it finds an offending ridge. On
each rational side the only possible finite values of
\(4Q_{ij}^2/(Q_{ii}Q_{jj})\) are \(0,1,2,3\). They are the integers
arising from a rational cyclotomic trace in the interval \([-2,2)\)
after adding two.

For retained indices the squared norm of the projection onto the
positive definite marking is less than the original squared norm.
Cauchy–Schwarz therefore bounds the absolute value of each ordinary
Schur entry by the largest absolute original entry plus the largest
wall norm. Hadamard's inequality bounds the determinant multiplying it
in a Bareiss entry by the ninth power of the largest norm. The worker
checks that their product is below \(2^{30}\). Its signed 64-bit
products and differences therefore fit, and the final squared-cosine
tests use 128-bit integers.

| Side | Nine-subsets with an exclusive wall | Elliptic | Cusp | Forbidden ridge |
|---|---:|---:|---:|---:|
| Left | 94,050,902 | 2,021,966 | 1,789,828 | 232,138 |
| Right | 724,812 | 352,673 | 307,683 | 44,990 |

The two side counts and the \(92{,}376\) elliptic seam markings give
\(2{,}021{,}966+352{,}673+92{,}376=2{,}467{,}015\) actual nine-faces.
This equals the published \(f_9\) of the mixture. The independently
published parent vertex counts also agree with the extreme rays,
\(3{,}739+100=3{,}839\) on the left and \(525+10=535\) on the right.
[Guglielmetti, CoxIter, §3.3, Tables 4–6](https://doi.org/10.1112/S1461157015000273)

The counts sum to the elliptic total on each side. The side result
retains the frequencies of cusp and angle witnesses. This review reads
the implementation and the saved artifacts; it does not independently
rerun the side enumeration or provide a second per-marking witness list.
[Side driver](../../scripts/search_vinberg_mixture_nine_sides.py) · [Enumeration worker](../../scripts/search_vinberg_mixture_nine_sides.cpp) · [Side counts and rational cusps](../../results/vinberg_mixture_nine_sides_20261225.json)

| Reviewed file | SHA-256 |
|---|---|
| Original mixture Gram archive member | `b9ece46512a7cf409e9ba3dec99e7f134de61d4756411b6106e91193258947a2` |
| Seam checker | `d073187d9bbb4a99b5f9de5d9684789ef9896e98f89a90e50a2bb52b3a43d026` |
| Seam result | `ebeff916c1b4beb76d8dd8fa56e8e9ce545976400659177ef52eaa3ead003197` |
| Side driver | `82b5115c5d055154ad4d2a607d07902de15dc978efc351ed780de14610aee3d9` |
| C++ worker | `ca1c7cad2a5b7ea09012a07774d96c7e4bfabfb20dd3b4f8c0ac0322763d6cd1` |
| Side result | `399e9172c4da93aa6222ba4d3c5eec19f8dad412d2d3f695828dccca04a6fc7a` |
