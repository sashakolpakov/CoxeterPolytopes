# Choosing the cuts and Lannér labels together

The starting polytope is the compact simple realization with 31 facets
and 5,922 vertices constructed from a K3-independent mixed-volume
chamber. Its full incidence data and the eight-step heavy-bond contradiction
are available. [Starting nerve](../../results/compact_nine_mixed_face_truncations_20261226.json) · [Earlier contradiction](../../results/compact_nine_surgery_heavy_bonds_20261226.json)

## Selecting individual face cuts

For each missing face of order three through five, introduce the demand
for at least one edge of order at least four. Two heavy edges that meet at
a wall cannot occur on a cofacial triple. The first condition follows from
the hyperbolic triangle angle sum and the rank-four and rank-five Lannér
lists. The second follows from the finite rank-three classification.

In a finite branching contradiction, an unchosen option on a missing
face has to be blocked by a cofacial triple of specific original labels.
Extract the missing supports of the proof nodes and one blocking triple
for each pruned choice on each branch. The resulting contradiction
persists until either a supporting missing face ceases to be minimal or
a specified triple ceases to be a face. A candidate cut therefore shaves
a proper subface of a demanded support or a subset of a blocking triple.
Recompute the full heavy-bond requirements at each trial cut. A greedy
conflict-free choice supplies a lower bound on the number of demands that
can be covered, while an exhaustive search when small supplies a checked
contradiction. Trial cuts with fewer uncovered demands receive priority.
The chosen sequence is verified by recomputing every missing face from the
final list of vertices. The ranking is a bounded constructive search;
uncovered demands in one greedy choice do not prove infeasibility.
[Cut selection and exact replay](../../scripts/search_compact_nine_heavy_guided_truncations.py)

The ten-level run examined 228 descendant trials, each with an exact
heavy-bond contradiction. Its selected 39-facet descendant had 7,314
vertices and passed the mixed two-block test. Alexandrov's Theorem A
supplies an independent obstruction. The 31-facet seed has 234 induced
systems of four disjoint missing faces, at least one of order three or
more. The 39-facet descendant has 305. The compact Bugaenko eight-polytope
gave zero as a control. Each counted system is an explicit obstruction to
the indicated nerve. [Heavy-bond run](../../results/compact_nine_heavy_guided_truncations_20261226.json) · [Four-block census and witnesses](../../results/compact_nine_four_lanner_supports_20261226.json) · [Alexandrov, Theorem A](https://arxiv.org/abs/2203.07248)

These witnesses give a cut selection rule. Let \(W\) be the union of
the four missing faces and let \(T\) be the label set of the shaved face.
The old-label nerve loses exactly the faces containing \(T\). If
\(T\not\subseteq W\), the entire induced subcomplex on \(W\) persists.
If \(T\subseteq W\), then \(T\) was a face and becomes a minimal nonface.
If \(T\) is a proper subset of one of the four supports, that support
loses minimality. Otherwise \(T\) is an additional missing face in the
union. In either case the old tuple ceases to be a witness. This rule also
applies to a mixed two-block witness. A newly inserted facet can create
fresh witnesses, so the corrective beam recomputes all three tests after
every cut. It selects among shaves on two or three wall labels using the
four-block unions, mixed unions and the supports of the heavy-bond proof.
[Corrective search](../../scripts/search_compact_nine_four_block_guided_cuts.py)

The corrective run tested 200 descendants. Of these 194 passed the
mixed-face condition, and all 200 had exact heavy-bond contradictions.
The selected sequence shaved \(\{1,7\},\{8,22\},\{0,8\},\{5,16\}\)
in that order. It produced a compact 35-facet shape with 8,102 vertices.
Its four-block count fell from 234 to 141, each of which still rules out
a compact Coxeter realization of that shape.
[Corrective search receipt](../../results/compact_nine_four_block_guided_cuts_20261226.json)

One can choose a whole batch without fixing a heavy labeling first. For
each meeting pair of old facets let \(h_e\) mark a retained heavy bond and
let \(z_e\) select their common face for shaving, with \(h_e+z_e\le1\).
For every old higher missing face \(M\) impose
\(\sum_{e\subset M}(h_e+z_e)\ge1\). For every old cofacial triple \(T\)
impose \(\sum_{e\subset T}h_e\le1+\sum_{e\subset T}z_e\), where the
sums are over pairs. These are exactly the stated heavy-cover and
two-heavy-bond tests on the induced subcomplex of **old** labels after all
selected pair cuts. The old subcomplex loses precisely the faces containing
a selected pair. Each other selected pair survives until its own cut, so
any order gives a valid sequence of truncations. The new walls and their
missing faces then require a fresh check. [Joint selection and subsequent all-wall test](../../scripts/search_compact_nine_joint_pair_shaves.py)

The joint search selected 44 pair cuts. Its old-wall conditions were
satisfied. The resulting 75-facet, 38,278-vertex polytope has an exact
heavy-bond contradiction on the full wall set.
[Coupled cut receipt](../../results/compact_nine_joint_pair_shaves_20261226.json)

## A compact family with prescribed local diagrams

Let \(L\) be the simplicial boundary dual to the starting polytope, let
\(U\) be a subset of its wall labels, and let \(K=L|_U\) be the induced
subcomplex. Protect \(K\) and subdivide each other nonvertex face of
\(L\) stellarly in decreasing dimension. In the primal compact polytope
each stellar subdivision is a shallow face cut. All the cuts can be made
inside the compact starting chamber. The result is the relative derived
subdivision of \(L\) with respect to \(K\).

Its vertices are the old members of \(U\) and a symbol for each nonempty
face \(F\) of \(L\) outside \(K\). In particular the singleton symbol for
an old label outside \(U\) keeps that old vertex. Its simplexes consist of
a simplex \(\sigma\) of \(K\) together with a strict chain
\(F_1\subset\cdots\subset F_l\) of outside faces, where \(\sigma\subseteq F_1\)
when the chain is nonempty. This description follows by inductively coning
the already subdivided boundary of each outside face to its new vertex.
For any pairwise compatible collection the outside faces form a chain,
and each old vertex belongs to the smallest outside face. Consequently a
minimal nonface of order at least three must be an original minimal nonface
entirely in \(U\). Conversely every such old missing face remains missing.

Protecting precisely the three walls of the old missing triangle
\(\{0,1,8\}\) makes it the only higher-order missing face. Give its three
pairs the labels \((3,3,4)\), all other meeting pairs order two, and all
missing pairs dotted edges. The triangle is Lannér since
\(1/3+1/3+1/4<1\). Every vertex diagram has at most two members of the
triangle, so it is spherical. More generally select \(U\) so its higher
missing faces are mutually disjoint. Give each one a Lannér diagram of
the matching size and give other finite contacts order two. A cofacial
set then gives an orthogonal product of proper spherical subdiagrams of
the selected blocks and singletons. These assignments verify all vertex
and missing-face angle conditions. A Lorentz Gram realization must also
meet global signature, rank, and dotted-distance conditions.

There is an exact counting formula even when an explicit list of new
vertices would be large. An old nine-wall vertex with \(r<9\) protected
walls gives
\[
     \sum_{k=0}^r \binom{r}{k}(9-r)(8-k)!
\]
new vertices. Choose the initial unordered set of \(k\) protected walls,
the first outside wall, and the ordering of all remaining walls. With
\(r=9\) the vertex persists. The facet count is the number of labels in
\(U\) plus the number of nonempty old faces outside \(K\).
[Compact symbolic construction](../../scripts/search_compact_nine_protected_lanner_cuts.py)

## A forbidden Boolean interval

For the protected triangle \(\{0,1,8\}\), the old vertex
\(\{2,6,8,9,11,12,13,14,15\}\) contains just wall 8 of the triangle.
When an old nine-wall vertex contains at most one protected wall, all the
nonempty subsets of its nine labels, ordered by inclusion, occur as an
induced subcomplex of the resulting nerve. A maximal chain gives a
spherical diagram on nine facets. Incomparable elements give ultraparallel
facet pairs. This incidence pattern alone excludes a compact Coxeter
realization, even if the finite-angle choices above are all replaced.

For each \(1\le i<j\le8\) with \(j-i\ge2\), choose lower facets from the
\(i\)-subsets of a fixed \((j-1)\)-subset and upper facets from the
\(j\)-supersets of that intermediate set. Every lower–upper pair is
comparable, distinct lowers give dotted pairs, and distinct uppers do
also. Choosing an intermediate set of size \(i+1\) instead allows the
same construction with the larger layer at the top. Hence one obtains a
\(2\)-by-\(M\) array of comparable pairs with
\[
 M=\max\left\{\binom{j-1}{i},\binom{8-i}{j-i-1}\right\}\ge5 .
\]
At most one of its \(M\) columns may have both entries orthogonal to the
opposing pair. Otherwise the four normals would give two orthogonal
dotted pairs, hence at least two negative eigenvalues in the hyperbolic
Gram convention. At least \(M-1\) of the \(2M\) comparable pairs are
therefore nonright. Average under permutations of the nine labels, keeping
the geometry fixed. On a uniformly random maximal chain the probability
of a nonright bond between ranks \(i,j\) is at least
\((M-1)/(2M)\ge2/5\). Summing the individual bounds over the 21 qualifying
rank pairs gives \(287/30>8\) bonds in expectation, while every spherical nine-node diagram
has at most eight. The argument uses only the specified incidences in
the larger chamber. [Exact count and original vertex witness](../../scripts/check_compact_nine_relative_divisor_cuts.py)

To prevent this intact interval from arising at an old vertex, impose
\(|v\cap U|\ge2\) for each of the 5,922 vertices \(v\) while selecting
the retained Lannér blocks. This condition concerns the indicated
intervals; it does not exclude every possible induced obstruction.
