# A positive SAT test for an actual pool of mirrors

Let \(n_1,\ldots,n_N\) be distinct outward spacelike normals in a
Lorentz space of signature \((d,1)\), \(d\ge2\). A supplied future
timelike point must pair strictly negatively with every normal.
Two labels are compatible when the normalized product is
\(-\cos(\pi/m)\) for an integer \(m\ge2\), or at most \(-1\).
Parallel pairs can alternatively be declared incompatible when seeking
compact chambers. Mark each \(d\)-element subset of pairwise compatible
labels whose actual Gram matrix is positive definite.

**Criterion.** A subset of the pool bounds a compact Coxeter chamber
if and only if there exists a nonempty collection of marked
\(d\)-tuples with pairwise compatible union such that each
\((d-1)\)-tuple occurs in an even number of chosen tuples.

For a compatible selection of normals write \(P\) for their common
intersection on the future sheet. Its interior contains the given
point. Every positive-definite subset \(S\) cuts out the face of the
expected codimension. Indeed \(G_S^{-1}\) is entrywise nonnegative,
since \(G_S\) is positive definite with nonpositive off-diagonal
entries. To see this, write \(G_S=\lambda I-B\) with \(B\) nonnegative
and \(\lambda\) larger than its spectral radius, choosing \(\lambda\)
at least the largest eigenvalue of \(G_S\). The Neumann series gives
the claim. Lorentz-orthogonally projecting the interior point onto
the common wall space adds a nonnegative combination of the selected
normals. The new vector is future timelike and remains strict at
every other wall. This also proves that each selected wall is a facet.

All active normals at a finite point are independent. They lie in the
point's Euclidean orthogonal complement. In any relation, the positive
and negative parts have mutual scalar product at most zero. If the
two sums are equal, their squared length is zero, and the common
strict interior point rules out a nonzero nonnegative dependence.
Consequently the marked \(d\)-tuples are precisely the simple finite
vertices of the selected polyhedron.

The vertices of a compact chamber supply the required binary cycle:
each set of \(d-1\) incident facets defines an edge with two endpoints.
For the converse choose all labels in the union of a nonzero cycle.
A \((d-1)\)-subset of any chosen vertex defines a geodesic edge.
It has at most two finite endpoints. Even parity forces both endpoints
to belong to the cycle. Thus at every chosen vertex all \(d\) edge
directions lead to other chosen vertices.

In the Klein model the convex hull \(K\) of the chosen finite vertices
is compact and lies in \(P\). If \(P\) contained a point outside
\(K\), an affine functional would strictly separate that point from
\(K\). Take a vertex of \(K\) at which the functional is maximal.
Every edge direction of \(P\) there points towards another chosen
vertex, so the functional is nonincreasing on every generating ray of
the tangent cone. It is nonincreasing on the whole tangent cone,
contradicting strict separation. Hence \(K=P\). The allowed angles
make \(P\) a compact Coxeter chamber.

## Boolean formulation

Use a variable \(x_i\) for each mirror and \(y_S\) for each marked
tuple. For every incompatible pair add \(\neg x_i\lor\neg x_j\).
For \(i\in S\) add \(\neg y_S\lor x_i\). Require at least one \(y_S\)
to be true. For each \((d-1)\)-tuple \(T\) impose
\[
             \bigoplus_{S\supset T} y_S=0 .
\]
These clauses use only geometric data computed directly from the
pool. In particular an approximate angle or an abstract incidence
diagram does not certify satisfiability of the geometric problem.
A satisfying assignment supplies a compact chamber with its finite
vertex witness. Unsatisfiability excludes all subchambers obtainable
from that pool.

For small pools, one exact implementation enumerates maximal
compatibility cliques and computes the kernel of the binary boundary
matrix on each. Every compatible union lies in a maximal clique.
Zero coefficients on the other \(d\)-tuples leave the parity checks
unchanged. Boundary elimination returns a nonzero cycle directly.
On the archived compact \(P_8\), the 41 finite vertices give a binary
boundary matrix of rank 40. The unique nonzero cycle contains all 41
vertices. Adding the actual spacelike normal \(n_0+n_2\) introduces
four incompatible pairs: only the original clique has a nonzero
cycle. The one-cusped Conway nine-face has 24 finite vertices and
boundary rank 24, so none of its twelve-wall subpools defines a compact
chamber.
[Exact checker](../../scripts/check_compact_finite_pool_cycle.py) · [Ranks and selected vertex cycles](../../results/compact_finite_pool_cycle_20261226.json)

## A dimension-nine search with competing mirrors

An 83-mirror pool combines the 60-wall chamber, the nineteen mirrors chosen to cover tetrahedra in the 41-wall chamber, and the four mirrors of the two-triangle patch. The long chains along the 164 base edges were separate. Directed intervals give an overestimate of the possible finite contacts in this pool: a pair is retained whenever a finite Coxeter cosine is still possible. In particular the interval test includes the entire tail of orders above 128. Enumerate all nine-cliques in this graph and discard only those with strictly negative Gram determinant. Every possible elliptic nine-tuple survives these tests.

There are 227 remaining nine-tuples. If a particular eight-tuple appears only once, that nine-tuple cannot occur in a closed cycle. Three successive applications force 184, then 41, then two coefficients to vanish. Thus no selection of the 83 actual mirrors bounds a compact Coxeter chamber. This calculation allows all choices of which old walls to replace. [Pool, compatibility bounds and exact parity eliminations](../../results/compact_nine_pooled_faces_20261226.json) · [Checker](../../scripts/check_compact_nine_pooled_faces.py)

The missing eight-tuples also prescribe new mirrors to generate. Fix an elliptic eight-tuple \(T\) of unit wall normals with Gram \(G_T\), and choose incident products \(h_i=-\cos(\pi/m_i)\). Set \(b=\sum_{i\in T}(G_T^{-1}h)_i n_i\). Every completing unit normal has the form \(n=b+u\), with
\[
 u\in T^\perp\simeq\mathbb R^{1,1},\qquad
 \langle u,u\rangle=1-h^tG_T^{-1}h>0.
\]
The strict inequality is precisely the spherical-vertex condition. Thus on each branch only one hyperbolic parameter remains. To close two exposed edges with a shared new wall, prescribe products on both eight-tuples. If their union has rank nine and nondegenerate span, these linear equations followed by the unit-norm equation leave at most two possibilities. Each proposed normal can then be checked against the existing options before computing the next cycles. This generates walls in the ambient Lorentz space without assuming a Bugaenko facet or an arithmetic lattice.

## New normals closing two exposed edges

The first joint search certified 754 exposed eight-wall edges. It considered pairs sharing seven walls, with distinct finite endpoints in a common compatible chamber. It assigned right angles at the seven shared walls and allowed orders two, three and four independently at the two remaining walls. From the resulting systems it retained 64 new normals. Each closes both assigned edges simultaneously, keeps their two original finite endpoints, and gives two new finite endpoints certified by positive Gram matrices. There are 109 distinct targeted edges among these choices. Of the new normals, 33 individually retain the full 41-wall chamber, 14 retain the full 60-wall chamber with its four-mirror patch, and one retains each of those parent choices. The other 16 retain the two original endpoints in their joint configuration. These counts concern individual mirrors before selecting a mutually compatible family.

There are 386 possible vertex frames on the enlarged pool of 147 mirrors. Parity forces 342 coefficients to vanish, then 41, then three. Thus no selection from this pool gives a compact chamber. [Joint formula and endpoint proof](compact_nine_shared_edge_generation.md) · [First 64 normals, both old endpoints and peeling](../../results/compact_nine_shared_edge_cycle_20261226.json)

The second pass reconstructed the first 64 normals, then required that each new pair involve an exposed edge using a newly added mirror. It fitted 48 more normals to 80 distinct edges. On the resulting 195 mirrors, 510 possible vertex frames disappeared in rounds of 465, 42 and three. There is an independent obstruction on the entire pool. For the archived unit vertices of the Bugaenko facet, let \(p\) be the unit timelike normalization of \(v_5+v_{32}\) and let \(a\) be the outward unit normal to the facet. The null ray \(p-a\) satisfies the twelve base halfspaces, and its products with all 183 other walls are strictly below \(-0.07156\) in the working normalization. Thus no subset cuts this ray. [Second 48 normals, final boundary matrix and common ideal direction](../../results/compact_nine_shared_edge_cycle_round2_20261226.json)

Over the entire 41-wall parent, 32 mutually compatible new mirrors close 64 distinct exposed edges simultaneously. Together they define a 73-wall chamber. Seventeen mutually compatible mirrors close 34 distinct edges with either the original 60-wall parent or its 64-wall enlargement, giving chambers of 77 and 81 walls. The choices retain both original endpoints and both new finite endpoints of each assigned pair. The optimization used the 112 new mirrors from these two passes, their certified pair contacts and the old-wall requirements for the assigned endpoints. [Selection checker](../../scripts/select_compact_nine_shared_edge_chamber.py) · [Wall indices and compatible selections](../../results/compact_nine_shared_edge_simultaneous_20261226.json)

## Entire strips at the surviving edge directions

Adding the complete 256-mirror strip over \([v_5,v_{32}]\) cuts the surviving ray above its midpoint. Seven more complete strips each cut a verified ray surviving all earlier additions. A finite vertex on these strips uses at most two strip walls, which must be consecutive on the same strip, by the archived separation and adjacent-contact checks. Enumerating their possible old neighbors gives 767, 800, 833, 866, 899, 964, 1029, then 1158 possible nine-wall frames on the successive pools. In each case every coefficient is forced to zero. The last pool has 835 walls and its successive elimination counts are 1113, 42 and three. [Eight successive cuts and boundary computations](../../results/compact_nine_gap_directed_strips_20261226.json)

There is also an obstruction on all 195 starting choices and all 45,624 archived strip mirrors together. Normalize \(1000(v_5+v_{32})+\sum_{i=0}^{40}v_i\) to a unit timelike point \(p'\). Its positive coefficients put it in the interior of the base. The ray \(p'-a\) satisfies the 183 starting outer inequalities with slack greater than 0.11261. For each of the 162 strips, a base side containing its supporting edge has hyperbolic distance from \(p'\) greater than the strip's maximum ball radius by at least 0.004404. Consequently every choice among the 45,819 mirrors has this common ideal direction. The [continuum calculation](compact_nine_ball_cover_constructions.md) gives a further ideal ray surviving all possible one-skeleton centers compatible with the side walls. [Full-archive separation checker](../../scripts/search_compact_nine_gap_directed_strips.py)
