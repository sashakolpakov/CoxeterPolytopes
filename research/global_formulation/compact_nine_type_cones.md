# Compact shape chambers in dimension nine

Take a bounded simple Euclidean three-polytope with thirteen facet normals
\(r_i\). Its type cone \(T\) consists of support vectors \(h\) for which
the inequalities \(r_i\cdot x\le h_i\) give the same normal fan. Work
modulo the three-dimensional space of translations. The resulting cone has
dimension ten. For an interior support point \(k\), the Hessian \(H\) of
Euclidean volume at \(k\) has signature \((1,9)\) on this quotient. It
is proportional to the mixed volume form \(V(h,h',k)\).
The intersection of the closed type cone with the future unit hyperboloid
is therefore a convex polyhedron in real hyperbolic nine-space.
[Fillastre–Izmestiev, Corollaries 2.11–2.12 and Section 3.1](https://arxiv.org/pdf/1310.1560#page=37)

An ideal vertex would arise from a degeneration to a nonzero segment. Its
orthogonal plane must be positively spanned by a subset of the original
rays. Thirteen normals such that every three are linearly independent
exclude this possibility, so the entire projectivized type cone is
compact. This supplies compactness independently of the Coxeter labels.
The other necessary conditions include simplicity of the projective cone,
spherical links, and an allowed dihedral angle at every ridge.

Each edge of the three-polytope gives one linear inequality from its
nonnegative length. With endpoints defined by facet triples \(ijk\)
and \(ijl\), the inequality is the appropriately oriented four-term
dependence among \(r_i,r_j,r_k,r_l\), applied to the support vector.
Remove duplicates and redundant inequalities. For remaining wall
functionals \(L_a,L_b\), set \(D_{ab}=-L_aH^{-1}L_b^t\) after fixing
translation coordinates. The normalized matrix
\(g_{ab}=D_{ab}/\sqrt{D_{aa}D_{bb}}\) is the wall Gram matrix. For a
Coxeter chamber, every off-diagonal entry must be nonpositive, and each
ridge needs \(-g_{ab}=\cos(\pi/m_{ab})\).

Rational normals and a rational interior support point permit exact
arithmetic. At adjacent facets the off-diagonal volume Hessian is
the edge length divided by \(\|r_i\times r_j\|\). This is rational
because the rational endpoints differ by a rational multiple of
\(r_i\times r_j\). Nonneighbors have zero off-diagonal entry. Translation
invariance determines the diagonal. The two seed checks use integer
witnesses for genuine facets and for any nonsimple vertex found.
[13-ray fan and Gram calculation](../../scripts/check_compact_nine_mixed_volume_seed.py) ·
[Vertex test](../../scripts/check_compact_nine_type_cone_vertex.py)

A new fan may be obtained by crossing a wall of the secondary fan, which
changes the type cone while retaining the thirteen normals. If a chamber
has a nonsimple vertex, changing \(k\) alone preserves that incidence.
If a cone passes the simplicity and missing-face tests, \(k\) and the
thirteen normals give parameters for the remaining angle equations.
Restrict variations of the normals to a region in which the projective
type-cone incidences have been checked.

For a fixed projective type cone, a metric-independent acuteness filter
has only 55 unknowns. Seek a real symmetric ten-by-ten matrix \(W\)
with \(L_i W L_i^t\ge1\) for every wall and \(L_i W L_j^t\le0\)
for each distinct pair. These conditions are linear in \(W\). Any
realizing Coxeter metric supplies a solution by positive rescaling of its
dual Lorentz form. An exact Farkas certificate would exclude that
projective cone for every choice of metric. A feasible point must still
satisfy the Lorentz signature and integral-angle conditions to yield a
Coxeter example.

## A thirteen-ray seed

The integer-ray seed supplied 21 distinct genuine walls with strict integer
irredundancy witnesses. At the equal-support mixed-volume metric, 94 pairs
among these walls had positive Gram entry. For example, the walls given by
collapsing edges \((4,7)\) and \((7,10)\) have signed normalized entry
\(+0.5870951857\ldots\); the receipt includes its exact rational square.
More decisively, the second check gives an integer support ray incident to
ten verified facets whose defining equations have rank nine. Thus this
projective nine-polytope has a nonsimple vertex, independent of the choice
of metric.
[Seed geometry](../../results/compact_nine_mixed_volume_seed_20261226.json) ·
[Nonsimple vertex](../../results/compact_nine_type_cone_vertex_20261226.json)

To obtain simple candidates, choose a functional \(u\) strictly positive on
the cone away from its apex and perturb the supports of the *hyperbolic*
walls: replace \(L_i\) with \(L_i+\epsilon_i u\). In the affine chart
\(u(h)=1\) these are independent parallel shifts of the supporting
hyperplanes. Generic offsets remove multiple vertex intersections; small
offsets preserve strict facet witnesses. This changes the projective
polytope, which need no longer be a Euclidean type cone. The concrete
checker selects exactly the 21 verified walls, then independently checks
whether the resulting 21 perturbed inequalities define a compact simple
polytope under the original Lorentz form. No redundancy assumption about
omitted inequalities enters that verification. The source of numerical
candidate vertices is the convex hull of the normalized dual wall forms.
Their integer null vectors must satisfy precisely the specified nine
equalities and all other wall inequalities strictly. The checked dual
facets form a closed boundary because every one of their ridges has two
incident facets; connectedness of the convex hull's facet graph gives
completeness. The checker also tests every primal vertex against the same
open timelike cone.
[Exact offset and incidence check](../../scripts/check_compact_nine_type_cone_offsets.py)

## Escaping the six-wall obstruction

The first offset gave 21 facets, 1,170 simple vertices and 14 disjoint
pairs. All vertices lie in one open timelike cone. In the offset's wall
indexing, the six facets \(1,2,3,16,17,18\) form a minimal nonface. Their
simultaneous emptiness also holds before the offsets. For each of the six
five-wall subsets the directed checker supplies an original support point
that makes precisely those five inequalities tight, with five independent
wall forms. It also expresses a positive functional on the original cone
as a linear combination of the six wall forms and a nonpositive combination
of the remaining forms. These strict witnesses and the separation persist
for all sufficiently small support offsets. Thus even a choice of offsets
directed by the signs of the old circuits cannot remove this obstruction
in a neighborhood of the original cone.
[Compact simple offset](../../results/compact_nine_type_cone_offsets_20261226.json) ·
[Exact neighborhood obstruction](../../results/compact_nine_circuit_offsets_20261226.json)

A larger geometric change removes the obstruction. In a bounded affine
chart truncate a face defined by \(T\) using
\(\sum_{i\in T}L_i\ge\delta\), where \(\delta\) is half the least positive
value of the sum on the old vertices. Every old vertex off the cut face
survives. Each vertex on the cut gives \(|T|\) new vertices indexed by
replacing one of its active walls in \(T\) with the new cutting wall.
This yields an explicit recursive rational construction inside the
original compact hyperbolic region.

On the dual simplicial boundary this operation is stellar subdivision at
\(T\) with new vertex \(s\). The new minimal nonfaces are the minimal
members among \(T\), the old missing faces \(M\) not containing \(T\),
and \(\{s\}\cup (M\setminus T)\) for old missing faces meeting \(T\).
This follows directly from the link of \(T\) describing the star of
\(s\). Every old missing face has a spherical-link requirement on
proper subsets, and every new missing face must pass the same Lannér test.

The 21-facet offset had 31 missing faces of order six and eight of order
seven. Six successive shaves, on
\(\{5,9,17\},\{1,7,16\},\{8,17\},\{4,11\},\{5,14\},\{3,16\}\),
remove all 39 high-order supports. The resulting compact simple
nine-polytope has 27 facets and 3,604 vertices. Its exact complete list has
33 missing pairs, 94 triples, 170 quadruples and 157 quintuples. The
checker recovered that same list independently from the terminal vertex
incidences.
[Six geometric truncations and all resulting incidences](../../results/compact_nine_type_cone_truncations_20261226.json)

The 27-facet nerve still has 34 pairs of disjoint missing faces of the
orders covered by Esselmann's two-block obstruction whose union contains
no third missing face. For example, the seven facets in the union of
\(\{0,10,11,12\}\) and \(\{1,7,16\}\) contain exactly those two missing
supports. Thus no hyperbolic Coxeter metric fits this incidence type.
[Felikson–Tumarkin, Proposition 3.1](https://arxiv.org/pdf/math/0510238)

Four further shaves, on \(\{1,16\},\{9,21\},\{11,20\},\{1,2\}\),
reduce the number of forbidden unions from 34 to 15, then 4, 1 and 0.
The resulting compact simple polytope has 31 facets and 5,922 vertices.
Every minimal nonface has order at most five. The union of every pair of
disjoint missing faces of orders at least three with at least one of
order four or five contains a third missing face. The terminal list was
again recovered directly from the vertex incidences.
[Mixed-support repairs and terminal nerve](../../results/compact_nine_mixed_face_truncations_20261226.json)

The 31-facet seed fails a further link condition. Call a finite bond heavy
when its order is at least four. Every Lannér triangle contains a heavy
bond since three angles of at least \(\pi/3\) cannot have sum less than
\(\pi\). The rank-four and rank-five Lannér lists also have a heavy bond
in every diagram. Two heavy bonds cannot share a wall in a cofacial
triple. Even with the remaining angle equal to \(\pi/2\), the sum of
three angles is at most \(\pi\), whereas the triple is spherical.

The missing triangle \(\{0,1,8\}\) requires at least one of three heavy
bonds. Its three possibilities give an eight-node contradiction.

| Initial heavy bond | Subsequent forced heavy bonds | Missing face left without a heavy bond |
| --- | --- | --- |
| \(0,1\) | \(4,13\) from \(\{0,4,13\}\) | \(\{0,13,20\}\) |
| \(0,8\) | \(4,15\) from \(\{0,4,15\}\), then \(5,19\) from \(\{0,4,5,19\}\) | \(\{0,4,19,23\}\) |
| \(1,8\) | \(7,12\) from \(\{7,8,12\}\) | \(\{8,12,22\}\) |

The checker derives conflicting pairs from the actual lists of facets at
vertices, branches over every possible heavy bond of the selected missing
face, then replays the proof tree. This gives a finite combinatorial
obstruction. A new nerve needs a
selection of heavy bonds hitting every missing face of order at least
three, with no cofacial triple containing two selected bonds. The argument
concerns each specific incidence type that contains these supports and
spherical triples.
[Eight-node proof](../../results/compact_nine_surgery_heavy_bonds_20261226.json) ·
[Heavy-bond search and exact replay](../../scripts/check_compact_nine_surgery_heavy_bonds.py)
