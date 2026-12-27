# Building a nine-dimensional face lattice from a lower-dimensional polytope

Given a simple polytope \(Q\), replace its facet \(i\) by a block \(B_i\)
of \(s_i\ge1\) facets. The multiwedge is a simple polytope in dimension
\(\dim Q+\sum_i(s_i-1)\). Its missing faces are the unions of the whole
blocks of missing faces of \(Q\). Thus even before any dihedral angle is
chosen, the construction specifies every vertex, every disjoint pair,
and exactly where the Lannér diagrams have to occur.
[Simplicial wedge and minimal nonfaces, Choi–Park](https://arxiv.org/pdf/1507.08306#page=4) ·
[Coxeter realization criterion, Alexandrov, Proposition 2.7](https://arxiv.org/pdf/2203.07248#page=5)

## Polygon bases

Seven wedges over a polygon give dimension nine. The resulting face lattice
cannot be realized by a compact hyperbolic Coxeter polytope. The argument
allows every assignment of angles and distances.

First, a seven-dimensional product of positive-dimensional simplices cannot
itself be a compact hyperbolic Coxeter polytope. Four or more factors would
require a cube by Alexandrov's Theorem B, and Coxeter cubes have dimension
at most five. At most three factors give at most ten facets, excluded in
dimension seven by the simplex, \(d+2\) and \(d+3\) classifications.
Consequently if a ridge of a compact nine-polytope is combinatorially such a
product, its dihedral label is at most three. In fact a label \(m\ge4\)
would make its defining subdiagram \(I_2(m)\), to which the Coxeter face
theorem applies.
[Alexandrov](https://arxiv.org/abs/2203.07248) ·
[Jacquemet–Tschantz](https://arxiv.org/abs/1803.10462) ·
[Tumarkin, p. 32](https://arxiv.org/pdf/math/0406226#page=32) ·
[Coxeter face theorem, Proposition 1.10](https://arxiv.org/pdf/math/0510238#page=5)

Over an original polygon side \(i\), imposing **all** members of its block
gives a product of simplices. To see this directly from the missing faces,
each block from a nonneighbor becomes one missing face in the link of
\(B_i\), and the union of the two neighboring blocks is the last missing
face. Singleton missing faces here just discard the corresponding vertices
of the link. The other missing faces partition its vertices, the dual
description of a product of simplices. This applies to polygons with at
least four sides. A singleton old side therefore gives a facet all of whose
ridges are products of simplices; a doubled side has a product of simplices
as the common ridge of its two members.

For a singleton side and a nonneighbor doubled side, the three walls
form a missing face. The preceding paragraph shows that all three labels
are at most three. Such a triangle cannot be Lannér. Indeed its Gram
matrix is \(I-C\) for a nonnegative symmetric matrix \(C\) with row
sums at most one. Thus each singleton must be adjacent to every double.

We can assume the polygon has at least seven sides: fewer give at most
\(d+4\) facets, excluded in dimension nine by the low-facet
classifications. Nonneighbor sizes obey \(s_i+s_j\le5\), the maximal
order of a Lannér diagram. No block has size five or more. A block of
size four forces all other nonsingletons to be among its two neighbors,
whose sizes sum to at most five. This allows at most six total wedges.
There are at most two size-three blocks, and two must be adjacent.
Accordingly the seven increments require seven doubles, one triple and
five doubles, or two triples and three doubles. A singleton would have
to neighbor at least three doubles, which is impossible.
[Low-facet classification](https://arxiv.org/abs/math/0510238) ·
[Lannér diagrams, Table 3](https://arxiv.org/pdf/2203.07248#page=4)

The sole case with seven or more sides and no singleton is a heptagon
with all seven sides doubled. There are fourteen nonadjacent pairs of
blocks. Each such pair gives a connected rank-four Lannér diagram.
If just one bond runs between the blocks, their two internal bonds must
both be simple by the ridge argument. The diagram is the chain
\([3,m,3]\), where its determinant \(9/16-\cos^2(\pi/m)<0\) and its
spherical proper triples force \(m=5\). These single-bond pairs are a
matching: if two used the same block, take both members of that block
and the attached member in each other block. This is a face, since it
contains only one complete block. Its connected diagram would have two
bonds labeled five, impossible for a spherical diagram. Hence at least
\(2\cdot14-3=25\) bonds join distinct blocks. Choose one random member
of each block independently and uniformly. Every choice is a face with
a seven-node spherical diagram, hence a forest with at most six bonds.
Each cross-bond survives with probability \(1/4\). The total number of
cross-bonds is therefore at most 24, a contradiction.

## Dodecahedral bases

Six wedges over the dodecahedron give 18 facets in dimension nine.
Its dual icosahedron is flag, so all missing faces are precisely the
unions of blocks at pairs of nonadjacent nodes. At the base vertex
indexed by an icosahedral triangle \(T\), use every facet in each block
in \(T\) and omit one facet of every other block independently. This
gives \(\prod_{j\notin T}s_j\) vertices of the multiwedge.

For a singleton \(u\), every nonadjacent nonsingleton block must attach
to \(u\) by at least one nonright bond because their full union is
Lannér. Choosing one attached wall per such block and \(u\) gives a
face. A spherical diagram has maximum degree three. If there are three
target blocks, each nonright contact from \(u\) to them must be simple
since a spherical component with a degree-three node is simply laced.
If a target double belongs to a missing face of size four or five,
its internal bond has label at most five by the Lannér list. Both of
its walls must then be joined to \(u\): with only one simple contact
the required triple would be spherical. For any two such doubles, a
cross-bond between their members would give a three-cycle through \(u\)
on a face. These two blocks must therefore be adjacent in the base.

The [seed checker](../../scripts/screen_compact_nine_dodecahedron_wedges.py)
applies these tests, the missing-face order bound, and the classification
with at most one disjoint pair to all six-wedge multiplicities. The
icosahedral automorphisms allow reusing the same test throughout each
orbit. Any surviving multiplicity still requires a consistent set of
dihedral labels and a single Gram matrix.
[Unique disjoint-pair theorem](https://arxiv.org/abs/0706.3964)

Of the 12,376 multiplicities, 950 passed those tests, giving 13 orbits.
For each orbit the local label program imposed a Lannér diagram on every
missing face and spherical vertex restrictions. It reported infeasibility
for all 13. There was no labeling left for a distance calculation. The
retained solver reports have no independently checked unsatisfiability
proof; the family is a computational search result.
[Multiplicity census](../../results/compact_nine_dodecahedron_wedges_20261226.json) ·
[First label problem](../../results/compact_nine_wedge_orbit0_labels_20261226.json) ·
[Other twelve label problems](../../results/compact_nine_dodecahedron_remaining_local_labels_20261226.json)
