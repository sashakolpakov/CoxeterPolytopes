# Two compact incidence types in dimension nine

## The associahedron of the dodecagon

The 54 diagonals of the convex dodecagon index the facets of its
nine-dimensional associahedron. Two walls have empty intersection
exactly when their diagonals cross. A set of noncrossing diagonals
extends to a triangulation, which defines a vertex. This is a
polytopal sphere with a minimal nonface for every crossing pair.
[Hohlweg and Lange](https://arxiv.org/abs/math/0510614)

Suppose the type has a compact hyperbolic Coxeter realization. For
each compatible pair of walls let \(x_{ab}\) be one when their
Gram entry is strictly negative, and zero when they are orthogonal.
There are 936 such variables. The following inequalities suffice.

* Given two crossing diagonal pairs \(a,b\) and \(c,d\) such that
  all four cross-pairs are compatible, their four variables have
  sum at least one. Indeed both crossing pairs are ultraparallel
  Gram blocks with a negative eigenvalue. If all four cross-pairs
  are orthogonal, the induced Gram is the orthogonal sum of these
  blocks, giving two negative eigenvalues.
* On any noncrossing set of \(k\) diagonals, the sum of the internal
  variables is at most \(k-1\). The walls meet, hence the diagram
  is elliptic. The underlying graph of every finite Coxeter diagram
  is a forest. At each wall of the set the sum of the incident
  variables is at most three, by the same finite classification.

Write \(t\) for a common lower bound on the sums in the first rule.
Each hypothetical realization supplies these inequalities with
\(t=1\). An exact positive weighted sum gives
\[
  t\leq\frac{6195952}{6351081}<1.
\]
The [sparse weights](../../results/compact_nine_associahedron_fractional_20261226.json)
use 33 square configurations and 13 triangulations. Sum all 24 polygon
symmetries of each configuration with its specified weight. Every
resulting inequality holds on the individual wall variables,
regardless of any symmetry of the geometric realization. The
[verifier](../../scripts/verify_compact_nine_associahedron_weights.py)
checks the crossings and noncrossings directly from chord endpoints.
Its [exact replay](../../results/compact_nine_associahedron_unaveraged_certificate_20261226.json)
gives a required budget of 24 against at most
\(49567616/2117027\). All residual coefficients have the correct
sign. Only forest bounds and nonnegativity enter this certificate.
This argument concerns a single combinatorial type.
The same obstruction applies to any chamber containing the same
written incidence configurations on its original facets.

## Generic four-by-four transportation polytopes

Let \(P\) be the polytope of nonnegative \(4\times4\) matrices of
given positive row and column margins \(r_i,c_j\), each side summing
to one. Assume there is no proper nonempty row and column subset with
equal margins and that all sixteen coordinate-zero sets give actual
facets. The dimension is nine. A set of coordinates cannot all be
zero precisely when it contains a rectangle \(I\times J\) with
\(r(I)+c(J)>1\). This follows by applying the network flow cut
criterion to the bipartite graph of allowed entries. In particular,
the missing faces are the inclusion-minimal such rectangles.
[De Loera and Kim](https://arxiv.org/abs/1307.0124)

Order the margins increasingly on each side, and transpose if needed
to have \(r_1<c_1\). The full first row is a missing face of size
four because each single column can carry that row. There are three
cases.

* If \(r_1+r_2<c_1\), each of the first two full rows is a missing
  face of size four. Their union contains no other minimal rectangle.
  A two-row rectangle omitting a column would need total row
  demand larger than the capacity of that column.
* If \(r_2<c_1<r_1+r_2\), the first two rows and last three columns
  form a missing rectangle of size six. Either individual row fits
  in column one. Restoring any second available column gives more
  capacity than the total of the two rows. Every proper subrectangle
  is therefore feasible.
* If \(r_1<c_1<r_2\), the bottom three cells of column one form a
  missing face of size three. Restoring any one of them gives a row
  with enough capacity to fill column one. Their union with the
  first full row contains only these two minimal rectangles. Any
  rectangle contained in the cross uses just one row or one column.
  Every competing column-one missing rectangle must contain the
  bottom three cells, since omitting any one of their rows leaves
  at least \(r_2>c_1\) available.

Generic margins exclude the equalities at the boundaries of these
cases. Compact hyperbolic Coxeter chambers have no missing face with
six facets. Two disjoint missing faces of sizes at least three and
four must have a third missing face in their union, by
Felikson–Tumarkin, Proposition 3.1, citing Esselmann's Lemma 4.7.
These facts dispose of the second case and of the first and third
cases respectively for all real margins in the stated scope.
[Felikson and Tumarkin, p. 13](https://arxiv.org/pdf/math/0510238#page=13)

The [grid computation](../../results/compact_nine_transportation_types_20261226.json)
is illustrative. It tested 17,390 pairs of sorted margins with
denominators 23 and 29. Missing-face size and the disjoint-pair
requirement alone left 95 distinct labeled complexes. The three-case
argument also accounts for these survivors. Structural zeros, other
bipartite graphs and degenerate margins are outside its hypotheses.
