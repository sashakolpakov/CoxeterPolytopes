# One system of face counts for the volume and polygon tests

The [angle sums](compact_angular_curvature.md) involve ordinary
counts, including the number of polygons counted just once.
The [angular LP](compact_angular_model.md) instead starts with
vertices, simplex groups and corners. Here is a linear map
that keeps these measurements consistent.

Fix a compact chamber in dimension nine or ten with arbitrary
meeting labels and distances. Use the original angular measure,
including its common interior centre. Multiply all ordinary
counts by the same factor \(\delta/\sum H_p^2\) with any
overall scaling of the parent measure. The description
suppresses that factor. Every group, face and vertex used
below is an actual incidence before summation. No rank-one
constraint is inferred on the averaged data.

## Counts after deleting walls

At rank \(r\), count faces of codimension \(r\). Keep their
number \(S_r\), the numbers \(M_{r,D}\) of occurrences of
the spherical component \(D\) in their retaining sets, and
the numbers \(P_{r,D,T}\) of ordered pairs of **distinct**
occurrences. Use every irreducible of available rank.
Split the dihedral tail as in the angle sum. An occurrence
of a label at least six is isolated wherever both its walls
survive. Use the same split when deleting the other walls.
At vertices the observations sum back to the [parent census](compact_angular_census.md).
In particular \(S_n=\sigma\) in the original units. At every
rank
\[
  \sum_D |D|M_{r,D}=r S_r,\qquad
  \sum_T |T|P_{r,D,T}=(r-|D|)M_{r,D}.
\]

For any \(s\ge r\), delete \(s-r\) walls from a retaining
set of size \(s\). This is exactly the list of incident
faces of codimension \(r\) containing the original face.
Fix any one of three nonnegative weights on the new set,
namely one, a component count, or an ordered pair count.
All totals of these weights are linear in \(S_s,M_s,P_s\).
For a single occurrence, retain \(a\) nodes inside its
original component \(D\). Enumerate all such subsets in
that irreducible and use multiplicity
\(\binom{s-|D|}{r-a}\) outside it. Use the same rule for
two occurrences from one component. For two different
original components \(D,T\), retaining \(a,b\) nodes there,
use \(\binom{s-|D|-|T|}{r-a-b}\). Coefficients with indices
out of range vanish. This calculation requires no list of
vertex forests.

## The same count in each face

Write \(d=n-r\). For any \(d\)-face \(F\), let \(f_k\)
be the number of its \(k\)-faces, including \(f_d=1\).
Define \(h_j,g_j\) by
\[
   f_k=\sum_{j=k}^d\binom jk h_j,\qquad
   g_0=h_0=1,\quad g_j=h_j-h_{j-1}\quad(1\le j\le d/2).
\]
The \(h_j\) count the vertices with \(j\) outgoing edges in
a generic linear orientation in the Klein model. Each face
has just one minimum. Reversing the orientation gives
\(h_j=h_{d-j}\). The numbers \(g_j\) are those of the dual
simplicial sphere by the usual \(h\)-vector formula.
For each of the three weights, the sum of its product with
\(f_k\) over these \(F\)'s is exactly the preceding deletion
count at \(s=n-k\). Invert the binomial transform and impose
all the following inequalities on the corresponding totals.

* The \(g_j\) are nonnegative. When \(d-j\ge4\) and \(j\ge1\)
  use \(g_j\ge1\). Indeed every missing face of the dual
  sphere has dimension at most four. In the full chamber
  this follows from the Lannér bound. In a face use the
  retaining walls and the walls of a minimal missing set
  in that face. An ambient minimal empty subset inside this
  union must contain every member of the missing set.
  This proves the assertion without assuming the face is
  a Coxeter chamber.
* Write \(d+b\) for the number of facets of \(F\).
  Then \(g_1=b-1\) when \(d\ge2\). At any vertex the
  outgoing edges fall into [groups of size at most four](compact_angular_groups.md)
  by their common new facet. In a subface simply restrict
  these groups. Different new facets stay distinct since
  a facet of a face is labelled by a unique additional wall
  by simplicity. Their number is at most \(b\). Thus
  \(g_1\ge\lceil d/4\rceil-1\).
* For \(d\ge7,\ b\ge3\), use \(g_2\ge2\). If \(g_2=1\),
  the dual sphere would be the join of two simplex boundaries
  or of a cycle with the boundary of a \((d-2)\)-simplex.
  The first case has \(b=2\). The other has a missing face
  of dimension \(d-2>4\). At \(d\ge9\) the bound is therefore
  unconditional. For fixed \(b\) we also have
  \(g_j\le\binom{b+j-2}{j}\), by counting the monomials
  of degree \(j\) on \(b-1\) variables.

The inputs here are the \(g\)-theorem, its consequence for
missing faces and the Nevo–Novinsky classification, in
[Novik and Zheng, §2.3–2.4, Theorems 2.2–2.5](https://arxiv.org/pdf/2604.16905#page=5).
The lower bounds use these results on the boundary of the
ordinary polar of each simple face.

## Corners and groups

For polygons retain the number with each possible number
\(c\) of retaining components. Their first two factorial
moments in \(c\) are exactly the component and pair counts
at rank \(n-2\). With the extra weight given by the number
of corners, use instead the two deletions at vertices.
The earlier triangle and quadrilateral counts in each
class are available by dividing the corresponding corner
counts by three and four. Every remaining polygon has
at least five sides.

A vertex of the chamber has a partition of \(n\) by its
group sizes. With the component count fixed, record the mass
on each size partition. Its multiplicities of parts of sizes
two, three and four must agree with the existing simplex
measure, counting each vertex of the simplex. For a partition
\(\lambda\) and dimension \(d\), keep \(j_i\) directions
from each part, with \(\sum_i j_i=d\). The induced partition
after dropping zeros occurs
\(\prod_i\binom{\lambda_i}{j_i}\) times. This counts exactly
the vertices of \(d\)-faces by their restricted groups.

For \(3\le d\le n\), split the \(d\)-faces by
\(\min(b,d)\). The case \(b=1\) is a simplex. For \(b=2\)
the face is combinatorially a product of two simplices.
Indeed the \(d+2\) vertices of its simplicial polar have
one affine dependence, up to scale. No coefficient can
vanish, since the remaining \(d+1\) points would lie in a
supporting hyperplane, contradicting simpliciality.
Both signs occur at least twice by extremality. A facet
omits exactly two vertices of opposite signs. To see the
converse, evaluate a linear affine equation through the
remaining \(d\) vertices on the dependence. The two omitted
vertices lie strictly on the same side if their coefficients
have opposite signs. This gives the claimed product by duality.
Both dimensions in the product are at most four, since
each factor at a vertex is one group. For product dimensions
\(a_i\), use the \(h\)-polynomial
\(\prod_i(1+x+\cdots+x^{a_i})\), obtained by multiplying
the face polynomials and translating the variable by one.
Two factors give \(\binom{a_1+1}2\binom{a_2+1}2\) quadrilaterals.

In all remaining classes keep the sums of the \(g_j\)
and the vertex counts by restricted size partition. Use
only partitions with between two and \(b\) parts. A single
part would make the entire face a simplex. At each vertex
of partition \(\lambda\) the number of incident triangles
is \(\sum_i\binom{\lambda_i}2\), since two directions span
a triangle precisely when their new facets coincide.
Write \(v,T,Q\) for the resulting counts of vertices,
triangles and quadrilaterals within a class. Every polygon
uses a different facet for each side and has \(d-2\)
retaining facets. Thus, for fixed \(b\),
\[
  5(f_2-T-Q)\ \le\ \binom d2v-3T-4Q\
       \le\ (b+2)(f_2-T-Q).
\]
Drop the right inequality for the pooled class \(b\ge d\).
Across these classes sum the \(h\)-vectors to the totals
from deletion. Sum the quadrilaterals to
\(\binom{n-2}{d-2}\) times their ambient count.
These are common incidences of the same polygon table.

The [module](compact_angular_links.py) adds the first
four degrees of the [angle identity](compact_angular_curvature.md#the-global-rows)
to these counts. The comparisons use no upper cutoff on
facet count. They do not require that the unbounded label
limit be a possible label in a compact chamber. A successful
measured check only tests the lift. Geometric review is pending.
