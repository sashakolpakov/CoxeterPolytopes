# One inscribed ball across all rank partitions

Let \(P\) be any compact Coxeter chamber in dimension nine or ten.
The [contact argument](compact_angular_contact_floor.md) proposes
\(\rho=1/70\) as a lower bound on the squared hyperbolic sine of
the inradius. In the eight-dimensional check use \(\rho=1/232\)
from the [earlier comparison](compact_inradius_moments.md).
Both use a single incenter \(o\). The improvement and the resulting
LP constraints await independent review.

Keep every [rank partition](compact_angular_rank_parts.md), every
[ordered pair](compact_angular_rank_pairs.md) and all parent rows
including the 26 free feature prices. The [implementation](compact_angular_contact_moments.py)
allows all labels with the same pool from five on. Write
\(z=\sqrt\delta\,o\), \(f_i=-z\cdot n_i\), \(H=-z\cdot p\) at
a vertex \(p\), and \(u=\delta/H^2\). Suppress the common scaling
of the parent. The same \(u\) applies to all components of a vertex.

## A lower bound for each energy

The contact estimate gives \(f_i f_j\ge\rho\delta\), also for
\(i=j\). For any irreducible component \(T\) with Gram matrix \(G\)
and \(C=G^{-1}\), the energy \(E=f^\top C f\) is therefore at least
\(\rho\delta\,\mathbf1^\top C\mathbf1\) by inverse positivity.
This last matrix sum is at least \(|T|^2\). Indeed
\(\mathbf1^\top G\mathbf1\le1\) since a connected graph on \(|T|\)
nodes has at least \(|T|-1\) edges with contact at least \(1/2\).
Apply Cauchy–Schwarz with \(G\) and \(C\).

Let \(a_T\) be \(\rho\) times the greater of \(|T|^2\) and the
earlier downward bound for the matrix sum, obtained by dividing
the previous energy floor by \(1/232\). In a pooled dihedral the
sum is \(2/(1-\cos(\pi/m))\), increasing with the label. Set
\(p_r=\min_{|T|=r}a_T\). Then \(E\ge a_T\delta\). For a partition
\(L\) let \(b=1+\sum_{r\in L}p_r\), counting parts with multiplicity.
At a marked occurrence of type \(T\) one can take
\(B=b-p_{|T|}+a_T\). Orthogonality gives
\[
 H^2=\delta+\sum E,\qquad H^2\ge b\delta,\qquad
 H^2\ge B\delta\quad\text{at a marked occurrence}.
\]

## Inverse heights

Use the following sums in each partition, first over vertices
and then over occurrences of each type.

| Column | Summand |
|---|---|
| \(M\) | \(H^2\) |
| \(D\) | \(\delta\) |
| \(Z\) | \(u\delta\) |
| \(A\) at an occurrence | \(E\) |
| \(R\) at an occurrence | \(uE\) |

Only \(Z,R\) require additional columns. The new rows follow from
\[
 D\ge B Z,\qquad Z-2tD+t^2 M\ge0\quad(t=j/8,\ 1\le j\le7),
\]
with \(b\) in place of \(B\) for vertex sums. The square is
\(H^2(u-t)^2\) before summation. At marked occurrences also use
\[
 A\ge a_T D,\qquad R\ge a_T Z,\qquad
 A-a_T D\ge B(R-a_T Z).
\]
The last row sums \((1-Bu)(E-a_T\delta)\ge0\).
The complementary energy \(H^2-E\) is at least \(h\delta\),
where \(h=B-a_T\). The same argument gives
\[
D-R\ge hZ,\qquad M-A-hD\ge B(D-R-hZ).
\]
Adding the upper comparisons recovers \(M-2BD+B^2 Z\ge0\).
Within a fixed partition, summing \(Z\) over all occurrences
of rank \(r\) gives the vertex \(Z\) times the multiplicity of
\(r\). Also \(\sum_T R_T=D-Z\) with vertex totals on the right.
Summing over partitions recovers the [inverse moments](compact_angular_transport_pairs.md)
for each type and the original inverse vertex moment \(\theta\).

## Other observations of the same walls

Use \(f_i f_j\ge\rho\delta\) on each component wall product by
component count. Multiplying first by \(u\) gives the same comparison
for its inverse moment. There are no individual wall products to
recover in the dihedral pool. On any ordered pair of distinct
occurrences bound the first energy by \(a_T\delta\) from below.
After both marks, each remaining part of rank \(r\) contributes
at least \(p_r\delta\) to the corresponding residual energy.

At a released node \(i\), the squared axis \(X_i^2\) equals the
energy lost by removing that node. This is the block inverse
identity for \(C\). Subtract at least the sum of the new floors
of the components left in \(T-i\) from \(E\) for an upper bound.
For a lower bound use the [coefficient comparison](compact_angular_rank_parts.md#energy-and-the-incenter)
for one axis, or their sum over a marked component in an ordered
pair. Its constant term comes from a nonnegative linear combination
of products \(f_i f_j\), so multiply the old rounded-down offset
by \(232\rho\). The energy coefficient is unchanged. At the other
endpoint the reversed squared axis is at least \(\rho\delta\).
Indeed \((Cf)_i^2/C_{ii}\ge C_{ii} f_i^2\) by entrywise positivity,
and \(C_{ii}\ge1\) by a scalar Schur complement. Sum over all nodes
for the reversed observation on an ordered pair.

The example check measures the inverse heights from the actual
incenter, component energies and both ends of each edge. Its
wall normals have squared length two. The code divides each raw
wall product by two and uses the inverse of the raw Gram matrix
for the energies. It tests all rows in the example field. This
does not test the higher-dimensional contact bound or prove
infeasibility in either target dimension.
