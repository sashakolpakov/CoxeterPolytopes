# Which entering walls can meet?

Use the [old roots and one closing wall for each group](compact_angular_directions.md).
All assertions are local at a vertex. There is no arithmeticity
hypothesis on the reflection group. In particular no field
assumption is made about products between disjoint walls.

## A conjugation inequality

Let \(p\) be the vertex, \(I\) its walls, \(G\) their positive
definite Gram matrix of outward unit normals and \(C=G^{-1}\).
For each wall \(h\) entering along an edge put
\[
  u_h=(-n_i\cdot n_h)_{i\in I},\qquad
  g_h=(-p\cdot n_h)^2=\sinh^2 d(p,h)=u_h^\top C u_h-1>0 .
\]
Here the distance is to the supporting hyperplane. The last
identity follows by expressing the unit normal in the basis
of \(p\) and the old normals. For two different entering walls put
\(\alpha=u_h^\top C u_w\ge0\). Their product satisfies
\[
         \sqrt{g_h g_w}=\alpha+\mu,\qquad
         \mu=-n_h\cdot n_w\ge0.                              \tag{1}
\]
Consequently \(g_h g_w\le1\) forces the walls to meet.
If \(h,w\) do not meet, their two directions cannot bound
a quadrilateral, since its fourth vertex would lie on both.

Suppose \(h,w\) meet and all their contacts with \(I\) are finite.
Every entry of \(G,u_h,u_w\) and \(\mu\) belongs to a real
cyclotomic field. For every embedding \(\sigma\) one has
\(|\sigma(\cos(\pi/m))|\le\cos(\pi/m)\) since the conjugates come
from units modulo \(2m\). Write \(G=1-B\). Then \(B\) is
nonnegative and has spectral radius below one, by positive
definiteness and the Perron theorem. The series for \(C\) gives
\(|\sigma(C_{ij})|\le C_{ij}\) term by term. Squaring (1)
and applying the triangle inequality gives
\[
                0<\sigma(g_h)\sigma(g_w)\le g_h g_w.          \tag{2}
\]
In particular the signs must agree. Among groups with finite
contacts and \(g_h\le1\) at most one can have
\(|\sigma(g_h)|>g_h\) for a fixed embedding.
All the groups use the same old Gram.

## The stronger test over a small field

For labels at most six all the entries above except possibly
\(\mu\) belong to \(K=\mathbb Q(\sqrt2,\sqrt3,\sqrt5)\).
This assertion needs the label restriction only on the actual
contacts and the old components they touch. All other components
cancel. In the basis consisting of the eight square roots of
the divisors of thirty, every coefficient of \(\alpha\)
is nonnegative. Indeed all the finite contact cosines used
have nonnegative coefficients. Products preserve this property.
For the series giving the inverse, apply the same convergence
estimate at all eight embeddings and use the linear inverse of
their evaluation matrix. This proves coefficientwise convergence.

Write \(\beta=\sqrt{g_hg_w}\). If \(\beta\notin K\) and (1)
holds for a meeting pair, the quadratic conjugation fixing \(K\)
sends \(\mu=\beta-\alpha\) to \(-\beta-\alpha\). The absolute
value inequality for \(\mu\) forces \(\alpha=0\). Thus either

* \(\beta\in K\), the cosine \(\mu\in K\), and all coefficients
  of \(\beta-\mu\) are nonnegative, or
* \(\beta\notin K\) and \(g_hg_w=\mu^2\in K\).

The equality \(\alpha=0\) holds precisely when the two sets
of old components touched by the walls are disjoint. This
follows from strict inverse positivity on each component.

For completeness, if \(\cos(2\pi/k)\in K\), the Galois group
of the real cyclotomic subfield has exponent dividing two.
Therefore every unit modulo \(k\) has square \(1\) or \(-1\).
For an odd prime divisor \(\ell\), the cyclic group of units
modulo \(\ell^a\) has at most four elements, since each element
has fourth power one. This leaves \(3,5\) to exponent at most
one. The factor sixteen is impossible since \(3^2\) is neither
sign modulo sixteen. If five divides \(k\), a square can be
\(-1\) modulo five and \(1\) modulo the coprime part, so that
part divides two. Hence \(k\mid24\) or \(k\mid10\).
Using \(k=2m\) for \(\mu\) and \(k=m\) for \(\mu^2\), the cosine
list is \(2,3,4,5,6,12\) and the square list adds \(8,10,24\).
This argument allows arbitrary labels between the two new walls.

## Computing the common heights

On a [group simplex](compact_angular_completion.md) the rooted
tree carried by a diagonal entry gives the inverse of that
diagonal after projection. For a nonzero off-diagonal take
the two-by-two principal inverse on the two marked nodes of
the doubly marked tree and invert it. The mixed entry is the
desired projected entry. Thus the tree labels yield the precise
matrix \(A\) in \(K\) except for the unrestricted tail. Use
\(g_h=-1/(A^{-1})_{hh}\).

On an edge in no triangle the
[common branch comparison](compact_angular_common.md)
gives the mixed term \(q\) after projection. If \(a,b\)
are the inverse diagonals at the old and new marked nodes then
\(g_h=a q^2-1/b\). Repeat the partial matching sum with exact
entries in \(K\), retaining every match that gives the recorded
lower and upper rounding keys and matched multiplicities.
When the exchange is dotted, has an unbounded label, or uses
a pooled dihedral at either end this extra test can be omitted.
These omissions leave the complete preceding domain available.

All calculations use rational basis coefficients. To decide if
\(a\) has a square root in a quadratic extension with positive
generator \(\sqrt d\), write a putative root \(x+y\sqrt d\).
Then \(x^2\) is half the sum or difference of the constant part
of \(a\) and a square root of its relative norm. If the radical
part is nonzero this determines \(y\) from \(x\). If zero, one
of \(x,y\) vanishes. Applying the rule down to rational squares
covers both choices at every step. The [checker](../../scripts/check_compact_angular_conjugates.py)
verifies the measured heights in dimension eight and tests the
necessary pair rules on all available entering pairs there.
The counts of algebraically compatible pairs concern a superset
of the possible geometry.
