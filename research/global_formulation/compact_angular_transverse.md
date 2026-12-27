# Long right corners across a simplex

These proposed LP rows use the [group simplices](compact_angular_groups.md),
their [completions](compact_angular_completion.md) and the existing
[polygon size columns](compact_angular_sizes.md). They await independent
review and give no dimension exclusion by themselves. Take any compact
hyperbolic Coxeter chamber of dimension nine or ten. The same proof
applies to the eight-dimensional control. Use all labels, one interior
centre and the original normalization throughout.

## An entering wall has to touch the simplex or its attached walls

Fix a whole group simplex of dimension \(a\ge2\). Its side walls form
a set \(S\) of \(m=a+1\le5\) elements. Write \(K\) for its \(n-a\)
retaining walls and \(p_i=K\cup(S-i)\) for the walls at its vertex
opposite side \(i\). At \(p_i\) the directions \(S-i\) form exactly
one group, acquiring \(i\). We use the whole group condition here.

Take all components of \(K\) with at least one bond to \(S\), and
let \(R\) be their union. Put \(L=S\cup R\) and \(D=K-R\). Every
wall of \(D\) is orthogonal to every wall of \(L\). The Gram of \(L\)
has one negative eigenvalue and is nonsingular. Indeed the Gram of
\(L-i\) is positive definite, while \(K\cup S\) contains a vertex
and one more wall missing that vertex, so spans the whole Lorentz
space. Its \(D\) block is positive definite. Thus the orthogonal
complement of the span of \(L\) is Euclidean of dimension \(|D|\).

Fix \(k\in D\). At \(p_i\) release \(k\) and call the entering wall
\(h_i\). It is outside \(K\cup S\) by the whole group condition.
It has a bond to some \(y\in L\). Otherwise \(D\cup\{h_i\}\) has a
singular positive semidefinite Gram, which is
[impossible by compactness](compact_angular_affine.md). In detail,
taking absolute values of kernel coefficients gives a nonnegative
null combination because off-diagonal entries are nonpositive.
Its product with an interior point is negative, so it gives a
nonzero feasible ideal ray.

Partition \(S\) by equality of the walls \(h_i\). For \(i\ne j\)
the polygon through \(p_i,p_j\) in the transverse direction \(k\)
is a quadrilateral precisely when \(i,j\) are in the same block.
If the walls agree, the two other endpoints share \(n-1\) walls
and are adjacent. Conversely the side opposite \(p_i p_j\) in
a quadrilateral supplies that common wall. A triangle is impossible
because \(k\) is outside the group. Thus every separated pair
forces a long polygon, meaning at least five sides. It gives two
**right** corners, since \(k\) and either released side belong to
different components of the respective vertex diagrams.

## How to bound the partitions from the existing records

Let \(R_u\) be the retaining nodes in the component of \(u\) on
\(K\cup\{u\}\). We have \(R=\bigcup_{u\in S}R_u\). The rooted
diagonal records give \(|R_u|\). For a connected pair the doubly
marked record has order \(2+|R_u\cup R_v|\). For a disconnected
pair the intersection is empty. Thus the overlap sizes are known.
For any spanning tree \(T\) on the sides,
\[
 |R|\le\sum_u |R_u|-\sum_{uv\in T}|R_u\cap R_v|.
\]
Each node of \(R\) contributes at least one on the right, by the
forest inequality on the sides containing it. Use a maximum-weight
tree with these overlaps as weights, and let \(t\) be the positive
part of \(n-a\) minus this upper bound. There are at least \(t\)
transverse directions in \(D\).

For every possible contact \(y\in L\) use a side \(u\) and a path
of bond labels from \(u\) to \(y\) with all nodes after \(u\) in
\(K\). For a side \(y\) take the empty path at \(u=y\). For a
retaining node take any \(u\) with \(y\in R_u\). Keep only \(u\)
and the sequence of labels, pooling all labels at least five at
five. Distinct nodes may have identical records. This can only
enlarge the set of possible blocks.

Construct a set \(E_i\) of possible records at each vertex \(p_i\).

* For \(u=i\), admit all paths on the rooted diagonal record of
  \(i\), including the empty one.
* For \(u\ne i\), use every possible labelled spherical component
  containing the marked node \(u\) at the deletion of \(i\) in the
  completion. Follow paths from \(u\) using only unmarked nodes
  after the start. Include a path, possibly empty, if attaching
  one new leaf by a simple bond at its end gives a spherical
  diagram.

Indeed in the second case the endpoint \(y\) and its entire
component are still present after releasing \(k\), since \(k\)
is in \(D\). The new wall \(h_i\) meets them all. Keep just its
bond to \(y\) and decrease it to a simple bond. Decreasing weights
preserves positive definiteness, by testing the old quadratic
form on absolute values. The same argument permits replacing
the label of an isolated dihedral component of label at least
five by five. The leaf test uses the
[spherical type list](compact_angular_extension.py) at the full
required rank. Equivalently the inverse diagonal at the contact
in the tested component must be below four.

Each block \(B_0\) of the actual partition has
\(\bigcap_{i\in B_0} E_i\ne\varnothing\). Choose one neighbor
in \(L\) of its common entering wall and one fixed path to it.
Keep all partitions with this property. These are partitions
of at most five indices. When the full intersection is nonempty,
this test gives no charge. For instance, if \(m=5\), \(R\) is
empty and no node accepts a leaf at every deletion retaining it,
the full block is impossible. The smallest split \(4+1\) then
gives at least eight directed long corners per transverse direction.
The construction also works when a retaining component is needed
to describe the simplex.

## Five linear rows

At a right corner with released walls \(j,k\) let \(H^2\) be the
squared vertex height, \(X_j^2,X_k^2\) the squared axis heights
and \(z\) the squared polygon height. As in the size model,
\[
        z=H^2-X_j^2-X_k^2,\qquad b=X_j^2+X_k^2 .
\]
The observations on long right corners used below are the sums
\(Z=\sum z,\ B_*=\sum b\), and the ordinary count \(C\) with
weight \(\delta\) per corner. We suppress the common normalization.
In the code \(Z,B_*\) are the size-five columns for path length
zero, summed over all retained component counts. The ordinary
count uses the ordered component pairs. Multiply a pair by the
product of its ranks, halving for two occurrences of the same
type, then subtract ordinary right triangle and quadrilateral
**corner** counts.

For each proper subset \(B\subset S\) and permitted partition
\(\mathcal P\), write \(i\not\sim j\) for different blocks and set
\[
 \begin{aligned}
  e_B(\mathcal P)&=\#\{(i,j):i,j\notin B,\ i\not\sim j\},\\
  x_B(\mathcal P)&=\#\{(i,j):i\notin B,\ j\in B,\ i\not\sim j\}.
 \end{aligned}
\]
Use \(e_B,x_B,v_B\) for the respective minima of
\(e_B(\mathcal P),x_B(\mathcal P),e_B(\mathcal P)+x_B(\mathcal P)\).
In particular \(v_\varnothing=e_\varnothing\). Let \(w_B\) be
the [walk weight](compact_angular_groups.md#one-weight-for-every-subset)
of the simplex for walks visiting exactly \(B\) among its sides.
The empty term includes \(\delta\). The sums on the right below
are over occurrences of whole group simplices of dimension at
least two.
\[
\begin{aligned}
  2 C &\ge \sum t e_\varnothing\,\delta,\\
  2 Z+B_* &\ge \sum t\sum_{B\subsetneq S} e_B w_B,\\
  B_* &\ge \sum t\sum_{B\subsetneq S} x_B w_B,\\
  2 Z+2 B_* &\ge \sum t\sum_{B\subsetneq S} v_B w_B,\\
  2 Z &\ge \sum t\left(e_\varnothing\delta+
                   \sum_{\varnothing\ne B\subsetneq S} e_B w_B\right).
\end{aligned}
\]

For the first four inequalities distinguish the direction \(j\)
of the simplex at \(p_i\) from the transverse direction \(k\).
Each ordered corner is used at most once, since its first
direction belongs to a unique whole group simplex. Charge the
ordered corner in turn by \(\delta,\ H^2-X_j^2,\ X_j^2,\ H^2\).
Summing over both orders of every long right corner gives the
four left sides, and all charges are nonnegative. At \(p_i\) the
walks for \(H^2\) avoid side \(i\). Those for \(H^2-X_j^2\)
also avoid \(j\), and those for \(X_j^2\) visit \(j\). This
gives the stated minima separately for each support and each
transverse direction.

For the last row charge \(z\) in each order. Any walk with
nonempty side support lies in \(L\), so it automatically avoids
the transverse wall \(k\). Thus the edge charge for this support
also contributes to \(z\). For the empty support keep only
\(\delta\), since a walk confined to retaining walls might visit
\(k\).

The [generator](compact_angular_transverse.py) uses the existing
[ordinary and base heights](compact_angular_census.md) for the
empty terms. For nonempty supports it uses the nonnegative lower
[matrix images](compact_angular_images.md) of the completion,
including the existing individual excess for any unbounded
triangle label. This preserves every earlier constraint and
requires no new columns. The fixture control reads the actual
entering walls at the transverse edges, checks the partitions
and polygon sizes, and evaluates the rows using the chamber's
common centre and its measured side matrices.
