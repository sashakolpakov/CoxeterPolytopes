# Closing walls give simplexes with a common height

The [all-vertex LP](compact_angular_model.md) permits the triangle
count and the incidence of heavy exchanges to vary almost
independently. There is a useful geometric relation between them.

## Partition the directions

At a vertex group two edges together if the same wall enters at
their other endpoints. A pair belongs to the same group precisely
when it spans a triangle. Indeed, in the corresponding polygon
the entering wall then supports the edge between the two
neighbors. The converse follows from the three sides of a triangle.

The face \(F\) spanned by all \(a\) edges of a group is an
\(a\)-simplex. It has the original vertex and its \(a\) neighbors,
with every two adjacent. They already exhaust their degrees in
this simple face, and its graph is connected. At the other end
of any one of its edges exactly \(a-1\) other directions make
triangles with the reverse edge, since these triangles can also
be counted at the original end. Thus the same simplex is a
whole group at all its vertices. Every edge belongs to precisely
one such simplex and so does every triangle. This includes
one-dimensional groups for edges on no triangle.

Let \(R\) be the \(n-a\) walls containing \(F\), and \(S\) its
\(a+1\) side walls. Any proper subset of \(S\) meets together
with \(R\), and \(R\cup S\) does not. Choose any minimal empty
intersection inside it, once for this simplex. It consists of all
of \(S\) together with some of \(R\). The
[complete minimal intersection calculation](compact_endpoint_reach.md)
gives \(1\le a\le4\). In particular if \(a\ge3\), at most one
of its edges at a given vertex can exchange walls with a label
of at least four. Otherwise the missing side wall and two others
would have a nonspherical Gram, although these three side walls
meet. This explains why one cannot simultaneously saturate all
the short face counts and make all exchanges heavy.

There is an immediate inequality using only variables of the
parent LP. Let \(T\) count triangles with their common squared
height and let \(R_*\) count heavy exchanges with their squared
edge heights, once per orientation. Write \(m\) for the total
vertex mass. Then
\[
          9T+4R_* \ \le\
           (11\lfloor n/2\rfloor+4(n\bmod 2))m.                  \tag{1}
\]
Indeed a triangle occurs at three vertices. At a group of size
\(a\), the left side uses at most three times the number of pairs
plus four times the number of heavy exchanges, all multiplied
by the vertex mass. These coefficients are at most \(4,11,13,22\)
for \(a=1,2,3,4\). They are bounded by
\(11\lfloor a/2\rfloor+4(a\bmod 2)\), which is superadditive.
This proves (1) without any core classification beyond the bound
on the order.

Only a minimal intersection with a marked subset of sides is used
below. No diagram is prescribed for the rest of the incident
walls or for the full set of walls meeting the simplex.

## One weight for every subset

Continue to use the same heights and total mass \(M\) on the
entire chamber. For \(B\subsetneq S\), introduce the weight of
all walks on \(R\cup B\) whose visited side walls are exactly
\(B\), including \(\delta\) only if \(B\) is empty. These
[walk weights](compact_angular_walks.md) are nonnegative. For
every nonempty \(A\subseteq S\) put
\[
         Z_A=\sum_{B\subseteq S-A} w_B .
\]
Here \(Z_A\) is a **squared** height. The vertices of the
corresponding face are indexed by \(A\), each vertex being named
by its missing side. Thus \(Z_h=H_h^2\),
\(Z_{hi}=H_h^2-X_{hi}^2\) on an edge,
\(Z_{hij}\) is the common squared height on a triangle and
\(Z_S=w_\varnothing\) is that of \(F\). Each variable is summed
over occurrences of the same marked minimal intersection and
divided by \(M\). All formulas are first applied to one simplex.

The following are identities of the global marginals.
Each \(a\)-simplex contributes \(a\sum_h Z_h\) to the sum of
the vertex masses over axes, \(2\sum_{h<i}Z_{hi}\) to the
oriented edge masses and \(\sum_{h<i<j}Z_{hij}\) to the
triangles counted once. A pair with a heavy label contributes
\(2Z_{hi}\) to the heavy exchange mass. The first three totals
are \(n\), the total of the ordinary edge projections and the
total of the triangle variables. For the last, use the same
individual exchange variables as in the parent model.

## Local geometric tests

Index the vertices of the chosen minimal diagram by \(L\).
For an edge \(hi\), clear the normals indexed by
\(K=L-\{h,i\}\). With \(\mu\) the negative product of the
two exchanged normals and \(\alpha,\beta\) the two lists of
contacts with \(K\), use
\[
  q_0=\mu+\alpha^\top C_K\beta,\qquad
  d_h^2=(1-\alpha^\top C_K\alpha)^{-1},\quad
  d_i^2=(1-\beta^\top C_K\beta)^{-1},\qquad
  l_{hi}=q_0 d_h d_i .
\]
For disjoint walls use \(\mu=1\) as a lower bound. All quantities
may be rounded down. Enlarging \(K\) to the full retained set
of the edge increases these bounds by inverse positivity.
In particular the true length satisfies \(\cosh L_{hi}\ge l_{hi}\).
Adding the two distances to the edge projection yields
\(Z_h+Z_i\ge (1+l_{hi})Z_{hi}\) by the addition formulas.
The [edge inequality](compact_angular_model.md) also gives
\[
    \sum_{p,i}(H_p^2+X_i^2)/(C_{I(p)})_{ii}
              \ \ge\ \sum_{F}\sum_{h<i}2q_0 Z_{hi}.
\]
On each edge the same inequality before division gives a
second lower bound with \(l_{hi}\) in place of \(q_0\).

For a triangle \(hij\), the bond and any path from \(i\) to \(j\)
in \(L-h\) occur at its corner \(h\). The inverse correlation
there bounds the plane cosine from below. These path lengths and
angle excess charges draw on the corresponding corner totals in
the parent model, with the exact weight \(Z_{hij}\) for the
triangle. The other polygons still consume their own shares.
No assumption of a Coxeter structure on \(F\) is used.

There are three further checks with these same coordinates.

* At each edge allow \(2X_{hi} X_{ih}\) to be bounded by
  \(sX_{hi}^2+X_{ih}^2/s\) at \(s=1/2,1,2\). At a subset \(A\)
  with \(m\ge3\) vertices project the centre into their face.
  The height sum of the unit vertices measured from that
  normalized projection is \(\sum_{h\in A}\sqrt{Z_h/Z_A}\).
  Its square is at least \(m+2\sum_{h<i}\cosh L_{hi}\),
  by the reverse Lorentz Cauchy inequality applied to the
  sum of the vertices. Ordinary Cauchy therefore gives
  \(\sum_{h\in A}Z_h\ge(m+2\sum_{h<i}(l_{hi}-1)/m)Z_A\).
* Project the side normals off \(R\) and normalize. Their heights
  increase, and their negative products increase. In this frame
  \(w_i\) is the square of the projected normal height. For
  \(a\ge2\), clearing only \(L-S\) gives a lower bound \(k\)
  on the negative product of side normals \(i,j\) in \(F\).
  Inverting the pair and subtracting the two singleton
  contributions gives \(w_{ij}\ge k^2(w_i+w_j)/(1-k^2)\).
  The common base term \(Z_S\) cancels. The sum
  \(a\sum_i w_i\) thus covers all original wall squares on
  the corresponding axes. On a singleton component at the
  ambient vertex the original and projected heights agree,
  and their square is \(X_i^2\).
* At the vertex missing side \(h\), a node \(i\) of \(L-h\)
  has a compulsory rank, degree and inverse diagonal, all lower
  bounds for the corresponding ambient quantities. A heavy
  bond in its component of \(L-h\) occurs within distance
  three. Sum these tests at fixed thresholds with weights
  \(Z_{hi}\), \(Z_h-Z_{hi}\) and \(Z_{hi}\) on the heavy
  and complementary exchanges separately. A degree zero in the
  full diagram also forces degree zero in \(L-h\). The threshold
  comparisons use lower bounds for forced values and upper
  bounds for available ones. The pooled dihedral admits every
  upper threshold in the finite test.

Finally if a quadrilateral has no ambient bond between adjacent
sides, the two pairs of opposite sides cannot both be disjoint
as ambient walls, by the Lorentz signature. One pair meets and
is exchanged along two opposite edges. This accounts for four
oriented finite exchanges with squared heights at least the
height of the quadrilateral. Each oriented edge in an \(a\)-group
is on exactly \(a-1\) triangles and therefore has only \(n-a\)
other incident polygons. This gives the finite exchange
capacity used in the model.

At a vertex, the number of groups of size at least \(a\) is at
most \(\lfloor n/a\rfloor\). Weighting by \(H^2\) gives the
remaining count inequalities. We retain all rows of the
angular model and add the [weighted polygon count](compact_angular_walks.md)
as well. The scope is the two unrestricted dimensions 9 and 10.
The measured regression partitions the full chamber in dimension
eight and checks all original rows, including the positive
semidefinite extension, in the quadratic field. Certification of
the source geometry remains a separate review.
