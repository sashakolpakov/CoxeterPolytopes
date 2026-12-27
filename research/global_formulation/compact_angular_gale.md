# A graph of the omitted pairs of walls

The following construction works at every rank \(n\) of a
compact hyperbolic Coxeter chamber. Start with the \(n\)
walls at a vertex and any two other walls, and call their
union \(J\). On the \(n+2\) indices draw an edge \(ij\)
exactly when \(J-\{i,j\}\) is spherical. This is equivalent to
being the walls at a vertex \(p_{ij}\) of the chamber. Indeed
projection of an interior point onto the common perpendicular
space adds a nonnegative combination of these normals. All
other original walls have strictly negative products with
the resulting timelike vector. In particular there is no
condition on the labels of the extra two walls.

## Five indices on each side suffice

The \(n\) normals at the original vertex span its tangent
space. Either extra normal completes a basis, since its wall
misses that vertex. Thus the normals of \(J\) have a unique
linear relation up to scale,
\[
                     \sum_{i\in J} r_i n_i=0.
\]
Taking its product with \(p_{ij}\) shows that \(r_i,r_j\)
have opposite signs for each edge \(ij\). Neither coefficient
can vanish there because the other \(n\) normals are independent.
The graph is bipartite. Put \(A=\{i:r_i>0\}\),
\(B=\{i:r_i<0\}\).

Both \(A\) and \(B\) contain a minimal empty intersection.
In fact
\[
        Y=\sum_{i\in A} r_i n_i=\sum_{j\in B}(-r_j)n_j
\]
is nonzero by taking its product with an interior point.
Multiplying the two expressions gives \(Y^2\le0\).
Thus neither set is spherical. Take a minimal nonspherical
subset of each. In a compact chamber it is a Lannér diagram,
including the case of a disjoint pair, so it has at most
five nodes. If \(i\in A\) has positive degree, \(A-i\) is
spherical, as it is contained in the spherical complement of
an edge. Thus every such \(i\) belongs to the chosen minimal
subset on its side. The same holds on \(B\).

This leaves at most five indices of positive degree per side.
In dimension \(n\ge9\) at least \(n-8\) walls of \(J\) are
therefore retained at **every** represented vertex. The bound
concerns the active indices, including indices of degree one.
It does not bound the number of nonzero coefficients in the
relation.

## Reading off the groups and quadrilaterals

At \(p_{ij}\) the directions acquiring \(i\) are precisely
the other neighbors of \(j\). Indeed the vertex after releasing
such a neighbor \(k\) is \(p_{kj}\), since the two vertices
then share \(n-1\) walls. The analogous assertion holds
with \(i,j\) interchanged. Thus the sizes of these two groups
are \(\deg(j)-1,\deg(i)-1\). Either group may be empty.

Take \(k\ne i\) adjacent to \(j\) and \(l\ne j\) adjacent to
\(i\). These give two different groups at the original vertex.
The polygon shows up as the three-edge path \(k,j,i,l\).
The missing edge \(kl\) completes a four-cycle exactly when
the polygon is a quadrilateral. In fact the fourth vertex
would have to be \(p_{kl}\). This is also the
[two-wall determinant test](compact_angular_squares.md).
Every quadrilateral of the chamber arises in just one \(J\),
the union of its retaining walls and its four side walls.

Here is a version for use in an incidence LP. Write \(E_J\)
for the unordered graph edges and \(Q_J\) for the four-cycle
count. Then
\[
  \sum_J Q_J=f_{2,4},\qquad
  \sum_J\left(\sum_{ij\in E_J}(\deg i-1)(\deg j-1)-4Q_J\right)
           =\sum_{k\ge5} k f_{2,k}.
\]
Take each distinct \(J\) once. Indeed every corner of a
polygon other than a triangle gives exactly one such path
up to reversal. Its two entering walls and the old walls
determine \(J\). The right hand side counts a long polygon
once at each corner.

## A common difference on every cycle

Orient the edges from \(A\) to \(B\) and put
\(a_{ij}=-r_i\, p_{ij}\cdot n_i=r_j\,p_{ij}\cdot n_j>0\).
For any linear functional \(F\), write \(F=-z\cdot{}\)
and expand \(z=\sum t_i n_i\) on \(J\). At each edge
\[
           \frac{F(p_{ij})}{a_{ij}}
                = \frac{t_i}{r_i}-\frac{t_j}{r_j}.
\]
Changing the expansion adds the same constant to all the
quotients. In particular every alternating sum on a cycle
is zero. This is one identity in the full space, since it
holds for every \(F\). It also holds after multiplication
by any other linear observation of the same centre.
The scale \(a_{ij}\) can be computed from the two contact
records, up to a single common factor on \(J\). Starting at
one edge, the equations
\(r_j/r_i=-\sqrt{g_i/g_j}\) determine all ratios on its
connected component, where \(g_i=(-p_{ij}\cdot n_i)^2\).
A separate scaling on each component suffices for cycle tests.

The [control](../../scripts/check_compact_angular_gale.py) uses
all sets \(J\) from the measured eight-dimensional example.
It checks the sign split, the active indices, the full
vector differences, and each individual quadrilateral. The
graph identities alone do not exclude either dimension
nine or ten.
