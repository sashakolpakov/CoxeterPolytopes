# Short edges force a product of simplices

Let \(p\) be any vertex of a compact Coxeter chamber. Write
\(I\) for the walls through \(p\) and \(U_i\) for their outward
unit dual vectors. Thus \(-U_i\) is the unit tangent of the
edge releasing \(i\). Use the **full** length of that edge and
write
\[
       t_i=\tanh L_i,\quad y_i=t_i^2,\quad K_{ij}=U_i\cdot U_j .
\]
Fix a nonempty set \(S\subseteq I\). In its face \(F\), the walls
retained throughout are \(I-S\). Partition \(S\) according to
the wall reached at the other end of each edge. Denote the
parts by \(J_1,\ldots,J_b\) and their arriving walls by
\(h_1,\ldots,h_b\). These walls are distinct by definition.

**Claim.** If
\[
                   A(S)=\sum_{j=1}^b\max_{i\in J_j}y_i\le1 ,
                                                               \tag{1}
\]
then \(F\) is combinatorially the product of simplices of
dimensions \(|J_1|,\ldots,|J_b|\). This works at every rank,
including equality, without an assumption about which labels
occur. In particular three axes with different arriving walls give a cube
under (1). Two groups of sizes two and one give a triangular prism.

## The key comparison

A partial selection \(C\subseteq S\) takes at most one index from
each group. We show that we may replace all the walls indexed by
\(C\) by the corresponding arriving walls at once.
Start with \(d=0\). For each \(i\in C\), in any order, put
\[
             d\ \longleftarrow\ d+[t_i-d\cdot U_i]_+U_i .
\]
The inner products with all the \(U_j\) can only increase.
An active step adds \(t_i^2-(d_{\rm old}\cdot U_i)^2\) to the
squared norm. Thus the result is a nonnegative combination of
the selected duals and satisfies
\[
     d\cdot U_i\ge t_i\quad(i\in C),\qquad
     \|d\|^2\le\sum_{i\in C} y_i\le A(S).
\]
The vector \(p-d\) is future causal and perpendicular to all
retained walls \(I-C\). For a selected edge \(i\), write
\(n_{h}=s p-v\) for the arriving unit normal. Here \(s>0\),
\(v\) is a nonnegative linear combination of the old duals
and \(v\cdot U_i=s/t_i\). Every
\(K_{\ell j}-K_{\ell i}K_{ij}\) is nonnegative, by eliminating
the dual \(i\) from its Gram. Indeed the residuals are the duals
of the other old normals, with positive rescalings.
Consequently \(v\cdot d\ge(v\cdot U_i)(U_i\cdot d)\ge s\).
The selected normal therefore has **nonnegative** product
with \(p-d\).

If the proposed set of \(n\) normals were not spherical, its
Gram would have an eigenvector with nonnegative entries and
eigenvalue at most zero. To see this take absolute values in the
Rayleigh quotient of the least eigenvalue. The combination of
the normals with these coefficients is future causal, since it
has nonpositive square and negative product with an interior
point. If it were null it would have zero product with each
normal in the set and nonpositive product with every other wall.
This would contradict compactness. If it were timelike it would
have strictly negative product with \(p-d\), also impossible.
The use of \(p-d\) here is only a separation argument. It is not
claimed to represent a point of the polytope.

Thus the proposed normals have positive definite Gram. Projection
of an interior point off their span adds a nonnegative combination
of these normals, so every other wall inequality remains strict.
We obtain a vertex. In each set \(J_j\cup\{h_j\}\) the choice
amounts to omitting exactly one wall. Distinct choices yield
distinct vertices by simplicity. Changing one omission gives
an edge, since the two vertices have \(n-1\) walls in common.
These neighbors already account for all \(|S|\) edges in \(F\)
at each of the constructed vertices. The graph of a convex
polytope is connected. Hence these are all its vertices, and
their wall incidences give the claimed product.

## Height of the same face

Use the [common projection](compact_all_vertices.md) of an interior
centre \(z\), writing \(H_p=-z\cdot p\) and \(Z_F\) for its height
on \(F\). For every set \(S\), whether or not (1) holds,
\[
                      [1-A(S)]_+ H_p^2\le Z_F^2.              \tag{2}
\]
Indeed, take any point of \(F\) in Klein coordinates \(p-x\),
where \(x=\sum_{i\in S}c_i U_i\) and \(c_i\ge0\) by the original
wall inequalities. For an arriving wall \(h\) on the group \(J\)
the same inequalities give
\[
             \sum_{i\in J}c_i/t_i\le v\cdot x/s\le1.
\]
The residual inequality above also gives \(U_i\cdot x\le t_i\)
for every \(i\in J\). Hence
\[
       \|x\|^2\le\sum_{i\in S}c_i t_i
                \le\sum_J\left(\max_{i\in J}t_i^2\right)
                                      \sum_{i\in J}c_i/t_i
                \le A(S).
\]
The projected centre belongs to \(F\), by the projection
argument using all other walls. Its squared displacement
is \(1-Z_F^2/H_p^2\). This proves (2) directly.

## An optional stronger test

One may use the maximum, over all nonempty partial selections
\(C\), of the quotients
\[
              B_C=\max_{\lambda\ge0,\ \lambda\ne0}
              \frac{(\sum_{i\in C}t_i\lambda_i)^2}
                   {\lambda^\top K_C\lambda}
                  \le \sum_{i\in C}y_i .
\]
The inequality follows by Cauchy and nonnegativity of the
off-diagonal entries of \(K\). Instead of updating \(d\)
one coordinate at a time, maximize
\(2\sum t_i\lambda_i-\|\sum\lambda_i U_i\|^2\)
over \(\lambda\ge0\). A maximum exists by positive definiteness,
and its value is \(B_C\) by optimizing the scale.
First derivatives give \(d\cdot U_i\ge t_i\), with equality
on every active coordinate. Thus the maximizing \(d\) has
\(\|d\|^2=B_C\). The same separation proves the product if
\(\max_C B_C\le1\). In that case every vertex of \(F\) is
given by a partial selection \(C\); its displacement has
coefficients \(c_i=0\) outside \(C\). Thus
\(\|x\|^2\le\sum_{i\in C}c_i t_i\le\|x\|\sqrt{B_C}\).
Convexity in the Klein model extends the maximum bound to all
of \(F\). Consequently (2) also holds with this smaller price.

## Saving one linear term on every edge of a forest

For any forest on \(S\), write \(k=K_{ij}\) on its edge \(ij\).
A second upper bound on every \(B_C\) is
\[
 \sum_{i\in S} y_i-\sum_{ij}
          \frac{2k t_i t_j-k^2(y_i+y_j)}{1-k^2}.              \tag{5}
\]
Every summand being subtracted is at least
\[
 \begin{cases}
   k^2                         &\text{for different arriving walls},\\
   k^2\max(y_i,y_j)             &\text{for the same arriving wall}.
 \end{cases}                                                     \tag{6}
\]
In particular \(k^2(y_i+y_j)/2\) works without testing the walls.
The minimum of (1) and any of these bounds can be used in (2)
and in the product test.

For the proof put \(B_C\le B_S\), allowing all indices in the
quotient, with multipliers still nonnegative. The residual inequality
\(K_{ij}\ge K_{il}K_{lj}\) shows that \(K\) dominates the product
of correlations along each path in the forest. Take zero between
trees. This gives an entrywise smaller Gram \(D\) with diagonal one.
Indeed give each root an independent unit coordinate and each child
the vector \(k\) times its parent plus \(\sqrt{1-k^2}\) times
a fresh unit coordinate. The resulting vectors are independent
and have Gram \(D\). Thus the denominator can only decrease in
passing to \(D\), since the multipliers are nonnegative. Allowing
all real multipliers now gives the upper bound
\[
   t^\top D^{-1}t=\sum_{\text{roots }i} y_i+
                     \sum_{i\to j}\frac{(t_j-k t_i)^2}{1-k^2}.
\]
This identity follows by undoing the triangular change of
coordinates above. Expansion gives (5).

For distinct arriving walls \(P=t_it_j\ge k\) by the
[plane comparison](compact_angular_speed.md). Since
\(y_i+y_j\le1+P^2\), subtracting \(k^2\) from the summand
in (5) leaves numerator at least
\(k(P-k)(2-k(P+k))\ge0\). For a common wall and \(t_i\ge t_j\),
the residual inequality gives \(s/t_i\ge k s/t_j\).
Thus \(k t_i\le t_j\le t_i\). The summand increases in
\(t_j\) on this interval and starts at \(k^2 y_i\).
This proves (6).

For example take within each occurrence the subtree of the
original bonds with both ends in \(S\). Each original bond
then contributes on \(\binom{n-2}{|S|-2}\) subsets.
In the absence of a common arriving wall subtract its full
\(k^2\) on each of them. Exceptions are precisely the triangles
on this pair of directions, counted in the same incidences.
Another choice uses the paths in the original component that
have no other selected internal node. They give a tree on
the selected nodes, except possibly for one triangle at a
fork. In that case remove any one edge of the triangle.
No enumeration of forests of incident components is required.

A convenient version uses a forest on the **groups** instead.
On each of its edges between \(J_a,J_b\) put
\[
                    m_{ab}=\min_{i\in J_a,j\in J_b} K_{ij}^2 .
\]
Then subtract \(\sum m_{ab}\) directly from \(A(S)\).
In fact any partial selection extends to one mark per group
by adjoining indices with multiplier zero. Use the same forest
on these representatives in (5) and apply the first case of
(6). This gives both deductions, without identifying the
largest mark. One may take a maximum weight forest on the
groups using only these lower weights.

## Counting the bonds visible on the face

Let \(N(p,S)\) count pairs in \(S\) joined by a path of bonds
at \(p\) whose internal nodes are in \(I-S\). It counts precisely
the nonorthogonal pairs of facet normals at \(p\) after projecting
off \(I-S\). Indeed the new negative product is the old one
plus a nonnegative mixed term through the inverse Gram on
\(I-S\). This term is positive exactly for a path with
nonempty interior there.

For \(k=|S|\ge2\), write \(a_j=|J_j|\). Use the price
\[
 L(a)=\sum_j\frac{a_j(a_j-1)}{a_j+1}
       +\sum_{j<l}\frac{a_j a_l}{(a_j+1)(a_l+1)} .             \tag{3}
\]
On a product face the average value of \(N\) over the vertices
is at least \(L(a)\). To see this, consider the projected unit
facet normals in the span of the face. They have pairwise
nonpositive products by inverse positivity. In each factor
group of \(a_j+1\) facets their Gram has every proper principal
submatrix positive definite. The full Gram cannot be positive
definite, since these facets have empty intersection. A singular
positive semidefinite matrix is also impossible. Indeed the
nonnegative combination from the least eigenvalue would give a
feasible ideal ray in the compact face. In particular the group
has a connected graph of negative products and its span contains
a timelike vector.

There are at least \(a_j\) bonds within that group. Each is
seen at proportion \((a_j-1)/(a_j+1)\) of the vertices since
one facet is missing. Every two groups have a bond between them,
since two timelike vectors cannot be perpendicular. Such a bond
is seen at proportion \(a_j a_l/((a_j+1)(a_l+1))\).
These facts prove (3) by counting. In this argument the facet
groups on a product are intrinsic. They are exactly its minimal
empty sets of facets. At every vertex its outgoing edges in one
factor acquire the one missing facet of that group.

A direct LP inequality, with either all faces of a given rank or
any class fixed by their retained walls, is therefore
\[
   \sum_{p,S} L(a)\,[1-A(S)]_+ H_p^2
                         \ \le\ \sum_{p,S} N(p,S)\, Z_F^2 .       \tag{4}
\]
Indeed nonproducts contribute zero on the left. On each product
use (2) at every corner and the average just proved. One may
lower \(L(a)\) to the minimum over positive parts of total \(k\),
and replace \(A(S)\) by the larger \(\sum_{i\in S} y_i\).
This gives rows linear in the original observations. No choice
of the largest speed in a group is needed in this last version.

## How to sum without a list of vertices

At a fixed number of components let \(m\) be the total of the
vertex squares. On an occurrence \(T\), write \(e_T=f_T^\top C_T f_T\).
Fix a subset \(U\) of that occurrence, with \(o=n-|T|\) and
\(\ell=k-|U|\) in \([0,o]\). Its pairs visible after projection
are found by taking the path in \(T\); write their number as
\(N_T(U)\). Its contribution to the right side, before summing
over occurrences, is at most
\[
 N_T(U)\binom{o}{\ell}\left(
 H_p^2-e_T+e_{T-U}-\frac{\ell}{o}\sum_{D\ne T}e_D\right).
\]
Take \(\ell/o=0\) when \(o=0\). The inequality follows from the
[walk expansion](compact_angular_walks.md). A nonempty walk
outside \(T\) must avoid the deleted nodes, so its survival
fraction is at most \(1-\ell/o\), just by testing its first node.
The last sum is the existing ordered-pair observation. The
dihedral with unbounded labels contributes only when \(U=T\),
with \(e_{T-U}=0\).

After lowering the price and dropping the positive part, the
unrestricted demand in (4) divided by the minimum price is at
least
\[
    \binom nk\sum_p H_p^2-\binom{n-1}{k-1}\sum_{p,i}H_p^2 y_i .
\]
The positive part can be kept separately in each class of
vertices, before adding. This works even when the class is
not constant on a face because each such lower estimate
concerns only a part of the left side. The sum in (4) itself
must still use every corner on each included face.

The [measured test](../../scripts/check_compact_angular_product.py)
uses every face and every vertex of the eight-dimensional example.
It constructs the predicted vertices by their omissions and
compares them directly with the face, independently of the
angle count. The proof and the use of the estimates in higher
dimensions remain subject to independent review.
