# Polar comparison on the group simplexes

For dimensions nine and ten retain the complete
[angle and distance model](compact_angular_perspective.md).
Apply the [labelled incidence inequalities](compact_angular_incidence.md)
and the [two-edge condition](compact_angular_turn.md) to the
same observations. There is one more comparison on each
[group simplex](compact_angular_groups.md). It uses only its
existing weights.

## Distances inside a simplex face

Fix a subset \(J\) of at least three vertices of the simplex.
Let \(z=Z_J\) be the common **squared** height of its span.
We continue to name the vertices by their missing side wall.
Use the unit outward normals of the simplex face within its
span, obtained by projecting off all the retaining normals
and normalizing. Denote their Gram by \(G\) and the negatives
of their products with the projected centre by \(b_i\).
These numbers are nonnegative. Within this span the normals
are a basis, since the simplex is compact and nondegenerate.
Projection off a single normal gives the squared side heights
\[
                 b_i^2=Z_{J-\{i\}}-z .
\]
Expansion of the centre in the basis gives
\[
                        z=-b^\top G^{-1} b .
\]
Each column of the dual basis is a negative multiple of the
unit timelike vector of the corresponding vertex. It follows
that every entry of \(G^{-1}\) is negative.

## Clearing only the marked core

Keep just the chosen minimal empty intersection, with all its
nodes except \(J\) retained. Round the negatives of the original
products down and project off these retained nodes. The
negatives of the normalized products, rounded down once more,
give \(k_{ij}\). By inverse positivity they are lower bounds on
the actual negatives of products. Indeed clearing more retaining
normals adds nonnegative terms to the negative mixed product
and decreases the two squared norms. Write \(G_0\) for the
matrix with diagonal one and off-diagonal \(-k_{ij}\).
The inverse calculation checks the signs of all pivots
(positive except the final negative one) and the strict positivity
of \(M=-G_0^{-1}\) in rational arithmetic for every input.
Now
\[
           G^{-1}-G_0^{-1}=G^{-1}(G_0-G)G_0^{-1}\ \ge\ 0
\]
entrywise. This gives \(z\le b^\top M b\). Thus every vector
\(t>0\) supplies a linear inequality
\[
           z\ \le\ \sum_{i\in J}\frac{(Mt)_i}{t_i} b_i^2
\]
by applying \(2b_ib_j\le(t_j/t_i)b_i^2+(t_i/t_j)b_j^2\).
We use constant weights and rational approximations to the
reciprocal square roots of the diagonal of \(M\).

There is a second upper bound on the cross terms. Put
\(c_{ij}=Z_{J-\{i,j\}}-z-b_i^2-b_j^2\).
Inverting the two-normal Gram with actual negative product
\(k'\ge k=k_{ij}\) gives
\[
 c_{ij}=\frac{(k')^2(b_i^2+b_j^2)+2k'b_ib_j}{1-(k')^2}.
\]
This is nonnegative and increasing in \(k'\). For \(k>0\)
use \(2b_i b_j\le (1-k^2)c_{ij}/k-k(b_i^2+b_j^2)\) in
the bound on \(z\). For \(k=0\) use the equal-weight bound.
All coefficient roundings are outward on nonnegative quantities.
The argument uses the same centre on all subfaces. It does not
presuppose that any of those faces is a Coxeter chamber.

## Scope and verification

The [driver](../../scripts/run_compact_angular_polar.py)
uses the complete minimal intersections with all side markings
and the entire finite component schema including the dihedral
tail. Each inequality holds at a single incidence or follows by
summing the indicated common marginals. No forest or face type
is selected by numerical support. The local regression uses all
328 oriented edges and all 1,148 polygon corners of the compact
eight-dimensional example and checks the scalar constraints
and the inherited matrix blocks in the quadratic field. The
regression tests implementation. Geometric review remains pending.
