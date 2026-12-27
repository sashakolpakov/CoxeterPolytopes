# One square class for the nearby entering walls

Use the [conjugation calculation](compact_angular_conjugates.md)
on the same chamber and [edge groups](compact_angular_separators.md).
Put \(g_h=\sinh^2 d(p,h)\) for the supporting plane of the
wall entering at vertex \(p\). Use the finite exchanges whose
contact data are available over
\(K=\mathbb Q(\sqrt2,\sqrt3,\sqrt5)\). This includes a group
of size at least two whenever every label needed in its common
projected Gram is at most six. On singleton edges with finite
exchange through label six require both rooted components to be
outside the pooled dihedral class. Larger labels, the omitted
dihedrals and all disjoint exchanges are still covered by the
parent constraints.

For the included groups with \(g_h\le1\), all signs of the
eight conjugates agree across the groups at \(p\). For
\(g_h\le9/10\) all the \(g_h\) at \(p\) have the same square
class in \(K\), meaning the ratio of any two is a square there.
Indeed each such pair meets, and \(g_hg_w\le81/100\).
If \(\sqrt{g_hg_w}\) is outside the field, the only possible
cosines have labels 8, 10 or 24. The square of the least is
\((2+\sqrt2)/4>81/100\). This proves the assertion and gives a
simple way to find the classes by taking square roots of products.

## Charging each group at most once

Use the lower images of the common simplex weights for a
nonsingleton. Every occurrence supplies one group, vertex
weight \(m=H^2\), size \(a\), and its forced rooted marks with
their \(x_i=X_i^2\). For a singleton use the common matching of
the two rooted components. A matching determines the height
when all its surviving branch sums give the same value.
If the whole row determines it, use \(z+x\) in the forward
orientation. Otherwise, for each reverse entry with that sole
partner, use \(z+y\) at the reverse end when the match determines
the forward height. This is exactly the same forward \(m\).
Likewise the reverse \(y\) is the forward \(x\).
These alternatives are disjoint. A rooted mark is charged to
a specific type only when forced. All sums have the original
common normalization.

## Vertex populations

Let \(B\) be the mass of vertices with any included group of a
given signature or square class. For a signature use the higher
cutoff, and for a square class the lower one. The total signature
mass is at most the vertex mass. Within a fixed signature the
square class masses sum to at most its mass. Among the square
classes the program only needs those with charged heights.

At every vertex the group sizes sum to \(n\). Thus the sum of
\(a m\) charged to a class is at most \(nB\), and groups of
size at least \(a\) can occur at most \(\lfloor n/a\rfloor\)
times per vertex. A group with height less than the lower bound
it imposes on all the others is unique among such groups, by
[the common height comparison](compact_angular_directions.md).

For each height value \(g\) used in a square class keep the
mass of vertices on which that value is present. Apply the
rank sum to this mass. If the pair test rejects \(g,g\),
there can be at most one group of that height. If the pair
test rejects all distinct pairs of a set of values, the sum
of their presence masses is at most \(B\). The implementation
forms such sets greedily and verifies every pair in each set.
Its correctness requires no maximality.

For an embedding \(\sigma\) put \(r_g=|\sigma(g)|/g\).
For any \(t\ge1\), assign a group a price of \(n\) if \(r_g>t\),
its size if \(1/t\le r_g\le t\), and zero otherwise. The total
price at a vertex is at most \(n\), since \(r_g r_{g'}\le1\)
for distinct groups including repetitions of the same value.
Apply these comparisons at both cutoffs.

## The same components must supply the marks

For each square class and each charged component type \(T\)
take the usual total occurrence mass \(N_T\) and energy \(E_T\)
at vertices of that class, counting all occurrences there.
They have \(0\le E_T\le N_T\le\lfloor n/|T|\rfloor B\).
The rank sum is at most \(nB\) and the energy sum at most \(B\).
Totals over the classes for \(N_T,E_T,N_T-E_T\) are bounded by
their original counterparts. If an orbit has \(a\) markings in
the component, their vertex weights and squared heights are
bounded by \(aN_T\) and \(aE_T\), respectively.

For a further energy comparison let \(K_{ij}=U_i\cdot U_j\)
be the normalized inverse Gram and \(s_i=\sum_j K_{ij}\).
Then \(\operatorname{diag}(s_i)-K\) is positive semidefinite
since its quadratic form is a sum of \(K_{ij}(v_i-v_j)^2\)
over unordered pairs. The linear map with columns
\(U_i/\sqrt{s_i}\) has operator norm at most one.
Consequently \(\sum X_i^2/s_i\) is bounded by the component
energy. Use a lower bound for \(1/s_i\), taking \(1/2\)
on the entire dihedral pool. The comparisons hold simultaneously
on the original observations, with all 26 original potentials free.
