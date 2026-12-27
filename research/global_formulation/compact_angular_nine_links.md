# Counting eight-faces with 64 vertices inside one nine-face

A nine-face with thirteen facets has **at least 96 vertices**.
The proof uses how pairs of disjoint facets in one eight-face
appear in its neighbors. It applies to every such face of the
compact chambers under consideration. We do not assume that those
faces are Coxeter.

## The pairs seen from one facet

Let \(X\) be a nine-face with thirteen facets \(Y_i\). The
[disjoint-pair bound](compact_angular_disjoint_child.md#consequences-for-the-existing-counts)
says these facets meet pairwise. Each has twelve facets labeled
by the other indices. Draw a triple \(ijk\) when the corresponding
three facets have empty intersection. The degree \(d_i\) in this
system of triples is precisely the number of disjoint pairs of
facets in \(Y_i\).

The [facet counts](compact_angular_facet_transfer.md) give
\[
 d_i\le2,\qquad
 v(Y_i)\ge 67,66,64\quad\text{for }d_i=0,1,2
 \quad\text{respectively}.
\]
Write \(a=g_3(X)\). The same counts give
\[
           a\ge4,\qquad \sum_i d_i=30-3a\le18 .
\]
If the two pairs at \(i\) share label \(j\), the seven-face
\(Y_i\cap Y_j\) has nine facets. It is a product
\(\Delta^4\times\Delta^3\). Conversely every such product in \(X\)
gives this pattern at both its labels.

There is at most one such product in \(X\). Indeed, suppose it
has labels \(i,j\) and its two disjoint neighbors in \(Y_i\) have
labels \(b,c\). Then each of \(i,j\) occurs only in the triples
\(ijb,ijc\). A second product cannot share either label. Neither
\(b\) nor \(c\) can be a label of the second product, since each
would then belong to at least three triples. Thus both labels
of the second product are sides of the first. Any two sides of
this product intersect. This contradicts
[disjointness of distinct products](compact_angular_product_counts.md#products-are-pairwise-disjoint).

## Two disjoint pairs with four different labels

Suppose now \(v(Y_i)=64\) and its pairs use four different labels
\(b,c,d,e\), paired as \(bc,de\). Each end has ten sides, hence
[at least 32 vertices](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions).
Each pair covers the vertices, making \(Y_i\) a prism. In that
prism the other pair consists of the two interval products of
disjoint facets of the base. They again cover the vertices.
Thus \(Y_i\) has the face lattice of two intervals times a
six-face with eight sides and sixteen vertices. The latter is
\(\Delta^3\times\Delta^3\) by the two-simplex-factor classification.

For every label \(j\) outside \(i,b,c,d,e\), the intersection
\(Y_i\cap Y_j\) consequently has just the two disjoint pairs
\(bc,de\). Indeed it replaces one of the three-simplex factors
by a triangle. No triple contains \(i,j\). Hence every pair at
\(j\) consists of two labels other than \(i\), both present on
the intersection, and stays disjoint there. Only \(bc,de\)
are possible. Each pair can occur at most once more, since its
labels have degree at most two. Both cannot recur, even at
different labels, since this would give two products in \(X\).
The eight indices outside \(i,b,c,d,e\) therefore have combined
degree at most one. The other five contribute at most ten.
The degree sum is a multiple of three, so
\[
       \sum_i d_i\le9,\qquad a\ge7 .
\]
In particular there are at most four indices of degree two in
this case.

### There is at most one such prism

Suppose another facet has 64 vertices and two disjoint pairs
on four different labels. It must have index in \(b,c,d,e\)
since those outside the five indices have combined degree at
most one. Take it to be \(b\). One pair at \(b\) is \(ic\).
Its other pair cannot use a label \(j\) outside the five, since
the pair seen at \(j\) would then contain \(b\) but not \(c\).
Thus the three triples are \(ibc,ide,bde\), exhausting the
degree budget. This forces \(a=7\). Macaulay gives
\(g_4(X)\le\binom54+\binom43=9\) from
\(7=\binom43+\binom32\). Therefore
\[
          v(X)=70+4a+2g_4(X)\le116 .
\]

The two prisms meet in a facet with 32 vertices. The product
\(Y_d\cap Y_e\) is disjoint from both and has 20 vertices.
Their union already has \(64+64-32+20=116\) vertices.
In this product choose a vertex off the side with label \(c\).
Its seven other incident labels besides \(d,e\) all lie outside
\(i,b,c,d,e\). The edge in \(X\) releasing \(d\) leaves the
product and keeps all seven of these labels. But each prism
vertex has exactly six such labels, since it retains the prism
label and one from each of the two pairs. This contradicts the
cover of the vertices.

## Counting vertices

Let \(q\) count the facets of size 64 with four different labels
in the preceding argument. Then \(3q\le a-4\), whether or not
there is such a facet. There are at most two facets containing
a product, and if \(q>0\) all facets of size 64 together number
at most four. Thus at most four facets in all have 64 vertices.
Each other facet has at least \(67-d_i\) vertices. We obtain
\[
  9v(X)=\sum_i v(Y_i)\ge 13\cdot67-18-4=849.
\]
The degree sum in dimension nine makes the vertex count even,
which proves the claim.

## Common counts and the joint lift

The [rows](compact_angular_nine_links.py) use each supporting
\(m\)-face with its [original walk weight](compact_angular_weighted.md).
This includes the ordinary count at \(m=n\). On its eight-faces
of surplus four let \(G_j\) denote the sums of \(g_j\), \(V\) the
vertex sum, \(D=6G_0-G_2\) the disjoint-pair sum, and \(A\) the
existing count of those containing a product. Add one count \(Q\)
of eight-faces of size 64 whose two pairs use four labels.
For each support dimension impose
\[
       2(Q+A)\le D,\qquad V\ge 67G_0-D-Q-A .
\]
The counts in the first inequality are disjoint and each consumes
two pairs. For the second use the vertex estimates above.
For \(m\ge9\), each eight-face in the support has \(m-8\)
nine-dimensional parents there. On the nine-faces with thirteen
facets, write \(N,T\) for the sums of \(g_0,g_3\). Let \(B\)
count all facets of all remaining nine-faces, counting incidences.
The bounds on \(q\) and on products give
\[
3(m-8)Q\le T-4N+3B,\qquad (m-8)A\le2N+B .
\]
We also impose the 96-vertex bound on this class. Every count
uses the weight of the support before summing. All measurements
refer to the same collection of faces.

The joint extension in dimensions nine and ten uses every parent
row and all 26 free feature prices. Use the same chamber, all
original wall labels, one incenter and the same edge lengths for
the [small faces](compact_angular_small_facets.md),
[active ridges](compact_angular_active_loads.md),
[facet transfer](compact_angular_facet_transfer.md),
[area and perimeter](compact_angular_isoperimetry.md) and
[reversals](compact_angular_reversal_costs.md). Each proof specifies
its own pointwise identities or incidence sums. There is no
assumption of independence between counts. The control in dimension
eight has one eight-face of surplus three, so it checks zero in
the new class. The higher-dimensional arguments need independent
review.
