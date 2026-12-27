# A bound from the neighbors of an omitted pair

**Proposed rows, pending independent review.** Use the existing
[face counts by partition](compact_angular_links.md) for a compact
hyperbolic Coxeter chamber. One inequality per price and exact facet
count suffices. There are no new columns. The argument applies to all
labels and all distances. It leaves the 26 feature prices free.

## Which part of the Gale argument transfers

[McLeod, version 2, §§2–4](https://arxiv.org/pdf/2608.02894v2)
uses the complements of sets of facet labels in the Gale diagram of
a simple polytope. A minimal nonface of the polar is a minimal empty
intersection of facets. In a compact Coxeter chamber each such set
has at most five walls by Lannér's classification. As emphasized in
Remark 4.3, an arbitrary facet need not itself be Coxeter.

We use the size bound on the **original** walls. We do not use the
classification of six-polytopes with ten facets, any bound on the
number of disjoint pairs in an arbitrary face, or a planar Gale diagram
for an arbitrary facet count. The short graph argument below uses one
dependence among the selected normals. The neighbor count is a proposed
consequence for the present LP.

### Exact test on the ten-wall example

[McLeod's Gale test](https://github.com/johnamcleod/10-facets-6-d-polytopes/blob/main/pipeline/utils/gale_exact.py)
compares relative interiors after separating the two signs in an
affine diagram. We can avoid choosing a chart for the
[stored six-dimensional example](../../data/known_examples/p6_10_exact_certificate.json).
Take a basis of the kernel of its ten by ten Gram matrix over
\(\mathbb Q(\sqrt5)\), using its positive crystallographic rescaling.
The rows of the resulting ten by three matrix are homogeneous Gale
vectors. Indeed the kernel consists of the relations among the
rescaled wall normals, since these span the ambient Lorentz space.

For six proposed incident walls, the four complementary rows have a
strictly positive dependence of rank three precisely when their four
alternating maximal minors are nonzero and all have the same sign.
This is the cofactor formula for the null line. The criterion is exact
here. At a vertex its negative products with the ten normals are a
nonnegative vector in the row space of the wall matrix, positive
exactly at the four omitted indices. The six incident normals are
independent, giving rank three on the complementary rows. Conversely
the positive relation yields a vector in that same row space with
the required signs. The corresponding ambient vector belongs to
the cone cut out by all chamber inequalities. In a Klein chart
compactness makes the closed affine section bounded and strictly
inside the ball. Every nonzero vector in the cone has positive chart
coordinate, since a vector with coordinate zero would give a recession
direction, and a negative one could be added to a positive interior
vector to give such a direction. Normalizing therefore gives the
required vertex.

The [control](compact_angular_gale_stars.py) compares this signed
minor test with positive definiteness of the six-wall Gram at every
choice of six indices. It then tests the counts below on that example
and on Bugaenko's eight-chamber. No uniqueness assertion enters this
test. In a larger chamber a subset of walls may omit inequalities
which truncate the cone. We use the actual vertices to build the
graphs below and require no converse Gale criterion on a truncated
list of walls.

## The graph in a face

Fix a \(d\)-face \(X\) having \(d+b\) facets, \(b\ge2\). Let \(R\)
be its \(n-d\) retaining walls and identify each facet of \(X\) with
its single further ambient wall by simplicity. Take \(d+2\) such labels
\(J\) containing all \(d\) labels at some vertex of \(X\). On \(J\)
draw the [omission graph](compact_angular_gale.md) \(H_J\). A pair
\(ij\) is an edge if \(R\cup(J-\{i,j\})\) is the wall set at a vertex
\(p_{ij}\). Equivalently it is spherical. Each distinct \(J\) is used
once, and \(R\) is fixed throughout.

The normals on \(R\cup J\) have a unique dependence up to scale.
Indeed the \(n\) normals through one vertex span its tangent space,
and either omitted normal completes a basis. In the dependence,
taking the product with \(p_{ij}\) shows that the coefficients at
\(i,j\) have opposite signs. They cannot both vanish by independence
of the remaining normals. Hence the graph is bipartite.

For any nonedge \(kl\) choose a minimal empty set \(K\) in
\(R\cup(J-\{k,l\})\). Such a set exists because \(n\) distinct
meeting walls in this simple chamber would define a vertex. Every
edge of \(H_J\) meets \(K\), since the complement of that edge
together with \(R\) is spherical. In particular the neighbors of
\(k\) and of \(l\) all belong to \(K\). If \(k,l\) have opposite
colors the two neighborhoods are disjoint. Thus
\[
              \deg k+\deg l\le |K|\le5 .                         \tag{1}
\]
The set \(K\) may use some of \(R\), which only reduces the number
of places available for the neighbors.

## One path per corner

At \(p_{ij}\) the group of directions acquiring \(i\) consists of
the labels in \(N(j)-\{i\}\). Indeed \(p_{kj}\) differs by precisely
the exchange \(k\) for \(i\). The analogous statement holds for \(j\).
Put \(a_v=\deg v-1\) at a graph vertex of positive degree. The two
group sizes at \(p_{ij}\) are \(a_j,a_i\), allowing zero if a missing
facet is reached by no edge there. Positive group sizes are at most
four by the [simplex argument](compact_angular_groups.md).

A simple three-edge path \(k,j,i,l\), counted up to reversal, chooses
one direction in each of these groups. It represents a nontriangular
corner of \(X\). Conversely that corner determines the two entering
walls, the old wall set and hence \(J\) and the path. It lies on a
quadrilateral exactly when \(kl\) is an edge, since \(p_{kl}\) then
gives the fourth vertex. Otherwise the polygon has at least five sides
and we call the corner long. Its outer labels have opposite colors,
so (1) gives
\[
                         a_k+a_l\le3.                          \tag{2}
\]
These are the sizes of the other entering groups at the two adjacent
vertices. They count even the directions outside the two groups at
the original corner.

Let \(Y_A\) count vertices of \(X\) with group-size partition \(A\)
of \(d\), and let \(Q\) count its quadrilateral faces. In sums over
\(A\), distinguish occurrences of equal parts. Set
\[
        P_A=\sum_{\{a,x\}\subset A}ax,\qquad
        P=\sum_A P_A Y_A,\qquad L=P-4Q .
\]
Here the pair sum is unordered. Thus \(P,L\) are the numbers of
all paths and of long paths respectively.

## Counting from the two ends

Let \(S\) be the sum of \(a_k+a_l\) over the paths. On the four
paths around each square the outer sums total exactly the central
sums \(a_j+a_i\), since each of the four labels is counted twice
in either sum. For any real \(h\), pay \(h\) at each square corner
and allow the positive excess over \(h\) on every path. By (2),
\[
  S\le 3L+4hQ+\sum_A Y_A E_A(h),\qquad
  E_A(h)=\sum_{\{a,x\}\subset A} ax(a+x-h)_+.                     \tag{3}
\]

For the other count put \(D_v=\sum_{u\in N(v)}a_u\). Then
\[
        S=\sum_J\sum_{v:\,a_v\ge1}
              \left(D_v^2-\sum_{u\in N(v)}a_u^2\right).           \tag{4}
\]
Indeed choose distinct ordered neighbors \(u,w\) of \(v\). There
are \(a_w\) ways to extend \(u,v,w\) by one more edge after \(w\),
each contributing \(a_u\) for its initial label. Bipartiteness
prevents returning to \(u\). The two orientations count the two
outer contributions. A degree-one \(v\) contributes zero.

For \(1\le a\le4\) use the integer
\[
       \lambda_a=\left\lfloor\frac{(a+1)(d-a)}{b-1}\right\rfloor
\]
whenever a part \(a\) occurs. Use \(D^2\ge(2\lambda_a+1)D-
\lambda_a(\lambda_a+1)\) for integers \(D\), by multiplying two
consecutive integers. At a vertex of \(X\) each occurrence of a group
of size \(a\) can be paired with any of the other \(b-1\) omitted
facets, including those reached by zero directions. This counts
incidences of a graph vertex \(v\) with \(a_v=a\) on its \(a+1\)
edges. It contributes \(b-1\) incidences, sum \(d-a\) of neighbor
sizes and sum \(\sum_{x\in A-\{a\}}x^2\) of their squares. In
particular, the constant term per graph vertex must be divided by
\(a+1\) when charged to its incidences. Formula (4) gives
\[
\begin{aligned}
  S&\ge\sum_A Y_A D_A,\\
  D_A&=\sum_{a\in A}
       \left((2\lambda_a+1)(d-a)
          -\frac{(b-1)\lambda_a(\lambda_a+1)}{a+1}
          -\sum_{x\in A-\{a\}}x^2\right).
\end{aligned}                                                     \tag{5}
\]
The notation \(A-\{a\}\) removes just the selected occurrence.

## LP row

Combine (3) and (5). For \(h=2,3,\ldots,8\) use
\[
 \boxed{\quad
     4(h-3)Q+\sum_A\big(3P_A+E_A(h)-D_A\big)Y_A\ge0 .
 \quad}                                                         \tag{6}
\]
These are all possible breakpoints of the positive parts. At \(h=2\)
the row gives an upper bound on \(Q\), and at \(h>3\) a lower bound.
Only nonredundant choices need be kept.

Sum first within an **exact** surplus class \(3\le b<d\), with
\(d\le n\). Use the columns called \(\texttt{link\_quads}\) for \(Q\)
and \(\texttt{face\_groups}\) for \(Y_A\) with the dimension, surplus
and partition suffixes in [the surplus rows](compact_angular_surplus.py).
Use the same inequalities in each [walk slice](compact_angular_weighted.md)
by summing over the \(d\)-subfaces of one supporting \(m\)-face,
\(d\le m\), then multiplying by that support's nonnegative weight.
The prefix is empty at \(m=n\) and is \(\texttt{walks\_}m\texttt{\_}\)
otherwise. Neither the total chamber nor a supporting face has a
facet-count cutoff. Do not substitute \(b=d\) into (5) for the
pooled class \(b\ge d\).

## Optional refinements

**A matching outside the two neighborhoods.** In (1), after deleting
\(N(k)\cup N(l)\), each edge of a matching in what remains requires
one further member of \(K\). Thus one may subtract the size of that
matching from the right side of (2) when local data establish it.
No such matching is assumed in (6).

**A separate price for large groups.** Let \(s(0),\ldots,s(4)\)
lie in \([0,1]\), and let \(c\) bound \(s(i)+s(j)\) for \(i+j\le3\).
Examples are \(s(i)=\mathbf1_{i\ge2}, c=1\) and
\(s(i)=\mathbf1_{i=4}, c=0\). Sum \(s(a_k)+s(a_l)\) over all
paths instead. For each selected occurrence \(a\in A\), pad the
remaining parts with zeros to a list \(B_a(A)\) of length \(b-1\).
Choose a fixed \(t_a\in[0,4]\) for each size \(a\). Replace
\(D_A,E_A(h)\) by
\[
\begin{aligned}
 D'_A &= \sum_{a\in A} a\sum_{x\in B_a(A)}
                \left(t_a s(x)-(t_a-x)_+\right),\\
 E'_A(h)&=\sum_{\{a,x\}\subset A} ax(s(a)+s(x)-h)_+ .
\end{aligned}
\]
Then \(4(h-c)Q+\sum_A(cP_A+E'_A(h)-D'_A)Y_A\ge0\).
Indeed, on an oriented edge of \(X\) of group size \(a\), the
other \(b-1\) omitted facets are the same at both ends. For each
such facet let \(x,y\) be the numbers of directions acquiring it
at the two ends. The \(x\) paths starting at the first corner with
this step contribute \(x s(y)\) at the far end, and
\(x s(y)\ge t_a s(y)-(t_a-x)_+\). Reverse all oriented edges in
the first term. The group size \(a\) is unchanged by reversal,
since the same simplex is traversed at both ends. This gives \(D'_A\)
after summing the \(a\) choices of the step. The square count works
exactly as in (3).
