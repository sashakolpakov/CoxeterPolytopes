# A lower bound on the second difference without a facet cutoff

**Proposed LP rows, pending independent review of the proof and its
inputs.** For any \(d\)-face \(X\) of a compact hyperbolic Coxeter
chamber in dimensions eight through ten, including the chamber itself,
the proposed inequalities are
\[
\begin{array}{rll}
d=8  &202g_2(X)&\ge 23g_1(X)+279,\\
d=9  &367g_2(X)&\ge 57g_1(X)+840,\\
d=10 &449g_2(X)&\ge 84g_1(X)+1364 .
\end{array}                                                     \tag{1}
\]
The argument assigns independent affine stresses to disjoint facets.
The number of stresses that can be distinguished at one facet is
bounded below using its own second difference. This gives a positive
lower slope in the [unbounded class](compact_angular_pooled_growth.md)
even on directions with zero face count. It does not settle feasibility
or exclude either open dimension.

## Separating the contributions of disjoint facets

Use the boundary \(\Delta\) of the simplicial polar of \(X\) in a
bounded affine chart. Write \(m,e\) for its vertex and edge counts.
Its graph joins the facets of \(X\) that meet. A vertex \(v\)
represents a facet \(Y\) of \(X\), of which the polar boundary is
\(\operatorname{lk}v\). The number \(\ell_v\) of facets of \(Y\)
is the degree of \(v\). The [face identities](compact_angular_links.md#the-same-count-in-each-face)
give
\[
 m=d+1+g_1(X),\qquad e=dm-\tbinom{d+1}2+g_2(X).
\]
In particular a face of dimension \(a\) with \(a+b\) facets has
\(g_2=\binom b2-D\), where \(D\) counts its disjoint facet pairs.
All links used here have missing faces of dimension at most four by
the [original-wall argument](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).
Proper faces need no Coxeter structure.

Use a generic placement \(p\) of the vertices of \(\Delta\) in
\(\mathbb R^d\). The entries of \(p\) can be taken algebraically
independent over \(\mathbb Q\). A quadratic affine stress is a
symmetric matrix \(A\) with zero entries on distinct nonadjacent
labels and with \(A\mathbf1=Ap=0\). Here the points are the rows
of \(p\). Equivalently \(x^tAx\) is an affine 2-stress as in
[Novik and Zheng, Definition 3.1 and Theorem 3.2](https://arxiv.org/pdf/2604.16905#page=7).
The space has dimension \(g_2(X)\). The same statement applies to
each link in its own generic placement and dimension.

For \(Y\) at \(v\), lift stresses of the link to stresses supported
on the closed star of \(v\). Write \(r_v\) for the dimension of the
space of their rows at \(v\), restricted to columns other than \(v\).
For pairwise disjoint facets the corresponding projected ranks add,
\[
                 g_2(X)\ \ge\ \sum_{v\in I} r_v .              \tag{2}
\]
Indeed select stresses with independent rows at each chosen label.
All stresses from the other chosen stars vanish on that label.
Moreover the lift embeds the entire link stress space. For two
disjoint facets \(Y,Z\) at \(v,w\) one may therefore use
\[
                 g_2(X)\ \ge\ g_2(Y)+r_w .                   \tag{3}
\]
First inspect the row at \(w\), then use independence in the full
lift from \(Y\). This is a refinement of the independent-set method
in [Novik and Zheng, Proposition 3.6 and §5](https://arxiv.org/pdf/2604.16905#page=9).

## How many rows a facet supplies

Put \(s=g_2(Y)\). We prove
\[
                  s\ \le\ \binom{r_v+1}2 .                   \tag{4}
\]
When \(s>1\), every facet of \(Y\) has positive second difference
and \(Y\) has a disjoint pair of facets, the inequality is strict.

Translate \(p(v)\) to zero and write each other point in the star
as \(b_j(q_j,1)\). The coordinates of the \(q_j\) and the nonzero
\(b_j\) are again algebraically independent, by the invertible
rational coordinate change after translation. Let \(U\) be the
space of quadratic stress matrices of \(\operatorname{lk}v\) at
\(q\), of dimension \(s\). Set \(x_j=1/b_j\) and \(D=\operatorname{diag}(x)\).
For \(A\in U\) the lifted matrix in the order \(v,\operatorname{lk}v\)
is
\[
              \begin{pmatrix}
                  x^t A x & -x^t A D\\
                  -D A x  & D A D
              \end{pmatrix}.
\]
Its required zeros and kernel follow from \(A\mathbf1=Aq=0\).
Extend it by zeros to all vertices. The lift is injective, and
\(r=r_v=\dim Ux\). The space \(U\) has a basis over the field of
the \(q_j\), so \(x\) attains the maximum evaluation rank and any
nonzero quadratic form from such a basis is nonzero at \(x\).

Suppose \(s>0\). Set \(L=Ux\) and \(K=\{A\in U:Ax=0\}\). Every
\(A\in K\) maps into \(L\). Indeed take \(A_1,\ldots,A_r\in U\)
whose evaluations at \(x\) are independent. For an arbitrary \(y\)
the vectors \(A_j(x+ty)\) stay independent for small \(t\).
By maximality their span contains \(A(x+ty)=tAy\). Letting
\(t\to0\) gives \(Ay\in L\). Symmetry gives \(Ay\perp x\) as well.
Since \(x^tBx\ne0\) for some \(B\in U\), the space
\(L_0=L\cap x^\perp\) has dimension \(r-1\). Thus
\[
           s-r=\dim K\le\dim\operatorname{Sym}^2(L_0)
                         =\tbinom r2 ,
\]
where these are symmetric matrices with image in \(L_0\).
This proves (4), including the trivial \(s=0\) case.

For strictness suppose equality holds and \(u,w\) are disjoint
facets of \(Y\). Then \(zz^t\in K\) for every \(z\in L_0\), so
\(z_u z_w=0\). A vector space cannot be covered by two proper
linear subspaces. After exchanging \(u,w\) we have \(z_u=0\)
throughout \(L_0\). On \(U\) the functionals \(A\mapsto (Ax)_u\)
and \(A\mapsto x^tAx\) are therefore proportional. By genericity
the corresponding two-by-two minors for a basis of \(U\) vanish
as polynomial identities in \(x\). Thus for all \(A,B\in U\),
with \(Q_A(x)=x^tAx\),
\[
              Q_B\,\partial_u Q_A-Q_A\,\partial_u Q_B=0 .
\]
There is a \(B\in U\) with \(B_{uu}\ne0\). Indeed repeat the
displayed lift inside \(\operatorname{lk}v\) at \(u\), starting
from a nonzero stress of its link, which exists by the positive
second difference assumption. The new upper left entry is nonzero
by genericity. Now \(Q_A/Q_B\) is independent of \(x_u\), and
taking \(x_u\) to infinity with other variables fixed gives the
constant \(A_{uu}/B_{uu}\). It follows that \(s=1\), as required.

## The ranks in dimensions eight through ten

Every face of dimension at least six has \(g_2\ge1\).
In dimensions at least seven a face with at least three more
facets than its dimension has \(g_2\ge2\), by
[the missing-face and equality tests](compact_angular_links.md#the-same-count-in-each-face).
The following lower bounds on \(r_v\) suffice.

| \(d\) | smallest \(\ell_v\) | rank there | rank for larger \(\ell_v\) |
|---:|---:|---:|---:|
| 8 | 9 | 1 | 2 |
| 9 | 11 | 2 | 3 |
| 10 | 13 | 3 | 4 |

The smallest counts follow from
[the simplex product and surplus restrictions](compact_angular_surplus.md).
The first row now follows from (4). The facets at the minimum in
this row are seven-dimensional products \(\Delta^4\times\Delta^3\).
Such products are [pairwise disjoint](compact_angular_product_counts.md#products-are-pairwise-disjoint).

For the second row let \(Y\) be an eight-face with \(8+b\) facets.
If \(g_2(Y)=2\), (3) in \(Y\) shows every facet of \(Y\) in a
disjoint pair has second difference one, hence is a product with
nine facets. There is a disjoint pair since \(b\ge3\).
Each such product is disjoint from \(b-2\) other facets. All
products are pairwise disjoint, so the entire graph of disjoint
pairs consists of a clique on \(b-1\) labels and isolated vertices.
Thus \(2=\binom b2-\binom{b-1}2=b-1\). For \(b\ge4\) we have
\(g_2(Y)\ge3\), and equality requires a disjoint pair. The strict
case of (4) then gives \(r_v\ge3\). For \(b=3\) the bound \(r_v\ge2\)
follows directly. These eleven-sided eight-faces are the
[marks](compact_angular_disjoint_child.md#counting-the-marked-facets),
again pairwise disjoint.

For the last row take any nine-face \(Y\). If it has a mark,
it contains four pairwise disjoint facets by the
[three-vertex construction](compact_angular_disjoint_child.md#why-sixteen-does-not-suffice).
Thus \(g_2(Y)\ge8\) by (2). With a disjoint pair and no marks,
(2) gives \(g_2(Y)\ge6\), and equality invokes strictness in (4).
With no disjoint pair, \(g_2(Y)=\binom{\ell_v-9}2\ge6\), with
equality only at thirteen facets. Conversely at thirteen facets
there are [no disjoint pairs](compact_angular_disjoint_child.md#consequences-for-the-existing-counts).
This proves the table.

## Counting the ranks with random priorities

Call the minimum-degree vertices in the table exceptional, meaning
exactly the indicated degree even if the graph has larger minimum
degree. Give each exceptional vertex rate \(\lambda\), all others
rate one. Use independent exponential clocks with those rates.
The probability that a vertex rings before all its neighbors is
its rate divided by the total rate in its closed neighborhood, by
integrating the exponential densities. Such vertices form an
independent set. Use (2) and average, with the slight enlargement
for dimension ten given below.

| \(d\) | exceptional degree \(a\) | \(\lambda\) | ordinary rank \(R\) | \(q\) |
|---:|---:|---:|---:|---:|
| 8 | 9 | 3 | 2 | 20 |
| 9 | 11 | 2 | 3 | 19 |
| 10 | 13 | 2 | 4 | 21 |

For an ordinary vertex of degree \(\ell\) with \(k\) exceptional
neighbors the expected rank multiplied by \(q^2\) is at least
\[
       \frac{Rq^2}{\ell+1+(\lambda-1)k}
       \ \ge\ R(2q-\ell-1)-R(\lambda-1)k .
\]
This uses \((q-t)^2\ge0\) at the positive denominator \(t\).
We charge the last term to the exceptional neighbors.

In dimensions eight and nine the exceptional vertices are pairwise
nonadjacent. Each contributes at least
\((R-1)\lambda q^2/(\lambda+a)\), enough for its own
\(R(2q-a-1)\) and all \(R(\lambda-1)a\) charges. The comparisons
are \(100\ge96\) and \(1444/13\ge111\).

In dimension ten the closed neighborhood of an exceptional vertex
is a clique on fourteen vertices, since all its sides meet pairwise.
Adjacent exceptional vertices therefore have identical closed
neighborhoods. Group them by this neighborhood, letting \(p\)
denote the number in one group. When a group member is first in
the neighborhood, we may use the incident rows at **all** \(p\)
members. No selected vertex outside this group can be adjacent to
any of these members, as it would also be adjacent to the first.

For \(p=1\) use rank three. For \(p\ge2\) use rank at least four.
Indeed the space of affine dependencies of the fourteen points
in dimension ten has dimension three. Symmetric matrices supported
on the clique with image in this space form six independent
stresses. Requiring rows zero at two specified members leaves only
the symmetric matrices on the one-dimensional space of dependencies
of the other twelve points. Thus the joint row projection has rank
at least five. Diagonal entries are determined by the other entries
of their rows. This choice of stresses is supported on the same
closed neighborhood, so the independence argument of (2) still
applies to all selected groups and ordinary vertices.

The selection probability for the group is \(2p/(14+p)\).
Each member has \(14-p\) ordinary neighbors. After division by
\(p\), the required comparison is
\[
         \frac{2r q^2}{14+p}\ge4(2q-p).
\]
For \(p=1\), \(r=3\) gives \(2646/15\ge164\). For \(p\ge2\)
use \(r=4\) and \((14+p)(42-p)\le28^2\).

Summing gives \(q^2g_2(X)\ge R((2q-1)m-2e)\). Substitution yields
\[
       (q^2+2R)g_2(X)\ge
           R\big((2q-2d-1)m+d(d+1)\big),
\]
which is (1).

## LP coordinates and scope

For every support dimension \(M\ge d\) and every permitted surplus
class \(b\ge3\), use the three entries
\(\mathtt{class\_key}(n,M,d,b,i)\), \(i=0,1,2\), from
[the count interface](compact_angular_near_walls.py).
Multiply each constant in (1) by \(G_0\), and use
\(G_1=(b-1)G_0\) in exact classes \(b<d\). In the pooled class
\(b=d\) retain the actual \(G_1\). The same
[nonnegative support weight](compact_angular_weighted.md#what-weight-to-use)
multiplies every term for a face before summation. No group or
clock variables enter the LP. All label and distance classes and
the 26 free feature prices are unchanged.

The eight-dimensional control has \(g_1=g_2=2\), giving
\(404\ge325\) in its only eight-face. This arithmetic is a check
of the proposed formula only. In the pooled class (1) rules out
\(G_0=G_2=0<G_1\). It permits \(G_0=0\) with positive \(G_1,G_2\).
An exact LP replay and independent source review would still be
needed to assess its effect on the compact bound.
