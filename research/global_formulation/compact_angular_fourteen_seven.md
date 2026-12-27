# Seven facets in a five-dimensional section

**Proposed lemma, pending independent review.** In a compact hyperbolic
Coxeter nine-chamber \(P\) with fourteen facets, every \(H_4\) or
\(F_4\) subdiagram has at most two neighbours. Its five-dimensional
section therefore has at least eight facets. We use the
[matching with at most three disjoint pairs](compact_angular_facet_transfer.md#nine-faces-and-the-overlap-of-two-small-facets)
and the [endpoint lemma](compact_angular_fourteen_endpoints.md).
We also use [Burcroff, Lemma 10.10](https://arxiv.org/pdf/2201.03437#page=42)
for the absence of missing triples and the upper bound five on labels
of meeting walls. All these hypotheses refer to the whole chamber.

## The section and its two ends

Let \(S\) have type \(H_4\) or \(F_4\). A neighbour is any wall outside
\(S\) with a nonzero product with a member of \(S\), including a dotted
contact. Neither type admits a connected spherical extension, so every
neighbour is bad. By the [ambient intersection test](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls)
the facets of the section \(P(S)\) are precisely the remaining walls
perpendicular to \(S\). They keep their original unit normals in
\(S^\perp\). This gives a compact Coxeter five-chamber, and any set of
its side labels meets there exactly when it meets in \(P\).

Suppose \(S\) has at least three neighbours. There are at most
\(14-4-3=7\) sides in \(P(S)\). Six sides would give a forbidden
five-simplex by the five-wall bound. Thus there are seven sides and
exactly three neighbours. A simple five-polytope with seven sides is
a [product of two simplices](compact_angular_sections8.md#small-chamber-bounds-used-below).
The product of a triangle and a tetrahedron has a missing triple.
Hence \(P(S)\) is a prism over a four-simplex.

Denote the two ends by \(A,A'\) and the other five walls by \(M\).
Use the wall names also for their outward unit normals. The ends are
disjoint in \(P\), and \(M\) is an ambient Lannér diagram. Each end
meets every proper subset of \(M\). At least one end must have a
bond into \(M\), since two timelike spans cannot be orthogonal.
For any contacted node of \(M\) the largest inverse diagonal on its
proper subdiagrams is strictly below four, by the Schur complement
with that end and the minimum bond cosine \(1/2\).

The [five-node calculation](compact_angular_surplus.md#two-small-gram-calculations)
leaves a unique possible node \(U\) and two shapes. On the path
\(5,3,3,3\) it is the end opposite the five. On the five-cycle with
one double bond it is opposite that bond. Thus \(S'=M-\{U\}\) is
\(H_4\) or \(F_4\), respectively. Both ends are perpendicular to
\(S\) and \(S'\). By the endpoint lemma, exchanging the ends if needed,
\[
       h=-A\cdot U=1/2,\qquad \ell=-A'\cdot U\in\{0,1/2\}.
\]

## The two blocks and the Lorentz plane

The ambient space is the orthogonal sum of the spans of \(S,S'\)
and the Lorentz plane of \(A,A'\). Put \(t=-A\cdot A'>1\).
For a wall \(C\) outside these blocks and ends, put
\(a=-A\cdot C,\ b=-A'\cdot C\). Inverting the plane Gram gives
\[
 \|C_S\|^2+\|C_{S'}\|^2=1+f(a,b),\qquad
 f(a,b)=\frac{a^2+2tab+b^2}{t^2-1}.                         \tag{1}
\]
Here subscripts denote orthogonal projections.

For either spherical block \(B\) the squared projection is
\(q^\top G_B^{-1}q\), where \(q_i=-C\cdot B_i\ge0\).
Every nonzero projection of an outside wall has square at least
two. Indeed the [least inverse diagonal of \(H_4\)](compact_angular_fourteen_endpoints.md#three-neighbours-cannot-fit)
is \(4\phi^2\), where \(\phi=(1+\sqrt5)/2\), and each nonzero
contact is at least \(1/2\). For \(F_4\) the inverse diagonals in
path order are \(4,12,12,4\), with inverse entry \(2\sqrt2\)
between the two ends, by path cofactors. The inverse has positive
entries. Two contacts, an internal contact or a bond of label at
least four therefore suffice. A lone simple contact at an end would
give square one and a positive semidefinite singular Gram on the
block with the outside wall, impossible by compactness.

Apply (1) to \(U\). It is perpendicular to \(S\), and touches
the last node of \(H_4\) or both ends of \(F_4\) by simple bonds.
Its squared projection on \(S'\) is therefore \(\phi^2\) or
\(2+\sqrt2\), respectively. In particular
\[
           f(h,\ell)=r,\qquad
           r=\begin{cases}
               \phi& S'=H_4,\\
               1+\sqrt2& S'=F_4 .
             \end{cases}                                    \tag{2}
\]

## Each neighbour forces a further disjoint pair

Take any of the three neighbours \(C\) of \(S\). If it is disjoint
from a wall of \(S\cup S'\), record that pair. Otherwise it meets
every wall of these blocks. It meets both ends by the matching,
so \(a,b\in\{0,1/2\}\) by the endpoint lemma. All its contacts on
the two blocks belong to \(K=\mathbb Q(\sqrt2,\sqrt5)\) by the
label bound. Thus the left side of (1) lies in \(K\), and is at
least two since \(C\) touches \(S\).

We claim that \((a,b)\) is a permutation of \((h,\ell)\).
The zero pair gives only one in (1). If \(\ell=1/2\), then
\(r=1/(2(t-1))\). With only one nonzero entry,
\(f(a,b)=r/(2(t+1))<1\), again impossible.

If \(\ell=0\), then
\[
       t^2=1+\frac1{4r}
          =\begin{cases}
              (3+\phi)/4& S'=H_4,\\
              (3+\sqrt2)/4& S'=F_4 .
            \end{cases}
\]
The norms to \(\mathbb Q\) in the respective quadratic fields are
\(11/16\) and \(7/16\), neither a rational square. Thus \(t\notin K\).
Indeed write \(K=F(\sqrt m)\) over the quadratic field \(F\)
containing \(t^2\), with \(m=2\) or \(5\) respectively. If
\((x+y\sqrt m)^2\in F\) for \(x,y\in F\), then \(xy=0\).
Its norm from \(F\) is then a rational square in either case.
Now \(a=b=1/2\) would give \(f(a,b)=2r(1+t)\notin K\),
contradicting (1). This proves the claim.

Consequently the squared projections of \(C\) sum to \(1+r<4\).
The projection on \(S\) is nonzero, so the projection on \(S'\)
vanishes. As \(U_S=0\), only the Lorentz plane contributes to
their mutual product. The same inversion gives
\[
         -U\cdot C
           =\frac{ha+\ell b+t(hb+\ell a)}{t^2-1}
           \in\{r,tr\}.
\]
Both values exceed one. Thus each neighbour either misses a wall of
\(S\cup S'\) or misses \(U\). These are three distinct pairs because
all three neighbours lie outside \(S\cup S'\cup\{U\}\). Together
with \(A,A'\) this gives four disjoint pairs, a contradiction.

## Consequence for the original diagram

The [section argument](compact_angular_fourteen_sections.md) proves
that every \(H_4\) or \(F_4\) in this chamber would have exactly three
neighbours. The contradiction above excludes **both \(H_4\) and
\(F_4\)**. Every [five-node Lannér diagram](compact_angular_eleven.md#diagram-tests)
contains one of these blocks. Thus minimal empty intersections in the
original chamber have size two or four, by the five-wall bound and
the absence of missing triples. This argument does not by itself
exclude a chamber with only these two sizes of minimal empty sets.
