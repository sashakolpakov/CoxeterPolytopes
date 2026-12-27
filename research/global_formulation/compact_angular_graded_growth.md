# Projecting a meeting set before bounding growth

**Proposed inequalities, pending independent review.** The first
argument applies to every face of a compact hyperbolic Coxeter chamber.
The smaller constants in the second argument use the original Coxeter
angles and are asserted only for the chamber. In dimensions nine and
ten the proposed chamber rows \(g_{j+1}\le L_jg_j\) are

| dimension | \(L_1\) | \(L_2\) | \(L_3\) | \(L_4\) |
|---:|---:|---:|---:|---:|
| 9 | 3302 | 651 | 174 | |
| 10 | 9707 | 1462 | 350 | 157 |

These are necessary conditions with no upper cutoff on facets. No
numerical feasibility or dimension exclusion is claimed.

## Counting deletions

Let \(X\) be a \(d\)-face, possibly the chamber, and
\(1\le j<\lfloor d/2\rfloor\). Use the
[face ring argument](compact_angular_pooled_growth.md#from-meeting-sets-to-first-differences)
for the polar of \(X\). It gives a divisor-closed collection of
monomials of degrees through \(\lfloor d/2\rfloor\), supported on
meeting sets of facets, with exactly \(g_i(X)\) in degree \(i\).
The argument can use a rational realization of the simplicial polar,
since sufficiently small perturbations of its vertices preserve all its
facets. The geometric estimates below use the original \(X\).

From each degree-\((j+1)\) monomial with a repetition delete one
copy of a repeated variable. The result still contains that variable,
so each degree-\(j\) result has at most \(j\) preimages of this kind.
From each squarefree monomial delete a single member of its support
by a specified geometric rule. If each resulting \(j\)-set has at most
\(N\) possible deleted members, divisor closure gives
\[
                 g_{j+1}(X)\le (N+j)g_j(X).                    \tag{1}
\]
For ordinary meeting counts \(F_i=f_{d-i}(X)\) the same rule gives
\(F_{j+1}\le N F_j\) without the repetition term.

## A recursive rule on every face

Fix in advance, at each face, an interior centre and the order by
decreasing wall height of the [neighbour bound](compact_angular_pooled_growth.md#a-bounded-number-of-later-neighbours),
breaking ties by the original labels. On the squarefree support choose
the first facet in that order, restrict to it, and repeat with its own
intrinsic order until two labels remain. Keep the earlier and delete
the later of those two. Simplicity identifies the remaining labels
unambiguously with distinct facets of each subsequent face.

Given the surviving set, the first \(j-1\) choices are recovered by the
same rule. Indeed the deleted member was never chosen at these steps.
In the resulting \((d-j+1)\)-face the surviving label has at most
\(D_{d-j+1}\) later neighbours. The projected normals satisfy the
required sign condition at each step by the Schur complement, even
when the induced face angles are not Coxeter angles. Thus one may use
\(N=D_{d-j+1}\) in (1). Combining with the original multiplicity count
gives the all-face row
\[
 g_{j+1}(X)\le
 \min\left\{\frac{D_d+j}{j},\,D_{d-j+1}+j\right\}g_j(X).
                                                               \tag{2}
\]
Here \(D_a\) is any certified later-neighbour bound in dimension \(a\),
for instance the smaller of the cap and polynomial bounds in the
[pooled calculation](compact_angular_pooled_growth.md#smaller-integer-constants).

## A chamber rule using all the retained walls

Now \(X=P\) is the original chamber of dimension \(n=9,10\).
For \(j=1\) use the original later-neighbour argument at dot product
\(s=3/4\). For \(j=2,3,4\) use the following rule on a meeting
\((j+1)\)-set \(S\) of walls. Fix one unit timelike interior point
\(o\) and unit outward normals \(n_i\). For every subset \(B\) of
a meeting set put
\[
 f_i=-o\cdot n_i,\qquad C_B=(n_i\cdot n_k)_{i,k\in B}^{-1},
 \qquad E(B)=f_B^t C_B f_B,\qquad H_B=\sqrt{1+E(B)}.
\]
Take \(E(\varnothing)=0\). All these Gram matrices are positive
definite with nonpositive off-diagonal entries, so their inverses
are entrywise nonnegative. For \(i\in S\) write
\[
 e_i=\sqrt{E(S)-E(S\setminus\{i\})}
     =\frac{(C_S f_S)_i}{\sqrt{(C_S)_{ii}}}.
\]
The equality follows by projecting onto the unit vector dual to
wall \(i\) in the positive definite span of \(S\). More explicitly
the vector with coefficients \(C_S f_S\) in the wall basis has
squared length \(E(S)\), and \(e_i\) is its inner product with the
normalized dual vector.

For a fixed surviving set \(B\) of size \(j\), every candidate for
the deleted wall \(i\) projects to a unit wall normal \(N_i\) in
the orthogonal complement of \(B\). Write
\[
 c_i=(-n_a\cdot n_i)_{a\in B},\qquad
 b_i=\sqrt{1-c_i^t C_B c_i},\qquad
 N_i=\frac{n_i+\sum_{a\in B}(C_B c_i)_a n_a}{b_i}.
\]
The unit timelike projection of \(o\) is
\(o_B=(o+\sum_{a\in B}(C_B f_B)_a n_a)/H_B\).
Consequently
\[
 L_i'=-o_B\cdot N_i=\frac{e_i}{H_B},\qquad
 u_i=\frac{N_i-L_i'o_B}{\sqrt{1+(L_i')^2}}
\]
give the height and corresponding unit direction in dimension
\(q=n-j\). For any two candidates \(i,k\), including disjoint
walls, \(n_i\cdot n_k\le0\) gives
\[
 u_i\cdot u_k
 \le\frac{L_i'L_k'-c_i^t C_B c_k/(b_i b_k)}
          {\sqrt{1+(L_i')^2}\sqrt{1+(L_k')^2}}.              \tag{3}
\]
The right side increases in either height since the subtracted
term in the numerator is nonnegative.

### The deletion rule

Resolve ties by the original labels. Use the thresholds

| \(j\) | \(\lambda\) | desired upper dot \(s\) |
|---:|---:|---:|
| 2 | \(4/5\) | \(11/16\) |
| 3 | \(4/5\) | \(8/13\) |
| 4 | \(9/10\) | \(3/5\) |

* For connected \(S\) delete a leaf minimizing \(e_i\) among the
  leaves. This leaves a connected \(B\).
* For \(S=T\sqcup\{i\}\) with \(T\) connected of size \(j\) and
  \(i\) isolated, delete \(i\) if \(e_i\le\lambda\sqrt{E(T)}\).
  Otherwise delete a leaf of \(T\). In the latter case the surviving
  set is disconnected and the deleted height is at most
  \(\sqrt{E(T)}/e_i<1/\lambda\), by orthogonality of the components.
* In every other disconnected case delete a member minimizing
  \(e_i\) over \(S\). The result is disconnected. Some other member
  lies in a different component, so \(e_i\le\sqrt{E(B)}\).

For disconnected \(B\), (3) now gives at most
\(1/(1+\lambda^2)\le s\). For connected \(B\) the candidates from
disconnected \(S\) are isolated extensions of height at most
\(\lambda\). To treat the remaining pairs we calculate the heights
of connected extensions.

### Leaf estimates

In a connected \(S\), let \(\rho\) be the inner product of the
normalized duals for the chosen leaf \(i\) and any other leaf \(a\).
By the minimum rule and Cauchy–Schwarz,
\[
 2e_i\le e_i+e_a\le\sqrt{2+2\rho}\sqrt{E(S)},\qquad
 L_i'\le\sqrt{\frac{1+\rho}{1-\rho}}.                         \tag{4}
\]
The leaf attaches at one site \(p\) of \(B\). Put
\(d_i^2=c_i^t C_B c_i/b_i^2=(C_S)_{ii}-1\). The subtracted
quantity in (3) is precisely \(d_i d_k R_B(p,p')\), where
\[
                 R_B(p,p')=\frac{(C_B)_{pp'}}
                        {\sqrt{(C_B)_{pp}(C_B)_{p'p'}}}.
\]

Here are the data with \(\phi=(1+\sqrt5)/2\).
Every terminating decimal in the tables denotes a rational number.
In the last column \(U\) bounds (4) from above.
For \(B_r\) the heavy end is incident to the bond labelled four.
Use \(I_m\) for the two-node diagram with label \(m\).

| \(B\) | \(S\) | attachment in \(B\) | \(d_i^2\) | \(U\) |
|---|---|---|---:|---:|
| \(A_2\) | \(A_3\) | either end | \(1/2\) | 1.42 |
| \(A_2\) | \(B_3\) | either end | \(2\) | 1.94 |
| \(A_2\) | \(H_3\) | either end | \(3\phi^2-1\) | 2.96 |
| \(I_4\) | \(B_3\) | either end | \(1\) | 1.94 |
| \(I_5\) | \(H_3\) | either end | \(\phi^2\) | 2.96 |
| \(A_3\) | \(A_4\) | either end | \(3/5\) | 1.30 |
| \(A_3\) | \(D_4\) | centre | \(1\) | 1.74 |
| \(A_3\) | \(B_4\) | either end | \(3\) | 1.74 |
| \(A_3\) | \(H_4\) | either end | \(8\phi^4-1\) | 5.10 |
| \(B_3\) | \(B_4\) | light end | \(1\) | 1.74 |
| \(B_3\) | \(F_4\) | heavy end | \(3\) | 2.42 |
| \(H_3\) | \(H_4\) | end away from label five | \(4\phi^2-1\) | 5.10 |
| \(A_4\) | \(A_5\) | either end | \(2/3\) | 1.23 |
| \(A_4\) | \(B_5\) | either end | \(4\) | 1.62 |
| \(A_4\) | \(D_5\) | either internal site | \(3/2\) | 1.62 |
| \(B_4\) | \(B_5\) | light end | \(1\) | 1.62 |
| \(D_4\) | \(D_5\) | any leaf | \(1\) | 1.62 |

For completeness the list follows directly from definiteness.
A cycle or a vertex of degree at least four gives a nonzero vector
of nonpositive quadratic value, using all ones on the cycle or
weight two at the star centre and one at its four leaves. A bond
of label at least six with a neighbouring bond fails the three-node
test. Two bonds of label at least four give a path between them
whose endpoint bonds can be lowered to four and intervening bonds
to three. This has a null vector with endpoint coordinates
\(1/\sqrt2\) and all others one. A trivalent vertex needs three
simple bonds. In rank five a heavy bond on its extended arm would
leave two adjacent diagonal entries at most \(1/2\) each after
eliminating the leaves. On a path the leading determinants obey
\(\Delta_0=\Delta_1=1,\ \Delta_{r+1}=\Delta_r-w_r^2\Delta_{r-1}\)
for bond cosines \(w_r\).
This excludes an internal five, an internal four in rank five,
and a terminal five in rank five by the strings \(3,5,3\),
\(3,4,3,3\) and \(5,3,3,3\), respectively. This accounts for
all connected possibilities of ranks three to five.

To verify the entries on a path, the inverse diagonal at the deleted
end is \(\det G_B/\det G_S\), and the inverse entry between ends
is \(\prod w_r/\det G_S\). Hence \(\rho\) in (4) is \(1/r\)
for \(A_r\), \(1/\sqrt r\) for \(B_r\), and respectively
\[
 \frac{\phi}{\sqrt{3(4-\phi^2)}},\qquad
 \frac{\phi^2}{\sqrt8},\qquad \frac1{\sqrt2}
 \quad\text{for }H_3,H_4,F_4 .
\]
For the forks \(D_r\), use the unit simple roots
\((e_a-e_{a+1})/\sqrt2\) for \(1\le a<r\) and
\((e_{r-1}+e_r)/\sqrt2\) in an orthonormal basis. The duals at the
long-arm leaf and two other leaves are respectively \(\sqrt2 e_1\)
and \((e_1+\cdots+e_{r-1}\pm e_r)/\sqrt2\). Choose the comparison
leaf in (4) so that one of the two is the long-arm leaf. This
gives \(1/\sqrt r\), also valid for \(D_4\).

### Checking the dot products

When at least one candidate over a connected \(B\) is isolated,
bound (3) by \(\lambda U_*/\sqrt{(1+\lambda^2)(1+U_*^2)}\)
with the largest \(U_*\) of that rank, namely \(2.96,5.10,1.62\).
These satisfy the respective limits. In particular at \(j=3\)
this gives \(204/\sqrt{110741}<8/13\).

For two connected extensions use the following lower bounds on
\(R_B\), and use one at the same site. In \(A_3\) the entries
are for ends and end–centre. In \(A_4\) they are for ends,
end–internal, and the two internal sites. These follow from the
inverse formula above or
\((C_{A_r})_{ab}=2\min(a,b)(r+1-\max(a,b))/(r+1)\).
The last column gives an upper bound on (3) over the rows for that
\(B\), including two copies of any row.

| \(B\) | lower bounds at distinct allowed sites | upper dot |
|---|---|---:|
| \(A_2\) | \(1/2\) | \(61/100\) |
| \(I_4\) | \(1/\sqrt2\) | \(65/100\) |
| \(I_5\) | \(\phi/2\) | \(682/1000\) |
| \(A_3\) | \(1/3,1/\sqrt3\) | \(57/100\) |
| \(B_3\) | \(1/\sqrt3\) | \(612/1000\) |
| \(H_3\) | only one site | \(613/1000\) |
| \(A_4\) | \(1/4,1/\sqrt6,2/3\) | \(55/100\) |
| \(B_4\) | only one site | \(45/100\) |
| \(D_4\) | \(1/2\) | \(59/100\) |

Each comparison with a proposed bound \(s_0\) amounts to
\[
     U_i U_k-\sqrt{d_i^2d_k^2 R_B^2}
         \le s_0\sqrt{(1+U_i^2)(1+U_k^2)}.
\]
For example, the distinct sites of \(B_3\) subtract one and give
\((1.74\cdot2.42-1)/\sqrt{(1+1.74^2)(1+2.42^2)}\).
In \(H_3\) the quotient is
\((5.10^2-4\phi^2+1)/(1+5.10^2)\).
The lower estimate \(1.61803<\phi\) suffices for all the subtractions.

## Spherical counts and resulting rows

Use the [rational polynomial certificate](compact_angular_pooled_growth.md#a-rational-polynomial-certificate-for-the-same-packing)
at the specified \(k\) in each row. The table gives
\(R=P_k(s)/(-P_{k+1}(s))\) to simplify checking the arithmetic.
Telescoping the three-term recurrence gives
\(K(s)=h_k^* a_k(P_k(s)-P_{k+1}(s))/(1-s)\). Thus
\[
 N=\left\lfloor K(1)+\frac{h_k^*a_k}{1-s}(1+R)\right\rfloor .
\]
In every row \(P_{k+1}(s)<0\), \(K(s)>0\). To check the remaining
signs put \(c=(1-s)/(h_k^*a_k(1+R))\), \(u_{k+1}=0\),
\(u_k=1/a_k\), and use
\(u_{r-1}=(ch_r^*+s u_r-b_{r+1}u_{r+1})/a_{r-1}\)
for \(r=k,\ldots,1\). All \(u_0,\ldots,u_k\) are positive.
The constant term then follows from evaluation at \(s\).

| \(n\) | \(j\) | \(q\) | \(s\) | \(k\) | \(K(1)\) | \(h_k^*a_k\) | \(R\) | \(N\) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 9 | 1 | 8 | \(3/4\) | 5 | 1122 | 462 | \(33/184\) | 3301 |
| 10 | 1 | 9 | \(3/4\) | 5 | 1782 | 792 | \(1449360/965415\) | 9706 |
| 9 | 2 | 7 | \(11/16\) | 4 | 294 | 126 | \(-1278576/10911681\) | 649 |
| 10 | 2 | 8 | \(11/16\) | 4 | 450 | 210 | \(7597440/15091560\) | 1460 |
| 9 | 3 | 6 | \(8/13\) | 3 | 77 | 35 | \(728/21161\) | 171 |
| 10 | 3 | 7 | \(8/13\) | 3 | 112 | 56 | \(19136/30959\) | 347 |
| 10 | 4 | 6 | \(3/5\) | 3 | 77 | 35 | \(-63/489\) | 153 |

The two negative \(R\) entries use a degree beyond the first
negative polynomial. A search stopping at that first sign can
return a weaker bound.

Finally use (1) with \(L_j=N+j\). In the notation of the
[pooled rows](compact_angular_pooled_growth.md#lp-rows-and-a-saved-obstruction),
the chamber inequalities are \(L_jG_j-G_{j+1}\ge0\) for \(m=d=n\).
They hold separately at every facet count and hence in the pooled
class. The same substitution in (2) is valid at any support \(m\)
and face dimension \(d\) in range, including all nonnegative walk
weights. All rows use existing columns and leave all 26 feature
potentials free.
