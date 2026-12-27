# A variance budget at the marked ideal vertex

This is a proposed family of necessary inequalities for the [extremal
vertex comparison](extremal_vertex_transfer.md). The source is Guo,
Kolpakov and Zheng, *Dimension bounds for finite-volume hyperbolic Coxeter
polytopes*, Part III, in the edition identified there. Equation and table
labels below refer to its TeX source. The short argument for a factor
\(\widetilde E_8\) below uses the geometry of that paper. It needs
independent review. This note changes no solver input or accepted bound.

## Which vertex is counted

Take an actual finite-volume hyperbolic Coxeter polytope of dimension
\(n\ge22\), after any justified descent. Fix one interior point \(z\)
and choose **one** vertex maximizing the height of Part III. For a finite
vertex \(p\) the height is \(-\langle z,p\rangle/2\). At an ideal vertex
\(u\), normalize each connected affine Gram kernel by its minimum mark
one, and choose the smallest of the corresponding null sums on its ray,
\(\nu_u\). The height is \(-\langle z,\nu_u\rangle\). Break ties arbitrarily.
The following rows apply only when the chosen maximum is ideal.

In the upper half-space frame of `three:sub:height`, send \(\nu_u\) to
the standard null vector at infinity and write \(z=(q,z_0)\). Its link is
a product of Euclidean Coxeter simplices with factors \(T\) of ranks
\(r_T\) summing to \(n-1\). The null sum of factor \(T\) is \(h_T\nu_u\),
where \(h_T\ge1\), \(\min h_T=1\). Put \(H_T=h_T^2\) and
\(d(X)=|X-q|^2+z_0^2\). Use the following geometric inputs from
`three:lem:radius`, `three:eq:idealupper` and `three:eq:twoballs`.

* Each nonvertical wall is a hemisphere with center in the product
  and radius \(R\le\sqrt2\). A vertical edge cut at finite height \(t\)
  satisfies \(d(X)\le f(t)=4t-t^2\), \(t\le\sqrt2\).
  At an ideal end, \(d(X)\le\min(2\sqrt2,4h_T/m_j)\) for **each**
  omitted wall \(j\) of mark \(m_j\) in its factor.
* Given any such hemisphere with center \(b\), write
  \(g=|X-b|^2-R^2\). At \(g<0\) this hemisphere cuts the edge with
  \(t^2=-g\). At \(g=0\) the end is ideal. At \(g>0\) a finite end
  must have \(t^2\le g\). Indeed, for a distinct cutting hemisphere
  \(b',R'\), the acute cone at \(X\) gives
  \(R^2+(R')^2\le|b-b'|^2\le|X-b|^2+|X-b'|^2\).

## Linear rows for the full affine family

Use the distributions in `three:tab:measure` and write \(V_T\) for
their unit-height variances. For example \(V_{\widetilde A_r}=
r(r+2)/(6(r+1))\) including the interval. The [coefficient
generator](../../scripts/check_extremal_vertex_transfer.py) specializes
the complete table and cover corrections to ranks through 24 for the
four base dimensions. In a general dimension take every type through
rank \(n-1\), with multiplicities and all heights allowed.

For an actual marked cusp with mass \(m>0\), let \(c_i\) be \(m\) times
the number of factors of type and rank \(i\), let \(y_i\) be \(m\) times
their summed \(H_T\), and set \(Z=m z_0^2\). The product variance identity
and \(d(X)\le4\sqrt2-2<C=3657/1000\) give
\[
 \sum_i r_i c_i=(n-1)m,\qquad y_i\ge c_i,\qquad
 Z+\sum_i V_i y_i\le Cm .
\]
Indeed the expected \(d(X)\) also contains the nonnegative term
\(|\mathbb E X-q|^2\). All moments add over actual polytopes. Split the
marked mass by dimension, maximal vertex kind and the alternatives below
**before** summation. Use the same scale and polytope for ordinary
incidences, so marked counts are dominated by total counts. This leaves
all 26 corner potentials free.

For clarity, the cover argument of `three:eq:seed` also gives linear
rows retaining \(Z\). For each factor the source joins certain pairs in
the selected support. With all other coordinates fixed, at least one
endpoint of each joined pair has \(d\le3+a_i(H_T-1)\), with the common
coefficient \(a_i\) of that factor. Take \(P_i\ge0\) at most the minimum
mass of a vertex cover and with \(P_i a_i\le V_i\), using zero for an
empty graph. Write \(D\) for the largest \(d\) on the product support.
Starting at a maximizer and resampling just \(T\) decreases the expectation
by at least \(P_i(D-3-a_i(H_T-1))\). The decreases add by orthogonality.
For \(D>3\) this yields
\[
 Z+\sum_i V_i c_i \le 3m+(D-3)(m-\sum_i P_i c_i).
\]
For \(D\le3\) the left side is already at most \(3m\). Thus with
\(p=\sum_i P_i c_i\), split at \(p=m\) and use
\[
 Z+\sum_i V_i c_i \le
 \begin{cases}
 Cm-(C-3)p & p\le m,\\
 3m & p\ge m .
 \end{cases}
\]
Either piece works at equality. No fixed numerical lower bound on \(Z\)
is needed. If every surviving branch would force \(Z=0\), an actual
marked cusp is impossible since \(z_0>0\). For a homogeneous test of
the ideal branch alone one may normalize the sum of the \(Z\)'s to one.

## A short test at a factor of type \(\widetilde E_8\)

Fix any such factor of height \(h\). Fix **arbitrary** vertex positions
\(W\) in the other factors. Then
\[
 u(W)=z_0^2+|W-q_{\rm rest}|^2\ \le\ 2h .
\]
To prove this, suppose \(u(W)>2h\). Number the central node 0 and the
three arms outwards as in Part III. The marks are 6 at 0 and
\((3),(4,2),(5,4,3,2,1)\) on the arms. Let \(D_{ij}\) be squared
unit-height distances. They are path sums of \(2/(m_i m_j)\) over
edges, since the marked Gram matrix is the tree Laplacian with edge
conductances \(m_i m_j/2\). Solving for unit current from one node to
another gives the distance formula of `three:sec:cusps`. In particular
\[
 D_{01}=1/9,\quad D_{03}=D_{06}=1/3,\quad D_{07}=2/3,\quad
 D_{08}=5/3,\quad D_{37}=1 .
\]

At positions 0 and 7 the omitted marks are 6 and 2. Both ends must
therefore be finite and both have \(t^2>h^2/3\). The universal cap gives
\(2h<4\sqrt2-2\), so \(h/\sqrt3<2\), and
\(f(h/\sqrt3)<2h\) for \(h\ge1\).

Take the hemisphere cutting position 0. Its contact numbers
\(\beta_i\) with the walls of this factor lie in
\(\{0,1/2\}\cup[1/\sqrt2,\infty)\). By `three:eq:center` its projected
center has barycentric coefficients \(m_i\beta_i/k\), where
\(k=\sum m_i\beta_i=h/R<\sqrt3\). There is at least one contact.

* A single contact of mark 1 is at 8, so
  \(t^2/h^2\le2-D_{08}=1/3\). A mark 3 gives at most
  \(4/9-1/9=1/3\), and mark 2 at node 7 gives at most \(1-2/3=1/3\).
  At node 3 any contact larger than \(1/2\) gives at most
  \(1/2-1/3\). Higher marks violate \(k<\sqrt3\).
* Multiple contacts can only be 8 together with 3 or 7, so
  \(k\ge3/2\). The squared distance from 0 to the projected center,
  divided by \(h^2\), is at least \(D_{08}/(4k^2)\) by the acute cone.
  Hence \(t^2/h^2\le (1-5/12)/k^2\le7/27<1/3\).

Only contact \(1/2\) at 3 remains. Thus \(R=h\) and the projected
center is at 3. Let \(Q\) be the squared displacement of the other
coordinates from the center divided by \(h^2\). The height at 0 gives
\(1-1/3-Q>1/3\), hence \(0\le Q<1/3\). At 7 the gap is exactly
\(h^2Q\). Zero gives an ideal end, and a positive gap forces the
finite height squared to be less than \(h^2/3\). Both contradict the
two required finite heights. This proves the test, including tangency.

## Eliminating the height in linear inequalities

Split by the number \(e\ge1\) of \(\widetilde E_8\)'s and choose a
shortest one, breaking ties arbitrarily. Introduce \(L=mh,\ Y=mh^2\)
for its height. Averaging the test over the remaining factors, using
\(V_{\widetilde E_8}=1/2\), gives the following rows with
\(B=Z+\sum_{i\ne\widetilde E_8} V_i c_i\).
\[
 B+(e-1)Y/2\le 2L,\qquad B+eY/2\le Cm,\qquad Y\ge m,\qquad
 2L\le Y/a+am\quad(a>0).
\]
The last row follows from \((h-a)^2\ge0\). Taking \(a=4/3\) for
\(e=1,2\), and \(a=1\) otherwise, gives

| \(e\) | Upper bound for \(B/m\) at positive mass |
|---|---:|
| 1 | \((9C+8)/15\) |
| 2 | \((C+16/3)/5\) |
| 3 | \(1\) |
| 4 | \(1/2\) |
| \(\ge5\) | \(0\) |

The variance alone must be strictly smaller because \(Z>0\).
For example these estimates and the seed exclude the ideal maximum
for \(n\ge36\). Write \(r=n-1\ge35\). Every other type has
\(V_i\ge3r_i/28\) by the table. For \(e=0\) this exceeds \(C\) in
total. For \(1\le e\le3\), \(3(r-8e)/28\) is already at least the
respective cap. For \(e=4\) there are at least three other ranks.
These cost at least \(1/2\) by the same ratio at total rank at least
five, and by the table at ranks three and four. Equality cannot pass.
This argument concerns the marked ideal alternative only.

## Two factors of type \(\widetilde E_8\)

We use the positions of Appendix E.3 of the detailed proofs, but
allow an ideal endpoint at \((4,4)\) until separately excluding it.
This avoids a subdivision by height. Take any two copies of heights
\(a\le b\) and fix **any** product vertex in all other coordinates.
Let \(w\) be the contribution of those coordinates and \(z_0^2\) to \(d\).
We claim \(w<3/4\).

Suppose \(w\ge3/4\). Write \(r=d(8,8)-w<2.907\) and
\(L=a^2 D_{i8}+b^2 D_{j8}\) for a test position \((i,j)\).
For \(0<\tau<1\), completing a square in the two moving factors gives
\[
 d(i,j)\ge w+(1-\tau)L-(1/\tau-1)r.
\]
Taking \(\tau=4/5\) gives \(d>0.02325+L/5\). At positions
\(00,04,40\), we have \(L\ge 5/3+8b^2/5\) since \(D_{48}=8/5\)
and \(D_{08}=5/3\). Taking \(\tau=21/25\) gives
\[
 d>0.462+0.256b^2 > \max\{2b/3, f(b/\sqrt{30})\}.
\]
Indeed \(4(0.462)(0.256)>4/9\) and
\(4(0.462)(0.256+1/30)>16/30\). The omitted mark 6
excludes ideal endpoints, and finite heights exceed \(b/\sqrt{30}\).
Here \(b^2/2\le C\) by variance, so the test heights are below 2.
Neighboring positions have squared distance at most \(b^2/15\).
The two-hemisphere inequality forces one common cutting hemisphere.

If position \(44\) is finite, its height exceeds \(a/\sqrt{30}\).
Indeed \(d\ge3/4> f((43/40)/\sqrt{30})\) for the comparison up to
\(a=43/40\). Beyond that point \(0.02325+0.64a^2>f(a/\sqrt{30})\)
by substitution and the derivative. Thus the cut at 44 agrees with
the cut at 04 by comparison along the shorter coordinate.

### Ruling out tangency and a separate ideal end

If 44 is ideal then
\(0.02325+0.32(a^2+b^2)<d(4,4)\le 4a/5\).
It follows that \(a<5/4\) and \(b<\sqrt2 a\). Write the lower
minimal vector as \(sN_{44}\). We have \(s\le2/d(4,4)\le8/3\).
Its negative pairings with the two omitted walls are \(sa/5,sb/5\).
Each is either \(1/2\) or at least \(1/\sqrt2\) by expansion in a
minimal affine factor and the mark and contact gaps. Since
\(sa/5<2/3\), the first equals \(1/2\). The second is less than
\(1/\sqrt2\), so \(a=b\).

Let \(g\) be the gap at 44 for the known hemisphere. At 04 the
height \(t>0.19\) since \(f(0.19)<3/4\), and \(R\ge t\).
The acute cone at 04 gives \(0\le g\le a^2/15-t^2\).
If \(g>0\), the wall misses the ideal end, so by the gap lemma
\(sg/(2R)\ge1/2\). This yields
\[
 d(4,4)\le2g/R<2(25/240-0.19^2)/0.19<3/4 .
\]
Only tangency remains.

### The common contact table

For each factor write \(s_j\) for the squared displacement at node
\(j\) from its projected center, divided by \(R^2\), using primes for
the second factor. Write \(Q\) for the normalized squared displacement
in all remaining coordinates. Each contact at \(i\) contributes at
least \((m_i/2)^2D_{ji}\) to \(s_j\) by the acute cone. In particular
the bounds from distinct contacts can be added. They are

| \(i\) | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(s_0\) | 0 | \(1/4\) | \(1/3\) | \(1/3\) | \(5/12\) | \(2/3\) | \(3/4\) | \(2/3\) | \(5/12\) |
| \(s_4\) | \(3/5\) | \(2/5\) | \(3/5\) | \(2/5\) | 0 | \(2/5\) | \(3/5\) | \(3/5\) | \(2/5\) |

In the tangent case both \(s_4>s_0,\ s'_4>s'_0\), since
\(s_4+s'_4+Q=1\) and all three other positions are cut.
Each \(s_4\) is at least \(2/5\), so each is at most \(3/5\).
Moreover \(Q=0\), since a nonzero displacement in another factor
has a positive distance at least \(R/2\) to some wall through its fixed
vertex. Each moving factor has exactly one contact outside node 4 and
it must be a half contact. Hence one \(s_4\) equals \(2/5\), the
other \(3/5\). In the former, nodes 5, 8 and any extra contact at 4
are excluded by \(s_0<2/5\), leaving 1 or 3. Thus the height divided
by \(R\) is at most \(3/2\). In the latter, nodes 6 and 7 violate
\(s_0<3/5\), leaving 0 or 2 and possibly also 4, so the ratio is
at least 2. This contradicts \(a=b\).

### Four finite ends

Now \(M=\max(s_0,s_4)\) and its counterpart satisfy
\(M+M'+Q<1\), since all four cuts use the same hemisphere.
Each maximum is at least \(2/5\), hence strictly below \(3/5\).
This leaves only \(1,3,4,8\). Any two such columns sum to at least
\(3/5\) in one row. A larger contact doubles or exceeds twice the
displayed bounds, and a single half contact at 8 requires \(R\ge2\).
Thus each factor has a single half contact at 1, 3 or 4 and \(Q=0\).
The center is vertex \(i\), its factor height is \(m_i R/2\), and
\(s_j=(m_i/2)^2D_{ji}\).

* If either center is 4, \(R=2b/5\). A position maximizing both losses
  has a 0 coordinate and \(t^2\le R^2/5<b^2/30\), impossible.
* For centers \(1,1\), \(a=b=3R/2\). At \(5,2\) the gap is
  \(a^2/36\) and \(L=13a^2/4\). Thus \(d>0.02325+0.65a^2>2a/3\).
  The positive gap gives \(d\le2a/3\) for finite ends and \(d\le a/12\)
  for ideal ends.
* For centers \(3,1\), \(a=R,\ b=3R/2\). At \(0,5\) the gap is
  \(-a^2/24\) and \(L\ge5a^2\). Thus \(d>a^2\) whereas the cut gives
  \(d\le4a/\sqrt{24}\).
* For centers \(3,3\), \(a=b=R\). At \(0,6\) we have tangency,
  \(L=3a^2\) and \(d\le2a/3\) by the mark 6. This contradicts
  \(d\ge3/4\) for \(a<9/8\) and \(d>0.6a^2\) for \(a\ge9/8\).

This proves the claim for every fixed outside position. Averaging gives
\(Z+\sum_{i\ne\widetilde E_8}V_i c_i+(e-2)m/2\le3m/4\).
If there are exactly two copies, the other factors in dimensions
22–25 have rank at least five. They cost at least \(3/4\): a single
factor of rank at least five does so by the table, and for ranks
1–4 lower bounds are \(1/4,1/3,1/2,1/2\).
Hence \(Z>0\) excludes this whole family.

## Three factors of type \(\widetilde E_8\)

In fact \(e\le2\) in every dimension under consideration. Take any
three copies. In each let \(X_8\) be the vertex opposite node 8 and
put \(\rho=|X_8-q_T|^2\), where \(q_T\) is the projection of \(q\).
Fix the copy with largest \(\rho\) at its vertex 8, and fix arbitrary
vertex positions in all factors outside the three. Let \(w\) be the
total fixed contribution to \(d\), including \(z_0^2\). The two moving
copies have heights \(a\le b\). The squared distance \(r\) from their
projection of \(q\) to their position \((8,8)\) satisfies \(r<2w\).

At any moving position \((i,j)\) put
\(L=a^2D_{i8}+b^2D_{j8}\). By the triangle inequality and
Cauchy–Schwarz,
\[
 L\le(\sqrt{d-w}+\sqrt r)^2\le 3(d-w)+3r/2<3d .
\]
The path from 8 to 0 and its extension to 2 give
\[
 D_{68}=4/3,\qquad D_{58}=3/2,\qquad D_{48}=8/5,\qquad
 D_{08}=5/3,\qquad D_{28}=7/4 .
\]
In particular on \(\{0,4\}^2\) we have
\[
 d>8(a^2+b^2)/15\ge16b/15>\max\{4a/5,4b/\sqrt{30}\}.
\]
The omitted mark in the first copy excludes an ideal endpoint.
Since \(d\le4t-t^2\), all four heights exceed \(b/\sqrt{30}\).
Adjacent positions have squared distance at most \(b^2/15\), so
the two-hemisphere inequality forces one cutting hemisphere.

The contact table above now applies with \(Q=0\) by its preceding
argument. If a center is 4, at the pair of maximizing positions we
get \(t^2\le R^2/5=4b^2/125<b^2/30\). For the other center pairs
use the following test positions.

* For \(1,1\) the two heights equal \(a=b=3R/2\). At \((4,5)\)
  we have \(L=31a^2/10\), hence \(d>31a^2/30>4a/5\). The mark 5
  excludes an ideal end. The positive gap \(R^2/40\) forces
  \(d\le4R/\sqrt{40}<31a^2/30\).
* For \(1,3\) use the order \(b=3R/2,\ a=R\). At \((2,5)\) we
  have \(L=7b^2/4+3a^2/2>3a^2\). The cutting height \(R/4\)
  yields \(d\le R=a\), contradicting \(d>a^2\).
* For \(3,3\) the two heights equal \(a=b=R\). At \((0,6)\)
  we have \(L=3a^2\). Tangency and the mark 6 give
  \(d\le2a/3\), contradicting \(d>a^2\).

This excludes three copies even when there are no further factors,
as in the rank-24 product in dimension 25. The linear consequence is
\(c_{\widetilde E_8}\le2m\). Together with the preceding two-copy
argument this gives \(c_{\widetilde E_8}\le m\) throughout the target range.

## What is still needed at 22–25

The two seed tests leave respectively 1424, 1056, 747 and 548 formal
products in the [recorded calculation](../../results/extremal_vertex_transfer_coupled_20261221.json).
Even \(\widetilde B_{21}\) at 22 has variance \(441/160<3\) and
passes the displayed tests. To exclude all remaining ideal branches
by the source's proof requires the exceptional-factor center and
simultaneous support arguments, the change of cusp for irreducible
links, and the full interval comparisons for residual products.
See Part III, `audit:ideal`, and Appendix E of the [detailed
proofs](https://github.com/GeoTopChristy/CoxeterDimBound-Proofs/blob/be8d957500c78d456587a4977d7e92b84082a5f1/Detailed-appendices.pdf).
Every weighted variance row there needs simultaneous upper bounds
at the tested positions. A change of cusp must keep the original
maximum, and an interval containing zero must include tangencies
unless separately excluded. The seed counts and the two tests here
leave that coverage open.
