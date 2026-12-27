# Two fixed comparisons for the remaining products in Appendix E.6

**Conditional alternative, pending independent review.** For the last
90 products of Guo, Kolpakov and Zheng, two fixed probability
distributions on at most three positions handle the continuous ranges.
We check the isolated tangencies separately. Only the centered case
\(s=2,\ H=1\) needs the source's remaining tests. All terminating
decimals below are exact rationals.

Use the edition identified in [the transfer note](extremal_vertex_transfer.md),
Part III, “Ideal vertices in dimensions 22–25”, especially the equations
`three:eq:idealupper`, `three:eq:gap` and `three:eq:weighted`, the
measure table `three:tab:measure`, and “The remaining products”
(`ai:corner`). The detailed geometric source is [Appendix E.6](https://github.com/GeoTopChristy/CoxeterDimBound-Proofs/blob/be8d957500c78d456587a4977d7e92b84082a5f1/Detailed-appendices.pdf).
The code references below refer to the pinned second implementation,
[geometry.py](https://github.com/GeoTopChristy/CoxeterDimBound/blob/e62f75c70099f1cfea315871f10e6ac839b3c90f/second/ideal/geometry.py)
and [corner.py](https://github.com/GeoTopChristy/CoxeterDimBound/blob/e62f75c70099f1cfea315871f10e6ac839b3c90f/second/ideal/corner.py).

## Input and scope

Keep the original denominator **2** at finite vertices. Assume an ideal
maximum, with the notation of [the variance note](extremal_ideal.md).
The following are the source premises for entering this comparison.

* The link belongs to the `other` family of `geometry.category`.
  It is a product of at least two affine factors of total rank
  \(n-1\), \(22\le n\le25\). There are no \(E\) factors. In dimensions
  22 and 23 there is no \(F_4\) either. Tildes on affine types are omitted.
* A largest factor \(T\) is \(B_r\) or \(D_r\) of rank \(r\ge7\).
  The sum of unit variances is at least \(2.84\). These are the
  rank and variance checks in `corner.run` on the 90 remaining
  products. We assume the routing and the stated input checks, including
  ties in the ordering of factors. This note does not repeat the seed
  calculation or derive the list of 90 products.

Choose a product vertex maximizing \(d(X)=z_0^2+|X-q|^2\) on the
product of the selected sets in the measure table. Write its coordinates
as \((k,W)\), with \(k\) in \(T\) and \(W\) in the remaining factors.
Each coordinate separately maximizes its squared distance among the
selected positions in that factor. The positive height \(z_0\) makes
\(d(k,W)\) strictly greater than the sum of actual variances.
Write \(H\) for the squared height of \(T\), \(V_T\) for its unit
variance and \(V\) for the sum of unit variances outside \(T\).
We have
\[
 V_T+V\ge2.84,\qquad H\ge1,\qquad
 H V_T+V<4\sqrt2-2<3.657.
\]
The last inequality uses the universal cap from Part III. Since
\(V_T\ge1\), it gives \(H<2\). Also \(d(k,W)>2.84>2\sqrt2\)
forces a finite cut at height \(\sqrt{s}\). With \(f(t)=4t-t^2\)
the source comparison gives \(d(k,W)\le f(\sqrt s)\) and
\(.84<s\le2\), since \(f(\sqrt{.84})<2.84\) and the radius
is at most \(\sqrt2\).

We first treat \(s/H<1.5\) and the separate call at \(s=1.5\)
with an interval of squared height at least two.
The latter increases the available outside variance lower bound by
\(1/4\). Denote the lower bound in use by \(V_*\), equal to \(V\)
in the ordinary range and \(V+1/4\) in that call. Thus
\[
 w=z_0^2+|W-q_{\rm rest}|^2> V_* .
\]

## The distinguished factor and the first hemisphere

The support of the \(B_r\) distribution consists of the two fork
leaves and the far end. For \(D_r\) it consists of the four fork
leaves. The representatives in `Factor.reps` are drawn from these
supports. Our argument works for **every** such \(k\). For a fork
leaf, count along the stem from that fork and take \(Y\) at the
other end, choosing either opposite leaf in type \(D\). For the far
end of \(B_r\), count from that end and take \(Y\) at either fork
leaf. Denote the positions two and three steps in squared-distance
units by \(P_2,P_3\). Explicitly, with the source numbering they
are nodes \(2,3\) starting at leaf 0 or 1, and \(r-2,r-3\)
starting at the opposite end. They have mark 2. With \(D\) denoting
unit-height squared distances,
\[
 D_{kY}=r/2,\quad D_{kP_j}=j/2,\quad
 D_{P_jY}=(r-j)/2,\quad D_{P_2P_3}=1/2 .
\]
The two leaves at one fork have mutual squared distance 2.
These follow by summing edge resistances \(1/(m_i m_l\beta_{il})\)
in the marked tree Laplacian. Each fork-to-stem edge costs 1,
ordinary internal stem edges cost \(1/2\), and the last double
bond in \(B_r\) costs \(1/2\). In particular there is no need
for a vertex at a fork midpoint.

For completeness the cutting hemisphere projects to \(k\) in \(T\).
Indeed every other node \(i\) satisfies \(m_i^2 D_{ki}\ge2\);
also \(D_{ki}\ge2\) if \(m_i<2\). For a hemisphere of radius \(R\)
each positive contact \(\beta_i\) at such a node contributes at
least \(m_i^2 D_{ki}/4\) to the squared displacement divided by
\(R^2\), by the barycentric formula and the acute cone at \(k\).
A contact off \(k\) would therefore give
\[
 s\le R^2/2\le1,\qquad H V_T+V<d(k,W)\le3 .
\]
It follows that \(H<1.16\) while \(R^2\ge2s\ge1.68\).
The sum \(\sqrt H/R=\sum_i m_i\beta_i<1\) would consist of just
one contact, at a node \(i\ne k\) of mark below 2. The projected
center would then be that vertex. Its actual squared distance from
\(k\) is at least \(2H\ge2\), impossible for a finite cut.

Fix all outside coordinates at \(W\) and suppress them in the notation
for \(d\). The hemisphere gap at \(P_j\) is exactly
\[
 g_j=Hj/2-s .
\]
A negative gap cuts at squared height \(-g_j\), and a positive gap
bounds a finite height squared by \(g_j\). For a positive gap an ideal
end satisfies \(d(P_j)\le 2g_j/R\le 2g_j/\sqrt{s}\).
In the ranges where the following proof uses a positive gap,
\(g_j\le1.16\). Then
\(\sqrt{g_j}(1+2/\sqrt{s})<4\), for example by
\(\sqrt{1.16}<1.08,\ \sqrt{.84}>.91\).
All negative gaps used have absolute value at most \(0.692\).
By monotonicity of \(f\) up to 2, we obtain
\[
 d(Y)\le f(\sqrt s),\qquad
 d(P_j)\le
 \begin{cases}
 f(\sqrt{|g_j|})&g_j\ne0,\\
 2\sqrt H&g_j=0 .
 \end{cases}
\]
The first cap uses the selected maximum. The zero case is the ideal
mark-2 cap. We never apply the nonzero estimate across a tangency.

For probabilities \(p_i\) on the positions tested simultaneously,
the variance identity gives
\[
 2\sum_i p_i d(i)>2V_*+2H\sum_{i<j}p_i p_jD_{ij}.
 \tag{1}
\]
The excess includes \(2(w-V_*)>0\), so a weak upper bound by the
right side is sufficient.

## Rank estimates for the outside variance

From the measure table the excess of unit variance over rank divided
by eight is zero for \(F_4\), \(1/12\) for \(G_2\), and at least
\(1/8\) for all the other allowed factors. For instance the
\(B_l\) excess is \(l/[8(l-1)]\), and the \(A_l\) excess is
\(l(l+5)/[24(l+1)]\). In dimensions 24 and 25 the outside
rank is at least \(23-r\). In dimensions 22 and 23 it is at least
\(21-r\), and every factor has positive excess. Consequently
\[
 V\ge(21-r)/8+1/8
 \tag{2}
\]
except possibly for \(B_{19}+G_2\) or \(D_{19}+G_2\) in dimension
22. We keep both types in the argument. A single \(G_2\) in
dimension 23 already has the extra rank needed for (2). We also
have \(V\ge1/4\) since the remaining product is nonempty.

For \(7\le r\le9\) we have the stronger
\[
 V\ge(21-r)/8+1/4 .
 \tag{3}
\]
Only dimensions 22 and 23 need checking. Here the outside rank is at
least 12 and all other ranks are at most \(r\). Three or more factors
give total excess at least \(3/12\). With two factors both have rank
at least three and give total excess at least \(2/8\).
A single remaining factor is impossible.

## The two comparisons

Put \(x=s/H\). First take \(x\le1\), with weights \(1/2,1/2\)
on \(P_2,Y\). If \(x<1\), the sum of the caps is at most
\[
 4(\sqrt{s}+\sqrt{H-s})-H\le4\sqrt{2H}-H .
\]
At \(x=1\) the sum is at most \(6\sqrt H-H\), also a bound for
the preceding case. With \(K=(r-2)/4\), the right side of (1)
is \(2V_*+KH\). For \(r\ge10\) under (2) it is at least
\(5+2(H-1)\), which bounds \(6\sqrt H-H\) by concavity.
For \(7\le r\le9\), (3) gives the lower bound
\(5.25+1.25(H-1)\). Subtracting \(6\sqrt H-H\) leaves
\((3\sqrt H/2-2)^2\). For a lone \(G_2\) at \(r=19\), the bound
\(4\sqrt{2H}-H\) is below \(2/3+17H/4\) for \(H\ge1\):
at 1 use \(\sqrt2<1.415\), then compare derivatives.
The remaining \(G_2\) tangency is treated below.

Next take \(1<x<1.5\). Use weights \(3/10,3/10,2/5\) on
\(P_2,P_3,Y\), respectively. The right side of (1) is
\(2V_*+KH\) with
\[
 K=.09+.12(2r-5)=.24r-.51 .
\]
Here \(g_2<0<g_3\), with
\(|g_2|=s(1-1/x)<2/3\) and \(g_3=1.5H-s<H/2\le1\).
The left side of (1) is at most
\[
 L=4\sqrt H\,P-HQ,\quad
 P=.6\sqrt{x-1}+.6\sqrt{1.5-x}+.8\sqrt x,\quad Q=.3+.8x .
\]
At \(H=1\), \(4P-Q<4.70\). To check this without numerical
optimization, use \(\sqrt u\le(u/a+a)/2\) with
\(a=.557,.436,1.145\) for the three radicals. The resulting
upper bound
\[
 1.2\left(\frac{x-1}{.557}+\frac{1.5-x}{.436}+.993\right)
 +1.6\left(\frac{x}{1.145}+1.145\right)-.3-.8x
\]
is affine. At 1 use \(.5/.436<1.147,\ 1/1.145<.874\) to
obtain an upper bound \(4.6984\). At \(1.5\) use
\(.5/.557<.898,\ 1.5/1.145<1.311\) to obtain \(4.6988\).

Since \(\sqrt{x-1}+\sqrt{1.5-x}\le1\) and
\(\sqrt{1.5}<1.225\), we have \(2P-Q<2.06\).
With \(z=\sqrt H-1\ge0\), the increase in \(L-KH\) from \(H=1\)
is
\[
 2(2P-Q-K)z-(Q+K)z^2
 \le \frac{\max(0,2.06-K)^2}{1.1+K}.
\]
For \(r\ge11\), \(K\ge2.13\) makes this zero. At \(11\le r\le20\),
(2) gives \(2V+K\ge4.99-.01r\ge4.79\), and for \(r\ge21\)
use \(V\ge1/4\). The lone \(G_2\) exception has
\(2V+K=2/3+4.05>4.70\). At \(r=10\), \(K=1.89\)
gives an increase below \(.17^2/2.99<.01\), whereas
\(2V+K\ge4.89\). At \(7\le r\le9\), \(K\ge1.17\) gives
an increase at most \(.89^2/2.27<.35\), whereas (3) gives
\(2V+K\ge5.24-.01r\ge5.15\). This contradicts (1) throughout.

## The lone \(G_2\) at \(x=1\)

Here \(r=19\), and \(J\) denotes the actual squared height of \(G_2\).
We have \(w>J/3\). The equal pair \(P_2,Y\) works whenever
\(J\ge9/8\) or \(H\ge1.04\). Indeed
\[
 6\sqrt H-H\le 5+2(H-1)\le 2J/3+17H/4
\]
in either range. For the second range use \(J\ge1\) and
\((17/4-2)\cdot.04>1/12\).

Thus \(H<1.04,\ J<9/8\). Let \(R\) be the original cutting radius.
The squared displacement in \(G_2\) divided by \(R^2\) is
\[
 Q_0=1-s/R^2=1-H/R^2=1-m_k^2\beta_k^2\in[0,1/2].
\]
Here \(m_k^2\) is 1 or 2. Deleting a selected end of \(G_2\)
leaves \(I_2(6)\) or \(A_2\), with inverse Gram diagonals 4 or
\(4/3\). The squared displacement divided by \(R^2\) is the
inverse Gram form on the contacts with the two retained vertical
walls because the Euclidean displacement from \(W\) pairs with each
retained unit normal with absolute value \(R\beta_i\) and the
same sign. The off-diagonal inverse entries are positive. Two
contacts or a contact above \(1/2\) would exceed \(1/2\) in
this form. Hence \(Q_0=0\) or \(1/3\). The latter would give
\(\beta_k^2=2/3\) or \(1/3\), impossible by the Coxeter spectrum
(\((3+\sqrt5)/8<2/3<3/4\) and \(1/4<1/3<1/2\)).

The center is therefore \((k,W)\), with \(R^2=H\). Let \(W'\)
be the other selected end of \(G_2\). The gap at \((k,W')\)
equals \(4J/3-H\in(0,.5)\). Its cap is below
\(f(\sqrt{.5})<2.329\), including the ideal possibility
\(2g/R\le1\). The cap at \((Y,W)\) is at most
\(f(\sqrt H)<3.04\) since \(\sqrt{1.04}<1.02\).
These positions have squared separation
\[
 19H/2+4J/3\ge65/6.
\]
With equal weights the sum of the caps is below \(5.369<65/12\),
half the lower bound on squared separation. This contradicts the
midpoint identity, even without any outside variance.
This treats the tangency with its own valid comparisons.

## The additional interval slice

The call to `low` with \(s=1.5\) uses \(V_*=V+1/4\).
It remains to test only \(x=1.5\), so \(H=1\). An interval outside
\(T\) ensures (2). Here \(d(Y)\le f(\sqrt{1.5})<3.4\).

If \(k\) is a fork leaf, its sibling has squared distance 2 from
\(k\), hence gap \(.5\) and cap below 2.329. The sibling's squared
distance to \(Y\) is \(r/2\). With equal weights the sum of caps
is below \(5.729\) whereas \(2V_*+r/4\ge6\).
If \(k\) is the far end of \(B_r\), use half mass on \(P_3\)
and a quarter on each opposite fork leaf. The tangency at \(P_3\)
gives cap 2. The fork leaves are selected, hence each has cap below
3.4, and their squared separation is 2. The left side of (1)
is below 5.4 while the right side is
\(2V_*+(r-3)/4+1/4\ge5.5\).

For clarity the source's variance increment follows directly when
\(s>1.49\) and the center is displaced from \(W\). The normalized
squared displacement outside \(T\) is \(1-s/R^2<.255\).
At a selected position of any noninterval factor the retained
inverse diagonals are at least \(4/3\) (the selected deletion has
no isolated node, or use `geometry.Factor`). Its nonzero contribution
would be at least \(1/3\). Thus the only displacement is a single
interval half contact, contributing \(1/4\). Hence
\(R^2=4s/3>1.49\cdot4/3\); the radius gap gives \(R^2=2\)
and \(s=1.5\). The center is \(R/2<1\) from the selected interval
end. The interval length is at least one, so the opposite wall
also has positive distance from the center. Its positive contact
is at least \(1/2\) by the Coxeter spectrum, giving distance at least \(R/2\).
Its squared height is at least two as claimed.

## Centered cuts above the interval slice

It remains to consider \(s>1.49\) with the center at \((k,W)\).
Now \(s=R^2\), and the mark relation gives
\(1/x=H/s=m_k^2\beta_k^2\ge1/2\). The squared mark is 1 or 2.
For \(x\ge1.5\), this product lies in \([1/2,2/3]\), so the
Coxeter spectrum leaves only \(1/2\) and \((3+\sqrt5)/8\).
In particular \(x=1.5\) is impossible here.

For the second value \(x=6-2\sqrt5\) lies between \(1.527\)
and \(1.528\). Both gaps are negative with magnitudes at most
\(2(1-1/1.528)<.692\). Use exactly the same distribution on
\(P_2,P_3,Y\) as for \(1<x<1.5\). Only \(P,Q\) in the estimate
for \(L\) change. They become
\[
 P=.6\sqrt{x-1}+.6\sqrt{x-1.5}+.8\sqrt x,\qquad Q=2x-1.5 .
\]
The three square roots are less than \(.727,.168,1.237\), respectively.
Hence \(4P-Q<4.553\) and \(2P-Q<1.50\). The previous estimates for
\(L-KH\) still apply.

Finally \(x=2\) forces \(s=2,\ H=1\) by \(H\ge1\) and \(s\le2\).
This is exactly the case in which the retained first-factor and
second-factor comparisons and the separate midpoint argument for
\(B_{20}+A_1\) are used. The proof replaces the low subdivisions,
including the \(G_2\) end tests, and the centered first-factor tests
that cannot have \(s=2,\ H=1\). The full arithmetic certificate
also treats the replaced tests individually.
