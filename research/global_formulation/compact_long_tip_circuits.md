# Singleton contacts of a finite long-tip wall

Let \(p,q\) be the marked endpoints of a diameter in a compact Coxeter
nine-polytope, with link \(E_8+A_1\) at \(p\). Write
\(r=1/\cosh d(p,q)\) and \(F(Z)=-rq\cdot Z\). Take the old long tip
\(N\), the wall \(W\) that enters across its edge, and the singleton
walls \(n,n'\) at the two ends of the edge retained by \(E_8\).
Use outward unit normals throughout. Set

\[
  \gamma=-N\cdot W=\cos(\pi/m),\qquad
  b=-n\cdot W,\qquad b'=-n'\cdot W,\qquad P=-p\cdot W .
\]

We consider every **finite** order \(m\). The following restrictions use
the [seven-dimensional radius estimate](compact_walls/projections.md#full-coverage-at-four-fifths-in-dimension-seven)
and the [marked height estimate](compact_surviving_openings.md) with
the [diameter specialization](compact_diameter_pair.md).

* If \(b>0\), the bond to \(n\) has order 3, 4 or 5. At orders 4 and
  5 one has \(b'=0\). Order 5 also requires \(m\ge7\).
* For \(m\ge50\) one has \(b>0\).
* For \(m\ge100\) the only possibilities are
  \((b,b')=(1/2,0),(1/2,1/2)\). In each case \(W\) is perpendicular
  to the retained \(E_7\) and is the same long-tip closer at both ends.

These tests apply to a single marked endpoint for every facet count.
No extremality at the other end of the singleton edge is required.

## Spherical replacement and the two singleton walls

Put \(K=d(p,p')\) for the length of the singleton edge and
\(X=F(n)\). Its second vertex and its opposite singleton normal satisfy

\[
 p'=\cosh K\,p-\sinh K\,n,\qquad
 n'=\sinh K\,p-\cosh K\,n .
\]

Thus \(F(p')\le1\) gives \(\tanh(K/2)\le X\). In particular
\(X\le21/50\) implies \(\cosh K\le2941/2059<143/100\).
The [two-end projection formulas](compact_e8_two_end.md) give

\[
 D=P^2-b^2,\qquad
 K=\operatorname{arsinh}(b/\sqrt D)+\operatorname{arsinh}(b'/\sqrt D),
 \qquad
 X\ \ge\ \frac{b+b'}{\sqrt{D+b^2}+\sqrt{D+(b')^2}} .
\]

Here \(D\) is the squared \(E_8\) projection of \(W\) minus one.
The [exterior-wall estimate](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8)
gives \(D\ge\varphi=(1+\sqrt5)/2\). At least one of \(b,b'\)
is positive. Every positive contact is at least \(1/2\).

At the replacement vertex, \(W\) extends \(E_7+n\). By the
[spherical classification](compact_e8_first_masks.md) it is perpendicular
to \(E_7\), in which case \(D=4\gamma^2-1<3\), or it attaches by one
simple bond and gives a new \(E_8\), in which case \(b=0\) and
\(D=(2\gamma+3/2)^2-1/4<12\). In all cases \(P<7/2\).
When \(b>0\) it is a finite contact, \(W\perp E_7\), and \(P<2\).

If \(T\) is either \(n\) or \(n'\) and \(c=-T\cdot W\) is a finite
contact of order at least four, then

\[
                  F(T)\le \sqrt{(1-c^2)/5}.                         \tag{1}
\]

Indeed \(T,W\) cut out a compact Coxeter seven-face. Projection of
\(rq\) to their normal plane has squared length at most \(1/5-r^2\)
by the [ridge projection argument](compact_d9_second_bond_gap.md#projection-onto-the-physical-ridge).
The inverse Gram gives this squared length as
\((F(T)^2+2c F(T)F(W)+F(W)^2)/(1-c^2)\).
All heights in the numerator are nonnegative.

If \(b\) has order at least six, then
\[
 X>\frac{\sqrt3/2}{2+\sqrt3}>\frac1{2\sqrt5},
\]
using \(D<3\) and the first summand of \(K\). This contradicts (1).
If \(b\ge1/\sqrt2\) and \(b'>0\), monotonicity in the two summands of
\(K\) gives
\[
 X>\frac{1/\sqrt2+1/2}{\sqrt{7/2}+\sqrt{13/4}}
   >\frac1{\sqrt{10}},
\]
again impossible. Finally at \(b=\cos(\pi/5)\) and \(m\le6\),
\(D\le2\) gives
\[
 X\ge\frac{b}{\sqrt{2+b^2}+\sqrt2}>\frac{53}{200}>
                 \sqrt{(1-b^2)/5}.
\]
For instance \(809/1000<b<810/1000\), \(\sqrt{2+b^2}<163/100\)
and \(\sqrt2<1415/1000\) suffice.

## Using the whole high-order ridge

Let \(\theta=\pi/m\), \(\sigma=2\sin(\theta/2)\),
\(H=rq-p\), and \(V=N+W-Pp\). Both vectors lie in the Euclidean
tangent space at \(p\). For \(m>6\) the
[uniform displacement above the ridge](compact_d9_second_bond_gap.md#a-neighborhood-of-the-entire-ridge)
depends only on the pair \(N,W\), its order and the seven-face radius.
Every other wall with a positive contact to the pair has squared normal
projection at least \(1/(4\sin^2\theta)>1\). This permits a displacement
of length \(\operatorname{arcosh}(1/(2\sin\theta))\) over every point
of the ridge, in every inward unit direction of its normal plane.
The remaining walls are perpendicular to that plane and keep their
signs. Applied to the projected centre and a farthest point of the
ridge, this gives \(\|\Pi_{\langle N,W\rangle}(rq)\|\le\varphi\sin\theta\).
In particular

\[
 \begin{split}
 F(N)+F(W)&\le\varphi\sigma^2,\\
 \|V-PH\|^2
   &=\sigma^2+2P(F(N)+F(W))-P^2r^2
     \le(1+2P\varphi)\sigma^2 .
 \end{split}
\]

Both \(n,n'\) are perpendicular to \(N\). Their spatial projections at
\(p\) have lengths \(1,\cosh K\), respectively. Pairing the same error
vector with each yields

\[
 |b-PX|\le\epsilon,\qquad
 |b'-P F(n')|\le\epsilon\cosh K,\qquad
 \epsilon=\sqrt{1+2P\varphi}\,\frac{\pi}{m}.                         \tag{2}
\]

If \(b=0\) then \(b'\ge1/2\), \(P=\sqrt D\), and the length inequality
gives
\[
 P X \ge \frac{1/2}{1+\sqrt{1+1/(4\varphi)}}>\frac{24}{100}.
\]
For \(m\ge50\) we have \(\epsilon<223/1000\), a contradiction.

Now take \(m\ge100\). If \(b\ge1/\sqrt2\), then \(P<\sqrt{3+b^2}\)
and (1) yields
\[
 b-PX>b-\sqrt{(3+b^2)/10}
          \ge1/\sqrt2-\sqrt{7/20}>11/100 .
\]
The middle expression increases with \(b\), while \(P<2\) implies
\(\epsilon<87/1000\). This forces \(b=1/2\).
Thus \(P<\sqrt{13}/2\), \(\epsilon<83/1000\), and
\(\epsilon\cosh K<12/100\). All three estimates on \(\epsilon\)
follow from \(\pi<22/7,\ \varphi<13/8\).

If \(b'\ge1/\sqrt2\) is finite, (1) at \(n'\) gives
\[
 b'-P F(n')>1/\sqrt2-\sqrt{13/40}>13/100 .
\]
If \(b'>1\), the bound on every unit wall gives
\(b'-P F(n')>1-21\sqrt{13}/100>24/100\).
Parallel walls would be parabolic and are excluded by compactness.
This proves \(b'=0\) or \(1/2\). For either value,
\(E_7+W+n'\) is spherical. The acute-angled face criterion puts
these nine walls at the other endpoint of the long-tip edge from
\(p'\). Explicitly, projection of a strict interior point off these
normals adds a nonnegative combination of them by inverse positivity,
so all other walls keep their strict signs. Normalization gives a
vertex distinct from \(p'\).

In the two remaining cases the singleton length is fixed by \(m\).
Writing \(u=\operatorname{arsinh}(1/(2\sqrt{4\gamma^2-1}))\),
one has \(K=u\) or \(2u\), respectively. These restrictions alone
leave both high-order families to be tested against the other walls.
