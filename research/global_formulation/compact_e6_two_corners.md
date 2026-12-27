# Two continuations at the outer side of the \(E_7\) quadrilateral

Use the hypotheses and notation of the
[height comparison for the retained \(E_6\)](compact_e6_side_height.md).
In particular \(X_4\le4/5,\ X_9\le11/100\) at the same marked end.
Number the two singleton walls \(n_0,n_1\) so that
\(-W\cdot n_0=0,\ -W\cdot n_1=1/2\). This numbering may exchange
the ends of the edge. The functional \(F\) is unchanged.

The \(E_6\) retains a compact simple three-face. Its \(M\) side
is the [forced quadrilateral](compact_e7_side_packing.md) bounded by
\(N,n_0,W,n_1\). At its two corners on \(W\), take the actual edges
of the three-face leaving the quadrilateral. Write \(T_i\) for the
entering wall at the other end of the edge retaining \(W,n_i\).

**If both \(T_i\) are perpendicular to the six retained walls,
then \(T_0=T_1\), and the three-face is combinatorially a cube.**
The same wall closes the two edges retaining \(N,n_i\).
This leaves the cube and the cases with at least one attachment to
the \(E_6\) for further analysis.

## Coordinates for a continuation

Write \(D=1/(4\sinh^2 K)\), \(C=\cosh K=\sqrt{1+1/(4D)}\).
For either \(T=T_i\), put \(b_j=-n_j\cdot T\), \(c=-W\cdot T\),
\(\gamma=-N\cdot T,\ \beta=-M\cdot T\). Use \(R\) for the squared
\(E_8\) projection minus one. Both \(c,b_i\) are finite, and
sphericity of \(W,n_i,T\) gives \(c^2+b_0^2<1\) for \(i=0\)
and \(c^2+cb_1+b_1^2<3/4\) for \(i=1\). The two singleton contacts
of the same wall and the projection on the long dual give
\[
\begin{split}
 R&=4D(b_0^2+b_1^2+2Cb_0b_1),\\
 U&=3\beta+2\gamma
    =\tfrac{\sqrt3}{2}\sqrt{R+1-\gamma^2}+\tfrac12\gamma,\\
 c&=\sqrt D\sqrt{R+b_0^2}-\sqrt{D+1}\,U .
\end{split}                                                        \tag{1}
\]
Indeed \(W\) has center on \(n_0\) in the
[two-end formulas](compact_e8_two_end.md). The first line follows
by resolving the other center against the two ends.

The [height bound and contact restrictions](compact_e6_side_height.md)
give \(5<D<8.25,\ 10<R<50,\ \beta\ge\cos(\pi/5)\), and
\[
 F(T)>.9939\sqrt R-.9238\sqrt{R+1-\gamma^2}.
                                                                    \tag{2}
\]
For \(\gamma\ge1/2\) one has \(R<45.5\). If \(\gamma,c>0\),
both equal \(1/2\). Each finite \(b_j\) is \(0,1/2,1/\sqrt2\)
or \(\cos(\pi/5)\), and either of the last two values forces
the other \(b\) to vanish. Thus if \(b_0,b_1>0\), either both
equal \(1/2\), giving \(R=2D(1+C)<4D+1/4\), or one is dotted,
giving \(R>9D+4D(C-1)>45.5\). For this last strict bound use
\(D\ge (1-.11^2)^2/(16\cdot.11^2)>5.04\) from
\(\tanh(K/2)\le X_9\), and \(4D(C-1)=1/(1+C)\).

If one \(b_j\) vanishes the center is at an endpoint. In (2) we can
then replace \(.9939\) by \(.99585\). Indeed the smaller of the
two endpoint heights is at least \(C-.11/(2\sqrt D)\), which
decreases in \(D\) over the stated range and is greater than
\(.99585\) at \(8.25\). For \(D\le5.64\) we can use \(.998\).

## Bounds on the \(N\) contact

Define \(k=\sqrt{(D+1/4)/(D+1)}\le\sqrt{34/37}\).
By (1), \(U\le k\sqrt R\). The expression for \(U\) increases
with \(\gamma\) for \(0\le\gamma<\sqrt{R+1}/2\), a range containing
the true value since \(\beta>0\).

* If \(\gamma=0\), then \(R<36\). Otherwise (1) gives
  \(c\ge\sqrt{DR}-\sqrt{3(D+1)(R+1)/4}>1/2\) by substitution
  of \(D=5,\ R=36\). The difference increases in both variables
  there and above by differentiation. The finite contact \(c\)
  would have order at least four, so \(F(T)\le1/\sqrt{10}\) by
  the [ridge bound](compact_long_tip_circuits.md#spherical-replacement-and-the-two-singleton-walls),
  contrary to (2).
* The only positive finite possibilities for \(\gamma\) are
  \(1/2,1/\sqrt2\). Indeed \(\gamma\ge\cos(\pi/5)\) finite gives
  \(F(T)\le\sin(\pi/5)/\sqrt5<.263\), hence \(R<22\) by (2)
  with \(\gamma=.809\). But at \(R=22\),
  \(U(.809)/\sqrt R>\sqrt{34/37}\), where \(U(z)\) denotes the
  middle expression in (1) evaluated with \(\gamma=z\).
  This ratio increases as \(R\) decreases for \(0<z\le1\).
  At \(\gamma=1/\sqrt2\) the bound \(F(T)\le1/\sqrt{10}\)
  gives \(R<27\). At \(R=27\) the ratio \(U(1/\sqrt2)/\sqrt R\)
  exceeds \(k\) for \(D\le5.5\), so this contact requires \(D>5.5\).
* Suppose \(\gamma\ge1\). Then \(c=0,\ F(T)>.0701\sqrt R\)
  by (2), so \(R<36\). If \(b_0\le1/2\), (1) and \(c=0\) give
  \[
    (3\beta+2)^2\le U^2=D(3\beta^2+b_0^2-1)
                         \le8.25(3\beta^2-3/4).
  \]
  But \(R+1=3(2\beta+\gamma)^2+\gamma^2\) gives
  \(\beta<(\sqrt{12}-1)/2<1.233\).
  The difference of the leftmost and rightmost terms is concave
  and positive at \(0,1.233\). If instead \(b_0\ge1/\sqrt2\)
  is finite, \(F(T)\le1/\sqrt{10}\) implies \(R<20.4\), whereas
  \(R\ge3(2\beta+1)^2>20.5\).
  Consequently \(b_0>1,\ b_1=0\), and this can occur only at \(T_1\).
  The endpoint improvement in (2) gives \(R<34\), since
  \((.99585-.9238)\sqrt{34}>.42\).

In the last case \(U=k\sqrt R\). Comparing with \(U(1)\) gives
\[
 k\ge\sqrt3/2+1/(2\sqrt R),\qquad
                  D>6.9,\qquad 29<R<34 .
\]
Also
\[
 \gamma=\tfrac12\left(k\sqrt R-
               \sqrt{3(1+(1-k^2)R)}\right)<1.14 .
\]
The expression increases in \(k\), and in \(R\) where positive,
so substitution of \(\sqrt{34/37},34\) suffices.

## Separation of the two walls

For distinct \(T_0,T_1\), put subscripts on \(R,\gamma\) and set
\[
 B_i=\sqrt{1+(1-\gamma_i^2)/R_i},\qquad
 L=B_0 B_1+\frac{\gamma_0\gamma_1}{\sqrt{R_0R_1}} .
\]
In the old \(E_8\) space both projections lie in the span of
\(N,U_3\), which are orthogonal. The components on \(N\) are
\(-\gamma_i\) and those on \(U_3\) are
\(-\sqrt{R_i+1-\gamma_i^2}\). Thus acuteness and the bound \(K\)
on the separation of the two centers give \(L\le C\).

First suppose both \(\gamma_i<1\). For \(g=0,1/2,1/\sqrt2\)
we have the respective strict upper bounds \(r_g=36,45.5,27\)
on \(R_i\). In each pair substitute the upper bounds into \(L\),
which decreases in each \(R_i\). The following table records
the resulting strict lower comparisons.

| Unordered pair of contacts | Lower comparison for \(L^2\) | Range contradicted |
|---|---:|---|
| \(0,0\) | \(1.05\) | All \(D>5\) |
| \(0,1/\sqrt2\) | \(1+1/22\) | \(D>5.5\) |
| \(1/2,1/\sqrt2\) or \(1/\sqrt2,1/\sqrt2\) | \(1.05\) | All \(D>5\) |
| \(0,1/2\) or \(1/2,1/2\) | \(1+1/(4\cdot5.64)\) | \(D\ge5.64\) |

For the last row with \(D\le5.64\) we claim \(R_1<30\).
Otherwise \(b_1\) finite and \(R_1\ge30\) force \(b_1=0\).
Indeed a single finite contact gives at most \(4D\), two simple
contacts give less than \(4D+1/4\), and two positive contacts with
one dotted give more than \(45.5\). Now
\[
      c=\sqrt{(D+1/4)R_1}-\sqrt{D+1}\,U(\gamma_1).
\]
For \(\gamma_1=0\), substitution of \(D=5,R_1=30\) gives
\(c>1/\sqrt2\), forcing \(F(T_1)<.263\), contrary to (2).
For \(\gamma_1=1/2\), (2) with the endpoint constant \(.998\)
implies \(R_1<42\). The displayed formula at \(5,30\) and
\(5.64,42\) then puts \(0<c<1/2\). The substitutions use the
monotonicity of the positive difference established in the
[disjoint-side calculation](compact_e6_side_height.md#contacts-with-both-disjoint-sides).
This proves the claim. Substituting \(R_1=30,\ R_0=r_{\gamma_0}\)
for the three ordered pairs in the last row now gives \(L^2>1.05\)
in each case.

It remains to test \(\gamma_1\ge1\), so \(D>6.9\) and
\(C^2<1+1/(4\cdot6.9)\).

* For \(\gamma_0=1/\sqrt2\), the lower bound
  \[
    L\ge\sqrt{(1+.5/27)(1-(1.14^2-1)/29)}
              +1/\sqrt{2\cdot27\cdot34}
  \]
  exceeds \(C\).
* For \(\gamma_0=1/2\), put \(g=\gamma_1,t=1/\sqrt{R_1}\).
  A lower bound is
  \[
   \sqrt{1+.75/45.5}\sqrt{1-(g^2-1)t^2}+gt/(2\sqrt{45.5}).
  \]
  This is concave separately in both variables. At each of the
  four corners \(g\in\{1,1.14\},\ t\in\{1/\sqrt{34},1/\sqrt{29}\}\)
  it exceeds \(1.0181>\sqrt{1+1/(4\cdot6.9)}\).
* For \(\gamma_0=0\), first \(R_0<4D\). Otherwise \(R_0>27.6\)
  gives \(c_0\ge\sqrt{DR_0}-\sqrt{3(D+1)(R_0+1)/4}>1/\sqrt2\)
  at \(D=6.9,R_0=27.6\) and above. Then \(F(T_0)<.263\),
  contrary to (2). Thus the one nonzero singleton contact is
  finite, giving \(R_0\le4D\cos^2(\pi/5)<22\).
  In the orthonormal coordinates along the long dual and the
  inward long dual of the retained \(E_7\), the direction of
  the first projection has components \((\sqrt3/2,1/2)\).
  The second projection divided by \(\sqrt{R_1}\) has components
  \((k,\sqrt{1-k^2+1/R_1})\) by (1). Their product gives
  \[
   L\ge\sqrt{1+1/22}\left(
         \tfrac{\sqrt3}2 k+\tfrac12\sqrt{1-k^2+1/34}\right).
  \]
  The right side decreases for \(k\ge.95\). At the largest
  allowed \(k=\sqrt{34/37}\) it exceeds \(1.0181\).

This exhausts the two-wall alternatives and proves \(T_0=T_1=T\).

## Completing the cube

For the common wall, \(b_0,b_1\) are finite and \(\gamma<1\).
We have \(\gamma^2+b_j^2<1\) for both \(j\). This is immediate
for \(\gamma\le1/2\). For \(\gamma=1/\sqrt2\) a failure would
require \(b_j\ge1/\sqrt2\). If \(b_j=1/\sqrt2\) then \(R=2D<16.5\).
If \(b_j=\cos(\pi/5)\) the [singleton height bound](compact_e6_side_height.md#contacts-with-the-singletons)
gives \(F(T)<.263-.809\cdot.053<.221\), whence \(R<17\) by
(2). But \(U(1/\sqrt2)/\sqrt R>\sqrt{34/37}\) for \(R\le17\).

Consequently \(E_6+N+n_j+T\) is spherical at both ends.
The [projection criterion](compact_e7_side_packing.md#all-sides-on-one-interval)
gives the corresponding vertices of the original chamber. The
four corners of the quadrilateral and their four opposite vertices
on \(T\) now have all their incident edges in the three-face
accounted for. Consecutive corners on each side share two of its
facets, and each original corner shares two facets with its
opposite. The graph of a convex polytope is connected, so the
three-face has no other vertices. This proves the cube assertion
at the stated geometric inputs, pending independent review.
