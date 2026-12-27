# A pure second wall cannot meet the first entering wall simply

Take a selected diameter pair \(p,q\) in compact dimension nine with
\(D_9\) at \(p\). Assume the [first opening restrictions](compact_d9_opening_rows.md),
the [second-axis bound](compact_high_second_hub.md), the marked wall
height cap and the multiple-bond ridge bound used there. Number from
one at the long tip. If \(W_2\) is perpendicular to the full diagram
retained on the second edge, then \(W_1\perp W_2\). The argument allows
any number of other facets and is conditional on these inputs and
independent review.

## Bounds in the second direction

Use the [same frame and notation](compact_high_second_hub.md#notation-and-two-bounds)
throughout. In particular \(H=rq-p,\ F(Y)=-rq\cdot Y\),
\(r=\operatorname{sech}d(p,q)\), and \(X_i=H\cdot d_i\) for the inward
unit directions. Every unit wall has \(0\le F(T)\le.42\).
The [first pair comparison](compact_second_pair.md) leaves only
\(-W_1\cdot W_2=1/2\) to exclude. Thus with \(C=\cosh L_2\),
\[
 W_1=(tp+e_1)/s,\quad s=\sqrt{1-t^2},\quad
 W_2=\sqrt{C^2-1}\,p+C d_2,\quad
 t\sqrt{C^2-1}=C/\sqrt2+s/2 .
\]
The upper bound \(t\le\sqrt{79/128}\) gives
\(15C^2-56C-365/4\ge0\), hence \(C>4.959\).
The height of \(W_2\) and \(X_2<.917\) give \(C<6.1\).
The contact equation gives \(t>.769\) by testing .769 at \(C=6.1\)
since its left side minus its right side is increasing in both
variables here. Consequently
\[
 X_2\ge(\sqrt{C^2-1}-.42)/C>z=.8947 .
\]
For a vector \(T=b p+v\), set \(k=v\cdot d_2,\ Q=\|v\|^2\).
If \(0<k<z\sqrt Q\), Cauchy on the complement of \(d_2\) gives
\[
 F(T)\ge J(b,k,Q)=b-zk-\sqrt{(1-z^2)(Q-k^2)}.                 \tag{1}
\]
In particular \(X_7<.856,\ X_8,X_9<.816\), giving
\(\cosh L_7<6.49,\ \cosh L_j<4.99\) for each leaf \(j\).
For two walls with contact magnitude \(d\), use the
[ridge and perpendicular-foot bounds](compact_order_nine_branch.md#spherical-and-height-restrictions).
For \(1/\sqrt2\le d<1\) they give
\(F(T)+dF(T')\le\sqrt{(1-d^2)/5}\) and
\(F(T+T')\le\sqrt{(2-2d)/5}\) by projection onto the same normal pair.
For \(d>1\) they give \(F(T)+F(T')/d\le\sqrt{1-d^{-2}}\)
and its reverse. Parallelism is impossible.

## Spherical replacements and the hub

The [retained path argument](compact_high_second_hub.md#leaf-replacements)
at leaf \(j\) still excludes a simple contact at 7 and both double
attachments. With a simple contact at 2, the length cosine is
\(4.5a+1\) for released contact \(a\). Orders four and six are
affine and orders from seven on exceed 4.99 in length cosine.
At order five the product magnitude with \(W_1\) is
\((t\sqrt{4.5a^2+2a}-(a+1)/\sqrt2)/s\), strictly between
\(1/2\) and \(1/\sqrt2\).

With \(k\) the other leaf write \(D_j=(e_1+\cdots+e_8\pm e_9)/\sqrt2\),
using opposite signs at the two leaves. The remaining possibilities
for the leaf wall \(T_j\) have form
\[
 T_j=f(a)p+aD_j+b e_1/\sqrt2+cD_k .
\]
Here are the bounds from \(F(T_j)\le.42\) in the first row and
\((4.5a+.5b+3.5c)/\sqrt{2.5}<4.99\) in the other rows.

| Row | Retained contact | \(b,c\) | \(f(a)^2\) | Strict upper bound on \(a\) |
|---|---|---|---|---|
| P | None | \(0,0\) | \(4.5a^2-1\) | 1.52 |
| L | Simple at 1 | \(1,0\) | \(4.5a^2+a-.5\) | 1.65 |
| K | Simple at the other leaf | \(0,.5\) | \(4.5a^2+3.5a+.125\) | 1.37 |

For the actual hub closer \(W_7\) put \(x=-W_7\cdot n_7\).
Use the [hub table for length cosine below 6.49](compact_order_nine_branch.md#the-hub-closer).
The length, affine and spherical deletion tests use only this hub
bound and the excluded leaf attachments. The following details
replace the tests involving the first time or the angular bounds.

* When \(x=1/2\) and just a double bond at 1 is retained, the
  induced star centered at 7 on \(6,7,8,9,W_7\) is affine.
* For order four with two simple leaf contacts put \(b'=1,\ B=1/2\).
  For \(x\ge\cos(\pi/5)\) with just one leaf contact of magnitude
  \(b'\) put \(B=(b')^2\). The table leaves orders three through
  five there. Set \(Q=14(x+b'/2)^2+B,\ k=2x+b'\).
  In each case (1) gives \(J(\sqrt{Q-1},k,Q)>.42\) at the lower
  endpoint of \(x\), using .809 in the second case. The wall height
  increases with \(x\) for fixed \(H\), since the time derivative
  exceeds \(\sqrt{14}\) and the spatial derivative has that norm.
* At a sole leaf contact of order five, \(W_7,n_j,n_7,n_k\) form
  \(H_4\). With \(a=\cos(\pi/5)\), put
  \[
    T=W_7+(3a/2)n_j+a n_7+(a/2)n_k
      =\sqrt{4.5a^2-1}\,p+(a/\sqrt2)(e_1+\cdots+e_6).
  \]
  Projection of \(rq\) off the four normals gives a future timelike
  vector whose normalization lies in the chamber by inverse positivity
  and acuteness. Since \(F\le1\) there, the norm of the projection
  of \(rq\) onto their span is at most one. Hence \(F(T)\le
  \sqrt{1-1.5a^2}<.136\). But (1) at \(k=a,\ Q=3a^2\) gives \(F(T)>.159\).
* For order seven,
  put \(a=\cos(\pi/7)\), \(h=\sqrt{4.5a^2-1}\). Then
  \(.96<(th-a/\sqrt2)/s<1.04\). Thus \(F(W_7+.96W_1)<.275\)
  on either side of one. Also \(F(W_7+a n_j)\le\sin(\pi/7)/\sqrt5\).
  Take their weighted mean with weights \(1/5,4/5\).
  Its lower bound from (1) exceeds the resulting upper bound.
  To compute it one may decrease \(t\) to .769 since \(F(W_1)\)
  increases with \(t\) at fixed \(H\). Set \(w=.192/\sqrt{1-.769^2}\).
  The mean has time \(h+.769w\), projection \(k=a+w/\sqrt2\)
  and spatial square \(k^2+w^2/2+5.08a^2/2\).
* For a pure hub or a simple bond at 6 the unchanged estimates
  in the table use \(X_7<.856\). For a simple bond at 1 put
  \(B(x)=\sqrt{14x^2+2x-.5}\). Then
  \(W_7=B(x)p+\sqrt{14}x d_7+e_1/\sqrt2\).
  Apply (1) to \(W_7+y n_7\) with \(k=2x+.5\) and
  \(Q=B(x)^2+1+y^2-2xy\). At \((x,y)=(.9,.9),(1,1/1.05)\)
  respectively it exceeds .202 and \(\sqrt{1-1/1.05^2}\).
  Monotonicity in \(x\) for fixed \(y,H\) excludes the finite
  orders from seven on and \(1<x\le1.05\). Six is affine.

For the simple attachment at 1 with \(x=\cos(\pi/5)\), each of
the three leaf contacts with \(W_7\) is still below \(1/2\) at
its new upper bound. The [six pairings](compact_d9_simple_second.md#both-leaves-at-order-five)
therefore give the same contradiction. We are left with that
attachment and \(1.05<x<1.24\), using \((14x+1)/\sqrt8<6.49\).

## Four choices for each leaf

Put \(B=B(x),\ L=7x+.5\). The hub and leaf walls are distinct
because the leaf wall retains 7. Write
\[
 e=-W_7\cdot T_j=B f(a)-L(a+c)-(x+.5)b .
\]
The contact increases in \(a\) since \(f'(a)>\sqrt{4.5}\) and
\(\sqrt{4.5}B>L\). For the L row we have \(a>.809\) by the affine
order-four exclusion, so \(\sqrt{14} f(a)>7a+1\).
For P, \(e\ge0\) already requires \(a>1\) since \(L^2=3.5B^2+2\).
For K, orders four and five would close 7 as well, and six is affine.
Thus \(a>.9\) and \(f(a)>\sqrt{3.5}(a+.5)\).
These inequalities and \(B'(x)>\sqrt{14}\) give monotonicity in \(x\)
on the respective ranges.

In K, \(e<1/2\) at \(x=1.14,a=1.37\).
Above \(x=1.14\) the hub length forces \(X_7>.844\), so
\[
 H_8^2+H_9^2\le1-X_2^2-(\sqrt7 X_7-\sqrt2 X_2)^2/5 .
\]
The expression decreases in both projections on this range.
Substitution gives \(X_j<.809\) and hence \(a<1.30\) by length.
Again \(e<1/2\) at \(x=1.24,a=1.30\).
Thus \(e=0\), whence \(a<1.03\) by evaluation at \(x=1.05\).
But \(F(T_j)\ge f(a)-\sqrt{4.5}(a+.5)(.816)\) exceeds .202
from \(a=.9\) on and .240 from \(a=1\) on. This contradicts
the ridge or foot bound, excluding K.

For P and L the upper endpoints give \(e<1\). If \(e\ge1/\sqrt2\),
then \(a>1.36\) or \(a>1.49\) respectively by evaluation at \(x=1.24\).
Inequality (1) at \(x=1.05\) and monotonicity give \(F(W_7)>.28\).
Adding \(F(T_j)\ge f(a)-\sqrt{4.5}a(.816)-bt/\sqrt2\) exceeds
\(\sqrt{(2-\sqrt2)/5}\), contradicting the ridge bound. Thus
\(e=0\) or \(1/2\). In both rows \(a>1\) by evaluating \(e\) at
\(a=1,\ x=1.24\). The two leaf closers are distinct.

## The two leaves together

For each choice of \(b,e\) use the unique positive root of
\[
 (B^2-2)a^2-(2Lw-bB^2)a-w^2-(1-b/2)B^2=0,\qquad
 w=b(x+.5)+e .
\]
This follows by squaring the contact identity. Denote the data
of the second leaf by primes. Test the contact with \(W_1\) in L,
\((tf(a)-(a+1)/\sqrt2)/s\), using the two endpoints for \(t\).
For \(T=T_8+T_9\) the mutual contact and the inputs to (1) are
\[
 d=f(a)f(a')-3.5aa'-(ba'+b'a+bb')/2,\quad
 h=f(a)+f(a'),\quad k=a+a'+(b+b')/2,\quad Q=h^2+2-2d .
\]
Discard contacts outside the Coxeter spectrum. When \(d>1/2\)
the bound on \(F(T)\) is \(M=\sqrt{(2-\sqrt2)/5}\) for finite
contact, or \(M=2\sqrt{(d-1)/(d+1)}\) by adding the two foot
bounds in the disjoint case. If (1) alone does not suffice, use
the same \(H\) on \(W_7+n_7/x+T/2\). Its height is at most
\(\sqrt{1-x^{-2}}+M/2\). Its time and projection are
\(b_*=B+h/2,\ k_*=2x+.5+k/2\), and its spatial square is
\[
 b_*^2+1+(2-2d)/4-(e+e')+1/x^2-2 .
\]
Indeed both leaf walls are perpendicular to \(n_7\).

The [checker](../../scripts/check_compact_d9_pure_simple.py)
uses 4,096 closed equal subintervals of \([1.05,1.24]\) and all
ten unordered pairs of choices on each interval. Whenever the
contact interval includes one, both height bounds must fail to
obtain an exclusion by that test. Its arithmetic is independent of
the number of facets. The checker does not establish the inherited
geometric classifications or change a registered model.
