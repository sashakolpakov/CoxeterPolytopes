# The disjoint second opening on the long attachment

At a marked \(D_9\) diameter endpoint suppose \(W_2\) attaches
simply to \(n_3\) and is disjoint from \(N=n_2\), numbered from one.
Then \(g=-N\cdot W_2>1013/1000\). We use the same two endpoints,
the [first opening reductions](compact_d9_opening_rows.md), and the
[hub and leaf comparisons](compact_order_nine_branch.md#spherical-and-height-restrictions).
All other facets are unrestricted. The geometric argument awaits
independent review.

## A point between the two walls

Suppose \(1<g\le1.013\). Use \(H=rq-p,\ F(Y)=-rq\cdot Y\),
\(r=\operatorname{sech}d(p,q)\). With \(A=2g+1,\ h=\sqrt{A^2-1/2}\),
the entering normals are \(W_1=(tp+e_1)/s_1\), \(s_1=\sqrt{1-t^2}\),
and \(W_2=hp+A d_2+e_3/\sqrt2\). The [opening bound](compact_second_pair.md)
\(t\le\sqrt{79/128}\) gives
\[
 0\le -W_1\cdot W_2=(th-A/\sqrt2)/s_1<1/2
\]
already by using \(A\ge3,\ h\le\sqrt{3.026^2-1/2}\).
Thus \(t=A/(\sqrt2 h)\), decreasing in \(A\), with \(.727<t<.728\).

Write \(N+W_2=hp+V\) with \(V=(2g+1,2g,2,0,\ldots,0)/\sqrt2\).
The vector \((N+W_2)/\sqrt{2(g-1)}\) is future unit and belongs
to the chamber. Its two defining products are negative and every
other product is nonpositive by acuteness.
Put \(U=V/\|V\|\), \(a=\sqrt{.026/8.5}\), and
\(z=\sqrt{(1-a)/(1+a)}\). Applying \(F\le1\) at that midpoint gives
\[
 H\cdot U\ge\frac{h-\sqrt{2(g-1)}}{\sqrt{h^2-2(g-1)}}\ge z.
\]
The cosines \(U\cdot d_i=(4g+3)/\sqrt{l(8g^2+4g+5)}\) at the hub
and leaves, \(l=7,9\) respectively, decrease for \(g\ge1\).
For any vector \(v\) with \(0<U\cdot v\le k<z\|v\|\), Cauchy
on the complement of \(U\) gives
\[
 H\cdot v\le zk+\sqrt{(1-z^2)(\|v\|^2-k^2)}.
\]
Using the cosines at one, and squared norm \(8/9\) for the mean
of the leaves, gives exactly the hypotheses
\[
 \sqrt{1-z^2}<.324,\quad X_7<.856,\quad X_8,X_9<.803,\quad
 (X_8+X_9)/2<.781.
\]

## Transferring the hub test

Apply the linked argument from “Spherical and height restrictions”
onward. It uses the last four bounds, the support formula above,
the old spherical replacements and the original wall estimates.
In particular the ridge estimate there is used on *other* multiple
bonds. No projection onto an intersection of \(N,W_2\) is made here.
The following are all the changes in the numerical inputs.

* For a sole leaf contact \(u=\cos(\pi/l)\) of the hub wall, its
  contact with \(W_1\) is
  \((t\sqrt{4.5u^2-1}-u/\sqrt2)/s_1\). For \(l=5,7\) it remains
  in the two gaps between orders three and four, and four and five,
  respectively. With hub contact \(u=\cos(\pi/5)\) and a simple bond
  to 1, the contact with \(W_1\) is now between orders three and four.
* For a simple attachment to 1 use \(B(x)=\sqrt{14x^2+2x-.5}\).
  The test vector \(\sqrt{14}x d_7+e_1/\sqrt2+y n_7\) has square
  \(Q=B(x)^2+1+y^2-2xy\) and projection on \(U\) at most
  \[
  k=\frac{(2x+1)(2(1.013)+1)+4x(1.013+1)}{2\sqrt{8.5}} .
  \]
  At \(x=1\) use the sharper \(k=17/(2\sqrt{8.5})\), since the
  projection \((10g+7)/(2\sqrt{4g^2+2g+2.5})\) is nonincreasing
  for \(g\ge1\) (its derivative has sign \(1-g\)).
  At \((x,y)=(.9,.9),(1,1/1.05)\), respectively,
  \(B(x)-zk-\sqrt{(1-z^2)(Q-k^2)}\) exceeds .202 and
  \(\sqrt{1-1/1.05^2}\). Thus the same monotonicity and length
  tests leave only \(1.05<-W_7\cdot n_7<1.24\).
* For a leaf with a simple bond to 1 use the notation \(d(u),e\)
  of [the last two-leaf test](compact_order_nine_branch.md#both-leaf-closers-against-this-same-hub-wall).
  If \(d(u)\le\cos(\pi/5)\), replace the upper bound 1.375 there
  by 1.385, using \(t\ge3.026/\sqrt{2(3.026)^2-1}\).
  For the upper evaluation of \(e\) retain the full hub cap
  \(M=7z/\sqrt{119}+\sqrt{(1-z^2)(1-49/119)}\). Use
  \(x\le(\sqrt8(1+M^2)/(1-M^2)-1)/14\) by the hub length formula.
  The lower endpoint stays 1.134, and the two extreme evaluations
  still give \(0<e<1/2\). For greater \(d(u)\) the
  same lower endpoint 1.416 and upper endpoint 1.52 suffice.
  The tests against \(W_1\) increase in \(t\) on this interval.

The opposite-leaf and two-pure-leaf contradictions are unchanged.
This excludes the whole stated interval. The [checker](../../scripts/check_compact_d9_long_disjoint.py)
verifies the changed bounds and binds the earlier arithmetic record.
