# A finite long-tip order bound at a marked \(E_8+A_1\) end

Let \(p,q\) realize the diameter of a compact hyperbolic Coxeter
nine-polytope, with \(E_8+A_1\) at \(p\). Let \(W\) close the edge
releasing the long tip \(N\) of \(E_8\). **If the opening is finite,
its order is at most 99.** More precisely, with \(n\) the singleton
wall at \(p\) and \(c_j=\cos(\pi/j)\), the bounds are

| Contacts of \(W\) besides \(N\) | Upper bound for the order at \(N\) |
|---|---:|
| A simple bond to the old neighbour | 23 |
| None | 28 |
| \(n\) with magnitude \(1/2\) | 99 |
| \(n\) with magnitude \(c_4\) | 62 |
| \(n\) with magnitude at least \(c_5\) | 26 |

The [long-tip mask classification](compact_e8_first_masks.md)
exhausts the alternatives. This is a conditional geometric argument
awaiting independent review. Disjoint long openings remain eligible.

## The ridge and the singleton

Put \(r=\operatorname{sech}d(p,q)\), \(X=rq-p\), \(F(Y)=-rq\cdot Y\).
Thus \(X\perp p\), \(|X|^2=1-r^2\) and \(F\le1\) on the chamber.
We use the [wall height bound](compact_surviving_openings.md)
\(0\le F(T)\le.42\) on all original unit walls. Suppose
\(-N\cdot W=g=c_m\), \(m\ge10\). Write
\[
 N+W=hp+U,\quad h=-p\cdot W>0,\quad U\perp p,\qquad
 s^2=2(1-g),\quad |U|^2=h^2+s^2 .
\]
The [ridge displacement at a maximizing vertex](compact_vertex_ridge.md)
gives \(F(N+W)\le 1.145(\pi/m)^2\). Consequently
\[
 |U-hX|^2=s^2+2hF(N+W)-h^2r^2\le E(m,h)^2,\qquad
 E(m,h)=\frac{22}{7m}\sqrt{1+2(1.145)h}.
 \tag{1}
\]
For \(b=-W\cdot n\), taking the product with \(n\) gives
\(|b-hF(n)|\le E(m,h)\).

Let \(K\) be the singleton length and \(n'\) its other end wall.
The spherical replacement retains \(E_8\), so \(n'\) is perpendicular
to the whole component.
Then \(F(n)\ge\tanh(K/2)\) by evaluating \(F\) at the other endpoint.
If \(b=0\), put \(u=-W\cdot n'=h\sinh K\). By the
[two-end calculation](compact_e8_two_end.md),
\[
 hF(n)\ge\frac{u}{1+\sqrt{1+(u/h)^2}}.
\]
This lower bound increases with \(u,h\). With attachment,
\(h^2=(2g+3/2)^2-1/4\) and \(u\ge c_5\), since \(n'\) contacts
the neighbouring \(E_8\) solely at its new long tip \(W\).
Without attachment, \(h^2=4g^2-1\) and \(u\ge1/2\). At \(m\ge24\)
in the first case, or \(m\ge29\) in the second, the displayed lower
bound exceeds (1). Use \(1-(22/(7m))^2/2\le g\le1\), taking the
lower value at the threshold for the lower bound, and one in (1).

For \(b>0\), \(h^2=4g^2+b^2-1\), and \(b<1\) since \(n,W\)
are retained together at the new vertex. If \(b\ge c_4\) then
\(F(n)\le\sqrt{(1-b^2)/5}\) by the
[multiple-bond comparison](compact_walls/diameter_walls.md).
For \(b=c_4\), \(b-.3163\sqrt{3.5}>E(63,\sqrt{3.5})\).
For \(b\ge c_5\), \(c_5-.263\cdot2>E(27,2)\).
These give the two upper bounds for multiple bonds to the singleton.

## Comparing the middle closer

It remains to exclude \(b=1/2,\ m\ge100\). Now
\[
 g>.9995,\quad 1.8<h=\sqrt{4g^2-3/4}<1.803,\quad
 E(m,h)<.0715,\quad F(n)>.237 .
\]
Use component numbering with long and middle tips 4 and 6.
Let \(T=Dp+V,\ V\perp p\), close the middle edge, and put
\[
 a=-T\cdot n_6,\quad t=-T\cdot n,\quad e=-T\cdot N,\quad
 v=-T\cdot W,\qquad \lambda=v+e=hD-U\cdot V .
\]
The contacts with \(E_8\) are \(a\ge c_4\) and at most one
simple attachment at \(j=4,5,7\), by the
[retained \(D_7\) comparison](compact_e8_eight_middle.md#two-contacts-of-the-middle-closer).
This includes dotted \(a\), since the retained Gram is unchanged.
Without attachment \(a=c_4\) gives the
[affine fork](compact_e8_five_closers.md), so \(a\ge c_5\).
In particular \(T\ne W\). The inverse \(E_8\) Gram gives
the following table, with \(z\) an auxiliary scalar. The last
column uses the actual singleton contact \(b=1/2\) of \(W\).

| Attachment | \(z\) | \(D^2\) | \(U\cdot V\) |
|---|---|---|---|
| none | \(2a\) | \(2z^2-1+t^2\) | \(2gz+t/2\) |
| 4 | \(2a+1/2\) | \(2z^2-1/2+t^2\) | \(2g(z+1/2)+t/2-1/2\) |
| 5 or 7 | \(2a+7/4\) or \(2a+5/4\) | \(2z^2-1/8\) | \(2g(z+1/4)\) |

Indeed the respective retained squared projections are \(0,1/2,7/8\)
and their sum with \(t^2\) must be below one. Thus \(t=0,1/2\)
at 4 and \(t=0\) at 5 or 7. The inverse entries
\((C_{64},C_{44}),(C_{65},C_{45}),(C_{67},C_{47})\) needed for
these substitutions are the pairs \((4,4),(14,8),(10,6)\).

Set \(Y=V-(D/h)U\). Direct expansion gives
\[
 |Y|^2=1+2\lambda D/h+s^2D^2/h^2,\qquad
 (U-hX)\cdot U=s^2+hF(N+W)\ge0 .
\]
Since \(hF(T)-\lambda=(U-hX)\cdot V\), (1) now yields
\[
 \lambda\le h F(T)+.0715
 \sqrt{1+2\lambda D/h+s^2D^2/h^2}.
 \tag{2}
\]
The cancellation of the large \(D^2\) term is useful even when
the opening at the middle tip is disjoint.

In all rows \(U\cdot V\le1.415D+.90\), and when \(e=0\) the
constant .90 can be replaced by .54. To check these, use
\(\sqrt{D^2+w}\le D+w/(2D)\) in the table.

* With no attachment \(D>2\), and the excess over \(1.415D\)
  is at most \(.354(1-t^2)+t/2<.54\).
* At 4, \(D>2.6\) and the excess is at most
  \(.75+1.415/(4\cdot2.6)<.90\).
* At 5 or 7, \(D>3\) and the excess is at most
  \(.5+1.415/(16\cdot3)<.54\).

If \(\lambda\ge1\), then \(.385D\le\lambda+.90\) gives
\(D<5\lambda\). Dividing (2) by \(\lambda\), using \(F(T)\le.42\),
\(s\le22/700\), gives a right side strictly below one.
If \(e=0,\ \lambda\ge c_4\), we now know \(c_4\le v<1\), so
\(F(T)\le1/\sqrt{10}<.3163\). Here \(D<4.6\lambda\) by the
sharper estimate. Again (2) divided by \(\lambda\) is impossible.
The respective upper bounds in these two tests are
\[
 \frac{1.803 f}{l}+.0715
 \sqrt{l^{-2}+2k/1.8+(22k/(700\cdot1.8))^2},
 \qquad (l,k,f)=(1,5,.42),\ (c_4,4.6,.3163).
\]

## The last spectral gaps

With \(e=0\) the only possible \(v\) are \(0,1/2\).
At attachment 4 we have \(e=1/2\), so \(\lambda<1\) forces \(v=0\).
For fixed \(g,t\), the value \(v=hD-U\cdot V-e\) increases with
\(z\) in every row, since \(\sqrt2 h>2g\).

* At 5 or 7 the lower bound \(z\ge2c_4+5/4\) gives
  \(v\ge1.8\sqrt{2z^2-1/8}-2(z+1/4)>1/2\).
* At 4,
  \[
  v=h\sqrt{8a^2+4a+t^2}-2g(2a+1)-t/2 .
  \]
  This increases in \(g\) since \(4g/h>2\) and \(D\ge2a+1\).
  When \(t=0\), the zero in \(a\) lies strictly between
  \(c_4,c_5\). When \(t=1/2\), it lies strictly between
  \(c_9,c_{10}\). Evaluate the smaller order at \(g=1\)
  and the larger one at \(g=.9995\).
* Without attachment, minimizing over \(t\) gives
  \(v\ge\sqrt{4g^2-1}\sqrt{8a^2-1}-4ga>0\);
  the strict sign already follows at \(a=c_5\) using \(g=.9995\)
  in the radical and one in the subtracted term. Thus \(v=1/2\).
  If \(t=0\), the value \(1/2\) lies strictly between the results
  at \(a=c_5,c_6\). If \(t=1/2\), the three walls \(W,n,T\)
  are an affine triangle. Finally \(t\ge c_4\) gives
  \(F(T)\le.3163-c_4(.237)\) from the multiple bond to \(n\).
  Since \(.385D\le1/2+.54\), we have \(D<2.71\), and (2)
  gives a strict upper bound below \(1/2\).

The [rational checker](../../scripts/check_compact_e8_long_order_cap.py)
binds the [ridge receipt](../../results/compact_vertex_ridge2_20261226.json)
and verifies the strict comparisons using square-root and path
determinant enclosures. All bounds use the same \(q\). No upper bound
on a dotted middle contact or on the number of facets was assumed.
