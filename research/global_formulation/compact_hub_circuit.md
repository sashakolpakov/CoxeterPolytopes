# A fork test and a second-order bound at a marked \(D_9\) end

Number the old walls from **one** at the long tip. The trivalent node
is 7 and its two leaves are 8 and 9. Let \(p,q\) be the selected
diameter pair, \(r=\operatorname{sech}\Delta\),
\(H=rq-p\), and \(X_i=H\cdot d_i\) for the inward unit edge
directions at \(p\). Assume the [marked \(D_9\) opening
reductions](compact_d9_opening_rows.md) and the
[wall height bound](compact_surviving_openings.md).

If the second opening is finite, then
\[
      X_7>79/100 \quad\text{or}\quad
      \max(X_8,X_9)>74/100 .
\]
For both attachments of the second wall this implies
**order at most 16**. The two attachments use different comparisons
with the fork test. The argument permits any
number of additional facets. This is an analytic restriction pending
review, with no change to the registered model or accepted bounds.

## The actual closer at the fork

Take the wall \(W=h p+u\) at the other end of edge 7. Write
\(\beta_i=-W\cdot n_i\), \(\gamma=\beta_7\), and
\(C=G_{D_9}^{-1}\) in unit-normal coordinates. In the standard
orthonormal tangent coordinates the first seven \(d_i\) are the
normalized prefix sums. The last two are
\((e_1+\cdots+e_8\pm e_9)/3\). The old stem normals are
\((-e_i+e_{i+1})/\sqrt2\), with the two end normals
\((-e_8\pm e_9)/\sqrt2\). Thus
\[
 A=u\cdot d_7
   =\frac{14\gamma+\sum_{i=1}^6 2i\beta_i+7(\beta_8+\beta_9)}
          {\sqrt{14}},\qquad
 B=\|u-A d_7\|^2
   =\beta_{1:6}^{\mathsf T}G_{A_6}^{-1}\beta_{1:6}
       +\beta_8^2+\beta_9^2 .
\]
Here \(1:6\) includes both ends. The new vertex retains
\(A_6+A_1+A_1\), so \(B<1\). The unit norm and incidence
at edge length \(L\) give
\[
 h^2=A^2+B-1,\qquad \tanh L=h/A,\qquad
 \cosh L=A/\sqrt{1-B}.
\]
Comparison with the same \(q\) gives \(X_7\ge\tanh(L/2)\).
In particular \(\cosh L\ge433/100\) suffices for \(X_7>79/100\),
since \(333/533>(79/100)^2\).

At least one \(\beta_i\) is at least \(1/\sqrt2\). Otherwise the
diagram consisting of the old vertex and \(W\) is simply laced and
indefinite, since \(h>0\). A nonspherical simply laced diagram
contains an affine subdiagram, forbidden in a compact chamber.
This uses the same [finite and affine diagram
criterion](compact_walls/joint_returns.md#a-disjoint-opening-at-the-long-tip-of-d_9)
as the retained \(D_8\) test. In particular a star with three
leaves and orders \(4,3,3\) is forbidden. Its central Schur pivot
is \(1-1/2-1/4-1/4=0\).

The following cases cover the full retained spherical extension and
allow arbitrary dotted contact at the released wall. In the table all
numbers are lower bounds, and \(P=\sqrt{14}A\). Every row gives
\(P^2\ge14(433/100)^2(1-B)\) by rational comparison.

| Contacts | \(P\) | \(B\) |
|---|---:|---:|
| Order four at 7, two further contacts among 6, 8, 9 | \(14(707/1000)+7\) | 0 |
| \(\gamma\ge\cos(\pi/5)\), a stem contact in 1 through 6 | \(14(809/1000)+1\) | \(3/7\) |
| \(\gamma\ge\cos(\pi/5)\), a leaf contact | \(14(809/1000)+7/2\) | \(1/4\) |
| Heavy contact at 6 | \(12(707/1000)\) | \(6/7\) |
| Heavy contact at 1 and \(\gamma=1/2\) | \(7+2(707/1000)\) | \(6/7\) |
| Heavy leaf and \(\gamma=1/2\) | \(7+7(707/1000)\) | \(1/2\) |
| Heavy leaf and a second leaf contact | \(7(707/1000+1/2)\) | \(3/4\) |
| Heavy leaf and a stem contact in 1 through 6 | \(7(707/1000)+1\) | \(1/2+3/7\) |

Here a heavy contact means magnitude at least \(1/\sqrt2\).
The first row is compulsory at order four, since any two untouched
neighbors at 7 with \(W\) give the forbidden star. For the remaining
rows the inverse \(A_6\) diagonal is \(2i(7-i)/7\) and the inverse
is entrywise positive. A heavy retained stem contact can only occur at
1 or 6 by \(B<1\). Its cost is at least \(6/7\), leaving no room for
another retained contact, and order five or greater would itself cost
more than one. If it is at 1 and \(\gamma=0\), the order-four bond
extends the entire fork to an affine diagram. Explicitly the positive
null vector has coefficient 1 along the chain from 1 to 7,
\(1/\sqrt2\) at \(W\), and \(1/2\) at the leaves.

Two singleton supports remain.

* A sole contact at 7 must have \(\gamma\ge\cos(\pi/5)>809/1000\).
  Now \(u=A d_7\), \(A=\sqrt{14}\gamma>3\), so
  \(0\le-rq\cdot W=h-A X_7\le21/50\) yields
  \(X_7\ge\sqrt{1-A^{-2}}-(21/50)/A>79/100\).
* Let the sole contact be at leaf \(j\), with magnitude \(a\).
  Order four would give an affine diagram on \(W,j,7,6\) and the
  other leaf. Indeed the coefficients on \(j,7\) are 1, on \(W\)
  they are \(1/\sqrt2\), and on the two remaining nodes \(1/2\).
  Order six would give the affine path \(6,3\) on \(W,j,7\).
  The new vertex retains \(j\), so this contact is finite.

For order five on that leaf, \(h^2=9a^2/2-1\) and
\(u\cdot e_1=a/\sqrt2\). The pure first closer is
\(w_1=(tp+e_1)/\sqrt{1-t^2}\), where finiteness of the second
opening implies \(1/\sqrt2<t\le\sqrt{439/800}<741/1000\).
Its product with \(W\) satisfies
\[
 1/2 < -w_1\cdot W
       =\frac{t h-a/\sqrt2}{\sqrt{1-t^2}}<7/10 .
\]
For instance \(1.394<h<1.397\), \(.571<a/\sqrt2<.573\)
and \(.671<\sqrt{1-t^2}<.708\) suffice. This is a forbidden gap
between orders three and four.

For order \(k\ge7\), \(u=A_j d_j\) with
\(A_j=3a/\sqrt2>1.909\). Projection to the actual Coxeter ridge
of \(W,n_j\) gives the [seven-dimensional
radius estimate](compact_d9_second_bond_gap.md#projection-onto-the-physical-ridge)
\(-rq\cdot W\le\sin(\pi/k)/\sqrt5<.202\). Indeed the squared
projection of \(rq\) dominates \((-rq\cdot W)^2/\sin^2(\pi/k)\)
by the joint inverse Gram and the two nonnegative heights. Consequently
\[
 X_j\ge\sqrt{1-A_j^{-2}}-.202/A_j>.74 .
\]
The elementary bounds used here are
\(\cos(\pi/7)>.9\), obtained by substituting \(22/49\) into
\(1-x^2/2+x^4/24-x^6/720\), and \(\sin(\pi/7)<22/49\).
This proves the dichotomy.

## Exclusion of the long attachment from order 17

Let \(m\ge17\), \(g=\cos(\pi/m)\), \(s=2\sin(\pi/(2m))\).
For the long attachment of the second wall \(w_2\), the
[ridge calculation](compact_d9_second_order_cutoff.md) gives
\[
 n_2+w_2=b p+V,\qquad b^2=4g^2+4g+1/2,\qquad
 V=(2g+1,2g,2,0,\ldots,0)/\sqrt2 .
\]
Here \(V^2=b^2+s^2\). The [whole-ridge
displacement](compact_d9_second_bond_gap.md#a-neighborhood-of-the-entire-ridge)
gives \(H\cdot V\ge b-\varphi s^2\), with
\(\varphi=(1+\sqrt5)/2\). Set \(U=V/\|V\|\). Since
\(g>.98\), \(b>2.87\), \(\varphi<1.619\), \(s<22/119\),
\[
 H\cdot U\ \ge\ 1-\left(\frac{\varphi}{b}+\frac1{2b^2}\right)s^2
   > .9784 .
\]
This uses \((1+v)^{-1/2}\ge1-v/2\) at \(v=s^2/b^2\).
The cosines \(U\cdot d_i\) at 7 and at either leaf equal
\((4g+3)/\sqrt{j(8g^2+4g+5)}\) with \(j=7,9\) respectively.
They decrease on \([.98,1]\) since the derivative has the sign of
\(14-16g\). The upper bounds at \(.98\) are \(.643,.568\).

For \(a=H\cdot U\), \(c=U\cdot d_i\), the norm bound
\(\|H\|<1\) gives \(X_i\le ac+\sqrt{(1-a^2)(1-c^2)}\).
This expression decreases in \(a\) and increases in \(c\) when
\(0<c<a<1\). Substitution of \(a=.9784\) and the two upper
bounds on \(c\) gives \(X_7<.79\) and both leaf heights below
\(.74\). Squaring the positive difference between each target and
\(ac\) verifies both rational comparisons. This contradicts the
fork test at the same \(p,q\).

## Exclusion of the fork attachment from order 17

Write \(H_i=H\cdot e_i\), so \(X_2=(H_1+H_2)/\sqrt2\). On this
attachment [the second length](compact_d9_finite_unshared_axis.md)
satisfies \(\rho=\operatorname{sech}L_2=1/(2\sqrt8(g+1/4))\).
The formula follows from the contact column even if one does not
use the second-wall mask. For \(m\ge17\) we have \(g>.982\)
and \(\rho<.1436\). Containment of \(q\) in \(w_1\), the identity
\(t_1\tanh L_2=1/\sqrt2\), the farthest-point inequality on
edge 2 and the joint normal projection on its ridge give
\[
 H_1\le t_1=\frac1{\sqrt{2(1-\rho^2)}}<.715,\qquad
 H_1+H_2\ge\sqrt{2(1-\rho)/(1+\rho)}>1.223,\qquad
 H_2-H_3\le\sqrt2\,\varphi\sin^2(\pi/m)<.078 .
\]
Indeed \((H_2-H_3)/\sqrt2=-rq\cdot n_2\) is at most the
norm of the ridge projection times \(\sin(\pi/m)\). The
[whole-ridge estimate](compact_d9_second_bond_gap.md#a-neighborhood-of-the-entire-ridge)
bounds that norm by \(\varphi\sin(\pi/m)\). The numerical inequalities
use \(x=22/119\), \(1-x^2/2>.982\),
\(\sin(\pi/17)<x-x^3/6+x^5/120<.184\), and
\(\sqrt2\,\varphi<1.415\cdot1.619\).

Put \(a=.715,\ b=.508,\ c=.430\), so \(a+b=1.223\) and
\(b-c=.078\). For the hub take \(z=e_4+\cdots+e_7\) and for
either leaf take \(z=e_4+\cdots+e_8\pm e_9\). Write \(k=\|z\|^2\)
and \(\lambda=\sqrt{(1-a^2-b^2-c^2)/k}=\sqrt{.045811/k}\).
The comparison vector \(v=a e_1+b e_2+c e_3+\lambda z\)
has norm one. Subtracting the inequalities attained at its first
three coordinates gives
\[
 \begin{aligned}
 &(a-\lambda)(H_1-a)+(b-\lambda)(H_2-b)+(c-\lambda)(H_3-c)\\
 &=(b+c-a-\lambda)(a-H_1)
 +(b+c-2\lambda)(H_1+H_2-a-b)
 +(c-\lambda)(b-c-H_2+H_3)\ge0 .
 \end{aligned}
\]
All three coefficients are positive since \(k\ge4\) and
\(\lambda<.108\). Combining with \(v\cdot H<1=v\cdot v\)
yields
\[
 H_1+H_2+H_3+z\cdot H
 < a+b+c+k\lambda=1.653+\sqrt{.045811 k}.
\]
At \(k=4\) the right side is below \(.79\sqrt7\), and at \(k=6\)
it is below \(.74\cdot3\). Thus neither alternative of the fork test
can hold. Together the two attachments cover all finite second
openings. The disjoint second opening is outside this order argument.

## The disjoint side of the same contact

For a disjoint second opening one gets \(g=-n_2\cdot w_2>1+1/1000\).
Suppose \(1<g\le1.001\). The
[pure and tilted classification](compact_d9_second_disjoint_gap.md)
gives \(g^2\ge79/60\) in the pure case. In the two remaining cases
write \(c=1/2\) on the long attachment and \(c=1/4\) on the fork.
In both, \(h_2=-p\cdot w_2<2(g+c)\) and
\(e_1\cdot w_2=\sqrt2(g+c)\). As
\(t_1\le\sqrt{79/128}<.786\),
\[
 0\le-w_1\cdot w_2
 =\frac{h_2t_1-\sqrt2(g+c)}{\sqrt{1-t_1^2}}
 <\frac{1.501(2\cdot .786-1.414)}{.618}<1/2 .
\]
Thus \(w_1\perp w_2\), so again
\(t_1=1/(\sqrt2\tanh L_2)\). The same contact formulas give
\(\operatorname{sech}L_2\le 1/(3\sqrt2)\) on the long attachment
and \(\operatorname{sech}L_2\le1/(2.5\sqrt8)\) on the fork.
Hence \(1/\sqrt2<t_1<.741\). This interval was the only use of
finiteness of the second opening in the hub dichotomy.

By the [disjoint wall midpoint bound](compact_disjoint_wall_midpoint.md)
we have \(0\le-rq\cdot(n_2+w_2)\le51(g-1)\le.051\).
On the long attachment \(n_2+w_2=h_2p+V\) with the same spatial
coordinates as above. Now \(\|V\|^2=h_2^2-2(g-1)\), so
\[
 H\cdot U\ge(h_2-.051)/\|V\|\ge1-.051/h_2>.9784 .
\]
The two upper cosine bounds continue to hold by monotonicity. On
the fork \(H_2-H_3\le\sqrt2\cdot.051<.078\) by nonnegativity of
the height of \(w_2\), and the same length comparisons still give
\(H_1<.715\), \(H_1+H_2>1.223\). Both cases contradict the fork test.

## An independent obstruction to a circuit of finite contacts

On a long finite second attachment put \(J=2\cos(\pi/m)+1\).
For even \(m\ge8\) and odd \(m\ge13\), every wall outside the
old frame and distinct from \(w_1\) that meets all the old walls
and \(w_1\) must be perpendicular to \(w_1\).

Indeed, for such a wall \(T=h_T p+u_T\), its old contact column
\(\alpha\) has entries zero or cosines of rational multiples of
\(\pi\). Thus \(h_T^2=\alpha^{\mathsf T}C\alpha-1\) and
\(x=u_T\cdot e_1=(C\alpha)_1/\sqrt2>0\) lie in a totally real
cyclotomic subfield. Positivity of \(x\) follows from irreducibility
and the unit norm. If \(d=-w_1\cdot T>0\) it is also a cosine.
The [second-wall identity](compact_d9_opening_rows.md#both-opening-times)
gives \(t=J/\sqrt{2J^2-1}\). Hence
\[
       J h_T=x\sqrt{2J^2-1}+d\sqrt{J^2-1}.
\]
Squaring and dividing the cross term by \(2xd\) puts a square
root of \((2J^2-1)(J^2-1)\) in the common totally real field.
But a cyclotomic automorphism with exponent \(m-1\) for even \(m\)
or \(m-2\) for odd \(m\) on the \(2m\)-th roots sends \(J\) to
\(1-2\cos(\pi/m)\) or \(1-2\cos(2\pi/m)\), respectively.
The exponents are coprime to \(2m\), so the automorphism extends to
the common cyclotomic field. Both image squares lie strictly between
\(1/2\) and 1, already by \(\cos(2\pi/13)> .88\).
The radicand becomes negative, a contradiction. This argument uses
only the finite bonds specified in the circuit and makes no
arithmeticity assumption on the chamber.
