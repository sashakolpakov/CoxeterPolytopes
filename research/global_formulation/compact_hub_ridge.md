# A bisector displacement excludes second orders 11 and 12

At a [marked \(D_9\) endpoint](compact_d9_opening_rows.md), number
from the long tip starting at one. The [first pair proof](compact_second_pair.md)
bounds the second finite order by 12, and the
[two-leaf proof](compact_fork_pair.md) leaves only the long attachment.
Here we exclude orders 11 and 12. Thus a finite second contact has
\[
                         m\in\{4,5,7,8,9,10\}.
\]
The lower bound four is inherited. At six, \(n_1,n_2,W_2\)
are the affine path with labels three and six. We make no claim
that the six remaining orders are realizable. The results use the
inherited chamber estimates and await independent review.

## A displacement over the whole ridge

Let \(N,W\) be any two walls of order \(m\ge7\) and put
\(\theta=\pi/m,\ g=\cos\theta\). Take any point \(y\) of their
common ridge. Let \(v\) be the inward unit bisector
\(-(N+W)/\sqrt{2(1-g)}\) in their Euclidean normal plane. Then
\(y\cosh R+v\sinh R\) belongs to the chamber for
\[
 \tanh^2 R=\min\left\{\frac{1-4\sin^2\theta}{(1+g)/2},\, 1-2(1-g)\right\}.
\]
In fact for another unit wall \(T\) write \(\alpha=-T\cdot N\),
\(\beta=-T\cdot W\). The squared projection of \(T\) to the plane is
\(J=(\alpha^2+2g\alpha\beta+\beta^2)/\sin^2\theta\).
If \(J=0\), its inequality persists. Otherwise \(J>1\) and
\(y\cdot T\le-\sqrt{J-1}\) by the
[projection argument](compact_d9_second_bond_gap.md#a-neighborhood-of-the-entire-ridge).
For one nonzero contact, \(J\ge1/(4\sin^2\theta)\) and
\(v\cdot T=\sqrt J\cos(\theta/2)\).
For two, \(J\ge1/(2(1-g))\) and \(v\cdot T\le\sqrt J\).
These give the two bounds above. The displaced point also satisfies
\(N,W\) by the chosen sign of \(v\).

Write \(r=\operatorname{sech}\Delta\) for the diameter scale.
If \(q\) is a diameter endpoint, project it to the ridge, writing
\(q=z_0\cosh t+v_q\sinh t\) as in the same argument. Choose \(y\)
with \(-z_0\cdot y\ge\sqrt5\) by the seven-face radius estimate.
Comparing \(q\) with the displaced point gives
\[
 \|\Pi_{\langle N,W\rangle}(rq)\|=r\sinh t
       \le B:=\frac{1}{\sqrt5\cosh R-\sinh R}.
\]
Here \(v_q\cdot v\le1\). The projection estimate is immediate if
\(t=0\). The choice of bisector works independently of the other
facet normals.

## Application to the hub and both leaves

Use \(N=n_2,W=W_2\) and the original \(H=rq-p,\ F(Y)=-rq\cdot Y\).
The [long attachment calculation](compact_second_pair.md#the-second-bond-cannot-have-order-13-or-higher)
gives
\[
 N+W=h p+V,\qquad h^2=4g^2+4g+1/2,\quad
 V=(2g+1,2g,2,0,\ldots,0)/\sqrt2,\quad U=V/\|V\|.
\]
Hence \(H\cdot U\ge z=(h-\sqrt{2(1-g)}B)/\|V\|\).
If a unit direction has product \(c<z\) with \(U\), its height
against \(H\) is at most \(zc+\sqrt{(1-z^2)(1-c^2)}\).
Use \(c=(4g+3)/(\sqrt{2l}\|V\|)\) with \(l=7,9\) at the hub and
leaves. Substitution at the two orders gives the following
outward bounds.

| \(m\) | lower \(z\) | upper \(X_7\) | upper \(X_8,X_9\) | upper \(\cosh L_7\) |
|---|---:|---:|---:|---:|
| 11 | .9556 | .8394 | .7839 | 5.77 |
| 12 | .9621 | .8266 | .7693 | 5.32 |

Apply the [leaf and hub calculation](compact_high_second_hub.md#leaf-replacements).
The leaf tests use just \(X_j<.79\). Each row of the hub table,
including the extra order-five and order-three two-leaf case, actually
forces \(\cosh L_7>5.77\). The sole leaf of order at least seven
forces \(X_7>.84\), and the sole order-five leaf is excluded by
its opposite leaf. These steps leave a hub contact
\(\gamma=-n_7\cdot W_7\ge\cos(\pi/5)\).
The pure case gives \(X_7>.84\). For a single simple attachment at
a leaf the same proof works since the residual on coordinates 8
and 9 contributes at most \(\sqrt{1-z^2}/2<.15\).

Only a simple attachment at 1 remains. Now
\[
 W_7=h_7(\gamma)p+u(\gamma),\qquad
 h_7(x)=\sqrt{14x^2+2x-.5},\qquad
 u(x)=\sqrt{14}x\,d_7+e_1/\sqrt2 .
\]
Write \(t_1=(2g+1)/(\sqrt2 h)<.730\). At \(\gamma=\cos(\pi/5)\)
the product magnitude
\[
  -W_1\cdot W_7=\frac{t_1 h_7(\gamma)-(2\gamma+1)/\sqrt2}
                         {\sqrt{1-t_1^2}}
\]
is strictly between \(\cos(\pi/4)\) and \(\cos(\pi/5)\).
Order six is affine with a leaf. At all higher finite orders the
[order-seven comparison](compact_second_pair.md#the-second-bond-cannot-have-order-13-or-higher)
gives \(X_7>(h_7(\gamma)-.719)/(\sqrt{14}\gamma)>.84\)
using \(\gamma>.9\). Parallel walls are excluded by compactness.

## The disjoint hub contact

Here \((14\gamma+1)/\sqrt8=\cosh L_7<5.77\), so \(1<\gamma<1.10\).
Set \(y=10/11\). The future unit point
\((\gamma W_7+n_7)/\sqrt{\gamma^2-1}\) lies on \(W_7\) and
satisfies all other original walls by direct products. It follows that
\[
       F(W_7)+yF(n_7)\le\sqrt{1-\gamma^{-2}} .
\]
For the same \(H\), the function
\(h_7(x)-H\cdot(u(x)+y n_7)\) is increasing for \(x\ge1\),
since \(h_7'(x)>\sqrt{14}\). At \(x=\gamma\) it equals the left
side. At \(x=1,1.07\) it is bounded below by
\[
 h_7(x)-zk-\sqrt{1-z^2}\sqrt{h_7(x)^2+1+y^2-2xy-k^2},
 \qquad k=\frac{(2x+1)(2g+1)+4x(g+1)}{2\|V\|}.
\]
Indeed \(k=U\cdot(u(x)+y n_7)\), and \(k/\|u(x)+y n_7\|<z\)
at these evaluations. For either order the lower bound at 1 exceeds
.371, more than \(\sqrt{1-1/1.07^2}\). At 1.07 it exceeds .421,
more than \(\sqrt{1-1/1.10^2}\). This excludes the entire disjoint
interval.

The [arithmetic checker](../../scripts/check_compact_hub_ridge.py)
uses outward real balls for the two orders and the monotone comparisons.
The second opening itself may still be disjoint.
