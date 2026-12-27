# Contacts between the first two entering walls at a \(D_9\) endpoint

Fix a marked diameter pair in a hypothetical compact Coxeter nine-polytope.
At its \(D_9\) end the walls \(W_1,W_2\) entering on the first two
edges from the long tip satisfy
\[
                    -W_1\cdot W_2\in\{0,1/2\}.
\]
On the fork attachment they are perpendicular. If the contact of
\(W_2\) with the released old normal \(n_2\) is finite, its order
is at most **12**. These pointwise conclusions use the inherited
[marked reductions](compact_d9_opening_rows.md), the
[high second-axis exclusion](compact_high_second_hub.md), and the
[finite fork exclusion](compact_fork_leaf_circuit.md). They allow
every facet count. This argument is pending review and makes no
change to the registered SDP or accepted dimension bounds.

## The angular restriction on the first pair

Use the [same orthonormal coordinates and numbering](compact_high_second_hub.md#notation-and-two-bounds).
In particular \(H=rq-p\), \(F(Y)=-rq\cdot Y\),
\(X_i=H\cdot d_i\), \(H_l=H\cdot e_l\), and \(r=1/\cosh d(p,q)\).
The first closer is \(W_1=(t p+e_1)/s\), with
\(t=\tanh L_1\le\sqrt{79/128}\) and \(s=\sqrt{1-t^2}\).
Write \(C=\cosh L_2\) here and let \(k\) be the norm of the
projection of \(W_2\) onto the Lorentz plane of the second edge.
By the [spherical replacement at that edge](compact_d9_second_disjoint_gap.md#all-possible-replacements)
the three cases are
\[
 k=1,\quad 1/\sqrt2,\quad 1/\sqrt8
\]
for no attachment, the long attachment, and the fork attachment
respectively. The wall \(W_2\) is perpendicular to \(n_1\), so
its first two spatial components are both \(k C/\sqrt2\), and
\(-p\cdot W_2=k\sqrt{C^2-1}\).

Put \(d=-W_1\cdot W_2\). These are distinct physical walls since
one retains \(n_1\) and the other is disjoint from it. Thus
\[
 0\le d/k=\frac{t\sqrt{C^2-1}-C/\sqrt2}{s}
   \le\frac{\sqrt{79}\sqrt{C^2-1}-8C}{7}.
\]
The numerator in the middle expression is nonnegative at the
actual \(t\). The last bound increases in \(C\). Since
\(\tanh(L_2/2)\le X_2<.917\), we have
\[
 C<\frac{1+.917^2}{1-.917^2}<11.571 .
\]
The upper bound for \(d/k\) at 11.571 is below \(\sqrt2\), as
one checks by \(15 C^2-112\sqrt2 C-177<0\) there. Hence on
the fork \(d<1/2\), forcing \(d=0\), and on the long attachment
\(d<1\).

In the unattached case the marked wall height satisfies
\[
 .42\ge F(W_2)=\sqrt{C^2-1}-C X_2>\sqrt{C^2-1}-.917 C .
\]
The final expression increases and exceeds .42 at \(C=6.1\).
Using \(C<6.1\) in the angular bound gives \(d<1/\sqrt2\), so
the only possibilities here are zero and \(1/2\).

## The long attachment

Set \(g=-W_2\cdot n_2\), \(A=2g+1=C/\sqrt2\) and
\(h=\sqrt{A^2-1/2}\). Then
\[
                     W_2=h p+A d_2+e_3/\sqrt2 .
\]
If \(d=1/\sqrt2\), project \(W_2\) off the common retained
\(D_7=\{n_3,\ldots,n_9\}\). The resulting vector \(W'_2\)
has squared norm \(1/2\) and is obtained by adding a nonnegative
combination of the retained normals. The vector
\(W_1+\sqrt2 W'_2\) is null, perpendicular to both entering walls
and to this \(D_7\), and pairs nonpositively with all other walls.
It is nonzero and future pointing by its negative product with a
strict interior point. This contradicts compactness.

Suppose \(d\ge\cos(\pi/5)>.809\). As \(d<1\), the
[seven-dimensional ridge estimate](compact_high_second_hub.md#notation-and-two-bounds)
for \(W_1,W_2\) gives \(F(W_2)\le\sin(\pi/5)/\sqrt5<.263\).
The first angular bound gives
\[
  15 A^2-16(7\cdot.809)A-(7\cdot.809)^2-79/2>0 ,
\]
so \(A>6.74\). The function
\(\sqrt{A^2-1/2}-A X_2\) increases in \(A\). Therefore
\[
       6.74 X_2+H_3/\sqrt2>\sqrt{6.74^2-1/2}-.263>6.4397 .
\]
This forces \(X_2>.912\) since the upper bound
\(6.74 X_2+\sqrt{(1-X_2^2)/2}\) increases up to .912 and is
below 6.4397 there. Using \(X_2<.917\) now gives
\[
 .365<H_3<.411,\qquad
 \sqrt{\sum_{l=4}^9 H_l^2}
 <\sqrt{1-.912^2-.365^2}<.188 .
\]
It follows that
\[
 X_7<\frac{1.297+.411+2(.188)}{\sqrt7}<.79,\qquad
 X_j<\frac{1.297+.411+\sqrt6(.188)}3<.74
 \quad(j=8,9).
\]
These inequalities contradict the [hub dichotomy](compact_hub_circuit.md#the-actual-closer-at-the-fork).
In that proof the sole use of finiteness of the second opening
was to rule out a hub closer with its sole contact of order five
at one leaf. The [opposite-leaf calculation](compact_high_second_hub.md#the-sole-order-five-leaf)
rules out this case whenever both leaf heights are below .79.
Indeed its three possible leaf rows use only
\(\cosh L_j<4.33\), the spherical extension and the marked
wall heights, all available here. Thus the dichotomy applies to
this disjoint or finite second opening as well. This excludes
all higher contacts and proves the assertion about \(d\).

## The second bond cannot have order 13 or higher

On a finite second opening only the long attachment remains.
Suppose \(m\ge13\) is its order, \(g=\cos(\pi/m)\). The
[first two times](compact_d9_opening_rows.md#both-opening-times)
give \(d=0\), \(t=A/\sqrt{2A^2-1}\), so \(.727<t<.730\).
Write \(n_2+W_2=h p+V\), \(U=V/\|V\|\). The
[whole-ridge displacement](compact_d9_second_bond_gap.md#a-neighborhood-of-the-entire-ridge)
gives \(H\cdot V\ge h-\varphi\sigma^2\) with
\(\varphi=(1+\sqrt5)/2\), \(\sigma=2\sin(\pi/(2m))\).
As in the [angular comparison](compact_hub_circuit.md#exclusion-of-the-long-attachment-from-order-17),
\[
 \|V\|^2=h^2+\sigma^2,\quad
 V=(2g+1,2g,2,0,\ldots,0)/\sqrt2,\qquad
 Z=H\cdot U\ge1-\left(\frac{\varphi}h+\frac1{2h^2}\right)\sigma^2>.963 .
\]
Here \(g>.970\) by \(1-(22/91)^2/2>.970\), \(h>2.85\),
\(\sigma<22/91\), and \(\varphi<1.619\).
The direction cosines at the hub and leaves are
\((4g+3)/\sqrt{l(8g^2+4g+5)}\) for \(l=7,9\), respectively.
They decrease on this range, giving upper bounds .643 and .567
at .970. For either cosine \(c\), the bound
\(Z c+\sqrt{(1-Z^2)(1-c^2)}\) decreases with \(Z\) and
increases with \(c\) when \(Z>c\). Consequently
\[
                  X_7<.826,\qquad X_8,X_9<.79 .             \tag{2}
\]

The [leaf replacements](compact_high_second_hub.md#leaf-replacements)
and [hub table through the sole order-five leaf](compact_high_second_hub.md#the-wall-closing-the-hub)
use only \(X_7<.8275,\ X_j<.79\) from the directional bounds
in that proof. Applying them with (2) leaves a contact
\(\gamma=-W\cdot n_7\ge\cos(\pi/5)\) for the hub closer \(W\),
with no other contact, one simple leaf or one simple bond at 1.

The [pure case](compact_high_second_hub.md#large-contact-at-the-hub)
already forces \(X_7>.84\). With one simple leaf, the residual
vector in that calculation is supported on \(e_8,e_9\) and has
norm \(1/2\), so its product with \(H\) is bounded above by
\(\sqrt{1-Z^2}/2<.135\) since \(U\) has only its first three
components nonzero. Substitution in the same estimate gives
\(X_7>.84\) in both the finite and disjoint cases.

It remains to take the single simple bond to 1. Now
\[
 W=h_7p+\sqrt{14}\gamma d_7+e_1/\sqrt2,\qquad
 h_7^2=14\gamma^2+2\gamma-.5 .
\]
For \(\gamma>1\), \(\cosh L_7=(14\gamma+1)/\sqrt8>15/\sqrt8\)
gives \(X_7>.8262\). Equality \(\gamma=1\) is parabolic.
At order five the bounds \(.809<\gamma<.810\),
\(.727<t<.730\) give
\[
            .6<-W_1\cdot W
            =\frac{t h_7-(2\gamma+1)/\sqrt2}{s}<.8 .
\]
Thus \(W\) meets the entire old frame and \(W_1\), with a positive
contact to \(W_1\). This contradicts the
[cyclotomic conjugation argument](compact_hub_circuit.md#an-independent-obstruction-to-a-circuit-of-finite-contacts)
for both odd and even \(m\ge13\). At order six the path on
\(W,7,8\) is affine. At all remaining finite orders
\(\gamma\ge\cos(\pi/7)>.9\), \(F(W)<.202\) by the ridge estimate,
and \(H_1\le t<.730\) by containment in \(W_1\). Hence
\[
          X_7>\frac{h_7-.719}{\sqrt{14}\gamma}>.83 .
\]
The last function is increasing for \(.9\le\gamma\le1\), since
the derivative has the sign of \(.719+(.5-\gamma)/h_7\).
This final contradiction to (2) proves the order bound.
