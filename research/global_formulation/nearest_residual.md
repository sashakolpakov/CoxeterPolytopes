# A gap after the face inequalities

The [rank row](nearest_rank.md) is uniform and easy to combine.
Even the sharper [face test](nearest_face.md), using the full
inverse Gram matrix, leaves the following data feasible in dimension
22. This locates the limitation of a specific projection.

**Scope.** Impose the least slack comparison on all finite vertices
of the displayed arrangement, (4)–(5) at the mark, the mixed tests
(7)–(9) there, and (15) on *every subset of directions at every
finite vertex*, using the lower bound
\(b=(F(q)-\|F|_U\|)_+\) on the face with direction space \(U\).
We exhibit a common point for these tests. We do not impose the
existence of all the other vertices of a finite-volume completion,
stronger face-specific estimates for \(b\), or the full global
incidence constraints. The data have infinite volume.

## The same walls and the same center everywhere

Let \(p\) be the unit origin and \(f,f_1,\ldots,f_{21}\) orthogonal
unit spacelike incident normals. Use the opposite normals
\[
    c=\tfrac38p-\tfrac{\sqrt{73}}8f,\qquad
    g_i=\tfrac43p-\tfrac53 f_i .
\]
The contacts between \(c\) and \(g_i\) are \(1/2\). Those between
distinct \(g_i,g_j\) equal \(16/9\). Each opposite pair is
ultraparallel and the remaining contacts vanish. Removing indefinite
pairs leaves only isolated normals or one simple bond, so no affine
factor occurs.

Take
\[
  A=3/8,\quad x=f/4+\tfrac{21}{100}\sum_{i=1}^{21} f_i,\qquad
  F(p-w)=A(1-x\cdot w).
\]
Then \(\|x\|^2=4943/5000<1\), and \(p-x\) represents a strict
interior point. Write \(s=3/\sqrt{73},\ t=4/5\). The Klein region
is the box with these lengths on the distinguished axis and the
other axes, intersected with the ball. Its finite vertices have
\(w=0,sf,t f_i,sf+t f_i\), since \(s^2+t^2<1<2t^2\).
All its positive slacks have values \(A,s,4/3,t\). When the
distinguished coordinate is positive,
\(F(p-w)\le A(1-s/4)<s\), otherwise \(F(p-w)\le A\).
Thus every comparison holds and \(p,c\) give the minimum.
In particular (4)–(5) hold, with just \(f\) cut by \(c\).

At the mark, the off-axis pair cap in (7) for \(g_i,g_j\) is
\(1/2>A\), including the alternative cap \(1/\sqrt2>A\).
The only minimal sets in (8) are the same pairs. They also have
cap \(1/2\). Equation (9) has no affine diagram to use.
All these energy bounds are zero.

## All face rows simultaneously

At each of the 44 finite vertices use its **unit** representative
\(q\) and put \(B=F(q)\). Direct substitution gives
\[
 B\ \le\ \max\left\{A,\frac{A(1-s/4)}{\sqrt{1-s^2}},
 \frac{A(1-21t/100)}{\sqrt{1-t^2}},
 \frac{A(1-s/4-21t/100)}{\sqrt{1-s^2-t^2}}\right\}<23/40 .
\]
Choose 20 unchanged singleton directions among the \(f_i\) at
this vertex. For an arbitrary nonempty released subset let \(k\)
of these 20 directions be released. The other two nodes are
orthogonal singletons or \(A_2\). They contribute at most two to
\(P\) in (15). Indeed \(A_2\) gives at most \(16/9\) for both
and \(4/3\) for just one. Thus
\[
       P\le k+2,\qquad \|F|_U\|\ge (63/800)\sqrt k .
\]
The latter bound follows by evaluating \(F\) on the unchanged
orthonormal axes in \(U\).

For \(B\le1\), (15) is equivalent to
\[
     (B-\|F|_U\|)_+\le
       \max\left\{\frac{2(1+B^2)}{BP},
                         \frac{\sqrt{1+B^2}}{\sqrt P}\right\}.
\]
The ratio of the left side to either right hand expression is
nondecreasing in \(B\) on this interval and in \(P\). For the
second ratio this follows by differentiating
\((B-a)/\sqrt{1+B^2}\) for \(B>a\ge0\).
Substitute \(B=23/40,\ P=k+2\) and the preceding lower norm
bound. The [checker](../../scripts/check_nearest_residual.py)
verifies all 21 resulting scalar comparisons with outward rational
bounds. They imply all the face rows in scope, including the rank
versions. The energy variables at the mark are the actual coordinate
squares of \(x\), with positive unscaled slack \(57/5000\).

## Missing geometric information

The point of the sphere with all 22 coordinates \(1/\sqrt{22}\)
satisfies every box inequality strictly. So do nearby directions.
The box has an open patch at infinity. A finite-volume polytope
would need additional walls closing this patch, with their actual
contacts and shared endpoints. Every pair \(g_i,g_j\) already
requires further vertices in the corresponding polygon.

The scalar face test checks that one guaranteed point is consistent
with one linear bound over the convex hull. It does not require a
common set of actual vertices spanning that hull. This example shows
why optimizing the multipliers of these rows alone cannot give 21.
It is a witness for the stated necessary conditions only.
