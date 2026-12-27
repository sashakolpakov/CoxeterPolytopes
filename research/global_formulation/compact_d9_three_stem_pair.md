# Three missing walls at each end, with two missing stems

Suppose both ends \(p,q\) of a [selected diameter](compact_diameter_pair.md)
have diagram \(D_9\) and \(d=\cosh\Delta\) satisfies \(d^2\le375/2\).
Number the stem from 1 to 7, with leaves 8 and 9. We exclude the
case in which both missing sets are \(\{1,2,8\}\), allowing separate
leaf exchanges. This includes both identifications of the shared
path \(3,4,5,6,7,9\). The proof uses only original walls, with the
marked endpoint estimates cited below. Independent review is pending.

## Two old normals in the opposite frame

Write \(n_i,m_j\) for the outward unit normals at \(p,q\).
Let \(x,y,z\) denote \(-q\cdot n_i\) for \(i=1,2,8\), respectively.
All three exceed one by the [small-height estimate](compact_d9_overlap.md#at-most-one-small-height).
Use the [stem coordinates](compact_high_second_hub.md#notation-and-two-bounds)
of \(H=q/d-p\), in particular its first coordinate \(H_1\)
and second-axis product \(X_2=(H_1+H_2)/\sqrt2\).
The inverse unit Gram \(C\) has entries \(2\min(i,j)\) on the
stem, \(i\) for stem \(i\) against a leaf, and leaf entries
\(4.5\) on the diagonal and \(3.5\) off it. Thus, for \(L=x+2y+z\),
\[
 d^2=1+L^2+x^2+3.5z^2,\qquad
 H_1=\sqrt2(x+y+z/2)/d,\qquad X_2=L/d>.716 .
 \tag{1}
\]
The last bound is the [single-end estimate](compact_mixed_overlap.md#the-two-diagrams-and-the-common-heights).
Hence \(3.5z^2<(1-.716^2)(375/2)-2\), so \(z^2<26\).
Every decimal here is a rational.

Set \(a=\cos(\pi/5)=(1+\sqrt5)/4\), so \(.809<a<.8091\).
If \(n_8\) has a finite heavy contact \(u=-n_8\cdot m_j\ge1/\sqrt2\),
the [ridge projection bound](compact_d9_second_bond_gap.md#projection-onto-the-physical-ridge)
uses the fact that \(q\) is incident to \(m_j\). The projection of
\(q/d\) on the normal plane has squared norm \(z^2/(d^2(1-u^2))\),
at most \(1/5-1/d^2\). Consequently
\[
 z^2\le36.5(1-u^2)\le18.25,\qquad
 z^2<12.63\quad\text{if also }u\ge a .
 \tag{2}
\]

Use the following contact magnitudes at the missing indices of \(q\).
\[
 \begin{array}{c|ccc}
   &m_1&m_2&m_8\\ \hline
   n_2&b&f&g\\
   n_8&c&k&t
 \end{array}
\]
They are all nonnegative. On the shared path each of \(n_2,n_8\)
has one simple contact. Let \(\alpha,\beta\) be their respective
full contact columns against the nine \(m_j\). Projection at \(q\)
and \(n_2\perp n_8\) give
\[
 y^2=\alpha^\mathsf{T}C\alpha-1,\quad
 z^2=\beta^\mathsf{T}C\beta-1,\quad
 yz=\alpha^\mathsf{T}C\beta .
 \tag{3}
\]
Their spatial components along the first axis at \(q\) are
\[
 U=\sqrt2\sum_{j=1}^7\alpha_j+(\alpha_8+\alpha_9)/\sqrt2,
 \qquad V=\sqrt2\sum_{j=1}^7\beta_j+(\beta_8+\beta_9)/\sqrt2 .
\]
The [pure first closer](compact_d9_overlap.md#heights-at-the-other-end)
at \(q\) has speed \(s_q\le\sqrt{79/128}<.786\). It has just
one dotted contact with the \(q\) frame, so it differs from both
normals here. Its contact magnitudes with \(n_2,n_8\) are
\[
 \frac{s_q y-U}{\sqrt{1-s_q^2}},\qquad
 \frac{s_q z-V}{\sqrt{1-s_q^2}} .
 \tag{4}
\]
In particular \(y^2-U^2\ge(49/79)U^2\).
All estimates apply also after exchanging the ends.

We use the [affine obstructions](compact_d9_five_shared.md#forcing-heavy-contacts)
for a simple cycle, a four-leaf star and a tree with two forks
connected by a path. An order-four bond and two simple bonds at
one node with the other three nodes mutually orthogonal also give
an affine star, since the three squared contacts sum to one.
Likewise a terminal double bond on a path ending with two simple
leaves gives the [affine fork](compact_d9_four_deletions.md#heights-and-the-position-of-shared-neighbors).
Compactness excludes all these diagrams. In particular any positive
contact among \(f,g,k,t\) must be heavy, since a simple bond would
complete a simple cycle using the shared path.

## Aligned path

Here \(n_2,n_8\) attach at \(m_3,m_7\), respectively.
We have \(t\ge1/\sqrt2\), because at \(t=0\) there is a four-leaf
star at \(m_7\) with leaves \(m_6,m_8,m_9,n_8\).

Suppose \(k>0\). An order-four bond gives an affine fork on
\(m_2,n_8,n_7,n_6,n_9\), so \(k\ge a\).
Omitting the \(c\) terms from (3) gives
\[
 z^2\ge 2.5+4.5t^2+7t+4k^2+4k+4kt .
\]
At \(t=.707,\ k=.809\) the right side exceeds \(17.8\).
Thus (2) forces \(k>1\). At \(t=.707,\ k=1\) it exceeds \(20.5\),
so \(t>1\) by (2). But then \(z^2>26\), impossible by (1).
Therefore \(k=0\) and by symmetry \(g=0\).

If \(f=0\) there are two forks at 3 and 7, with leaves \(n_2,m_2\)
and \(m_8,m_9\). Thus \(f\ge1/\sqrt2\). Now
\(U=\sqrt2(b+f+1/2)\) and \(V=\sqrt2(c+(t+1)/2)\).
By (3),
\[
 y^2-U^2=2f(f+1),\quad z^2-V^2=2(t+1)(2t+1),\quad
 yz-UV=(f+1)(t+1).
\]
Since \((1+1/f)(t+1)/(2t+1)<4\), the last quantity is
strictly less than \(\sqrt{(y^2-U^2)(z^2-V^2)}\). This contradicts
Cauchy applied to the two vectors
\((U,\sqrt{y^2-U^2})\) and \((V,\sqrt{z^2-V^2})\).

## Reversed path

Now \(n_2,n_8\) attach at \(m_9,m_4\). If \(t=0\), the path
with \(n_8,m_8\) has two forks at 4 and 7. Order four gives
the affine path \(m_5,m_4,n_8,m_8,m_7\) of orders \(3,3,4,3\)
with successive leading determinants \(1,3/4,1/2,1/8,0\).
Hence \(t\ge a\). We first prove three implications.

1. **If \(k>0\), then \(k,t>1\) and \(z^2>21.5\).** Here (3)
   gives
   \[
    z^2=1+4.5t^2+4t+4k^2+4k+4kt+2c^2+2c(2k+t+1).
    \tag{5}
   \]
   If \(k=1/\sqrt2\), then \(c>0\) by the affine star at \(m_2\)
   with \(m_1,m_3,n_8\). At \(c=.5,\ k=.707,\ t=.809\) the
   expression exceeds 18. Thus \(t>1\) by (2). Substitution of 1
   for .809 gives more than 21, impossible at finite \(k\).
   This leaves \(k\ge a\). At \(c=0,\ k=t=.809\) the expression
   exceeds 15, so both \(k,t>1\) by (2). Setting \(c=0,\ k=t=1\)
   gives the claimed lower bound.
2. **If \(k=0\), then \(c\ge a\).** At \(c=0\) the tree on
   \(m_1,\ldots,m_7,n_8\) has arms of lengths \(3,3,1\) at
   \(m_4\). It is affine, with coefficients \(3/4,1/2,1/4\)
   along each longer arm and \(1/2\) on the shorter for central
   coefficient one. A simple contact makes a cycle through
   \(m_1,m_2,m_3,m_4,n_8\). A double bond gives the affine fork
   on \(m_1,n_8,n_7,n_6,n_9\), since \(m_1\) is perpendicular
   to all shared walls.
3. **If \(g=0\), then \(f\ge a\).** Indeed now
   \[
       U=\sqrt2(b+f+1/4),\qquad y^2-U^2=f(2f+1).
   \]
   This excludes zero by (4). For \(f=1/\sqrt2\) we need
   \(b\ge1/2\) to avoid an affine star on \(m_2,m_1,m_3,n_2\).
   But \(f(2f+1)<1.71\) whereas
   \((49/79)U^2\ge(98/79)(.707+.75)^2>1.71\).

If \(k,g>0\), the first implication and its reversal give \(g>1\)
and \(z^2>21.5\). Keeping just \(g\) and the simple contact at
\(m_9\) yields \(y^2\ge4.5g^2+3.5g+.125>8.125\).
Formula (1) now contradicts \(d^2\le375/2\), using
\(x>1,\ y>2.85,\ z>4.63\).

If exactly one is positive, exchange ends so \(k=0,\ g>0\).
Implication 1 in the other orientation gives \(g,t>1\).
Implication 2 gives \(c\ge a\), so (5) gives \(z^2>14\)
and (2) forces \(c>1\). Hence \(z^2>15.5\).
By implication 3 in the other orientation \(f\ge a\), so
\[
 y^2\ge4f^2+2f+.125+4.5g^2+3.5g+4fg>15.5 .
\]
Again (1) gives a contradiction.

### Equality in the product comparison

Thus \(g=k=0\), and \(c,f,t\ge a\). We have
\(U=\sqrt2(b+f+1/4),\ V=\sqrt2(c+(t+1)/2)\).
Subtraction in (3) gives
\[
 \begin{split}
 y^2-U^2&=f(2f+1),\\
 z^2-V^2&=(2t+1)(2t+1/2),\\
 yz-UV&=f(t+1)+3(2t+1)/4 .
 \end{split}
\]
The ratio of the last quantity to the geometric mean of the first
two must be at least one by the same Cauchy inequality used above.
It decreases strictly in each of \(f,t\). Indeed, as a function of
\(f\) the variable part is
\((A f+B)/\sqrt{2f^2+f}\), where \(A=t+1,\ B=3(2t+1)/4\).
The derivative has the sign of \(f(A-4B)-B<0\).
As a function of \(t\) the variable part is
\[
 (f/2+3/4)\sqrt{\frac{2t+1}{2t+1/2}}
       +\frac{f/2}{\sqrt{(2t+1)(2t+1/2)}} .
\]
At \(f=t=a\) the numerator and denominator of the ratio both
equal \(3a+1\) since \(4a^2=2a+1\). Thus \(f=t=a\).

Now \(b=0\). Otherwise \(U^2\ge2(.809+.75)^2\), inconsistent
with \((49/79)U^2\le a(2a+1)\). Also \(c=a\).
Indeed (5) gives \(z^2>11.4\) already at \(c=t=.809\),
so finite \(c\) of order at least six violates (2).
At \(c=1,\ t=.809\) we would have \(z^2>12.63\), violating
(2) for \(t\). Thus
\[
 \begin{split}
 y^2&=4a+1.125,\qquad 2.08<y<2.09,\\
 z^2&=10.25a+3.125,\qquad 3.37<z<3.38,\\
 V&=\sqrt2(1.5a+.5),\qquad 2.42<V<2.425 .
 \end{split}
\]
By (4) the contact of the first closer at \(q\) with \(n_8\)
is nonnegative and bounded above by
\((.786\cdot3.38-2.42)/.618<1/2\).
It must vanish, giving \(s_q=V/z<.72\). Reversing the ends
gives \(s_p<.72\) as well.

The sharper form of (2) gives
\[
       d^2\ge5(1+z^2/(1-a^2))>5(1+11.4/.346)>169 .
\]
If \(x\le3.25\), (1) at \(3.25,2.09,3.38\) gives \(d^2<169\).
Consequently containment in the first entering wall at \(p\)
requires
\[
   s_p\ge H_1>
        \sqrt2(3.25+2.08+3.37/2)/13.7>.72 .
\]
This contradicts the speed comparison, completing the reversed case.
No restriction on additional walls or other finite labels was used.
