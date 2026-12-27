# The three common tip closers on a short singleton edge

Keep the selected diameter pair \(p,q\), the \(E_8+A_1\) frame at
\(p\) and the [short singleton hypotheses](compact_e8_singleton_chord.md).
Let \(K\) be the singleton length and \(s=\tanh K\). Suppose
\[
                       .08<s\le .09 .
\]
Then **the three common tip closers are pairwise disjoint**.
There is also a length restriction when the middle closer attaches
to the old long tip and the short closer attaches to the old middle
tip. In that case
\[
 s<1/\sqrt{126},\qquad
 s<1/\sqrt{132}\quad\text{if both contact the same singleton wall}.
\]
The argument is conditional on the cited geometric inputs and awaits
independent review. The three disjoint pairs alone give no exclusion
of the entire short interval.

## The spatial projections

Number the tips \(4,6,7\) in decreasing order of arm length.
Let \(T_i\) be the closer shared by the two \(i\)-edges at the
endpoints \(p,p'\) of the singleton edge. The
[singleton chord comparison](compact_e8_singleton_chord.md)
gives exactly one simple contact with the two singleton walls
for each \(T_i\). The [two-end identities](compact_e8_two_end.md)
therefore give
\[
 D=\frac{1-s^2}{4s^2}>30.6,\qquad
 T_i=\sqrt D\,p_i+V_i,\qquad p_i\in\{p,p'\},\qquad |V_i|^2=D+1.
\]
Here \(p_i\) is the end at which the wall is perpendicular to the
singleton wall. The vector \(V_i\) lies in the \(E_8\) span.
The squared projection onto the seven retained old normals is
strictly below \(3/4\), by the positive pivot at the end with the
simple contact.

Write \(d_i\) for the unit inward old edge directions and put
\[
 l=1/\sqrt2,\qquad k=5/(4\sqrt2),\qquad \eta=7\sqrt2/32 .
\]
The inverse Gram gives \(d_4\cdot d_6=l,\ d_4\cdot d_7=3/4\),
\(d_6\cdot d_7=k\). With
\[
 L=\sqrt{D+1},\qquad A=\sqrt{D+1/2},\qquad B=\sqrt{D+9/16},
\]
the complete alternatives are

| Closer | Perpendicular to all seven | Simple attachment at 4 | Simple attachment at 6 |
|---|---|---|---|
| \(T_4\) | \(L d_4\) | | |
| \(T_6\) | \(L d_6\) | \(A d_6+U\) | |
| \(T_7\) | \(L d_7\) | \(B d_7+P\) | \(B d_7+Q\) |

The entries are the vectors \(V_i\), with
\[
 U=d_4-l d_6,\quad P=d_4-\tfrac34 d_7,\quad
 Q=\sqrt2\,d_6-\tfrac54d_7.
\]
Indeed the [three retained diagrams](compact_e8_tip_residual_ratio.md)
are \(E_7,D_7,A_7\). Their possible nonzero retained costs below
\(3/4\) are respectively none, \(1/2\) at the long tip of \(D_7\),
and \(7/16\) at either end of \(A_7\). For a simple attachment at
\(j\) the component orthogonal to \(d_i\) is
\(\sqrt{C_{jj}}(d_j-(d_i\cdot d_j)d_i)/2\), where \(C\) is the
inverse unit Gram on \(E_8\). This gives the three displayed vectors.
Each remaining coefficient is positive by the direction of the
actual edge and determined by the total square \(D+1\).

## The pair products

For two tips define
\[
 \lambda_{ij}=-T_i\cdot T_j
     =D\cosh\delta_{ij}-V_i\cdot V_j,\qquad
 \delta_{ij}=d(p_i,p_j)\in\{0,K\}.
\]
This formula also tests possible coincidence, which would give
\(\lambda_{ij}=-1\). The auxiliary products are
\[
\begin{array}{c|ccc}
 &U&P&Q\\ \hline
 d_4&1/2&7/16&1/16\\
 d_6&0&1/(16\sqrt2)&\eta\\
 d_7&1/8&0&0
\end{array}
\qquad U\cdot P=13/32,\qquad U\cdot Q=-5/32 .
\]
Using \(A,B<L\) and \(LB\le D+25/32\) gives all but one comparison
directly. The last column bounds \(D-V_i\cdot V_j\) from below.

| Pair | Condition | Upper bound on \(V_i\cdot V_j\) | Strict lower bound |
|---|---|---|---:|
| 4, 6 | All | \(l(D+1)+L/2\) | 5.4 |
| 4, 7 | All | \(3(D+1)/4+7L/16\) | 4.4 |
| 6, 7 | \(V_7\) has no \(Q\) term | \(k(D+1)+(1/(16\sqrt2)+1/8)L+13/32\) | 1.30 |
| 6, 7 | \(V_7=Bd_7+Q,\ V_6=Ld_6\) | \(k(D+25/32)+\eta L\) | 1.11 |

For the arithmetic use \(l<.708,\ k<.884,\ \eta<.31\) and
\(1/(16\sqrt2)<.045\). After subtracting each upper bound from
\(D\) the result increases on \(D\ge30.6\), since the linear
coefficient is at least .116 and \(L'=1/(2L)<.1\).
At the lower endpoint \(L<5.622\) by squaring.

## The two simultaneous attachments

It remains to treat \(V_6=A d_6+U\), \(V_7=B d_7+Q\). Now
\[
 \lambda=\lambda_{67}
 =D\cosh\delta_{67}-kAB-\eta A-B/8+5/32 .
\]
Since \(AB\le D+17/32\) and \(A<B\),
\[
 \lambda\ge D-V_6\cdot V_7
 >.116D-.884(17/32)-.435\sqrt{D+9/16}+5/32>.8 .
\]
The expression increases for \(D\ge30.6\), and at 30.6 the square
root is below 5.583. If the contact were finite, the
[multiple-bond projection estimate](compact_walls/diameter_walls.md)
on this pair would imply
\[
       F(T_6)+F(T_7)\le\sqrt{2(1-\lambda)/5}<.283.
 \tag{1}
\]
Here \(F(Y)=-q\cdot Y/\cosh d(p,q)\), using the original remote
endpoint. The estimate follows by Cauchy on the sum of the two
normals. It is used only after proving \(\lambda>.8\).

Let \(n\) be the old singleton normal, \(a=\sqrt{1-F(n)^2}\),
and \(Z\) the \(E_8\) projection of \(q/\cosh d(p,q)\) divided by
\(a\). Then \(|Z|<1,\ F(p_i)\ge a>.995\), and
\(\xi=Z\cdot d_4>.909\) by the [tip bound](compact_e8_singleton_chord.md#upper-bounds-from-the-three-tips).
Put \(R=(V_6+V_7)/\sqrt D\). The estimates needed for \(R\) are
\[
 |R|^2=\frac{2(D+1)+2V_6\cdot V_7}{D}<4.014,\qquad
 \rho=R\cdot d_4=\frac{A/\sqrt2+3B/4+9/16}{\sqrt D}<1.572 .
\]
Indeed \(D-V_6\cdot V_7>.8\) independently of \(\delta_{67}\),
so \(|R|^2<4+.4/D<4.014\) in both cases.
The ratio defining \(\rho\) decreases with \(D\). At 30.6 use
\(A<5.577,\ B<5.583,\ \sqrt D>5.531,\ 1/\sqrt2<.70711\).

Resolving along \(d_4\) and using Cauchy gives
\[
 \begin{aligned}
 Z\cdot R
 &\le \xi\rho+\sqrt{(1-\xi^2)(4.014-\rho^2)}\\
 &\le .909(1.572)+\sqrt{(1-.909^2)(4.014-1.572^2)}
 <.909(1.572)+.518 .
 \end{aligned}
\]
The second step uses \(\rho/\sqrt{4.014}<.909\le\xi\), so the
expression decreases with \(\xi\) and increases with \(\rho\).
Consequently \(F(T_6)+F(T_7)\ge a\sqrt D(2-Z\cdot R)>.29\),
contradicting (1). Compactness rules out a parallel pair.
This completes the proof that the three tip closers are pairwise
disjoint.

Finally \(D(\cosh K-1)=1/(4(\cosh K+1))<1/8\), and
\(AB>D+.531\) by squaring. Since \(k>.8838,\ \eta>.3093\),
\[
 1<\lambda<.1162D-.8838(.531)-.4343\sqrt{D+.5}+5/32+e ,
\]
where \(e=0\) for the same end and \(e=1/8\) otherwise.
The right side is increasing. For \(e=1/8\) it is below one at
\(D=31.25\), using \(\sqrt{31.75}>5.634\). For \(e=0\) it is
below one at \(D=32.75\), using \(\sqrt{33.25}>5.766\).
Since \(s^2=1/(4D+1)\), these are the claimed two bounds.
