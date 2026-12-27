# Opposite edges at the two order-four prism vertices

Keep the hypotheses and notation of the [six-face comparison](compact_d9_four_face.md).
Let \(Z\) be the vertex retaining \(n_1,N=n_2,W=W_2\) and
\(S=\{n_4,\ldots,n_9\}\). Let \(Y\) replace \(n_1\) by \(W_1\),
so its diagram is \(A_1+B_2+D_6\). These are the two actual
[prism vertices](compact_shared_wall_prism_edges.md) off \(n_3\).
For \(i=4,\ldots,9\) let \(L_i,L'_i\) be the lengths on releasing
\(n_i\) at \(Z,Y\), respectively. The initial unit tangent at both
vertices is the same inward dual \(V_i\) in \(S\).

With \(R=27/20,\ k=1/s,\ \sigma=t/s\), the following hold in
every such chamber, conditional on the inherited reductions.
\[
        \sinh L'_i>R,\qquad
        \tanh L_i\,\tanh L'_i\ge 1/k=s .
\]
In fact the full sector of radius \(\operatorname{arsinh}R\)
at \(Y\) retaining \(W_1,N,W\) meets no further wall. No descent
theorem for this face is needed.

## The other end of the edge

Use \(U=-\sqrt2 n_1-\sqrt2 N-W\). From the preceding comparison
\[
  W_1=\sigma Z+kU,\qquad Y=kZ+\sigma U,\qquad
  U'=-W_1=-\sigma Z-kU .
\]
Indeed the displayed \(Y\) is future unit and perpendicular to
its nine defining walls. Here \(k^2-\sigma^2=1\) and
\(\sigma^2=(1+\sqrt2)/2\).

For any unit wall \(T\) outside the eleven prism walls put
\[
 h'=-Y\cdot T,\quad r=-W_1\cdot T,\quad
 b=-N\cdot T,\quad c=-W\cdot T,\quad
 \beta_i=-n_i\cdot T\quad(i=4,\ldots,9).
\]
As before \(K=\beta^\mathsf T C\beta>1\), with \(C\) the inverse
unit Gram on \(S\), and some \(\beta_i\ge1/\sqrt2\).
Write \(G=\sum_{i=4}^7\beta_i+(\beta_8+\beta_9)/2\). Then
\[
 \begin{aligned}
  d'&=r^2+2b^2+2\sqrt2bc+2c^2,\qquad h'^2=K+d'-1,\\
  -n_1\cdot T&=(\sigma h'-kr)/\sqrt2-b-c/\sqrt2\ \ge0,\\
  -n_3\cdot T&=\sigma h'-G-(1+1/\sqrt2)(b+c)\ \ge0 .
 \end{aligned}                                                   \tag{1}
\]
For the second line, \(U\cdot T=\sigma h'-kr\) by the displayed
frame change. For the third, \(n_3\) has height \(\sigma\) at
\(Y\) by the formula for \(Y\), its \(S\)-projection is
\(e_4/\sqrt2\) and its contacts with \(W_1,N,W\) are \(0,1/2,1/2\).
The inverse pair Gram on \(N,W\) has diagonal 2 and off-diagonal
\(\sqrt2\).

For the wall to meet the prescribed sector, projection requires
\(d'<1\) and \(h'\le R\sqrt{1-d'}\). If \(b+c>0\), then
\(b+c\ge1/2,\ d'\ge1/2\). The last line of (1) is negative
using \(G\ge1/(2\sqrt2)\), which is impossible. Now \(b=c=0\).
For \(r\ge1/\sqrt2\) the second line is negative since \(Rt<1\).
At \(r=1/2\) the second line is strictly below \(1/2\), so it
must be zero by the Coxeter spectrum. This would give
\[
        h'=1/(2t),\qquad K=3/4+1/(4t^2)<2\cos^2(\pi/5).
\]
But \(K\ge2\cos^2(\pi/5)\) by the inverse entries. A singleton
double at \(n_4\) gives \(K=1\), any other singleton heavy
contact gives at least this lower bound and multiple contacts
give more.

Thus \(d'=0\) and \(K=1+h'^2\le1129/400\). The
[fork comparison](compact_d9_four_face.md#contacts-on-the-fork)
before its test against \(n_3\) gives a singleton contact of
magnitude \(a\) at \(4,5,8\) or \(9\). At \(4\) the last line
of (1) is \(\sigma h'-\sqrt{(1+h'^2)/2}\), increasing in \(h'\)
and below \(1/2\) even at \(R\). Equality to zero requires
\(h'^2=1/(2\sigma^2-1)\), giving \(\sigma h'/\sqrt2\) strictly
between \(1/2\) and \(1/\sqrt2\) on the second line.
At \(5\) the last line is
\(\sigma\sqrt{4a^2-1}-a\), strictly in the same gap at
\(a=\cos(\pi/5)\). At a leaf use
\[
    h'=\sqrt{3a^2-1},\qquad
    -n_1\cdot T=\sigma h'/\sqrt2,\qquad
    -n_3\cdot T=\sigma h'-a/2 .
\]
For each of the inherited orders \(5,7,8,9,10,11,12\) at least
one of these two products is strictly between consecutive allowed
contacts. The [checker](../../scripts/check_compact_d9_four_opposite.py)
records a gap for each.

All the eleven known walls respect the sector. Three vanish,
the \(S\)-walls have the required signs by its definition,
\(n_1\) has negative product at \(Y\) and vanishes on the
direction space, and \(n_3\) has height \(\sigma>1/\sqrt2\)
at \(Y\) with directional component of norm \(1/\sqrt2\).
In particular for \(F(P)=-\rho q\cdot P\) from the original
diameter pair, \(\rho=\operatorname{sech}d(p,q)\), all six rows
\[
         R\,\rho q\cdot V_i\ge\sqrt{1+R^2}\,F(Y)-1
\]
hold simultaneously.

## Comparing both edges with the same initial direction

Fix a direction \(V=V_i\). Denote the actual closers at \(Z,Y\)
by \(T,T'\), allowing equality. Both are outside the eleven
prism walls. Indeed neither of the two other known walls can
cut the forward ray at either vertex. At \(Z\) the wall \(W_1\)
is constant in sign and \(n_3\) has height \(H/\sqrt2>1/\sqrt2\).
The analogous facts at \(Y\) were just checked.

Write
\[
 \begin{aligned}
  T &= hZ+aU+AV+B+D,\\
  T'&= h'Y+rU'+A'V+B'+D'.
 \end{aligned}
\]
Here \(B,B'\) lie in the span of \(N,W\) and \(D,D'\) in the
span of \(S\setminus\{n_i\}\). In this comparison \(a=U\cdot T\)
and \(r=-W_1\cdot T'\). The former is nonnegative by the definition
of \(U\). The latter is nonnegative by acuteness. Incidence gives
\(A,A'>0,\ \tanh L_i=h/A,\ \tanh L'_i=h'/A'\).
The two shared blocks have \(B\cdot B'\ge0,\ D\cdot D'\ge0\)
by inverse positivity applied to their nonpositive wall products.

For distinct walls acuteness and the frame change now give
\[
       AA'\le khh'+kar-\sigma(ah'+rh)\le khh',
\]
since \(-W_1\cdot T=\sigma h-ka\ge0\). This proves the product
bound in this case.

For a common wall use (1) with \(T'=T\), in particular
\[
      a=\sigma h'-kr=\sqrt2(-n_1\cdot T)+\sqrt2 b+c
                      \ \ge\sqrt2 b+c .
\]
The attachment table at \(Z\) applies since \(T\) meets the
three-wall face there. If \(d=a^2+B^2=0\), then
\(r=\sigma h\). But \(h>.98\) by the short-wall table or
\(h>R\) outside its range, giving \(r>1\), impossible for
the retained \(W_1\) at the other edge. In the two attached
rows \(a=\sqrt{1-d}\) is \(1/\sqrt2\) or \(1/2\), respectively.
If \(r=0\), then \(h=a/t\), hence \(K=a^2(1+t^{-2})\), either
\(\sqrt2\) or \(1/\sqrt2\). The smaller violates \(K>1\).
Only a singleton at \(4\) could give the larger, and the needed
magnitude \(\sqrt{1/\sqrt2}\) is strictly between orders five and six.

It remains that \(r\ge1/2\). Put \(x=h/a\). From
\(r=\sigma h-ka\) we obtain \(x\ge(k+1/\sqrt2)/\sigma>1.99\).
Now \(A'=A,\ h'=kh-\sigma a\), and
\(A^2\le K=h^2+a^2\). Therefore
\[
       \tanh L_i\,\tanh L'_i\ \ge\
       \frac{x(kx-\sigma)}{x^2+1}\ >\ 1/k .
\]
The function increases for \(x>1\) and the last comparison uses
\(x=1.99\). This finishes the common-wall case. These comparisons
give necessary restrictions pending review and leave the
order-four branch open.
