# The common hub wall forced by two pure leaves near .64

Assume the order-four long attachment and the hypotheses of the
[pure-leaf chord argument](compact_d9_pure_leaf_chord.md), in particular
\(.639\le y_8,y_9\le.641\). Use the same diameter pair and the
additional order-four energy bounds
\[
             H_1^2+H_2^2\ge .59,\qquad
             \sum_{j=1}^5 H_j^2\ge .91 .                        \tag{1}
\]
These are explicit inputs to the argument. Keep the frame, wall
cap, \(T_i,E_i,U,v,\kappa,x,z,d,D\) of the chord proof.
Here \(E_8,E_9\) denote points, the two feet.

**Necessary configuration.** The wall \(J\) retaining the chord
has a simple bond at \(n_1\). The two edges leaving its ends on
releasing \(n_7\) close on a single wall \(R\). This wall is also
the original closer of axis 7. It has simple bonds to each of
\(n_8,n_9,T_8,T_9\). Furthermore
\[
 y_8=y_9=\sqrt{\frac{w}{1+2w}},\qquad 2.25<w<2.26 ,
\]
where \(w\) is the unique root in this interval of (8) below.
This gives a necessary restriction, conditional on the inputs and
pending independent review. It leaves the root undecided.

## The same farthest vector at both feet

Put \(\eta=H\cdot v=\sum_{j=1}^8 H_j/\sqrt8\). For \(L>0\)
write
\[
 C(L,b,c)=L(\sqrt{.1475}+\sqrt{.12})
        +.3\sqrt{L^2/4+(L/\sqrt8-b)^2+c^2}.
\]
Then
\[
             L\eta-bH_8+c|H_9|\le C(L,b,c).                   \tag{2}
\]
Indeed split the coordinates into the first two, the next three
and the final four, and apply Cauchy to each block. The coefficient
norms are \(L/2,L\sqrt{3/8}\) and the last radical, say \(A_i\)
in order. Bound \(A_i\sqrt{e_i}\) for the squared block norms
\(e_i\) by its tangent at \(e_i^*=.59,.32,.09\), respectively.
The slopes increase since \(A_3\ge L/2\), so (1) and
\(\sum e_i<1\) give the claimed upper bound.

In particular \(0\le\eta<.915\). The old walls give
\(H_1\ge\cdots\ge H_8\ge|H_9|\). Since
\[
 F(U)=\kappa(1-x\eta-zH_9)
      >6.60(1-1.0114\cdot.915-.00046)>.42 ,
\]
the [two attachment possibilities](compact_d9_pure_leaf_chord.md#the-only-possible-attachments)
force the simple bond at \(n_1\). The retained path in order is
\(J,n_1,\ldots,n_7\) of type \(A_8\). Let \(V\) be its inward
unit dual to \(n_7\). At either foot the ray releasing \(n_7\)
starts in direction \(V\). The last column of the inverse Gram
gives
\[
 u=rq\cdot V
   =\frac{F(J)+\sum_{j=1}^7(j+1)F(n_j)}6
   =\frac{F(U)}8+\frac38\eta-\frac{3H_8}{2\sqrt2}.
\]
In the last equality use \(J=3U/4+(e_1-v/\sqrt8)/\sqrt2\).
The chord bounds on \(\kappa,x,z\) give
\[
 u\le .839-.473\eta-1.06H_8+.0004|H_9| .
\]
Each foot has time \(c_i^*>7.30\) and last coordinate of absolute
value below \(.5\). The function \(t-\eta\sqrt{t^2-1}\) increases
for \(t\ge7.30\). Hence
\[
         F(E_i)\ge 7.30-7.232\eta-.5|H_9|.
\]
Applying (2) gives
\[
 \begin{aligned}
 F(E_i)-.895u
   &\ge 7.30-.895\cdot.839-
          C(7.232-.895\cdot.473,\ .895\cdot1.06,\ .5004)
          >\sqrt{1-.895^2},\\
 .79 F(E_i)-u
   &\ge .79\cdot7.30-.839-
          C(.79\cdot7.232-.473,\ 1.06,\ .3954)
          >.42\sqrt{1-.79^2}.                                  \tag{3}
 \end{aligned}
\]
For example the two values of \(C\) are below \(6.097,4.660\)
respectively, by squaring positive endpoints.

Let \(\tau_i\) be the hyperbolic tangent of the length of the
indicated edge at \(E_i\). At its endpoint,
\(F(E_i)\le \tau_i u+\sqrt{1-\tau_i^2}\). The right side
decreases for \(\tau_i\ge .895\) since \(u\le1\) by Cauchy at
the foot. Thus \(\tau_i<.895\). If its closer is perpendicular
to every retained wall, its unit normal is
\((\tau_i E_i+V)/\sqrt{1-\tau_i^2}\). By (3) its height
would exceed \(.42\) for \(\tau_i\ge.79\). Consequently
\[
     \tau_i<.895,\qquad
     \tau_i<.79 \quad\text{for a perpendicular closer}.         \tag{4}
\]

## Distinct closers are impossible

Suppose the two closers \(R_i\) are distinct. Use the
[two-ray calculation](compact_d9_pure_leaf_chord.md#two-rays-at-the-feet).
At each foot write
\[
 R_i=h_i' E_i-l_i T_i+A_i' V+B_i,\qquad
 l_i=-R_i\cdot T_i,\quad A_i'=V\cdot R_i,\quad h_i'=\tau_i A_i',
\]
with \(B_i\) in the span of the seven other retained normals
\(J,n_1,\ldots,n_6\). They give \(B_8\cdot B_9\ge0\).
In the distinct-wall product calculation keep the term
\(-\sqrt D\,l_i h_j'\), absorbing the positive cross term
\(d l_i l_j\) by \(\sqrt D\,h_i' l_j\) for \(j\ne i\). Thus
\[
          1\le\tau_j(d\tau_i-\sqrt D\,l_i/A_i').
\]
If \(l_i>0\) then \(l_i\ge1/2\) and
\((A_i')^2=(1-l_i^2-B_i^2)/(1-\tau_i^2)<.75/.19\) by (4).
The right side is at most
\(.9(1.45\cdot.9-1.026\sqrt{.19/.75}/2)<1\).
Therefore \(l_8=l_9=0\) and
\[
         .766<1/(1.45\cdot.90)<\tau_i<.90 .                     \tag{5}
\]

Consider \(R_8\), using the identical argument with the two leaf
indices exchanged for \(R_9\). Write \(A'=A_8'\) and \(\tau=\tau_8\).
The seven retained nodes \(J,n_1,\ldots,n_6\) form \(A_7\).
If there is a contact to this path it is unique by sphericity.
Index its position by \(j=1,\ldots,7\), with \(J\) first.
Write \(\beta\) for its magnitude and \(a=-R_8\cdot n_7\).
The inverse path Grams give
\[
 b_0=B_8^2=\beta^2j(8-j)/4,\quad
 q_0=\beta(8-j)/4,\quad
 A'=\sqrt{\frac{1-b_0}{1-\tau^2}}
   =\frac43a+\frac{j\beta}{6}.                                 \tag{6}
\]
Here \(q_0\) is the coefficient of \(-J\) in \(B_8\).
In the \(A_8\) path the inverse entries of the last column
are \(2j/9\) and \(16/9\) on the diagonal. In particular
\(\alpha=V\cdot n_9=2/3+c_9/6\), where \(c_9=-J\cdot n_9\).
The contact at the opposite old leaf is
\[
         -R_8\cdot n_9
          =A'\left(\frac{a_9\tau}{\sqrt D}-\alpha\right)-c_9 q_0.
                                                                    \tag{7}
\]
Indeed \(n_9\) is perpendicular to all retained path nodes except
\(J\). Also \(R_8\ne n_9\) since \(n_9\) is disjoint from \(J\).
From the inherited band bounds we have
\[
 1.187<c_9<1.213,\qquad .864<\alpha<.87,\qquad
 1.485<a_9/\sqrt D<1.526 .
\]

The condition \(b_0<1\) allows a simple contact at \(1,2,3,5,6,7\)
or a double at \(1,7\). For \(j=1,2,3,5\) the right side of
(7) is negative. Indeed the parentheses are below \(.51\) and
\(.51\sqrt{(1-b_0)/.19}<1.187q_0\) for each of these positions,
already for a simple contact. For \(j=6\), (5) and (6) give
\(.77<A'<1.148\), whereas \(A'=4a/3+.5\) with \(a=0\)
or \(a\ge.5\). For a double at 7 we would have
\(7/(6\sqrt2)\le A'<\sqrt{.125/.19}\), impossible.

At 7 with a simple bond, \(A'=4a/3+7/12\). The range (5)
leaves \(a=1/2,1/\sqrt2,\cos(\pi/5)\) only. Use
\(\tau=\sqrt{1-.5625/(A')^2}\) in (7) with \(q_0=1/8\).

| \(a\) | \(\tau\) | Bounds on \(-R_8\cdot n_9\) when needed |
|---|---|---|
| \(1/2\) | \(.8\) | \((.24,.31)\) |
| \(1/\sqrt2\) | \((.870,.872)\) | |
| \(\cos(\pi/5)\) | \((.891,.894)\) | \((.59,.70)\) |

Thus only \(a=1/\sqrt2\) can remain in the attached case.
Including the perpendicular option of (4), both tangents
are below .872. The product bound now requires each to exceed
\(1/(1.45\cdot.872)>.79\), so both must be simply attached
at position 7. The residual vectors then coincide, with
\(B_8\cdot B_9=7/16\). Keeping this term in acuteness gives
\[
  1.45\cdot.872^2>d\tau_8\tau_9\ge
  1+\frac{7}{16A_8'A_9'}>1+\frac{7}{16(1.527)^2},
\]
a contradiction.

## The common wall and the isolated root

Let \(R\) be the common closer. The
[old-leaf contact comparison](compact_d9_pure_leaf_chord.md#an-extra-inequality-for-the-simple-bond-at-1)
excludes a vanishing contact with either \(T_i\). Write
\(l=-R\cdot T_8,\ m=-R\cdot T_9\), ordered \(l\le m\).
Let \(b_0\) again denote the squared residual cost on the
retained \(A_7\). Then \(m^2+b_0<1\) and
\[
  \max_i\tau_i^2=
  1-\frac{(d^2-1)(1-b_0-m^2)}
          {l^2+2dlm+m^2+(d^2-1)(1-b_0)} .
\]
This increases in \(l,m,b_0\) and decreases in \(d\). For
the last assertion divide the denominator by \(d^2-1\).
At \(d=1.45\) both \((l,m,b_0)=(.5,1/\sqrt2,0)\)
and \((.5,.5,7/16)\) already give values above \(.895^2\).
Thus \(l=m=.5,\ b_0=0\) by (4) and the inverse path diagonal.

Put \(w=1/(d-1)\), so \(2.22<w<2.31\). Then
\[
 R=\tfrac w2(T_8+T_9)+A'V,\qquad A'=\sqrt{1+w/2},\qquad
 -R\cdot n_i=\tfrac w2 a_i-A'(2/3+c_i/6)\quad(i=8,9).
\]
Both contacts lie between .44 and .57 using the band bounds
above. Hence both equal \(1/2\). Subtracting the two equations
forces \(a_8=a_9\). Indeed \(c_8-c_9=.75\kappa(f_8-f_9)\)
and the derivative of \(f(a)=\sqrt{4.5-a^{-2}}\) is
\(1/(a^3 f(a))<.14\) here. Thus
\(A'|c_8-c_9|/6<.18|a_8-a_9|\).

Write \(a=a_8=a_9\). We have \(d=a^2-1\),
\(\kappa x=\sqrt{9+16w}\) and
\(2/3+c_i/6=(21+\kappa x)/32\).
The two old leaf equations reduce to
\[
    \tfrac12\sqrt{2w^2+w}
      -\frac{21+\sqrt{9+16w}}{32}\sqrt{1+w/2}
        =\tfrac12.                                               \tag{8}
\]
The first term has derivative above \(1/\sqrt2\), and the
subtracted term has derivative below .22 on \([2.22,2.31]\).
At \(w=2.25\) and \(2.26\) the left side is respectively
below and above \(1/2\), by squaring positive radicals.

Finally \(R\) is perpendicular to \(n_1,\ldots,n_6\) and
\(-R\cdot n_7=3A'/4>1\). After deleting \(n_7\) from the
old frame and inserting \(R\), the Gram has type \(A_6+A_3\).
Projection of an interior point off these nine normals preserves
all other strict wall signs by inverse positivity and acuteness.
This gives the other endpoint of the original seventh edge,
as \(R\) misses \(p\). This establishes the claimed identification.
No realization or exclusion of the isolated root is claimed.
