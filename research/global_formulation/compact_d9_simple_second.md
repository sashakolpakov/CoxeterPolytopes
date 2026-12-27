# The first two entering walls on a long second attachment

At a selected \(D_9\) diameter endpoint, suppose the second entering
wall \(W_2\) attaches to the retained \(D_7\) by a simple bond at its
long tip. Then **\(W_1\perp W_2\)** and **\(-W_2\cdot n_2<13/4\)**. In particular this holds when
\(W_2\) is disjoint from the released wall \(n_2\). The case where
\(W_2\) is perpendicular to the whole retained diagram is outside
this assertion. There is no facet count assumption.

Use the [marked first opening](compact_d9_opening_rows.md), the
[first pair calculation](compact_second_pair.md), and the
[hub and leaf comparisons](compact_high_second_hub.md). The argument
is conditional on these inputs and awaits independent author review.
Number from one at the long end. Keep \(H=rq-p,\ F(Y)=-rq\cdot Y\),
\(r=\operatorname{sech}d(p,q)\), with the same diameter pair throughout.
Thus \(\|H\|<1\), \(F\le1\) on the chamber, and \(0\le F(T)\le.42\)
on every unit wall. Use the orthonormal basis, inward unit directions
\(d_i\), and projections \(X_i=H\cdot d_i\) of the hub comparison.

## The vertex at the other end of the diagonal

The first pair calculation leaves only \(-W_1\cdot W_2=1/2\) to
exclude. Write \(g=-W_2\cdot n_2,\ A=2g+1,\ h=\sqrt{A^2-1/2}\),
\(t_2=h/A\). In the case at issue \(g>1\), since the finite
second opening already gives perpendicularity. We have
\[
 W_1=(tp+e_1)/s,\quad s=\sqrt{1-t^2},\qquad
 W_2=hp+A d_2+e_3/\sqrt2,\qquad th=A/\sqrt2+s/2.
\]
Substitution gives \(t=\sqrt2 h/(2A-1)\), \(s=\sqrt2(A-1)/(2A-1)\).
This is the unique solution in \(0<t<1\) by monotonicity.
The bound \(t^2\le79/128\) gives
\((2A-9)(30A-23)\ge0\), hence \(A\ge9/2\).

Replacing both \(n_1,n_2\) by \(W_1,W_2\) extends the retained
\(D_7\) to \(D_9\). The nine spherical walls give an actual vertex
by projecting a strict interior point off their span. Inverse
positivity adds a nonnegative combination of these normals, preserving
all other wall inequalities. Its Klein coordinates and reciprocal
cosine from \(p\) are
\[
 v=t e_1+(\sqrt2 t_2-t)e_2=t e_1+s t_2 e_2,\qquad
 \rho=\sqrt{1-\|v\|^2}=\frac{A-1}{A(2A-1)} .
\]
Indeed \(p+v\) is perpendicular to all nine normals. Comparison at
\((p+v)/\rho\) gives, for \(U=v/\|v\|\),
\[
 H\cdot U\ge\sqrt{\frac{1-\rho}{1+\rho}}\ge z=\sqrt{65/79},
 \qquad \sqrt{1-z^2}<.421 .
\]
Here \(\rho\) decreases from \(7/72\) for \(A\ge9/2\).

For \(l=7\) at the hub and \(l=9\) at either leaf the cosine with
\(U\) is \(c=\sqrt{2/l}\,t_2/\sqrt{1-\rho^2}\).
For \(A\le27/5\) use \(t_2^2/(1-\rho^2)<1-1/(4(27/5)^2-1)\),
since \(\rho<1/(2A)\). For \(A\ge27/5\) use the ratio bound one
and replace \(z\) by the larger bound obtained at \(27/5\).
In each case Cauchy on the complement of \(U\) gives
\(X_i\le zc+\sqrt{(1-z^2)(1-c^2)}\), using the respective bound
for \(z\). This upper expression increases in \(c\) and decreases
in \(z\) for \(0<c<z\). In particular
\[
 X_7<.8395,\qquad X_8,X_9<.798,\qquad
 \cosh L_7<5.79,\qquad \cosh L_8,\cosh L_9<4.51 .
\]
The length bounds use \(\tanh(L_i/2)\le X_i\).

The same bounds apply in a second case, namely \(W_1\perp W_2\)
with \(A\ge15/2\). Now the two replacements give \(D_8+A_1\),
\(t=A/(\sqrt2 h)\), and the same expression
\(v=t e_1+(\sqrt2 t_2-t)e_2\) yields
\[
 \rho^2=\frac{A^2-1}{A^2(2A^2-1)}<\frac{1}{2A^2}.
\]
Thus \(\rho<\sqrt2/15<.095\), \(t_2^2/(1-\rho^2)<1\).
The same Cauchy estimate with \(z=\sqrt{905/1095}\) suffices.
In the common argument below use the weaker floor \(\sqrt{65/79}\)
for either case. Both cases have \(t^2\le79/128\) and \(\rho\le7/72\).

## The hub wall

Apply the [spherical replacements at a leaf and at the hub](compact_high_second_hub.md#leaf-replacements)
with these new length bounds. For clarity, a leaf \(j\) with other
leaf \(k\) has only the following possibilities. Put
\(D_j=(e_1+\cdots+e_8\pm e_9)/\sqrt2\), with opposite signs for the
two leaves. Write its closer as \(T_j=\sqrt{Q(a)}p+aD_j+b e_1/\sqrt2+cD_k\),
where \(a=-T_j\cdot n_j\).

| Retained contact | \((b,c)\) | \(Q(a)\) | Strict upper bound on \(a\) |
|---|---|---|---|
| None | \(0,0\) | \(4.5a^2-1\) | 1.44 |
| Simple at 1 | \(1,0\) | \(4.5a^2+a-.5\) | 1.475 |
| Simple at \(k\) | \(0,.5\) | \(4.5a^2+3.5a+.125\) | 1.23 |

Indeed the other retained simple contacts at 2 and 7 give length
cosines at least \(4.5\cos(\pi/5)+1\) and \(4.5/\sqrt2+3.5\)
after the affine exclusions. Retained double contacts give at least
\(5.5\). For the first row use \(F(T_j)\le.42\), and for the others
use \(\cosh L_j=(4.5a+.5b+3.5c)/\sqrt{2.5}\).

Every row of the [hub exclusion table](compact_high_second_hub.md#the-wall-closing-the-hub)
still gives \(\cosh L_7>5.79\), as does the case of two leaf
contacts of orders five and three with no hub contact. The spherical
deletions there still exclude the other shared cases. A sole leaf
contact of order five violates acuteness with the opposite leaf
closer by the [same convex quadratic](compact_high_second_hub.md#the-sole-order-five-leaf)
evaluated at zero and the three new upper bounds above.
Orders from seven on force \(X_7>.84\) by the multiple-bond ridge
estimate, and orders four and six are affine.

This leaves a hub contact \(x=-W_7\cdot n_7\ge\cos(\pi/5)\).
The [pure and single simple leaf estimates](compact_high_second_hub.md#large-contact-at-the-hub)
both give \(X_7>.84\). In the latter the residual of norm \(1/2\)
is supported on coordinates 8 and 9, hence its product with \(H\)
is at most \(.421/2\). The remaining form has a simple contact at 1,
\[
 W_7=B(x)p+u(x),\qquad
 B(x)=\sqrt{14x^2+2x-.5},\qquad u(x)=\sqrt{14}x\,d_7+e_1/\sqrt2 .
\]

For fixed \(y\) put \(J(x,y)=B(x)-H\cdot(u(x)+y n_7)\).
This equals \(F(W_7)+yF(n_7)\), hence is nondecreasing in \(y\).
It increases in \(x\ge.9\) since \(B'(x)>\sqrt{14}\).
The projection of \(u(x)+yn_7\) on \(U\) is
\((2x t_2+t/\sqrt2)/\sqrt{1-\rho^2}<K=2x+.56\).
At the evaluations below \(K<z\sqrt{Q_*}\), where
\(Q_*=B(x)^2+1+y^2-2xy\). Thus
\[
 J(x,y)\ge B(x)-zK-\sqrt{(1-z^2)(Q_*-K^2)} .
\]
At \(x=y=.9\) this exceeds .202, excluding all finite orders from
seven on since \(F(W_7)+xF(n_7)\le\sqrt{(1-x^2)/5}\). Six is affine.

For \(x>1\), \(\cosh L_7=(14x+1)/\sqrt8<5.79\) gives \(x<1.10\).
The point \((xW_7+n_7)/\sqrt{x^2-1}\) satisfies the defining pair
and all other walls by acuteness. Hence
\(J(x,10/11)\le\sqrt{1-x^{-2}}\).
On each interval \([1,1.065],[1.065,1.09],[1.09,1.10]\), the lower
bound at the left endpoint exceeds this upper bound at the right.
Parallelism is impossible in a compact chamber.

## Both leaves at order five

Now \(x=\cos(\pi/5)\), \(B=B(x)\), \(L=7x+.5\).
Both leaf walls are distinct from \(W_7\), since retaining 7 with its
order-five bond to \(W_7\) in the full leaf replacement would violate
the retained path test. For each of the three rows the contact
\[
 -W_7\cdot T_j=B\sqrt{Q(a)}-L(a+c)-(x+.5)b
\]
increases with \(a\), since \((\sqrt Q)'>\sqrt{4.5}\) and
\(\sqrt{4.5}B>L\). At the three upper endpoints it is below \(1/2\).
It must vanish. Its unique zeros in the three rows lie respectively
in \((1.11,1.12),(1.32,1.34),(1.12,1.13)\).

The two leaf walls are distinct, since the released contact exceeds
one and the other contact is at most \(1/2\). For equal rows the
contact between them is \((a-c)^2-1\) by subtracting the two unit
normals. For unequal rows put \(P=a+c,\ P'=a'+c'\). Substitution
of their heights from the zero contacts gives
\[
 -T_8\cdot T_9=
 \frac{2PP'+(3x+.5)(bP'+b'P)}{B^2}-ac'-a'c ,
\]
using \(L^2=3.5B^2+2\) and \(bb'=0\).
The equal rows in table order give a contact in \((0,1/2)\),
in \((\cos(\pi/4),\cos(\pi/5))\), or below zero respectively.
The unequal pairs of rows \(1,2\), \(1,3\), \(2,3\) give a contact
in \((1/2,\cos(\pi/4))\), below zero, or in \((0,1/2)\).
All six contradict the Coxeter spectrum. This proves perpendicularity
and then \(A<15/2\), as required.

The [arithmetic checker](../../scripts/check_compact_d9_simple_second.py)
tests these bounds with outward real balls. It does not verify the
inherited classifications or change a registered optimization model.
