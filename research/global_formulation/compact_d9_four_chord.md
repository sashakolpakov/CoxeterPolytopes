# A comparison for distinct closing walls at the order-four vertices

The [two ends of the short \(D_8\) edge](compact_d9_four_d8.md)
and the [two \(D_6\) vertices](compact_d9_four_opposite.md) each
have directions represented by the same ambient unit vector at
both ends. In any such direction with **distinct** closing walls
we obtain the bounds below. Common closing walls require a separate
comparison. The argument and its geometric inputs await independent
author review.

## A point satisfying every original wall

Let \(z_0,z_1\) be different vertices of a compact acute-angled
hyperbolic chamber. Write \(c=-z_0\cdot z_1>1\). Suppose \(d\) is the
same inward unit edge tangent at both, thus \(d^2=1\) and
\(d\cdot z_j=0\). At \(z_j\) write \(S_j\) for the incident walls
retained on this edge, \(T_j\) for its closer and \(t_j=\tanh L_j\)
for its length parameter. Walls are represented by outward unit
normals. We assume the spherical vertex frames of the application,
so the span of \(S_j\) is the orthogonal complement of \(z_j,d\).

For any wall \(T\) let \(A=T\cdot d\). Every wall through either
vertex has \(A\le0\), since the edge points into the chamber there.
In particular this deals with **both released old normals** as well
as all retained normals and both end walls of the connecting edge.
All walls with \(A\le0\) satisfy
\[
            T\cdot(\lambda z_0+(1-\lambda)z_1+d)\le0
                 \quad(0\le\lambda\le1).
\]

For \(A>0\) the wall misses both vertices. At \(z_j\) decompose
\[
 T=h_j z_j+A d+R,\qquad
 T_j=h_* z_j+A_* d+R_*,\qquad R,R_*\in\operatorname{span}S_j.
\]
Here \(h_j=-T\cdot z_j>0\), and incidence of \(T_j\) at
\(z_j\cosh L_j+d\sinh L_j\) gives \(h_*=t_j A_*>0\).
The two columns of products with \(S_j\) are nonpositive by
acuteness. Its inverse Gram is entrywise nonnegative, so
\(R\cdot R_*\ge0\). Whenever \(T\ne T_j\), acuteness again gives
\[
 0\ge T\cdot T_j=-h_j h_*+A A_*+R\cdot R_*,
 \qquad \frac{h_j}{A}\ge\frac1{t_j}.
\]
For \(T=T_j\) the ratio is \(t_j\).

Assume \(T_0\ne T_1\). Set \(\Delta_j=1/t_j-t_j>0\) and
\(\lambda=\Delta_1/(\Delta_0+\Delta_1)\). For \(T=T_0\) and
\(T=T_1\) respectively, the lower bounds for
\((\lambda h_0+(1-\lambda)h_1)/A\) are
\[
   \lambda t_0+(1-\lambda)/t_1
   =\lambda/t_0+(1-\lambda)t_1
   =\frac{1+t_0t_1}{t_0+t_1}>1 .
\]
For every other wall with \(A>0\) the bound is at least as large,
since both reciprocal inequalities apply. This verifies all
original halfspaces. Consequently
\[
 D=\lambda z_0+(1-\lambda)z_1+d,\qquad
 -D^2=2\lambda(1-\lambda)(c-1)>0
\]
gives a chamber point \(D/\sqrt{-D^2}\). It is future pointing
since \(D\cdot z_0=-\lambda-(1-\lambda)c<0\).

## Height comparison

Use the original linear functional \(F\), with \(0<F\le1\) on
the chamber and \(F(T)\ge0\) on every outward wall normal.
The normalized distance functional of any centre in the chamber
has these properties. Put
\[
 H_j=F(z_j),\qquad H=(H_0+H_1)/2,\qquad
 b=(H_0-H_1)/2,\qquad X=-F(d),\qquad a=\sqrt{(c-1)/2}.
\]
Evaluation at the preceding point gives, with \(u=2\lambda-1\),
\[
 X\ge H+ub-a\sqrt{1-u^2}\ge H-\sqrt{a^2+b^2}.
\]
The last comparison is Cauchy in two real coordinates.

Suppose also \(H_0\le cH_1,\ H_1\le cH_0\), as verified below.
Then \(|b|\le\delta=(1-1/c)/2\), since the larger height is
at most one. This gives the uniform linear bound
\[
                   X\ge H-\sqrt{a^2+\delta^2}.
\]
Two further linear inequalities can be useful when the heights
are far from their worst pair. On \([0,\delta]\) convexity gives
\(\sqrt{a^2+b^2}\le a+\kappa |b|\) with
\(\kappa=\delta/(\sqrt{a^2+\delta^2}+a)\). Use
\(|b|\le H(c-1)/(c+1)\) and \(|b|\le1-H\) to obtain
\[
 X\ge\left(1-\kappa\frac{c-1}{c+1}\right)H-a,\qquad
 X\ge(1+\kappa)H-a-\kappa .
\]

## The two incident frames

On the \(D_8\) edge use \(z_0,z_1\) from the
[short-edge calculation](compact_d9_four_d8.md). The common dual
directions of \(W_2,n_3,\ldots,n_9\) are perpendicular to the two
singleton normals. The frame identities
\(z_1=c z_0-\sqrt{c^2-1}\,n_1\) and
\(z_0=c z_1-\sqrt{c^2-1}\,W_1\) prove both height comparisons.
Here \(c=\sqrt{3+\sqrt2}/2<5253/5000\). Thus
\[
       X\ \ge\ H-161/1000
\]
whenever the two closers differ. In the first and second
directions the old wall \(n_2\) closes both, so this test applies
only to the remaining six directions and only on the distinct branch.

For \(D_6\) take \(z_0=Z,\ z_1=Y\) and \(d=V_i\) for the six axes
\(i=4,\ldots,9\) of the [order-four prism](compact_d9_four_opposite.md).
At \(Z\) the retained set is \(n_1,n_2,W_2\) together with
\(n_4,\ldots,n_9\) except \(n_i\). At \(Y\) replace \(n_1\)
by \(W_1\). The dual \(V_i\) lies in the \(D_6\) span, perpendicular
to both three-wall blocks. The same tangent therefore applies.
In this case \(c=\sqrt{(3+\sqrt2)/2}<1486/1000\), and
\[
 Y=cZ+\sqrt{c^2-1}\,U,\qquad
 Z=cY-\sqrt{c^2-1}\,W_1,\qquad
 U=-\sqrt2 n_1-\sqrt2 n_2-W_2 .
\]
The first comparison uses \(F(U)\le0\) and the second uses
\(F(W_1)\ge0\). In particular the nonorthogonal attachment of
\(n_1\) to \(n_2\) causes no change to the argument. We get
\[
                 X\ \ge\ H-520/1000
\]
on each distinct branch. Both rounded penalties follow by
substituting the indicated rational upper bounds on \(c\) into
\((c-1)/2+(1-1/c)^2/4\) and comparing squares.
