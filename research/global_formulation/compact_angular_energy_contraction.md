# The contraction estimate weighted by the retained energy

**Proposed inequality, pending independent review.** Take every compact
hyperbolic Coxeter chamber of dimension \(n=9,10\), and \(n=8\) for
control. For each \(4\le m<n\), including odd \(m\), the comparison
uses all \(m\)-faces, their polygons and their vertices. It requires
only the original chamber to be Coxeter. No label cutoff, new variables
or restriction of the 26 feature prices is needed.

Fix the same interior vector \(z\) as in the
[angular model](compact_angular_model.md). Put \(\delta=-z^2\),
\(H_p=-z\cdot p\) on unit vertices and \(f_i=-z\cdot n_i\) for the
original unit outward normals. For each nonempty face \(F\), with
retaining set \(J\), let
\[
       e_F=f_J^\top C_J f_J,\qquad
       C_J=(n_i\cdot n_j)_{i,j\in J}^{-1},\qquad W_F=\delta+e_F .
\]
The empty set contributes zero energy. Subsets use their own principal
Gram **before** inversion. On \(G\subseteq F\) we have
\(0\le e_F\le e_G\) by nested projection. All sums below suppress the
common scale divided by \(\sum_p H_p^2\). This scale can be zero.

## Why the contraction enters

Multiplying Euler's formula on each \(F\) by \(e_F\) is already
accounted for by the [walk counts](compact_angular_weighted.md).
Indeed \(e_F\) is the sum of nonempty walk weights on its retaining
walls, and a walk on a fixed support is counted unchanged throughout
the incidence calculation. Even a weighted odd-dimensional internal
angle sum gives a cancellation. On the nonempty face poset write
\(I,B,C\) for the internal angles, exterior angles and inclusion
matrix, respectively, with subfaces indexing rows. Put
\(J_{FF}=(-1)^{\dim F}\), with zero off the diagonal, and let
\(\mathbf u\) be the all-ones row.
The [angle inversions](compact_angular_contraction.md#exterior-coefficients-from-the-internal-ones)
give \(IB=C,\ B^{-1}=JIJ\). Euler gives \(\mathbf u JC=\mathbf u\).
It follows that \(\mathbf u JI=\mathbf u JIJ\), so every odd
target vanishes individually, regardless of the target weight.

Instead use the **positive integral** remaining after the vertex
term in the exterior identity. Let \(\beta(G,F)\) be the exterior
angle fraction, and put \(V_G=\operatorname{area}(G)/(2\pi)\) for
a polygon. During [Klein contraction](compact_angular_contraction.md#the-same-angle-derivative-in-two-dimensions-of-a-flag)
write \(\beta_t,V_G(t)\) for the deformed values. The original
values are at \(t=0\). Equations (3)–(5) there give
\[
 \sum_{p\in F}\beta(p,F)-1=T_2(F)
   =\sum_{\substack{G\subset F\\\dim G=2}}
                \int_0^1(-V'_G(t))\,\beta_t(G,F)\,dt .             \tag{1}
\]
The vertex sum is over vertices only. Multiply (1) by \(e_F\)
**before** summing over \(F\). This is the same scalar for every
incidence of \(F\). It is held fixed through the contraction.

## A convex comparison on one polygon

Put \(k=n-2,\ r=m-2,\ b=(r-1)/2,\ a=1/4\). For a fixed polygon
\(G\) and one containing \(m\)-face \(F\) write
\[
 P=\beta(G,F),\qquad s=e_F/e_G,\qquad
 y=V_G(t)/V_G,\qquad x=\frac{\delta+t e_F}{\delta+t e_G}.
\]
Here \(e_G>0\) since \(z\) is interior and \(G\) is proper. The
[cap and volume comparisons](compact_angular_contraction.md#integrating-the-cap-estimate)
give, after normalizing \(z\) by \(\sqrt\delta\),
\[
 \beta_t(G,F)\ge P\,g(x),\qquad
 g(x)=\left(\frac{x}{1-a+ax}\right)^b,\qquad
 y\le\frac{(1-t)\delta}{\delta+t e_G}.
\]
In particular \(x=s+(1-s)\delta/(\delta+t e_G)\ge y+(1-y)s\).
Since \(V_G(t)\) decreases to zero, changing variables in (1) shows
that this incidence contributes at least
\[
     e_G V_G P\,\Psi(s),\qquad
     \Psi(s)=s\int_0^1 g(y+(1-y)s)\,dy .                           \tag{2}
\]

The function \(\Psi\) is increasing and convex on \([0,1]\), even
when \(g\) is concave. For \(x=y+(1-y)s>0\) the second derivative
of \(s g(x)\) in \(s\) is
\[
 (1-y)[2g'(x)+(x-y)g''(x)].
\]
If \(g''\ge0\) this is nonnegative. Otherwise use
\[
 2g'(x)+xg''(x)
    =\frac{b(b+1)(1-a)^2x^{b-1}}{(1-a+ax)^{b+2}}>0 .
\]
The endpoint statement follows by continuity and integration.

Let \(S\) be the full diagram retaining \(G\), with all singleton
occurrences included. Replace each isolated label at least six by
six **in the angles only**, leaving label five unchanged. Denote the
result by \(\bar S\), and the corresponding angle for a release
of \(r\) nodes by \(\bar P\). Such a bond remains isolated in any
spherical diagram containing it. Its angle factor is \(1,1/2\) or
\((l-1)/(2l)\) on releasing zero, one or both nodes of label \(l\).
Consequently \(\bar P\le P\). Set
\[
 B=B_r(\bar S)=\sum_{F\supset G,\,\dim F=m}\bar P,\qquad
 0\le L\le\sum_{F\supset G,\,\dim F=m}\bar P\,e_F/e_G .
\]
Take \(L\) depending only on \(\bar S,r\). A concrete choice is
given below. Then \(B>0,\ L\le B\), and Jensen with the probabilities
\(\bar P/B\) gives
\[
    \sum_F P\Psi(e_F/e_G)\ge B\Psi(L/B).
\]
This argument retains the correlation of the lost energy and the
angle on each incidence. There is no independence assumption on the
heights of two different faces.

Choose rational \(0\le b_m(\bar S)\le B\Psi(L/B)\). An explicit
choice at \(u=L/B<1\) rounds the following expression down, with
\((b)_i=b(b+1)\cdots(b+i-1)\) and \((b)_0=1\),
\[
 \frac{L}{1-u}\sum_{i=0}^8 \frac{(b)_i a^i}{i!}
                 \int_u^1 x^b(1-x)^i\,dx,\qquad
 \int_u^1 x^b(1-x)^i\,dx
   =\sum_{j=0}^i(-1)^j\binom ij\frac{1-u^{b+j+1}}{b+j+1}.
\]
Indeed the truncated series in \(a(1-x)\) omits only nonnegative
terms from \(g(x)\). This truncation comes **after** Jensen. For
half integral \(b\) use the two rational enclosures of \(\sqrt u\)
obtained by squaring and take the adverse endpoint in each signed
term, or once after collecting its coefficient. Use zero at \(L=0\),
\(B\) at \(L=B\), and replace negative rounded lower bounds by zero.

We have proved
\[
 \boxed{\displaystyle
 \sum_p\sum_{F_m\ni p}\beta(p,F_m)e_{F_m}
  \ \ge\ \sum_{F_m}e_{F_m}
        +\sum_{G_2} b_m(\bar S_G)e_G V_G .}                       \tag{3}
\]
The subscripts indicate dimensions. The left side uses the original
vertex angles. The next two sections give finite coefficient bounds
in the correct directions for (3).

## Lower coefficients at polygons

One may use the [shared contraction bound](compact_angular_contraction_shared.md#summing-before-discarding-the-heights)
directly. For each occurrence \(D\) of \(\bar S\) take a rational
\(\lambda_D\ge0\) satisfying
\(\sum_{i\in D}f_i^2\ge\lambda_D e_D\) on the actual component.
Use zero on a label merged to six. On fixed components the reciprocal
of an upper bound on the largest row sum of \(C_D\) works. Take
\[
 L=\min_{D\ \mathrm{in}\ \bar S}
 \left[B_r(\bar S-D)+
 \frac{\lambda_D}{2^r}
       \left(\binom{k-1}r-\binom{k-|D|}r\right)\right].           \tag{4}
\]
Here and below the minimum is over component occurrences, \(D\) is
removed once, and out-of-range binomials and exterior sums are zero.
The first term credits all releases leaving \(D\) intact. For every
other release the surviving part contributes at least the sum of
the retained squares, with angle at least \(2^{-r}\). Weight these
estimates by \(e_D/e_G\) and sum. For \(S=A_1^k\) the ratio \(L/B\)
is exactly \((k-r)/k\).

There is a stronger finite option using the matrices below. For a
fixed component \(D\) let \(A_{D,j}\) denote its residual energy
matrix after \(j\) releases, with angle weights. Form
\[
       R_D=\sum_{j=0}^{\min(r,|D|)}
                 B_{r-j}(\bar S-D) A_{D,j}.
\]
For a label merged to six use just \(B_r(\bar S-D)e_D\) in the
quadratic form. For fixed components, including a label five treated
separately here, an entrywise lower enclosure \(R_D^-\) and
upper enclosure \(C_D^+\) give a certified coefficient \(l_D\ge0\)
if \(R_D^- -l_D C_D^+\) is positive semidefinite, for example by
strictly positive rational pivots. This suffices by \(f_i\ge0\).
The value in brackets in (4) can be raised to \(l_D\) before
taking the minimum. A failed test leaves the original bound available.

## Residual matrices and the upper vertex sum

Use the exterior sum \(B_j(D)\) of all releases of \(j\) nodes
of \(D\), with \(B_0=1\). These sums are the inverse angle sums of
the [ordinary contraction](compact_angular_contraction.md#exterior-coefficients-from-the-internal-ones)
and multiply by convolution over components. For a release set
\(L'\subset D\) denote the corresponding angle by \(P_D(L')\).
Pad inverses by zeros outside the retained nodes. For each fixed
component put
\[
 A_{D,j}=\sum_{\substack{L'\subseteq D\\ |L'|=j}}
                P_D(L') C_{D-L'} .
\]
This includes \(A_{D,0}=C_D,\ A_{D,|D|}=0\). No individual irrational
angle need be computed. Use the signs \(\kappa_I\) of a centered
Gaussian of covariance \(C_D\) as in the
[even flux calculation](compact_angular_even_flux.md#pricing-a-released-set).
Then
\[
 A_{D,j}=2^{-j}\!\sum_{\substack{0\le q\le j\\q\ \mathrm{even}}}
       \sum_{|I|=q}\kappa_I
          \sum_{\substack{L'\supseteq I\\|L'|=j}} C_{D-L'} .       \tag{5}
\]
Indeed the polar cone uses the signs on the released coordinates
of the full dual Gaussian. Its orthant indicator expands over all
subsets of the release and odd expectations vanish. In particular
when \(q<j\) the final sum must include **every** further deletion.
Replacing the final inverse by \(C_{D-I}\) would lose that information.

For each even \(q\), the numbers \(\kappa_I\) are in \([0,1]\) and their
sum \(Q_q\) is rational, with \(Q_0=1\) and
\[
 Q_q=2^q B_q(D)-
        \sum_{\substack{h<q\\h\ \mathrm{even}}}
                \binom{|D|-h}{q-h}Q_h .
\]
Use any tighter verified sign intervals when available. On each
matrix entry of (5) bound the sum using the prescribed total for
that \(q\). Start at the lower interval endpoints and fill the
remaining mass in descending order of the coefficient for an upper
bound, ascending order for a lower bound. This follows by exchange.
Use [outward inverse enclosures](compact_angular_walks.md) in the
same direction, since the sign expectations are nonnegative.

For a vertex with complete diagram \(S\) the local left side of
(3) equals
\[
        \sum_{D\ \mathrm{in}\ S}
          f_D^\top\left(\sum_j B_{m-j}(S-D) A_{D,j}\right) f_D .   \tag{6}
\]
The equality follows by splitting a release into its part in \(D\)
and its part outside \(D\), and factoring angles over orthogonal
components. On the vertex side merge **all** isolated dihedrals
of labels at least five into the existing pool. Use \(B_1=1\)
and \(B_2\le1/2\) on these components in the outside factor.
For a pooled measured component use its exact contributions
\[
        e_D,\quad (f_0^2+f_1^2)/2,\quad 0
\]
at \(j=0,1,2\), respectively. The middle term is
\(e_D-(X_0^2+X_1^2)/2\) using the two axis squares in the parent.
It is nonnegative on the actual lift.

For each component count \(c\) and occurrence type \(D\), maximize
each upper matrix entry of (6) over **all** rank \(n\) diagrams
with \(c\) components containing \(D\). This is a finite calculation
on the full component schema with the single dihedral pool. Use no
selection based on ability to occur at a maximum. For the pool
maximize the two outside factors separately before expanding the
axis identity. Copies of the same type have identical bounds and
the columns already count each occurrence. Pair upper triangles
with the existing \(\mathtt{wall}_{c,D,i,j}\) observations, using
twice the matrix entry off the diagonal. The pool uses
\(\mathtt{energy}_{c,D}\) and \(\mathtt{axis}_{c,D,i}\).
This gives a linear upper form \(U_m\) for the left side of (3).

## Remaining columns and direction of the LP row

The first term on the right of (3) is
\[
         E_m=\mathtt{near.count}(n,m,m)-\mathtt{face\_units}_{n-m}
\]
by [walk incidence](compact_angular_near_walls.md#linear-forms-and-checks).
For polygons let \(c\) count all retaining components, including
singletons. Let \(b_c\) be the minimum of \(b_m(\bar S)\) over all
rank \(k\) diagrams with that component count. Write \(D_S\) for
the existing \(\mathtt{div\_volume}_{2,S}\), measuring
\(\delta V_G\) by tagged polygon type \(S\). The stored suffix
omits singletons, which are recovered by rank. Tags six and infinity
both map to six in \(\bar S\). Let \(\mu_{\bar S}\) be a lower bound
on \(e_G/\delta\), for instance zero or the sum of the actual
[component floor prices](compact_angular_shared_height.md) at the
common incenter, using the pooled price for any unbounded label.
Then a lower form for the polygon term is
\[
 P_m=\sum_c b_c Z_c+
     \sum_S \left[(b_m(\bar S)-b_c)\mu_{\bar S}-b_c\right]D_S ,
       \qquad c=c(S)\ \text{in each summand of the second sum}.
\]
Indeed \(b_m e_G=b_c(W_G-\delta)+(b_m-b_c)e_G\).
Here \(Z_c\) is the [sector lower form](compact_angular_weighted_four.md#reading-the-polygon-integrals-from-turns)
for \(\sum_{G:\,c(G)=c} W_G V_G\). For each size \(3,4,5\)
(five includes all larger sizes) and corner key starting with \(c\),
add the lower exterior angle endpoint from
\(\mathtt{weighted\_four.angles}(n)\) times \(\mathtt{size\_z}\)
and subtract \(\mathtt{size\_angle}\). This uses the actual complete
corner partition. The coefficient of \(D_S\) may have either sign.
The grouped ordinary volumes are exact under the existing common
tag assignment since the multiplier is constant on refinements
of each merged type. No tag is used as an actual metric label.

Thus the proposed LP row has sign
\[
                          U_m-E_m-P_m\ \ge\ 0 .
\]
This leaves weighted terms even if the ordinary unit is zero.
It gives a necessary condition only. No separation, independence
from the full existing row span, implementation or computation is
claimed. A prospective control should enumerate the actual example
incidences once, compare \(E_m\) and the pooled residuals to direct
wall projections, check the sign interval totals and both orders
of the matrix bounds, and use the adverse turn endpoints in every
row at its exact incenter. This note supplies no such execution.
