# Exterior angles during contraction in a Klein chart

**Proposed inequalities, pending independent review.** The
[ordinary face series](compact_angular_face_series.md) already measures
the total hyperbolic volume at each even dimension, separated by the
types of the retaining walls. The inequalities below compare these
totals in different dimensions. They require no new observations.
They apply simultaneously in every face of a compact hyperbolic
Coxeter chamber, including the whole chamber. In particular they
cover the unrestricted problems in dimensions nine and ten and the
control in dimension eight. Use the same centre, ordinary normalization
and 26 free feature prices as in the parent model.

For nonempty faces \(E\subseteq F\), let \(\beta(E,F)\) be the
exterior angle at \(E\) in \(F\). This is the fraction of the unit
sphere in the span of the normal cone occupied by that cone. Equivalently
it is the probability that a standard Gaussian in the span lies in the
cone. Use \(\beta(F,F)=1\). Write \(\omega_d\) for the area of the
unit \(d\)-sphere, \(V_d(E)=2\operatorname{vol}_d(E)/\omega_d\)
for a \(d\)-face, and \(V_0=1\). Fix \(F\) of dimension \(m\).
For even \(d\) set
\[
 S_d(F)=\sum_{\substack{E\subseteq F\\\dim E=d}} V_d(E)\beta(E,F),
 \qquad T_d(F)=S_d(F)-S_{d+2}(F)+S_{d+4}(F)-\cdots .
\]
The sums stop at dimension \(m\). We will prove
\[
 \boxed{\quad T_0(F)=1,\qquad
          (m-1)T_d(F)\ \ge\ d S_d(F)
                \quad (2\le d<m,\ d\text{ even}).\quad}              \tag{1}
\]
In particular all the alternating tails are nonnegative. For \(m=9\)
the nontrivial comparisons can be written
\[
 S_2\le4(S_0-1),\qquad S_4\ge2(S_6-S_8),\qquad S_6\ge4S_8 .
\]

## One deformation for every face

Use the future unit hyperboloid with negative time square. Normalize
the common interior centre to \(o^2=-1\). For the outward unit
wall normals write \(n_i=f_i o+u_i\), with \(u_i\perp o\) and
\(f_i=-o\cdot n_i>0\). In the Klein chart a point is represented by
the ray of \(o+x\) with \(x\perp o\), \(|x|<1\). The inequalities
are \(u_i\cdot x\le f_i\).

Multiply the whole chart polytope by \(\sqrt{1-t}\), \(0\le t<1\).
All face incidences persist. The new normals may be taken to be
\(\sqrt{1-t}\,f_i o+u_i\) without rescaling each to length one.
On any set of meeting walls the new Gram is
\[
                  G(t)=G+tff^\top .
\]
Here \(G\) is the original positive definite wall Gram, with
nonpositive off-diagonal entries. These properties follow from
simplicity and the contact signs, as in the
[inradius argument](compact_angular_contact_floor.md#contact-signs).
All statements about angles at \(t=1\) mean limits. They equal the
Euclidean chart angles, obtained from the normals \(u_i\). No
Coxeter hypothesis is made on the deformed polytope or on a face.

Write \(X,Y\) for the walls retaining \(E,F\) respectively, with
\(Y\subseteq X\), and \(D=X\setminus Y\). Put
\(e_E=f_X^\top G_X^{-1} f_X\), and take \(e_P=0\) on the chamber.
Project the normals of \(D\) orthogonally off those of \(Y\).
The resulting Gram \(A(t)\) is the Schur complement of \(G_Y(t)\)
in \(G_X(t)\). The rank-one inverse formula gives
\[
\begin{split}
 A(t)&=A+\sigma vv^\top,\qquad A=A(0),\qquad
 \sigma=\frac{t}{1+t e_F},\\
 v&=f_D-G_{DY}G_Y^{-1}f_Y,\qquad
 v^\top A^{-1}v=e_E-e_F .
\end{split}                                                        \tag{2}
\]
The same formulas apply to empty \(Y\) with no subtraction.
The inverse \(G_Y^{-1}\) is entrywise nonnegative by the walk
expansion of the [face heights](compact_angular_walks.md).
Thus \(v>0\) entrywise and \(A\) has nonpositive off-diagonal
entries. The projected normals generate the exterior cone of
\(F_t\) at \(E_t\) in its transverse tangent space.

In codimension two the exterior angle is the angle between the two
projected normals, divided by \(2\pi\). Write \(k\) for minus
their original correlation and \(a_i=v_i/\sqrt{A_{ii}}\). Then
\(0\le k<1\), \(a_i>0\), and
\[
 \cos(2\pi\beta_t(E,F))
  =\frac{\sigma p-k}{\sqrt{1+\sigma b+\sigma^2p^2}},
 \qquad p=a_1a_2,\quad b=a_1^2+a_2^2 .
\]
The derivative of the right side in \(\sigma\) has numerator
\(p+kb/2+\sigma(pb/2+kp^2)>0\) over the positive denominator
\((1+\sigma b+\sigma^2p^2)^{3/2}\). As \(\sigma\) increases,
the exterior angle decreases. Write \(E\prec_2 R\) for inclusion
of codimension two and set
\[
                   h_{ER}(t)=-\beta'_t(E,R)>0 .
\]

## The same angle derivative in two dimensions of a flag

For all \(E\subseteq F\) we have
\[
 \beta'_t(E,F)=
        -\sum_{E\prec_2 R\subseteq F} h_{ER}(t)\,\beta_t(R,F).
                                                                    \tag{3}
\]
To see this, write a standard Gaussian in the basis of projected
normals. Its coefficients have covariance \(A(t)^{-1}\), and the
exterior probability is the probability that all coefficients are
nonnegative. Normalize their variances to one. The derivative of
an orthant probability with respect to a single correlation \(\rho_{ij}\)
is the probability for the remaining coordinates conditional on
\(i,j\) both being zero, times
\(1/(2\pi\sqrt{1-\rho_{ij}^2})\). Indeed the derivative of the
Gaussian density in a symmetric off-diagonal entry equals its mixed
derivative in those coordinates. Integrate twice on the orthant.
Differentiation is legitimate locally along a smooth positive
definite path by Gaussian domination. This argument is also used
in the [polar comparison](compact_angular_polar_cost.md#a-factor-for-each-spherical-component).

The two-coordinate marginal probability is
\(1/4+\arcsin(\rho_{ij})/(2\pi)\), by the planar angle formula.
It equals \(\beta_t(E,R)\) where \(R\) releases exactly \(i,j\)
from \(X\). Indeed the inverse Gram of these two normals after
projecting off all other retained walls is the corresponding
principal block of \(A(t)^{-1}\). Conditioning the two coefficients
to be zero instead leaves the inverse of the remaining principal
block of \(A(t)\) as covariance before variance normalization.
The conditional angle is therefore \(\beta_t(R,F)\). It depends
only on the retaining sets of \(R,F\), even if the two-dimensional
face under consideration has many vertices. The chain rule gives
(3), including the empty sums in ranks zero and one.

For a face \(R\) of dimension \(d\ge2\), the hyperbolic volume
derivative is
\[
       V'_d(R,t)=-\sum_{E\prec_2 R} V_{d-2}(E,t) h_{ER}(t).          \tag{4}
\]
Here is a derivation fixing the normalization and sign in the
Schläfli formula. Locally identify the moving span of \(R_t\)
isometrically with a fixed hyperbolic \(d\)-space by a smooth
orthonormal frame. Write \(b_i\) for its outward unit facet normals.
The outward speed at \(x\) in facet \(i\) is
\(w_i(x)=-x\cdot b_i'\), by differentiating \(x\cdot b_i=0\).
The first variation of volume is the sum of the facet integrals of
these speeds. Intersections of the moving facets contribute no
first-order volume since the angles stay nondegenerate locally.
On each facet \(\Delta w_i=(d-1)w_i\), since a linear coordinate
has second derivative equal to itself on every unit hyperbolic
geodesic. Apply the divergence theorem there. At a ridge \(i,j\),
with \(c=b_i\cdot b_j\), the outgoing conormal in facet \(i\) is
\((b_j-cb_i)/\sqrt{1-c^2}\). Thus the two normal derivatives sum to
\(-c'/\sqrt{1-c^2}=(\arccos c)'\). This gives the unnormalized
volume derivative with divisor \(d-1\). Use
\(\omega_d=2\pi\omega_{d-2}/(d-1)\) and
\(\arccos c=2\pi\beta_t(E,R)\) to get (4). In dimension two use
counting measure at endpoints.

For even \(d\) define the nonnegative function
\[
 B_d(t)=\sum_{\substack{\dim E=d\\ E\prec_2 R\subseteq F}}
       V_d(E,t)h_{ER}(t)\beta_t(R,F)
\]
and use zero for indices outside the range. With \(V'_0=0\),
equations (3) and (4) give
\[
                S'_d(F,t)=-B_{d-2}(t)-B_d(t).
\]
Every positive-dimensional face shrinks to zero volume. At \(t=1\)
the exterior cones at the vertices of the Euclidean chart face
partition its space of linear functionals up to ties, so \(S_0(F,1)=1\).
Consequently, with \(U_d=\int_0^1 B_d(t)\,dt\),
\[
 S_d(F,0)=\mathbf1_{d=0}+U_{d-2}+U_d,\qquad
 T_0(F)=1,\qquad T_d(F)=U_{d-2}\quad(d\ge2).                      \tag{5}
\]
The integrals exist by this nonnegative derivative decomposition
and the finite endpoint limits.

## Quantitative comparison of the two losses

For a \(d\)-face \(E\), \(d>0\), the affine span in the initial
chart has squared distance \(a=e_E/(1+e_E)\) to the centre. Indeed
the least squared norm subject to \(u_i\cdot x=f_i\) for \(i\in X\)
is \(f_X^\top(G_X+f_Xf_X^\top)^{-1}f_X\). In the original chart
coordinates on \(E\), contraction multiplies Euclidean \(d\)-volume
by \((1-t)^{d/2}\). The full density for hyperbolic volume after
contraction is
\[
 (1-t)^{d/2}\,
 \frac{\sqrt{1-(1-t)a}}{(1-(1-t)|x|^2)^{(d+1)/2}} .
\]
This follows by restricting the Klein metric
\(I/(1-|y|^2)+yy^\top/(1-|y|^2)^2\) to the affine tangent plane at
\(y=\sqrt{1-t}\,x\) and taking its determinant. Since \(|x|^2\ge a\),
the negative logarithmic derivative of the density is at least
\[
 \frac d{2(1-t)}+\frac{d a}{2(1-(1-t)a)}
       =\frac{d(1+e_E)}{2(1-t)(1+t e_E)} .
\]
The same bound holds for \(-V'_d(E,t)/V_d(E,t)\) by integration.

For the exterior cone put \(r=m-d\ge1\) and \(\ell=e_E-e_F\).
Use an orthonormal realization of the original transverse space
with the projected normals as a basis. There is a vector \(w\)
having inner products \(v_i\) with that basis, of squared norm
\(\ell\) by (2). The linear map with squared stretch matrix
\(I+\sigma ww^\top\) sends the original generators to ones with
Gram \(A(t)\). Pull back Gaussian measure under this map and
integrate along each original unit ray \(u\) in the cone. The
density relative to the original spherical measure becomes
\[
       (1+\sigma\ell)^{1/2}
                 (1+\sigma(w\cdot u)^2)^{-r/2}.
\]
Since \(0\le(w\cdot u)^2\le\ell\) and \(b/(1+\sigma b)\)
increases for \(b\ge0\), the negative logarithmic derivative
of this density is at most
\[
   \frac{r-1}{2}\frac{\sigma'\ell}{1+\sigma\ell}
     =\frac{r-1}{2}\frac{e_E-e_F}{(1+t e_F)(1+t e_E)}
     \ \le\ \frac{r-1}{2}\frac{e_E}{1+t e_E}.
\]
Again integration gives the same upper bound for
\(-\beta'_t(E,F)/\beta_t(E,F)\). Its lower bound zero follows
from (3), without claiming a pointwise sign for the ray density.

Compare the two estimates on the **same** \(E\), using
\((1-t)e_E\le1+e_E\). This yields
\[
 d\,V_d(E,t)(-\beta'_t(E,F))
 \ \le\ (m-d-1)(-V'_d(E,t))\,\beta_t(E,F).
\]
Summing and integrating gives \(d U_d\le(m-d-1)U_{d-2}\).
Now (5) gives (1). The codimension-one case gives equality.

## Exterior coefficients from the internal ones

At \(t=0\) let \(I_{SU}\) be the sum of the internal angles
from a face with retaining diagram of type \(S\) to all containing
faces of retaining type \(U\), including the face itself. Let
\(B_{SU}\) be the analogous sum of exterior angles. These matrices
are indexed by full types, including the singleton multiplicity
determined by rank. They are triangular in rank, with unit diagonal.
We use
\[
                B_{SU}=(-1)^{|S|-|U|}(I^{-1})_{SU},                \tag{6}
\]
where \(|S|\) counts nodes. Here \(B_{SU}\) is a constant matrix,
separate from the derivative sums \(B_d(t)\).

To prove (6), work first on the entire subset lattice of one
spherical diagram, before collecting types. For an interval
\(Y\subseteq X\), the internal angle is the probability of the
negative orthant for a Gaussian with covariance the Schur complement
of \(G_Y\) in \(G_X\). These are the signed inner products with the
projected outward normals. The exterior angle uses the inverse
covariance as in (3). Denote the two subset matrices by \(A_*,B_*\)
with row \(X\), column \(Y\), and zero entries off the intervals.
Vary the full Gram smoothly from the identity to the given Gram
by linear interpolation. Write \(D\) for the matrix of derivatives
of exterior angles on intervals of rank difference two, zero
elsewhere. Formula (3) applies without the sign requirement along
this arbitrary positive definite path, giving \(B_*'=D B_*\).
For the internal probability the two-coordinate marginal is now
\(1/2\) minus the exterior angle on the interval from
\(Y\cup\{i,j\}\) to \(Y\). Conditioning these two entries to zero
projects off the two additional normals. The remaining probability
is the internal angle from \(X\) to \(Y\cup\{i,j\}\).
Thus \(A_*'=-A_*D\).

The diagonal matrix \(J_{XX}=(-1)^{|X|}\) commutes with \(D\).
Hence \(A_* J B_* J\) is constant. For the identity Gram, both
angles on each interval are \(2^{-|X|+|Y|}\), so the product
is the identity by the binomial theorem. At the final Gram,
summing each row over target subsets of a given type respects
matrix multiplication. Indeed from an intermediate subset the
sum to any further type depends only on that subset's diagram.
This proves (6). Equivalently one may invert on each irreducible
source and multiply the resulting target polynomials, since both
angles factor over orthogonal components. The internal coefficients
are exactly the [flat counts](compact_angular_curvature.md#why-rational-numbers-suffice).

## Linear rows and the dihedral tags

Let \(N_S\) count faces of full retaining type \(S\). Restore the
common ordinary multiplier \(\delta/\sum_p H_p^2\) and any common
scale in every count and volume. For \(d=n-|S|\) even the
[ordinary angle calculation](compact_angular_face_series.md#linear-conditions-on-the-coefficients)
gives the measured total
\[
 V(S)=(-1)^{d/2}\sum_T (-1)^{n-|T|} N_T I_{TS}.
\]
For each target type \(U\) of rank \(n-m\), the sum of \(S_d(F)\)
over that class of \(m\)-faces is precisely
\[
                S_d(U)=\sum_{|S|=n-d} V(S)\,B_{SU}.                \tag{7}
\]
Every face \(E\) in this sum has one volume, common to all the
containing faces. Thus use (1) on these totals, replacing the
right side of \(T_0=1\) by \(N_U\). All operations on ordinary
columns are linear, including the change from the shifted
polynomial to \(N_T\). No product of two measured averages occurs.

For each physical bond of label \(l\ge6\), choose the tag six or
infinity with probabilities \(6/l,1-6/l\), independently between
distinct bonds. **Keep the same tag along the whole flag.** Such
a bond is an isolated dihedral component in any spherical diagram
containing it. For this component the angles for retaining both
nodes equal one, those for each single node equal \(1/2\), and
those for retaining neither node are
\[
                 I_{\rm empty}=1/(2l),\qquad
                 B_{\rm empty}=1/2-1/(2l).
\]
These last coefficients are affine in \(1/l\), with the limit
at infinity obtained algebraically. Formula (6) gives precisely
the same limiting coefficients by triangular inversion.

In the inner sum for \(V(S)\) a bond retained at \(S\) contributes
factor one and its tag is recorded. Any bond whose reciprocal
enters a nonconstant inner coefficient has already lost both nodes.
It cannot occur in the outer coefficient of (7). Conversely a
nonconstant outer factor requires the entire bond at \(S\).
Thus in each actual flag each bond supplies at most one nonconstant
factor. Independent tags on different bonds give the exact expectation
of that product, even when the bonds have the same label. A bond
retained all the way to the target keeps its tag and contributes
factor one at both steps. In particular (7) measures the expected
true sum with the target tag indicator. Squaring the mean of a tag
for a repeated use of one bond would have no such justification.
No limit label is used as a geometric configuration.

The equality \(T_0(U)=N_U\) serves as a consistency check only.
Indeed \(A_* B_*\) is also constant under the interpolation above.
At the identity Gram every interval contributes one to this product
by the binomial theorem. Thus \(I B=C\), where \(C_{SU}\) counts
the containing faces of type \(U\) at a face of type \(S\).
In the alternating sum insert the vanishing odd-dimensional
angle sums from the face series. Substitution of (7) now gives
\(\sum_T(-1)^{n-|T|}N_T C_{TU}=N_U\), precisely the sum of the
Euler relations on the target faces.

## Integrating the cap estimate

One can strengthen (1) with rational coefficients. Take
\(2\le d\le m-2\) even and set \(r=m-d\), \(b=(r-1)/2>0\).
For one incidence \(E\subseteq F\) put
\[
 P=\beta_0(E,F),\quad A_0=(2P)^{1/b},\quad
 y=\frac{V_d(E,t)}{V_d(E,0)},\quad
 x=\frac{1+t e_F}{1+t e_E}.
\]
The original projected Gram in (2) has entrywise nonnegative
inverse. Therefore \(P\ge2^{-r}\) by the orthant derivative
formula along the line from independent coordinates to these
correlations. The cone is contained in a half-space, so
\(P\le1/2\). In particular \(1/4\le A_0\le1\).

The logarithmic volume bound gives
\[
 y\le\left(\frac{1-t}{1+t e_E}\right)^{d/2}\le x^{d/2}.
\]
The inverse of the linear stretch in (2) multiplies the Gaussian
coordinate in the direction of \(w\) by
\((1+\sigma\ell)^{-1/2}=\sqrt x\), leaving the transverse coordinates
unchanged. Hence the
[two-cap comparison](compact_angular_polar_cost.md#a-direction-estimate-independent-of-the-centre)
in dimension \(r\) gives
\[
 \beta_t(E,F)\ge P\left(\frac{x}{1-A_0+A_0 x}\right)^b
        \ge P\,y^{2b/d}\big(1-A_0(1-y^{2/d})\big)^{-b}.             \tag{8}
\]
For clarity, among sets of the spherical measure of the cone and
its negative, the two axial caps minimize the new probability
because the density increases with squared sine to the axis.
If \(L(u)\) is the uniform measure of the two caps with squared
cotangent at least \(u\), choose \(u\) with \(L(u)=2P\).
Under the change the measure becomes \(L(u/x)\). The concavity
of \(L(u)^{-1/b}\) proved in the cited comparison, and \(L(0)=1\),
give \(L(u/x)^{-1/b}\le(1/A_0-1+x)/x\). This is the first
inequality. The second uses monotonicity in \(x\).

From (4) and (5),
\[
 T_d(F)=\sum_{\substack{E\subseteq F\\\dim E=d}}
              \int_0^1(-V'_d(E,t))\,\beta_t(E,F)\,dt .
\]
Use (8) and integrate over \(y\) from zero to one. Retain terms
\(k=0,\ldots,8\) of the binomial series for the negative power.
All remaining terms are nonnegative. With
\((a)_k=a(a+1)\cdots(a+k-1)\) and \((a)_0=1\), substitution
\(z=y^{2/d}\) gives
\[
 \frac{(b)_k}{k!}\int_0^1 y^{2b/d}(1-y^{2/d})^k\,dy
  =\frac{d}{m-1}\frac{(b)_k}{((m+1)/2)_k}.
\]
This follows by integrating \(z^{(m-1)/2-1}(1-z)^k\) by parts
\(k\) times. Thus, with the increasing polynomial
\[
    Q_{m,d}(a)=\frac d{m-1}
                     \sum_{k=0}^8\frac{(b)_k}{((m+1)/2)_k}a^k ,
\]
each incidence contributes at least \(V_d(E,0)P Q_{m,d}(A_0)\).
Already the constant term gives (1).

## A lower mean on each class of containing faces

For a fixed source \(E\), group its containing faces \(F\)
by the target type \(U\). Use the assigned tags on both faces.
If the group is nonempty, write \(\overline P\) for the mean
of the **actual** exterior angles \(P\) on it. The factor
\(V_d(E,0)\) is constant. Each term of \(P Q_{m,d}((2P)^{1/b})\)
is a nonnegative multiple of \(P^{1+k/b}\), a convex function.
Jensen's inequality therefore bounds the sum of the contributions
from below by
\[
    V_d(E,0)\left(\sum_F P\right)Q_{m,d}((2\overline P)^{1/b}).
\]
For a source with no large dihedral tags,
\(\overline P=B_{SU}/C_{SU}\). We next derive a lower estimate
that is independent of every random tag.

Let \(\bar S,\bar U\) merge the tags six and infinity into six.
Leave the five label unchanged. In the exterior factors alone,
replace every actual label \(l\ge6\) by six. This cannot increase
any factor. For deletion of both nodes it replaces
\((l-1)/(2l)\) by \(5/12\), and all other factors are unchanged.
For this replacement the mean on a nonempty fixed tag class equals
\[
                           p_{SU}=\frac{B_{\bar S\bar U}}{C_{\bar S\bar U}} .
\]
Indeed let the source have \(a_6,a_\infty\) isolated large bonds
of the two tags, and let the target retain \(b_6,b_\infty\) such
bonds intact. No new bond of either tag can arise by deletion from
a different component. In the merged count, choosing the intact
bonds has multiplicity \(\binom{a_6+a_\infty}{b_6+b_\infty}\).
In the specified tag class this becomes
\(\binom{a_6}{b_6}\binom{a_\infty}{b_\infty}\).
After choosing the intact bonds, each remaining large bond may
lose one or both nodes. Their choices, singleton counts and
replacement angles are independent of which bonds were chosen.
All choices on the other components are unchanged. Thus the same
binomial ratio multiplies the merged exterior sum and the merged
flag count. This proves the mean formula, including multiplicities
of the two possible single-node deletions. In particular
\(\overline P\ge p_{SU}\).

Use the rational lower coefficient
\[
 a_{SU}=\max\left\{\frac14,\,
       \frac{\left\lfloor10^4(2p_{SU})^{2/(r-1)}\right\rfloor}{10^4}
              \right\}.
\]
The floor is obtained by comparing integer powers after clearing
denominators. The lower bound \(1/4\) also follows directly from
the orthant argument. The coefficient depends only on the merged
types. We can therefore take the expectation of the remaining
linear sum of actual exterior angles with the target tag indicator
exactly as in (7). The resulting comparison is
\[
 \boxed{\quad
  T_d(U)\ \ge\
    \sum_{\substack{|S|=n-d\\ C_{SU}>0}}
           V(S)\, B_{SU}\, Q_{m,d}(a_{SU}) .
       \quad}                                                       \tag{9}
\]
Here \(B_{SU}\) uses the original tags. The replacement by six
is confined to the lower mean. Using the infinity coefficient
inside a nonlinear power would in general overestimate the
allowed contribution.

The [generator](compact_angular_contraction.py) uses the final price
\[
 \widehat Q_{SU}=\max\left\{\frac{d}{m-1},\,
           10^{-8}\left\lfloor10^8 Q_{m,d}(a_{SU})\right\rfloor\right\}.
\]
Both entries in this maximum are lower bounds on \(Q_{m,d}(a_{SU})\).
The rounding therefore weakens the right side of (9) because
\(V(S)B_{SU}\ge0\). The linear coefficient on \(V(S)\) after moving
the right side to the left is \(B_{SU}(1-\widehat Q_{SU})\) in
dimension \(d\), with the unchanged alternating tail above it.
The control uses the stored eight-dimensional chamber to compute
volumes from unshifted internal-angle sums. It checks \(T_0=N_U\)
on every target class and each of the rounded comparisons.

The inequalities give necessary conditions only. In dimensions
at most three there is no nontrivial comparison in (1) or (9).
A verified separation and geometric review would be needed before
inferring any change to a dimension bound.
