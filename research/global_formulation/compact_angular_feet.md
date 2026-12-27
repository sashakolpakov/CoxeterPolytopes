# One distance variable and both feet at every retained set

Choose one interior point and let \(p\) be a farthest vertex,
using one height \(F=-z\cdot{}\) with \(F(p)=1\).
Write \(\delta=-z^2\) and \(f_j=F(n_j)>0\) on the wall
normals. The normals may have arbitrary fixed positive scales.
All unit points of the chamber have height at most one.
Indeed a point in the cone is a nonnegative combination of
unit vertices, and its timelike length is at least the sum
of the coefficients by the Lorentz inner product inequality.

On an edge from \(p\), let \(i\) be the wall left behind,
\(h\) the new wall and \(K\) the retaining walls. Use the
actual angle data at the two ends, with Gram matrices on
\(K+i\) and \(K+h\). We leave the product of \(i,h\) unknown.
This applies to any compact Coxeter chamber, with no
restriction on the dimension, the finite labels or the
distances of disjoint walls. In particular a facet or
a lower dimensional face need not be Coxeter.

## Keeping the same length in all the projections

Use the inverse \(C\) of the Gram on \(K+i\), set
\(d=1/C_{ii}\), and write \(\omega_i\) for the dual to \(n_i\).
The unit dual is \(U_i=\sqrt d\,\omega_i\). For \(B\subseteq K\)
let \(C_B\) denote the inverse on that subset and put
\[
   u_j=-n_j\cdot n_h,\quad v_j=-n_j\cdot n_i\ (j\in K),\qquad
   R_B=\sum_{j\in B}(C_B u_B)_j n_j .
\]
Put \(b^2=n_h^2-u_K^\top C_Ku_K>0\). Write \(L\)
for the edge length. Our two scalar observations are
\[
            \ell=\frac{\sqrt d}{b\cosh L},\qquad
            t=\sqrt d\tanh L,\qquad t^2+b^2\ell^2=d .
\]
Project \(n_h\) off \(K\). The result has length \(b\),
is perpendicular to the other endpoint
\(\cosh L\,p-\sinh L\,U_i\), and has negative product with \(p\).
Consequently
\[
             \ell n_h=t p-d\omega_i-\ell R_K,\qquad
             \ell f_h=t-d(Cf)_i-\ell F(R_K).                 \tag{1}
\]
Here \(Cf\) uses just the walls at \(p\).
Keep the first moments of \(1,\ell,t,f_j,\ell f_j\) on all
these walls, including \(h\). Only the edge determines \(\ell\).
The circle equation is linear in the second moments. For the
actual lift all moments are point evaluations or their averages.
Requiring only positive semidefiniteness relaxes the rank.
Membership in a shared occurrence class does not justify
multiplying separately averaged quantities.

## Two possible signs

Project \(n_i,n_h\) off any \(B\subseteq K\) and call the
results \(a_B=n_i+\sum_{j\in B}(C_B v_B)_j n_j\) and
\(b_B=n_h+R_B\). Write
\[
 A=a_B^2>0,\quad D=b_B^2>0,\quad
 X=F(a_B),\quad Y=F(b_B),\quad c=-\ell\, a_B\cdot b_B.
\]
The number \(c\) is affine in the scale variable,
\[
      c=d-\ell\big(v_K^\top C_K u_K-v_B^\top C_B u_B\big).
                                                               \tag{2}
\]
This follows by taking products in (1). The coefficient
subtracted is nonnegative by inverse positivity and the Schur
complement. Hence at fixed endpoint diagrams the sign of
\(c-\ell\sqrt{AD}\) changes at most once. At \(B=\varnothing\)
equation (2) keeps the actual exchanged product. At \(B=K\)
one has \(c=d\). The intermediate sets impose **simultaneous**
constraints on the same linear quantities.

Equality \(c^2=\ell^2 AD\) is impossible. A positive combination
of \(a_B,b_B\) would give a feasible ideal ray. Its product is
zero with both projected walls and with \(B\), hence with
\(i,h\) as well. The combination is nonnegative in the original
normals, so has nonpositive product with every remaining wall.
Its positive height supplies the time orientation.

### Disjoint projected walls

If \(c^2>\ell^2 AD\), the feet of the common perpendicular
give just two cones of size three. Define
\[
     P=cX+A\ell Y,\qquad Q=cY+D\ell X .
\]
Then
\[
 \boxed{\quad
 \begin{pmatrix}
 c& A\ell &P\\ A\ell& c A/D&0\\ P&0&c A
 \end{pmatrix}\succeq0,\qquad
 \begin{pmatrix}
 c& D\ell &Q\\ D\ell& c D/A&0\\ Q&0&c D
 \end{pmatrix}\succeq0 .\quad}                               \tag{3}
\]
Indeed \(c a_B+A\ell b_B\) is perpendicular to \(i\) and
\(B\), has negative product with \(h\), and is a nonnegative
combination of the original normals. This checks every other
wall. Its Lorentz square is \(-A(c^2-\ell^2 AD)\). Normalize
and use the height bound to get
\(P^2\le A(c^2-\ell^2 AD)\), equivalent to the first matrix
by the Schur complement. Interchange the two walls for the
second. Both arguments apply at the same centre. At \(B=K\)
they recover the original endpoint and its neighbor.

Testing a matrix on any fixed vector gives a linear row,
since \(cX\) and \(cY\) involve only the moments just specified.
For instance for \(r,s\ge0\) one can take
\[
             c(1+r^2 A/D+s^2 A)-2 r A\ell-2s P\ge0 .
\]
The analogous second row uses \(D,A,Q\).
With rational Gram data these rows need no radicals for
rational test vectors. In particular one can leave every
disjoint exchange on its entire continuous domain. No
subdivision by its length is needed for (3).

### Intersecting projected walls

If \(c^2<\ell^2 AD\), all the normals of \(B+i+h\)
have positive definite Gram. The Schur complement of
the bottom three diagonal blocks gives
\[
 \boxed{\quad
 \begin{pmatrix}
 \ell(1-\delta)&\ell f_B^\top&\ell X&\ell Y\\
 \ell f_B&\ell G_B&0&0\\
 \ell X&0&\ell A&-c\\
 \ell Y&0&-c&\ell D
 \end{pmatrix}\succeq0 .\quad}                               \tag{4}
\]
The squared projection height of \(z\) onto their common
face is at most one. Indeed projection adds nonnegative
multiples of the original normals and preserves strictness on
every other wall, so the normalized projection belongs to
the chamber. For (4) add the observation \(\ell\delta\),
or use zero in its place. The latter gives a relaxation.
Eliminating \(B\) first in the Gram gives the displayed basis.

For an unknown exchange one may split by the ordered
thresholds in (2), keeping one joint measure on each part.
All observations, including the full vector of heights, must
sum to their common marginals. A disjoint exchange needs
just one part since projection can only increase the magnitude
of the negative contact and decrease the two lengths.
A finite exchange can use its actual cosine in (2).
The same derivation applies without bounding an unbounded
finite label. A calculation pooling endpoint types would
also need outward bounds for their varying coefficients.

## Scope of the check

The [checker](../../scripts/check_compact_angular_feet.py)
uses the actual roots in the compact example, including
their common nonunit normalization. It checks the projected
points against all walls, the affine identity, the two signs,
and the corresponding Schur tests over the exact field.
These are candidate constraints for the
[farthest-vertex formulation](compact_wall_flow.md).
The change of maximum matters. Applying the upper bound of
one to an arbitrary incidence in an angular sum would be
invalid. No numerical optimization or claim of exclusion
is part of this check. Independent geometric review is pending.
