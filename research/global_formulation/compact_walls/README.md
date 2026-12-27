# Compact wall comparisons

The [coverage argument](coverage.md) starts from one vertex and its
actual closing walls. The [other endpoints](endpoints.md) use the same
functional. The [radius checks in dimensions seven and eight](radius.md) and the
[simple-bond estimate](simple_pair.md) provide local inputs for the
tests in dimensions nine and ten. The [linear program](linear_program.md)
uses three inequalities obtained by combining the local comparisons. The calculation below concerns the extra
side or sides of a polygon forced by a pair of disjoint lines.

## The polygon beyond the perpendicular feet

Release two original directions. Clear the other \(n-2\) normals
\(S\) from all remaining walls. This amounts to orthogonal projection
onto the Lorentz three-space of the polygon. Each projection adds
nonnegative multiples of \(S\), and products of different projected
walls are nonpositive by acuteness. The polygon is compact. A projected
spacelike wall gives a side whenever it has an intersection with the
polygon. The side angles need not be Coxeter.

Take the two sides following the incident sides at the original vertex
\(p\). Suppose their outward projected unit normals \(C,D\) have
\(-C\cdot D=g>1\). Write \(L=\sqrt{g^2-1}\). The two feet
\[
          Q=(gC+D)/L,\qquad Q'=(C+gD)/L
\]
are feasible by acuteness. Put \(s=-p\cdot C,\ t=-p\cdot D\) and
\[
 A=(s+gt)/L^2,\qquad B=(gs+t)/L^2,\qquad
 T=\sqrt{As+Bt-1},\qquad R=(AC+BD-p)/T .
\]
We use this test only for \(T>0\). The vector \(R\) is the common
unit tangent orthogonal to both \(C,D\), pointing away from \(p\).
Indeed \(p\cdot R=-T\), and for either incident old normal \(n\),
\(R\cdot n=(AC+BD)\cdot n/T\le0\). Thus the sides at the feet extend
toward their next vertices in the \(+R\) direction. More explicitly
each incident old side has strictly negative product with \(R\).
Otherwise its normal would be perpendicular to both \(C,D\), hence
proportional to \(R\), contradicting \(p\cdot R\ne0\).
The incident side has product zero at the starting end of its
successor side and nonpositive product at the foot.

**Either one further side meets both, or both steps have tangent at
least \(1/g\).** For the next wall on the \(C\) side write \(E'\)
for its projected unit normal and
\(\gamma=-C\cdot E',\ \delta=-D\cdot E'\). If \(\delta<1\) then
the intersection with \(D\) is in the polygon. Project \(p\) off
\(D,E'\) and normalize. The two new coefficients are nonnegative,
and every other wall inequality holds by acuteness. The null case
\(\delta=1\) would give a feasible ideal point. Thus if there is
no common next side, \(\delta>1\). In this case
\(u=-Q\cdot E'=(g\gamma+\delta)/L>1/L\).
The tangent of the step to this wall from the foot is
\[
             \frac{u}{\sqrt{1+u^2-\gamma^2}}\ \ge\ 1/g .
\]
The same argument applies at \(Q'\). We may therefore impose both
linear inequalities
\[
             F(Q)+aF(R)\le\sqrt{1-a^2},\qquad
             F(Q')+bF(R)\le\sqrt{1-b^2}
\]
at \(a=b=1/g\) in this alternative. Any shorter nonnegative lengths
also work, by convexity along the sides.

### The common next side

Use the **actual unit wall** \(e\) defining the common next side.
Since it meets \(S\), its contacts \(\beta\) with those normals
are finite, with at most one nonzero contact per component.
Let \(M\) be the old inverse on \(S\) and \(v=M\beta\).
Then \(e'=e+\sum v_i n_i\) has square
\(\sigma=1-\beta^\top M\beta>0\). For clarity, let \(c,d\)
be the scaled original walls giving \(C,D\), with projected lengths
\(z,w\) and projections \(c',d'\). Put
\[
 h=-c'\cdot d',\quad \Delta=h^2-z^2w^2,\quad
 x=-c'\cdot e',\qquad y=-d'\cdot e'.
\]
Here \(x,y\) incorporate the known retained contact corrections.
For example \(x=-c\cdot e+\beta_c^\top M\beta\), where \(\beta_c\)
is the scaled list of contacts of \(c\) with \(S\).
The actual contacts of \(e\) with \(c,d\) are finite since each
pair meets at a vertex. Require \(x<z\sqrt\sigma,\ y<w\sqrt\sigma\)
by sphericity at these corners.

The two products and the norm determine the projection, with sign
fixed by meeting both sides beyond the feet:
\[
 a_0=(w^2x+hy)/\Delta,\qquad b_0=(hx+z^2y)/\Delta,\qquad
 D_0=\sqrt{\sigma+a_0x+b_0y},\qquad
 e'=a_0c'+b_0d'+D_0 R .
\]
The sign also follows from \(e'\cdot R>0\) since the wall must
terminate the forward side. This includes the case of a right
angle at each foot. The actual two step tangents are
\[
           a=\frac{-Q\cdot e'}{D_0},\qquad
           b=\frac{-Q'\cdot e'}{D_0}.
\]
Test \(e=e'-\sum v_i n_i\) against every known wall, respecting
the possibility that a further known opposite is \(e\) itself.
One may test its height and the two new endpoint inequalities
before retaining an alternative. Every finite label beyond the cutoff
is included by an interval ending at one. The [implementation](polygon.hpp)
takes the two coordinate minima over the surviving alternatives and
the two lengths \(1/g\). On an unfinished local enumeration it adds
no row from this test. The contact spectrum was used solely for the
original normals.

## A common perpendicular and one centre

These are local inequalities for the [compact distance formulation](../README.md#compact-dimension-work).
They are proposed inputs pending independent review. An open interval below the energy threshold
neither realizes a chamber nor proves a dimension bound.

## A gap at both feet

Let \(P\) be a compact hyperbolic Coxeter polytope. Use the Lorentz product
of signature \((n,1)\), unit outward normals and the positive sheet. Fix a
future timelike functional \(F\) that is positive on the normals and at most
one on \(P\). In particular one can use \(F(Y)=-(p-x)\cdot Y\) at a
farthest vertex \(p\), as in the [projection argument](../compact_projection.md).
Keep this same functional on the entire chamber.

Let \(c,d\) be two actual unit normals with \(g=-c\cdot d>1\). Put
\[
 L=\sqrt{g^2-1},\quad q=(d+gc)/L,\quad q'=(c+gd)/L,\quad
 W=\langle c,d\rangle^\perp,\quad
 t=(1+4L^2)^{-1/2},\quad r=\sqrt{1-t^2}.
\]
The feet \(q,q'\) are in \(P\). Indeed, their squares are \(-1\), they
are future pointing by positivity of \(F\), and their products with \(c,d\)
are \(0,-L\) in either order. Acuteness gives all the other wall
inequalities. A further wall passes through either foot exactly when its
normal belongs to \(W\), and then it passes through both. Denote that set
of normals by \(J\).

**Lemma.** For a unit \(u\in W\) satisfying \(u\cdot e\le0\) for all
\(e\in J\), both feet satisfy
\[
             F(q)+t F(u)\le r,\qquad F(q')+t F(u)\le r.              \tag{1}
\]
In particular if \(|J|<n-1\), both heights are at most \(r\).

To prove this, let \(\sinh \rho=1/(2L)\). Every wall apart from \(c,d\)
and \(J\) has negative product of magnitude at least \(1/2\) with at
least one of \(c,d\). This uses the full Coxeter spectrum, including
disjoint walls. Its hyperbolic distance from **each** foot is therefore
at least \(\rho\). It cannot cut the open ball of radius \(\rho\)
about either foot. The other inequalities hold along
\(q\cosh s+u\sinh s\), \(0\le s\le\rho\), by orthogonality to \(c,d\)
and the choice of \(u\). The same holds at \(q'\).
Evaluation at \(s=\rho\) proves (1). When \(|J|<n-1\), take both signs
of a unit vector in \(W\) perpendicular to \(J\) and average.

If \(|J|=n-1\), the feet are the endpoints of an actual edge. Its
interior lies on the facets of \(J\), and the two endpoints are cut
by \(c,d\). This is the only remaining possibility by simplicity and
positive definiteness at a vertex. For the unit duals \(U_j\) of \(J\)
in \(W\), take \(u=-U_j\) in (1). This yields one linear comparison
per transverse edge at each endpoint.

## Directions available without knowing the full link

For a known actual normal \(f\) with a nonzero contact to \(c\) or
\(d\), project it to \(W\). For every \(e\in J\) this projection has
product \(f\cdot e\le0\). Thus the unit projection is an admissible
direction in (1) whenever nonzero. The same argument works for \(p\).
With \(a=-f\cdot c,\ b=-f\cdot d\) write
\[
 A=(a+gb)/L^2,\qquad B=(ga+b)/L^2,\qquad
 u=\frac{f-Ac-Bd}{\sqrt{f^2+Aa+Bb}} .
\]
One may also first clear any known old subset of \(J\) from \(f\).
This adds nonnegative multiples of those normals, sets their products
to zero and preserves the needed inequalities on the others.
This construction tests **both** feet without assuming that they are
vertices. The code in [transverse.hpp](transverse.hpp) restores the
scales of the two original walls before doing the comparison.

## An explicit test when all but one transverse normal are known

Suppose \(S\) consists of \(n-2\) old normals through \(p\) perpendicular
to both \(c,d\). Write \(C\) for the inverse Gram on \(S\). Project \(p\)
orthogonally off the Lorentz plane of \(c,d\). If this projection is nonzero,
take \(B_0\) in its opposite direction, of unit norm. It is the unique unit
vector in \(W\) perpendicular to \(S\) with \(-p\cdot B_0>0\).
In the notation \(s=-p\cdot c,\ v=-p\cdot d\),
\[
 A=(s+gv)/L^2,\quad B=(gs+v)/L^2,\quad
 T=\sqrt{As+Bv-1},\qquad B_0=(Ac+Bd-p)/T.
\]
If \(J=S\), both signs of \(B_0\) are admissible in (1). In particular
\[
             \max(F(q),F(q'))+t\,|F(B_0)|\le r.                    \tag{2}
\]

Otherwise \(J=S\cup\{f\}\). There is no third alternative. Write
\(b_i=-f\cdot n_i,\ a=Cb,\ h=1-b^\top Cb\). Positivity of the Gram
requires \(h>0\). Necessarily
\[
                f=\sqrt h\,B_0-\sum_{i\in S}a_i n_i.               \tag{3}
\]
Here the sign follows from \(-p\cdot f>0\). This last condition is automatic
when the two old normals outside \(S\) each contact \(c\) or \(d\).
When one of \(c,d\) is itself old, it cannot serve as \(f\).
The old Gram is a forest. Among each connected component of \(S\) at most
one \(b_i\) is positive. Two would create a cycle in the positive definite
Gram on \(J\). The nonzero possibilities are all finite cosines. This
describes the whole domain in (3), including unbounded labels.

Test (3) against the other known walls. With an actual wall \(w\)
distinct from \(f\) the number
\[
 -f\cdot w=\sqrt h\,(-B_0\cdot w)-\sum_i a_i(-n_i\cdot w)
\]
must be zero, a finite cosine or greater than one. Omit this test
when \(w=f\) remains possible. The strict positivity of \(\sqrt h\)
persists in a closed interval enclosing the large-label limit. In particular,
if the sum vanishes and \(-B_0\cdot w>0\), the product must reach \(1/2\).

The transverse unit duals in the edge alternative are \(B_0\) and
\[
 U_j=\frac{\sqrt h\sum_k C_{jk}n_k+a_j B_0}
            {\sqrt{h C_{jj}+a_j^2}},\qquad j\in S.
\]
Substitution in (1) keeps both endpoint comparisons on the original
linear functional. When \(a_j=0\) cancel \(\sqrt h\) before interval
evaluation. If every possible edge completion fails a necessary test,
(2) is compulsory. No flag assumption is used.

## Two walls with one old contact each

Let the two actual unit walls have the forms
\[
     a=(t p-U_i)/\alpha,\qquad b=(u p-U_j)/\beta,
     \qquad \alpha^2=1-t^2,\quad\beta^2=1-u^2 .
\]
These are exactly the forms obtained with a single old contact on
each wall. The squared norm identity gives the denominators and the
positive times determine \(t,u\). Write \(g=-a\cdot b\),
\(K=U_i\cdot U_j>0\), and for convenience relabel so
\(\alpha\ge\beta\). Then
\[
      tu=K+g\alpha\beta,\qquad
      X_i+X_j=t+u-\alpha F(a)-\beta F(b).
\]
In particular the same two unknown distances control the product
and the heights. Let \(h\) bound every unit wall height. An upper
bound \(C\le 2h\) on \(F(a)+F(b)\) gives
\[
   X_i+X_j\ge t+u-a_0\alpha-(C-a_0)\beta,\qquad
   a_0=\min(h,C).
\]
For \(g=0\) use \(C=2h\), and for \(g=1/2\) use also the
[simple-pair comparison](simple_pair.md). For heavier finite labels
use the normal projection bound on the Coxeter face,
\(C^2\le2(1-g)(e-b_{n-2})\) as an alternative to the individual caps.
For \(g>1\) add the two inequalities at the perpendicular feet to get
\[
                 F(a)+F(b)\le2\sqrt{(g-1)/(g+1)}.
\]
The argument uses the actual walls themselves.

Here is a convenient one-dimensional check. Take lower bounds
\(k\le K,\ L\le g\). Then
\[
    \beta^2\le(1-k)/(1+L),\qquad
    \sqrt{(1-\alpha^2)(1-\beta^2)}\ge k+L\alpha\beta .
\]
On an interval \(x\le\beta\le y\), substitute \(x\) in the last
inequality and square. The result is
\[
 (1-x^2+L^2x^2)\alpha^2+2kLx\alpha\le1-x^2-k^2.
\]
Use its positive root to bound \(\alpha\) above, thus \(t\) below,
and \(u\ge\sqrt{1-y^2}\). The second height satisfies \(X_j\ge J(u)\)
and \(X_j\ge u-a_0\beta\). Since \(X_i\ge K X_j\), the lower bound
on \(X_j\) alone also gives a price on the sum. All resulting
**sum** inequalities are independent of which wall was relabelled.
Take the minimum over the intervals. The infinite disjoint range is
covered in \(\sqrt{(g-1)/(g+1)}\) up to \(h\), with the final
interval from \(h\) through one using just the individual caps.

## Counting the corners of a projected polygon

For old axes \(i,j\), let \(K=U_i\cdot U_j\) and
\(P=|\operatorname{proj}_{\langle U_i,U_j\rangle} x|^2\).
Write \(z=\sqrt{1-P},\ r=\sqrt{(1+K)/(1-K)}\).
The [angle comparison](../compact_wall_prices.md#radius-and-polygon-corners)
at the two adjacent vertices gives the necessary inequality for
a polygon with at least \(m\) corners,
\[
 2\arctan(zr)+\arctan(z/r)+(m-3)\arctan z\le\pi .
\]
It uses the original functional restricted to the plane of the
polygon and the fact that all its angles are nonobtuse. The two
distinct sides succeeding the old sides, if disjoint, require at least five corners, so take \(m=5\).
When all possible joining walls have been excluded, \(m=6\) applies.
No lower bound from a sixth corner is used if the joining-wall
calculation stopped early.

The left side is increasing in \(z\) and nondecreasing in \(r\ge1\).
For the latter assertion the sign of the derivative comes from
\(2r^2+2z^2-1-z^2r^2\ge0\). To certify that a trial \(z\) is too
large, use a lower bound on \(r\) and check that the imaginary part of
\((1+izr)^2(1+iz/r)(1+iz)^{m-3}\) is strictly negative. The arguments
are positive, so a negative imaginary part proves the required strict
inequality. This test uses only rational operations and square roots.

For a resulting lower bound \(P\ge b^2\) one has
\(X_i+X_j\ge(1+K)b\) by the nonnegative dual expansion in this
plane. For \(X_j\le b\) also
\[
       X_i\ge K X_j+\sqrt{(1-K^2)(b^2-X_j^2)}.
\]
Indeed \(P=X_j^2+(X_i-KX_j)^2/(1-K^2)\) and \(X_i\ge K X_j\).
On the known interval of \(X_j\) ending at or before \(b\) use the
chord of this concave function. A chord ending at \(b\) remains
valid past \(b\), since it continues below \(K X_j\). This gives a
linear row in the two heights. Interchange the axes for a second row.

### Contributions from the actual neighbours

There is a useful refinement even when the two opposite sides
intersect. Let \(g_i,g_j\) be the cosines at the two adjacent
vertices. For the opposite \(a\) closing \(i\), write
\(L=G_{-i}^{-1}\) and let \(\beta\) list the scaled contacts.
With \(\sigma\) the squared length of \(a\) after clearing
\(S=\{i,j\}^c\), the normalized projected cosine is
\[
                 g_i=(L\beta)_j/\sqrt{L_{jj}\sigma}.
\]
This follows by taking the product with the unit old normal on
the side through \(p\) retaining \(j\). In old normal coordinates
that unit normal is \(L e_j/\sqrt{L_{jj}}\). Interchange \(i,j\)
for the other cosine.

Put \(v=\frac12\sum_{\ell=i,j}(g_\ell+g_\ell^3/6)\). The
[full angle sum](../compact_wall_prices.md#radius-and-polygon-corners)
permits adding \(\arctan(zv)\) to the left-hand side because
\(\arcsin g\ge g+g^3/6\) and \(\arctan x\le x\) for \(x\ge0\).
For a quadrilateral with last cosine \(g\), the contribution
of that last corner is at least
\(\arctan(z\sqrt{(1+g)/(1-g)})\) after the common division by two.
When the side count is uncertain take \(g=0\) and only four sides.
The [angle checker](angles.hpp) rounds \(g\) and \(v\) down to
multiples of \(1/128\) and uses the same imaginary-part certificate.


At a right angle of the old vertex there is a sharper version for
an asymmetric split. Write \(x_0=X_i,\ y_0=X_j\) and
\(z^2=1-x_0^2-y_0^2\). The two angles at the projected centre
contributed by \(p\) sum to
\(\arg(x_0y_0+\mathrm i z)\) by the addition formula.
The two adjacent corners each contribute at least the same amount,
plus the neighbour correction. Thus
\[
    3\arg(x_0 y_0+\mathrm i z)+2\arctan(zv)+
    \begin{cases}
      2\arctan(z\sqrt{(1+g)/(1-g)})&\text{four corners},\\
      4\arctan z&\text{at least five}
    \end{cases}
    \ \le 2\pi .
\]
The left side decreases in both heights. Test a pair of upper bounds.
When \(z^2>3x_0^2 y_0^2\) the first term alone exceeds \(\pi\).
A strictly positive imaginary part of the product of all the factors
then proves that the sum exceeds \(2\pi\). Each rejection gives a
lower bound for one height conditional on the upper bound for the
other. This is the [right-angle comparison](../compact_face_distances.md#one-remaining-component-of-rank-one)
with the squared polynomial signs checked explicitly. For a singleton
beside a rank of at least eight use also \(X_j^2<e-.773\) by
the same component estimate.


## Combining more than two walls on one face

We can separate normal projections by a small positive semidefinite
matrix. Take a connected collection \(J\) of \(k\) known actual unit
walls with positive definite Gram \(B\). Use only a diagram with a
multiple edge or the four-node fork. By the
[Coxeter face theorem](../compact_projection.md#scope) the intersection
is a compact Coxeter face of dimension \(n-k\). No assumption is made
about other intersections. When \(n-k\ge5\) let \(b\) be the radius
floor in this dimension, and \(f\) the list of heights. The projection
comparison yields
\[
                \begin{pmatrix} e-b&f^\top\\ f&B\end{pmatrix}
                           \succeq 0 .
\]
Indeed \(f^\top B^{-1}f\le E-b\) by applying the radius floor to
the normalized projected centre and using \(F\le1\) on the face.
In an uncertain cell, require strict positive lower bounds for
all pivots, and certify both connectivity and the required edges.

Any vector \(u\ge0\) gives the linear comparison
\[
                    u^\top f\le\sqrt{(e-b)\,u^\top B u}.
\]
The [separation routine](faces.hpp) uses the approximate direction
\(B^{-1} f\) only to propose dyadic coefficients. It takes an upper
bound for their squared norm, and rounds their multipliers on the
positive scaled heights down. It can omit any such comparison without
losing a feasible solution.
