# Coupled steps beyond the common perpendicular of two polygon sides

Consider any two-face through a vertex \(p\) of a compact hyperbolic
Coxeter polytope. Use the two sides \(C,D\) following the sides through
\(p\), one in each direction around the boundary. As in the
[perpendicular-foot comparison](compact_walls/README.md#the-polygon-beyond-the-perpendicular-feet),
use the same letters for the outward unit normals **in the plane of
the polygon**. Suppose \(-C\cdot D=g>1\). A pentagon can have one
side joining \(C\) to \(D\) away from \(p\). The following estimates
apply when the polygon has \(m\ge6\) sides, so the next sides \(E,F\)
on the respective paths away from \(p\) are distinct.

Let \(Q,Q'\) be the feet of the common perpendicular on \(C,D\), and
let \(R\) be the unit normal to that perpendicular pointing away from
\(p\) in the polygon plane. Write \(a,b\) for the hyperbolic tangents
of the distances from \(Q,Q'\) to the next vertices \(C\cap E,D\cap F\).
Then
\[
                 ab\ge\frac1g.
\]
For the original linear height \(H\), positive and at most one throughout
the chamber, this gives
\[
       \frac{H(Q)+H(Q')}{2}+\frac{H(R)}{\sqrt g}
                    \le \sqrt{1-\frac1g}.
\]
When \(m\ge7\) the stronger comparison is
\[
       \frac{H(Q)+H(Q')}{2}+\sqrt{\frac{2}{g+1}}\,H(R)
                    < \sqrt{\frac{g-1}{g+1}}.
\]
For instance, at a diameter endpoint one takes \(H(Y)=-q\cdot Y/\cosh
\Delta\) with the same remote endpoint \(q\) on every face. No sign
assumption on \(H(R)\) is needed. A hexagon admits an interpolation
between the two coefficients using its actual angle at \(E\cap F\).

## Why the two steps are defined

Clear the \(n-2\) retained wall normals of the face by orthogonal
projection. Their Gram matrix \(G\) is positive definite. For an
outside normal with contacts \(\beta\ge0\) against them, projection adds
the combination with coefficients \(G^{-1}\beta\ge0\). Indeed
\(G=I-B\) for a symmetric nonnegative \(B\) of spectral radius below
one. For two outside walls projection subtracts
\(\beta^\top G^{-1}\beta'\) from their scalar product. A side of the
polygon has spacelike projected normal, since it cuts the plane in a
line. Normalizing gives pairwise nonpositive products for all distinct
side normals. The projected angles need not be Coxeter angles.

Two nonadjacent sides have product strictly below \(-1\). Otherwise,
for product greater than \(-1\), project a relative interior point of
the polygon off the two normals. The positive definite pair again adds
nonnegative coefficients. Normalization gives a point on both sides
inside every other half-plane. For product \(-1\) their sum is a nonzero
future null vector satisfying every side inequality, contradicting
compactness. The polygon in its plane is the intersection of its side
half-planes, so these checks suffice for all original walls.

Put \(L=\sqrt{g^2-1}\). Then
\[
               Q=(gC+D)/L,\qquad Q'=(C+gD)/L.
\]
They are future unit vectors, as one sees by pairing with a relative
interior point. They lie on the respective sides by the signs of all
other products. Any third side through either foot is orthogonal to
both normals and contains the entire common perpendicular segment.
Such a side cannot contain \(p\). Indeed the part of the perpendicular
line in the two half-planes is exactly the segment, whose interior
contains no vertex and whose ends lie on \(C,D\). A third side through
one foot would thus join the two sides away from \(p\), forcing a
pentagon. Both feet are therefore interior to their respective sides.

Choose the sign of \(R\perp C,D\) by \(p\cdot R<0\). To see which way
the next vertices lie, set \(s=-p\cdot C>0,\ t=-p\cdot D>0\). The
projection of \(p\) to the span of \(C,D\) is
\[
           P=\frac{s+gt}{L^2}C+\frac{gs+t}{L^2}D.
\]
Thus \(R\) is a positive multiple of \(P-p\). Both side normals through
\(p\) have nonpositive products with \(R\). Their products are strictly
negative, since equality would make the normal perpendicular to both
\(C,D\), hence parallel to \(R\). The forward rays from the feet in
direction \(R\) therefore end on \(E,F\), respectively. In particular
\(0<a,b<1\) and the vertices are
\[
              (Q+aR)/\sqrt{1-a^2},\qquad
              (Q'+bR)/\sqrt{1-b^2}.
\]

## Four side normals

Write \(\alpha=-C\cdot E,\ \beta=-D\cdot F\), both in \([0,1)\).
In the two orthonormal Lorentz frames the unit normals have the forms
\[
 \begin{aligned}
 E&=-\alpha C+A(aQ+R), & A&=\sqrt{(1-\alpha^2)/(1-a^2)},\\
 F&=-\beta D+B(bQ'+R), & B&=\sqrt{(1-\beta^2)/(1-b^2)}.
 \end{aligned}
\]
The signs follow by pairing with the feet, which are strictly inside
the new half-planes. Since \(Q\cdot D=Q'\cdot C=-L\), acuteness gives
\(AaL\ge g\alpha,\ BbL\ge g\beta\). Now \(Q\cdot Q'=-g\), so
\[
 E\cdot F=AB(1-gab)+\alpha BbL+\beta AaL-g\alpha\beta
          \ \ge\ AB(1-gab)+g\alpha\beta.
\]
In particular \(ab\ge1/g\), which improves the two separate floors
\(a,b\ge1/g\). Equality holds exactly when \(\alpha=\beta=0\) and
\(E\cdot F=0\). Indeed the two mixed terms minus \(g\alpha\beta\)
have positive sum if either contact is positive, including when only
one is positive. Thus equality requires a hexagon.

More generally let \(0\le c\le1\) be a lower bound for \(-E\cdot F\).
For a hexagon one may use the actual projected corner cosine. For
\(m\ge7\) the two sides are nonadjacent and one may take \(c=1\).
The same calculation gives
\[
          gab\ \ge\ 1+c\sqrt{(1-a^2)(1-b^2)}.                  \tag{1}
\]
This is strict for \(m\ge7\).

## A family of linear comparisons

For either foot \(Y\) and its step \(u\), the original height comparison
is \(H(Y)+uH(R)\le\sqrt{1-u^2}\). Let \(0\le w\le1\), and take
\(\tau=1/g\). The smallest possible weighted average \(wa+(1-w)b\)
on the closed box \(0\le a,b\le1,\ ab\ge\tau\) is
\[
 d_w=
 \begin{cases}
 w+(1-w)\tau & w\le\tau/(1+\tau),\\
 2\sqrt{w(1-w)\tau} & \tau/(1+\tau)\le w\le1/(1+\tau),\\
 w\tau+1-w & w\ge1/(1+\tau).
 \end{cases}
\]
This follows by minimizing \(wu+(1-w)\tau/u\) on \([\tau,1]\).
Average the height comparisons with those weights and use concavity
of \(u\mapsto\sqrt{1-u^2}\). The resulting inequality at the average
step also holds at zero, and hence throughout the intervening interval.
In particular
\[
             wH(Q)+(1-w)H(Q')+d_w H(R)\le\sqrt{1-d_w^2}.
\]
Taking \(w=1/2\) gives the first displayed height bound.

## Half-lengths and the longer circuit

Put \(r=\tanh(\operatorname{artanh}(a)/2)\), and define \(s'\) the
same way from \(b\). Substitution in (1) gives
\[
  4grs'\ge (1+c)(1+r^2{s'}^2)+(1-c)(r^2+{s'}^2).
\]
Using \(r^2+{s'}^2\ge2rs'\), set
\[
       x=\frac{2g-1+c}{1+c}>1,\qquad
       u_0=x-\sqrt{x^2-1}.
\]
Then \(rs'\ge u_0\), strictly for \(m\ge7\), when \(x=g\).
For either foot \(Y\) its half-length tangent \(v\) satisfies
\[
       (1+H(Y))v^2+2H(R)v+H(Y)-1\le0.
\]
Consequently the product of the two upper roots must be at least
\(u_0\), strictly larger for \(m\ge7\). Each upper root is
\[
              \frac{\sqrt{1+H(R)^2-H(Y)^2}-H(R)}{1+H(Y)} .
\]

For a linear comparison set \(z=\log v<0\) and define
\[
  A_z=-\tanh z,\qquad U(z)=A_z-H(R)\operatorname{sech} z .
\]
The step inequality is \(H(Y)\le U(z)\). The domain \(U(z)>0\)
is an interval since it is equivalent to \(-\sinh z>H(R)\).
On it, \(\min(1,U(z))\) is concave and nonincreasing. In fact
\[
        U'=-1+A_z U,\qquad U''=-A_z+(2A_z^2-1)U .
\]
Both derivatives are strictly negative where \(0<U\le1\), since
\(0<A_z<1\) and \(2A_z^2-1<A_z\). At a crossing of level one the
derivative is negative, so clipping above one preserves concavity.
Apply Jensen to \(\log r,\log s'\) and use their mean at least
\((\log u_0)/2\). Converting back gives
\[
         \frac{H(Q)+H(Q')}{2}+dH(R)\le\sqrt{1-d^2},
         \qquad d=\frac{2\sqrt{u_0}}{1+u_0}
                 =\sqrt{\frac{1+c}{g+c}} .
\]
For \(m\ge7\) the comparison is strict. If \(U((\log u_0)/2)\le1\),
use the strict increase in the mean logarithm and the strictly negative
derivative. Otherwise use \(H(Q),H(Q')\le1\).

## Using both paths around the polygon

The steps from the feet in direction \(-R\) end on the two sides
through \(p\). These are distinct and their projected cosine \(k\)
is known from the vertex Gram. The four-normal calculation and the
half-length argument apply to this path as well. With
\(d_j=\sqrt{(1+j)/(g+j)}\) and \(h=(H(Q)+H(Q'))/2\), the two
comparisons give
\[
     h-d_kH(R)\le\sqrt{1-d_k^2},\qquad
     h+d_cH(R)\le\sqrt{1-d_c^2}.
\]
Eliminating \(H(R)\) gives
\[
          h\le\frac{d_k\sqrt{1-d_c^2}+d_c\sqrt{1-d_k^2}}{d_k+d_c}.
\]
This bound is strict for \(m\ge7\). Both paths use the same projected
lines and original height.

These are pointwise necessary conditions for the indicated circuits.
They impose no bound on the number of other facets or on the original
dihedral labels. The pentagon alternative still requires the
[separate joining-wall test](compact_walls/README.md#the-common-next-side).
No solver input or dimension bound is changed here. Independent
geometric review is pending.
