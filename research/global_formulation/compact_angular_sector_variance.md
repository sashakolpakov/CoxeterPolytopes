# Disjoint sectors in a nonobtuse polygon

The [proposed comparisons](compact_angular_sector_variance.py) use the
original angular columns for all compact hyperbolic Coxeter chambers in
dimensions nine and ten, and the same lift in the dimension-eight control.
The first comparison applies at **every** corner of every quadrilateral
and longer polygon. It has a particularly short form. At interior angle
\(\theta\), put \(k=\cos\theta,\ s=\sin\theta\) and
\[
 \alpha(k)=\frac{\theta}{s}\frac{1-s}{1+2s}
                          \left(1+\frac{s}{4}+\frac{5s^2}{12}\right).
\]
If \(W\) is the squared projection height on the polygon \(X\) and
\(L_p\) the boundary flux at a corner as defined below, then
\[
        2 W\operatorname{area}(X)
              \ \le\ \sum_{p\in X}\big(1-\alpha(k_p)\big)L_p .        \tag{1}
\]
The prices depend on the actual polygon angles. They require no bound
on the labels or the number of sides. A separate comparison uses
exceptional components and includes triangles. The two packings are
used independently. All parent constraints and feature prices remain.
Independent mathematical review is pending.

## The original walls and the polygon

Let \(S\) be the original walls retaining \(X\). Project the normals of
its sides off those of \(S\) and normalize to unit length in the Lorentz
span of \(X\). These projections have positive square because the
retaining Gram enlarged by one side wall is positive definite.
The projected normals have nonpositive mixed products. Indeed the
Schur complement subtracts an entrywise nonnegative matrix since the
mixed products of original walls are nonpositive and the inverse of
the retaining Gram is nonnegative. The [original wall argument](compact_angular_contact_floor.md#contact-signs)
supplies these signs even for disjoint walls. At a vertex the projected
pair Gram is positive definite, so \(0<\theta\le\pi/2\). No Coxeter
condition on the angle of \(X\) is used.

Two nonconsecutive sides have outward unit normals with product at most
\(-1\). Otherwise their Gram would be positive definite. Projecting an
interior point of \(X\) to the common perpendicular space of these two
normals adds a nonnegative combination of them by inverse positivity.
The projection has negative square and lies on the future sheet after
normalization. All other side inequalities stay strict. This would give
a common vertex of the two sides, a contradiction. The side inequalities
suffice here since they are all facets of the convex polygon in its plane.

### A radius at each corner

Suppose \(X\) has at least four sides. At a vertex \(p\) set
\[
             R_p=\operatorname{artanh} k_p,\qquad
       \cosh R_p=1/s_p,\qquad \sinh R_p=k_p/s_p .
\]
The full sector subtending its interior angle out to \(R_p\) belongs
to \(X\). To see this take the two incident side normals \(n_1,n_2\)
at \(p\), with \(n_1\cdot n_2=-k_p\). For any other side normal
\(h\), put \(a_i=-h\cdot n_i\ge0\). At least one \(a_i\) is at least
one, since that side cannot be consecutive to both incident sides.
Decomposing \(h\) along \(p\) and its tangent plane gives
\[
 (-p\cdot h)^2
 =\frac{a_1^2+2k_pa_1a_2+a_2^2}{1-k_p^2}-1
 \ge \frac{k_p^2}{1-k_p^2}.
\]
The left side is the squared hyperbolic sine of the distance to the
**entire supporting line** of that side. Thus the open disk of radius
\(R_p\) stays on its correct side regardless of where the perpendicular
foot falls. Intersecting with the two incident half-planes gives the
sector. At a right angle its radius is zero.

### Separation of two sectors

For adjacent vertices \(p,q\) the two sides other than their common
side are nonconsecutive. If \(d=d(p,q)\), their normals have product
\(k_p k_q-s_p s_q\cosh d\). Indeed let \(u_p,u_q\) be the unit directions
from the ends along \(pq\) toward each other, with
\(u_p\cdot u_q=-\cosh d\). Taking \(v\) the common normal to \(pq\)
pointing inward, the side normals are \(-s_p u_p+k_pv\) and
\(-s_q u_q+k_qv\). Their product is at most \(-1\), giving
\[
                \cosh d\ge\frac{1+k_p k_q}{s_p s_q}
                               =\cosh(R_p+R_q).
\]

For nonadjacent vertices the diagonal lies inside the polygon and
splits the two angles into \(b_1,b_2\) at \(p\) and \(c_1,c_2\)
at \(q\), indexed on the same sides of the diagonal. On either side
use its own common normal \(v\) to the diagonal, pointing towards the
two chosen side rays. The same normal decomposition gives
\(\cos b_i\cos c_i-\cosh d\sin b_i\sin c_i\le0\), so
\(\cosh d\ge\cot b_i\cot c_i\). Now
\[
 \cot b_1\cot b_2=
 \frac{\cos(b_1-b_2)+\cos\theta_p}{\cos(b_1-b_2)-\cos\theta_p}
 \ge \cot^2(\theta_p/2).
\]
The denominator is positive, and the ratio decreases weakly with
\(\cos(b_1-b_2)\) because \(\cos\theta_p\ge0\). The same estimate
holds at \(q\). Multiply the two inequalities and take square roots
to obtain
\(\cosh d\ge\cot(\theta_p/2)\cot(\theta_q/2)=\exp(R_p+R_q)\).
In either case \(d\ge R_p+R_q\). Thus all sectors have disjoint
interiors by the triangle inequality.

## Flux available for the sectors

Keep the same interior vector \(z\), put \(H(x)=-z\cdot x\), and
write \(W=-z_X^2\) with \(z_X\) the projection to the span of \(X\).
Its normalization \(o\) lies in the interior of \(X\), by the same
projection argument applied to all original walls. The projections
to sides also satisfy all the original inequalities, strictly off the
retaining walls. Nested projections compose, so the perpendicular feet
from \(o\) are interior to their sides.

Use the [polygon measurements](compact_angular_polygon_flux.md) and
suppress their common scale and divisor. Put
\[
 V_X=\operatorname{area}(X)/(2\pi),\qquad
 R_X=\frac1{2\pi}\int_X (H^2-W)\,dA .
\]
The latter integrand is nonnegative since \(H=\sqrt W\cosh d(o,x)\).
The [two half-side fluxes](compact_angular_sectors.md#what-the-two-sectors-at-one-vertex-measure)
for the field \(H\nabla H\) at \(p\) sum to
\[
 L_p=\begin{cases}
       D_p-W & k_p=0,\\
       c_p s_p/k_p & k_p>0,
     \end{cases}
 \qquad
       3R_X=\sum_p L_p/(2\pi)-2WV_X .                              \tag{2}
\]
Here \(D_p\) is the actual width and \(c_p\) the corner quantity
measuring walks visiting both released nodes. The equality follows
from \(\operatorname{div}(H\nabla H)=3H^2-W\). In the notation of the
size columns \(q^2=H(p)^2-W=b_p+c_p\).
In particular \(0\le L_p\le s_p q^2\). For the upper bound let
\(x_1,x_2\) be the products of \(z\) with the unit inward side rays
at \(p\). Resolving the tangential projection of \(z\) in their plane
and using the two side derivatives gives
\[
 q^2=\frac{x_1^2+x_2^2-2k_px_1x_2}{1-k_p^2},\qquad
 L_p=\frac{2x_1x_2-k_p(x_1^2+x_2^2)}{s_p}.
\]
Subtracting gives \(s_p q^2-L_p=(1+k_p)(x_1-x_2)^2/s_p\).

## Integrating the sector from a vertex

The following calculation holds for any contained sector of full
angle \(\theta\) and positive radius with hyperbolic cosine \(C\).
Write \(H_p=H(p)\). A point is \(x=p w+v\sqrt{w^2-1}\) where
\(v\) is an inward unit direction on the arc and \(1\le w\le C\).
The area element is \(dw\,d\phi\) since \(w=\cosh d(p,x)\).
Write \(a=z\cdot v\). Its angular mean \(\bar a\) is at most
\(L q\), where \(L=2\sin(\theta/2)/\theta\) is the norm of the
mean direction. This uses only Cauchy's inequality and the projection
length \(q\). No direction of closest approach needs to belong to
the angle.

Set
\[
 A=C-1,\qquad B=(C-1)^2(C+2)/3,\qquad D=(C^2-1)^{3/2}/3 .
\]
These integrate \(1,w^2-1,w\sqrt{w^2-1}\), respectively, in \(dw\).
Expanding \(H(x)=H_p w-a\sqrt{w^2-1}\), then using
\(\overline{a^2}\ge\bar a^2\), gives
\[
 \begin{split}
 \frac1\theta\int_{\rm sector}(H^2-W)\,dA
 &=Aq^2+B H_p^2-2D H_p\bar a+B\overline{a^2}\\
 &\ge B H_p^2-2D L H_p q+(A+B L^2)q^2.                         \tag{3}
 \end{split}
\]
Indeed \(D>B>0\), so \(Bx^2-2D H_p x\) decreases for \(x\le H_p\)
and \(\bar a\le Lq\le H_p\). One may also replace \(L\) by any
upper bound at most one and \(D\) by an upper bound in (3).

### A bound independent of both endpoint heights

Complete the square in \(H_p\) in (3). The remaining coefficient
of \(q^2\) is
\[
 A+(B-D^2/B)L^2
   =\frac{C-1}{3(C+2)}[1+(3C+5)(1-L^2)] .
\]
For \(0\le\theta\le\pi/2\) one has \(1-L^2\ge s^2/12\).
In fact the alternating cosine expansion gives
\(1-L^2\ge\theta^2/12-\theta^4/360\), while
\(\sin^2\theta\le\theta^2-\theta^4/3+2\theta^6/45
\le\theta^2-\theta^4/30\). Both remainders follow by the decreasing
alternating tails. Using \(C=1/s\) and \(sq^2\ge L_p\) now yields
\[
             3\int_{\rm sector}(H^2-W)\,dA\ge\alpha(k)L_p .
\]
At a right angle this remains true with zero on the right.
Sum over the disjoint sectors and use (2) to prove (1).

For a pooled class use the lower cosine endpoint \(l\) for the
discount. Indeed \(\alpha\) increases with \(k\) from zero to one.
To check this, differentiate its logarithm in \(0<s<1\), writing
\(\theta=\arcsin s\). The derivative for \(\theta/s\) is at most
\(s/(1-s^2)\) in logarithmic units, since \(\theta\ge s\).
Adding the derivative for \((1-s)/(1+2s)\) gives at most
\[
 \frac{2s^2-2s-3}{(1-s^2)(1+2s)}\le -1 .
\]
The remaining logarithmic derivative
\((3+10s)/(12+3s+5s^2)\) is strictly less than one.
The endpoint values follow by limits. Thus the price applies even
when the cosine has supremum one.

### Bounds retaining the heights

For a class with \(0<l\le k\le h<1\) take the smaller sector
\(C=1/\sqrt{1-l^2}\), rounded down. In (3) use a lower bound
\(\theta_-\) for \(\arccos h\) and
\(L_+=\min(1,\sqrt{2(1-l)}/\theta_-)\) with upward rounding.
For the normalized sector integral, take \(\theta_-/(2\pi)\)
times either of the following lower bounds for (3), with \(L,D\)
replaced by their upper bounds.
\[
 \begin{aligned}
 &\left(B-\frac{D^2 L^2}{A+B L^2}\right)H_p^2,\\
 &(B-DLt)H_p^2+(A+B L^2-DL/t)q^2,\qquad t>0 .
 \end{aligned}                                                     \tag{4}
\]
The first completes the square in \(q\). The second uses
\(2H_pq\le tH_p^2+q^2/t\). The first price is strictly positive
by strict Cauchy for \(w,\sqrt{w^2-1}\) on the integration interval
and is checked after rounding. The angular lower multiplier remains
valid for signed supports because the actual integral is nonnegative.

## A second packing including triangles

At \(p\) suppose both released nodes belong to a single original
component \(U\) of type \(H_4,F_4,E_8\). Use the radii of the
[normal sector comparison](compact_angular_normal_tubes.md#uniform-distance-from-other-walls)
with \(C=\varphi=(1+\sqrt5)/2\) for the two rank-four types and
\(C=\sqrt2\) for \(E_8\). Both release directions are the inward
unit duals in \(U\). Every arc direction between them is perpendicular
to the retaining walls and points inside the two released walls.
For an outside wall \(h\) orthogonal to \(U\), moving along these
directions preserves its inequality. Otherwise the cited contact
bound gives \(b=u^\top C_U u\ge C^2\), where \(u_i=-h\cdot n_i\)
and \(C_U\) is the inverse Gram on \(U\). Thus \(-p\cdot h\ge
\sqrt{b-1}\) and \(v\cdot h\le\sqrt b\) for every arc direction.
The whole sector satisfies this wall inequality. The proof of the
contact bound uses the original walls, including the tests excluding
positive null vectors in the \(F_4\) and \(E_8\) cases.

Here all such sectors in a single polygon are disjoint in their
interiors. For intersecting wall sets \(U,V\) this is the
[separation lemma](compact_angular_normal_tubes.md#why-the-sectors-do-not-intersect).
Equal sets determine the same vertex, since \(S\cup U\) is the
whole incident set at that vertex.

For disjoint \(U,V\), the only possible contacts between them are
between the two released nodes on each side. Indeed each retained
node of one belongs to the vertex containing the other and lies
outside that component. The remaining walls in \(S-(U\cup V)\)
are orthogonal to both. The list \(S\cup U\cup V\) has \(n+2\)
members and hence singular Gram. The remaining block is positive
definite, so the block on \(U\cup V\) is singular. Write the
cross block as \(-B_0\). Schur complementation gives
\(\det(1-C_U B_0 C_V B_0^\top)=0\). In particular \(B_0\ne0\).
Rank one would force \(\operatorname{tr}(C_U B_0 C_V B_0^\top)=1\).
In fact its entries in the trace expansion are nonnegative and one
contact of magnitude at least \(1/2\) contributes at least
\(4\cdot4/4=4\) by the inverse diagonals. Thus \(B_0\) has rank
two and both released nodes on each side make contact.

At the vertex on \(U\), each of the two contacted walls in \(V\)
has height at least \(\sinh R_U\), where \(R_U=\operatorname{arcosh}C\).
The squared hyperbolic sine of the distance to the other vertex
is at least the quadratic form on these heights with inverse
\(C_V\), by projection to the supporting plane of \(V\).
For two rank-four sets the required lower bound is
\(4\varphi(1+\varphi)\). If one is \(H_4\), choose it as \(V\)
and use its minimum diagonal \(4(1+\varphi)\). For two \(F_4\)'s
an interior contact gives \(12\varphi\). If both contacts are at
the terminals use \((8+4\sqrt2)\varphi\) from the two diagonals
and their mutual entry. For one \(E_8\) and one rank-four set,
choose \(V=E_8\). One of the two diagonals is at least eight, so
the lower bound is \(8\varphi>(\sqrt{2\varphi}+\varphi)^2\).
Two disjoint \(E_8\)'s are impossible since each uses six retaining
nodes and \(|S|\le8\). This proves separation in every case.

## The rows and the example control

Use the [size keys](compact_angular_sizes.md) and the same angle and
width enclosures as in the [polygon flux calculation](compact_angular_polygon_flux.md).
The corner contribution to \(WV_X\) is \(W(\beta-\tau)\), with
\(\beta\) its exterior fraction and \(\tau\) its measured turn.
Take the upper endpoint for \(WV_X\) and the lower endpoint when
subtracting it. For \(L_p/(2\pi)\) take the upper reciprocal and
the upper ratio \(\sqrt{1-l^2}/l\) on the positive cosine classes.
At right angles retain the whole nonnegative width difference.
For any direct bond, including a pooled rank-two component, Schur
complementation bounds its cosine below by the original contact.
The pooled component on its own uses \(l\le\cos(\pi/5)\) and \(h=1\).
No upper cutoff is used.

For quadrilaterals and longer polygons separately sum at fixed
number of retaining components. An area comparison alone would leave
the coefficient \(1/2-\theta/(2\pi\sin\theta)\ge1/4\) at each
corner against one turn per polygon, so it is omitted. The discount
row uses (1). For each bound in (4) replace the discount at keys
with \(0<l\le h<1\) by three times that normalized bound, using
\(H_p^2=W+b_p+c_p\) and \(q^2=b_p+c_p\). Keep the discount at
the other keys. This treats all unbounded dihedral labels.

For the exceptional packing sum over all polygon sizes at fixed
retaining component count. At each occurrence \(U\) in a vertex
of component count \(c\), take every unordered pair \(i,j\) once.
Its polygon has \(c-1\) components outside \(U\) plus the components
of \(U-\{i,j\}\). Both surviving singleton nodes and a surviving
dihedral count according to their actual connected components.
The heights \(H_p^2\) are measured by the copies column, and
\[
 q^2=f_U^\top(C_U-C_{U-\{i,j\}})f_U,\qquad f_i=-z\cdot n_i ,
\]
with the principal inverse padded by zeros. This difference is
entrywise nonnegative by the walk expansion. The wall columns
measure \(f_a f_b\) on unit normals, with factor two on entries
off the diagonal. Use lower matrix endpoints for a positive charge
and upper endpoints for a negative one. The sum over pairs needs
no orientation choice or division by an automorphism count. Apply
the area bound, (4) against (2), and their combination against the
flux alone, eliminating the uncertain exterior angles in the last
comparison. The two packings never charge the same budget together.

The generator uses the [larger disjoint kites](compact_angular_kites.md)
for quadrilaterals and longer polygons. It replaces the circular
discount by (4) of that calculation. Where a finite cosine interval
\([l,h]\) uses a height comparison instead, remove the entire kite
discount and add only the extra integral outside the circle. In units
of three times the normalized integral the extra coefficient on
\(b_p+c_p\) is bounded below by
\(\arccos(h)\sqrt{1-h^2}\,l^2/(160\pi(1+l)^2)\).
The exceptional packing remains separate.

All lower prices on nonnegative columns round down to multiples of
\(10^{-10}\). The same overall scaling and divisor
\(\sum_p H_p^2\) apply on both sides throughout. No term requires a
positive lower bound on the normalized ordinary mass. In particular
the first price of (4) on the exceptional classes charges the vertex
mass itself.

The proposed control reconstructs the projected side Gram of every
polygon in the stored eight-dimensional chamber. In each packing it
checks the distance from every sector center to each nonincident
supporting line and the distance between every pair of centers.
For \(a,b\) the two squared hyperbolic sines of the radii, it checks
\(\cosh^2 d-(1+a)(1+b)-ab\ge 2\sqrt{ab(1+a)(1+b)}\) by a sign
test and squaring in the exact field. The
[common control](compact_angular_flux_balance.md#a-direct-control-for-the-radial-moments)
then evaluates each generated row with adverse turn and width
endpoints at one common incenter. These checks are local to the
example and do not establish a dimension exclusion.
