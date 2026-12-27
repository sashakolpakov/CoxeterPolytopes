# A strip between the two sides next to an edge

Let \(P\) be a compact convex hyperbolic polygon with at least five
sides. Assume that distinct outward unit side normals have nonpositive
Lorentz products. Use the hyperboloid of square \(-1\). The argument
also applies to any such two-face of a compact hyperbolic Coxeter
chamber. It uses neither Coxeter angles in the polygon nor a bound
on the lengths of its sides.

For an edge \(pq\) of length \(L\), let \(v,w\) be the unit tangents
at \(p,q\) directed into the other incident sides. Let \(k,l\) be the
cosines of the two interior angles and \(s,t\) their positive sines,
in this order. Put
\[
 c=\cosh L,\qquad S=\sinh L,\qquad
 R=p+v,\qquad T=q+w,
\]
\[
 D=-R\cdot T
   =c(1+kl)-S(k+l)-st
   =st\big[\cosh(L-\operatorname{artanh} k
                       -\operatorname{artanh} l)-1\big].
\]
The two ideal endpoints \(R,T\) span a geodesic which meets \(P\).
In fact the proof gives two distinct points of the intersection.

Take a future timelike vector \(z\), use \(F(y)=-z\cdot y\), and let
\(H_*\) be any upper bound for \(F\) at the vertices of \(P\). Write
\[
 H_p=F(p),\quad H_q=F(q),\quad X=-F(v),\quad Y=-F(w).
\]
The resulting estimate, independent of the remaining sides, is
\[
 \boxed{\quad 2(H_p-X)(H_q-Y)\ \le\ D H_*^2 .\quad}               \tag{1}
\]
Both factors on the left are strictly positive, since \(R,T\)
are future null vectors. At a vertex \(p\) of maximum height on
the chamber we may take \(H_*=H_p\). No claim of maximality at \(q\)
is required.

## The plane and its side normals

For a face of the chamber first project the side walls off the
spherical set of retaining walls and normalize in the Lorentz span
of the face. Each projected normal is a positive multiple of the
original normal plus nonnegative multiples of the retaining normals,
by inverse positivity. Hence distinct side normals still have
nonpositive products. Every point of the polygon obtained from these
side inequalities and the retaining equations satisfies all original
walls, since the facets of the face cut it out in its span.

Nonconsecutive sides have normal product strictly less than \(-1\).
Indeed for a positive definite pair Gram, projection of an interior
point off the two normals adds a nonnegative combination of them,
preserving the other inequalities. Normalization then gives a common
point. In case of product \(-1\) the sum of the two normals is a
nonzero future null vector satisfying all side inequalities. This
contradicts compactness. The same argument explains the strict gap
in the [two-end strip comparison](compact_angular_strips.md).

In the tangent frames along \(pq\) put
\[
 e=(q-cp)/S,\qquad e'=(p-cq)/S.
\]
They point from each endpoint to the other. Let \(u\) be the unit
vector perpendicular to \(p,q\) pointing inside the polygon. Then
\[
 v=k e+s u,\qquad w=l e'+t u.
\]
The two side normals along \(v,w\) are \(-s e+k u\) and
\(-t e'+l u\), respectively. Their product is \(-cst+kl\).
They are nonconsecutive, giving
\[
 L>\operatorname{artanh} k+\operatorname{artanh} l,\qquad
 K=\frac{ck+sl/t}{S}<1,\qquad J=\frac{cl+tk/s}{S}<1.             \tag{2}
\]
For instance \((S-ck)/s=\sinh(L-\operatorname{artanh}k)>l/t\).
In particular \(D>0\). The expression for \(D\) follows from
\(e\cdot e'=-c,\ e\cdot q=p\cdot e'=S\).

## A segment known to lie in the polygon

Let \(a,b\) be the hyperbolic tangents of the lengths of the sides
starting along \(v,w\). Thus \(0<a,b<1\). Write \(n\) for the normal
of the next side terminating the edge along \(v\), and \(m\) for
the analogous normal along \(w\). These are distinct because \(P\)
has at least five sides. In a pentagon these two sides meet each
other, which causes no change to the argument.

For either such normal \(d\) write \(A_d=-p\cdot d\) and
\(B_d=-q\cdot d\), both positive. The endpoint along \(v\) is
proportional to \(p+av\). Consequently
\[
 v\cdot n=A_n/a,\qquad w\cdot m=B_m/b .
\]
Every side normal \(d\ne n\) satisfies \(v\cdot d\le a A_d\).
Indeed the projection of \(n\) to the span of \(p,v\) is a
positive multiple of \(ap+v\), by the endpoint identity. It is
obtained by adding a nonnegative multiple of the side normal
\(-s e+k u\) to \(n\). Its product with \(d\) is nonpositive,
including zero if \(d\) is that side normal. This proves the
inequality, allowing \(A_d=0\) for sides through \(p\). At the
other end obtain \(w\cdot d\le b B_d\) for every \(d\ne m\).
Thus all normals except \(n,m\) are nonpositive on both \(R,T\).

Use \(v\cdot n=A_n/a\) and \(w\cdot n\le b B_n\) to eliminate
\(u\cdot n\) in the two frame formulas. This gives
\[
 t(1/a-K) A_n\le s(b-J)B_n .
\]
Swapping the two ends gives \(s(1/b-J)B_m\le t(a-K)A_m\).
In particular \(b>J\) and \(a>K\). Define
\[
 \theta_-=\frac{s(1-a)(b-J)}{t(1-b)(1-aK)},\qquad
 \theta_+=\frac{s(1-a)(1-bJ)}{t(1-b)(a-K)}.                    \tag{3}
\]
Here \(0<\theta_-<\theta_+\) because \(b-J<1-bJ\) and
\(a-K<1-aK\).

For each \(\theta\in[\theta_-,\theta_+]\) we claim that
\(R+\theta T\) satisfies every side inequality. For \(n\) use
\[
 n\cdot(R+\theta T)\le
       (1-a)A_n/a-\theta(1-b)B_n\le0 ,
\]
where the last step uses the bound on \(A_n/B_n\) and
\(\theta\ge\theta_-\). For \(m\) use
\[
 m\cdot(R+\theta T)\le
       -(1-a)A_m+\theta(1-b)B_m/b\le0
\]
by the bound on \(B_m/A_m\) and \(\theta\le\theta_+\).
All other normals have already been checked. The vector is future
timelike with square \(-2\theta D\). Its unit normalization is in
the polygon as claimed.

## Height constraints on the same measurements

The positive height \(F\) attains its maximum on the polygon at a
vertex. For example, along every unit speed geodesic \(F''=F>0\),
so one can first pass to the boundary and then to a vertex.
For either endpoint of (3) we therefore have the linear comparison
at fixed geometry
\[
 \boxed{\quad H_p-X+\theta(H_q-Y)
               \ \le\ H_*\sqrt{2\theta D} .\quad}               \tag{4}
\]
The arithmetic-geometric mean gives (1). Using both bounds (4)
sharpens (1). Divide each by \(\sqrt{\theta}\), add, and apply the
arithmetic-geometric mean to the two positive height terms. The
right side of (1) can then be multiplied by
\[
              \frac{4\sqrt{\theta_-\theta_+}}
                    {(\sqrt{\theta_-}+\sqrt{\theta_+})^2}<1 .
\]

For a maximum at \(p\) normalize \(H_*=H_p=1\). Write
\(x_0=-F(e)\) and \(x_u=-F(u)\). The same two values give
\[
 H_q=c-Sx_0,\qquad X=kx_0+s x_u,\qquad
 Y=l(S-cx_0)+t x_u .
\]
In particular \(Y\) uses the **reverse** base direction at \(q\).
All incident polygons use the same original height functional.
On a fixed polygon record, (4) gives two linear inequalities in
that functional. Squaring (4) also gives homogeneous linear tests
on the common second moments when the geometric coefficients are
fixed. With varying geometry one must measure the products on the
same incidence or prove outward bounds on the coefficients before
averaging. Separate means of \(k,l,a,b,c\) do not give these
coefficients.

At an arbitrary edge, one may use the actual maximum height on
its polygon as \(H_*\). For instance a joint incidence lift can
choose one maximizing vertex per polygon, with ties broken once,
and charge its height square in every test on that polygon.
If only the aggregate polygon data are retained, average the
squared inequalities uniformly over the edges of each polygon to
charge the maximum once. Its square is at most
\[
            W+\sum_{r\ {\rm vertex\ of}\ P}(H_r^2-W),
       \qquad W=-z_P^2 ,
\]
since orthogonal projection to the polygon span gives \(H_r^2\ge W\).
This variant needs the per-polygon averaging factors or equivalent
joint observations. The all-vertex angular model cannot declare
each starting vertex a maximum.

## Two applications and the remaining alternatives

* For an isolated edge perpendicular to the incident sides at both
  ends, \(k=l=0\) and \(X=Y=x_u\). At a maximum with \(H_p=1\),
  \(H_q=h\le1\), (1) gives
  \[
    X\ge\frac{1+h-\sqrt{(1-h)^2+2(c-1)}}2 .
  \]
  The smaller root applies because \(X<\min(1,h)\). At \(c=8/7\)
  and \(h=1\) the threshold is \(1-1/\sqrt{14}\). This includes
  the pure isolated-edge situation in \(D_9+A_1\) whenever the
  transverse polygon has at least five sides.
* At the long end of \(D_{10}\), release node one along the base
  and node two transversely. The inverse Gram on those nodes has
  entries \(2,2,4\) in upper-triangle order, giving \(k=1/\sqrt2\).
  If the other endpoint extends the retained \(D_9\) by a singleton
  then \(l=0\). If it extends its long end by a simple bond then
  \(l=1/\sqrt2\). The right side of (1) for unit maximum height
  tends quadratically to zero as \(L\) decreases to the strip
  threshold in (2), corresponding to \(c=\sqrt2\) or \(c=3\),
  respectively.

A quadrilateral has \(n=m\) in the notation for the two closing
normals, so the two shadow comparisons cannot be made. A triangle
does not have the two disjoint side lines required in (2). These
sizes need separate arguments. The comparisons above do not exclude
either full vertex type, do not certify a joint LP optimum, and make
no change to the dimension bounds.
