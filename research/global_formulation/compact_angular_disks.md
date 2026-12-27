# Disjoint disks at corners

Use one point in the interior of the compact Coxeter chamber.
In every polygon with at least four sides put a disk at each corner
\(p\), of radius
\[
                  D_p=\operatorname{artanh} k_p,
        \qquad k_p=\cos(\text{interior angle at }p).
\]
Use the actual plane angle, including the effect of any retaining
walls. We first prove that the open disks are pairwise disjoint
even in the full hyperbolic plane of the polygon.

## Two distances

For adjacent vertices \(p,q\), the other sides at these vertices
are disjoint. Indeed the projected outward normals of all the
polygon sides have pairwise nonpositive inner products. This
follows by eliminating the retaining walls by their positive
definite Gram with nonnegative inverse. Two meeting supporting
lines would give a point of the polygon by projecting an interior
point off both normals. Parallel lines would give a feasible
ideal point by adding their unit outward normals. Consequently
the inner product of the two side normals is less than \(-1\).
For \(L=d(p,q)\) this says
\[
      \sqrt{(1-k_p^2)(1-k_q^2)}\cosh L>1+k_pk_q .
\]
In particular \(L>D_p+D_q\).

For nonadjacent \(p,q\), cut off at \(p\) the triangle with
vertices \(p\) and its two neighbors. In Klein coordinates
centred at \(p\), let the two adjacent vertices be \(t_1U_1,t_2U_2\),
where the \(U_i\) are unit inward edge directions and the \(t_i\)
are the hyperbolic tangents of their lengths. The two neighbors
are on different opposite sides. The [two-edge comparison](compact_angular_turn.md)
gives \(t_1t_2\ge k_p=U_1\cdot U_2\).
Every point on the chord between the neighbors has norm at least
\(k_p\). In fact every entry of the Gram of \(t_1U_1,t_2U_2\)
is at least \(k_p^2\), so the same bound holds for the squared
norm of every convex combination. The segment to \(q\) therefore
travels at least \(D_p\) before leaving this triangle. The analogous
triangle at \(q\) has disjoint interior, since the polygon is convex
and \(q\) is nonadjacent to \(p\). The two triangles may share the
chord. Thus \(d(p,q)\ge D_p+D_q\) for these pairs as well.

## A row without new variables

Project the interior point onto the polygon, and write \(r_p\)
for its distance there from \(p\). As in the [size model](compact_angular_sizes.md)
write \(m=H_p^2\) and \(z=Z_F^2>0\), so that
\(m=z\cosh^2 r_p\) and \(m-z=b+c\). Divide all four observations
by the same normalizing mass. Let \(l_p\le k_p\) be any nonnegative
lower estimate from the corner class. At most one \(p\) has
\(\tanh r_p<l_p\). Therefore
\[
     \sum_{p:l_p>0}\left[z-\frac{1-l_p^2}{l_p^2}(b+c)\right]_+
                        \le z.
\]
Each positive part may be discarded, or its argument used without
taking the positive part. The sum of polygon weights at a fixed
number of retaining components is one fourth of the corner sum on
quadrilaterals and at most one fifth on longer polygons. This gives
linear rows using only existing variables.

## Charging an exceptional corner to every other one

Set \(t=r_p-\operatorname{artanh} l_p\) and
\(\phi(t)=\operatorname{sgn}(t)(1-\exp(-2|t|))\).
For distinct vertices \(t_p+t_q\ge0\) by the triangle inequality.
Thus every negative value of \(\phi\) is compensated by **each**
other vertex, using oddness and monotonicity. Write
\(S_p=z\phi(t_p)\) and \(N_p=[-S_p]_+\).
For a polygon with \(a\) sides,
\[
       \sum_p S_p\ \ge\ (a-2)\sum_p N_p,\qquad
       \sum_{l_p>0}\frac{1+l_p}{2l_p}N_p\le z .
\]
The second inequality uses the value at \(r=0\) and disjointness.
A zero lower estimate has \(N_p=0\).

In terms of \(u=\tanh r\), the function \(\phi\) equals
\[
 \begin{cases}
     2(u-l)/((1-u)(1+l)),&u\le l,\\
     2(u-l)/((1+u)(1-l)),&u\ge l .
 \end{cases}
\]
It is concave as a function of \(x=\sinh^2 r\).
Indeed its derivative with respect to \(r\) is positive and continuous.
The logarithmic derivative of that derivative is \(2\) or \(-2\)
away from the join, whereas the corresponding quantity for \(x\)
is \(2\coth(2r)>2\). Thus \(d\phi/dx\) decreases. The endpoint
\(x=0\) follows by continuity.

Support the graph at rational \(u\) between zero and one.
Using \(dx/du=2u/(1-u^2)^2\), both tangent coefficients are
rational. Multiply by \(z\), replacing \(xz\) by \(b+c\).
The LP stores \(z+S_p\) and \(N_p\) summed by class.
It can increase \(S_p\) to the least of the tangent bounds
and \(z\), then take the positive part of its negative after
summation. This only relaxes the two inequalities. The checks
also keep the first linear rows for sets of corner classes.

All rows apply before combining incidences. They use every
nontriangular polygon, all label values and one common centre.
Triangles keep their [simplex measurements](compact_angular_groups.md).
The [checker](../../scripts/check_compact_angular_disks.py) uses
the unnormalized rays of the compact example in dimension eight
to test the pair distances and the new inequalities.

## Larger disks for nonadjacent vertices

For any two vertices \(p,q\) in the hyperbolic plane and unit
spacelike vectors \(A\perp p,B\perp q\),
\[
                           |A\cdot B|\le\cosh d(p,q).
\]
Indeed in orthonormal frames along the geodesic and perpendicular
to it, parallel transport gives the mixed matrix
\(\operatorname{diag}(\cosh d,1)\).

At \(p\) take a positive combination of the two unit outward
side normals and normalize it. Use the analogous construction
at a nonadjacent \(q\). If the polygon has four sides, take
the two coefficients at each vertex equal to one. Two of
the four cross products are less than \(-1\), and the rest
are nonpositive. Hence \(\cosh d(p,q)\ge\sqrt{M_p M_q}\),
where \(M_p=1/(1-k_p)\).

If there are at least five sides, at most one of the four
cross products can come from two sides that meet. Give these
two sides coefficient one. Use coefficients \(a\ge1,b\ge1\)
on the remaining sides at \(p,q\). If there is no such pair,
either order of assignment works. The negative product before
normalizing is at least \(ab+a+b\). Since
\[
         (ab+a+b)^2-(a^2+2a)(b^2+2b)=(a-b)^2,
\]
the same estimate holds with
\[
              M_p=\frac{a^2+2a}{1+a^2-2ak_p}
\]
and the analogous \(M_q\). Thus each corner can choose \(a\)
**independently** to increase its radius. Replacing \(k_p\)
by \(l_p\) is safe in both cases.

Concavity of \(s\mapsto\operatorname{arcosh}(\exp s)\)
gives \(d(p,q)\ge(\operatorname{arcosh}M_p+
\operatorname{arcosh}M_q)/2\).
We use the same signed rows with the new lower estimate of
the radius tangent \(\sqrt{(M_p-1)/(M_p+1)}\).
Now at most two corners can have negative signed value, and
if two do they must be adjacent. Each negative value has
\(a_0-3\) nonneighbors for a polygon of size \(a_0\).
If there are two negative values with magnitudes \(u,v\),
their nonneighbor sets have \(a_0-4\) vertices in common.
Their combined positive compensation is at least
\(u+v+(a_0-4)\max(u,v)\). With just one negative value it
is at least \((a_0-3)u\). Thus in all cases
\[
    \sum_p S_p\ge \tfrac12(a_0-4)\sum_p N_p,\qquad
    \sum_{l'_p>0}\frac{1+l'_p}{2l'_p}N_p\le 2z
\]
for the new estimates \(l'_p\). The same multiplicity two
applies to the row without new variables. The code takes
the larger of the first radius and the rationally rounded
second estimate. This is valid since the exact second radius
dominates the first by taking equal coefficients and using
\(1/(1-k)\ge (1+k^2)/(1-k^2)\).

## A radial sum from all pairs

There is a complementary linear row with no extra columns.
For a polygon with \(a\) vertices \(p\) write \(m_p=H_p^2\).
Pair the sum of the unit vertex vectors with the projected centre.
The Lorentz norm inequality and then Cauchy's inequality give
\[
      a\sum_p m_p\ \ge\ \left(\sum_p H_p\right)^2
           \ \ge\ z\sum_{p,q}\cosh d(p,q).
\]
Put \(j=\min(5,a)\), \(A_p=(1-l_p^2)^{-1/2}-1\),
and take for \(M_p\) the largest value at the grid weights with
\(l_p\) in place of \(k_p\). Write \(M_0\) for its value at
zero and \(B_p=\sqrt{M_0M_p}-(M_0+1)/2\).
For adjacent vertices \(\cosh d-1\ge A_p+A_q\) by the first
distance comparison. For nonneighbors the bound is \(B_p+B_q\),
by \((\sqrt{M_p}-\sqrt{M_0})(\sqrt{M_q}-\sqrt{M_0})\ge0\).
Each vertex has two neighbors and \(a-3\) nonneighbors.
It follows that
\[
   \sum_p (m_p-z)\ge
      z\sum_p \left(\frac4j A_p+\frac{2(j-3)}j B_p\right).
\]
For \(a\ge5\) replacing \(a\) by \(j\) in the coefficients is
safe because \(B_p\ge A_p\). Indeed \(M_p\ge1/(1-l_p)\),
\(M_0\ge1\), and
\(\sqrt{M_0M_p}-(M_0+1)/2\ge\sqrt{M_p}-1\)
by \(M_p\ge M_0\).
