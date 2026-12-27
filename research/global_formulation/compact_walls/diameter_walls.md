# Diameter and heights in the ray LP

These comparisons are for the [same linear program](linear_program.md).
They are necessary conditions on the original walls. No assumption on
the number of walls is made. The source arguments and their translation
to interval arithmetic still require independent review.

## A diameter bound from a visible distance

Let \(C_\Delta\) be the hyperbolic cosine of the diameter. First
establish a bound \(h\) on the normalized height of every wall at
**every** strict interior centre, using the
[marked facet calculation](marked_ridges.md). For any point \(u\)
of the closed chamber and any unit outward wall normal \(w\),
\[
               -u\cdot w\le h C_\Delta .
\]
Indeed approximate \(u\) by strict centres and use the maximum
distance at each centre, which is at most the diameter. This is
a distance estimate on the chamber. It compares no normalized
components belonging to different centres.

For two walls \(a,b\) meeting with label at least four, let
\(c=-a\cdot b,\ r=-u\cdot a,\ t=-u\cdot b\). We also have
\[
 r^2+2crt+t^2\le (1-c^2)(1-B_{n-2})C_\Delta^2 .
\]
The orthogonal projection of \(u\) off the two normals, normalized
to a unit point, belongs to the ridge by inverse positivity and
acuteness. Its unnormalized negative square is
\(1+(r^2+2crt+t^2)/(1-c^2)\). On the compact Coxeter ridge take
a farthest point from this normalization and use the proved radius
bound. Its hyperbolic cosine from \(u\) cannot exceed \(C_\Delta\).
Dropping the positive constant one gives the stated inequality.

Now choose the **one** strict centre for the near-diameter lift.
In addition to the [prior estimate](projections.md#choosing-one-centre-near-a-diameter-endpoint)
require that its maximum distance \(R\) satisfy
\(\cosh R>C_\Delta/(1+10^{-4})\). Both strict inequalities hold
near the same endpoint by continuity. In particular any verified
\(C_\Delta\ge A/B>0\) gives
\[
    1-E=\operatorname{sech}^2 R
          < ((1+10^{-4}) B/A)^2.
\]
This simultaneous consequence has no dependence on the choice of
a disjunction or on the number of estimates used.

At the original vertex use the known exterior wall distances and
their multiple bonds with incident walls. For an assigned closer
\(w\) of an edge in direction \(i\), let \(s\) be its scaled time,
\(a\) the scaled slope along the corresponding unit dual and
\(\sigma=a^2-s^2>0\) the last pivot in this scale. The other
endpoint is \((a p-sU_i)/\sqrt{\sigma}\). It has distance cosine
\(a/\sqrt{\sigma}\) from \(p\), height \(s/(\ell_i\sqrt{\sigma})\)
on the released normal, and scaled height
\((a s_j-s A_i^j)/\sqrt{\sigma}\) on another known wall \(j\).
Only positive lower bounds on these numerators are used. These
endpoints are actual edge endpoints by the definition of an
assignment. For a vertex constructed by a positive definite Gram
test, use the [projection argument](known_frontier.md) and the
exterior heights at that vertex. Every lower bound on \(E\)
obtained here only changes a right side in the existing secant
comparisons. At the end of the comparison retain the original
ambient prior for other branches. None of these new lower bounds
is used for a lower-dimensional projection.

## The height of the first wall

Use the [Gale coordinates](gale_prices.md) for a wall which closes
none of the old edges at a vertex \(q\). Write \(H=F(q)\) and
\(X_i=F(U_i)\) in this frame. For the unit wall
\(w=s(q-\sum_i u_i U_i)\), put \(\rho=1/s\). Then
\[
                 0\le H-X^\top u\le h\rho,\qquad
                 \rho^2=Q-1\le t^\top u-1 .
\]
Here \(t_i\) bounds each actual edge tangent from above. With
interval enclosures \(L_i\le X_i\le V_i\), \(H_-\le H\le H_+\),
one may impose
\[
     L^\top u\le H_+,\qquad
     -(2kV+ht)^\top u\le h(k^2-1)-2kH_-
                      \quad(k>0).
\]
The latter follows by \(2k\rho\le k^2+\rho^2\) and \(u_i\ge0\).
Use these rows only when the heights and the direction refer to
the same frame. The slope price still has to account for every
actual edge closer separately.

The eight-dimensional control measures its own wall cap and
distances. To check the diameter arithmetic let \(D_p\) be the
maximum cosine of distance from \(p\) to any of the 41 vertices.
Use the measured largest vertex-to-wall height divided by a lower
bound on \(D_p\), and use a ridge coefficient of one. For the
initial multiple bonds, projection of \(p\) onto their intersection
has distance at most the maximum from \(p\). On the edge releasing
one member of an incident pair the original vertex belongs to that
ridge. Thus the distance from this endpoint to the ridge is at most
the edge length. All initial comparisons hold with \(D_p\) in
place of \(C_\Delta\), and so do the subsequent individual wall
comparisons. For the Gale test, measure \(F\) itself on every old
and exterior unit normal and transform the unit dual heights at
each tested vertex. Neither test assumes the dimension-nine height
bound in dimension eight.
