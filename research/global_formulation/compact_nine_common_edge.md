# One test at every surviving compact nine-dimensional maximum

The [dimension-ten certificate](compact_ten_height_review.md) needed
the inequality \(E\ge1\) across each entire remaining rank class.
This note asks what can be obtained in nine without subdividing a
single disjoint parameter. The input is the
[reduction to two types](compact_nine_remaining_results.md).
The argument applies to the same selected diameter pair throughout.
It is conditional on that input and awaits independent review.

## A common edge in every case

There are two vertices \(z_0,z_1\) with a shared spherical system
\(S\) of rank eight. Each of the two end walls is perpendicular to
the entire system. Use one-based numbering in the classical diagrams.

| Original maximum | System \(S\) | Two end walls | Directions used in the test |
|---|---|---|---|
| \(D_9\), order four | \(W_2,n_3,\ldots,n_9\) of type \(D_8\) | \(n_1,W_1\) | All except the first two |
| \(D_9\), pure disjoint second | \(W_2\) and the \(D_7\) on \(n_3,\ldots,n_9\) | \(n_1,W_1\) | The entire \(D_7\) |
| \(E_8+A_1\) | \(E_8\) | The two singleton end walls | The entire \(E_8\) |

In both classical cases [the first two openings](compact_d9_opening_rows.md)
and [their orthogonality](compact_d9_pure_slices.md) give the displayed
perpendicularities. Each nine-set is positive definite. Projecting
a strict interior point off one such set adds a nonnegative
combination of its normals. The projection is timelike and all
unselected wall inequalities remain strict by acuteness. Normalization
gives an actual vertex. The two vertices are distinct since the end
walls are disjoint. They are the ends of the edge retaining \(S\).
The old \(n_2\) already closes the omitted directions at both ends.
This is the [short-edge computation](compact_d9_four_d8.md) at order
four. In the pure case inserting \(n_2\) for \(W_2\) gives the original
vertex or the neighbour on the first edge. Both sets are spherical.
For the exceptional system the retained \(E_8\) has minimum inverse
diagonal four, so any positive contact with the new singleton would
cost at least one in the last pivot. This proves perpendicularity at
both ends of the [actual singleton edge](compact_e8_two_end.md).

Let \(K\) be the length of this edge, \(c=\cosh K\),
\(h=\cosh(K/2), a=\sinh(K/2)\). Write \(z_j=hM\pm aU\),
where \(M\) is the unit midpoint, \(U\) the unit tangent. For the
original functional \(F=-rq\cdot{}\), put
\[
 H=F(M),\qquad b=F(U),\qquad m=\sqrt{H^2-b^2}.
\]
If \(x\) is the projection of \(rq\) onto the span of \(S\), then
\(\|x\|^2=m^2-r^2<m^2\). Here \(0<m\le H\le1\). Only the last
row of the table requires an end of this edge to be the original
maximum.

## A single inequality before taking cases

Let \(d_i\) be the unit inward duals to \(S\) and \(X_i=x\cdot d_i\).
The same tangent applies at both ends. For each direction define
\(P_i,L_i\) from the two actual closers.

* For different closers set \(P_i=1,\ L_i=a\).
* For a common closer let \(t_0,t_1\) be the two edge length
  tangents in the hyperbolic convention. Set
  \(P_i=(t_0+t_1)/2\) and
  \(L_i=(\sqrt{1-t_0^2}+\sqrt{1-t_1^2})/2\).

Then \(P_i X_i+L_i\ge hm\). For a common wall this follows by
averaging the two endpoint comparisons and using \(H\ge m\).
For different walls the [chord construction](compact_d9_four_chord.md)
gives \(X_i\ge hH-a\sqrt{1+b^2}\). Since
\[
 h(H-m)=\frac{hb^2}{H+m}
      \ge \frac{ab^2}{\sqrt{1+b^2}+1},
\]
the assertion follows. All steps use the same \(F\).

Consequently every nonnegative weight vector \(\lambda\) with sum one
must satisfy
\[
 \boxed{\displaystyle
 hm\le\sum_i\lambda_i L_i+
       \sqrt{m^2-r^2}\left\|\sum_i\lambda_i P_i d_i\right\|.}
\]
This keeps the common-wall alternative as actual geometric data.
It can be used in all three rows of the table. No assumption of
independence or of a second maximum at the other end is involved.

## How far the comparison can go on its own

Suppose every direction in the last column has different closers.
Put \(\rho=\min_{\lambda}\|\sum_i\lambda_i d_i\|\) over the simplex
on those directions. Then
\[
                         m(h-\rho)<a.                         \tag{1}
\]
Conversely, if (1) holds, there exists a vector of norm strictly
below \(m\) satisfying all the simplified rows \(X_i\ge hm-a\).
Indeed the closest convex combination \(v\) satisfies
\(v\cdot d_i\ge\|v\|^2=\rho^2>0\) by the first variation along
each segment to \(d_i\). Scale \(v/\rho\) to length strictly
between \(\max(0,(hm-a)/\rho)\) and \(m\).
One may perturb slightly toward the sum of all eight duals to
make every old-wall inequality strict. This is an exact test of
the simplified rows with a strict norm budget. No existence of a
polytope or compatibility with the other geometric rows follows.

In particular for \(\tanh K>(1-\rho^4)/(1+\rho^4)\) these rows
alone permit every \(0<m\le1\), since \(h-a=e^{-K/2}<\rho\).
At the exceptional maximum \(F(z_0)=1\) and \(m^2=1-F(n)^2\)
where \(n\) is the initial singleton. The other end wall has
nonnegative height, so \(F(n)\le\tanh K\) and \(m\ge1/c\).
Thus \(h-ac\ge\rho\) forces at least one shared closer in \(E_8\).
The left side decreases with \(K\), by differentiation.

The [arithmetic checker](../../scripts/check_compact_nine_common_edge.py)
uses the inverse unit Gram \(C\) to recover all products
\(d_i\cdot d_j=C_{ij}/\sqrt{C_{ii}C_{jj}}\). For any proposed
convex combination \(v\), direct Cauchy bounds give the enclosure
\[
           \frac{\min_i d_i\cdot v}{\|v\|}\le\rho\le\|v\|.
\]
Only rational arithmetic and outward square-root bounds enter this
verification. It tests the full continuous simplex for the three
systems, without sampling opening lengths or assuming a wall catalogue.
