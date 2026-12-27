# What varying the centre can detect

The [angular LP](compact_angular_model.md) admits the same compact
chamber at every interior centre. Here we choose the centre maximizing
its slack and compare all other choices with it. The estimates are
uniform in dimension and wall labels. They give a limitation of a
particular relaxation and a necessary graph inequality. Neither result
excludes a dimension.

## A centre with the largest slack

Use future unit vectors for the vertices \(p\) and centre \(z\), and
write \(N\) for the vertex count. Put
\[
 H_p=-p\cdot z,\qquad M(z)=\sum_p H_p^2,\qquad \sigma(z)=N/M(z).
\]
Minimize \(M\) on the whole hyperboloid. A minimizer exists since
even one summand tends to infinity on escape from compact sets.
Vanishing of the first derivative on \(z^\perp\) gives
\[
                    \sum_p H_p p=M(z)z .
\]
Every wall has nonpositive product with all vertices and strictly
negative product with at least one. Thus the minimizer is interior,
so the original lift applies at this centre without modification.

Write \(M=M(z)\), \(\sigma=\sigma(z)\), and use the Euclidean metric
on \(z^\perp\). In the Klein chart put
\[
 u_p=p/H_p-z,\quad \alpha_p=H_p^2/M,\qquad
 \sum_p\alpha_p u_p=0,\qquad
 \sum_p\alpha_p\|u_p\|^2=1-\sigma .
\]
Any other future unit vector is \(w=\gamma(z+v)\), with
\(v\in z^\perp,\ \gamma=(1-\|v\|^2)^{-1/2}\).
Put \(r_p=1-u_p\cdot v\) and \(B=\sum_p\alpha_p u_p u_p^\top\).
Then \(0<r_p<2\), \(H_p(w)=\gamma H_p r_p\), and
\[
 D(v)=\sum_p\alpha_p r_p^2=1+v^\top Bv,\qquad
 M(w)=\gamma^2 M D(v).
\]
This proves uniqueness and gives the exact new weights and slack
\[
 \beta_p=\alpha_p r_p^2/D(v)\le4\alpha_p,\qquad
 \sigma(w)=\sigma(1-\|v\|^2)/D(v).
\]
Only interior \(w\) is used for the angular constraints.

## A uniform comparison at small slack

The normalized tangent vector at \(p\) is \(x_p(z)=z/H_p-p\) in
the positive definite space \(p^\perp\). Its squared norm is
\(1-H_p^{-2}\). Subtract the two vectors before taking the norm.
Since \(v\perp z\),
\[
 H_p^2 r_p^2\|x_p(w)-x_p(z)\|^2
       =\|v\|^2-(u_p\cdot v)^2 .
\]
Consequently, even if the distance between the centres is unbounded,
\[
 \boxed{\displaystyle
 \sum_p\beta_p\|x_p(w)-x_p(z)\|^2
 =\frac{\sigma}{D(v)}
       \left(\|v\|^2-\frac1N\sum_p(u_p\cdot v)^2\right)\le\sigma .}
                                                               \tag{1}
\]
For a uniformly Lipschitz local observation \(F_p\) with constant \(L\),
the angular average at \(w\) therefore differs from
\[
             \frac{\sum_p \alpha_p(1-u_p\cdot v)^2 F_p(x_p(z))}
                         {1+v^\top Bv}                         \tag{2}
\]
by at most \(L\sqrt{\sigma}\). Here \(F_p\) includes the normalization
by the squared height at its own vertex. Examples include normalized
wall products, squared unit direction heights and squared projection
heights of any incident face. For the last, the normalized observation
is \(1-\|\Pi x\|^2\) for orthogonal projection onto the span of the
released directions.

The weighted turns also have a uniform estimate. Let \(a_i,a_j\)
be two unit inward rays, \(k=a_i\cdot a_j\), \(x_i=a_i\cdot x\),
\(h_i(x)=1-x_i^2\), and \(\zeta(x)=1-\|\Pi x\|^2\) for their plane.
By the [corner formula](compact_angular_overlap.md),
\[
 \Delta(x)=\pi/2+\arcsin
           \frac{k-x_i x_j}{\sqrt{h_i(x)h_j(x)}} .
\]
In the open unit ball \(h_i h_j-(k-x_i x_j)^2=(1-k^2)\zeta\).
Differentiating in the tangent space gives
\[
 \nabla\Delta=
 \frac{(k x_i-x_j)a_i/h_i+(k x_j-x_i)a_j/h_j}{\sqrt{(1-k^2)\zeta}}.
\]
Resolving the plane first along \(a_i\) gives
\((k x_i-x_j)^2=(1-k^2)(h_i-\zeta)\), and likewise for \(j\).
Thus each summand in \(\zeta\nabla\Delta\) has norm at most
\(\sqrt{\zeta(h_i-\zeta)}/h_i\le1/2\) or its counterpart.
Since \(\|\nabla\zeta\|\le2\), the weighted turn \(\zeta\Delta\)
is \((2\pi+1)\)-Lipschitz, even as \(k\) approaches one.
The continuous extension gives zero to a turn of zero weight.
This argument gives no uniform estimate for arbitrary unbounded
local prices.

## A limitation of repeated local tests

At vanishing slack, consider a relaxation using just a probability
measure on normalized local observations, with linear equalities,
inequalities and positive semidefinite tests on its moments. Suppose
extra centres repeat those tests with the weights (2), sharing all
local data. Allow an auxiliary location \(u\) of unit norm with mean
zero and covariance \(B\), without other links to the local data.
The projection of this enlarged relaxation to the old data is exactly
the old feasible set. Indeed, given any feasible measure, take its
product with the uniform distribution on the \(2n\) signed coordinate
vectors. Then \(B=I/n\), and averaging \((1-u\cdot v)^2\) over
this independent location gives \(1+\|v\|^2/n\). It cancels the
denominator in (2) for every \(v\) at once. The reverse inclusion
uses \(v=0\). The same construction works for local incidence tables
by assigning the same independent location to an entire incidence.

This is an obstruction to separating such limiting measures by
changing the centre alone. It makes no claim that the existing LP
has a nonzero measure at zero slack, that a limiting measure lifts
to positive slack, or that the independent locations fit together
in an actual polytope. Exact first-order comparisons in \(\sigma\)
or constraints coupling locations across the chamber could still
give additional information.

## A restriction involving the whole graph

The actual locations satisfy a useful identity across every edge
\(pq\). Write \(H=H_p,\ J=H_q\), let \(X,Y\) be the two unit dual
heights, and put \(h=H^2-X^2=J^2-Y^2\). The
[edge projection](compact_angular_model.md) gives
\(h\cosh L=HJ+XY\). Thus
\[
           h\|u_p-u_q\|^2
    = h\left(\frac{2\cosh L}{HJ}-\frac1{H^2}-\frac1{J^2}\right)
    = (X/H+Y/J)^2 .
\]
Let \(\lambda\) be the minimum of
\(\sum_{pq}h_{pq}(g_p-g_q)^2/\sum_p H_p^2 g_p^2\) over nonzero
real functions with \(\sum_p H_p^2g_p=0\), counting edges once.
Test the coordinates of \(u\) and sum. This gives
\[
 \lambda M(1-\sigma)
 \le 2\sum_{p,i} X_i^2/H_p^2
 \le 2n\sum_p (1-H_p^{-2})
 \le 2nN(1-\sigma).
\]
The last step uses \(\sum H_p^{-2}\ge N^2/M\). Thus
\(\lambda\le 2n\sigma\). A uniform positive lower bound for this
particular weighted gap would force positive slack bounded away
from zero at the optimizing centre.

Connectedness by itself supplies no such bound. For example, a
regular right-angled hyperbolic \(N\)-gon with \(N\ge5\) has this
centre at its rotational fixed point. Its centre, a vertex and a
side midpoint form a right triangle with acute angles \(\pi/N,\pi/4\).
The angle cosine rule gives \(H=\cot(\pi/N)\), so
\(\sigma=\tan^2(\pi/N)\). The two orthogonal directions have equal
heights, hence \(h/H^2=(1+\sigma)/2\). The cycle gap is
\(4(h/H^2)\sin^2(\pi/N)=2\sigma\), tending to zero. This example
illustrates the need for a dimension-specific input. No gap estimate
in the reverse direction is claimed for dimensions nine and ten.
