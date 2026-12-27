# Right triangles and the measured polygon widths

Use every polygon of a compact hyperbolic Coxeter chamber in dimension
nine or ten, and the same construction in dimension eight for the
control. Keep the one interior vector and all the incidence measures
of the [angular LP](compact_angular_model.md). The geometric argument
works for any number of sides and all the plane angles that occur.
We give a sharp area comparison first, then identify the part of the
comparison that can strengthen the existing finite LP.

## A sharp integral bound

Write \(H(y)=-v\cdot y\) for the height from the chosen interior
timelike vector \(v\). In the Lorentz span of a polygon \(P\) its
projection is \(\sqrt z\,o\), where \(o\) is a unit timelike
point and \(z>0\). The projection onto the common hyperplanes of
meeting walls adds a nonnegative combination of their outward
normals, by the nonnegative inverse Gram. Every other wall product
therefore stays strictly negative. This applies also to projection
onto an edge. Projections onto nested spans compose, so \(o\) is
inside the polygon and its perpendicular feet are inside the edges.
Clearing the retaining walls preserves nonpositive mixed products
between the side normals. Thus every plane angle is nonobtuse.

Join \(o\) to the vertices and the feet. In each resulting right
triangle use angles \(\alpha\) at \(o\) and \(\beta\) at the vertex.
Let \(r\) be the distance from \(o\) to the foot and \(\ell\) the
distance from the foot to the vertex. Put \(A=\sin^2\alpha\),
\(B=\sin^2\beta\), \(C=1-A-B\). Both angles are positive and
their sum is less than \(\pi/2\). The right triangle rules give
\(\cosh r=\cos\beta/\sin\alpha\) and
\(\cosh\ell=\cos\alpha/\sin\beta\), hence
\[
 G(\alpha,\beta)=\cosh r\,\sinh r\,\sinh\ell
                =\frac{C}{A}\cot\beta .
\]
This function is strictly convex jointly in the two angles. Indeed
\(G=(\cos^3\beta/\sin\beta)\csc^2\alpha-\cot\beta\), and
differentiation gives
\[
\begin{aligned}
 G_{\alpha\alpha}&=2(3-2A)\cos^3\beta/(A^2\sin\beta),\\
 G_{\alpha\beta}&=2\cot\alpha\,(1-B)(1+2B)/(AB),\\
 G_{\beta\beta}&=2\cot\beta\,(1+2B^2-A)/(AB),\\
 \det\nabla^2G&=8(1-B)^2 C^2/(A^3B^2)>0 .
\end{aligned}
\]

On the hyperbolic plane of the polygon,
\(\operatorname{div}(H\nabla H)=3H^2-z\), since the Hessian of
\(H\) is \(H\) times the metric and \(|\nabla H|^2=H^2-z\).
These follow by differentiating the linear height along unit
geodesics and projecting its ambient gradient onto the tangent plane.
Along a side at signed distance \(s\) from the foot, \(H=\sqrt z
\cosh r\cosh s\) and its outward normal derivative is
\(\sqrt z\sinh r\). Integrating on the boundary gives \(zG\)
for each half of a side cut by its foot. If \(P\) has \(m\)
sides and area \(a\), the sums of the two angles over its
\(2m\) sectors are \(2\pi\) and \((m-2)\pi-a\), respectively.
Consequently
\[
  3\int_P H^2\,dA-za
     =z\sum G\ \ge\
       2mz\,G\left(\frac{\pi}{m},\frac{(m-2)\pi-a}{2m}\right).
\]
Equality holds for a regular polygon with \(o\) at its centre.

## What the two sectors at one vertex measure

Let the interior angle be \(\theta\), put \(k=\cos\theta\),
\(s=\sqrt{1-k^2}\), and write \(\Delta\) for the turn between
the rays from \(o\) to the two feet. The two sectors at the vertex
have angle sums \(\Delta,\theta\). For their side distances put
\(a_i=\sinh r_i\), \(p=a_1a_2\), \(t=(a_1-a_2)^2\). Use the
[measured corner quantities](compact_angular_unequal.md)
\[
\begin{aligned}
 b&=z(2p+t),\qquad c=(k^2 b+2kzp)/(1-k^2),\\
 D/z&=(1-k+2p)/(1+k)+kt/(1+k)^2,\qquad q=z\Delta/(2\pi).
\end{aligned}
\]
Here \(D\) is the actual width. The unit tangent at the vertex
along one side is perpendicular to its side normal, and its product
with the other side normal has magnitude \(s\). Resolving the height
in this frame gives \(\cosh r_i\sinh\ell_i=(a_j+k a_i)/s\)
for \(j\ne i\). Thus
\[
 z(G_1+G_2)=\frac{2zp+kb}{s}
    =\frac{(1+k)^2}{s}D-sz
    \ \ge\ 2zG(\Delta/2,\theta/2)
    =\frac{(1+k)^2}{s}z\cot^2(\Delta/2)-sz .
\]
For \(k>0\) the left side also equals \(sc/k\).
For \(k=0\) it is \(D-z\).

This last Jensen comparison alone recovers the known cotangent
inequality. It does not give an independent second turn per polygon.
The finite LP can use its tangent supports directly on the
[size columns](compact_angular_sizes.md), where the previous plain
angle supports use \(b\). We also improve the comparison when the two
perpendicular distances differ.

## A correction that keeps the actual width

For \(0<l\le k<1\) let \(l\) be a lower bound for the cosine
throughout the corner class. Use the rescaled squared difference
\[
 x=\frac{t}{1+k}=\frac bz-\frac{1-k}{k}\frac cz\ge0 .
\]
The [unequal-foot calculation](compact_angular_unequal.md#exact-loss-in-the-cotangent-bound-at-given-difference)
gives
\[
  D/z-\cot^2(\Delta/2)\ge
  f_k(x)=\frac{kx}{1+k}-\frac{2k(u-1)}{(1+k)(u+k)},\qquad
  u=\sqrt{1+(1+k)x}.
\]
Indeed put \(\nu=\sqrt{(1+p)^2+t}-1-p\), so that
\(t=\nu(2+2p+\nu)\) and
\(\cot^2(\Delta/2)=(1-k+2p+\nu)/(1+k+\nu)\).
For \(t>0\) the exact difference divided by \(t\) is
\[
 \frac{k}{(1+k)^2}+
 \frac{2(p-k)}{(1+k)(1+k+\nu)(2+2p+\nu)} .
\]
At fixed \(t\) the last two factors in the denominator have
product \((1+k)(2+2p+\nu)+t\), increasing in \(p\).
Hence the lower bound is attained at \(p=0\), giving the
displayed \(f_k\). For \(t=0\) both sides vanish.

The rescaling is useful because \(f_k(x)\) increases with \(k\)
at fixed \(x\). To prove this write
\[
 \partial_x f_k=\frac{k}{1+k}(1-R),\qquad
 R=\frac{(1+k)^2}{u(u+k)^2}\le\frac1u.
\]
The derivative is nonnegative and increasing in \(x\), so \(f_k\)
is convex. At fixed \(x\), \(\partial_k u\ge0\) implies
\(\partial_k\log R\le 2(u-1)/((1+k)(u+k))\). Therefore
\[
 (1+k)^2\partial_k\partial_x f_k
 \ \ge\ 1-R\left(1+\frac{2k(u-1)}{u+k}\right)
 \ \ge\ 1-Ru\ \ge\ 0.
\]
Now \(f_k(0)=0\) gives the claim. Replace \(k\) by \(l\)
in \(f_k(x)\) and take a tangent at \(u=r>1\) in \(f_l\).
Its slope \(J\) is positive. Since
\(zx\ge b-(1-l)c/l\), we obtain
\[
\begin{aligned}
 z\cot^2(\Delta/2)&\le D+Nz-Jb+Kc,\\
 J&=\frac{l}{1+l}\left(1-\frac{(1+l)^2}{r(r+l)^2}\right),\\
 K&=J(1-l)/l,\qquad
 N=\frac{l(r-1)^2(2r+1+l)}{(1+l)r(r+l)^2}.
\end{aligned}
\]
The tangent can be used even if the lower estimate on \(zx\)
is negative. At a right angle use \(J=K=N=0\).
The earlier grouped calculation uses the same correction with
\(D_l=(1-l)(z+c/l)/(1+l)\) instead of \(D\), or \(z+b\) at
a right angle. These are upper bounds on \(D\). The present
comparison uses the measured width even in a pooled class with
upper endpoint one.

## Linear rows and the example check

For \(u>0\), convexity of \(\arctan(1/\sqrt y)\) on \(y>0\)
gives the tangent at \(y=1/u^2\),
\[
 q\ \ge\ \frac{\arctan u+u/(2+2u^2)}{\pi}z
          -\frac{u^3}{(2+2u^2)\pi}z\cot^2(\Delta/2).
\]
The [generator](compact_angular_sectors.py) uses both the plain
width bound and the corrected one on the individual size columns.
It also sums the corrected upper bounds on each polygon. Convexity
of \(\cot^2\) on \((0,\pi/2)\) gives the lower bound
\(mz\cot^2(\pi/m)\) for their sum. Use the multipliers \(1/3\),
\(1\), \(1+2/\sqrt5\) on the corner sum of \(z\) for sizes three,
four and at least five, respectively. The last multiplier uses
monotonicity in \(m\). Group by size and number of retaining
components, both constant around the polygon. The normalization
is the same common divisor as in the parent. No variable, label
cutoff or upper bound on an edge length is needed.

The angular coefficients use the existing integer square-root
enclosures and the alternating series for arctangent with argument
reduction. Round the intercept down and the magnitude of the
subtracted term up before inserting its nonnegative upper bound.
In a row written with sign \(\ge0\), round each resulting coefficient
up on its nonnegative column. The control recomputes all projection
heights by exact Gram inverses in \(\mathbb Q(\sqrt5)\). It checks
the two sector contributions by squaring, with a separate sign
test, and checks that the turn intervals around each polygon contain
one full turn in sum. Both \(q\) and \(D\) have positive signs in
the rows where they occur, so the control uses their lower endpoints.
For \(k>0\) use \(D=(1-k)(z+c/k)/(1+k)\) at an upper enclosure
of \(k\). At a right angle use \(z+2X_i X_j\) with a lower enclosure
of the product. This strengthens the check. The proposal requires
independent review before any dimension claim.
