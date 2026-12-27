# A diagonal point and a bound on its coordinate sum

This gives another LP row for the [minimum slack approach](nearest_wall_lp.md).
In particular it excludes a finite mark consisting entirely of isolated
nodes in any dimension \(n\ge22\) when \(A\le1/100\). The derivation
uses all original walls and applies uniformly in the dimension.
The written geometry is pending review.

## The face test

Consider **any** finite unit vertex \(q\) and \(k\) isolated normals
\(f_1,\ldots,f_k\) in its diagram. Retain all other incident walls.
In Klein coordinates this face has points \(q-w\) with
\(w=\sum w_j f_j\), \(w_j\ge0\), \(\|w\|\le1\).
Suppose \(F(q-w)\ge b>0\) throughout this part of the ball.

At every vertex of the face, each nonzero \(w_j\) is at least \(b\)
by the minimum slack comparison. Consequently
\[
              b\sum_j w_j\le\sum_j w_j^2\le1 .
\]
The outer inequality is linear. It holds on the whole face by
convexity, including any ideal vertices in its closure.

Conversely the diagonal point \(w_j=\lambda\) belongs to the face
whenever
\[
    0<b\le1,\qquad 2\lambda(1+b^2)\le b,\qquad
                    0<k\lambda^2\le1/2 .
\]
Indeed each missing wall \(h=Lq-v\) has \(L\ge F(q)\ge b\).
Its contacts \(\beta_j=v\cdot f_j\) are zero or at least \(1/2\).
Thus \(\sum\beta_j\le2\sum\beta_j^2\le2(1+L^2)\).
For \(L\le1\), monotonicity of \(L/(1+L^2)\) gives
\(v\cdot w\le2\lambda(1+L^2)\le L\).
For \(L\ge1\), Cauchy–Schwarz gives
\(v\cdot w\le\sqrt{(1+L^2)/2}\le L\).
All retained equations and the incident inequalities hold directly.
So the necessary linear inequality on the coordinate sum gives
\[
                         k\lambda b\le1 .                    \tag{14}
\]
For example \(k=17,\lambda=1/7,b=11/25\) contradict (14).
The proof is a supporting inequality for a convex hull. It uses no
classification of the other vertices of the face.

## Application at a mark with all walls orthogonal

Write \(p\) for the marked unit vertex. The [contact gap](nearest_gap.md)
forces the minimizing wall to be \(c=A p-Vf,\ V=\sqrt{1+A^2}\)
for one of the isolated normals \(f\). Choose a different incident
normal \(u\) with
\[
             0<y=x\cdot u\le1/\sqrt{n-1}\le1/\sqrt{21}.
\]
This follows from \(\|x\|^2<1\). Consider the edge from \(p\)
in this direction.

### Finite endpoint

Use the [switch of sides](nearest_polygon.md#at-least-one-finite-axis-endpoint)
with zero designated tail. Explicitly, at \(P=p\) let
\(g=GP-Bu-v\) be the cutting wall with \(v\perp P,u\),
\(Q=\|v\|^2<1\), \(B^2=G^2+1-Q\). Write \(t=G/B\) and
\(\rho=\sqrt{1-t^2}\). The contacts with \(f,c\) give
\(AG\ge1/2\). Hence \(\rho^2\le3A^2\) if \(Q\ge1/4\) or
\(AG\ge1/\sqrt2\). Otherwise \(Q=0, AG=1/2\).
Move to \(P=Vp-Af\), replacing \(f\) by \(c\). The same \(g\)
now has time coefficient \(VG\) and residual cost \(1/4\).
Its endpoint is finite, and the positive definite Gram projection
verifies it against every original wall as in the polygon proof.
Use \(t,\rho\) for the parameters on this chosen side.

At \(q=(P-tu)/\rho\) the new wall meets at most three retained
normals nonorthogonally, since their squared contacts sum to less
than one. Of the \(n-2\) original normals other than \(u,f\) at
least 17 still form singleton components. For displacement \(w\)
in any 17 of these directions with \(\|w\|\le1\), we have
\[
 F(q-w)\ge (1-A^2-y)/\sqrt3-A>11/25 .
\]
Indeed \(F(P)\ge A(1-A^2)\) on either side by interiority at
\(c\), \(0<t<1\), \(\rho\le\sqrt3 A\), and \(F(w)=Ax\cdot w\)
on this subspace. Now (14) is impossible.

### Ideal endpoint

Put \(N=p-u\). The original \(n-1\) retained normals form
orthogonal axes in the Euclidean link. Each affine factor has one
additional wall \(g=GN-v\). Here \(v\) is a unit vector on its
retained axes with positive entries \(\beta_j\), and
\(G\ge1/(2A)\) by the contacts with \(f,c\).
Indeed \(g\) misses \(p\), contains \(N\), and
\(AG=-g\cdot c+V(-g\cdot f)>0\).

Use the upper half-space coordinates of the [cusp argument](nearest_wall.md#why-the-minimum-cannot-occur-at-a-cusp)
with \(N\) fixed. At the link vertex corresponding to the edge back
to \(p\) take coordinates zero. A rank \(r\) factor has coordinates
\(s_j\ge0,\ \sum_j\beta_j s_j\le G\), since all link distances to
the retained walls vanish at zero and \(g\) is at distance \(G\)
there. Take a random vertex in each factor as follows. Denote its
variance by \(V_T\) and its expected distance to the one omitted
wall in that factor by \(H_T\).

* For \(r=1\), take 0 and \(G\) with equal probabilities.
  Then \(V_T=G^2/4,\ H_T=G\).
* For \(r\ge2\), take the axis vertex \((G/\beta_j)e_j\)
  with probability \(\beta_j^2\). The second moment is \(rG^2\)
  and the mean is \(Gv\). Thus
  \(V_T=(r-1)G^2,\ H_T=G\sum_j\beta_j\le G\sqrt r\).
  Here \(2\le r\le4\) since \(\beta_j\ge1/2\).

In both cases \(V_T\ge r G H_T/4\). At each product vertex take
the other endpoint of its vertical edge. With \(F(N)\) kept as
a variable, the cusp comparison (2) in the linked argument gives
\[
 F(N)\sum_T V_T<2\min_T H_T .
\]
The strict inequality uses the positive squared height of the
original interior point. Since \(\sum r=n-1\), the left sum
of variances is at least \((n-1)\min H_T/(8A)\). We conclude
\[
        1-1/\sqrt{21}\le F(N)/A=1-y<16/(n-1)\le16/21,
\]
a contradiction. This finishes the all-orthogonal case in the stated
range. The [checker](../../scripts/check_nearest_diagonal.py) verifies
the arithmetic inequalities.
