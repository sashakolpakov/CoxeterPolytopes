# A six-moment description of an edge interval

Keep the [original choice of centre and the full scope](compact_wall_flow.md#which-chambers-enter).
At an edge of length \(L\) put
\(w=\tanh(L/2)\), \(t=\tanh L\), \(r=\operatorname{sech} L\).
There is only one continuous variable in these three measurements.
The useful parameter is \(w\) because all denominators can be
cleared simultaneously with the positive factor \((1+w^2)^2\).

Fix an event in the [common wall partitions](compact_wall_consensus.md).
If \(w\) is known to lie in \([a,b]\), integrate the six functions
\(w^j/(1+w^2)^2,\ 0\le j\le5\) on this event. Write the resulting
numbers as \(z_0,\ldots,z_5\). An observed edge contributes its
own six numbers to the corresponding event, and zero to the others.
An actual vertex contributes at **every** edge, with coincident
closing walls counted consistently. Use the same \(f\) and same
incident Gram as in the parent. By direct expansion the mass and
moments of \(t,w,(1-r)/2,t^2\), respectively, are
\[
 m=z_0+2z_2+z_4,\quad T=2(z_1+z_3),\quad
 W=z_1+2z_3+z_5,\quad Y=z_2+z_4,\quad A=4z_2 .
\]
Consequently the moment of \(r\) is \(m-2Y\) and that of
\(r^2\) is \(m-A\). For \(v=(1,w,w^2)^\top\), integrate
\((w-a)vv^\top\) and \((b-w)vv^\top\) against this same
positive measure. The two constraints are
\[
     (z_{i+j+1}-a z_{i+j})_{i,j=0}^2\succeq0,\qquad
     (b z_{i+j}-z_{i+j+1})_{i,j=0}^2\succeq0 .
\]
For a singleton interval also keep the unweighted matrix
\((z_{i+j})_{i,j=0}^2\succeq0\). The linear comparisons
\[
  \int\frac{(w-a)^j(b-w)^{5-j}}{(1+w^2)^2}\ge0
                 \quad (0\le j\le5)
\]
and fixed quadratic forms of the matrices give LP rows.
The interval can include both endpoints of \([0,1]\).
These are necessary conditions with a direct proof. Nothing here
requires an assumption that the distances take finitely many values.

## Why the extra moment is useful

The old observations recover \(z_0,z_2,z_4,z_1+z_3,z_3+z_5\).
The remaining freedom is one scalar. The [earlier global edge
matrix](compact_conditional_moments.py) already records this scalar
in the SDP. We equate it to the sum of the conditional third
moments. The additional information here is the restriction to
each wall class and its range of lengths. Eliminating it from a
linear combination of the six moments requires the coefficient
of \(w^3\) to equal the sum of the coefficients of \(w,w^5\)
in its numerator. This is exactly the condition used in the
[double-root comparison](compact_contact_spectrum.md#detecting-the-length-of-a-single-edge).
The two matrices use every quadratic test of their respective
forms, including linear combinations that require the missing
moment. The same unknown is retained in both matrices.

## The wall at the end of the edge

For the axis \(i\), remove the corresponding old wall, leaving
the set \(S\). Denote the unit closing wall by \(c\). Put
\[
 \beta_j=-c\cdot n_j\ (j\in S),\quad
 h=G_S^{-1}\beta,\quad q=\beta^\top h,\quad k=\sqrt{1-q}.
\]
Here \(G_S\) includes the other components as well. Positive
definiteness at the endpoint gives \(q<1\). With
\(\ell c=t p-U_i-R_i\) the identities are
\[
       R_i=\ell\sum_{j\in S} h_j n_j,\qquad
       r=k\ell,\qquad |R_i|^2=\ell^2-r^2 .
\]
If \(k\in[l,u]\), the first two moments \(B,C\) of
\(\ell\) must satisfy
\[
  lB\le m-2Y\le uB,\qquad l^2C\le m-A\le u^2C .
\]
The integral of \(R_i\cdot n_j\) is between the two contact
bounds for \(\beta_j\) multiplied by \(B\). These later
comparisons stay finite even at \(l=0\). In particular the
procedure includes arbitrarily high finite labels without
taking the reciprocal of a vanishing lower endpoint.
For \(\ell\in[d,D]\), also use
\(dm\le B\le Dm\), \(C\le(d+D)B-dDm\) and
\(\left(\begin{smallmatrix}m&B\\B&C\end{smallmatrix}\right)\succeq0\).

Sum these observations over the appropriate classes for the
chosen component and axis. They must recover the *same* \(T,W,Y,A\)
as before, the old wall scale \(B\), and the sum of the old
diagonal residual moment with \(m-A\) for \(C\). Comparisons
with the transverse coordinates use
\[
 b_j=\sum_{\ell\ne i}G_{j\ell}\sqrt{(G^{-1})_{\ell\ell}}\,
                   (R_i\cdot U_\ell)
\]
inside the chosen component. This is a linear form on the
original observations. The indexing comes from actual incident
sets. In particular no comparison between products of two
different measurements uses independently selected centres.

## Keeping the mark and the calibration

One can use \(R_i\cdot U_j\) directly. Its value is
\(\ell h_j/\sqrt{(G^{-1})_{jj}}\). The
[table](compact_wall_consensus.cpp) supplies outward enclosures
for \(h_j\), \(k\), \(\ell\) and the tangent of the step, for
every permitted closing wall and each axis it closes. The
[reader](compact_edge_measure.py) matches the records to the
complete list of surviving intervals before taking any hull.
Within a chosen component and axis, the coarse classes retain
the flag for a disjoint opening. Sum the masses for each flag
and compare with the sum of the corresponding wall masses in
the original frame partitions. A different coarsening for
different axes does not change the map of any actual vertex.

There is a single reference with zero gap in the older model.
With \(g=1-\sum m_{\rm frame}\), subtract \(g\) times its
old coordinates before comparing to the sums of the new ones.
Actual marked vertices have \(g=0\). The reference has \(g=1\)
and all new variables zero. The reference does not encode
a vertex of a chamber.

For \(a<b\) the six LP variables in a class are the integrals
of
\[
   \binom5j y^j(1-y)^{5-j}/(1+w^2)^2,\qquad
        y=(w-a)/(b-a).
\]
They are nonnegative. To express \(z_h\), expand
\((a+(b-a)y)^h\) and use
\[
          y^k=\sum_{j=k}^5
           \frac{\binom jk}{\binom5k}\binom5j
                 y^j(1-y)^{5-j}.
\]
At a singleton take a single mass at \(a\). The two matrices
are added in the SDP. The interval for \(w\) is enlarged to a
dyadic grid before this calculation. The check on the
eight-dimensional example measures the contacts, lengths and
residuals from the original Lorentz products at both possible
marks. It compares exact squared values with the reported
enclosures, then verifies rational instance lifts of both
models. No scalar tolerance supplies an exclusion.

## Where the centre enters

Let \(x_0\) be the spatial part at the one chosen vertex, and
\(f_j=x_0\cdot n_j\). On this same edge write
\[
 x=x_0\cdot U_i,\qquad v=\sum_{j\in S} h_j f_j,\qquad
 z=x_0\cdot R_i=\ell v.
\]
The two terms of the displacement have **different** directions.
Since \(R_i\perp U_i\), we have \(v^2\le q(1-x^2)\). At the
new vertex the unit dual of \(c\) is
\((c+\sum h_jn_j)/k\). Its height is at most one, by the
Lorentz decomposition there and the maximality of the original
vertex. Thus \(F(c)\le k\). The [wall estimate](compact_marked_wall.md)
also gives \(F(c)\le11/20\) in the two candidate dimensions.
In dimension eight use just the first bound. Consequently
\[
 w\le x,\qquad
 0\le t-x-z=\ell F(c)\le\ell\min(k,11/20)
\]
in the two candidate dimensions. On each event bound \(v\)
by the enclosures of \(h_j,f_j\) on all the retained normals.
Use also the upper bound from \(q(1-x^2)\). Take hulls only
after forming these bounds on one event.

Keep the integrals \(X,H,S_x\) of \(x,z,x^2\) on the same
class as \(m,T,W,Y,A,B,C\). The bounds on \(x\) and \(v\) give
bounds on \(X\) and \(H\) with multipliers \(m\) and \(B\)
respectively. For \(d\le x\le D\), use the secant of \(x^2\)
and its tangent at \((d+D)/2\). The [single-edge
matrices](compact_edge_squares.md) now hold separately on each
class with \(S=S_x\). Also use
\[
 \begin{pmatrix}m&X\\X&S_x\end{pmatrix}\succeq0,\qquad
 \begin{pmatrix}m-S_x&H\\H&C-m+A\end{pmatrix}\succeq0 .
\]
For the latter, \(C-m+A=\int |R_i|^2\) and
\(z^2\le (1-x^2)|R_i|^2\) pointwise. In the LP one can use
the quadratic form of the second matrix on \((1,-2)\).

Finally sum \(X\) and \(H\) back to the original axial height
and the transverse product with the centre. The sum of \(S_x\)
must agree within rounding with the quadratic form of the
*same* matrix of old wall heights on every occurrence. The
mass and the first axial moment on each disjoint or finite
opening agree with those computed from the original conditional
wall masses and heights. When the set of all axes closed by the
wall is also retained, impose these comparisons separately
for each such set in the component. These relations rule out
moving one length observation to a different type of wall
while leaving its centre terms behind.


## A three-part decomposition of a single edge

Let \(H'\) be the height at the other endpoint and \(y\) the
height of its unit dual pointing back along the edge. With
\(F(p)=1\), the change of coordinates gives
\[
 y=(t-x)/r,\qquad H'=r+t y,\qquad 0\le y\le w.
\]
In the last inequality use \(t-w=rw\) and \(x\ge w\).
At the endpoint the unit dual is \((c+\sum h_j n_j)/k\).
Hence the **one** half tangent splits as
\[
      w=(w-y)+v/k+F(c)/k .
\]
All three parts are nonnegative. For any one part \(d\)
integrate the three quantities \(d,rd,td\), writing the
integrals as \(D,R,P\). Since \(r^2+t^2=1\), and \(a\le w\le b\),
\[
 \boxed{\quad
 \begin{pmatrix}D+R&P\\P&D-R\end{pmatrix}\succeq0,\qquad
 (1-ab)R+(a+b)P\ge(1+ab)D .\quad}
\]
The matrix integrand is \(2d(1,w)^\top(1,w)/(1+w^2)\).
The scalar slack is the integral of
\(2d(w-a)(b-w)/(1+w^2)\). In the LP test the matrix
on \((u,-1)\) with \(u=a,(a+b)/2,b\), and use \(D\ge0\).

This costs four further scalars on a class. Write \(J,K,U,V\)
for the integrals of \(y,v/k,t y,t v/k\). The three triples are

| Part | \(D\) | \(R\) | \(P\) |
|---|---:|---:|---:|
| \(w-y\) | \(W-J\) | \(X-W\) | \(2Y-U\) |
| \(v/k\) | \(K\) | \(H\) | \(V\) |
| \(F(c)/k\) | \(J-K\) | \(T-X-H\) | \(U-V\) |

In particular the identity of the new wall matters even after
the length variable is integrated out. The bounds on \(v\),
\(F(c)\) and \(k\) apply directly to \(K\) and \(J-K\).
If \(k\) has no positive uniform lower bound, the individual
parts remain bounded by \(w\) and there is no division by a
vanishing endpoint in the scalar or matrix constraints.

The integral of \(H'\) is \(B'=m-2Y+U\).
We have \(H'^2-y^2=1-x^2\) pointwise. Since \(H'\le1\)
and \(0\le y\le w=t(1+w^2)/2\),
\[
 \int y^2\le S_x+B'-m,\qquad
 \int H'^2\le m-S_x+\tfrac12(1+b^2)U .
\]
Use these upper bounds in the second moment entries for the
observed \(J\) and \(B'\). This is a way of using a height at
another vertex while allowing a continuous range of distances.
