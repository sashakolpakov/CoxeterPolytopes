# The heights and lengths of one actual edge

Let \(p\) be a vertex farthest from one chosen interior centre.
Use \(F(p)=1\) and the [edge notation](compact_distances.md#distance-variables).
The unit dual at the start is \(U\). At length \(L\), put
\[
 t=\tanh L,\qquad r=\operatorname{sech} L,\qquad
 w=\tanh(L/2),\qquad x=F(U).
\]
The endpoint has height \((1-tx)/r\le1\). The supporting wall
has positive height. Thus \(w\le x\le t\le1\). The circle identities
give
\[
        tw=1-r,\qquad rw=t-w,\qquad rw^2=1-r-w^2.
\]
They hold also at the limit \(t=w=1\).

## Two small matrices

Over any family of the same axis let \(m,X,T,W,Y\) be the integrals
of \(1,x,t,w,(1-r)/2\), respectively. Let \(S=\int x^2\)
and \(A=\int t^2\). These are the same squares as in the centre
and the distance matrices. In particular \(S\) uses the corresponding
row of \(G^{-1}\) on **both** sides of the matrix of old heights.
Then
\[
 S\le A,\qquad
 \begin{pmatrix} A&2Y\\2Y&S\end{pmatrix}\succeq0,
 \qquad
 \begin{pmatrix}
 m-2Y&T-W\\ T-W&2Y+2(X-W)-S
 \end{pmatrix}\succeq0.
\]
For the first matrix integrate the outer product of \((t,w)\)
and add \(x^2-w^2\ge0\) in the bottom right corner before averaging.
For the second integrate the outer product of \((1,w)\) weighted
by \(r\). The added term is \((x-w)(2-x-w)\ge0\).
The identities above give precisely the two displayed arrays.
This argument works when different edges have different lengths.

Testing the second block on \((-q,1)\) gives a particularly small LP row
\[
       S\le 2(X-W)+2Y-2q(T-W)+q^2(m-2Y).
\]
For \(q=1/2\) this is
\(S+T+W\le 2X+3Y/2+m/4\).
For the first block a scalar row is
\(S\ge 4qY-q^2 A\).

## Which edge belongs to which wall

Keep the known incident Gram \(G\), with \(C=G^{-1}\) and
\(d_i=\sqrt{C_{ii}}\). Normalize an opposite unit wall \(c_i\) by
\[
     \ell_i c_i=t_i p-U_i-R_i,\qquad R_i\perp U_i .
\]
It has \(\ell_i^2=1-t_i^2+|R_i|^2\).
Write \(B_{ij}=R_i\cdot U_j\). These coordinates are nonnegative
since \(R_i\) is obtained from the retained contacts by inverse
positivity. In the old basis its coefficient at \(j\ne i\) is
\(d_jB_{ij}\) and the coefficient at \(i\) vanishes.
Taking the product with \(n_i\) yields
\[
   \ell_i(-c_i\cdot n_i)=
             1/d_i-\sum_{j\ne i}(-G_{ij})d_j B_{ij}.
\]
If the opening is disjoint, the left hand side exceeds \(\ell_i\).
Otherwise it is at most \(\ell_i\). In particular on a disjoint
opening \(\ell_i\le c=1/d_i\) and \(t_i\ge a=\sqrt{1-c^2}\).
Hence
\[
       \ell_i^2\le c\ell_i,\qquad
       t_i^2\le(1+a)t_i-a .
\]
For the wall distance \(z_i=\tanh d(p,c_i)\),
\[
       z_i=\frac{t_i}{\sqrt{t_i^2+\ell_i^2}}
        \ \ge\ \frac{t_i}{\sqrt{t_i^2+c^2}} .
\]
The last function is concave on \([a,1]\). Its chord joins
\((a,a)\) and \((1,1/\sqrt{1+c^2})\).
The disjoint event already has a mass in the [wall LP](compact_wall_flow.md).
No upper bound on the disjoint distance has been used.

## Keeping the old variables

The scope and actual lift are exactly the [common wall
lift](compact_wall_flow.md#which-chambers-enter) and its
[edge partitions](compact_wall_transport.md). No vertex or contact
range is removed. Apply the following rows to every component type
occurring in these partitions. The [implementation](compact_edge_squares.py)
works in the parent coordinates. In particular all 26 corner
potentials remain free.

For each incident frame \(G\) let \(Q_G=\int_G ff^\top\). Entries
are nonnegative. Sum over frames containing the component, using
the identification of its indices in that frame. If \(C=G^{-1}\),
the contributions to the component energy and to the square for
edge \(i\) are
\[
          \sum_{j,k\text{ in the component}}C_{jk}(Q_G)_{jk},
       \qquad
          \sum_{j,k}\frac{C_{ij}C_{ik}}{C_{ii}}(Q_G)_{jk}.
\]
Take lower and upper bounds by rounding each coefficient outwards.
Let \(m\) be the old component mass and \(m'\) its mass in the new
frames. Each missing observation has energy and square at most
one. Add \(m-m'\) only to the upper estimates. An actual lift has
\(m=m'\). Retaining the extra allowance admits the zero-deficit
reference for scaling. Place the old energy between its estimates.
For \(S\) use the upper estimate in positive diagonal terms and
the lower estimate in negative ones. Include \(S\le A\),
\(A-S\le 2(T-X)\) and the ordinary square tests
\(m S\ge X^2\). For the LP use the eight test values \(q=j/8\),
\(1\le j\le8\) in each quadratic and include nonnegativity of
the lower right entry of the second matrix. The SDP keeps these
rows and both full matrices.

Write \(I,J\) for the masses of disjoint and other openings in
the new frames. Let \(c_-,c\) bound \(1/d_i\) on all contributing
frames. Use the [spatial bound](compact_distances.md) \(M\)
for the axial normalization. Thus \(\ell\le M\) everywhere.
Let \(L\) be the integral of \(\ell\), \(B\) the integral of
\(\sum_{j\ne i}(-G_{ij})d_j B_{ij}\), and \(R_2\) the integral
of \(|R_i|^2\). On all events \(0\le B\) and the integrand
is at most \(c\). The additional linear rows are
\[
\begin{aligned}
 c_-J &\le L+B\le cm+M(m-I),\\
 m+R_2-A &\le cL+M^2(m-I),\\
 A &\le (1+a)T-a I,\\
 Z &\ge kT+a(1-k)I-k(m-I).
\end{aligned}
\]
Here \(Z\) integrates \(z_i\), \(a\) rounds \(\sqrt{1-c^2}\)
down and \(k\) rounds the slope from \((a,a)\) to
\((1,1/\sqrt{1+c^2})\) down. The rounded left endpoint lies
below the graph and the graph is concave. The last right side
contributes at most zero at any unrecorded or finite opening.
The coefficients of \(B\) round outward using nonnegative
transverse coordinates. In the pooled dihedrals use the interval
from \(\cos(\pi/5)\) to one for the positive bond. No finiteness
assumption on a disjoint distance enters a row.

## Regression

The two measured vertices of the compact eight-dimensional example
give all sixteen edge tests. Compute the squares in
\(\mathbb Q(\sqrt5)\) from the original wall Gram and rays.
The test uses a rational approximation to the half tangent,
recovers the tangent by the double-angle identity, and takes
the nearest admissible value of the direct height estimate in
\([w,t]\). The regression checks the size of the rounding
adjustments. It tests both kinds of opening and the new scalar
and matrix rows, separately from the inherited tests on the
complete wall partitions. A further check evaluates the LP
rows on a saved rational parent solution. The outcome of that
test alone says nothing about the new optimum.
