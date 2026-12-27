# Eliminating the face LP by rank

Let \(q\) be **any finite vertex** and release the directions of a
union \(I\) of entire components of its diagram, of total rank \(k\).
Keep the same positive functional \(F\) throughout the polytope.
Write \(B=F(q)\), and \(\sigma_I\) for the norm of its restriction to
the Euclidean span of those components. For \(k>6\),
\[
                   B-\sigma_I\le\sqrt{\frac{3}{k-3}}.          \tag{16}
\]
A sharper version uses a sum of separate component contributions.
In particular, the auxiliary optimization in the
[face inequality](nearest_face.md) can be eliminated analytically.

## One price per type

As there, \(C\) is the inverse of the incident Gram matrix and
\(d_i=C_{ii}\) is a squared length. On each component we want a
nonnegative \(u\) with \(Cu\le d\), scoring \(d^\top u\).
A feasible score adds across components because the matrix is
block diagonal. It suffices to score \(2r/3\) per rank-\(r\)
component. Here are explicit choices, covering arbitrary ranks and
labels.

| Type | Score available |
|---|---:|
| \(A_r\) | \(2r(r+2)/(3(r+1))\) |
| \(I_2(m)\), \(K=\cos(\pi/m)\) | \(2/((1-K)(1+K)^2)\) |
| \(B_3\) | \(4\) |
| \(B_r,\ r\ge4\) | \(\sqrt2 r\) |
| \(D_r,\ r\ge4\) | \(r\) |
| \(E_6,E_7,E_8,F_4,H_3,H_4\) | At least \(2r/3\) |

For \(A\) take \(u=2\mathbf1/(r+1)\) as in the face calculation.
For \(I_2(m)\) take \(u=\mathbf1/(1+K)\). The denominator
\((1-K)(1+K)^2\) decreases on \([1/2,1)\), giving at least
\(16/9\). This includes \(B_2\).

For \(B\), column \(r-1\) equals the diagonal on the stem and is
\(\sqrt2(r-1)\) at the terminal node. Use its largest feasible
multiple, namely \(\min(1,r/(\sqrt2(r-1)))\). For \(D\), column
\(r-2\) equals the diagonal on the stem and is \(r-2\) at either
fork tip. Multiply by \(r/(2(r-2))\). These columns follow from
the [prefix realizations](nearest_connected.md).
For \(A,I_2,B_{r\ge4},D\) the scores are optimal. Indeed a
nonnegative \(v\) with \(Cv\ge d\) gives the upper bound
\(u^\top d\le u^\top Cv\le d^\top v\).
For \(A,I_2\) take \(v=u\). For \(B\) take \(\sqrt2\) at the
terminal node only. For \(D\) take one at each fork tip. Those
two columns sum to \(2i\) at stem index \(i\) and to \(r-1\)
at either tip.

For the exceptional types, any column \(j\) scaled by
\(\sqrt{\min_i d_i/d_j}\) is feasible by Cauchy–Schwarz and
scores \(\sqrt{d_j\min_i d_i}\). Each diagonal is at least \(4/3\)
from a two-node subdiagram. At the central node of \(E_r\)
the arm lengths are \(1,2,r-4\). Its inverse diagonal is
\[
 \left(1-\tfrac14\left(1+4/3+2(r-4)/(r-3)\right)\right)^{-1}
        =12,\ 24,\ 60
\]
respectively, by removing that node. At a central node of \(F_4\)
the corresponding value is \(1/(1-1/4-(1/2)(4/3))=12\).
For \(H_3,H_4\) the middle of the first three nodes gives at least
\(1/(1-1/4-\cos^2(\pi/5))>10\).
These lower bounds give the table.

## A linear inequality on every sufficiently large support

The assembled score \(P\) is at least \(2k/3>4\). The displacement
of any vertex from \(q\) in its Klein section has length at most
one. On the selected face this gives \(F\ge B-\sigma_I\).
For \(B>\sigma_I\) the [point test](nearest_face.md#eliminating-the-parameters)
therefore gives
\[
        P\le 2+2/\min(1,B-\sigma_I)^2 .
\]
Thus \(B-\sigma_I\le\sqrt{2/(P-2)}\le\sqrt{3/(k-3)}\).
The conclusion is automatic when \(B\le\sigma_I\).

At the marked vertex \(B=A\), \(\sigma_I=A\|x_I\|\). With mass
\(m\), one gets a single row of the [energy LP](nearest_wall_lp.md)
\[
              \sum_{T\in I}e_T\ \ge\
               m\left(1-\frac1A\sqrt{\frac3{k-3}}\right)_+^2 . \tag{17}
\]
Any uniform positive lower bound on \(A\) can replace \(A\).
One may instead use the sharper score whenever \(P>4\), even
for a smaller support. This deduction needs neither the list of
vertices of the face nor a Coxeter structure on the face itself.

At another finite vertex it is essential to recompute \(B,\sigma_I\)
from the **original** functional. For example if
\(q=(p-t u_i)/\rho,\ \rho=\sqrt{1-t^2}\) is an edge endpoint and
\(I\) consists of unchanged components orthogonal to the edge
direction, (16) gives
\[
       1-t\,x\cdot u_i\le
           \rho\left(\|x_I\|+\frac1A\sqrt{\frac3{k-3}}\right).
\]
Such comparisons can be useful even for small \(A\) when \(\rho/A\)
is controlled. They require a finite endpoint and the stated support.
The ideal case and directions changing the components require their
own comparisons. The [constant check](../../scripts/check_nearest_rank.py)
covers the arithmetic in the table. The covering problem for the
remaining disconnected marks is still open.
