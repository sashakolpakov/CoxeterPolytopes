# A sign bound uniform in the projected direction

These [proposed rows](compact_angular_projection_signs.py) retain the
[angular model](compact_angular_model.md) of every compact hyperbolic
Coxeter chamber in dimensions nine and ten, its normalization and all
26 free feature potentials. The dimension-eight control uses the same
proof. No diameter or label cutoff is required. Source review and a
dimension exclusion remain open.

## A local estimate

At a vertex use any nonempty subset of the inward unit edge directions
with Gram matrix \(K\). Let \(x\) satisfy \(x^\top K^{-1}x\le1\) and
\(|x_i|<1\). Put
\[
 E=\operatorname{diag}((1-x_i^2)^{-1/2}),\qquad
 B=E(K-xx^\top)E .
\]
Thus \(B\) is a correlation matrix. Choose diagonal
\(0\preceq D=\operatorname{diag}(d_i)\preceq K\). Either of the
following choices works, with the same \(r\ge0\) throughout a row.

| Charge \(b_i\) | Additional condition |
|---|---|
| \(d_i^2\) | \(d_i^2\le r\) for all \(i\) |
| \(d_i\) | \(D^{1/2}KD^{1/2}\preceq rI\) |

For every odd \(s\ge3\), using entrywise powers, we claim
\[
       {\bf1}^\top B^{\circ s}{\bf1}\ \ge\ \sum_i b_i-2r .       \tag{1}
\]
First put \(q=K^{-1}x\). For every vector \(c\),
\[
 c^\top Bc\ \ge\ \inf_t (Ec+tq)^\top K(Ec+tq)
 \ \ge\ \inf_t\|D^{1/2}(c+tE^{-1}q)\|^2 .
\]
The first step follows by minimizing the quadratic, since
\(q^\top Kq\le1\), and the second uses \(E^{-1}DE^{-1}\preceq D\).
Hence \(B\succeq P=D^{1/2}(I-gg^\top)D^{1/2}\), with \(g\)
the unit vector along \(D^{1/2}E^{-1}q\), or zero if it vanishes.

For the squared charge, apply the Schur product theorem twice.
\[
 B^{\circ s}\succeq P^{\circ2}\circ B^{\circ(s-2)}
 \succeq \operatorname{diag}\big(d_i^2(1-2g_i^2)\big).
\]
The omitted term is the congruence of \(B^{\circ(s-2)}\) by the
diagonal with entries \(d_i g_i^2\). Since \(\|g\|^2\le1\),
this proves (1).

For the unsquared charge realize \(K\) by unit vectors \(a_i\)
and choose a unit vector \(v\) with \(v\cdot a_i=x_i\). Its
projection onto their span is \(\sum_i q_i a_i\), so one extra
dimension suffices. Write \(\Pi=I-vv^\top\) and
\(u_i=\Pi a_i/\sqrt{1-x_i^2}\). These vectors have Gram \(B\).
The additional condition gives \(\sum_i d_i a_i a_i^\top\preceq rI\)
by taking the two Gram products of the matrix with columns
\(\sqrt{d_i}a_i\). In particular \(\sum_i d_i x_i^2\le r\). Thus
\[
 \sum_i d_i u_i u_i^\top
 =\Pi\left(\sum_i d_i a_i a_i^\top\right)\Pi
       +\sum_i d_i x_i^2 u_i u_i^\top\ \preceq\ 2rI .
\]
Taking the other Gram product and multiplying entrywise by
\(B^{\circ(s-2)}\) gives
\(D^{1/2} B^{\circ(s-1)}D^{1/2}\preceq2rI\).
Now \(B^{\circ s}\succeq P\circ B^{\circ(s-1)}\). Summing
entries subtracts at most \(2r\|g\|^2\) from \(\sum_i d_i\).

## From a chart to face counts

Use the [one-centre sign construction](compact_angular_signs.md).
At a vertex of an \(m\)-face \(P_J\) with released indices \(I\),
take \(K\) on \(I\) and \(x_i=X_i/H\). The projection formula gives
\(1-x^\top K^{-1}x=Z_J^2/H^2>0\). In the Klein chart \(B\) is
the unit edge Gram. For a random isotropic linear orientation,
the expected squared sum of the edge signs at this vertex is
\[
 A_I=\frac2\pi\sum_{i,j\in I}\arcsin B_{ij}
 \ \ge\ \frac2\pi{\bf1}^\top B{\bf1}
       +\left(1-\frac2\pi\right)\left(\sum_{i\in I}b_i-2r\right). \tag{2}
\]
Indeed two signs disagree with probability \(\arccos(B_{ij})/\pi\).
The positive Taylor coefficients beyond the linear term sum to
\(\pi/2-1\), so (1) applies even at endpoint correlations. The
linear term is nonnegative and can be retained independently.
The second term has no factor \(Z_J^2/H^2\).

The local estimate includes equality \(x^\top K^{-1}x=1\)
whenever all projected directions are defined. It does not require
moving the common centre to infinity. In fact an interior centre
in a fixed compact chamber satisfies
\(\sigma\ge\operatorname{sech}^2\!\operatorname{diam}(P)\) at total
mass one, by bounding each \(H\) by \(\sqrt{\delta}\cosh\operatorname{diam}(P)\).
An external ideal point need not preserve the wall-height signs.

For a generic linear orientation with \(a\) ascending edges at
a vertex, the number of incident polygons with an extremum there
is \(\binom a2+\binom{m-a}2\). Each polygon has two extrema.
Consequently \(\sum_{p\in P_J} A_I=8 f_2(P_J)-m(m-2)f_0(P_J)\).
Use the full vertex \(K\) to choose the charges once. All diagonal
conditions pass to principal submatrices. They may be checked
one spherical component at a time.

Let \(A_i,P_i\) bound the absolute row sums of \(K^{-1},K\)
respectively from above. A symmetric matrix is bounded in PSD
order by the diagonal of its absolute row sums, by diagonal
dominance. Thus \(d_i\le1/A_i\) ensures \(D\preceq K\) by
inversion. In the unsquared case also impose \(d_i\le r/P_i\).
Use \(r=1,1/4\) in that case. For the squared case take \(r=1/4\)
and impose \(d_i\le1/2\). The program takes the smaller cap rounded
down to a multiple of \(10^{-4}\). For the wall Gram \(G\) and
\(C=G^{-1}\), the absolute entries of \(K^{-1}\) are
\(|G_{ij}|\sqrt{C_{ii}C_{jj}}\). The bounds use the
[outward enclosures](compact_angular_dual.md) on these factors
and on \(K\). The pooled dihedral takes \(d_i=0\) on both axes
at every label.

## Applying the same inequality to all supports

Use the [walk weights](compact_angular_walks.md) \(w_J\) and
[weighted counts](compact_angular_weighted.md) \(V_m,S_{m,2}\).
Suppress their common normalization. Write \(h_i=H^2-X_i^2\)
and define
\[
 L_m=8S_{m,2}-m(m-2)V_m,\qquad
 R_m=\sum_{p,J:\,|J|=n-m}w_J\sum_{i\notin J} b_i ,
\]
where \(J\) uses only incident walls at \(p\). Take \(S_{1,2}=0\)
and put \(U=\sum_{m=1}^n mV_m=\sum_{p,i} h_i\).
For a selection \(S\subseteq\{1,\ldots,n\}\), sum (2) with
weights \(w_J\). The rows have the form
\[
 \sum_{m\in S} L_m \ \ge\
 \frac7{11}Y_S+\frac{57}{157}\sum_{m\in S}(R_m-2rV_m).           \tag{3}
\]
Here \(Y_S\) bounds the weighted sum of \({\bf1}^\top B{\bf1}\)
from below. Both parts of the arcsine series are separately
nonnegative before estimation, by the Schur product theorem.
Thus \(7/11<2/\pi<100/157\) justifies (3) even for a negative
charge sum.

Let \(N=97(n-1)/72\). Write \(R_*=\sum_{p,i}b_i h_i\).
Use three selections.

| Supports | Sum of \(R_m\) | \(Y_S\) |
|---|---|---|
| Empty only | \(R_n\) | \(0\) |
| Nonempty only | \(R_*-R_n\) | \((U-n\sigma)/N\) |
| All | \(R_*\) | \(n\sigma+(U-2n\sigma)/N\) |

Indeed \(V_n=\sigma\) and \(R_n\) counts each component \(T\)
with charge \(\sum_{i\in T}b_i\) on the ordinary vertex census.
For all supports, \(\sum_{J:\,i\notin J}w_J=h_i\), giving
\(R_*\) from occurrence masses minus squared direction heights.
A zero-dimensional face has no released direction and contributes
nothing. In odd dimension omit the empty-only row when
\((57/157)(n-2)r\le1\), since \(b_i\le r\) and parity already
gives \(L_n\ge\sigma\).

To verify the last column, Cauchy gives
\(B\succeq Z_J^2\operatorname{diag}(h_i^{-1/2})K
\operatorname{diag}(h_i^{-1/2})\) on the released indices.
Since \(K\) is entrywise nonnegative we can keep just the
diagonal. Fix one direction \(i\) and write \(h=h_i\).
The nonempty supports avoiding \(i\) have total weight
\(h-\delta\). Each is connected in the forest remaining on
deleting \(i\). For such supports put
\[
 F=\sum_J w_J(Z_J^2-\delta)
   =\sum_{\varnothing\ne K\subseteq J} w_K w_J ,
\]
where the second sum runs over pairs. We show \(F\ge(h-\delta)^2/N\).

On a path of rank \(s\) the supports are intervals. Let \(l_u,r_u\)
sum the weights of intervals starting and ending at \(u\), respectively.
Two intervals sharing an endpoint on the same side are comparable
by inclusion. Distinct intervals cannot share both endpoints.
Thus their contribution to \(F\) is at least
\(\frac12\sum_u(l_u^2+r_u^2)\), hence at least their squared total
weight divided by \(s\).

In a spherical fork of rank \(s\), remove a one-node arm. Supports
avoiding it use the path denominator \(s-1\). The others consist
of that leaf alone, of weight \(z\), or of the leaf plus an interval
through the branch point, of total weight \(W\). The shorter
remaining arm has at most two nodes by the spherical classification.
There are \(k\le3\) possible left endpoints and \(s-k\) right endpoints.
The same argument gives
\[
 z^2+zW+\frac{W^2}{A}\ge\frac{(z+W)^2}{A},
 \qquad A=\frac{2k(s-k)}s\ge2 .
\]
Here each side has at least two choices, and every nontrivial
support in this group contains the leaf. Combine the two groups
by Cauchy. Their joint denominator satisfies
\[
 \frac{s-1+A}{s}=1+\frac{2k-1}{s}-\frac{2k^2}{s^2}
 \le 1+\frac{(2k-1)^2}{8k^2}\le\frac{97}{72}.
\]
Another Cauchy inequality across components gives the claimed
denominator \(N\). Consequently
\[
   \sum_{J\ne\varnothing,\,i\notin J} w_J Z_J^2
      \ge \delta(h-\delta)+(h-\delta)^2/N
      \ge h(h-\delta)/N .
\]
For all supports add \(\delta^2\) to the first lower bound,
obtaining at least \(h\delta+h(h-2\delta)/N\). Divide by \(h\)
and sum over the directions at every vertex.

The control checks the two matrix comparisons by exact Schur
complements after clearing the diagonal square roots. It measures
the walk weights by inversion on the supporting faces, checks the
two linear estimates direction by direction, and compares the
nonempty charge with the difference of the column sums before
evaluating the rows. Proper faces can contribute as the ordinary
mass tends to zero, but this does not give a positive uniform
lower bound on \(\sigma\).
