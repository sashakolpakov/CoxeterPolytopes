# Edge lengths at a connected vertex

Here is a small LP test on the [common heights](compact_angular_model.md).
It forces some vertex diagram to be disconnected in every dimension
\(n\ge9\). It also bounds the total weight of each connected type by
the weight available at possible opposite ends. The
[implementation](compact_angular_connected.py) adds rows in dimensions
nine and ten, with eight as a control. These are proposed constraints
pending independent review. They leave all 26 dual features free.

## Three lengths at a time

Write \(H=-z\cdot p\), \(X_i=-z\cdot U_i\) for the height of a vertex
and the height of its outward unit dual in direction \(i\). The
opposite end of the edge is \(q=p\cosh L-U_i\sinh L\). Put
\(\delta=-z^2>0\). The same interior vector is used at every vertex.
For a maximum of height over a set containing both ends,
\[
 H(p)\ge H(q)\quad\Longrightarrow\quad
 X_i(p)/H(p)\ge\tanh(L/2).
\]
Let \(R\) be the common walls. If \(s,t\) are their nonnegative
contacts with the old and new wall and \(\mu\) the contact between
those two walls, projection off \(R\) gives
\[
 \cosh L=d_i d'_h(\mu+s^\top G_R^{-1}t).
\]
Here \(d_i^2\) and \((d'_h)^2\) are the respective inverse Gram
diagonals. Indeed the two projected normals have norms \(1/d_i\)
and \(1/d'_h\), and their normalized inner product is \(-\cosh L\).

Suppose the two full vertex diagrams have the **same connected
type**. Below, numbers along paths start at 1. On \(B_n\) the
double bond is last, on \(D_n\) the fork is at \(n-2\).
Use these selected positions, scaled directions \(V_i=s_i U_i\)
and rational lower bounds \(b_i\le s_i\tanh(L/2)\).
All decimal entries are exact.

| Type | Positions | \(s_i^2\) | \(b_i\) |
|---|---|---|---|
| \(B_n\) | \(1,2,6\) | \(i\) | \(0.643,1.189,2.295\) |
| \(D_n\) | \(1,2,n-2\) | \(i\) | \(0.643,1.189,2.475\) in rank nine, last entry \(2.655\) in rank ten |
| \(A_n\) | \(2,3,4\) and their reflections | \(10i(N-i)/N,\ N=n+1\) | \(3,3.63,3.97\) and their reflections |

The deletion of any selected position determines that position up to
reflection or diagram symmetry from the retaining diagram and the
full type. The opposite price will therefore be identical.

For \(B_n\) the retained tail \(B_{n-i}\) has rank at least three.
Both exchanged walls meet its long tip by a three. Orthogonality
of the two exchanged walls would give an affine fork on this tail
with two new leaves. Its null vector has entries 1 along the tail,
\(1/\sqrt2\) at the short tip and \(1/2\) at the two leaves.
A three would give an affine triangle. Thus \(\mu\ge1/\sqrt2\).
The tip contributes \(1/2\) to the common product, and if \(i>1\)
the other path contributes at least \(1/(2i)\) by the opposite-tip
entry of the inverse \(A_{i-1}\) Gram.

For \(D_n\) at 1 and 2, the remaining \(D\) component has a unique
long tip and gives the same contribution. At the fork both singleton
leaves together contribute \(1/2\) and the path contributes at least
\(1/(2i)\). Here a zero or simple exchanged contact would make the
union simply laced. A nonspherical simply laced diagram contains an
affine subdiagram, impossible in a compact chamber. A spherical
diagram on \(n+1\) walls is impossible by positive index.
Consequently both types have \(d_i^2=(d'_h)^2=2i\) and
\[
 \cosh L\ \ge\ (1+\sqrt2)i+\mathbf1_{i>1}.
\]
The scaled duals are the prefix sums of an orthonormal basis, with
Gram \(K_{ij}=\min(i,j)\). These formulas follow by pairing with
the unit roots \((e_i-e_{i+1})/\sqrt2\) and the last root \(e_n\)
or \((e_{n-1}+e_n)/\sqrt2\), respectively.

For \(A_n\) put \(d_i^2=2i(N-i)/N=(d'_h)^2\).
The common contribution is at least
\(1/(2i)+1/(2(N-i))=1/d_i^2\).
Again \(\mu=0,1/2\) are impossible. If the exchanged label is four,
consider a retained path of rank \(r\ge4\). Attachment to opposite
tips would give the induced affine path \(3,3,4,3\), using the
two exchanged walls, one tip with its neighbor and the other tip.
Its null vector is \((1,2,3,2\sqrt2,\sqrt2)\).
Attachment to the same tip increases the common contribution by
\((r-1)/(2(r+1))\ge0.3\). Otherwise the exchanged contact is at
least \(\cos(\pi/5)>0.809\). Thus
\[
 \cosh L\ge1+0.809d_i^2,\qquad
 K_{ij}=10(\min(i,j)-ij/N).
\]
This Gram follows by removing the mean from each prefix sum and
multiplying by \(\sqrt{10}\). All the tabulated thresholds follow
by squaring at \(n=9\), since \(i(N-i)/N\) increases with \(N\)
at fixed distance from an end. For the fork use its actual index
7 or 8 in the two target dimensions. Above rank ten we use a
two-direction test at the fork instead, as described below.

## Linear certificate and the incidence bound

Let \(g=K^{-1}b\) and \(\beta=g^\top b\).
For the prefix sums the entries of \(g\) are successive drops in
the slopes from \((0,0)\) through the given data, ending with
slope zero. For \(A\) use the same construction divided by ten,
including both endpoints \((0,0),(N,0)\). Directly,
\[
 \beta_{B,D}=0.643^2+0.546^2+\frac{(b_k-1.189)^2}{k-2},\qquad
 \beta_A=\frac{2}{10}\left(3^2/2+0.63^2+0.34^2\right).
\]
Here \(k\) denotes the last selected position.

For \(B_n\) and \(A_n\), \(g\ge0\) and \(\beta>1\). At a maximum
whose tested neighbors all have the same type the LP rows
\(s_iX_i\ge b_i H\) and
\(\sum_i g_i s_i X_i\le\sqrt{\beta}H\) contradict each other
after weighting the first rows by \(g_i\). The upper row follows
from Cauchy and the tangent norm \(\sqrt{H^2-\delta}\).
First maximize among \(B_n\) vertices, assuming every vertex
connected. The retained double forces every tested neighbor to be
\(B_n\), so there are none. This also removes all labels four.
At a \(D_n\) vertex, releases 1 and \(k=n-2\) now force \(D_n\)
reversals, by the retained fork or the three retained components.
The exchanged walls must be disjoint since all meeting labels
are now two or three. Thus \(\cosh L_i>3i\).
The two heights divided by \(H\) exceed \(0.70,0.94\) respectively,
whereas \(\|U_1+2U_k\|^2=5+4/\sqrt{k}<2.58^2\) for \(k\ge7\).
Maximizing over this type eliminates it as well. This leaves
only \(A_n\), already excluded. This uses the classification of
connected finite diagrams in rank at least nine.

More locally, fix a face retained by \(B_r\), \(2\le r\le n-6\).
Every connected vertex there is \(B_n\) and the three selected
edges stay in that face. There must be at least **two** disconnected
vertices. With none, apply the maximum test. With only one, take
that vertex as the center and maximize distance over the face.
This choice is allowed by continuity and the maximum has positive
distance. If the exceptional vertex is reached at selected position
\(j\), then \(s_i X_i/H=\min(i,j)\tanh L_j/\sqrt j\).
For \(j=1,2\) this misses the threshold at 6, and for \(j=6\)
it misses the threshold at 1. Hence, in the ordinary component
counts of the [link model](compact_angular_links.md),
\[
 2M_{r,B_r}\ \le\
 \sum_{T:\, |T|<n} \#\{B_r\text{ subdiagrams in }T\}\,M_{n,T}.
\]
Each occurrence is counted once per vertex on the face.

## Summing over every vertex

For the two target dimensions \(g\ge0\) and \(\beta>1\) in
all three tests. Write \(\eta_i=g_i b_i\) and
\(\lambda_i=s_i^2 g_i/b_i\). Then
\[
 \sum_i\lambda_i X_i^2\le H^2-\delta .
\]
Indeed \(K\) is entrywise nonnegative and
\(K\,\mathrm{diag}(g_i/b_i)b=b\). Conjugation by the positive
diagonal of \(b\) gives a row-stochastic matrix. Thus the squared
operator norm of the directions weighted by \(\sqrt{g_i/b_i}\)
is at most one.

On an edge with both ends of this type, sum
\(\eta_i H^2-\lambda_iX_i^2\) over its two ends. The sum is
nonpositive. In fact \(Z^2=H^2-X_i^2\) is common, and the two
values of \(X_i^2/Z^2\) are \(\sinh^2 t,\sinh^2(L-t)\).
Convexity and the threshold give the result. At a remaining end,
the single contribution is at most \(\eta_i Z^2\).
Thus for each connected type \(T\) the LP requires
\[
 \beta_T\,m_T-e_T \ \le\
 \sum_{q\text{ outside }T}\sum_{h\text{ at }q}
    \eta^*_{T,q,h}\,(H_q^2-X_h^2).
\]
Here \(m_T,e_T\) are the original mass and tangent energy of the
type. To compute the price on the right delete \(h\) from its own
component. Its remaining components must occur in the tested
deletion of \(T\). The other components of \(q\) must fill the
remaining positions, with the right component count. Take the
largest compatible \(\eta_i\), or zero if none is possible. Each
receiving direction belongs to exactly one edge. This uses only
the existing component and direction marginals.

The control in rank eight takes 5 in place of 6 on \(B_8\), with
last threshold 2.06, takes 2.295 at the fork of \(D_8\), and
weakens the three reflected \(A_8\) thresholds to \(2.9,3.5,3.75\).
The summed inequalities only need
nonnegative \(g\), even when \(\beta\le1\). The ordinary \(B_r\)
count above starts in dimension nine. No conclusion is drawn about
a maximizing polygon, or about exclusion of either target dimension.
