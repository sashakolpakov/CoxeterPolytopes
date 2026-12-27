# Keeping the angle and both edge lengths together

This is the uniform lift for the [joint angle calculation](compact_joint_angles.py),
pending independent review. It extends the fixed-dimensional
[terminal LP and SDP](compact_terminal_distances.md#checking-the-lp-and-sdp)
in dimensions nine and ten. The lower certificate \(9/10\) still
applies. An exclusion via the energy objective requires a lower
certificate of **one**.

## Geometry and scope

Choose a strict interior point and one farthest vertex \(p\). Use
[one vector \(x\)](compact_projection.md#one-point-one-energy-budget).
At \(p\), let \(U_i\) be the unit dual of the old normal \(n_i\).
Write the actual unit wall at the far end of edge \(i\) as
\[
   \ell_i c_i=t_i p-U_i-R_i,\qquad R_i\perp U_i,\qquad
   h_i=\sqrt{1-t_i^2},\qquad \ell_i^2=h_i^2+|R_i|^2 .
\]
Here \(t_i=\tanh L_i\) and \(w_i=\tanh(L_i/2)\), so
\(t_i=2w_i/(1+w_i^2)\) and \(h_i=(1-w_i^2)/(1+w_i^2)\).
An occurrence with edge lengths arbitrarily large is admitted.
Every comparison below holds separately on the same occurrence.
Taking expectations gives the rows on the parent moments. All 26
feature coordinates remain present.

Use every rank bin in the parent. By the proposed
[component reduction](compact_small_side.md), put zero mass on
triples and on pairs with smaller rank at least three. On a
singleton, \(R_1=0\), so \(Z_1=T_1\) and the scale is \(h_1\).
For a dihedral, including \(A_2\) and \(B_2\), the two opposite
walls coincide. Put its distinctness indicator equal to zero.
These are conditions at the chosen vertex only. No chamber of
higher dimension is assumed to inherit them. To use the two
fixed-dimensional exclusions one would still use the
[least-dimension reduction](compact_projection.md#scope), including
the flag cases in dimensions eleven and twelve.

For a connected \(B_n\) or \(D_n\), \(n=9,10\), use the prefix
realization numbered from the simple end. Take positions \(1,\ldots,n\)
in type \(B\), and \(1,\ldots,n-2\) in type \(D\), so
\(U_i\cdot U_j=\sqrt{i/j}\) for \(i<j\).
For the [first wall](compact_terminal_distances.md#the-long-end-of-a-chain-or-fork)
we have \(R_1=0\) or \(R_1=r e_2\) with
\(r=1/(2\gamma+1)\le\sqrt2-1\) and \(\gamma\ge1/\sqrt2\).
Thus \(|R_1|^2\le(3/5)R_1\cdot U_2\).
Include the [five-position comparison](compact_terminal_distances.md#five-positions-with-exact-propagation)
and the [two-threshold comparison](compact_terminal_distances.md#separating-a-trial-point-by-two-time-thresholds)
for positions 1 and 3 and for positions 1 and 2. The latter uses
the first gap and \(x=.809,y=.887,T=.839,U=.91,w=1\). The
[coefficient generator](../../scripts/check_compact_time_rectangle.py)
checks the strict rectangle condition before returning a row.

## Six successive positions

For each interval of six consecutive positions starting at \(s\) impose
\[
 \sum_{i=s}^{s+5}|R_i|^2+
 \sum_{i=s}^{s+4}\left(t_i t_{i+1}-\sqrt{i/(i+1)}
                 +2(1-\delta_{i,i+1})\right)\ge e .
\]
Here \(\delta\) denotes distinctness. Use \(e=1/500\) throughout,
raised to \(1/200\) for starts 2 and 3. The [proof by intervals](../../scripts/check_compact_stem_intervals.py)
has a single real parameter \(t_s^2\) in \([0,1]\).
The following explains the full cover.

As in the five-position argument, the residual has nonnegative
coefficients on the retained old normals. The full spatial part
\(U_j+R_j\) has nonnegative products with every old normal. Thus
\((U_i+R_i)\cdot(U_j+R_j)\ge U_i\cdot U_j\). Distinct walls
give a nonnegative adjacent term, and a repeated wall gives a term
greater than one. A nonzero residual requires a retained contact of
magnitude at least \(\ell_i/2\), so \(h_i^2\le3|R_i|^2\).
If the displayed sum were below \(e\), all adjacent walls would be
distinct and
\[
    K_{i,i+1}\le t_i t_{i+1}<K_{i,i+1}+e,\qquad |R_i|^2<e .
\]
Propagate these bounds by squaring and interval division. Whenever
both squared times are at most \(1-3e\), both residuals vanish and
\(h_i h_{i+1}\ge 3e>2e\). Thus the unit contact is below a half
and the product equals \(K_{i,i+1}\). This sharpens the intervals
in either direction. All divisions use positive denominators, or
the trivial upper bound one when a lower endpoint is zero.

Write \([a,b],[c,d]\) for two squared time intervals with
\(b,d<1\). Let \(p,q\) bound the corresponding squared residuals,
using zero whenever the preceding criterion permits it. For
\(K_{ij}\in[k,k']\), a positive numerator below gives a lower
bound for the unit contact, and so rules out a repetition.
\[
 \frac{\sqrt{ac}-k'-\sqrt p-\sqrt q-\sqrt{pq}}
      {\sqrt{(1-a+p)(1-c+q)}}\le -c_i\cdot c_j\le
 \frac{\sqrt{bd}-k}{\sqrt{(1-b)(1-d)}} .
\]
Use Cauchy's inequality on the left and the spatial product bound
on the right. Reject only inside gaps, keeping every finite label
through 32 and the entire interval \([\cos(\pi/33),\infty)\).
Otherwise bisect the original interval. The [five start positions](../../results/compact_stemcover2_20261223.json)
and the [two sharper checks](../../results/compact_stemcover4_20261223.json)
all terminated with no surviving subinterval. The earlier
[five-position trial](../../results/compact_stemcover1_failure_20261223.json)
and the [larger uniform price](../../results/compact_stemcover3_failure_20261223.json)
left open intervals and supply no bounds.

## The conditional Gram matrices

Use **every** pair \(i,j=i+2\) along either full-rank prefix.
Take zero contributions for all other diagrams. This leaves every
other parent constraint in place. Split the occurrences for each
pair into eight parts.

* If \(R_i\ne0\), use the first part. If \(R_i=0\) but \(R_j\ne0\),
  use the second. Charge the integral of \(h_i^2\) on the first
  part against three times the parent moment of \(|R_i|^2\).
  Use \(j\) on the second.
* Otherwise \(R_i=R_j=0\). The opposites are distinct since their
  spatial directions differ. The five finite classes have labels
  2 through 6. The final class covers every larger label and all
  dotted contacts. In each class
  \[
              t_i t_j-K_{ij}=\gamma h_i h_j ,
                  \quad \gamma=-c_i\cdot c_j .
  \]

For each part integrate products of the five functions
\(1,t,h,t^2,th\) at the first edge with these five functions at
the second. These 25 entries are nonnegative. They specify the
Gram matrix of the nine products from \((1,t_i,h_i)\) and
\((1,t_j,h_j)\) using \(h^2=1-t^2\). Each occurrence adds an
outer product. No rank assumption is needed.

For \(k\le K_{ij}\le k'\) and \(a\le\gamma\le b\) use
\[
  A=t_i t_j-k-a h_i h_j,\qquad
  B=k'+b h_i h_j-t_i t_j.
\]
Both are nonnegative on the indicated part. Omit \(B\) on the
unbounded part. The [angle enclosures](compact_label_moments.py)
are rational, with a lower enclosure for \(\cos(\pi/7)\) on the
tail. Put
\[
 P(t,h)=\begin{pmatrix}1+h&t\\t&1-h\end{pmatrix}
       =\frac{2}{1+w^2}\begin{pmatrix}1\\w\end{pmatrix}
                        \begin{pmatrix}1&w\end{pmatrix}.
\]
Integrate \(A(P_i\otimes P_j)\) and \(B(P_i\otimes P_j)\).
These positive semidefinite matrices have order four. All entries
use only the same 25 moments. The scalar relaxation keeps the
diagonals of every matrix and all nonnegativity conditions.

On summing the eight parts match their mass, \(t_i t_j\) and all
one-edge moments to the original arrays. Indeed \(h=1-2Y\) and
\(th=t-4w^3/(1+w^2)^2\) pointwise. The scalar formulation carries
the additional third moment wherever needed. For the mixed
moments put \(u_k=t_j w_i^k/(1+w_i^2)^2\). The identities
\[
  h_i t_j=2(u_0+u_2)-t_j,\quad
  t_i^2t_j=4u_2,\quad t_i h_i t_j=4u_1-t_it_j
\]
also hold with the edges exchanged. In particular an edge that
occurs in several pairs must have the same time moments in
every pair. The [driver](../../scripts/run_compact_joint_angles.py)
checks these identities at unequal times, tests each part and
replays the inherited scalar lower certificate on the frozen input.
Its local examples test formulas only.

## What the matrix adds

Suppose the two marginal triples \((1,t,h)\) each have
second moments from two distinct prescribed points on the unit
semicircle, with both parent transverse diagonals zero. Then every
positive semidefinite extension of the above system must come from
a nonnegative table on the four possible pairs, with the stated
angle enclosures.

To see this, each marginal Gram has a null vector given by the line
through its two points. For each part the same linear form \(f\)
has zero square integral, by positivity. Since
\(\int f^2=\int f^2(t_j^2+h_j^2)\), both \(ft_j,fh_j\) are null
vectors in its order-nine Gram as well. Do the same in the other
coordinate. Thus the range lies in the tensor product of the two
planes spanned by the respective pairs of point vectors. On one
plane the only symmetric second moments satisfying the circle
identity are combinations of the two point squares. Indeed the
cross term in this identity is \(1-t_1t_2-h_1h_2>0\).
The product entries are symmetric separately in each coordinate,
and the circle identities hold even after multiplying by a square
in the other coordinate. Applying this argument twice leaves
exactly the four point squares. Their coefficients are nonnegative
by testing with dual basis vectors. The first two parts must be
zero since both \(h\)'s are positive at all four points.
Finally the two vectors \((1,w)\) at each end are independent.
Testing each order-four matrix in the corresponding tensor dual
basis therefore imposes the angle bounds **at each occupied pair**.
This conclusion concerns these special marginal data. It gives no
rank recovery for arbitrary solutions.

The [exact diagnostic](../../scripts/check_compact_spread_times.py)
gives two such marginal laws at positions 3 and 5 in both ranks.
For the smaller time at position 3 the required contact would be
in \((.574,.576)\) or \((.884,.886)\), according to the time at
position 5. The [exact enclosures](../../results/compact_shiftband1_20261223.json)
lie strictly between labels 3 and 4 or 6 and 7. Both possibilities
are forbidden, contradicting the positive mass of this time.
Thus the old mixed assignment cannot extend, even though it passes
the rectangular tests. Other moment assignments may still exist.
