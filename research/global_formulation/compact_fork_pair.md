# No second attachment at either short leaf of a marked \(D_9\) end

Under the [marked reductions](compact_d9_opening_rows.md), the second
closer of a \(D_9\) diameter endpoint is either perpendicular to the
retained diagram, or attaches simply at node 3, the long tip of
the retained \(D_7\). **The two fork attachments are impossible
at every distance.** Here the first two edges are numbered 1 and 2
from the long tip of \(D_9\). We use one diameter pair and no facet
count assumption. The claim is conditional on the geometric inputs
linked below and awaits independent author review.

Suppose the second closer \(W_2\) attaches to leaf \(j\). The
[first leaf comparison](compact_fork_leaf_circuit.md) gives
\(g=-W_2\cdot n_2>1.02\). With its notation put
\(w=\tanh(L_2/2)\), \(t=\tanh L_1\), \(s=\sqrt{1-t^2}\).
The [hub and leaf proof](compact_high_second_hub.md) gives
\[
 .869<w\le X_2<.917,\qquad X_j\le J(w):=(1+\sqrt2)w/3<.738.
\]
Indeed \(\cosh L_2=\sqrt8(2g+.5)\).
The other leaf \(k\) satisfies
\(X_k\le(\sqrt2\cdot.869+\sqrt{7(1-.869^2)})/3<.85\), by
projecting its unit direction along \(d_2\) and using \(\|H\|<1\).

The first two closers have contact
\[
 -W_1\cdot W_2=\frac{2w}{\sqrt8(1-w^2)}
       \frac{t-t_0(w)}{s},\qquad t_0(w)=\frac{1+w^2}{2\sqrt2 w}.
\]
It is nonnegative. Using \(t\le\sqrt{79/128}\), \(s\ge7/\sqrt{128}\)
and \(w\le.917\) in the three factors gives an upper bound below
.4996. Hence it is zero, and \(.7097<t=t_0(w)<.7142\).

## Retained contacts at leaf \(j\)

Write \(T=h p+Z\) for the closer there and \(a=-T\cdot n_j\).
Use the [full retained path calculation](compact_fork_leaf_circuit.md#the-same-leaf-must-have-height-greater-than-70).
The edge comparison is \(X_j\ge\sqrt{(C-1)/(C+1)}\) with
\[
 C=\cosh L_j=\frac{(9/2)a+v}{(3/\sqrt2)\sqrt{1-B}},
 \qquad v=C_{ji}\beta_i,
\]
where \(C_{ji}\) denotes the old inverse Gram entry at the sole
retained contact \(i\), of magnitude \(\beta_i\). In its absence
\(v=B=0\). Each row below gives \(X_j>J(.917)\).

| Retained bond | lower \(a\) | lower \(v\) | \(B\) |
|---|---:|---:|---:|
| double at 1 or \(k\) | \(1/2\) | \(1/\sqrt2\) | \(8/9\) |
| simple at 2 or 7 | \(1/\sqrt2\) | \(1\) | \(7/9\) |
| simple at \(k\), released order at least five or disjoint | \(\cos(\pi/5)\) | \(7/4\) | \(4/9\) |
| simple at 1 and \(a\ge1.1\) | \(1.1\) | \(1/2\) | \(4/9\) |

If \(T\) attaches simply to \(k\) and \(a=1/\sqrt2\), deleting
\(k\) instead gives a spherical \(B_9\). Projection of an interior
point as in the hub proof shows \(T\) closes that edge too.
At \(k\), the first row now has \(v=7/(2\sqrt2)\), giving
\(X_k>.8600\), impossible.

For the remaining simple attachment at 1 the affine obstruction
excludes order four, so \(\cos(\pi/5)\le a<1.1\). Here
\[
 -W_1\cdot T=\frac{t\sqrt{4.5a^2+a-.5}-(a+1)/\sqrt2}{s}
          \in(0,1/2).
\]
This follows at the lower and upper endpoints of \(a,t\). The
numerator increases since the radical has derivative greater than
\(3/\sqrt2\), and is positive already at the lower endpoints.

## No retained contact at \(j\)

Now \(A=3a/\sqrt2,\ h=\sqrt{A^2-1}\) and set
\(D(a,t)=(th-a/\sqrt2)/s=-W_1\cdot T\).
Orders four and six are affine. At order five \(1/2<D<1/\sqrt2\).
For all finite orders from seven on, the
[ridge comparison](compact_d9_second_bond_gap.md) gives
\(F(T)\le\sin(\pi/7)/\sqrt5\), and \(X_j=(h-F(T))/A>J(.917)\).
For \(a\ge1.15\) use \(F(T)\le.42\) with the same conclusion.
In both comparisons \((h-M)/A\) increases with \(a\) for fixed
\(M\ge0\).

Finally let \(1<a<1.15\). Here
\(\cos(\pi/5)<D<1.12\) by the endpoints, since \(D\) increases in
both variables. If \(D<1\), the ridge of \(W_1,T\) gives
\(F(T)<.263\), again impossible even at \(a=1\). Equality \(D=1\)
is parabolic. For \(D>1\) the future unit vector
\((D T+W_1)/\sqrt{D^2-1}\) belongs to the chamber. Its products with
\(T,W_1\) are zero and negative, and all other products are
nonpositive. The same diameter comparison gives
\[
 h-AJ(w)\le F(T)\le f(D):=\sqrt{1-D^{-2}} .
\]
Cover \(w\) by \([l,u]=[.869,.910],[.910,.917]\). The difference
\(h-AJ(u)-f(D(a,t_0(l)))\) is strictly decreasing in \(a\)
where \(D(a,t_0(l))>1\). Indeed the derivative of the first two
terms is below 1 using \(h'\le4.5/\sqrt{3.5}\) and \(J(u)\ge J(.869)\).
The derivative of \(D\) exceeds .79, and
\(.79 f'(D)\ge .79/(1.12^3 f(1.12))>1\).
At \(a=1.15\) the differences still exceed .007 and .027 respectively.
This proves the contradiction and exhausts the two leaves.

The [directed arithmetic checker](../../scripts/check_compact_fork_pair.py)
verifies the end values and the estimates in the high second-axis proof.
The proof does not depend on exploratory interval scans.
