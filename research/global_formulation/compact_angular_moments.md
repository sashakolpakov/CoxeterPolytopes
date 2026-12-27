# First moments and second moments on the same edge

Use all the [direction comparisons](compact_angular_directions.md)
and the same family of components and groups. At the vertex of
height \(H\), write \(X\) for the height of the outgoing unit
dual, \(Y\) for that of the reverse dual, \(J\) for the opposite
vertex height, and put
\[
      m=H^2,\quad x=X^2,\quad y=Y^2,\quad z=m-x=J^2-y,
      \qquad A=HX,\quad B=JY,\quad t=\tanh L .
\]
Weights always use the common divisor \(M=\sum H^2\).
The normalized height \(X/H\) has first moment \(A\) and
second moment \(x\) under weight \(m\).

## One identity

Resolving the centre along the edge gives
\[
              Y=H\sinh L-X\cosh L,\qquad
              (tH-X)^2=(1-t^2)y .
\]
In particular
\[
     2A=tm+x/t-(1/t-t)y,\qquad A+B=t(m+y).                     \tag{1}
\]
Both identities use the two distances to the **same** foot.
They permit simple linear bounds even if the length is
known only through \(0\le l\le t\le u\le1\), \(u>0\).
First \(A\ge x/u\). Also
\[
 \begin{split}
 2A&\le um+x/u-(1/u-u)y,\\
 2A&\ge lm+(2/u-l/u^2)x-(1/l-l)y \qquad(l>0).
 \end{split}                                                   \tag{2}
\]
Indeed \(r=X/H\le t\), and \(y/m=(t-r)^2/(1-t^2)\).
Replacing \(t\) by \(u\) increases the last ratio, giving the
first line by expansion, with the endpoint \(u=1\) obtained by
continuity after multiplication. For the second line use
\[
 (1-l^2)y/m\ \ge\ (l-r)_+^2
     \ \ge\ l^2-2lr+(2l/u-l^2/u^2)r^2 .
\]
At \(r\le l\) the quadratic coefficient on the right is at
most one. At \(l\le r\le u\) the right side is nonpositive by
convexity and its values at the two ends. A third lower
bound follows by subtracting the upper bound on \(B\)
from \(l(m+y)\) using (1).

On edges on no triangle use all compatible matches of the
[two endpoint lists](compact_angular_common.md) when the
exchanged walls meet. Take the interval hull over the surviving
partners for each row. Require the [reversal inequalities](compact_angular_transport.md)
with these partner lists, including zero weight for an empty
list. On a dotted exchange keep \(u=1\). On a simplex of
dimension at least two use the interval from its common
inverse Gram. The [same moment images](compact_angular_images.md)
give the intervals for \(z,x,y\). Round according to the sign
of each term. Each possible occurrence contributes to the
upper bound, since the upper price dominates the nonnegative
\(A\). An ambiguous occurrence can be ignored for a lower
bound for the same reason. Apply the corresponding lower and
upper bounds to \(mt\) and \(mt^2\) as well.

## A matrix that includes the vertex height

At every old component \(T\), put \(g=\sum H f\) for its
vector of wall heights \(f\), with the common normalization
understood. Use the same \(m_T,Q_T\) as in the
[component calculation](compact_angular_model.md). The matrix
\[
                \begin{pmatrix}m_T&g^\top\\g&Q_T\end{pmatrix}
\]
is a sum of positive semidefinite matrices of order \(|T|+1\).
If \(v_i=C_{i,*}/\sqrt{C_{ii}}\), then \(\sum A_i=v_i g\).
The code allows the first factor \(H\) in \(g\) to be decreased
to any value in \([\varepsilon H,H]\) with
\(\varepsilon=1-10^{-10}\). This preserves positive
semidefiniteness, by adding the missing nonnegative square to
the first entry. The original chamber can use \(H\) itself.
This freedom lets the regression use rational brackets for
square roots in its quadratic field. Use the lower bound on
\(v_i g\) and the upper bound on \(v_i g/\varepsilon\).
For the pooled dihedrals take the corresponding first moments
of \(X_i/H\) directly with the same permitted factor.

The LP imposes the following scalar consequences before summing
over the old rooted components. Use \(0\le X_i\le H\),
\(X_i/H\le t_i\) and the two nonnegative squares of
\(X_i-sH\) and \(Ht_i-sH\) at rational \(s\). For each wall
use \(H f_k\ge X_i f_k\), decreasing the right side by the
permitted factor for a decreased first moment. Finally the
sum of the \(X_i\) in one component is at most
\(R\sqrt{e}\), where \(R=|\sum_i U_i|\) and \(e\) is the
energy of the centre in that component. Thus
\(2\sum_i A_i\le R(sm+e/s)\).
The matrix version also uses the whole matrix above.

## Entire additional components are required

At an edge releasing root \(i\) of type \(T\), let \(b_D\)
be a lower bound on the number of **other** copies of \(D\)
at the vertex. On a singleton exchange the unmatched branches
at the reverse root give this bound. Take its minimum over the
partners in a row. When a reverse entry has just one partner,
the excess over this minimum can be added with the reverse
\(z,y\) observations in place of the original \(z,x\).
On a larger simplex, every other compulsory marked component
gives a copy. A retaining component touching only the missing
side \(h\) is an additional unmarked copy. Bound the number
of these from below by the number touching \(h\) minus the
sum over other sides \(j\) of the numbers touching both \(h,j\),
truncated at zero. These multiplicities are visible in the
[deletion margins](compact_angular_branches.md), since one can
delete a third side.

If the orbit of \(i\) has \(r\) nodes, the sums of \(b_D m\)
and \(b_D x\) over these marked occurrences are at most \(r\)
times the ordered pair mass \(p_{TD}\) and first component
energy \(v_{TD}\), respectively, summed over component counts.
This uses \(X_i^2\le e_T\) at a single occurrence. Distinct
copies of the same type are counted in order. Every edge has
a unique group, so the two demands are added without
duplication. The same 26 feature potentials remain free.


## Control

The [control](../../scripts/run_compact_angular_moments.py) obtains
\(t^2\) directly from the two vertices and uses rational brackets
for each \(t\). It resets the first moment of \(t\) and the
paired losses before checking all rows exactly. Earlier controls
could use the minimum of the tangent upper bounds for the first
moment. That choice can exceed the square root of the measured
second moment. The actual-polytope lift above uses the exact \(t\).
