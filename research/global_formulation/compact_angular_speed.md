# Two incident edge lengths in every long polygon

For an edge of length \(L_i\) put \(t_i=\tanh L_i\). At a
corner of a two-face let \(\theta\) denote the interior angle
and \(k=\cos\theta\). Two simple bounds are
\[
 t_i^2+t_j^2\ge
 \begin{cases}
  1+k^2 & \text{at least five sides},\\
  2k & \text{four sides}.
 \end{cases}                                                   \tag{1}
\]
The same \(t_i\) occurs in all \(n-1\) polygons through that edge.
This is useful, for instance, when a large number of right corners
cannot all borrow the longest edges.

## Proof in the plane

Let \(p\) be the common endpoint and \(e_i,e_j\) the two unit
tangent directions. Write \(a_i=(e_j-ke_i)/\sin\theta\)
for the inward perpendicular to \(e_i\), and define \(a_j\)
in the same way. At the other end of edge \(i\) the angle has
cosine \(k_i\) and sine \(s_i\). The outward unit normal of
the next side is
\[
 n_i=s_i(\sinh L_i\,p+\cosh L_i\, e_i)+k_i a_i .
\]
In a polygon with at least four sides this side and the one
with outward normal \(-a_j\) are nonconsecutive. Their supporting
lines are disjoint. Indeed after projecting off the retaining
walls, a positive definite pair would give a spherical set of
walls and hence a common point. Parallelism would give a singular
positive semidefinite Gram, impossible in a compact chamber.
Consequently
\[
                  s_i\sin\theta\cosh L_i\ge1+k k_i .
\]
Interchange \(i,j\) for the other inequality. Expanding
\(-n_i\cdot n_j\) and using \(a_i\cdot a_j=-k\) gives
\[
 s_i s_j(\sinh L_i\sinh L_j-k\cosh L_i\cosh L_j)
                   \ge -n_i\cdot n_j + k_i+k_j+k k_i k_j.
\]
For at least five sides the two new sides are nonconsecutive,
so \(-n_i\cdot n_j\ge1\). For a quadrilateral it is the cosine
of the opposite corner. All cosines are nonnegative. In particular
\(t_i t_j\ge k\). For the longer polygons we have
\(t_i t_j-k\ge\sqrt{(1-t_i^2)(1-t_j^2)}\). Squaring gives
\(t_i^2+t_j^2\ge1-k^2+2k t_i t_j\), which proves (1).

## An improvement on quadrilaterals

Use a lower bound \(0<d\le1/2\) on the sum of the four cosines.
The [short-face comparisons](compact_angular_model.md) allow
\(d=1/2\) when there is an ambient bond between consecutive sides,
and \(d=1/8\) otherwise. For a corner with \(k<d\), the preceding
calculation gives
\[
 v-k\ge (d-k)\sqrt{1-w+v^2},\quad
       v=t_i t_j,\quad w=t_i^2+t_j^2,\quad k\le v\le w/2 .
\]
Thus \(w\ge1+v^2-(v-k)^2/(d-k)^2\). The right side is concave
in \(v\). At its first endpoint it is \(1+k^2\). At the other
endpoint the condition becomes \(w/2-k\ge(d-k)(1-w/2)\).
It follows that
\[
 t_i^2+t_j^2\ge b_d(k),\qquad b_d(k)=
   \begin{cases}
   2d/(1+d-k)& k<d,\\
   2k & k\ge d .
   \end{cases}                                                 \tag{2}
\]
Here \(2d/(1+d-k)\le1\). The bound is increasing in the corner
cosine and the threshold \(d\). Charge the weaker bound to all
vertex masses \(H^2\). Add the difference for bonded
quadrilaterals on their common polygon mass \(Z^2\le H^2\).
In each class of retaining walls the latter weights sum to four
times the total weight of the bonded quadrilaterals.

## Upper bounds from the two ends of the edge

Use \(r=X^2/H^2,\ s=Y^2/H^2\) with \(Y\) the height at the
reverse end in the [two-edge comparison](compact_angular_turn.md).
In its notation \(x=\sqrt r,\ y=\sqrt{s/(1-r+s)}\) and
\(t=(x+y)/(1+xy)\). The function \(t^2\) is jointly concave
in \(r,s\). Here are the additional details for the square.

Write \(p_0=1+xy,\ d_0=1-x^2\),
\(D=\operatorname{diag}(1-r,s)\). Let \(A,B,C\) be the entries
of the positive matrix \(-4D\nabla^2 t D/(1-t^2)\) computed
in the two-edge comparison. Thus
\[
 C=y(1+y^2+2y/x),\quad B=y(1+y^2+2ty),\quad
 A=C+d_0(1+2xy)/x^3.
\]
On the interior,
\[
 K=\frac{-2D\nabla^2(t^2)D}{t(1-t^2)}
 =\begin{pmatrix}A&C\\C&B\end{pmatrix}
 -\frac{1-t^2}{t}
   \binom{1/x+y}{y}\begin{pmatrix}1/x+y&y\end{pmatrix}.
\]
Its last diagonal entry is positive since \(t\ge y\). Using
\(C-B=2y^2d_0/(x p_0)\) and \(xC-d_0 y^2=y(x+y)p_0\), expansion
gives
\[
 \frac{p_0 x^3}{d_0 y}\det K =
    2xy+(2+4xy)y^2+2(1+3xy)ty-\frac{4xy^3d_0}{p_0}\ge0.
\]
Continuity suffices on the boundary. For rational \(x,y\) in
\((0,1)\), the tangent is a rational bound
\[
 H^2t^2\le a H^2+b X^2+cY^2,\qquad
 b=\frac{t(1-t^2)(1/x+y)}{1-r},\quad c=\frac{t(1-t^2)y}{s},
 \quad a=t^2-br-cs .
\]
We can round all three coefficients up. The direct bounds
\(X^2\le H^2 t^2\le H^2 t\le H^2\) are used as well.

## Common incidences

Keep all the [polygon size constraints](compact_angular_sizes.md).
At each oriented edge record \(H^2t_i^2\) with the original
component and mark. At each corner record the sum of its two
edge observations and also the sum of their reverse squares
\(Y_i^2+Y_j^2\), using the same polygon size classes as before.
The two \(X\)-squares sum to \(b+2c\) in the notation of that
partition. Apply the preceding tangent to each edge and add.
Reversal interchanges the \(X\) and \(Y\) totals for each
retaining component count and polygon size.

On internal pairs both observations have compulsory marginals
from the individual marks. For pairs from different components
we first count ordered pairs by the two degrees. Each mark of
type \(T\) occurs \(n-|T|\) times as the first. Summing both
orders supplies the two observations at an unordered corner.
The [matching table](compact_angular_matching.md) gives lower
bounds for each marked sum of \(H^2t_i^2\) from the lengths of
its possible edges. On a triangle the reverse square on \(hi\)
is \(Z_i-Z_{hi}\) in the squared-height notation of the
[simplex groups](compact_angular_groups.md). Grouping by the
label at the corner gives the marginal for the reverse squares
and a lower bound on the two length terms there. All 26 feature
potentials stay free. No cut on the number of polygon sides or
on the lengths has been made.
