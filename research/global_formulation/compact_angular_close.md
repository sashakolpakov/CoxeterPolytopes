# A lower bound on all the speeds at a vertex

Write \(t_i=\tanh L_i\) for the outgoing edges of a vertex in
dimension \(n\ge8\). Use the [unique close wall](compact_angular_unique.md)
and the [measured groups](compact_angular_network.md) of size
at least two with side labels through six. Let \(f\) be any
increasing convex function on \([0,1)\), and put \(b=f(1/2)\).
We also allow \(f(t)=\operatorname{artanh}(\min(t,13/20))\).
Choose \(9/16\le x\le1\) with \(x(n-1)\ge n/2\).

At most one of these groups is close. For its marks \(J\) the
speeds are known from the contacts. Write \(\ell_j\) for a
lower bound on each of the remaining speeds. Always take
at least \(1/2\) by uniqueness. For each measured group \(s\)
use the price
\[
 P_s=\begin{cases}
   \displaystyle\sum_{i\in J} f(t_i)+
        \sum_{j\notin J} f(\min(x,\ell_j))-nb,&s\text{ close},\\
   \displaystyle\sum_{i\in J}[f(t_i)-f(x)]_+,&s\text{ otherwise}.
 \end{cases}
\]
At \(x=1\) set the second price to zero. At each vertex
\[
                   \sum_i f(t_i)\ \ge\ nb+\sum_s P_s.          \tag{1}
\]
Indeed when a measured close group occurs, the other prices
use just the excess above \(x\) on their own marks. This
also proves (1) when all speeds are at least \(1/2\) and
no measured close group occurs.

## The unmeasured possibilities

If a singleton edge is short, every other edge has
\(t_j\ge\sqrt{3/7}>13/20\) by the
[singleton product estimate](compact_angular_tiny.md#why-a-larger-cutoff-needs-care).
Even after clipping the other speeds at \(x\) and all speeds
at \(13/20\) their sum is at least \(n/2\). Jensen's inequality
gives (1), using the convex function \(\operatorname{artanh}\)
on the clipped speeds for the last price.

The other possibility is a triangle with a side label at least
seven. Indeed such a pair cannot be in a spherical triple with
any further contacts. In a larger simplex both side walls would
therefore be orthogonal to all other sides and retaining walls,
impossible in the projected simplex. The [side calculation](compact_angular_completion.md)
records all remaining multiple groups. A group with an impossible
contact assignment already has zero weight.

Suppose \(h\) enters on \(i,j\) and write \(g=(-p\cdot n_h)^2\),
\(u_k=-n_h\cdot n_k\). An exchange of label at least seven has
squared cosine greater than \(81/100\).
If the old pair has that label, its inverse diagonal is greater
than \(100/19\), so \(g>6/19\). At least one deletion leaves
a positive contact costing at least \(1/4\). Thus the two speeds
are at least \(\sqrt{g/(1+g)}\) and \(\sqrt{g/(3/4+g)}\) in
some order. Their sum exceeds one even clipped at \(13/20\).
No price is charged on these two marks. In both triangle
calculations only the other groups need to be clipped at \(x\). All other speeds are
above \(1/2\) by uniqueness.

If \(u_i^2>81/100\), then \(g>3/50\). Indeed a nontrivial
component gives \(C_{ii}\ge4/3\), and for an isolated \(i\)
there must be another contact. Deletion of \(j\) retains at
least \(u_i^2\), so
\[
    t_i\ge\sqrt{g/(1+g)},\qquad t_j\ge\sqrt{g/(19/100+g)} .
\]
For \(g\ge7/50\) these two bounds again sum to at least one
even clipped at \(13/20\). If \(g<7/50\), then \(C_{ii}<3/2\).
The only options are a simple pair touched at \(i\), or an
isolated \(i\) and one more isolated node touched simply,
since the remaining cost is less than \(33/100\).
For every other entering wall \(w\) we have
\(\sqrt{gg_w}\ge1/4\). This follows from the mixed product,
either by a direct contact or through one of these components,
where even the mixed term from opposite ends of a simple pair
is at least \((9/10)(1/2)(2/3)\). The other speeds therefore
exceed \(5/9\), using \(t_k^2\ge g_w/(1+g_w)\).
Each of the \(n-2\ge6\) other speeds can then pay \(1/18\) above
the baseline even after the two clippings. The two exceptional
speeds total more than \(\sqrt{3/53}+\sqrt{6/25}>2/3\).
This proves (1) also in this last case.

## Prices and measurements

For an unmarked node of a touched component one may use
\(\ell_j\ge\sqrt{w_j/g}\) by the [direction bound](compact_angular_directions.md).
On every untouched component one may use
\(\ell_j^2\ge P/(P+g)\) with the positive leg bound \(P\)
from [the common projection](compact_angular_legs.md).
The second implementation uses all the
[simultaneous slope inequalities](compact_angular_slope.md)
of the one observed group. These estimates hold separately
for each individual axis, including every untouched occurrence.
A lower bound of one for a speed makes a group impossible.

Apply (1) with vertex weight \(H^2\) for \(f(t)=t,t^2\),
\(\tanh^2(\tfrac12\operatorname{artanh}t)\) and the clipped
length. The half-length function is convex by composition
using \(t/(1+\sqrt{1-t^2})=\tanh(\tfrac12\operatorname{artanh}t)\).
For the first two functions compare to the corresponding
observations. For the third, the sum over the two ends
is at most \(X^2+Y^2\) by the [edge comparison](compact_angular_payments.md).
The same upper bound holds for the sum of
\((\cosh L-1)/2\) with the common ordinary weight \(\delta\)
on each end. Finally put \(U=\operatorname{artanh}(13/20)\).
Since \(H^2=Z_e^2+X^2\), the sum of the clipped lengths times
\(H^2\) is at most the sum of \(Z_e^2L+U X^2\).
Over all orientations the first term amounts to twice the sum
of the individual [end distances](compact_angular_length.md)
with the common edge weight.

The total close-group weight is bounded by the vertex weight
both for \(\delta\) and for \(H^2-\delta\). With fixed component
count the common simplex excess is at most the latter, giving
a further capacity. All the measurements used here are in the
parent LP. No condition on the unknown number of vertices,
size of the chamber or largest finite label is used.
