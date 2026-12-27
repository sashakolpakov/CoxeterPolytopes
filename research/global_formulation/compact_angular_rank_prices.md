# Price the two ends before forming the LP

Consider the same compact chambers in dimensions nine and ten
as in the [arrival comparison](compact_angular_arrivals.md).
Use a common incenter, scale, and original wall system, with
all 26 feature prices still free. In dimension nine retain the
whole arrival model. In dimension ten add the arrival model
and its preceding joint measurements to the inradius model in
the same step. Include the [singleton edges](compact_angular_native.md),
[marks in the simplex groups](compact_angular_group_marks.md) and
[long polygon counts](compact_angular_outer_polygon.md#counting-failed-exchanges)
with their respective weights in both dimensions. These are
proposed constraints pending independent geometric review.

## Eliminating the exchange table

Imagine recording the two ends of every edge as in the
[common edge table](compact_angular_rank_exchange.md).
The table is useful for proving the inequalities. For this
model we keep only its [price tests](compact_angular_rank_exchange.md#a-price-test-using-just-the-original-variables)
on the original rank marginals. The parent of this extension
has no exchange table. No equivalence with the full table is
claimed.

Fix the ranks \(R\) of the retaining components. For a rooted
component \(t\) let \(X_t,Y_t\) sum the squared axial heights
at departure and at arrival over edges leaving at \(t\). Let
\(W_t\) sum the common edge height squared. In the old variables
these are the forward and reversed axes and the departure mass
less the forward axes, summed over the entire orbit of the root.
For each \(u\) allowed at the other end, take the smallest lower
bound \(c\) for the length cosine over all allowed identifications
and contact classes. For prices \((a,b)=(1,1),(1,4),(4,1)\)
put
\[
 p_u=\tfrac12\left(\sqrt{(a-b)^2+4ab c^2}-a-b\right).
\]
Round down as in the table. For \(u=t\) use \((a+b)/2\) times
the rounded symmetric price. The bound is monotone in \(c\).
The [rows](compact_angular_rank_prices.py) are
\[
 aX_t+bY_t+\sum_{u\ne t}(\lambda-p_u)_+ W_u
          \ \ge\ \lambda W_t ,
 \qquad \lambda\in\{p_u\},\quad 0<\lambda\le p_t
\]
with the upper restriction omitted when a return is impossible.
Indeed, if the edge mass from \(t\) to \(u\) is \(w\), the
length comparison pays at least \(p_u w\) and reversal gives
\(w\le W_u\). This also covers all intermediate thresholds by
linear interpolation from the breakpoints and zero. Only the
listed finite thresholds are imposed. Labels and lengths may
be arbitrarily large. The regression checks the original wall
measurements in the compact example in dimension eight.

## A six-variable example

Delete the second wall of \(H_4\) counting from the end with the
bond five. Its branches are a singleton and \(A_2\). Its inverse
diagonal is
\[
 \alpha=\frac{3/4}{1/2-(3/4)\cos^2(\pi/5)}>82 .
\]
For the price \(X_t+4Y_t\) the following simple inequality
holds at **every** permitted \(R\), with the last term omitted
if the receiver is unavailable:
\[
 X_t+4Y_t+W_{\text{tips of }A_3}\ \ge\ \tfrac{12}{5} W_t .
\]
To see this, in the common edge formula write \(\beta\) for
the other inverse diagonal. A direct positive contact contributes
at least \(1/2\) inside the parentheses, and a shared singleton
contributes at least \(\cos(\pi/5)/2\). Either suffices since
\(\beta\ge1\). Otherwise a shared \(A_2\) is required. Its
smallest inverse entry is \(2/3\), so the contribution is at
least \(1/6\). If the opposite root attaches to it by a bond
of label at least four, its inverse diagonal is at least three
by eliminating the branch. For a simple attachment and at
least one further branch it is at least
\(1/(1-1/3-1/4)=12/5\). In all these cases \(c^2\ge82/15\)
and the price exceeds \(12/5\). The remaining possibility is
the tip of \(A_3\), with \(\beta=3/2\), so \(c^2\ge82/24\)
and the price exceeds \(7/5\). The deficit of at most one per
unit of weight is covered by reversal at the two tips.

For \(R=(1,1,2,4)\) the departing partition is \((1,4,4)\)
and the tips have partition \((1,1,3,4)\). Their three
coordinates are the common copy mass counted twice and the two
forward axes. The departing side uses its own copy mass, one
forward and one reversed axis. No insphere estimate enters
this example.
