# Counting the same two entering walls from all sides

Use the [crossing model](compact_angular_crossings.md) on the whole
chamber in dimension nine or ten. Retain its occurrence, group,
edge and corner observations, its free feature potentials and its
common normalization \(M\). The new observations refer to all
unordered pairs of distinct groups in each of the two domains,
at every vertex. One domain uses the eligible groups of size
at least three and the other the eligible groups with \(g\le1\).
Eligibility is the [complete contact condition](compact_angular_slots.md)
on groups of at least two marks. Outside a domain all previous
observations remain. Over the intersection require the same
measure for the same event, including events forced to zero.

## Three measurements

At a vertex \(p\) let the two entering walls be \(h,w\).
Their [joint record](compact_angular_squares.md) retains every
spherical component with a direct contact to at least one of
them. Call the remaining components \(S\) and attach the weights
\[
       d=\delta,\qquad b=\delta+f_S^\top C_S f_S,\qquad m=H_p^2 .
\]
Use sums divided by \(M\). Thus \(d\le b\le m\). Releasing
a mark of either group retains all the walls of \(S\). Indeed
the components of \(S\) have no marks. At the next vertex they
are still exactly the untouched components for the new pair,
which consists of the other entering wall and the released wall.
One way to see both inclusions is to draw the nonorthogonality
graph of the old walls together with \(h,w\). The untouched
components are precisely the components containing neither of
the two exterior vertices. The released mark belongs to the
same connected component as its entering wall. The graph on
this entire set is unchanged by a move. In particular \(d,b\)
are the same for the two observations.

Use each [reversible transition](compact_angular_squares.md#the-same-data-at-the-neighbor)
that stays in the chosen domain. Let \(k_{rs}(u)\) be the number
of moves at squared speed \(u=\tanh^2 L\) from record \(r\) to
record \(s\), counted with multiplicity. Every actual occurrence
has the prescribed moves and reversal is a bijection. For
\(v=d,b\), the sums therefore satisfy
\[
                k_{rs}(u) v_r=k_{sr}(u) v_s .
\]
Propagate the ratios along a spanning tree in each connected
class, and check the other edges. An inconsistent class has
no occurrence since \(d>0\) on every vertex. For consistent
classes the sums of both weights are proportional to the same
positive vector. Normalize it to sum to one and use one
variable per class for each of \(d,b\).

The third weight \(m\) may vary. Across a move to \(q\) it satisfies
\[
 H_q^2\ge(1-u) H_p^2,\qquad
 H_q^2+H_p^2\ge (1+\cosh L)b .
\]
For the first inequality the centre projects into the edge,
so \(H_p/H_q\le\cosh L\). For the second project the centre
off the walls of \(S\), giving a vector of squared norm
\(-b\). Its product with \(p+q\) has absolute value at least
\(\sqrt{2b(1+\cosh L)}\). Apply the two-term Cauchy inequality.
Sum both inequalities over all moves with the fixed ordered
records and speed, and divide by the forward multiplicity.
In the resulting inequalities replace \(1-u,\cosh L\) by
rational lower bounds. No equality of the two vertex heights
is assumed.

## Returning to single groups

For a fixed group \(s\), every partner is in its compatibility
set and distinct partners must be compatible too. They use
at most \(n-|s|\) directions in total. Apply the
[price recurrence](compact_angular_network.md#a-bound-with-no-flow-variables)
to this set with the smaller budget. In detail, give partners
nonnegative rewards and divide each reward by the greatest possible
sum of rewards for a collection containing that partner. The
resulting prices sum to at most one for every such collection.
A zero reward receives zero price.

Thus the pairs using a given occurrence of \(s\) can spend at most
its ordinary mass on \(d\), and its excess vertex mass on \(m-d\).
Charge \(b-d\) to the excess height of its common simplex,
since the simplex retaining walls contain \(S\). When partners have
the same record the pair contributes twice, once from each end.
The unconditional rule also applies at every vertex with the
full budget and all groups in the domain.

If \(r_s\) are nonnegative integers, let \(Y\) denote the sum
of those rewards over the occurrences at a vertex. Then
\[
        Y^2=\sum_s r_s^2+2\sum_{\{s,t\}}r_s r_t
\]
with occurrences distinguished even for repeated types. Each
term on the right has a single or paired observation. For
each of \(d,m-d,m\) use this identity with that weight.
Bound \(Y^2\) above by \((\max Y)Y\) and below by
\((a+b)Y-ab\) for adjacent possible totals \(a,b\).
The totals can be enlarged by keeping only the rank budget.
The matrix extension imposes the positive semidefinite
condition on the two moments of \(1,Y\). For size thresholds
three and four also identify the pair expansion with the
corresponding [second moment of the transverse marks](compact_angular_crossings.md).
These last rewards can have rational coefficients.

## One price per actual corner

The two groups at an observed vertex supply a distinct pair
of marked directions \(i,j\) for each choice of one direction
from each group. No other pair of groups at that vertex can
supply this corner. For the class of its ambient label, path
length and angle interval, use the [determinant](compact_angular_squares.md#one-determinant)
to select a quadrilateral or a polygon of at least five
sides. A triangle would have one common entering wall.
Write \(z\) for the squared height of this polygon, so that
\(b\le z\le m\) since it retains \(S\). The following charges
are available separately at each corner of the class,
\[
 d,\qquad z-d,\qquad m-d,\qquad
 m(u_i+u_j),\qquad m(2-u_i-u_j).
\]
Read their sums from the [ordinary census](compact_angular_census.md),
the [polygon heights](compact_angular_sizes.md) and
[the edge speeds](compact_angular_speed.md). Charge \(b-d\)
against the second quantity and round each speed factor down
in the last two. For long polygons subtract triangular and
quadrilateral counts from the full corner count.

There is more information on a quadrilateral. Its opposite
corner releases \(h,w\). Its two adjacent corners release
\(h,j\) and \(i,w\). The ambient labels are given, and at
each corner the projected angle is acute just when the two
released walls are connected in the incident spherical diagram.
At the opposite corner this amounts to a nonzero mixed term
after eliminating the retained walls. At either adjacent
corner one tests for a path through the old walls after
erasing the exchanged node.

Charge the same \(d,b-d\) to the corresponding opposite class
and both adjacent classes, now using only the label and
whether the projected angle is acute. Every opposite corner
has a unique preimage, and an adjacent corner has at most two.
Use the same charges on the original corner to distinguish
polygons with some ambient bond and those with none. In the
second case distinguish a sole acute angle from several
when that original corner is acute, using the
[Lambert census](compact_angular_quadrilaterals.md).
Each argument applies separately in the two domains.

The [driver](../../scripts/run_compact_angular_margins.py) takes
all measured pairs of the eight-dimensional example, computes
the untouched projection directly from the original Gram, and
checks the combined model on the same centre. Any geometric
bound also requires an exact certificate and independent review.
