# Sort the edge lengths at a vertex

Take \(n=9\) or \(10\) and write \(y_i=\tanh^2 L_i\) for the full
lengths at one vertex. Use the [contact costs](compact_angular_low.md)
and [path test](compact_angular_separation.md) at threshold \(T=1/3\)
or \(2/5\). A group enters the calculation when it has **some**
\(y_i<T\). Its record keeps the other marks of that same entering wall.
This distinction matters when a short edge and a long edge lie in a triangle.

## Why the label range closes

Here is a simplification of the contact bound. If there are two or
more contacts, deleting any one node leaves a cost \(q\ge1/4\),
since some contact survives. At a short mark
\(g<T(1+g-q)\). Even at \(T=2/5\) this gives \(g<1/2\),
so the full cost is strictly below \(3/2\). On a path between
two contacts with the same component, the test with the vector
of ones already rules out a contact with label at least five,
since \(2\cos(\pi/5)>3/2\). It excludes two double contacts
and an interior stronger bond by the estimates in the contact
calculation. Only the simple and double contacts on a simple
pair need the exceptional entry. In particular two groups each
having several contacts cannot give a simple bond between their
entering walls. Neither the long labels nor disjoint walls need a
finite upper cutoff.

## A list of lower bounds

Form nonincreasing lists of indices of compatible records. A
record may occur repeatedly if its self test allows this. Stop
at the budget of \(n\) edges, counting the forced marks and at
least one mark per record. Disallow a triple with three forced
simple bonds since that would be parabolic. Each actual list
of groups can be put in this order. We never prescribe any of
the other components at a vertex.

Suppose a bond is compulsory from group \(i\) to group \(j\).
If \(G_j\) bounds \(g_j\) from above, then
\[
          g_i g_j\ge 1/4,\qquad
          y_a\ge g_i/(1+g_i)\ge 1/(1+4G_j)
\]
for every mark \(a\) of \(i\). The middle comparison uses that
a drop is at most the whole cost. Take this improvement for all
such pairs before applying the following two rules.

* Make a list of all compulsory lower bounds on the marked
  directions. Their directions are distinct. Fill the remaining
  places with the smallest values from the bounds for optional
  marks and \(n\) copies of \(T\). Indeed any direction that
  acquires no recorded wall has squared speed at least \(T\).
* For each recorded wall also make a separate list for the whole
  vertex. Use the bounds for its compulsory marks, zero for
  uncertain marks, the leg bound for the other touched directions
  and the [positive second leg](compact_angular_legs.md) for
  directions in untouched components.

Sort every list in increasing order. Each is dominated coordinate
by coordinate by the sorted list of actual squared speeds. Hence
so is their coordinatewise maximum \(b_1,\ldots,b_n\). For any
increasing function \(f\) and clip \(x\) this proves
\[
       \sum_i f(\min(y_i,x))\ \ge\
       \min_{\text{admissible lists}}\sum_i f(\min(b_i,x)).
\]
This final minimum is a linear program on a probability vector
indexed by the admissible lists of short groups. An actual
vertex supplies a unit atom. Any probability measure on the
vertices gives the same inequality by integration. A dual
certificate simply checks the proposed lower bound against
every listed sum, including the empty list. In particular the
right side need not include a compensation for a negative charge.

## Exact check and interpretation

The [checker](../../scripts/check_compact_angular_order.py)
reconstructs every profile and pair before testing the lists.
It checks directed rounding for the identity, square root,
and \(f(y)=(1-\sqrt{1-y})/(1+\sqrt{1-y})=\tanh^2(L/2)\)
by integer comparisons. For the third function, the sign of
\(k/D-f(y)\) for \(0\le k\le D\) is exactly the sign of
\((D+k)^2(1-y)-(D-k)^2\). This checks both ends of the
rounding interval at the thresholds of the preceding calculation.
It also reconstructs the measured groups from every vertex
of the known eight-dimensional example and compares the sorted
lists directly in the quadratic field.

At a farthest vertex \(X_i/H\ge\tanh(L_i/2)\) on each edge.
If the outgoing directions are orthogonal, the sum of their
squared normalized projections is \(1-\delta/H^2<1\).
For arbitrary directions with Gram \(K\), the energy is
\(x^\top K^{-1}x\) where \(x_i=X_i/H\). A lower bound above
one on the sum of squared half-length tangents alone leaves
this last case open. Independent geometric review is pending.
