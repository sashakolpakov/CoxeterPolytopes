# From the vertex inequality to the whole chamber

This extension retains the [parent measurements](compact_angular_blocks.md)
and their original rows, including every one of the 26 free feature
coefficients. The scope is a compact hyperbolic Coxeter chamber in
either fixed dimension \(n=9,10\). No meeting label or disjoint
distance is bounded in advance. We use all the [projections of an
edge](compact_angular_projection.md), the [opposite corner](compact_angular_span.md)
and [single close wall](compact_angular_close.md) rows, and the
following connection between lengths and heights.

## Short directions

At one vertex write \(y_i=\tanh^2 L_i\). For every list of
[short groups](compact_angular_order.md) at threshold \(2/5\)
we have a sorted list of lower bounds on the \(y_i\). Three
more facts improve this comparison locally.

* Fix the number \(c\) of components at this vertex. If several
  groups require the same old type, there must be at least the
  greatest of their separate multiplicities of that type. Fold
  the old dihedral seven into the usual dihedral pool. We may
  also ask for one occurrence of a specified type \(D\) when
  pricing vertices containing \(D\). Reject a list if the remaining
  component count and total rank cannot be filled by positive ranks.
* In a component let \(k_{ij}\) be the cosine between two unit
  edge directions. If they acquire different walls then
  \(\sqrt{y_i y_j}\ge k_{ij}\) by [the plane comparison](compact_angular_speed.md).
  For a threshold \(q\), mark an arbitrary subset of nodes as
  having \(y_i<q\). Two marked nodes with \(k_{ij}\ge q\) must
  acquire the same wall. So do a marked node and any other node
  with \(k_{ij}^2\ge q\). Use lower bounds for the cosines.
  Join all such pairs. No connected part may have more than four
  nodes since it lies in a single group simplex. Maximize the
  number marked over the subsets still allowed. The bound is
  automatic for a component of rank at most four.
* Add the resulting upper counts at fixed \(q\) on the required
  occurrences. For the uncommitted rank and number of components,
  take the maximum of the sum by removing one type at a time.
  If at most \(b\) coordinates are below \(q\), the last \(n-b\)
  sorted values are at least \(q\). Take the maximum of these
  lower bounds and the original sorted list at each position.
  Thresholds are independent tests. They impose no condition that
  different maxima be attained at the same vertex.

Thus for any increasing \(f\) and clip \(x\), the minimum price
of the sorted lists gives \(L_c\le\sum_i f(\min(y_i,x))\).
Write \(L_{c,D}\) for the strengthened result on reserving \(D\).
All prices are rounded down. With weight \(H^2\) we obtain two
lower bounds in the same class,
\[
  L_c\Big(m_c-\sum_D e_D\Big)+\sum_D L_{c,D}e_D,\qquad
                  \frac1c\sum_D L_{c,D}m_D.
\]
Indeed the first uses the equality of total component energy to
\(H^2-\delta\) at this vertex. The second counts each occurrence
once. Neither average replaces a joint observation by a product
of means.

## Two heights at one edge

Write \(X,Y\) for the heights of the unit edge directions at the
two ends, and \(H\) for the first vertex height. Then
\(H\sqrt y=X+\sqrt{1-y}\,Y\). For any \(s>0\) Cauchy gives
\[
   \frac{sX^2+Y^2}{1+s}\ge H^2 F_s(y),
       \qquad F_s(y)=\frac{s y}{(1+s)(1+s(1-y))}.
\]
These increasing convex rational functions require no matching
of the component types at the other end. Both heights are already
measured on the same oriented edge. At \(s=1/\sqrt{1-y}\) the
function is \(\phi(y)=\tanh^2(L/2)\). The parameter now depends
only on the full length. Adding both orientations therefore
also gives \((H^2+J^2)\phi(y)\le X^2+Y^2\), where \(J\)
is the second vertex height. For this last price sum over
the whole chamber before comparing with the total axis squares.
The other prices can be compared separately by component count.

## Clipping and deleting a heavy bond

Use \(u=2/3\) and \(x=u^2\). On the same occurrences of each
axis record two additional sums with weight \(H^2\),
\[
       U=\sum H^2(\sqrt y-u)_+,\qquad
       W=\sum H^2(y-u^2)_+ .
\]
Write \(R,S\) for the sums of \(\sqrt y,y\) with this weight,
and \(m\) for the total mass. The elementary bounds are
\[
 \begin{split}
 U&\ge R-um,\qquad U\ge S-uR,\qquad W\ge S-u^2m,\\
 2uU&\le W\le (1+u)U,\qquad
 U\le(1-u)S,\quad W\le(1-u^2)S.
 \end{split}
\]
For the penultimate bound use
\((1-u)t^2-t+u=(1-t)(u-(1-u)t)\ge0\) at \(t=\sqrt y\).
All the other inequalities follow immediately by splitting at \(u\).
The clipped sums are \(R-U,S-W\). For \(\phi\) and \(F_s\),
subtract \(f'(u^2)W\) from the upper budget for the original
sum, using a lower estimate of the positive derivative.
This is valid by convexity.

At each meeting pair with label at least four the common face
is itself a compact Coxeter chamber of dimension \(n-2\).
The [clipped mean bound](compact_angular_mean.md) gives
\(\sum_i\min(\sqrt{y_i},u)-n/2\ge0\) and this surplus also
covers the contribution above one of the two deleted axes
taken together. There are at most \(\min(c,n-c)\) such pairs,
since each component has at most one heavy bond. Adding the
claims gives the last row at fixed \(c\). It is only imposed
when \(n-2\ge7\).

## Measured checks and scope

The [driver](../../scripts/run_compact_angular_bounds.py)
keeps all parent measurements and repeats the complete actual
incidence check on the compact chamber in dimension eight.
For the two excesses in this regression it suffices to assign
the least nonnegative values from their lower bounds. They have
the required direction in the clipped estimates. This also
avoids requiring the speed itself to lie in the coefficient field.
The heavy-pair deletion row uses the dimension assumption above.
The finite computations are tests of necessary data. Any numerical
proposal needs an independent check on the original rows and the
geometric implications require separate review.
