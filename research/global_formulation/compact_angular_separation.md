# A path between two contacts

Use the [contact cost test](compact_angular_low.md). Two small refinements
let us test groups without prescribing any of the other components at
a vertex. Both use the inverse of the Gram matrix of just one component.

## Scalar tests

Suppose a component with inverse \(C\) receives just one contact at
\(x\). Let \(b=u_x^2C_{xx}\) and let \(c\) sum the remaining costs of
the same incoming wall \(h\). For each node \(j\) of this component,
\[
     d_j=\frac{C_{xj}^2}{C_{xx}C_{jj}},\qquad
     w_j=d_j b,\qquad g=b+c-1.
\]
An edge \(j\) acquires \(h\) if and only if
\(c+(1-d_j)b<1\). Equality would give a parabolic set. In particular
we may use even a weak upper bound of one to force this mark,
or a weak lower bound of one to exclude it.
On a mark we have
\[
     \tanh^2 L_j=\frac{1-(1-c)/b}{d_j}.
\]
This expression is increasing in \(b,c\) when \(c<1\), which
holds for every actual mark. On an excluded mark we can lower
bound the squared speed by the reciprocal of the same expression,
using [the direction inequality](compact_angular_directions.md).
When \(c\ge1\) remains possible use \(d_j b/g\) directly by
interval division. A second contact within the same component,
permitted only in the exceptional simple pair, uses the two
original drops by direct subtraction of the surviving costs.

## A necessary covering condition

Suppose two incoming walls \(h,k\) are orthogonal, their contacts
touch exactly one common component, and each has one contact
there. Call these nodes \(x,y\), allowing \(x=y\). For every
\(j\) on the path between the two, including both ends, one has
\[
                     C_{xy}=C_{xj}C_{jy}/C_{jj}.
\]
Indeed, for an interior node the difference is an inverse entry
after deleting \(j\), when the two endpoints are disconnected.
The identity is immediate at either end. The mixed product now
gives
\[
               g_hg_k=(u_xC_{xy}v_y)^2=w_j^h w_j^k.
\]
Equality of a drop with the corresponding \(g\) is impossible.
Exactly one wall must therefore be acquired in direction \(j\).
In the partial matching test require this entire path to be
covered by the two sets of possible marks, in addition to the
disjointness of compulsory marks. Keep the original comparison
when more than one component is shared, either contact is dual,
or the two incoming walls have a simple bond.

The [checker](../../scripts/check_compact_angular_separation.py)
uses these conditions in the same gain and deficit recurrence.
Every actual arrangement induces one matching on every pair of
its records, and the recurrence is allowed to make these choices
independently. Its arithmetic results and the review of the
geometric statements have separate status.
