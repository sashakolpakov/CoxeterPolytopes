# One height on all marked faces of a ten-dimensional chamber

For any putative compact hyperbolic Coxeter chamber in dimension ten
use the [rank and edge lift](compact_angular_rank_prices.md).
It retains all [incenter measurements](compact_angular_contact_moments.md).
The original incenter \(z\), height \(H_p=-z\cdot p\), wall heights
\(f_i=-z\cdot n_i\), and normalizing sum \(\sum_p H_p^2\) determine
all the additional observations. Keep the full set of allowed
components, including every dihedral label represented by the
parent pools. Use the same wall occurrences, the same dihedral
tags and the same measures in each of the following sums.

* At a vertex use the common \(H_p\) in every incident component.
  On each edge the two ends share the squared height after projection
  onto its line. Count every exchange with its actual retaining walls
  and incident directions, as in the nine families of the
  [outside-edge lift](compact_angular_outside_prices.md).
* On faces use the same projection and all the comparisons from the
  [face and enclosing-ball lift](compact_angular_enclosure.md).
  That proof in dimension ten uses the incenter measurements.
  They are among the coordinates of the rank lift. The enclosing
  center only supplies inequalities on these observations.
* In addition, apply the [nested comparison](compact_angular_nested_balance.md).
  At a supporting vertex of either allowed type the \(D_9\)
  edge, \(D_8\) polygon and \(D_7\) three-face form a chain.
  The four nonnegative differences in that comparison use the
  same projections and the same supporting measure. All vertices of
  each polygon and three-face contribute to the incidence sums.

Thus these rows use no additional columns. No rank assumption,
choice of a vertex diagram, or independence of the measurements
is imposed. Keep every original equation and inequality and all
26 free feature coefficients. This extension concerns one dimension.
The [argument above ten](README.md#why-only-two-unrestricted-dimensions-remain)
is separate. The geometric inputs about farthest vertices and
Coxeter sections require independent review.

The [joint check](compact_angular_joint_heights.py) verifies the
registration of the rank model over the incenter model before
combining the two sets of controls. It authenticates the earlier
dimension-eight measurements and regenerates the complete arrays
of rational coefficients in all three dimensions. The controls
in eight and the comparison arrays in nine do not change the
scope of the ten-dimensional registration. Its extension check
also compares the row labels and original variable names and
verifies retention in the unscaled model.
