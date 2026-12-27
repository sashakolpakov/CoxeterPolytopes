# Keeping the row and column tests separate

The [column test](compact_angular_columns.md) may leave many coordinates
after sign propagation. Materializing all the restricted rows at once
can be costly. The [smaller LP](../../scripts/solve_compact_angular_screen.py)
uses a subset of those rows and tests the missing ones by substitution.
This is a search on the same registered input. The geometric lift,
scope and all 26 free feature prices are unchanged.

Let \(S\) be any support, possibly all columns. Keep ordinary mass
\(s=\sigma\) and total height among the proposed columns. Drop the
height cap and add \(s\le1\) for the homogeneous test. As before, the
question is whether positive \(s\) is possible. First propagate all
forced zeros on \(S\). Let \(L\) be the surviving indices. Temporarily
putting \(s=0\) gives a second propagation. The additional disappearing
coordinates, including \(s\), are bounded by finite multiples of
\(s\) on this support by the [ordinary bound argument](compact_angular_bounded.md).
Restore these coordinates. Initially use all nontrivial rows on this
bounded set, after restricting the original rows to \(L\), and the
26 feature equations restricted to \(L\). If a row is selected, keep
**every** surviving coefficient of that row. Columns of \(L\) absent
from all selected rows may be set to zero in this auxiliary test.
Include nonnegativity for each column used.

* An exact zero upper bound extends to all rows on \(L\) by assigning
  price zero to omitted rows. The column test then restores the first
  propagation in reverse order. Any positive residual outside \(S\)
  prevents a global conclusion. Include such columns before the next
  test. With no positive residual, fill the deficits with unit rows
  and independently check the identity on the complete input.
* A positive point on selected rows is only a proposal. Set every
  absent coordinate to zero and evaluate every homogeneous original
  row exactly. Add violated rows with their full restriction to \(L\)
  and repeat. Giving priority to equations or shorter rows affects
  the order alone. When none fail, divide by the larger of one and
  total height and check the scaled point on the complete input,
  including the original height cap.

The support restriction can remove feasible points. The row selection
can admit spurious ones. These opposite effects are checked separately.
The source of any saved selection or support is hashed but its indices
are hints only. Logical conclusions use the original coefficients,
never a saved assertion about feasibility. Stopping for time, size
or an inconclusive auxiliary solution proves neither outcome.

The [reader](../../scripts/compact_angular_stream.py) checks the
canonical JSON representation as it reads each block and equation.
It checks the complete digest against the registration and preflight.
Three arrays store the row offsets, column indices and coefficient
indices. The coefficient table stores exact rationals, including any
tiny nonzero terms. The order of the final variable registry determines
the column indices, independently of the order in which names occur in
the rows. A terminal proof is checked after reloading this input,
including the cap on total height.
