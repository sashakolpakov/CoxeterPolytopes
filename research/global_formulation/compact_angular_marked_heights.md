# One set of observations in dimension ten

The proposed extension of the [rank model](compact_angular_rank_prices.md)
takes every compact ten-dimensional Coxeter chamber. It allows every
spherical component and all dihedral labels in the parent schema. The
26 feature prices stay free. Use the original incenter vector \(z\)
throughout, and on each original normal \(n_i\) and vertex \(v\) use
\(f_i=-z\cdot n_i,\ H_v=-z\cdot v,\ \delta=-z^2\). Divide every sum
by \(\sum_v H_v^2\) and allow the common scale of the parent LP.

The [joint height comparisons](compact_angular_joint_heights.md) use
these measurements at the two ends of each edge and through projections
onto faces. For a face with retaining walls \(S\) its squared projection
height is \(W=\delta+f_S^\top G_S^{-1} f_S\). For each connected component
\(J\) of \(S\), count the [unique maximum](compact_angular_retained_polar.md)
on that face with weight \(w=\delta+f_J^\top G_J^{-1} f_J\). Retain
the chamber comparison with the one empty mark. For polygons use also
the [planar bounds](compact_angular_polygon_polar.md), with weights
\(w\) and \(w-\delta\) and the same loss \(H_v^2-W\) at each vertex.
All these numbers derive from the same vector and the actual wall
Grams. In particular each occurrence of \(J\) is counted at all its
incident vertices and once for the corresponding face capacity. The
random function is integrated out, so no compatibility assumption on
random choices for different faces is needed. The two angle calculations
add only the stated linear inequalities. The optional cone in the
first calculation is outside this LP.

The [joint generator](compact_angular_marked_heights.py) authenticates
the three example checks and reconstructs their rational arrays in
dimensions eight, nine and ten. The earlier marked comparison receipts
were tested against a trial in nine. Only their dimension-eight controls
and dimension-ten coefficient formulas enter the new ten-dimensional
construction. The [streamed registrar](../../scripts/register_compact_angular_streamed.py)
reads the original block list from its canonical file while appending
these inequalities. Registration still requires full byte round trips,
the zero-reference check and exact retention of the original constraints.
Only the ten-dimensional scope is proposed here. The geometric inputs
and computations require independent review before any change of bound.
