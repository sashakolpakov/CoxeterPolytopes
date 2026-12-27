# A transverse radius bound for every marked link of type D₆ + 3A₁

Suppose a compact hyperbolic Coxeter nine-polytope has a vertex \(v\) of type \(D_6+3A_1\) maximizing distance from the line through two diameter endpoints. If \(R\) is that maximum distance, then
\[
                          \sinh^2 R<589 .
\]
The same proof applies to any choice of line with its foot from \(v\) in the chamber. It uses all six edges of the irreducible component and all three singleton edges. The wall labels, their numbering, the facet count, and the tangential direction of each diameter endpoint are arbitrary.

In the [common-vector proof](compact_close_line_singleton_triple.md) put \(b=\tanh^2 R\). If \(\sinh^2 R\ge589\), then the virtual comparison vector \(x\) has squared norm \(1/b\le590/589\). Two refinements extend the proof to this threshold.

First, the native Gram cost \(K<1\) of a \(D_6\) closing wall can only be \(1/2\) or \(3/4\). There must be a positive old contact. Two contacts already have diagonal cost at least one. A contact of order four or greater also costs at least one, and the possible inverse diagonals for a single simple bond below one are 2 and 3. The complementary cost \(Q\) is a sum of three squared Coxeter magnitudes at the isolated nodes. Its successive possible positive values up to \(\cos^2(\pi/5)\) are \(1/4,1/2,(3+\sqrt5)/8\): two positive terms cost at least one half, and replacing either simple bond by a stronger one gives at least three quarters. For \(K=1/2\), positive squared wall height \(h^2=K+Q-1\) implies \(h^2\ge(\sqrt5-1)/8\). For \(K=3/4\) it implies \(h^2\ge1/4\). Thus the two projected feasible points used to exclude \(K<1\) still give \(h^2/4>1/589\). The \(K=1\) null-ray exclusion is independent of the radius. The checker reruns all native shared-wall choices with the halfspace error set to \(h/589\), checks the distinct-owner inequality at \(589/590\), and obtains the lower bound \(5773501/10^7\) for the squared norm of the \(D_6\) projection.

Second, use \(4243489/10^7\) for the assumed upper bound on the sum of the three singleton energies. Their owners still have \(h\ge .105\), giving \(h^2/4>1/589\). The [complete singleton argument](compact_close_line_singleton_triple.md) depends on the energy budget only in the four comparisons rechecked in the worker: the clipped corner with squared parameter above one is impossible, each individual energy is below \(.157\), every pair is below \(.314\), and the directed cycle contradicts Jensen's inequality. Thus the singleton sum is **strictly greater** than \(4243489/10^7\). Adding on orthogonal subspaces costs more than
\[
          (5773501+4243489)/10^7=1.001699>590/589 .
\]
This contradicts the squared norm of the common vector. [Exact catalogue and rational comparisons](../../scripts/check_compact_d6_singleton_radius.py)
