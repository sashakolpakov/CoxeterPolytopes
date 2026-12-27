# The 31 vertex types in compact dimension nine

The goal is the [dimension-ten energy certificate](compact_ten_height_review.md)
in dimension nine. Choose one suitable interior centre and a farthest
vertex \(p\), and normalize the centre to \(p-x\) with \(x\perp p\).
The necessary strict inequality is \(E=|x|^2<1\).
Every point of the chamber with Klein displacement \(y\) at \(p\)
gives \(x\cdot y\ge1-\sqrt{1-|y|^2}\) for this same \(x\).
The [symmetric LP](compact_terminal_distances.md#from-the-walls-to-a-symmetric-lp)
combines those inequalities before any averaging over vertices.

## Where the method changed

* **21–22 December, finite volume.** The [section LPs](section_results.md)
  put several inequalities on one maximum, with a common tangent vector
  at a finite maximum or one point in the Euclidean link at a cusp.
  Descent left dimensions 22–25. The [LP replay](../../results/section_lp_20261221/replay.json)
  has supremum zero for the required positive gap. The separate
  [geometry check](../../results/section_final_independent_20261222.json)
  verifies the rational signs for 5,706 systems. The proof of coverage
  supplies the reason every counterexample must enter one of them.
* **22–23 December, compact descent.** For a *least* counterexample to
  the proposed bound of eight in dimension at least eleven, descent
  through \(I_2(m)\), \(m\ge4\), leaves only simple bonds. A
  [polygon count](compact_walls/linear_program.md#why-the-dimension-range-is-finite)
  handles dimensions at least 13. A [common angular certificate](compact_angular_uniform.md)
  covers 11 and 12, with weight one on the turn sum and \(1/2\)
  on the edge-length sum. There is also an [all-rank variant](compact_angular_tail.md).
  This reduces the least-counterexample problem to 9 and 10.
  In particular an eleven-dimensional example could [descend to nine](compact_eleven.md)
  if nine remains possible. In dimension nine even the local flag tests
  [require incompatible weights](compact_angular_overlap.md#why-change-the-two-prices)
  for this particular two-term argument. The limiting \(A_1^9\) data
  require \(\lambda<.96\) and \(A_3^3\) require \(\lambda>1.4\).
  These are local tests without a realization claim.
* **23–25 December, compact ten.** The [arbitrary-centre floor](../../results/compact_distance_20261223/n10/wall95lp/result.json)
  \(19/20\) gives \(\cosh\Delta\ge219/10\) at the enclosing-ball centre.
  For the energy-one test choose an interior centre sufficiently close to
  a diameter endpoint, giving \(E>.9979\). The recorded completed counts
  were [22](../../results/compact_energy10audit1_20261223.json),
  [28](../../results/compact_energy10audit22_20261223.json),
  [29](../../results/compact_energy10galea1_20261225.json) and
  [30](../../results/compact_energy10galea2_20261225.json) of 30.
  The final two were \(D_{10}\) and \(D_9+A_1\).
  The [review](../../results/compact_ten_height_source_review_20261225.json)
  binds 5,037 marked-facet cases and the three rank inequalities.
  [SoPlex](../../results/compact_distance_20261223/n10/height1lp/soplex/original_check.json)
  checked the zero upper bound on \(1-E\). The [scaled certificate](../../results/compact_distance_20261223/n10/height1lp/scaled.json)
  gives \(-1\ge0\). The [SDP record](../../results/compact_distance_20261223/n10/height1sdp/result.json)
  explicitly records that no native solve was required there.
* **23–26 December, compact nine.** The [first audit](../../results/compact_energy9audit7_20261223.json)
  left seven types. The [near-diameter audit](../../results/compact_energy9audit21_20261223.json)
  at \(E>.9917\) removed the two cases \(E_7+I_2(3), E_7+I_2(7)\).
  The [marked height bound](../../results/compact_mr9h420v7_data_20261225.json)
  of \(21/50\) uses 3,694 marked-facet cases. The
  [29-type checkpoint](../../results/compact_energy9galea7_20261225.json)
  completed \(B_9\) after \(B_8+A_1,D_8+A_1\). The last
  [first-opening audit](../../results/compact_energy9single18_20261225.json)
  still had two incomplete types. Later [diameter comparisons](compact_circuit_pair_results.md)
  give \(E>373/375\) at selected diameter endpoints under their
  hypotheses. Such a lower bound still allows \(E<1\).

## The three rank rows

The [rank reduction](compact_walls/linear_program.md#geometric-data)
uses \(m\in\{3,4,5,7,8,9\}\) for the old dihedral. Future wall labels
and the number of facets are unrestricted. These are types of a selected
maximum. They do not classify all vertices of the chamber.

| Ranks | Cases | Complete in the inherited audit | Missing |
|---|---|---:|---|
| \(0,0,9\) | \(A_9,B_9,D_9\) | 2 of 3 | \(D_9\) |
| \(0,1,8\) | \(A_8,B_8,D_8,E_8\) each with \(A_1\) | 3 of 4 | \(E_8+A_1\) |
| \(0,2,7\) | \(A_7,B_7,D_7,E_7\) each with \(I_2(m)\) | 24 of 24 | None |

Let \(s_R\) be the integral of energy and \(m_R\) the mass on a
rank pattern. A complete energy-one proof for a pattern justifies
\(s_R\ge m_R\). Adding all three gives \(E\ge1\), since the masses
sum to one. Two of these three rows still require a proof. An arbitrary
successful projection or a rejected moment vector cannot supply it.

## Regions tested at the selected diameter pair

The [ledger checker](../../scripts/check_compact_nine_coverage_ledger.py)
replays the inherited ambient and marked coverage, checks the rank
partition, and tests the residual intervals including their boundaries.
For the [regional search](../../scripts/check_compact_nine_residual_regions.py)
use the same energy-one target, the inherited .9917 floor and the
[sectional floors](compact_nine_sectional.md) restricted to their own
regions. The six exceptional regions cover first orders through four,
mixed five, six or seven, the remaining interval at eight, the entire
finite tail from nine, and the disjoint case.

For the extra \(D_9\) restrictions choose a [mutually maximal diameter
pair](compact_diameter_pair.md) and the corresponding interior centres.
The opening parameters and wall incidences remain fixed in the limit.
These refinements apply to such a selected pair. The independent
29-type ledger makes no use of them.

At the first two fork edges use one-based numbering. The [first
wall](compact_d9_opening_rows.md) is pure disjoint. The
[fork exclusion](compact_fork_pair.md) leaves the second wall pure
or attached simply to the long tip \(n_3\). Test these two possibilities
separately when the second opening is disjoint. In the finite case
only the long attachment survives, with order \(m=4,5,7,8,9\) by the
[ridge restrictions](compact_circuit_review.md#conclusion-and-scope).
Set \(g=\cos(\pi/m)\), \(A=2g+1\). The [second-edge geometry](compact_second_pair.md)
gives \(\cosh L_2=\sqrt2 A\). Since \(t_1t_2=1/\sqrt2\) and
\(t_1^2=1-y_1^2/2\) for \(t_i=\tanh L_i\),
\[
             y_1^2=1-\frac{1}{2A^2-1}<\frac{16}{17}
                     <(15909/16384)^2 .
\]
This removes the upper of the two remaining finite intervals at a
selected endpoint. For each of the five orders the checker encloses
\(g\) by rational bisection. The defining polynomials in increasing
order of \(m\) are \(2g^2-1,4g^2-2g-1,8g^3-4g^2-4g+1,
8g^4-8g^2+1,8g^3-6g-1\), from the multiple-angle identities.
They increase on the respective starting intervals \([.7,1]\)
for four and \([.8,1]\) for the rest. Monotonicity of the displayed
expression gives one closed interval of width \(1/16384\) per order.

On the disjoint long attachment the [diagonal vertex](compact_d9_simple_second.md)
forces perpendicularity and \(A<15/2\). The [midpoint test](compact_d9_long_disjoint.md)
forces \(A>1513/500\). Use the same formula for \(y_1^2\) and
\(y_2=2/A\) with outward dyadic rounding. On the pure disjoint
branch \(y_2=2/\cosh L_2\). The [time floor](compact_d9_opening_rows.md)
and [first pair bound](compact_second_pair.md) give
\((20/61)^2<y_2^2\le60/79\) for both possible first-pair angles.
These are the [worker's parameters](compact_walls/coverage.md#complete-contact-domain).

Split the exceptional order-eight region once more according to
purity of the long-tip wall. In the pure case the
[middle tip](compact_e8_eight_middle.md) must have a disjoint
opening. It is axis 7 in the worker, which numbers the chain 1 to 7
with a short arm at 5. There are fourteen regional tests in total.

A regional time limit leaves the region open. A completed region still
needs its source and scope checked before it can enter a type certificate.
All new geometric conclusions remain subject to independent author review.
