# Compact distance LP and SDP with sorted ranks

This is a fixed-dimension extension of the
[rank paths](compact_distance_paths.md). All the original variables,
positive semidefinite blocks, inequalities and equations remain.
The LP and SDP retain the same 26 free corner potentials.
The new inequalities use the geometry of a single farthest vertex,
before taking expectations. An energy of one would contradict the
existence of a compact chamber. A smaller lower bound is a
constraint for further work.

## Uniform map

Let \(n=9\) or \(10\). Use any strict interior point and a farthest
vertex \(p\) as in the [projection argument](compact_projection.md).
The four-component argument there leaves at most three components.
Write their ranks in increasing order, padding the left with zeros
to give three entries. In a tie use any fixed order. For every
\(0\le a\le b\le n-a-b\) use one nonnegative variable \(m_{ab}\)
for the probability that the first two entries are \(a,b\).
Put \(R=(a,b,n-a-b)\), and use \(E_{ab,i}\) for the integral
of component energy in nonzero position \(i\) over this event.
For a single chamber this is a point mass. All constraints below
hold for every distribution of actual marked chambers.

* These masses sum to one and each sum of three energies is at
  most its mass. A mass with \(a\ge3\) is zero by the
  [three-component argument](compact_projection.md#three-components-of-rank-at-least-three).
* The total number and energy of components of rank \(r\) are the
  sums of these masses and energies over positions having \(R_i=r\).
  Equate these sums to the original sums over spherical types of rank
  \(r\). This preserves all types, including the pool for every
  dihedral label at least five.
* For ranks \(r,s\) equate the totals of the existing ordered pair
  counts \(P_{DF}\) and first-component costs \(V_{DF}\) over
  types of those ranks to the sums over \(i\ne j\) with
  \(R_i=r,\ R_j=s\) of \(m_{ab}\) and \(E_{ab,i}\), respectively.
  Equal ranks count both orders. Each pair equation has the same
  normalization as the parent. In particular the incidence and
  distance marginals cannot choose their rank counts separately.

There is no search over lists of forests. These formulas give the
entire rank range in each dimension. All distance and contact
comparisons below continue to include arbitrarily long edges,
arbitrarily large finite labels and every outside configuration
in the specified rank budget.

## Individual rows

Impose \(E_{ab,i}\ge l_{R_i}m_{ab}\) with the following prices.

| Rank | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(1000l\) | 0 | 90 | 298 | 309 | 448 | 505 | 660 | 700 | 750 | 750 |

For ranks through six use the [previous estimates](compact_projection.md).
Use these also for \(B_7,E_7,E_8\). The remaining prices follow
from [simultaneous wall inequalities](compact_wall_prices.md).
In these checks an ambient rank of ten permits any outside
components of total rank at most \(10-r\). For \(r=9\) a
single available outside direction also permits no outside
contact. Thus the estimates apply to both dimensions.
The \(A_9\) component in dimension nine has its own stronger
row at \(9/10\).

| Complete type scope | Price | Exact calculation |
|---|---:|---|
| \(A_7,D_7\) | .66 | [chain](../../results/compact_wall17_20261223.json), [fork](../../results/compact_wall20_20261223.json) |
| \(A_8,B_8,D_8\) | .70 | [chain](../../results/compact_wall16_20261223.json), [other types](../../results/compact_wall21_20261223.json) |
| \(A_9,A_{10},B_9,D_9,B_{10},D_{10}\) | .75 | [chains](../../results/compact_wall18_20261223.json), [other types](../../results/compact_wall19_20261223.json) |
| Connected \(A_9\) in dimension nine | .90 | [record](../../results/compact_wall13_20261223.json), [earlier source inputs](../../results/compact_wall13_inputs_20261223.json) |

The local test is a contradiction under a **strict** energy cap.
A pass at a cap therefore gives a non-strict lower bound. The
record for each scope names all tested types. The final coverage
test, including any needed subdivision, must pass. An intermediate
printed floor can be smaller than the resulting bound.

## Pair rows

Use \(E_{ab,i}+E_{ab,j}\ge l_{rs}m_{ab}\) for \(r=R_i,s=R_j>0\)
and \(i<j\). Keep the parent prices \(2-\sqrt3\) on two
singletons and \(\sqrt3-\sqrt2\) otherwise, rounded down as in
the parent. Strengthen them in the following cases.

1. In dimension nine for \(1,8\) use \(3/4\).
   If the singleton costs at least \(.077\), the individual
   rank-eight price suffices. Below this threshold use the
   [common singleton height](compact_wall_prices.md#a-common-distance-to-the-opposite-singleton)
   over \(0\le t\le .52\) with no cutoff inside this interval.
   All four rank-eight types are included in the
   [chain](../../results/compact_wall15_20261223.json) and
   [other](../../results/compact_wall22_20261223.json) checks.
2. For \(2,3\) and \(2,4\) use \(.448\). Otherwise the
   dihedral is low and the other component has energy below
   \(.414\). Take its pure selected wall as in the
   [projection proof](compact_projection.md). Every low
   dihedral that fits the remaining budget has zero outside
   cost. All 24 candidate pairs miss the product spectrum.
3. For \(1,4\) use \(.448\). Suppose the sum is smaller.
   The singleton has energy \(e<.14\), so its contact bound
   \(e(3+e)/(1+e)^2\) excludes a contact to rank four.
   Below \(.414\) on the rank-four component use its selected
   wall. All possibilities fail the product gap or the
   perpendicular pair estimate. For \(H_4\) with squared height
   \(h=(1+\sqrt5)/2\), use the largest squared tangent \(f\)
   and the price
   \(\min(2\sqrt5-4,F(f+1/(1+4h)))>.4487\).

   If the rank-four component costs at least \(.414\), then
   \(e<.034\) and the singleton is pure. The reciprocal
   comparison gives \(X_i\ge z(e)=\sqrt{1+3T(e)}-\sqrt{3T(e)}\)
   on every direction. The ends of \(A_4\) have correlation
   \(1/4\) and the three leaves of \(D_4\) have mutual
   correlation \(1/2\). Cauchy gives cost at least
   \(3z(e)^2/2\) in both cases. The sum with \(e\) exceeds
   \(.448\), checked on 34 equal intervals using monotonicity.
   The old prices for \(B_4,F_4\) suffice. In \(H_4\), (2) forces
   every bond to have the same opposite, hence there is a common
   wall. At this higher cutoff there is also a wall with outside
   cost \(1/4\). The singleton is its only possible target since
   there are at most three components in dimensions nine and ten.
   Its shadow requires \(t_S^2\ge1/(4h)\) at this squared height
   \(h\). Together with the component price this suffices.

The [pair checker](../../scripts/check_compact_rank_pairs.py)
and [record](../../results/compact_rankpairs4_20261223.json)
include these alternatives.

## Exact comparison

Within each rank event one may add three individual prices, one
pair price and the remaining individual price, or half the sum
of the three pair prices. Ignore zero positions. Take the strongest
such comparison and then the least resulting value over the rank
events. This produces a dual certificate on the original arrays
using only scalar rows and the conservation equations.
The [model](compact_distance_marginals.py) also checks a rational
primal point in all blocks. The two tests establish an optimum
for the relaxation. They make no realizability claim.

The [registration script](../../scripts/run_compact_distance_marginals.py)
checks the local source fingerprints, preserves the fixed-dimensional
parent and checks the extra LP-to-SDP retention. The geometric
arguments and their arithmetic remain subject to independent review.
