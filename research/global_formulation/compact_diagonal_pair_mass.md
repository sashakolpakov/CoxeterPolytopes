# An upper bound on simultaneous closing-wall incidence at a fixed SDP point

Fix the original moments of the [rational point with three local closing walls](../../results/compact_distance_20261223/n9/threeSingletons1sdp/newSingletonWalls1/result.json). The marked Gram, \(a=b=10001/20000\), and \(r=1/10000\) have zero variance. In any distribution of actual geometric data representing these moments, let \(A\) be the event that both isolated axes 7 and 8 have the indicated pure closing mirrors with \(\tanh L_7=\tanh L_8=\tau=\sqrt{\sqrt2-1}\).

Put \(P=X_7+X_8,\ Q=Y_7+Y_8,\ T=(P+Q)/2,\ D=(P-Q)/2\). On \(A\) the [compulsory opposite corner of the two-face](compact_singleton_wall_diagonal.md) must lie within the tube. Equivalently,

\[
 \tau[4a^2(1-r)+2(1-r)T^2-2(1+r)D^2]-4a(1-r)T\le0 .
\]

This fails throughout \(0\le T\le11/25,\ |D|\le2/25\). Replace \(\tau\) by its rational lower enclosure \(1287/2000\) and use \(|D|=2/25\) to bound the left side below. The coefficient of \(\tau\) is positive on the rectangle. The resulting quadratic decreases up to \(T=11/25\), where its value exceeds \(1/250\). Therefore \(A\) requires \(T>11/25\) or \(|D|>2/25\).

Let \(m=\mathbb E T=19089/48500\). On either of those alternatives the nonnegative quadratic

\[
 \frac{(T-m)^2}{(11/25-m)^2}+\frac{D^2}{(2/25)^2}
\]

is at least one. Taking its expectation bounds \(\Pr(A)\) using only first and second moments of the original point. The [exact checker](../../scripts/check_compact_diagonal_pair_mass.py) gives \(\Pr(A)<3/400\). This prices a specified pair of closing walls in every representing distribution with these moments. A geometry with different moments or different closing walls has to be tested at its own data.
