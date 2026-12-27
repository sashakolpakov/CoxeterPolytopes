# Comparing the matrix with the incidence totals

Use the [position model](compact_angular_positions.md) on all
compact chambers of the stated dimension. Keep all observations,
all previous equations and cone rows, and all 26 free potentials.
The new variables are entries of the [common matrix](compact_angular_circuit.md)
for each set class with known positions. This uses only the
finite mutual labels two through six in the two specified
domains. All other cases retain the previous comparisons.

## The same matrix at every position

Use one representative of the touched diagram of each class.
Every actual set of walls maps to it by a permutation, chosen
once per set. Sum the corresponding measurements over sets.
The same \(Q\) gives the displacement on any subset \(I\) of
the active walls retained at a represented vertex. Write
\[
        E(I)=\langle D_I^{-1},Q\rangle,\qquad H_I^2=Z+E(I).
\]
Here \(Z\) denotes the common sum of squared projection heights
on the fixed walls, and \(d\) denotes the common ordinary weight
of a set. Both are already in the earlier model. Impose (2)
of the matrix calculation in both orientations at every position.
Sum \(H_I^2\) over the positions with the same record, equating
the result to its measured vertex height sum in that model.

Keep nonnegative entries, \(Q\epsilon=0\) and
\(Q_{ii}+Q_{jj}\ge2Q_{ij}\). In the SDP also impose positivity
of the principal submatrix omitting the last row and column.
Indeed any test vector differs from one with last coordinate
zero by a multiple of the known null vector. The LP and the
SDP use the same observations. The matrix to which all these
conditions apply is the sum of outer products, so it need
not itself have rank one.

## Simplex incidences

Suppose the group at a position has \(a\) marked directions
\(A\subseteq I\), with \(a>0\). Write \(S=I-A\).
The weight in excess of the ordinary count on the simplex
and the subsequent displacement to the vertex are respectively
\[
                 Z-d+E(S),\qquad E(I)-E(S).
\]
Charge each to the corresponding simplex total, first using
the fraction of directions outside the simplex at this
position and then, separately, the fraction of outside
directions over the whole simplex. Both fractions are given
by the [star count](compact_angular_represented.md#charging-every-position-of-a-simplex).
For \(a\ge2\) the group has a measured type in the earlier
model. For \(a=1\) use the remaining oriented edge totals.
In the first comparison subtract the vertex excess on the
marked directions of all measured multiple groups from
\(n(1-\sigma)\) at total mass one. In the second comparison
start with the sum of squared dual heights and subtract at
least the simplex displacement for every measured multiple
group. In the [walk expansion](compact_angular_walks.md), a
walk hitting the group is counted once in its displacement
and at least once in the sum over its directions. Hence
both remainders bound the requested singleton totals.

## Polygon incidences

Take one marked direction \(i,j\) from each of the two groups
at a represented position. The pair of directions determines
the entering walls and hence the set uniquely. The polygon
has four sides if the other two indices also form an edge in
the omission graph, and at least five sides otherwise.
The contribution to the three [polygon measurements](compact_angular_sizes.md)
after subtracting the ordinary part is
\[
\begin{aligned}
  &Z-d+E(I-i-j),\\
  &E(I-i)+E(I-j)-2E(I-i-j),\\
  &E(I)+E(I-i-j)-E(I-i)-E(I-j).
\end{aligned}
\]
These count walks avoiding the two marks, hitting just one
and hitting both. Nonnegativity of the coefficient matrices
of the differences follows just as for the original walk
expansion. Scale the positive diagonal of \(D_I\) to one
and expand its inverse in the nonnegative off-diagonal
weights. The same diagonal scaling applies on every subset.
Collect the three totals separately by polygon size, ambient
bond (labels from five on pooled), and whether the corner
has positive cosine. This last condition is a positive
off-diagonal entry of \(D_I^{-1}\), since projecting off the
fixed walls and rescaling the others leaves the directions
of the duals unchanged. Missing observations cost zero.

All matrix coefficients are formed exactly before bounding
their values by rational intervals. In an equality the two
sides must have intersecting intervals. For a charge take
the lower end of its nonnegative cost. No empirical zero or
numerical tolerance is used for an equality. The
[measured control](../../scripts/run_compact_angular_blocks.py)
uses the original chamber and the original centre in dimension
eight, including its retained rows and these matrix constraints.
No bound follows from the measured control alone.

The same lift includes the [disjoint corner disks](compact_angular_disks.md).
They charge the polygon weights and radial moments for quadrilaterals
and longer polygons independently of the signed relation. Each charge
uses the projected centre of the same polygon as the angle comparison.
The two families of comparisons hold before summing over occurrences.
