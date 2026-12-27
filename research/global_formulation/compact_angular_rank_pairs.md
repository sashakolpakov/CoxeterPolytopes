# Accounting for the energy outside two marked components

Use the [common rank partition](compact_angular_rank_parts.md)
\(L\) at each vertex in dimension nine or ten. The control uses
dimension eight. Let \(m_r\) count the parts equal to \(r\). All
coordinates below have the same normalization by the sum of
squared heights and the same optional scale as the parent LP.
Use every spherical component type allowed by the rank, including
the entire dihedral pool. The [implementation](compact_angular_rank_pairs.py)
does not choose a list of possible vertex diagrams.

## Marking a pair

Mark two distinct component occurrences \(A,B\) of types \(T,U\)
at a vertex of rank partition \(L\). Keep the following sums.

| Symbol | Summand |
|---|---|
| \(P_{TU}\) | Squared vertex height \(H^2\) |
| \(D_{TU}\) | Ordinary weight \(\delta=-z^2\) |
| \(V_{TU}\) | Energy \(E_A\) of the first occurrence |
| \(F_{TU}\) | Sum of the squared axial heights in \(A\) |
| \(B_{TU}\) | Sum of the opposite squared axial heights on those edges |
| \(R_{TU,r}\) | Sum of the energies of the remaining occurrences of rank \(r\) |

The partition is suppressed. The measurements \(P,D,R\) are
symmetric. For unequal types a symmetric coordinate represents
one order. For equal types it counts both orders of distinct
occurrences. Summing the first five over partitions of length
\(c\) gives the parent [pair](compact_angular_census.md) and
[edge measurements](compact_angular_retentions.md) at \(c\).
The ordinary pair counts are also fixed directly by the
[face series](compact_angular_face_series.md). In its inverse
substitution, each top coefficient for multiplicities \(k\)
contributes \(k_T(k_U-\mathbf1_{T=U})\) times that coefficient
to \(D_{TU}\) at its rank partition. The shift and the factor
of one half for an input repeated pair are as in the one-mark
substitution.

For a fixed first occurrence there are
\(m_s-\mathbf1_{|T|=s}\) choices of a second occurrence of
rank \(s\). Summing each of the first five quantities over
\(|U|=s\) therefore gives this factor times its one-mark
measurement. For \(F,B\) sum over every node of \(T\).
The same [incenter bounds](compact_angular_rank_parts.md#energy-and-the-incenter)
hold after fixing the second mark. In particular \(B_{TU}\)
is at least \(|T|D_{TU}/232\). This uses the common incenter
at the opposite endpoint as well.

## A third component without a third type index

Orthogonality gives \(H^2=\delta+\sum_A E_A\).
With just the first mark this recovers its copies from the
ordinary count, the energy of the marked occurrence and
\(\sum_U V_{UT}\). With both marks it gives
\[
      P_{TU}=D_{TU}+V_{TU}+V_{UT}+\sum_r R_{TU,r}.
\]
The number of remaining rank-\(r\) occurrences is
\(m_r-\mathbf1_{|T|=r}-\mathbf1_{|U|=r}\). Each has energy
at least the smallest rank-\(r\) incenter floor times \(\delta\).
Omit \(R_{TU,r}\) entirely when this count is zero. The key
further identity is
\[
 \sum_{|U|=s} R_{TU,r}
    =(m_s-\mathbf1_{|T|=s}-\mathbf1_{r=s})
        \sum_{|W|=r} V_{WT}.
\]
Indeed first choose the rank-\(r\) energy contribution outside
the distinguished occurrence \(A\), then choose \(B\) distinct
from both. At three components the remaining rank is already
determined. At higher component counts this identity still
uses exactly the same measured energies for every first mark.

## Recovering the edge sums

The [two-end observations](compact_angular_strip_transfer.md#keeping-the-two-ends-together-in-the-lp)
specify the partition at each end. Sum their common projection
height squared, axial height squared and reverse axial height
squared by partition and released node. Their available totals
are copies minus the axial term, the axial term itself and its
reverse. If the end is also marked at a second occurrence, the
available totals are \(|T|P_{TU}-F_{TU},F_{TU},B_{TU}\).
Credit repeated outside occurrences with their full multiplicity.
Both comparisons are equalities if \(\max L\ge n-2\), since
every edge there is recorded. Otherwise the recorded edges
give lower bounds on the available totals.

All these lifts use the original chamber and all its incidences.
They preserve the 26 free feature prices. The exact control reads
both orientations of each edge in the known eight-chamber.
The formulas distinguish equal occurrences even when a third
equal type remains. The example tests only its own multiplicities.
Independent review of the geometric
inputs is required before any dimension conclusion.

## Joint lift

For the combined model use those same marked pairs in the
[maximum calculation on connected sections](compact_angular_polar_sections.md).
Use the same projected heights, directions and centre for
[the full turn on a polygon](compact_angular_support_turns.md).
The first calculation splits a face contribution between its
vertices. The second splits each polygon observation between its
walk supports. Each construction defines measurements on the
original chamber before summing. No independence between the
two splits, or between either split and the rank partition, is
assumed. All ranks here refer to components of spherical diagrams
at vertices or on supporting faces. There is no additional matrix
rank hypothesis in the LP.
