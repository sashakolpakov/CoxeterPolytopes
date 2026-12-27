# A table for the two ends of an edge

The [simplex](compact_angular_groups.md) and the
[angular model](compact_angular_model.md) describe the same
oriented edges. Use a single nonnegative table with the
following indices.

* The first index \(K\) records a marked minimal empty intersection,
  its subset of sides, the missing side \(h\) and the released
  side \(i\). Identify isomorphic such markings. Each occurrence
  of a simplex supplies all of its oriented edges.
* The second index \(d\) is the connected component of \(i\)
  at the starting vertex with \(i\) distinguished. Again use
  all possible components up to rooted isomorphism. Pool
  dihedrals of label at least five, keeping the union of their
  allowed matches.

Only the [simultaneously extendible components](compact_angular_extension.md)
that meet the [intersection tests](compact_angular_intersection.md)
are allowed. In the entry \(K,d\) put
\[
        (z,x,y)=\sum_{K,d}
           \bigl(Z_e^2,H_p^2-Z_e^2,H_q^2-Z_e^2\bigr)/M
\]
for the directed edge \(pq\). Here \(M\) is the same total
vertex mass as previously. In particular all three quantities
are nonnegative. The two margins are specified.

1. In row \(K\), use \(Z_{hi}, Z_h-Z_{hi}, Z_i-Z_{hi}\) from
   the simplex weights, summed over the markings that give \(K\).
   As in that calculation, \(Z_{hi}\) denotes a squared height.
2. In column \(d\), sum the same observations over the old
   component variables for all component counts and roots of
   this rooted type. The last observation uses precisely the
   reverse height of the [two-edge calculation](compact_angular_turn.md).
   Separating rows with a heavy bond between \(h,i\) also gives
   the old heavy-exchange marginal for \(z\).

No independent sampling of the margins is involved. The actual
chamber maps into this table by grouping its edge incidences.

## Metric constraints

Use the largest available lower bounds \(\ell\) on \(\cosh L\)
and \(\tau\) on \(\tanh L\) for a matched entry. The earlier
two tests give bounds on the same edge and may be combined.
For each occurrence, adding the two distances from the
projection to the ends gives
\[
  Z_e^2\cosh L=H_p H_q+X_iY_j,\qquad
      X_i^2=H_p^2-Z_e^2,\quad Y_j^2=H_q^2-Z_e^2 .
\]
Thus \(x+y\ge(\ell-1)z\) in the entry. Also the integral
of \(H_p^2\tanh L\) in column \(d\) is at least
\(\sum_K \tau_{Kd}(z_{Kd}+x_{Kd})\). There is no unknown
distance on the right.

Here is another useful marginal. Denote the two inverse diagonal
lower bounds in the marked row by \(a,b\) and the lower bound on
the cleared negative product by \(q\). At an actual edge with
inverse diagonals \(c_i,c_j\) at the two ends,
\[
 \cosh L\ \ge\ q\sqrt{c_i c_j}
      \ \ge\ q\Bigl(\sqrt{b c_i}+\sqrt{a c_j}-\sqrt{ab}\Bigr).
\]
The last inequality is the product of two nonnegative differences.
The two positive terms can be charged in the two reversed rows,
using lower bounds on the respective \(c\)'s. The variables \(z\)
sum to the same number on each side by reversal. This comparison
uses only the table just described. A large old component can force
a long edge even when the small marked configuration by itself
would have allowed a short one.

The complete preceding scalar and matrix constraints are retained.
The entries of the table are first moments of the three stated
nonnegative observations. No additional factorization assumption
is made. All 26 feature coefficients remain free.

For sparse elimination the program orders the table entries by
a spanning forest in the bipartite graph of the margins, starting
with edges farthest from a root of large degree. For the first
observation the column vertices are split by heavy exchange.
The order affects elimination only. All entries and all margins
are present in the scientific model.
