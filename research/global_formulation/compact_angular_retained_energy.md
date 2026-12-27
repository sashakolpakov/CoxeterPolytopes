# Following the energy of the walls left on an edge

Use the [same edge](compact_angular_rank_exchange.md) and one fixed
incenter in dimension nine or ten, with dimension eight for control.
Keep all parent observations and all 26 free prices. The
[rows](compact_angular_retained_energy.py) cover arbitrary wall labels
and distances. They complement the [branch counts](compact_angular_branch_prices.md).
Here a branch carries exactly the energy of its own walls at both ends.

At the first endpoint release node \(i\) in a component \(T\), and
write \(A\) for the components of \(T-i\). For every branch \(D\)
write \(e_D=f_D^\top C_D f_D\) with the original wall heights and
the inverse Gram on \(D\). By block elimination and orthogonality
\[
         B=\sum_{D\in A}e_D=e_T-X_i^2,\qquad
         0\le B\le W=H^2-X_i^2 .
\]
Use occurrence multiplicities throughout. On the reverse side the
branch may lie inside the reverse component \(U\), as a branch of
\(U-j\), or remain a full component outside \(U\). No branch is
divided. The shared branches \(S\) have total energy at most
\(e_U-Y_j^2\). The others of any type \(D\) have total energy
at most the sum of the energies of the occurrences of \(D\)
outside \(U\). These are two disjoint alternatives even if the
same type occurs in both places. If two distinct actual labels
fall in the dihedral pool we still use the original energy of
each occurrence.

Fix retaining ranks \(R\) and a source root \(t=(T,i)\) up to
symmetry, with the same normalization as the [rank prices](compact_angular_rank_prices.md).
For each possible reverse root \(u=(U,j)\) form the following
list of destinations. Include one internal destination if
\(S\ne\varnothing\), and one external destination for each
distinct type in \(A-S\). At each destination \(d\) use the
smallest cosine bound \(c_d\) over all channels offering it.
Write \(p_d\) for the corresponding rounded lower price
\[
 \frac{\sqrt{(a-b)^2+4ab c_d^2}-a-b}{2},
       \qquad (a,b)\in\{(1,1),(1,4),(4,1)\}.
\]
For an exchange returning to the same rooted type, both directions
occur in the source sum. Combine them and use \((a+b)/2\) times
the rounded symmetric price. The combined payment covers this
price on **both** copies of \(W\), hence also on the two possibly
different branch sums. The full shared branch record has the same
feasibility and length bound under reversal. We take thresholds
no larger than any return price.

With capital letters for sums over all source slots, the comparisons
are
\[
       aX_t+bY_t+\sum_{d:p_d<\lambda}
                (\lambda-p_d)R_d\ \ge\ \lambda B_t .
\]
Here \(X_t,Y_t\) sum the two squared axial heights. For an internal
destination \(R_d\) sums the reverse branch energy over the
entire reverse orbit. For an external destination it sums
\(e_D\) outside the reverse component over that orbit. The latter
is exactly its orbit size times the [ordered pair charge](compact_angular_rank_pairs.md)
for \(D,U\) at the reverse partition. To see the inequality, split
\(B\) among its actual destinations. The edge inequality on \(W\)
pays at least \(p_d\) on each part, and the sum of a part is
at most its reverse allowance. A physical oriented reverse slot
leads to only one edge, so each allowance suffices.

Take positive price breakpoints satisfying the return restriction
and with at least one strictly cheaper destination. The
eight-dimensional check evaluates the generated inequalities
using the direct measurements of the 41 vertices. No geometric
review or dimension exclusion is asserted.
