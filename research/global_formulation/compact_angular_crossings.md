# Counting compatible groups and their transverse directions

Work in a compact chamber in dimension nine or ten. Take
the [component balances](compact_angular_balances.md) with
their current observations, their common timelike point and
their normalization. Keep every row, including the full
set of 26 feature equations with unrestricted potentials.
All new sums count actual incidences. In particular the
underlying edges can have arbitrary lengths and all
permitted labels remain available. For extra comparisons
use the recorded groups with at least two marks, whose
contacts are determined by the
[common simplex calculation](compact_angular_shared.md).
The other groups have zero weight in these comparisons.

## A square counts transverse directions

At a vertex each marked direction \(i\) in a recorded
group \(s\) has a known squared speed \(u_i=\tanh^2 L_i\).
Give it weight \(f_i=0\) if the size of \(s\) is below a
chosen minimum. Otherwise set
\[
              f_i=(1-\lambda\overline u_i)_+,\qquad
              r_s=\sum_{i\in s} f_i,\qquad F=\sum_s r_s ,
\]
where the bar means the rational upper endpoint for that
group. Use the minima two, three and four, and
\(\lambda=0,1,2\). Give each other direction zero weight.
The disjointness of the groups gives
\[
             F^2=\sum_s r_s^2+
                    \sum_s\sum_{j\notin s}r_s f_j .
\]
The first term and \(F\) are linear observations on the
parent variables. For the second term, at each \(s,j\)
use the [perpendicular section](compact_angular_section.md)
obtained by erasing \(j\). The marked group at this
vertex is one index \(i\) in a class \(A\). Every class
and every one of its indices is counted once.

Use the [joint partition test](compact_angular_pairs.md).
At index \(i\in A\), take the largest \(r_s\) over
the possible observations on that orbit. Multiply it
by \((1-\lambda\underline u_i)_+\), using the lower bound
for the transverse edge from the opposite partition.
If the exchange forces a group smaller than the chosen
minimum, use zero. This is an upper bound for \(r_s f_j\).
Allow all compatible views. At an index without a known
exchange keep the full upper bound.

For each class take the following maxima over the possibilities.

* \(C_o\) bounds the charge at every index in the orbit \(o\).
* \(J_A\) bounds the sum of charges on the class.
* \(P_A^0\) bounds this sum if there is no second large class.
  When the opposite class \(B\) is also large, let \(P_{AB}\)
  bound the sum of **both** charges, with a common identification
  of the indices.

Choose prices satisfying \(P_A\ge P_A^0\) and
\(P_A+P_B\ge P_{AB}\) for every compatible pair, including
two copies of the same class. The implementation starts
from the largest incident upper bound, decreases each
entry in turn and checks all these inequalities again.
The independent prices \(P_A=J_A\) also work.

Write \(m_i=H_i^2\) and let \(z\) be the squared projection
height of the common simplex of the class. Split \(m_i\)
as \((m_i-z)+(z-\delta)+\delta\). The first part pays
at most its own orbit price. The second is common to
the class, and the third is common to both sides.
Consequently the sum of all the transverse charges with
vertex weights is at most the sum over classes of
\[
       \sum_o C_o\sum_{i\in o}(m_i-z)
                         +J_A(z-\delta)+P_A\delta .
\]
Here \(z-\delta\) and \(\delta\) for one class are recovered
by averaging their occurrences over its indices. The bound
on the last term is applied after adding the two sides.
The two simplex heights can be different.

Now retain \(B=\sum H^2 F/M,\ W=\sum H^2 F^2/M\) and the
parent total \(m=\sum H^2/M\). The upper price with the
diagonal terms gives an upper bound for \(W\).
Use \(W\le nB\) and
\[
               W\ge (a+b)B-ab\,m .
\]
For constant unit marks take consecutive possible integer
totals of group sizes up to rank \(n\). Otherwise take
\(a=b\) on the half-integer grid. These are the pointwise
inequalities \(F\le n\) and \((F-a)(F-b)\ge0\).
The matrix version also retains the positive semidefinite
matrix with diagonal \(m,W\) and off-diagonal \(B\).

## Which groups can occur at one vertex?

Use the [continuation test](compact_angular_continuation.md)
on the two recorded families, those of size at least three
and those with \(g\le1\), separately. For a pair keep the
possible total ranks \(r\) and numbers \(l\) of distinct
components touched by at least one member. In the
[partial matching recurrence](compact_angular_shared.md)
an identified component is counted once in both totals.
Require a compatible label for the same mixed product.
At component count \(c\) a match needs either
\((r,l)=(n,c)\) or \(1\le c-l\le n-r\). Apply the
same count to the individual records.

For each family take nonnegative prices \(a_s\).
As in the [network proof](compact_angular_network.md),
compute the maximum \(D_s\) of the sum of prices on
a collection of pairwise compatible records containing
an indicated occurrence \(s\). Spend their sizes from
rank \(n\), allowing repetitions exactly when the
pair test allows them. For \(a_s>0\) the normalized
price \(a_s/D_s\) is at most \(a_s/\sum_t a_t\)
on the actual collection. Thus the sum of normalized
prices is at most one. Use zero for \(a_s=0\). With
the component count fixed, apply the inequality to
\(\delta\) and to the common group weight
\(z_s-\delta\le H^2-\delta\). On the full family
use the two weights \(\delta,H^2-\delta\) themselves.

Finally let \(C\) count either the quadrilateral corners
or the corners on longer polygons at this vertex.
For two compatible groups let \(c_{st}\) be the least
number of these corners between their marks, computed
from the common integer in the continuation test.
For a designated \(s\), and \(\mu\ge0\), maximize
\[
              D_s=\max
              \frac{\sum_t a_t}
                   {1+\mu\sum_{t\ne s}c_{st}} .
\]
The exclusion of \(s\) in this sum refers to the
designated occurrence alone. The rank recurrence can
store the largest total price at each accumulated cost.
At an actual vertex \(\sum_{t\ne s}c_{st}\le C\), as
the sets of corners counted for different \(t\) are
disjoint. Hence \(\sum_s a_s/D_s\le1+\mu C\).
Use the same two weights on the vertex and \(C\).
The original ordinary and height counts of the polygon
classes supply the right hand sides.

The [driver](../../scripts/run_compact_angular_crossings.py)
uses the full observations of the eight-dimensional
example, including both square moments measured from its
actual groups, before registering any new dimension.
Geometric review and an exclusion certificate are separate
requirements.
