# Coupling the two partitions of a perpendicular section

Consider every [section](compact_angular_section.md) obtained
by erasing a retaining wall of a simplex with at least three
vertices. The set \(V\) of spherical deletions has size at
most five. Each of the two partitions therefore has at most
one class with at least three elements. Call this the large
class if present. Use only the sections for which a large
class has a recorded [contact pattern](compact_angular_shared.md).
The same field scope then holds for every large class of that
section, as in the section proof. No other transverse incidence
is removed from the parent model.

Write \(M\) for the matrix of the direct labels and squared
hyperbolic secants \(s_{ij}\) between the feet, including the
diagonal data \(G_i\) of the section. On the first side keep
the large class \(A\), decorated with the squared leg tangents
\(d_i,\ i\in A\). The number of marks of the corresponding
group is \(a=|A|-1\). A possible second large class \(B\)
uses a permutation preserving the entire matrix \(M\). Its
leg squares \(e_i\) are given for \(i\in B\).

When \(B\) exists, \(A\cap B\ne\varnothing\). At each
\(i\in A\cap B\) the two records must be compatible across
the transverse edge. The number of marks common to the two
groups is exactly \(|A\cap B|-1\). Apply the
[exact exchange test](compact_angular_alignment.md) with
this requirement at every such index. Use the
[perpendicular test](compact_angular_prisms.md) when one
leg vanishes. The zero leg fills all of \(V\), so in this
case the other class supplies exactly the shared indices.
Two zero legs are impossible. One permutation has to work at
all the indices even though the tests themselves use only the
contact records for a single index. A test with several allowed
views retains their union.

## The indices outside the second large class

Try every partition of \(V\setminus B\) into singles and
pairs, including the possibility \(B=\varnothing\). For
\(i\notin B\) the leg at \(i\) must be positive. Use the
[escape bound](compact_angular_legs.md) for a return with
at most one mark whenever \(i\in A\). Take the minimum of this
lower bound over allowed views of a recorded index. In addition,
if \(i,j\) are in different classes on the second side, then
\(e_i e_j\ge s_{ij}\). Thus for \(i\notin B\) use
\[
    e_i\ge s_{ij}/e_j\quad(j\in B),\qquad
    e_i\ge s_{ij}\quad(j\notin B\text{ in a different class}).
\]
A lower bound at least one is impossible. In the first comparison
an index in \(B\) with zero leg would already make \(B=V\).

At every \(i\in A\) let \(q_i\) be the number of other elements
of \(A\) in its class on the second side. Of the \(a\) corners
using a marked direction and this transverse edge, exactly
\(q_i\) are quadrilaterals and \(a-q_i\) have at least five sides.
This follows by looking at the two sides connecting the pair of
nonadjacent sides of the polygon. The lower bound on the squared
edge speed comes at the same time,
\[
    u_i=\tanh^2 L_i
         \ \ge\
         \left(\frac{\sqrt{d_i}+\sqrt{\underline e_i}}
                    {1+\sqrt{d_i\underline e_i}}\right)^2 .
\]
The expression is increasing in each leg. Taking the square
roots down and evaluating this formula at the lower arguments
gives a rational lower bound. At shared indices the crossing
label and the size of its group are also restricted by the
exchange test.

For instance, in the absence of the second large class at
most \(\lfloor |A|/2\rfloor\) of the \(\binom{|A|}{2}\)
pairs of indices give quadrilaterals. If \(b=|A\cap B|\),
the corresponding upper bound is
\(\binom b2+\lfloor (|A|-b)/2\rfloor\). The simultaneous
speed test can be stronger than the count alone.

The [control](../../scripts/check_compact_angular_pairs.py)
matches each large class and the actual opposite partition
in dimension eight. It compares the measured edge speeds
to the indicated lower bounds and checks the polygon sizes
directly. The computation in dimensions nine and ten keeps
complete possible classes. Surviving pairs describe necessary
conditions only.
