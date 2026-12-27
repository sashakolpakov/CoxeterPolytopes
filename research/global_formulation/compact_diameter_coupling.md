# Two diameter endpoints in the ordinary incidence census

For a compact nine-dimensional chamber choose a pair of diameter endpoints
\(p,q\) which are each limits of unique farthest vertices from strict centres
near the other. For this selection and its limiting argument see the
[diameter endpoint lemma](compact_angular_contact_balance.md#the-smaller-set-at-both-ends-of-a-diameter).
Use the [marked opening and sectional scope](compact_nine_sectional.md).
Each endpoint is of type \(D_9\) or \(E_8+A_1\). All edge lengths and
opposite-wall incidences belong to the fixed chamber. Along the interior
centres the height vector converges after normalization at the fixed maximum.
Rows in the marked model require their corresponding actual occupation lift
to have a finite endpoint limit. In particular the radius coordinate
converges to \(d^2\), where \(d=\cosh d(p,q)\).

Independently choose the same incenter as the all-vertices model. Write
\(\delta=-z^2\), \(H_v=-z\cdot v\), \(M=\sum_v H_v^2\), and
\(U=\delta/M\), the variable `face_units_0`. Each actual chamber has \(U>0\).
In the marked model replace each variable by \(U\) times the mean of its
two endpoint values. An affine constant \(a\) becomes \(aU\).
This homogenous substitution takes each complete original marked PSD
constraint to a nonnegative multiple of an average of PSD matrices.
The two models retain separate height and feature occupations. Their
component labels, wall masks, and all 26 feature definitions retain
their respective model conventions. An exact upper certificate \(U\le0\)
on the combined arrays would be sufficient to exclude the chamber.

Give endpoint type \(F\) mass \(m_F=U n_F/2\), where \(n_F\) is the
number of selected endpoints of this type. For each direction at \(F\)
use the [six original all-vertices bins](compact_angular_speed_bins.md)
on the intrinsic number \(t=\tanh L\). A left endpoint belongs to its bin.
Within a bin \([l,u)\) introduce its integrated marked observations
\(y,s,v\) of \(1,t,t^2\). Their sums over bins are the marked frame
mass, the marked direction's flow time, and the corresponding diagonal
time-product moment. The surviving primaries \(D_9,E_8,A_1\) each occur
in just one frame. Transfer position labels using the existing wall flow
map, which reverses the initial five positions on \(E_8\). Enforce
\[
 \begin{pmatrix}y&s\\s&v\end{pmatrix}\succeq0,\qquad
 ly\le s\le uy,\qquad v\le(l+u)s-luy.
\]
For each bin with component count \(c\) and old node degree \(a\), the
ordinary all-vertex count, multiplied by \(U\), dominates \(2\sum y\)
over matching marked directions. Each oriented edge end is counted
exactly once at its starting vertex. The construction uses each
model's own centre even when their two heights differ.

A \(D_9\) endpoint has a pure disjoint first opposite by the
[replayed first-opening calculation](../../scripts/check_compact_first_openings.py).
Replacing its long tip gives a neighbor of type \(D_8+A_1\). The retained
\(D_8\) walls meet the replacing wall orthogonally. Its singleton direction
is the unique way to return, so two distinct selected endpoints cannot
have the same such neighbor. At a selected \(E_8+A_1\) endpoint the
singleton also has a pure disjoint opposite and gives a neighbor of the
same type. The two diameter endpoints cannot occupy the two ends of that
same singleton edge, as they would share their complete \(E_8\) component.
This proves that the two chosen vertices and the two indicated neighbors
are distinct. Vertex occurrence counts of \(D_9,D_8,E_8\) therefore dominate
\(2m_D,2m_D,4m_E\). Edge occurrence counts of \(D_8,E_8\) dominate
\(2m_D,2m_E\), respectively.

Let \(A\) be the sum of the two scaled frame-energy variables. At the limit
\(A=U(1-1/d^2)\). With two auxiliary scalar moments introduce
\[
       \begin{pmatrix}U-A&b\\ b&U\end{pmatrix}\succeq0,\qquad
       \begin{pmatrix}b&U\\ U&s\end{pmatrix}\succeq0 .
\]
An actual lift uses \(b=U/d,s=Ud\).
The midpoint of the two selected endpoints gives
\((H_p^2+H_q^2)/M\ge(d+1)U\). For their neighbors the
[incenter contact floor](compact_angular_contact_floor.md) applies to every
pair of old walls. The resulting height-square floors in units of
\(\delta\) are \(1+(280+1)/70=351/70\) at \(D_8+A_1\) and
\(1+(1240+1)/70=1311/70\) at \(E_8+A_1\).
Consequently the total incenter height-square weight on \(D_9\) endpoints'
type and on the two-component \(E_8\) occurrences dominates
\(s+U+2(1311/70)m_E\). The two-component \(D_8\) occurrence weight
dominates \(2(351/70)m_D\).

The [row package](compact_diameter_coupling.py) supplies the exact
homogenization map and additional rational constraints. It does not create or
register combined scientific input. Its local control tests the midpoint
inequality and the ordinary census on actual edge lengths of the
eight-dimensional chamber. The residual type and neighbor statements in
dimension nine depend on the geometric source arguments and scope replay.
