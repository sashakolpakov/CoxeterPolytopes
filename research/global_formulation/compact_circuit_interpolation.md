# Testing all positive deficits in the small-diameter-deficit range

This is an interpolation criterion for the [133,002-cone SDP](compact_circuit_pair_results.md).
It applies when the [checker](../../scripts/check_compact_circuit_interpolation.py)
passes. Nothing is assumed about which assignments are realized.

Write \(D=1-\sum_I E_I\), \(m=N_{D9}\), \(t\) for the squared
radius coordinate, \(c_E=2/375\) and \(c_D=10000/1212201\).
Here \(E\) indexes \(E_8+A_1\) endpoints and \(D\) in a subscript
indexes \(D_9\) endpoints. Fix one type \(i\). Use the following
two rational vectors in the original coordinates.

* \(p_i\) is the exactly checked single-type point attaining \(c_i\).
* \(z_i\) has the same unit endpoint mass and deficit zero. Only the
  coordinates other than \(t\) are used. Check the original equations
  and every original cone independent of \(t\).

The placeholder \(t=0\) at \(z_i\) is never used as a feasible
radius. In fact **no finite radius is possible at zero deficit**,
since \(Dt\ge1\) is necessary.

## A single physical radius

For \(0<s\le c_i\), define every coordinate except \(t\) by
\[
 y_i(s)=(1-s/c_i)z_i+(s/c_i)p_i .
\]
Set \(t=1/s\) separately. Affinity gives deficit \(s\). Convexity
gives all 12,375 equations and the 132,999 cones independent of
\(t\). The two endpoint flow masses are \(m,1-m\), and their
flow energies are \(m(1-s),(1-m)(1-s)\), since these identities
hold at the two anchors for this fixed type.

Take \(0<s\le c_E\) and any \(m\in[0,1]\). Mix \(y_E(s)\) and
\(y_D(s)\) with weights \(1-m,m\). Their radii agree, and the same
flow identities hold. The only two radius matrices in the original
model become
\[
 \begin{pmatrix}s&1\\1&1/s\end{pmatrix},
 \qquad
 \begin{pmatrix}1/s&m&1-m\\m&ms&0\\1-m&0&(1-m)s\end{pmatrix}.
\]
The first is rank one and positive semidefinite. The second is
\[
 \frac m s(1,s,0)^\top(1,s,0)+
 \frac{1-m}s(1,0,s)^\top(1,0,s).
\]
The remaining radius condition holds since
\(1/s\ge(1-m)/c_E+m/c_D\). The same proof covers a pure \(D_9\)
point up to \(s=c_D\) using only its own anchors. Increasing \(t\)
preserves the three conditions. Thus for every \(0<s\le c_E\)
and every fixed mass, the possible radii are exactly \(t\ge1/s\).
These statements concern the radius coordinate in the SDP. They
supply no Coxeter chamber.

## The full range when the radius can vary

For fixed \(m\), put \(b=(1-m)c_E+m c_D\). The original deficit
row requires \(D\le b\). For each \(0<s\le b\), take
\(y_E(c_E s/b)\) and \(y_D(c_D s/b)\) with the same weights
\(1-m,m\), retaining the weighted mean of their radii. The result
has \(D=s\). This gives the entire interval \(0<D\le b\) at that
mass, including equality at the upper end. The radius product need
not be one for this last construction. The common-radius construction
above is what covers all \(0<D<2/375\) allowed by the new geometric
estimate.
