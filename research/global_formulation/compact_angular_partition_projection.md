# Eliminating singleton parts from the facet equations

The [partition and incidence equations](compact_angular_flag_groups.md)
admit an exact linear substitution. Keep the ordinary face series and,
at each dimension, the counts of partitions with no part equal to one.
For quadrilaterals keep only the counts in dimension two. All other
partition, near, direct and quadrilateral counts follow from these data.

## Deleting walls

For retaining types \(R,S\) of ranks \(n-k,n-d\), with \(k\le d\),
let \(M_{RS}\) count the subsets of \(d-k\) walls whose deletion from
\(R\) gives \(S\). Include singleton components and count repeated
occurrences separately. At equal ranks use the identity matrix.
These are the ordinary [face-series coefficients](compact_angular_face_series.md).
In particular \(m_{RS}=M_{RS}\) for one deletion. For \(d>k\),
\[
 \sum_{U\text{ of rank }n-d+1} M_{RU}m_{US}=(d-k)M_{RS}.
\]
Each deleted subset has \(d-k\) choices for its last wall. This also
holds with the dihedral tags fixed. Write \(v_R\) for the ordinary
vertex count of type \(R\) at rank \(n\). The vertex incidence total
of faces of type \(S\) is \(C_S=\sum_R M_{RS}v_R\).

## Inverting restriction

Encode the partition counts of a \(d\)-face population by
\[
 P_S(x)=\sum_{A\vdash d}p_{S,A}\prod_{a\in A}x_a ,
 \qquad 1\le a\le4 .
\]
Deleting one direction acts by
\[
 L=\partial_{x_1}+2x_1\partial_{x_2}
               +3x_2\partial_{x_3}+4x_3\partial_{x_4}.
\]
The facet equations are \(LP_S=\sum_U m_{US}P_U\).
Set \(P_S=C_S x_1^d\) in dimensions zero and one. The equations
then hold also for \(d=1,2\) by the deletion identity and the
vertex totals.

Keep \(x_1\) and change the other three variables to
\[
 Y_2=x_2-x_1^2,\qquad
 Y_3=x_3-3x_1x_2+2x_1^3,\qquad
 Y_4=x_4-4x_1x_3+6x_1^2x_2-3x_1^4 .
\]
This triangular change is invertible. Direct differentiation gives
\(Lx_1=1\) and \(LY_j=0\). For a partition \(\lambda\) into parts
from \(\{2,3,4\}\), write \(k=\sum_{a\in\lambda}a\) and
\(Y_\lambda=\prod_{a\in\lambda}Y_a\). Define
\[
 A_{S,\lambda}=\sum_{R\text{ of rank }n-k}M_{RS}p_{R,\lambda}.
\]
Then the full inverse is
\[
 \boxed{\displaystyle
 P_S=C_S x_1^d+
 \sum_{\substack{\lambda\ne\varnothing\\ k\le d}}
 A_{S,\lambda}x_1^{d-k}Y_\lambda .}
\]
Indeed at \(d=k\) setting \(x_1=0\) gives precisely the retained
coefficients \(p_{S,\lambda}\). In higher dimensions \(L\) multiplies
each coefficient by \(d-k\) and lowers the power of \(x_1\) by one.
The deletion identity therefore gives the displayed coefficient
uniquely. Conversely the formula satisfies every facet equation.
Setting every \(x_j=1\) gives \(C_S\), as required.

## Other counts and inequalities

For \(B\) start at \(k=1\) with the vertex counts weighted by the
number of single deletions giving \(R\) at or adjacent to a heavy
bond. For \(D\) start at \(k=2\) with the vertex counts weighted by
the number of deletions of both endpoints of a heavy bond giving \(R\).
For \(W\) start at \(k=2\) with the retained quadrilateral counts
\(W_R\). Each of these three arrays \(Z\) satisfies
\[
 Z_S=\sum_{R\text{ of rank }n-k} M_{RS} Z_R.
\]
This solves its recurrence with factor \(d-k\) by the same last-wall
count. The mixed heavy count \(X_S\) already uses only the face series.

Several rows require no polynomial expansion. Taking derivatives at
\(x_1=x_2=x_3=x_4=1\), and writing subscripts for partitions with
\(S\) understood, gives
\[
 G_2=A_2-3A_3+6A_4,\qquad G_3=A_3-4A_4,\qquad G_4=A_4,
 \qquad 3T_S=A_2,\qquad
 \sum_A\binom{m_4(A)}2p_{S,A}=A_{44}.
\]
Use zero when the partition exceeds \(d\). For the last identity
take half the second derivative in \(x_4\).

Impose nonnegativity of **every** monomial coefficient of the
reconstructed \(P_S\), including those with singleton parts.
For example in dimension four the coefficient of \(x_2x_1^2\)
requires \(A_2-3A_3+6A_4-2A_{22}\ge0\). Keep the signs of the
retained counts and substitute the formulas into every other
original row, including the ambient partition and polygon census
equalities. The reconstructed \(B,D,W\) are nonnegative sums of
nonnegative counts. Restricting a feasible point and then applying
these formulas restores it uniquely. This proves equivalence at the
same ordinary scale and leaves the objective and feature prices
unchanged.

## Recovering the odd-dimensional face populations

There is a second independent substitution. Let \(u\) be the vector
of ordinary face counts by full retaining type, using the coefficients
of the unshifted face series at each rank. Group its entries by face
dimension \(d=n-r\). Write \(E\) for the operator of one wall deletion,
so \((Eu)_S=\sum_U m_{US}u_U\). It raises dimension by one and
\(E^{n+1}=0\). The entries of \(E^h/h!\) between dimensions differing
by \(h\) are \(M_{RS}\).

Let \(J\) multiply dimension \(d\) by \((-1)^d\). For every target
type \(S\), the alternating sum of all its incident face counts,
including the target faces themselves, is \((e^E Ju)_S\).
Euler's relation in every type is therefore \(e^E Ju=u\). This is
the equality \(h_0=h_d\) in each population. Since \(JE=-EJ\),
it is equivalent to \(J e^{-E/2}u=e^{-E/2}u\). The odd-dimensional
part of \(e^{-E/2}u\) must vanish, giving
\[
 \cosh(E/2)u_{\rm odd}=\sinh(E/2)u_{\rm even},\qquad
 \boxed{u_{\rm odd}=\tanh(E/2)u_{\rm even}.}
\]
The hyperbolic cosine series has an inverse since its constant term
is one. All series terminate after degree \(n\). For dimensions
through ten, multiply the unordered deletion matrices \(M\) for
gaps \(1,3,5,7,9\) by \(1/2,-1/4,1/2,-17/8,31/2\), respectively,
and sum the contributions from even dimensions.

In fact this substitution recovers the full symmetry of the
\(h\)-vectors. Let \(Z_t\) multiply dimension \(d\) by \(t^d\).
The vector of \(h\)-polynomials is \(H(t)=e^E Z_{t-1}u\), since a
\(k\)-face contributes \((t-1)^k\) to each containing face.
Using \(Z_t E=tE Z_t\) and \(Ju=e^{-E}u\) gives
\[
 Z_t H(1/t)
   =e^{tE} Z_{1-t}u
   =e^{tE} Z_{t-1}e^{-E}u
   =e^E Z_{t-1}u
   =H(t).
\]

To return to the shifted series, use
\[
 b_{r,\mu}=\sum_{R\text{ of rank }r} u_R
               \prod_{T\ne A_1}\binom{m_T(R)}{m_T(\mu)} .
\]
Here \(m_T\) counts occurrences of type \(T\). Restore the ordered
pair convention by doubling the coefficient of a repeated pair.
Retain the original signs and bounds on both sets of coefficients
and substitute in all remaining rows, including the angle sums.
This parity identity concerns ordinary face counts. The partitions
and quadrilateral seeds above still use their own reconstruction.
