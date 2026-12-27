# Sharing one inverse height between the components of a vertex

Take a compact chamber in dimension nine or ten, with arbitrary
labels. Choose its incenter once as in the [contact
comparison](compact_angular_contact_moments.md). Keep all parent
measurements, rows and the 26 free feature prices. These [proposed
inequalities](compact_angular_shared_height.py) use existing
coordinates only. The geometric inputs and the new argument await
independent review.

Write \(H=-z\cdot p\) at a unit vertex, \(\delta=-z^2>0\), and
\(u=\delta/H^2\). All sums suppress the same positive factor and
common divisor \(\sum H^2\) as in the parent. The rows are
homogeneous, so zero rescaling also works. If \(E_A\) is the
energy of a component occurrence \(A\) of type \(T\), then
\[
       H^2=\delta+\sum_A E_A,\qquad E_A\ge a_T\delta .
\]
Use the rational floors \(a_T\) of the [inverse
moments](compact_angular_inverse_slots.md) and put
\(p_r=\min_{|T|=r}a_T\). In particular \(a_T\ge\rho|T|^2\),
where \(\rho=1/70\) in the target dimensions and \(1/232\) for
the eight-dimensional control. The dihedral pool includes the
entire range from label five on.

## Splitting the excess energy

Consider a list of vertices with marks, retaining multiplicities.
Suppose \(H^2\ge b\delta\) throughout the list, and split
\(H^2-b\delta=\sum_i h_i\) into nonnegative quantities at each
vertex. We have three kinds of sums
\[
         Z=\sum\delta u,\qquad F_i=\sum h_i,\qquad G_i=\sum uh_i .
\]
For every set of real numbers \(t_i\),
\[
       b^2 Z+\sum_i\left[t_i^2 F_i-bt_i(2+t_i)G_i\right]\ge0.       \tag{1}
\]
Indeed if \(bu<1\), the vertex contribution is exactly
\[
       \sum_i\frac{h_i}{1-bu}\big((1-bu)t_i-bu\big)^2.
\]
When \(bu=1\), all the \(h_i\) vanish and the contribution is
\(b^2\delta u\). This argument uses a single inverse height across
the split. Testing all prices would impose the positive
semidefinite constraint
\[
 \begin{pmatrix}
      \operatorname{diag}(F_i-bG_i) & (G_i)_i\\
      (G_i)_i^\top                 & Z
 \end{pmatrix}\succeq 0 .
\]
The entries \(F_i-bG_i\) are nonnegative and the quadratic
test at \((t,-b)\) gives (1). If such a diagonal entry vanishes,
the associated \(G_i\) is zero as well. Thus one can also read
this as \(\sum_i G_i^2/(F_i-bG_i)\le Z\), omitting zero terms.
Equal prices give the familiar single square on the full list.
The LP uses differing prices to detect when one component
could only pay its assigned energy at the expense of another.

## One mark and one rank partition

Fix a partition \(L\) of the total rank and mark an occurrence
of type \(T\). Use the column names of the [partition
comparison](compact_angular_rank_parts.md) and contact moments.
For this list write \(M,D,Z,A,R\) for the sums of
\(H^2,\delta,\delta u,E_A,uE_A\) at the marked occurrence.
Set \(a=a_T\), \(h=1+\sum_{r\in L}p_r-p_{|T|}\), \(b=a+h\).
The excess in the mark and the excess outside it give
\[
 (F_1,G_1)=(A-aD,R-aZ),\qquad
 (F_2,G_2)=(M-A-hD,D-R-hZ).
\]
Use (1) for every ordered pair of distinct entries at most
four positions apart in \(0,1/4,1/2,1,2,4,8\). Omit lists with
only one component.

The outside term can pay for the actual types of its components.
For each outside \(U\) put \(d_U=a_U-p_{|U|}\).
Subtract \(\sum_U d_U(D_{TU},Z_{TU})\) from \((F_2,G_2)\),
using the [ordered distinct pair](compact_angular_rank_pairs.md)
counts and inverse counts on this partition. For the resulting
\((F',G')\) impose \(G'\ge0\) and \(F'\ge bG'\). The remaining
summand is \(\sum_{B\ne A}(E_B-a_{\mathrm{type}(B)}\delta)\)
and is nonnegative. A second occurrence of the same type is
included. These two rows are needed only when some \(d_U>0\).

## Splitting by the type of the other component

Now fix \(T\) of rank \(r<n\) across all partitions and use
\(b=1+a_T+\rho(n-r)\). For the mark use \((A-a_T D,R-a_T Z)\)
as above, summing across partitions. For each \(U\) of rank
\(s\le n-r\) take the energy of the \(U\) occurrence over
ordered distinct pairs \(U,T\). Call its ordinary energy sum
\(V_{UT}\) and its sum with multiplier \(u\) the
[transport measurement](compact_angular_transport_pairs.md)
\(R_{UT}\). The corresponding pair counts \(D_{UT},Z_{UT}\)
sum \(\delta,\delta u\). All pair counts are symmetric with
the diagonal counting ordered distinct occurrences.

The outside term in (1) for \(U\) uses
\[
        (V_{UT}-\rho sD_{UT},\ R_{UT}-\rho s Z_{UT}).
\]
Indeed \(\sum_{B\ne A}|\mathrm{type}(B)|=n-r\) at each mark.
With \(\pi_U=a_U-\rho s\), the contributing vertices also have
\(H^2\ge (b+\pi_U)\delta\). Thus
\[
       0\le R_{UT}-a_U Z_{UT},\qquad
       (b+\pi_U)(R_{UT}-a_U Z_{UT})\le V_{UT}-a_U D_{UT}.
\]
These are additional rows on the fully debited pairs.

For \(t=1/4,1/2,1,2,4,8\) take the price of the mark to be
\(0,t/2,t,2t\) in turn. The outside prices start at \(t\).
For \(\pi_U>0\) cap the price at \(\lceil32b/\pi_U\rceil/32\).
Indeed the price \(bu/(1-bu)\) minimizing the individual
square is then at most \(b/\pi_U\). This choice only selects
a finite family of exact linear comparisons.

## Products of multiplicities

A different test uses the rank partition without a distinguished
mark. Let \(m_T\) count type \(T\) at a vertex and take any
integer linear combination \(K=\sum c_Tm_T\). For any integer \(j\)
the polynomial
\[
                    Q=(K-j)(K-j-1)
\]
is nonnegative. The same quadratic with a square at \(j+1/2\)
would add a quarter to \(Q\). Thus using integrality removes
that extra allowance. In each of the three measures
\(H^2,\delta,\delta u\), sum \(Q\) using the single and ordered
distinct pair columns. The constant multiplier is \(j(j+1)\),
the single multiplier is \(c_T^2-(2j+1)c_T\), and the ordered
pair multiplier is \(c_Tc_U\). This follows by separating
a repeated use of the same occurrence from two distinct ones
in \(m_Tm_U\). With \(M_Q,D_Q,Z_Q\) denoting the resulting
sums and \(b=1+\sum_{r\in L}p_r\), we have
\[
 M_Q\ge bD_Q,\qquad D_Q\ge bZ_Q,\qquad
 b^2Z_Q-2btD_Q+t^2 M_Q\ge0 .
\]
The last summand is \(H^2 Q(bu-t)^2\). Use
\(t=0,1/3,2/3,1\).

Choose any subset of nonsingleton ranks of \(L\) contributing
at least three parts in total. Choose one type of each selected
rank, with sign \(+1\) at the first and either sign at the others.
If \(l\) is minus the number of parts with negative sign and
\(h\) is the number with positive sign, use
\(l+1\le j\le h-2\). These are tests of the complete component
schema. They require no list of realized vertex diagrams.

## Local check

The control computes the same heights and all component energies
at the 41 vertices of the stored eight-dimensional example. It
uses the raw Gram and raw products together, which cancels the
common squared length of the roots. It records the inverse moments
on every pair before averaging, and evaluates the generated rows
in the quadratic field. This tests the implementation on that
chamber. It gives no exclusion or exact optimum in nine or ten.
