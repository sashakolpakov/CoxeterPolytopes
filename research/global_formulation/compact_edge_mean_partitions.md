# Upper bounds from the mean height vector in each endpoint branch

In the \(D_9\) endpoint frame the axial wall heights \(f\) have fixed
energy \(f^TCf=E=1-r^2\). For the priced point \(r\) is deterministic.
The second normalized projection is \(x=d^Tf\) with \(d=C_{1\cdot}/2\)
in zero-based numbering. A part of an original wall partition has
probability \(m>0\) and unnormalized first moment \(p=\mathbb E[1_A f]\).
The covariance on this part is positive semidefinite. Applying this to
the positive semidefinite matrix \(C-dd^T\) gives
\[
\mathbb E[1_A x^2]\le mE-\frac{p^T(C-dd^T)p}{m}.
\]
Any valid branch interval \(L\le x\le U\) supplies a second upper bound
\((L+U)d^Tp-LUm\). Take their minimum on each part and sum it over a
whole partition. The numbered endpoint axes have nine such partitions.
The calculation also checks the overall mean and the partition consisting
of the shared label-four event and its complement.

The intervals use the parent wall table's bounds on that branch, the
original \(D_9\) opening inequalities, and, on the shared event of
the fixed input, the label-four prism inequalities. The other shared
label has mass zero. For each proposed support direction the worker
rounds nonnegative dual coefficients to rational numbers and checks
the resulting bound against the Euclidean norm. Numerical minimization
selects the coefficients. The rational bound applies throughout the
specified branch. [Opening support bounds](compact_d9_axial_atom_support.md)

A further price combines the partitions. With \(e_0\) the first standard
coordinate vector and \((w_j)_i=C_{0i}-2\,1_{i<j}\), the worker verifies
entry by entry that
\[
 C-dd^T=e_0e_0^T+\tfrac12\sum_{j=2}^{8}w_jw_j^T.
\]
For each summand choose the partition maximizing its Jensen lower bound,
then sum over the eight summands. All eight inequalities concern the
same endpoint covariance. Subtracting from \(E\) gives an upper bound on
the second axial square that never uses its old observed value. Compare
these upper bounds with the [edge-law lower bound](compact_edge_axial_rows.md).
