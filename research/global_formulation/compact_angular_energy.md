# Using the energy only once

Use the flag scope and polygon charges of
[the component test](compact_angular_flag.md). We seek a
positive sum at every vertex. Divide all its quadratic terms by
the squared height \(H^2\). The energy share of a component
\(T\) is \(\rho_T=e_T/H^2\). These shares are nonnegative and
sum to \(1-\delta/H^2<1\). In particular the same unit of energy
cannot be allocated twice.

For a fixed choice of supports within \(T\) compute the local
\(A,B\) as in the component test. If \(B-b C_T\succeq0\), then
the contribution within \(T\) is at least
\(A(1-\rho_T)+b\rho_T\). Use several fixed choices and take
the maximum of their individual lower bounds on an interval.
Each bound is affine and so only the two endpoints of the
interval need to be tested. A further exact congruence gives
\[
      N_T=\sum_i v_i^\top v_i\preceq \lambda_T C_T .
\]
Thus \(\sum_{i\in T} X_i^2/H^2\le\lambda_T\rho_T\).
One can always take \(\lambda_T=|T|\), by projecting onto
each of the individual unit duals.

Suppose \(m\) nodes are already present and a new component
of rank \(r\) is added. Let \(x,y\) bound the **average**
of the squared dual heights divided by \(H^2\) on the two
sides, respectively. For the \(mr\) cross pairs, use the
same tangent at \(u\), with \(\alpha,\beta\) as in the component
test. The average of \(Z^2/H^2\) is at least
\(\max(0,1-x-y)\) and at most one. By Cauchy the average of
\(X_iX_j/H^2\) is at most \(\sqrt{xy}\). A common lower bound
per pair is consequently
\[
        \begin{cases}
          \alpha\max(0,1-x-y)-2\beta\sqrt{xy},&\alpha\ge0,\\
          \alpha-2\beta\sqrt{xy},&\alpha<0 .
        \end{cases}
\]
Take the best of the prescribed tangents. There is no product
of two expectations over different vertices in this argument.

Build the components in order of nondecreasing \(\lambda_T\).
If the previously used energy is \(\eta\), then its total dual
energy is at most
\[
       \eta\,\min\left(\lambda_T,
                 \max_{|U|\le m}\lambda_U\right).
\]
Divide by \(m\) for the first average bound. Use
\(\lambda_T \rho_T/r\) for the other.

Maintain a lower bound on the accumulated contribution at each
total rank and interval for the total energy. With mesh \(1/K\)
write \(j\) for the interval \([j/K,(j+1)/K)\). Adding shares
in intervals \(i,j\) leads only to intervals \(i+j,i+j+1\).
Every positive rank starts from one component, and every later
addition uses both possible target intervals below one. The
first component is added to the empty state of energy exactly
zero. The rank loop is increasing to allow all repeated copies.
Taking the least over alternatives proves the bound by induction,
including when a cheaper prefix of the same rank and interval
could not be extended by the exact original energy. The rank
\(n\) components are checked on their own, with the connected
charge. Unattained states use a sentinel greater than any
candidate in the test. A diagnostic trace need not describe
a realizable vertex.

The implementation rounds down contributions, rounds up energy
bounds and the square root of their product, and checks all
matrix comparisons with exact rational pivots. Numerical linear
algebra is used only to propose scalars and support parameters.
Only a strictly positive bound on every alternative gives a
certificate by this test. No claim is made from a failed trial.
