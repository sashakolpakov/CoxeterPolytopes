# Scalar projections of the registered two-endpoint model

Use the same ordered diameter pair and the same uniform endpoint
marginal as in the [registered full model](compact_edge_dominance_formulation.md).
The target keeps all coordinates, equations, scalar cones and the
positive deficit objective of the [earlier scalar LP](compact_edge_dominance_lp.md).
Transfer every equation, scalar inequality and PSD diagonal from the
full model whose coordinates are present in this LP. For each supported
two-by-two principal Gram matrix add its tests in the two sum and
difference directions. When the previous optimum violates the exact
determinant and its diagonals are nonnegative, also use its rational
direction obtained by rounding the off-diagonal/pivot ratio onto a
denominator-1024 grid, clipped to the unit interval in absolute value.
Each resulting inequality tests a PSD matrix against one fixed vector,
so the direction can be chosen from a previous optimal assignment.
Drop repeated rows, including repetitions modulo the inherited
equations that set individual variables to zero.

The full uniform mixed family uses the rational inverse-time tangents
at half-tangent \(3/4\) for every ordered pair of distinct axes of the
same surviving component. If \(w(t)\ge\alpha t+\beta\), use it first
on axis \(i\) with weight \(t_j\), then on axis \(j\) with weight
\(w_i\). This gives
\[
 \int x_i x_j\ge\alpha^2\int t_i t_j+\alpha\beta\int t_j+\beta\int w_i .
\]
Add the 18 exact original-coordinate separating rows of the adaptive
mixed-pair pricing at the previous optimum. Their fixed rational
coefficients have the same physical lift on every occurrence.
[Mixed-pair inequalities](compact_mixed_axial_dominance.md)

At an \(E_8+A_1\) end put \(s=\tanh L_{A_1}\). Its pure opposite and
the nonzero contact of any component closer with at least one singleton
end wall give \(t_i^2\ge(1-s^2)/(1+3s^2)\), thus
\(\rho_i=\sqrt{1-t_i^2}\le2s\). Then \(X_i\ge w_i=(1-\rho_i)/t_i
\ge1-2s\). Integrate this, the inequality \(\rho_i\le2s\), and its
square for every component axis.
[Opening argument](compact_e8_opening_rows.md)

The weighted average of the three unit duals at the tips in flow order
\(0,6,7\), with weights \(1/2,1/3,1/6\), has squared length at most
the rational \(K\) in the checker. The inverse Gram on these tips has
diagonal \((4,8,16)\) and off-diagonal \((4,6,10)\). If
\(s\le41/1000\), each tip gives
\(X_i^2\ge(1-2s)/(1+2s)>K\). This contradicts the scalar product of
the common norm-at-most-one tangent vector with the weighted average.
Consequently \(s>41/1000\) and \(s^2>(41/1000)s\).
More generally the weighted mean of the three \(X_i\) is at least
\(1-2s\). Its square is at most \(K\) times the endpoint energy in
the \(E_8\) factor. For every positive rational \(c\) this yields the
linear moment inequality
\[
 K E_{E_8}\ge(2c-c^2)N_{A_1}-4cT_{A_1}.
\]
The area of application is the complete surviving \(E_8+A_1\)
population, with every facet count and finite or disjoint opening.
[Two-tip precursor](compact_e8_bounded_star.md)

Finally every supported half-time lower bound \(w_i\ge l_i\) gives
\(t_i^2\ge 2l_i t_i/(1+l_i^2)\) in its original component
population. The scalar LP still has 26 free feature potentials.
