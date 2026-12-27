# Eleven scalar inequalities for compact dimension nine

The [generator](compact_circuit_pair_rows.py) appends eleven scalar
nonnegativity conditions to the [original axis budgets](compact_axis_residual_budget.md)
in the fixed dimension-nine model. Every parent variable, equation
and cone stays in place, including the 26 free feature potentials.
There is no change of occupation measure or rank hypothesis. The
proof uses the [marked endpoint reductions](compact_surviving_openings.md)
and the two overlap estimates below, pending independent review.

## Uniform map

For any hypothetical compact Coxeter nine-polytope choose the
[selected diameter pair](compact_diameter_pair.md) of the parent lift.
Average the two orientations with weight one half each. At a fixed
orientation use the same vector \(rq\), \(r=\operatorname{sech}\Delta\),
for the remote endpoint \(q\), all the edge openings at \(p\), and
the functional \(F(Z)=-rq\cdot Z\). The endpoint types are \(D_9\)
and \(E_8+A_1\), in any combination. Use the original component
moments, with zero contribution from an absent component. This
construction covers arbitrary facet counts and all finite and
disjoint wall contacts allowed by the parent. The inequalities hold
for every such lift and hence for all averages of lifts.

## Nine comparisons on the same eight axes

For each \(E_8\) axis \(i=0,\ldots,7\) use the actual opposite unit
normal \(W\), the unit dual \(U_i\), and the original normalization
\[
             \ell W=t_i p-U_i-R_i,\qquad R_i=R_I+d n .
\]
Here \(R_I\) lies in the retained part of \(E_8\), \(n\) is the
singleton unit normal and \(d\ge0\). The moment coordinates
\(\mathrm{normal\_product}_{E8,i,i}\),
\(\mathrm{centre\_transverse}_{E8,i}\) and
\(\mathrm{transverse}_{E8,i,j}\) integrate
\(\|R_i\|^2,F(R_i),R_i\cdot U_j\), respectively, on this same
endpoint. See the [normalization and signs](compact_transverse.py)
and the [axis comparison](compact_axis_residual_budget.md).

For the singleton speed \(s=\tanh K\), acuteness with its opposite
gives \(d\le s t_i\le s\). Comparison at the other endpoint of the
singleton edge gives \(F(n)\ge\tanh(K/2)\ge s/2\). The vector \(R_I\)
is a nonnegative linear combination of retained normals, so
\[
                   d^2\le 2dF(n)\le 2F(R_i).
\]
In particular the estimate is valid even when \(d=0\).
With \(C\) the inverse unit Gram matrix of \(E_8\), put
\[
 J_i=\{j\ne i:C_{jj}-C_{ji}^2/C_{ii}<4\},\qquad
 c_{ij}=2^{-20}
    \left\lceil 2^{20}\sqrt{C_{ii}C_{jj}}/C_{ij}\right\rceil .
\]
The [retained contact identity](compact_axis_residual_budget.md#one-wall-at-one-endpoint)
bounds \(\|R_I\|^2\) by \(\sum_{j\in J_i}c_{ij}R_i\cdot U_j\).
Its support test drops a contact only where its simple bond alone
would make the actual spherical replacement impossible. Thus the
eight new forms integrate
\[
           2F(R_i)+\sum_{j\in J_i}c_{ij}R_i\cdot U_j-\|R_i\|^2 .
\]
All eight old inequalities with the squared speed term are retained.

At the long tip \(i=4\), a nonzero \(R_I\) requires a single simple
bond to node 3. By the [long-tip calculation](compact_tip_circuits.md#a-missing-comparison-on-the-original-moments)
the singleton coefficient then vanishes and
\[
 h=\operatorname{sech}L_4<5/29,\qquad
 R_4\cdot U_3=3h/\sqrt{12},\qquad \|R_I\|^2=3h^2 .
\]
Since \(12(5/29)^2<(3/5)^2\), in either case the ninth row integrates
\[
                2F(R_4)+\tfrac35 R_4\cdot U_3-\|R_4\|^2 .
\]
These are exactly the nine comparisons in the
[simultaneous tip pricing check](../../scripts/check_compact_tip_circuits.py).

## Two comparisons on the physical diameter pair

Write \(D=1-\sum_I E_I\) with the sum over **all** original component
energies, \(m=N_{D9}\) and \(t\) for the strict squared hyperbolic cosine
radius coordinate. On one actual pair \(D=r^2\) and \(t=1/D\) by
the [finite-radius lift](compact_nine_strict.md). Let
\(\kappa=2/375,\ \eta=10000/1212201\).
The [two exceptional ends](compact_pair_deficit.md) and
[mixed ends](compact_mixed_overlap.md) give \(D<\kappa\) whenever
at least one end has type \(E_8+A_1\). On two \(D_9\) ends the
[inherited diameter estimate](compact_angular_contact_balance.md)
gives \(D\le\eta\).

If \(a\) indicates a pair with two \(D_9\) ends, the corresponding
mass \(m\) equals \(0,1/2,1\) according as zero, one or two ends
have this type. Hence \(a\le m\). Since \(\eta>\kappa>0\),
\[
 \begin{split}
 D&\le\kappa+(\eta-\kappa)a\le\kappa+(\eta-\kappa)m,\\
 t&\ge\kappa^{-1}-(\kappa^{-1}-\eta^{-1})a
    \ge\kappa^{-1}-(\kappa^{-1}-\eta^{-1})m .
 \end{split}
\]
Both last bounds are affine, so they survive averaging over pairs.
The proof takes reciprocals only on an actual pair. The model does
not assert a reciprocal identity after averaging. The mixed estimate
is needed here to use \(m\) in place of the older \(2m\).

## Local checks and limits

The generator's rational controls exercise every axis and each
permitted individual retained column with and without a singleton
contact when its pivot permits. They include a positive long-tip
projection. To keep these checks rational, divide each exact ratio
\((R_i\cdot U_j)/(U_i\cdot U_j)\) by the rounded \(c_{ij}\) and
check by squaring that the result is a nonnegative lower bound on
\(R_i\cdot U_j\). Use \(d^2/2\) as a lower bound on \(F(R_i)\).
The controls test each ordered pair at its closed deficit threshold
and half that value, then check the mean of the eight samples. These
are algebraic checks of the rows, with no assertion of realization.

With the [compact eight-dimensional fixture](../../scripts/check_compact_wall_example.py)
the inherited axis helper also checks the weighted transverse identity
and its unrounded upper bound at each actual \(E_8\) axis in the
fixture's quadratic field. Its long-tip residuals vanish. This
auxiliary test has no singleton and uses no dimension-nine diameter
bound. The [previous pricing results](compact_circuit_review.md#effect-on-the-stored-sdp)
separate both saved pure points from the new constraints. They do
not decide feasibility of the enlarged system or change an accepted
dimension bound.
