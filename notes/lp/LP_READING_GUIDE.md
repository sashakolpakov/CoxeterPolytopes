# Reading the linear programming proof

The [working manuscript](../../arxiv/linear_programming_dimension_bounds/main.pdf)
of 22 December 2026 gives the sharp bound **21** for finite volume
by a symmetric LP at a vertex of maximum height. The compact
and compact arithmetic bounds are **17** and **15**. See the
[edition guide](../../arxiv/linear_programming_dimension_bounds/README.md)
for the source and submission history.

## §3. Finite volume at a vertex of maximum height

The face and chain estimates of Lemmas 3.1–3.2 reduce a least counterexample
to dimensions 22 through 25. Fix one interior point and choose a vertex
of maximum height, including cusps in the comparison. A finite maximum
gives projection bounds for one vector. At a cusp the inequalities
bound distances from a single point in the Euclidean link. Lemma 3.4
specifies which comparisons hold together and why every possible
maximum reaches at least one system.

For example, a [dimension-23 cusp comparison](../../research/global_formulation/section_results.md#an-equality-case-by-hand)
uses two centers $u,v$ with $\|u-v\|^2=8$. It requires both
$d+\|x-u\|^2\le2$ and $d+\|x-v\|^2\le2$ for the same $x$ and
gap $d>0$. Averaging gives

$$
d+\left\|x-\frac{u+v}{2}\right\|^2
\le 2-\frac{\|u-v\|^2}{4}=0.
$$

The same completion of a square with rational weights bounds the gap
by a number $h_j$ in each system $j$. The dual asks for a common upper
bound $U\ge h_j$ for all $j$. The [exact calculation](../../research/global_formulation/section_results.md)
gives $U=0$ over 5,706 systems. The contradiction uses the strict
positivity of the geometric gap. Lemma 3.4 establishes coverage using the
case reductions and pinned arithmetic inputs described in §3.3.

## §§4–6. Start with one compact configuration

Fix a vertex diagram and the additional facet conditions required by the
local theorems. Choose a vertex farthest from a fixed interior point.
The geometric construction gives a tangent vector $x$ with
$\|x\|^2<1$. The connected components of the vertex diagram span
mutually orthogonal subspaces $W_j$. Put

$$
e_j=\|\operatorname{proj}_{W_j}x\|^2.
$$

These nonnegative scalars are the LP variables. Every inequality uses the
same vector $x$, and $\sum_j e_j=\|x\|^2<1$.
The local theorems give inequalities $Ae\ge c$. Each row records which
component contributions are summed and their rational lower bound.
Consider

$$
m=\min\{\mathbf1^Te:e\ge0,\ Ae\ge c\}.
$$

If $m\ge1$, the configuration cannot occur. If $m<1$, these
inequalities alone do not exclude it. A feasible LP vector need not have a
geometric realization.

## How the dual proves the contradiction

The dual seeks nonnegative multipliers $\alpha$ satisfying

$$
A^T\alpha\le\mathbf1,
\qquad c^T\alpha\ge1.
$$

The first condition limits the coefficient of each $e_j$ to one in
the chosen combination. It prevents counting an overlapping component
twice. Multiplication gives

$$
\mathbf1^Te\ge\alpha^TAe\ge\alpha^Tc\ge1,
$$

contradicting the geometric strict upper bound.

The revised article joins two local inequalities in a graph when they
use a common coordinate. An independent set therefore consists of
inequalities whose left sides use disjoint coordinates. For example,
in the rank-16 arithmetic class $A_{11}+I+T_4$, the bounds $18/25$ on
$A_{11}+I$ and $2/7$ on $T_4$ sum to $176/175$. Giving these two rows
multiplier one proves the contradiction. The witness file records a choice
for all 678 compact and 72 additional arithmetic classes requiring
norm estimates, and a local exclusion for each of the remaining 167.
[Named witnesses](../../repro/lp_dimension_bounds/disjoint_supports.json) ·
[Verification guide](../../repro/lp_dimension_bounds/README.md)

The manuscript's homogeneous formulation combines the configuration
classes into one feasibility problem. Its scaling variables express the
strict inequality without imposing a fixed positive tolerance. Local
geometric exclusions set the corresponding scaling coefficient to zero.

## §§7–8 and Appendix A

Section 7 explains why the finite-volume reduction covers all higher
dimensions. For compact polytopes the catalogues cover dimensions through
29 and Vinberg’s theorem applies above that range. Section 8 records the
exact verification. Appendix A and the [reproduction guide](../../repro/lp_dimension_bounds/README.md)
identify the inputs and checks for each argument.

## Earlier edition

The [Hexagon v2 manuscript](https://github.com/sashakolpakov/CoxeterPolytopes/tree/4bf50d7630336a1908c29257bb24455668eb835b/arxiv/linear_programming_dimension_bounds)
used corner weights to obtain 57 in finite volume. The
[earlier formulation](UNIFORM_LP_PARADIGM.md) and
[recovery records](existing_proof_lp_recovery_results_20261118.md)
document that version.
