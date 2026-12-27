# Extremal vertex LP in dimensions 22–25

Research calculation. The [transfer note](extremal_vertex_transfer.md)
gives the obstruction for corner weights and the six-row descent.
The new arguments concern a vertex maximizing the height of Guo,
Kolpakov and Zheng, Part III. The full result uses their local geometry
and numerical certificates. This is a separate proof calculation,
with no change to any frozen solver input or accepted dimension.

**Result.** The simplified LP removes 1,948 of the 12,279 disconnected
cases that survive the manuscript's first estimates. It leaves all ten
last cases open. The [full replay](#what-the-replay-establishes) includes
the authors' additional geometric comparisons. Those comparisons
remain essential to the route to 21.

## What failed previously

There are three distinct issues.

1. The 26-feature projection permits mismatched supports. At rank 22
   it can match a single \(D_{22}\) to 70 triangles and 21 other
   corners. The formal vertex spends 140 against a budget of 44.
   The [exact check](../../results/extremal_vertex_transfer_coupled_20261221.json)
   covers 22–57 and a separate balance allowing the aggregate Part I
   edge inequalities with common face counts.
2. The [stronger graph LP](tail_graph_obstructions.md) also has a
   rational point at rank 57 with positive excess, about 0.123939.
   The tesseract constraints changed the required cube counts while
   allowing the old excess. The [level-5 SDP](README.md#retained-exact-obstruction-to-weaker-formulations)
   has an exact feasible point as well. No solver can find a valid
   infeasibility certificate for a feasible system.
3. The level-7 SDP actually [cuts off the level-5 witness](../../results/global_edge_closure_current/strict_strengthening_audit.json)
   on 465 equations. The [restart diagnosis](../../results/global_solver_diagnosis_completion_20261126.json)
   distinguishes a numerical stopping problem from forced zeros
   in the dual cone. A [longer multiprecision run](../../results/global_gmp_hour_checkpoint01/result.json)
   spent its 3,300 seconds in the first Newton step without completing
   an iteration. Level-7 feasibility remains open.

The new comparison retains identities shared by all directions at one
mark. For example, two inexpensive cuts in different components must
be tested at the **same** auxiliary point against **every** original
wall. The individual projection costs alone lose this test.

## Uniform lift and normalization

For a hypothetical counterexample of dimension at least 22, descend by
the faces justified in the [transfer note](extremal_vertex_transfer.md)
until the dimension is in \(22,\ldots,25\). This is conditional on the
local face and chain arguments in Part III §13. Perform all further
comparisons in that terminal polytope. Fix a single interior \(z\)
and one maximum \(v\) of \(H_z\), breaking ties once. Use either
the [finite](extremal_finite.md) or [ideal](extremal_ideal.md) formulas.
For an actual mark define
\[
 d_v=E^{-2}\quad\hbox{if finite},\qquad
 d_v=z_0^2\quad\hbox{if ideal}.
\]
Both are strictly positive. Give the polytope mass \(m=1/d_v\).
Its normalized slack is \(s=m d_v=1\). Carry this one scale through
all refinements. If several alternatives apply, choose one covering
branch. At a partition the child masses sum to the parent mass, and
so do the slacks. At simultaneous inequalities use the same mass
without splitting it. This construction also works for mixtures by
linearity. There is no uniform lower bound assumed on \(d_v\).

If incidence variables are included, multiply **all** actual incidence
counts by this same \(m\). Take their original joint Gram data and common
face marginals on that polytope. An aggregate marked count never exceeds
its corresponding total. All 26 feature balances are homogeneous
identities with unrestricted dual potentials. They receive zero
multipliers in the proof below. Do not normalize incidence excess a
second time. One could instead keep its old normalization and prove
that the marked slack must vanish, contradicting the lift. This proof
does not extend the scope of any rank-57 numerical model.

## One family of linear inequalities for both kinds of vertex

The following calculation is per unit mass. Multiply every row by
\(m\) and use scaled variables to take sums over branches.
Let \(v_i\) be fixed vectors with Gram matrix \(G\), set
\(X_i=x\cdot v_i\), \(t=\|x\|^2\), and write \(d=d_v\). Use
\[
 d+t-2X_i\le -\ell_i,\qquad
 2p^\top X-t\le p^\top Gp,\qquad p\ge0,\quad\sum_i p_i=1.
\]
The last inequality for a **fixed** \(p\) is the square of the
distance to \(\sum_i p_i v_i\). Multiply the first rows by \(p_i\)
and add the last once. Both \(t\) and every \(X_i\) cancel, leaving
\[
 d\le p^\top Gp-p^\top\ell.
\]
The same cancellation works if just the weighted sum of the first
rows is given. Never infer separate bounds from a weighted comparison.
For variable configurations, use the inequality pointwise and enclose
its right hand side uniformly on the specified branch before aggregation.

* Finite. Given \(x\cdot U_i\ge b_i\) and multipliers
  \(\lambda_i\ge0\) with \(\tau=\sum_i\lambda_i>0\), take
  \(p_i=\lambda_i/\tau,\ v_i=\tau U_i,\ \ell_i=2\tau b_i-1\).
  Here \(d+t=1\). This gives the component energy estimate below
  by restricting to a support and using its own \(1-t\).
* Ideal. Take \(x\) to be the center, and \(v_i\) to be the tested
  positions in the moving factors. For available upper bounds \(B_i\)
  on \(d+\|x-v_i\|^2+V_0\), with a common remaining contribution
  \(V_0\), put \(\ell_i=\|v_i\|^2+V_0-B_i\).
  This gives the weighted variance comparison. The Gram entries follow
  by polarization using squared distances from any one origin.

The function `tangent_cut` checks this identity on the actual rational data
of the single affine \(B\) comparisons and the tight \(D_{25}\) endpoint.
In the former it expands the two-position comparisons before forming
one weighted row. In the latter it uses the 38 walls from the printed
table and solves the 25 wall equations of each point with the time
coordinate fixed at one. The upstream argument for forcing those walls
is essential. Once present, each independent set with timelike
orthogonal line does give an actual vertex. Project an interior point
orthogonally to the line. The projection adds a nonnegative combination
of the selected normals since their positive definite Gram matrix has
nonpositive off-diagonals and entrywise nonnegative inverse. This
preserves the strict inequality at every other original wall.
The projection is timelike and future pointing by its negative inner
product with the original interior point.

## Eliminate the continuous variables first

**Finite marks.** Resolve a local geometric alternative, then use its
fixed nonnegative squared-distance multipliers. For each support \(I\)
this gives \(\sum_{i\in I} e_i\ge b_I m\). A weight \(\eta_I\ge0\)
on each such row with coverage \(c_i=\sum_{I\ni i}\eta_I\le1\)
gives the exact dual identity
\[
 -s =
 \sum_I\eta_I\left(\sum_{i\in I} e_i-b_I m\right)
 +\sum_i(1-c_i)e_i+
 \left(\sum_I\eta_I b_I-1\right)m
\]
using \(\sum e_i+s=m\). A total price of one suffices. In particular
an improved price on one component \(j\) need only reach
\(1-\sum_{i\ne j}b_i\) when the other prices are disjoint and valid
on this branch. The checker follows this replacement on the actual
start and refinement traces. When an option is forced only by excluding
its complement, the two subproofs have to cover both alternatives.

**Ideal marks.** For weights of total one, the weighted variance
inequality in the transfer note has the form \(s+V\le U\) in scaled
units, with \(s=mz_0^2\). A lower bound \(V\ge Lm\) and an upper bound
\(U\le Bm\) with \(L\ge B\) yield the analogous identity
\[
 -s=(U-s-V)+(V-Lm)+(Bm-U)+(L-B)m .
\]
Preserve equality cases, including tangency. A local impossibility
proved directly by geometry instead eliminates its branch by zero mass
and zero slack. We use Appendix E for the remaining support and height
comparisons, including displacements at a different cusp.

**Composition.** Sum the local identities with multiplier one wherever
the alternatives partition the mass. If necessary give an incompatible
branch zero mass in the actual lift. Equivalently, for nodes of the
proof tree put
\[
 -s_{\rm root} =
 \sum_{\text{internal }p}\left(\sum_{a\ {\rm child\ of}\ p}s_a-s_p\right)
 +\sum_{\text{terminal }a}(-s_a).
\]
The first terms are conservation equalities, and the last terms are
nonnegative by the respective local proofs. With the root normalized
to one this is a Farkas contradiction. When a later argument uses
several necessary comparisons, they must **all** refer to the original
maximum. No independence or probabilistic assumption is used.

The substantive inputs are the coverage of the alternatives and the
validity of the branch inequalities. The final summation does not
establish those inputs. The [pinned verifier](https://github.com/GeoTopChristy/CoxeterDimBound/tree/e62f75c70099f1cfea315871f10e6ac839b3c90f/second)
checks the finite computations using shared geometric hypotheses.
The [detailed proofs](https://github.com/GeoTopChristy/CoxeterDimBound-Proofs/blob/be8d957500c78d456587a4977d7e92b84082a5f1/Detailed-appendices.pdf)
supply the written premises. In particular, the LP calculation cannot
independently certify omitted alternatives or the existence of a
required auxiliary face.

## A four-state LP for the new finite bounds

Use the full component classification with any multiplicities summing
to the specified rank. For a component with all directions above
\(\delta\), the classical prefix argument gives a lower bound
\(L_r\delta^2\), sharpened by the centered prefixes for \(A_r\).
For \(A_r,B_r,D_r\) we can also use
\(2\delta^2/(1+K)\) by taking two directions at opposite ends.
Here \(K=1/r\) for \(A_r\), \(1/\sqrt r\) for \(B_r\) and \(D_r\)
(use the first direction and one fork tip). The singleton convention
gives multiplier one. For other types use \(\delta^2\). This includes
the unbounded dihedral family. Prices are rounded **down** in units of
\(10^{-9}\) after enclosing radicals. Combine with the current valid
component price by taking the maximum.

Let \(j=J(1/2),\ \alpha=1-1/\sqrt2,\ \gamma=J(1/\sqrt3)\).
The simultaneous-direction lemma gives these choices.

| Branch | Ordinary floor | First allowed reduction | Second allowed reduction |
|---|---|---|---|
| Exceptional component identified and handled separately | \(\gamma\) | \(j\) | \(\alpha\) |
| No exceptional label supplied | \(\alpha\) | \(j\) | Current price only |

Each reduction may be used once. In the first row every component
violating \(\alpha\) also violates \(\gamma\), so two slots suffice.
In the second row the last slot allows a hidden exceptional component.
A low finite direction needs a singleton outside its component. Without
one, disable the corresponding directional reductions. If the specified
exception has rank above one, disable both reductions because the
outside singleton would have to be that exception. Keep any
explicitly exceptional component at its prior price. A simultaneous
group price for special finite \(E_8\) copies stays intact. In the
pinned notation \(X_8\) denotes a nonspecial copy, and lower-case
letters identify a specified exception. This is unrelated to the
affine \(E_8\) count at a marked cusp.

An assignment of the reductions to components is a path through the
components in order. The state \(S\subseteq\{1,2\}\) records the slots
still available. The unit-flow LP minimizes the path cost. At the
end all four potentials are zero. In reverse order set
\[
 d_i(S)=\min\left\{p_{i,0}+d_{i+1}(S),\
      \min_{a\in S}\{p_{i,a}+d_{i+1}(S\setminus\{a\})\}\right\}.
\]
Here \(p_{i,a}\) is the combined price for that choice. Each term
bounds \(d_i(S)\) from above. Adding these inequalities along a path
bounds its price below by the initial potential. Choosing a minimizing
edge at each step attains it. The four potentials therefore solve the
LP exactly, even if flows may split. There is no tolerance or need
for a numerical optimization step. A price of \(10^9\) discharges the
energy budget. The [implementation](extremal_prices.py) also checks
1,364 small price arrays against explicit assignments.

This four-state count concerns **only** the additional allocation of
direction floors. It does not reduce the full shared-wall proof to
four states. The initial comparison uses the complete labelled input
of Appendix G. Later comparisons use simultaneous prices incident to
the same key. Counts at different checkpoints overlap and cannot be
added.

## A one-row allocation LP

There is a second way to allocate the discounts when an exceptional
singleton is known. In the notation of the finite note let the energy
factor for a component be \(F_i\), so \(e_i/m\ge F_i y_i^2\) for its
minimum direction value \(y_i\). Keep the baseline prices \(c_i\) in
units of \(1/M\), \(M=10^9\). Write \(G_i,J_i\) for the downward
rounded prices at \(\gamma,j\), respectively, including the maximum
with \(c_i\). The possible loss from \(G_i\) is bounded by
\[
 0\le l_i\le G_i-J_i,\qquad
 \sum_i l_i/F_i\le B=2M(\gamma^2-\alpha^2).
\]
Indeed the loss is at most \(M F_i(\gamma^2-y_i^2)_+\) by the common
direction estimate. Components kept at their input price need no loss
variable. This calculation only uses individual component bounds where
they are valid. Special copies with joint prices remain outside it.

Maximizing the sum of losses is fractional knapsack. Use the largest
\(F_i\) first and stop when the budget runs out. For the final rate
\(\lambda\) (zero if budget remains), the checker verifies equality
of that allocation and its dual value
\[
 \lambda B+\sum_i(G_i-J_i)(1-\lambda/F_i)_+ .
\]
It uses an upper enclosure for \(B\), lower factors for the prices and
loss inequalities, and rounds the resulting lower energy down. The
two LPs retain different restrictions. Use the larger **lower bound**
on each full input row. If both tests exclude it, count it only once.

## Proof inputs and checks

| Alternative | Written arguments required | Computational handoff |
|---|---|---|
| Descent | Part III §13, projected angles, complete endpoint alternatives and all original walls | Six starting ranks in the transfer calculation and the separate source recursion audit |
| Ideal | §14 and Appendix E, including every interval endpoint | Exact seed product, support tests, common hemispheres, pressure and cusp moves |
| Connected finite | §15.1 and Appendix F, including the allowed wall spectrum and second cusp | Chain certificates and \(B,D\) cuts. The two remaining \(D_{25}\) sets differ by the fork interchange and pass to the exact \(\rho\) comparison |
| Disconnected finite | §15.2 and Appendices G–H, including special copies, conditional prices, alternatives for the isolated node | Initial prices, simultaneous updates and 76 transitions. Two rows in each of 24 and 25 pass from the rim to short completions. Dimension 25 also requires both extra frames |

For example, the \(D_{25}\) endpoint uses
\(\rho=(24,23,\ldots,0)/70\), of squared norm one. The source
reconstructs the 25 points and solves exactly for positive multipliers.
The combined linear bound \(x\cdot\rho\ge1\) gives
\(\|x\|^2\ge2x\cdot\rho-1\ge1\). Requiring a positive numerical margin
would lose this case. The same issue arises in the first final row
in dimension 23 in the transfer note.

## Resolving an unspecified exception

The two-slot calculation allowed the price of a hidden exception
together with a second discount. This can lose a constraint. Split the
unlabelled case into the following exhaustive alternatives and take
the **minimum** of their three lower bounds.

1. No component is exceptional. Sum the prices at \(\alpha\) and
   subtract the largest eligible saving from replacing \(\alpha\)
   by \(j\). Eligibility requires an outside singleton.
2. An exceptional component has rank at least two. The short-direction
   lemma forces \(\gamma\) on every other component. Sum the prices at
   \(\gamma\) and subtract the largest saving from reverting one
   nonsingleton to its old price.
3. A singleton is exceptional. Keep its input price and apply both
   preceding allocation bounds for a specified exception to the rest.
   Test one singleton for each distinct price.

The first two steps solve a unit-capacity LP. The greatest saving is a
dual price covering every choice, and the maximizing choice attains it.
If a choice set is empty, omit the impossible case or use zero saving
for an optional reduction. The last step needs only the prices because
this estimate treats equal-priced singletons symmetrically. The
calculation keeps explicitly labelled components fixed. It also works
when an upper-case component that is allowed to be exceptional actually
is exceptional. At an unlabelled vertex the alternative with no
exception still has to be considered.

## What the shortcut saves

All counts are for **formal labelled cases**, conditional on the
starting prices and their geometric interpretations. The first two
calculations use the same 342,893 starting rows as the manuscript.
The two-slot test with the count bound removes 137,001. Keeping the
shared allowance increases this to 142,106. Resolving the unspecified
exception increases it again to **147,330**. These are cumulative.

The more informative comparison uses the manuscript's own “First
estimates” column from Table `three:tab:disconnected`.
It measures whether the new rows add information to the original
calculation. The prices in this column are simultaneous component
bounds, with any special group prices left intact.

| Dimension | Starting rows | Cut at starting prices | Source first estimates | Cut among those | Left after both |
|---|---:|---:|---:|---:|---:|
| 22 | 169,454 | 76,365 | 5,757 | 479 | 5,278 |
| 23 | 101,338 | 44,187 | 2,797 | 201 | 2,596 |
| 24 | 48,899 | 19,061 | 2,896 | 1,013 | 1,883 |
| 25 | 23,202 | 7,717 | 829 | 255 | 574 |
| Total | 342,893 | 147,330 | 12,279 | 1,948 | 10,331 |

There is a separate comparison at entry to the four component
refinement stages. These receive the first-estimate rows at 22 and 23,
and the rows **before** the first-estimate column at 24 and 25.
Matching by full branch and component key would let us skip **5,141
of 31,901 trees**, containing 86,067 of 707,999 nodes. This counts
whole trees whose starting branch is excluded without their updates.
We actually replayed the unabridged source. There is no measured
runtime saving here. The shortcuts leave all ten final rows in the
manuscript's table, including both isolated-node cases in each of
dimensions 24 and 25.

On the ideal side the two-copy argument eliminates 419 seed products
and the three-copy argument eliminates one further product in dimension
25. The single-copy height bound removes three more in dimension 24 and
one in dimension 25. This leaves 1,393, 989, 627 and 342 respectively,
or 3,351 of 3,775 across the four dimensions.

For an explicit obstruction to the ideal seed LP alone, take just
\(\widetilde B_{21}\) in dimension 22. At unit mass its height factor
is one, \(V=441/160\) and \(P=21/80\). Set \(Z=39/160>0\).
Then \(Z+V=3\) satisfies both seed inequalities, and there is no
\(\widetilde E_8\) restriction. Scaling by \(160/39\) gives unit slack.
This is a formal solution of the seed rows. The extra affine fork
comparisons impose constraints on the individual positions that this
variance total cannot express.

## What the replay establishes

All 60 entries of the authors' second implementation and the final
summary passed. The coverage check consumed all 220 TSV and 172 JSON
inputs against a 925-file manifest. The local calculation checks the
projection and all 76 transition boundaries. Every labelled starting
row has one recorded exit, including the four handoffs from the rim.
It verifies signs for 5,099 weighted ideal and 40,754 late finite
comparisons, reconstructs 35 affine fork inequalities, and checks
the ten leaves of the first final dimension-23 branch and the
zero-margin dimension-25 tangent directly. The upstream replay supplies
the branch calculations underlying those signs.

The descent and those exits imply \(n\le21\) **conditional on the
geometric premises and coverage of Part III**. The shortcuts alone
leave the last rows open. A proof using just the old incidence LP and
the shortcuts would still need additional inequalities to close them.
Independent source review and acceptance remain pending. The accepted
finite-volume LP bound remains 57.

* [Projection report](../../results/extremal_projection_20261221.json)
  and [receipt](../../results/extremal_projection_run_20261221.json)
* [Shortcut counts](../../results/extremal_shortcuts_20261221.json)
  and [receipt](../../results/extremal_shortcuts_run_20261221.json)
* Serial receipts for [ideal, connected and recursion](../../results/extremal_base1_20261221.json),
  [initial and pivot](../../results/extremal_base2_20261221.json),
  [middle, late and tail](../../results/extremal_base3_20261221.json),
  [auxiliary cases](../../results/extremal_extra_20261221.json)
  and [coverage](../../results/extremal_closure_20261221.json).

## How to reproduce the arithmetic

Use CPython 3.12 with assertions enabled in a fresh private work tree.
Download the [pinned source archive](https://codeload.github.com/GeoTopChristy/CoxeterDimBound/tar.gz/e62f75c70099f1cfea315871f10e6ac839b3c90f)
as `source.tar.gz` there and check its SHA-256
`96162bc7044de8f0f4ce425a67a78b651fac808adc8f4f34b9575dde21bd9f8a`
before extracting it with one leading path component stripped.
Use the absolute path of that directory as `work` below.
The written appendices linked above have SHA-256
`5c410f13a893c2854b848988a778ba888a4b8f9daa33385870423cf9a4eba316`.
The scripts check the pinned code and data. They do not parse the PDF.

From the repository root, use a fresh `tag` in the following serial
commands. The [adapter](../../scripts/replay_extremal_inputs.py)
checks the archive and inputs and calls the second implementation one
entry at a time. The last batch also verifies the upstream coverage index.

```sh
set -e
runner=scripts/run_bounded_scientific_long_10gb_20261123.py
source_check=scripts/replay_extremal_inputs.py
tag=results/extremal_new_replay
python3.12 -B "$runner" --parent-lock --ledger "${tag}_1.json" -- "$source_check" "$work" ideal connected recursion
python3.12 -B "$runner" --parent-lock --ledger "${tag}_2.json" -- "$source_check" "$work" initial pivot
python3.12 -B "$runner" --parent-lock --ledger "${tag}_3.json" -- "$source_check" "$work" middle late tail
python3.12 -B "$runner" --parent-lock --ledger "${tag}_4.json" -- "$source_check" "$work" right ade bigbd forkold aux
python3.12 -B "$runner" --parent-lock --ledger "${tag}_5.json" -- "$source_check" "$work" checks summary finish
python3.12 -B "$runner" --parent-lock --ledger "${tag}_run.json" -- \
  scripts/check_extremal_projection.py "$work" "${tag}_report.json" \
  "${tag}_1.json" "${tag}_2.json" "${tag}_3.json" "${tag}_4.json" "${tag}_5.json"
python3.12 -B "$runner" --parent-lock --ledger "${tag}_short_run.json" -- \
  scripts/check_extremal_shortcuts.py "$work" "${tag}_report.json" \
  "${tag}_run.json" "${tag}_shortcuts.json"
```

The [local checker](../../scripts/check_extremal_projection.py) requires
all upstream job receipts. It links the inputs, logs, metadata and
outputs by digest, checks the exact local LP substitutions and joins
the labelled transitions. The [shortcut audit](../../scripts/check_extremal_shortcuts.py)
checks the strengthened allocation against the same rows and measures
which component trees it could replace. Log timings and receipt hashes vary on replay.
The first implementation in the same archive is a separate verification
route. No production LP or SDP solver is launched by this calculation.
