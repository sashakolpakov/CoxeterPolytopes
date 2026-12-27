# A uniform LP after fixing the extremal vertex

The [proof of coverage](../../arxiv/linear_programming_dimension_bounds/main.pdf#page=11)
derives the geometric estimates and uses the pinned calculations of
Guo, Kolpakov and Zheng. [Provenance and local checks](../../repro/lp_dimension_bounds/README.md)
identify the underlying sources.
A least counterexample to the sharp bound of 21 would give strictly
positive slack in one of four LPs. Their largest optimum is exactly zero.
Here we give the [case map](section_lp.md#coverage-used-in-this-calculation)
and the arithmetic. Independent author review of the revised proof is
pending. The accepted repository bounds are unchanged.

[LP manuscript, §3, pp. 4–55](../../arxiv/linear_programming_dimension_bounds/main.pdf#page=4) · [TeX](../../arxiv/linear_programming_dimension_bounds/main.tex) · [Geometric data without multipliers](../../results/section_geometry_20261222/geometry.jsonl.gz) · [Short checker](../../scripts/check_section_geometry.py)

The [21 December source manifest](../../results/section_lp_20261221/sources.json)
pins four working notes, including `section_lp.md`. They describe the
arithmetic implication as conditional on the geometry. They are preserved
byte for byte for replay. The current manuscript supplies that argument in
[Lemmas 3.1–3.2](../../arxiv/linear_programming_dimension_bounds/main.pdf#page=4)
and [Lemma 3.4](../../arxiv/linear_programming_dimension_bounds/main.pdf#page=11).
The [60-program replay](extremal_lp.md#what-the-replay-establishes) covers
the intermediate computations. The rational projection checker alone
cannot establish that a polytope supplies these comparisons.

## Shortest proof

Choose a least counterexample. The [six chain estimates](extremal_vertex_transfer.md#how-to-reduce-the-target-to-four-dimensions)
only need to work when the dimension is at least 26 and neither
descent diagram occurs. Then chain ranks through 21 cost at least
\(1/25\) per rank with at most one loss of \(1/25\). Every higher
rank costs more than one. For a cusp, the ordinary radius bound
\(4\sqrt2-2\) already contradicts the variance lower bound
\((n-1)/6\). This avoids both the special rank-21 split and the
improved cap for cycles. The [recorded rational bounds](../../results/extremal_vertex_transfer_coupled_20261221.json)
verify the arithmetic. The stronger earlier descent is also given below.

At the marked vertex in a terminal dimension the two geometric
constructions give a single inequality
\[
 d+\|x\|^2\le B+2\sum_i w_i (u_i\cdot x-b_i),\qquad w\ge0.
\]
At a finite vertex add nonnegative multiples of the projection rows
to the energy budget. At a cusp start with
\(d+\|x-c_i\|^2\le C_i\), after subtracting the outside threshold.
Translate by \(-c_0\) and set \(B=C_0\),
\(u_i=c_i-c_0,\ b_i=(B+\|u_i\|^2-C_i)/2\) for \(i>0\).
Average the caps with weights \(w_i\) and \(1-\sum_iw_i\) at the
origin. The last weight must be nonnegative. This averaging is
essential because individual cusp comparisons need not give projection
floors. A bound on a weighted average stays a single row.

For the retained rows the entire sign test is
\[
  K_{ij}=u_i\cdot u_j,\qquad
  Kw=b,\qquad w\ge0,\qquad
  \sum w_i\le1\ \text{at a cusp},\qquad B-b^\top w\le0.
\]
Indeed \(v=\sum_iw_iu_i\) satisfies \(\|v\|^2=b^\top w\), giving
\(0<d\le d+\|x-v\|^2\le B-b^\top w\).
The case of one cap needs only \(B\le0\).
This is a sufficient test on the selected rows. It makes no assumption
about the signs of inverses of general Gram matrices.

**Arithmetic.** The [projection calculation](section_projection.py)
recovers signs meeting all original sector ceilings on the original
supports. For the [new certificate](../../results/section_geometry_20261222/reconstruction.json)
we also reselected positions in all 5,099 ideal boxes. The routine
[constructing the sets](section_centers.py) discards each box's proof
payload before building its caps. It starts at the smallest cap, adds
the position with the largest violation and solves the small system
on the enlarged set or its faces. The 35 fork comparisons retain
the original geometric rows. This considers 190,781 available positions
and aggregate rows in total. All 572 finite systems keep the selected
rows of the original calculation. The data record the family, dimension
(zero for shared tests), label, row or site indices, budget, linear term
and Gram matrix. No multiplier is stored.

The [separate verification](../../results/section_final_independent_20261222.json)
uses the unshifted coordinates and one extra equality at cusps.
There it solves \(G\lambda+\mu\mathbf1=b_{\rm raw}\),
\(\mathbf1^\top\lambda=1\) and checks \(B_{\rm raw}-b_{\rm raw}^\top\lambda-\mu\le0\)
with \(B_{\rm raw}=0\). It checks all 5,706 signs.
After translation 1,840 systems have order zero and 2,241 have order one.
Five give equality. The earlier six include the worked example
**ideal/fork/50** below. Reselecting positions makes that test strict.
Both choices give a uniform dual bound of zero. The original 16 LP
optima refer to the registered data and remain unchanged.

### Two further simplifications

* [The common Weyl vector](section_weyl.md) gives all 25 vertices in
  the last \(D_{25}\) case and explains its exact equality.
  The [sparse integer check](../../results/section_geometry_20261222/weyl.json)
  recovers the full previous comparison and its unique multipliers
  from the 38 forced walls and the active sets.
* [Two fixed distributions](section_low.md) and the isolated tangency
  comparisons give an optional analytic replacement for 1,228 tests
  on the last 90 products. The [arithmetic and case counts](../../results/section_geometry_20261222/products.json)
  cover 823 low rectangles, eight extra interval tests, two special
  \(G_2\) tests and 395 centered comparisons. The remaining 4,478
  systems include 1,540 tests on the \(s=2,\ H=1\) branch of those
  products. The separate midpoint argument is still used.
  The full 5,706-system proof checks every replaced case as well and
  does not depend on this alternative.

The [original LP](#from-simultaneous-rows-to-a-linear-program)
below explains the comparison with the previous rank model and the
exact optima. The [dependency list](#size-and-dependencies) states
which parts of the geometric proof are still supplied by the manuscript.

## Geometry of the original LP

Choose a counterexample of least dimension \(n\ge22\). If \(n\ge26\),
a finite bond \(I_2(m)\) with \(m\ge4\) gives an allowed Coxeter face of
dimension \(n-2\). Without one, an induced \(D_4\) gives a face of
dimension \(n-4\). Both contradict minimality. In the absence of both
diagrams a cusp maximum would require \((n-1)/6\le3\). At a finite
maximum the remaining chains force energy at least one. Indeed, a
single rank at least 21 already costs more than one, and the shorter
chains together cost at least \((n-1)/21\). This contradicts the
strict unit budget. See the [uniform rank argument](rank_flow.md#removing-the-infinite-tail)
and [exact tail estimates](../../results/rank_flow_descent_20261221.json).
This uses only the indicated Coxeter faces. The four possibilities
left by minimality are \(22,23,24,25\).

Fix an interior unit time vector \(z\) and mark a vertex of maximum
height. Use \(-\langle z,p\rangle/2\) at a finite unit vertex \(p\)
and \(-\langle z,\nu\rangle\) at a cusp, with \(\nu\) the least
affine null sum in the [source normalization](section_lp.md#why-choose-a-vertex-first).
Resolve ties once. At a finite maximum write \(z=E(p-x_{\rm full})\)
with \(E=-\langle z,p\rangle\). Then
all comparisons are lower bounds on the projections of the **same**
vector in an open ball. At an ideal maximum they are upper bounds on
squared distances from **one** point in the Euclidean link. Shrinking
each varying factor to the bottom of its height interval preserves
every distance upper bound. One local case consists of comparisons
that hold simultaneously. Only after fixing the case may we combine
them.

Write \(d>0\) for the available strict gap. At a finite maximum this
is \(1-\|x_{\rm full}\|^2\). At a cusp it is the excess over the
outside threshold being tested, including vertical height. The
[derivation](section_lp.md) gives two forms with \(G_{ij}=u_i\cdot u_j\).

| Case | Simultaneous comparisons | Allowed weights |
|---|---|---|
| Finite | \(u_i\cdot x\ge b_i,\quad d+\|x\|^2\le B\) | \(\lambda_i\ge0\) |
| Ideal | \(d+\|x\|^2\le 2u_i\cdot x-2b_i,\quad B=0\) | \(\lambda_i\ge0,\quad\sum_i\lambda_i=1\) |

Here \(B\) in the finite case deducts any already established cost
on omitted coordinates. Set \(v=\sum_i\lambda_i u_i\). In either
case the immediate geometric test is
\[
        0<d\le d+\|x-v\|^2
        \le B-2\lambda^\top b+\lambda^\top G\lambda=:h.
\]
For finite comparisons, subtract twice their weighted sum from the
energy budget and add \(\|v\|^2\). For ideal comparisons simply average
the caps and complete the square. Equality \(h=0\) is decisive.

## From simultaneous rows to a linear program

We can put both cases into the symmetric LP of
[§3.4](../../arxiv/linear_programming_dimension_bounds/main.pdf#page=53).
In a finite case use the Gram matrix \(G\) of the comparison
vectors, their floors \(b\) and the energy budget \(B\). At a cusp
use the squared distances \(D_{ik}\) between centers and their
caps \(C_i\). Set
\[
 M_f=\begin{pmatrix} B&-b^t\\-b&G \end{pmatrix},\quad t_f=e_0,
 \qquad (M_c)_{ik}=(C_i+C_k-D_{ik})/2,\quad t_c=\mathbf1.
\]
The LP maximizes \(\sum_j s_j\) with nonnegative vectors \(u_j\)
subject to
\[
         M_j u_j\ge s_jt_j,\qquad \sum_j t_j^t u_j=1.
\]
At a finite vertex project the common point onto the cone of the
comparison directions. At a cusp project it onto the convex hull
of the centers. The coefficients of the projection, preceded by
a one in the cone case, give the lift with a positive gap.
The rational weights from the checker, with the base coordinate
restored, satisfy \(M_j w_j=h_jt_j\), \(w_j\ge0\) and
\(t_j^t w_j=1\). Symmetry gives \(s_j\le h_jt_j^t u_j\).
Conversely \(u_j=m_j w_j\) attains equality for every mass
\(m_j=t_j^t u_j\).

The objective therefore reduces to the simplex LP
\[
   \max \sum_j h_jm_j,\qquad \sum_j m_j=1,\quad m_j\ge0 .
\]
Its dual minimizes \(H\) subject to \(H\ge h_j\) for every \(j\).
A maximizing case and \(H=\max_jh_j\) give both certificates.
For a single uniform test, take the union of cases for the four
dimensions. A least counterexample still gives unit mass on one
case. Repeated columns for shared tests can be identified by adding
their masses. This leaves **one dual variable** and 5,706 inequalities,
all satisfied by \(H=0\). The separate runs below show which dimensions
attain this bound.

The [implemented LP](section_lp.py) aggregates the intermediate
moments by sector and retains the parent constraints. It adds six
scalar inequalities beyond nonnegativity, and three mass balances.
The [exact primal and dual construction](section_lp.md#the-reduced-lp-and-its-solution)
establishes that the retained rows do not lower the computed optima.
All 26 earlier potentials are free and can be zero in this dual.

The [earlier rank LP](rank_flow_results.md#why-the-lp-fails) allowed
the global incidence counts to satisfy their budgets independently
of the marked vertex. For example, its dimension-22 disconnected
path \(A_9+D_{13}\) paid only \(0.64393\) of the unit budget.
Independent projection estimates lose the cross terms in
\(\lambda^\top G\lambda\). The common vector and the geometric
restrictions on which comparisons coexist supply the missing information.

## Exact solution

The table rounds negative numbers to six significant digits. Every zero
is exact. Each sector column restricts the mark to that sector. In the
implemented experiments the other sectors received a penalty of 100
per unit mass. A matching optimum with unit mass in the requested
sector verifies the restriction.

| Dimension | Cases including shared tests | Connected finite | Disconnected finite | Ideal | All |
|---:|---:|---:|---:|---:|---:|
| 22 | 4,048 | −0.000315255 | −0.000642026 | 0 | 0 |
| 23 | 1,146 | −0.000166025 | −0.000326794 | 0 | 0 |
| 24 | 519 | −0.00445429 | −0.0000175617 | −0.0000252078 | −0.0000175617 |
| 25 | 287 | 0 | −0.000286529 | −0.0000252078 | 0 |

The [exact optima and certificate hashes](../../results/section_lp_20261221/optima.json)
give all 16 fractions. The [replay](../../results/section_lp_20261221/replay.json)
checks every original equality and inequality, the primal and dual
objectives, the coefficient identity and complementary slackness. In
particular every alternative for a least counterexample has \(H\le0\).
This contradicts its positive gap. Together with the descent and coverage lemmas this
gives \(n\le21\) for the entire range. For sharpness the supplied
manuscript (lines 7709–7710) cites the dimension-21 example of
[Borcherds](https://doi.org/10.1016/0021-8693(87)90245-6).
The lower bound is a separate input.

### An equality case by hand

In dimension 23 consider the affine \(B_{22}\) test in Part III,
**ideal/fork/50**. The two retained positions 2 and 18 have squared
separation 8 at unit height. Both caps are 2. Thus for their centers
\(u,v\) we need
\[
 d+\|x-u\|^2\le2,\qquad d+\|x-v\|^2\le2 .
\]
Averaging gives
\[
 d+\left\|x-\tfrac12(u+v)\right\|^2
       \le2-\tfrac14\|u-v\|^2=0 .
\]
The open balls cannot meet. Either row on its own permits positive
slack. This case uses only two of the four input rows. The computed
zero refers to these fixed supporting directions. A different choice
of weights may give a strictly negative certificate for the same case.

### Size and dependencies

| Family | Local systems | Comparison rows | Positive multipliers | Equalities \(h=0\) |
|---|---:|---:|---:|---:|
| [Connected](section_connected.md) | 259 | 11,359 | 941 | 1 |
| [Disconnected](section_finite.md) | 313 | 85,497 | 1,115 | 0 |
| [Ideal](section_ideal.md) | 5,134 | 10,366 | 9,596 | 5 |
| Total | 5,706 | 107,222 | 11,652 | 6 |

The 98 shared ideal tests occur in each dimension, giving 6,000 case
masses in all. Of 5,706 distinct systems, 4,356 use at most two rows,
5,583 use at most four, and only the \(D_{25}\) test uses more than ten.
The [compact certificate](../../results/section_lp_20261221/support.jsonl.gz)
stores each sector, dimension (zero for a shared test), label, original
row indices, \(B,\lambda,b,G\), restricted to the positive coefficients.
The [exporter](../../scripts/export_section_certificate.py) checks each
extracted term against the original data and the frozen LP coefficients.
The [full comparison audit](../../results/section_charts_20261221/audit.json)
independently expands all the squares.

The calculation uses the following parts of the supplied manuscript
and the pinned verification data.

* The descent and the geometry at one maximum come from Part III.
  The numbered §3 gives aggregate face comparisons. Those comparisons
  cannot establish descent on their own.
* For \(A_n\) the presence splits use the manuscript's wall identifiers.
  For \(B_n,D_n\) we use the eliminations in F.1–F.6, including the
  quadratic \(D_{22}\) cases and the wall forcing for the final \(D_{25}\)
  pair. The latter pair reduces to a single chart by symmetry.
* For disconnected finite marks we use the prices, interval coverage,
  preliminary eliminations and the routing to the last ten cases,
  including the preliminary dimension-22 tests in `ash`. In the
  two extra frames, with \(z=E(p-x)\), the comparison normals in the
  source's scaled convention are \(-\sqrt2\,{\rm proj}_{p^\perp}z_i\).
  The common sign cancels in their Gram matrix.
* For ideal marks the original scope is precisely 5,099 box tests and 35 fork
  comparisons. The original LP retains the previously selected positions. The seed
  classification, partition into intervals, assignment of contacts,
  changes of cusp, derivative and polynomial tests and remaining
  comparisons, including `centres.maximum/top` and the ten-point
  \(D_{13}\) variance estimate, use the proofs in E.1–E.6.

The original LP multipliers were computed independently for these systems.
They need not differ from the source values. The final \(D_{25}\)
tangent is forced. Of the ideal multipliers 3,001 differ from the
source choices. As a separate check, substitution of the source
weights reproduced all 5,134 ideal margins. The
[upstream replay](extremal_lp.md#what-the-replay-establishes) checks
the earlier computational inputs. Verification of the geometry and
of exhaustive routing is still required for independent acceptance.

### Execution record

All parent equations and cones were retained. The fixed-point audits
after [conditioning](../../results/section_lp_20261221/conditioning.json)
passed in dimensions 22 through 25. The first solve command in
[the frozen driver](../../scripts/run_section_lp.py) stopped on the
first comparison of a serialized rational penalty with a Python
fraction. The [solve and replay driver](../../scripts/solve_section_lp.py)
compares canonical representations. It checked the preserved first
candidate against a recomputation and verified all original rows
using rational arithmetic. The LP data did not change.

## Reproducing the calculation

### Direct projection check

The following command checks the frozen geometric data against their
digest and reconstructs all the rational weights using only the Python
standard library. It needs neither a solver nor the upstream checkout.

```sh
python3.12 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
    --parent-lock --ledger results/section_geometry_check_fresh.json -- \
    scripts/check_section_geometry.py results/section_geometry_20261222/geometry.jsonl.gz
```

To reconstruct the simplifications, use the same pinned upstream tree
as the original calculation below, with its replay logs. Use the
following commands from the repository root with a fresh prefix.
They expect the saved December 21 sources, inputs and receipts.
The optional product audit also checks the frozen December 22 archive.
A fresh reconstruction can be compared byte for byte to the frozen
geometry file. The [LP manuscript guide](../../arxiv/linear_programming_dimension_bounds/README.md)
gives the typesetting instructions for the full paper.

```sh
#!/bin/sh
set -eu
work=$1
out=$2
run_projection_check() {
    step=$1
    shift
    python3.12 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
        --parent-lock --ledger "${out}_${step}.json" -- "$@"
}
run_projection_check rebuild scripts/rebuild_section_geometry.py "$work" "$out"
run_projection_check verify scripts/check_section_geometry.py "$out/geometry.jsonl.gz"
run_projection_check weyl scripts/check_section_weyl.py "$work" "$out/weyl.json"
run_projection_check products scripts/check_section_low.py "$work" "$out/products.json"
```

### Original LP check

For the short upper-bound check, use the saved active rows and a new
watchdog ledger. The [checker](../../scripts/check_section_certificate.py)
uses only the Python standard library. With assertions enabled it checks
symmetry and positive semidefiniteness of each retained Gram matrix by
rational elimination, signs and normalizations, all local inequalities
and the 16 maxima. Compare the printed digest and results with
[the export record](../../results/section_lp_20261221/support.json).
This check starts from the local rational data. It does not rederive
the geometric premises, the LP lift or the source rows.

```sh
python3.12 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
    --parent-lock --ledger results/section_short_fresh.json -- \
    scripts/check_section_certificate.py results/section_lp_20261221/support.jsonl.gz
```

For a full reconstruction, the driver expects the saved
[rank experiment](rank_flow_results.md#reproduction), the
[pinned sources and second implementation replay](extremal_lp.md#how-to-reproduce-the-arithmetic)
and their original receipts. They are bound in
[the source manifest](../../results/section_lp_20261221/sources.json)
and [the earlier input record](../../results/extremal_projection_20261221.json).
Use the replay working directory as the first argument and a fresh
prefix under `results/` as the second. If a reduction or replay
checkpoints, stop and follow [the continuation procedure](CONSTRAINT_WORKFLOW.md).
All four saved reductions reached a fixed point in one pass.

```sh
#!/bin/sh
set -eu
work=$1
out=$2
tables="${out}_tables"
run_section_check() {
    step=$1
    shift
    python3.12 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
        --parent-lock --ledger "${out}_${step}.json" -- "$@"
}
for family in connected finite ideal
do
    run_section_check "$family" scripts/section_local_squares.py "$work" "$tables" "$family"
done
run_section_check audit scripts/audit_section_squares.py "$work" "$tables/audit.json" \
    "$tables" "$tables" "$tables"
run_section_check freeze scripts/run_section_lp.py freeze "$out" "$tables/audit.json" \
    "$tables" "$tables" "$tables"
for n in 22 23 24 25
do
    d="$out/$n"
    run_section_check "register$n" scripts/register_global_constraint_change_20261125.py \
        --parent "results/rank_flow_20261221/$n/model.json" --input "$d/model.json" \
        --family-record "$d/family.json" --output "$d/registration"
    run_section_check "pass1_$n" scripts/prepare_conic_model_20261125.py \
        --original "$d/model.json" --registration "$d/registration/result.json" \
        --output "$d/pass1"
    run_section_check "verify$n" scripts/verify_conic_reduction_chain_20261125.py \
        --prepared "$d/pass1" --output "$d/verified" --max-stages 4
done
run_section_check condition scripts/run_section_lp.py condition "$out"
for step in solve replay
do
    run_section_check "$step" scripts/solve_section_lp.py "$step" "$out"
done
run_section_check export scripts/export_section_certificate.py "$tables" "$out"
```
