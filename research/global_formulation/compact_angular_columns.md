# Testing positive slack on a growing set of coordinates

The angular LP uses one explicit nonnegativity row per coordinate. Write
its other homogeneous constraints as \(Ax\geq0,\ Ex=0\). Its sole affine
row is \(1-x_{\rm total}\geq0\), and it maximizes \(x_s\) for the
coordinate \(s\) named **slack**. The script checks this form on the
registered input. The construction below only searches for points and
linear combinations of the original rows. It introduces no new geometric
hypothesis. The actual-polytope map and dimension scope are exactly those
of the input. No restriction on the support of an actual polytope is
assumed.

The script starts with the nonzero coordinates of a checked auxiliary
trial plus **slack** and **total**. The trial can violate original rows.
Only its coordinate indices are used. A verified auxiliary dual
suffices. The optional `--seed-parent` accepts an earlier registered
input bound by the current registration, with the same objective
and the same column names in order up to any appended variables.
Both preflights are checked. All restrictions, pricing and final
verification use the current input. Let \(S\) denote the current
coordinate set. The test at this step fixes \(x_j=0\) off \(S\),
retains all homogeneous constraints, and replaces the total cap by
\(x_s\leq1\). This auxiliary LP is feasible at zero. Its optimum is zero
or one by positive scaling. Any point with \(x_s>0\) extends by zero
and divides by \(\max(1,x_{\rm total})\) to give a positive point of
the full registered LP. Such a point rules out a zero upper bound from
these LP rows. It does not imply that a polytope exists.

## Integer propagation

Orient each inequality as given and each equation both ways. In an
oriented homogeneous row \(a x\geq0\), count the currently live positive
terms. When this count vanishes, nonnegativity forces every live
coordinate with negative coefficient to vanish as well. Record the
row orientation and these coordinates together, remove them and
decrement all affected counts. Every live coordinate disappears at most
once. A row without any initially live negative term cannot force a
zero and needs no counter. At termination every surviving negative
term has a surviving positive alternative in its row. This is the
fixed point of this single-row implication. It need not identify every
zero implied by combinations of rows.

If \(s\) disappears we have a restricted zero conclusion without a
solver. Otherwise the exact auxiliary solve uses the live columns.
Nonnegative rows follow from the retained units. Each nonempty
restricted equation has a negative term in one orientation, so the
same index captures all such equations. Positive proportional duplicate
inequalities and proportional duplicate equations can share a
representative, as checked by exact division by a pivot magnitude or
signed pivot, respectively. The 26 feature equations are always kept
individually with free prices, even when their projections vanish.

## Restoring a zero certificate

When the restricted LP has a checked upper bound zero, its sole
inhomogeneous row \(1-x_s\geq0\) has price zero. Expand the remaining
multipliers on the **original** rows, including the live units. The
residual vector

\[
  r=e_s+\sum_i y_i a_i
\]

vanishes on all live coordinates. Here \(a_i\) uses the original
orientation, \(y_i\geq0\) on inequalities and \(y_i\) is free on
equations. If propagation removed \(s\), take all prices initially zero.

Undo the propagation steps in reverse order. At a step with oriented
row \(a\) and removed set \(D\), add the row with multiplier

\[
  \max\bigl(\{0\}\cup\{r_j/(-a_j):j\in D,\ r_j>0\}\bigr).
\]

Every \(a_j\) in this expression is strictly negative. All positive
terms of \(a\) lie outside \(S\) or on coordinates removed earlier,
so this step cannot increase a residual already made nonpositive.
Reverse orientation on an equation simply negates the added price.
At the end \(r_j\leq0\) for all \(j\in S\).

If every remaining coordinate also has nonpositive residual, add
price \(-r_j\) on its explicit unit for **every** \(j\). This gives
the identity \(-x_s=\sum_i y_i a_i x\) on the full variable space.
The script replays this identity and the zero primal against the
original rational LP. A verified zero would concern the LP. A
geometric conclusion still requires the uniform lift and review.

Otherwise at least one omitted coordinate has positive residual.
Every feasible positive-slack point must use some such coordinate,
since \(r x\geq x_s\). The next support includes at least the
largest positive residual, with ties resolved by column index.
Additional choices use positive residuals and missing alternatives
in exhausted rows, prioritizing single outside choices. These choices
are search heuristics. All prior support indices remain available,
including those forced to zero in the current restriction. Sign
propagation restarts on the enlarged support.

With complete exact solves and no resource limits this reaches a
decision in at most \(1+n-|S_{\rm initial}|\) passes for \(n\)
coordinates. Each auxiliary LP has at most the original number of
variables and rows, with one affine cap replacing another. The
argument gives no time guarantee for a particular solver or batch.

## Running and reading a checkpoint

Use **scripts/solve_compact_angular_columns.py** through the project's
serial scientific watchdog with the parent lock and one thread.
For example the worker arguments for a first propagation batch are

    --model results/compact_distance_20261223/n9/more1lp --seed grid1 --name columns1 --closure-only --rounds 8 --batch 1200

The seed is a grid or bundle run within the same registered model.
The script binds its evidence and verifies its auxiliary optimum.
To continue with the exact LP, use the same model and

    --resume columns1 --name columns2 --rounds 8 --batch 1200 --seconds 120

The **seconds** limit applies per native solve. The **wall** option
limits the time to start another pass or allocate native solve time
and defaults to 600 seconds. Reserve additional time for replay and
file checks within the outer watchdog. The auxiliary size guard counts
at most 2,200,000 terms. A limit or undecided solve leaves a checkpoint.

Each round records the propagation steps, surviving count, most common
forcing families and next support. A signed key \(k\) in **zero_steps**
uses index \(|k|-1\) in the concatenation of the original inequalities
and equations. Negative keys reverse equations. The **partial_prices**
keys use direct zero-based indices in the same concatenation.
**first_gaps** lists up to sixteen omitted positive residuals with
column names. A continuation can also name a specific file such as
**columns1/round2.json** or **columns1/restart3.json**. The latter is
written before preparing an auxiliary solve. Only the support is
inherited. The new batch repeats the sign analysis from the frozen
original input.

Only **EXACT_LP_ZERO_VERIFIED** and **EXACT_LP_POSITIVE_POINT_VERIFIED**
in the final receipt certify a full-model result. In particular
**SLACK_SURVIVES_SIGN_CLOSURE** is an invitation to run the restricted
LP, and **COLUMNS_CHECKPOINT** records a support expansion.
