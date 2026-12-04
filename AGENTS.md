# Working in CoxeterPolytopes

Start with `README.md`, `manuscripts/README.md`, and
`docs/current_bounds_and_verification.md`. They identify the four current
submission manuscripts in three paper families, their proof maps and the retained verification inputs.
Keep the six accepted TeX editions and their historical verification records
unchanged unless the current task explicitly calls for a revision. The user's
4 November instruction places each current PDF beside its source as
`arxiv/<paper>/main.pdf`, following PseudoArithmetic. This replaces the
30 October `manuscripts/build/` layout. The concise dimension submission is
canonical in `arxiv/hyperbolic_coxeter_dimension_bounds/`; its complete
30 October proof addenda are under
`manuscripts/addenda/dimension_bounds_20261030/`. The user requested a prose
revision of both this supplement and the concise article on 5 November.
Preserve their mathematical content; the original 30 October edition remains
in Git history, while the six accepted checker inputs stay unchanged. Remove obsolete presentation
copies and assembly bookkeeping; retain exact inputs needed by current checkers.
Consolidate improvements within those paper
families; do not create a paper for each numerical increment.

The user's 23 November cleanup removes the subsequent finite-volume
additional-constraint search. Keep the LP work focused on the completed
57/17/15 bounds, their manuscript, sources and exact verification inputs.
The November LP-manuscript checkpoint is commit `60303a81`. The 35-page
Hexagon v2 source and PDF are in `arxiv/linear_programming_dimension_bounds/`.
Use `repro/lp_dimension_bounds/README.md` for the saved graph witnesses,
their exact catalogue reconstruction and the original LP inputs.
The 4 December geometric article and supplement use the v2 support graphs.
The current LP entry points are `ConstraintGraphDimension` and `LPCornerIncidence`.
Use the bounded release replay in the LP reproduction guide. Its graph proof
depends only on the current graph modules and the published catalogue and witness.

The user's 24–25 November correction replaces the renewed incremental
diagram search by a global necessary-data LP/SDP. The rejected search
since `f0ab8591` was explicitly authorized for deletion after extracting
useful mathematics and generic tools. Keep the new research together in
`research/global_formulation/`. Every model must have an explicit map
from every hypothetical polytope in the stated tail. Use complete
component schemas, shared face Gram conditions and common incidence
marginals; do not grow lists of selected vertex forests or face diagrams.
All 26 manuscript feature coefficients remain free dual potentials.
Numerical feasibility of a restricted weight search is not global
geometric coverage. The accepted bounds stay unchanged without the
complete proof and review requirements below.

## Global constraint preparation and solver gate

The user's 25 November correction requires the verified workflow in
`research/global_formulation/CONSTRAINT_WORKFLOW.md`. Freeze and register each
changed scientific model with its uniform actual-polytope lift, complete family
scope, current local-lift regressions and exact retention of the parent model's
constraints. Keep all 26 feature coefficients free. Scope changes need separate
validation rather than a false fixed-scope retention claim.

Run exact cone reductions to a verified fixed point. A partial pass or resource
limit must remain `NOT_SOLVER_READY`; resume it in a fresh bounded batch. Replay
the full reduction chain from the frozen scientific input, check the conditioning
identities, and audit again after conditioning. A production SDPA launch requires
a matching `solver_ready.json` through `scripts/run_sdpa_checkpoint_20261125.py
--preflight`. Do not manually bypass this gate through the native executable or
retired exploratory wrappers. Tiny explicit solver fixtures are only regression
tests, never research decisions. Preserve exact tiny coefficients; a numerical
tolerance cannot remove a mathematical constraint.

Check all candidates and certificates against the original scientific input.
Numerical statuses, auxiliary margins and watchdog PASS records do not update a
geometric bound. The source-review requirements below still apply.

## Evidence and claims

The selected Lean publication gate passed: two modules, two separate actual
axiom audits and nine declarations. See
`results/lean_publication_completion_20261021/manifest.json`. Do not rerun
successful modules or dependencies without a substantive reason. These are
conditional internal kernels, not complete formalizations of geometric,
literature, field or enumeration inputs. The logic maps list those premises;
printed axioms do not enumerate theorem parameters.

Finite57's bounded replacement has all 25 distinct actual PASS units and is
integrated into the primary catalogue. The current full inventory has136
scripts, nine Lean roots and one PDF job (146 total); core 11 is unchanged.
The111 other command matches remain inherited execution records. No combined
full-manuscript runtime PASS or transitive regeneration is claimed. See
`results/finite57_complete_loader_catalogue_integration_20261022.json`.
Do not rerun successful parts or modules merely to update documentation.
Preserve failures and deferrals; never credit a plan as execution.

The separate current-rule application conjunction now passed: 259 actual
scoped units, all 64 selected shards, 28,028 maps, 12,518 nonunit applications
and 83 prefixes. See `results/finite57_current_rule_release_completion_20261025.json`.
This is conditional on its explicit inherited geometric and finite-data inputs;
it is not the combined 146-job replay or a geometric formalization. Preserve
the pinned `manuscripts/revisions/finite_volume57_consolidated.tex` input.
The current human working article is `manuscripts/finite_volume57_consolidated.tex`,
with the reviewed terminal-tail lemma. Its argument is included in
the combined dimension-bound arXiv article. Do not rerun
successful unchanged jobs merely to update status documentation.

New mathematical claims require a complete argument, a source-bound review
by another author and root acceptance before updating a global bound. Distinguish
necessary forest lists from realized examples. Use one original farthest vector
throughout a component-energy argument, and check every original wall for
auxiliary geometric points. Do not assume arbitrary faces remain Coxeter or
inherit arithmeticity.

## Resource discipline

Run ONE scientific, Lean or TeX process in total, sharing
`formal/.proof-batches/exclusive.lock`. The coordinating agent owns launches;
parallel agents may inspect sources or prepare proofs/code, but must not import
workers, enumerate, test or compile independently.

The user's25October override uses measured percentages of total filesystem
capacity and physical RAM. Admit at2% free disk and15% available RAM; stop
an active job below1% free disk or6% available RAM. Gate on exact byte
ratios and record totals, percentages and the policy source hash. The old
40/6GiB admission rule is historical. Keep process-tree/RSS monitoring. Scientific
work uses `scripts/run_bounded_scientific_5gb_20261122.py` (300 seconds,
5,000,000,000 bytes process-tree RSS, one thread). The user's later
22 November request to rerun large LPs and SDPs with more time also
authorizes `scripts/run_bounded_scientific_long_5gb_20261122.py`, with
15-minute batches and the same memory, thread, lock and resource gates.
The subsequent instruction, "go up to 10GB RAM usage, no worries",
authorizes `scripts/run_bounded_scientific_long_10gb_20261123.py` for
future research batches: 900 seconds and 10,000,000,000 bytes process-tree
RSS. One thread, the shared lock and percentage admission/stop gates
remain unchanged. Preserve the actual limits recorded for earlier runs.
SDPA is requested for SDPs that fit; Gurobi may be used for LPs when an
appropriate installation and licence are available. Preserve exact
certificate checks independently of numerical solver status.
The preceding one-GiB scientific runner and historical 59-second runner remain unchanged
for retained evidence and TeX work. Lean uses `scripts/run_lean_batches_signal_safe_20261018.py`,
one module at2048MiB and one thread, then a SEPARATE actual axiom audit.
Never substitute a raw whole-project Lean build or launch parallel proof jobs.

Use `tools/run_publication_io.py` for its allowlisted publication-only I/O.
It samples process-group RSS against256MiB and uses the same percentage
resource policy; this is not an enforced heap allocation cap. Git object
inspection uses small mapped-pack/delta caches. If
monitoring access is denied, obtain appropriate execution approval rather
than bypassing monitoring.

Start a cleanup agent below2% free disk, then reassign it. After each
batch remove only owned unused build products. Preserve scientific sources,
certificates, final PDFs, evidence and history; verify byte round trips when
compressing preserved material. Never kill unrelated processes.

## Publication and reproducibility

Before every push, audit the actual Git index with
`tools/audit_public_tree.py` through the publication watchdog. Keep Lean
objects/dependencies, TeX intermediates, Python caches, generated sites and
packaging output untracked. Intentional final PDFs and verification stdout
are evidence; raw stdout may contain progress-line trailing spaces.

The public repository and Sphinx site are deployed. See
`results/publication_delivery_20261021.json`. Build Sphinx with warnings as
errors and preserve its receipt; it must not launch mathematical checks.

The bulk manifest currently binds936 scientific files in33 archives. **No
bulk asset has been uploaded.** Automatic approval review requires explicit
user authorization for this exact potentially unpublished research payload.
Do not retry or use another upload route without that authorization. The
empty revision tag is at commitb8d2cb73; the unchanged uploader requires its
working HEAD to match the actual tag. The original third-party reference PDF
was excluded before upload; `repro/EXTERNAL_INPUTS.md` documents retrieval.
Do not invent a redistribution licence or conflate byte restoration with
mathematical verification.

Local continuation notes, if present, are in
`docs/history/active_publication_checkpoint_20261021.md`. That ignored local
file preserves the detailed working checkpoint and pending research tasks;
it is not a public proof or execution record. Consult the current user task
before following any historical instruction.
