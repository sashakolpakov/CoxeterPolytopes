# Reproducing the LP dimension certificates

The [working manuscript](../../arxiv/linear_programming_dimension_bounds/main.pdf)
of 22 December 2026 gives **21** for finite volume, **17** for compact polytopes and **15** for compact
arithmetic polytopes. Section 7 treats all higher dimensions. Section 8
and Appendix A describe the exact checks and reproduction files.

### Scope of the December research files

The separate [compact dimension-ten review](../../research/global_formulation/compact_ten_height_review.md)
has its parent and final LP arrays and the scaled certificate in Git.
The [compact dimension-nine calculation](../../research/global_formulation/compact_nine_pure_results.md)
includes the original pure-opening model, the reduced scalar LP and both
rational endpoint witnesses. These data test the scalar rows and matrix
diagonals. Full SDP feasibility remains open.

The research notes also refer to local solver files. The checkout includes
selected verification records. Large intermediate models, reduction proofs
and native checkpoints from earlier stages remain local. A complete solver
preflight needs all files identified in its recorded input hashes. A saved
preflight receipt alone cannot supply those inputs.

## §3. Finite volume at a vertex of maximum height

The height construction and the case reductions originate in joint work
by Lizi Guo, Alexander Kolpakov and Fangting Zheng. For provenance,
the supplied December draft develops these in Part III. The [extended
calculations](https://github.com/GeoTopChristy/CoxeterDimBound-Proofs/blob/be8d957500c78d456587a4977d7e92b84082a5f1/Detailed-appendices.pdf)
and the [data and verification programs](https://github.com/GeoTopChristy/CoxeterDimBound/tree/e62f75c70099f1cfea315871f10e6ac839b3c90f)
identify the original inputs. The working article derives the geometry
in §3. The finite calculations still use pinned files from that repository.

The [descent](../../arxiv/linear_programming_dimension_bounds/main.pdf#page=4)
leaves dimensions 22 through 25. The
[case reductions](../../arxiv/linear_programming_dimension_bounds/main.pdf#page=11)
give simultaneous comparisons and the
[symmetric LP](../../arxiv/linear_programming_dimension_bounds/main.pdf#page=53)
gives upper bound zero on a strictly positive gap. The connected
reduction also uses 28 quadratic checks in dimension 22.

For the local verification stages use the same private work tree as
the [intermediate computations](../../research/global_formulation/extremal_lp.md#how-to-reproduce-the-arithmetic).
Set `work` to the directory containing `partIII/`, and use a fresh ledger
name on replay. Run each command separately under CPython 3.12.

```sh
runner=scripts/run_bounded_scientific_long_10gb_20261123.py
python3.12 -B "$runner" --parent-lock --ledger results/local_cone.json -- scripts/check_connected_reductions.py "$work" --stage cone
python3.12 -B "$runner" --parent-lock --ledger results/local_finite.json -- scripts/check_disconnected_reductions.py "$work" --stage routing
python3.12 -B "$runner" --parent-lock --ledger results/local_ideal.json -- scripts/check_ideal_reductions.py "$work" --stage routing
```

The [connected check](../../results/height_connected2_20261223.json)
reconstructs the final exclusions and the equality on 25 active sets.
The [disconnected check](../../results/height_disconnected2_20261223.json)
verifies table transitions and budgets. The
[ideal check](../../results/height_ideal2_20261223.json) recomputes the
link multisets and checks their partition. Each driver pins the same
925 manifest entries. To repeat a specific intermediate calculation,
replace its local stage with a worker name from the corresponding
[connected](connected_reductions.py), [disconnected](disconnected_reductions.py)
or [ideal](ideal_reductions.py) schedule. The three local checks alone
do not replay every intermediate elimination.

The [21 December inputs](../../results/section_lp_20261221/sources.json)
include the original four working notes. Their conditional statements
describe the scope of the standalone check.

For a short arithmetic replay, run the following from the repository root
with Python 3.12, the macOS watchdog utilities and a fresh ledger path.
The [checker](../../scripts/check_section_geometry.py) reads the
[frozen geometric data](../../results/section_geometry_20261222/geometry.jsonl.gz)
and solves for the rational weights using the standard library.

```sh
mkdir -p formal/.proof-batches
python3.12 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
    --parent-lock --ledger results/section_geometry_check_fresh.json -- \
    scripts/check_section_geometry.py results/section_geometry_20261222/geometry.jsonl.gz
```

The [22 December check](../../results/section_final_independent_20261222.json)
covers 5,706 systems, with five exact equalities. It uses reselected
positions in the ideal boxes. The [original LP optima](../../results/section_lp_20261221/optima.json)
and [exact replay](../../results/section_lp_20261221/replay.json) refer to
the 21 December systems. Both calculations give a largest upper bound
of zero. The [full reproduction instructions](../../research/global_formulation/section_results.md#reproducing-the-calculation)
describe how to rebuild the data and replay the original LPs.
Independent review of geometric coverage remains necessary.

## §§4–6. Graph certificates for the compact bounds

Each compact or compact arithmetic configuration has one list of local
inequalities. The [published certificate](disjoint_supports.json) identifies
750 classes by their selected inequalities and 167 by the local theorem
excluding them. The compact catalogue in dimensions 18–29 is shared by both
arguments. The combined catalogue adds the arithmetic cases in dimensions 16
and 17.

### Exact catalogue and LP replay

Run these commands in order from the repository root with Python 3.11 or
later. The repository watchdog uses the macOS resource utilities `vm_stat`,
`sysctl` and `ps`. The first command creates its local lock directory in a
fresh checkout. Both checks use Python's standard library and the archived
files in this repository.

```sh
mkdir -p formal/.proof-batches
python3 -B scripts/run_bounded_scientific_5gb_20261122.py --parent-lock -- scripts/check_lp_disjoint_witness.py
python3 -B scripts/run_bounded_scientific_5gb_20261122.py --parent-lock -- scripts/check_lp_revision_support_graph.py
```

The [first checker](../../scripts/check_lp_disjoint_witness.py) reads the saved
choices and the combined catalogue. For each selection it checks the names of
the local theorems, disjointness of the component supports and a sum of rational
lower bounds at least one. For each local exclusion it checks the cited theorem
against that class. It also reads the archived candidate to compare its 3,323
row multipliers with the saved choices. The two selections agree on 742 of
the 750 classes.

The [second checker](../../scripts/check_lp_revision_support_graph.py) computes
the largest disjoint sum in each class. It reconstructs the labelled primal
and dual rows and checks them against both archived matrices. It checks the
archived rational LP multipliers and compares the combined certificate it
generates byte for byte with the published file. The output gives 678 compact
classes and 72 additional arithmetic classes with disjoint sum at least one.
In 69 classes the largest disjoint sum is exactly one. The certificate SHA-256
is `5a8a96974434046a8f3717990f0b5f9a6c67bf7b7fe926cdd074644335e0e168`.
To save a second copy, append `--certificate PATH` to the second command and
give a fresh filename in an existing directory.

Both commands passed in a checkout containing the release files and the
tracked input archives. [Direct witness replay](../../results/lp_graph_v2_witness_replay_20261203.json) ·
[Catalogue reconstruction](../../results/lp_graph_v2_catalogue_reconstruction_20261203.json)

The archived catalogues specify the applicability hypotheses and cite the
local results. Both checks take those results and the exhaustiveness of the
catalogues as geometric inputs. Each archive's `verified.json` binds the
catalogue, both matrices and the original candidate to their SHA-256 hashes.
[Compact archive](../../results/existing_proof_compact17_energy_master01_20261118/)
· [Combined archive](../../results/existing_proof_arithmetic15_energy_master01_20261118/)

## Historical Hexagon v2 verification

The [3 December edition at commit `4bf50d76`](https://github.com/sashakolpakov/CoxeterPolytopes/tree/4bf50d7630336a1908c29257bb24455668eb835b/arxiv/linear_programming_dimension_bounds)
used a finite-volume bound of 57. Its [submission receipt](../../release/linear_programming_dimension_bounds/hexagon_v2_20261203.json)
identifies the submitted source. The Lean release covers that incidence
argument and the compact graph certificates. The height comparisons in
the current §3 use the separate rational check above.

The [incidence theorem](../../formal/CoxeterProofs/LPCornerIncidence.lean)
counts the same corners in two orders. A triangle receives weight at
least two and a quadrilateral at least one. For a larger face with
`s` sides, nonnegativity suffices for its lower bound `5 − s`.
Summing over faces and then over vertices contradicts the strict
incidence excess when the estimates hold in dimension at least 58.

For the compact bounds the [graph theorem](../../formal/CoxeterProofs/ConstraintGraphCertificate.lean)
identifies independence with disjoint coordinate supports. It permits
real-valued component energies and checks rational lower bounds.
The [Lean reader](../../formal/CoxeterProofs/ConstraintGraphReplay.lean)
reads the published catalogue and witness, resolves class and row names,
and checks the exact total on each selected family. In the remaining
classes it looks up the local exclusion identifier. The [dimension theorems](../../formal/CoxeterProofs/ConstraintGraphDimension.lean)
use Vinberg's ceiling 29 and coverage at each dimension from 18 through 29
to deduce 17. They apply that result before using the additional arithmetic
classes in dimensions 16 and 17 to deduce 15.

The catalogue census is an executed Lean calculation. The graph inequality
and the conditional dimension deductions are theorems checked by the Lean
kernel. The geometric realization of the incidence data, the class coverage,
the common-vector local inequalities and the geometric exclusions are inputs
from the papers. The dynamic-programming maximum and the count of 69
classes attaining exactly one are checked by the Python reconstruction above.

All four modules compiled for this release. Separate audits printed eight
declarations and used only the standard foundational axioms.

From the repository root, verify the [release records](../../results/lp_lean_release_20261204/manifest.json)
with Python 3.11 or later:

```sh
python3 -B scripts/check_lean_constraint_graph_release.py --recorded release_20261204
```

For a fresh Lean run, use the pinned toolchain and a new tag on a macOS
host with the repository watchdog utilities. Each module has a bounded
compile step and a separate axiom audit. The audit re-elaborates the reader
and prints its actual census. The wrapper checks the SHA-256 of both data
files before and after the run.

```sh
python3 -B scripts/check_lean_constraint_graph_release.py --run local_graph_check
```
