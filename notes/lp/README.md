# Linear programming for dimension bounds

The completed LP arguments recover **57** for finite volume, **17** for
compact polytopes and **15** for compact arithmetic polytopes. They combine
proved local inequalities on exhaustive configuration classes. Deriving those
local theorems from elementary Gram conditions, or improving the bounds,
remains separate work.

Read these in order:

1. [Short reading guide](LP_READING_GUIDE.md): the variables, primal and dual
   problems, diagram marks, and dimension monotonicity.
2. [The uniform LP formulation](UNIFORM_LP_PARADIGM.md): the common
   certificate argument and the different inputs in each of the three cases.
3. [Completed recoveries and execution evidence](existing_proof_lp_recovery_results_20261118.md):
   the exact results and their limitations.
4. [The 35-page manuscript](../../arxiv/linear_programming_dimension_bounds/main.pdf)
   gives the detailed proofs. The [verification guide](../../repro/lp_dimension_bounds/README.md)
   explains how to replay its compact and arithmetic graph certificates.

In the combined catalogue, 167 classes are excluded by local theorems.
Each of the other 750 has a selection of inequalities on disjoint sets
of squared projection norms, with total lower bound at least one. The
record lists the selected inequalities in each of 678 compact and 72
additional arithmetic classes. [Named witnesses](../../repro/lp_dimension_bounds/disjoint_supports.json)

The formulation notes give the individual models:

- [Common energy framework](existing_proof_energy_lp_master_20261118.md).
- [Compact bound 17](compact17_complete_energy_lp_recovery_20261118.md).
- [Compact arithmetic bound 15](compact_arithmetic15_global_energy_lp_recovery_20261118.md).
- [Execution contract](existing_proof_energy_lp_execution_contract_20261118.md).
- [Manuscript language revision and primary-source reading notes](manuscript_language_revision_20261119.md).

The compact and arithmetic model exports and exact certificates accompany
these notes. The finite-volume record also depends on previously retained
finite data; its complete older matrix and the repository's unuploaded bulk
collection are not included in this publication. A build receipt establishes
typesetting, not a new mathematical replay.

The retained LP work concerns these completed bounds and their required
inputs. The subsequent 21–23 November search for additional finite-volume
constraints, including its experimental code, generated models and working
notes, was removed at the author's request. It established no new dimension
bound. Commit `60303a81` is the published LP-manuscript checkpoint.

The renewed diagram-by-diagram search was also removed at the author's
request. The replacement is the [global necessary-data formulation](global_formulation.md),
with [primary-source constraints](global_sources.md) and one
[research implementation](../../research/global_formulation/README.md).
Every hypothetical polytope must map into the relaxation before a solver
certificate can be used. The retained bounds remain 57/17/15.
