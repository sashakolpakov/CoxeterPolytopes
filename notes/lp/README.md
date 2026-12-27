# Linear programming for dimension bounds

The [working manuscript](../../arxiv/linear_programming_dimension_bounds/main.pdf)
of 22 December 2026 treats finite volume (**21**, sharp), compact polytopes
(**17**) and compact arithmetic polytopes (**15**).
The [reading guide](LP_READING_GUIDE.md) works through a cusp comparison
and a compact configuration.

## §3. Finite volume at a vertex of maximum height

Lemmas 3.1–3.2 supply face and chain estimates for the reduction to dimensions
22–25. Lemma 3.4 supplies the simultaneous comparisons at a maximum and
their geometric coverage. The [exact check of 5,706 systems](../../results/section_final_independent_20261222.json)
gives a nonpositive upper bound on the required positive gap.
The [calculation and reproduction instructions](../../research/global_formulation/section_results.md)
identify the source reductions used in the proof of coverage.

## §§4–6. Compact and compact arithmetic polytopes

In the combined catalogue, 167 classes are excluded by local theorems.
Each of the other 750 has a selection of inequalities on disjoint sets
of squared projection norms, with total lower bound at least one. The
record lists the selected inequalities in each of 678 compact and 72
additional arithmetic classes. [Named witnesses](../../repro/lp_dimension_bounds/disjoint_supports.json)

The compact and arithmetic model exports and exact certificates accompany
the following notes.

- [Common energy framework](existing_proof_energy_lp_master_20261118.md).
- [Compact bound 17](compact17_complete_energy_lp_recovery_20261118.md).
- [Compact arithmetic bound 15](compact_arithmetic15_global_energy_lp_recovery_20261118.md).
- [Execution contract](existing_proof_energy_lp_execution_contract_20261118.md).
- [Manuscript language revision and primary-source reading notes](manuscript_language_revision_20261119.md).

## §§7–8 and Appendix A

Section 7 treats all higher dimensions. Section 8 records the exact
verification. Appendix A and the [verification guide](../../repro/lp_dimension_bounds/README.md)
describe the comparison data and the compact graph certificates.

## Earlier editions and research history

[Hexagon v2 at commit `4bf50d76`](https://github.com/sashakolpakov/CoxeterPolytopes/tree/4bf50d7630336a1908c29257bb24455668eb835b/arxiv/linear_programming_dimension_bounds)
used corner weights for the finite-volume bound 57.
The [earlier LP formulation](UNIFORM_LP_PARADIGM.md) and
[execution evidence](existing_proof_lp_recovery_results_20261118.md)
cover that calculation. The complete older finite-volume matrix and the
repository's unuploaded bulk collection are outside this publication.

The 21–23 November search for additional finite-volume
constraints, including its experimental code, generated models and working
notes, was removed at the author's request. It established no new dimension
bound. Commit `60303a81` is the published LP-manuscript checkpoint.

The renewed diagram-by-diagram search was also removed at the author's
request. The replacement is the [global necessary-data formulation](global_formulation.md),
with [primary-source constraints](global_sources.md) and one
[research implementation](../../research/global_formulation/README.md).
Every hypothetical polytope must map into the relaxation before a solver
certificate can be used.
