# Linear programming certificates for dimension bounds of hyperbolic Coxeter polytopes

Alexander Kolpakov’s working revision of 25 December 2026 treats
finite volume (**21**, sharp), compact
polytopes (**17**) and compact arithmetic polytopes (**15**).
[74-page manuscript](../../arxiv/linear_programming_dimension_bounds/main.pdf) ·
[TeX and bibliography](../../arxiv/linear_programming_dimension_bounds/README.md)

## Which proof to follow

| Bound | Argument in the manuscript | Evidence |
| --- | --- | --- |
| Finite volume, 21 | [Section 3, pp. 4–55](../../arxiv/linear_programming_dimension_bounds/main.pdf#page=4) reduces a least counterexample to dimensions 22–25 and compares all vertices with one of maximum height. Every applicable system gives a nonpositive upper bound on a strictly positive gap. | [Geometric reductions and exact results](../../research/global_formulation/section_results.md) |
| Compact, 17 | In §§4–5, an actual polytope of dimension 18 through 29 gives a configuration in the compact catalogue. Local theorems exclude 151 classes. Each of the remaining 678 has a set of inequalities with disjoint supports and total lower bound at least one. Vinberg’s upper bound covers larger dimensions. | [Compact catalogue and premises](../../results/existing_proof_compact17_energy_master01_20261118/catalogue.json) |
| Compact arithmetic, 15 | In §6, the field and diagram reductions supply the classes at ranks 16 and 17. Local theorems exclude 16 additional classes and disjoint inequalities exclude 72. Dimensions 18 and higher use the compact argument. | [Combined catalogue and premises](../../results/existing_proof_arithmetic15_energy_master01_20261118/catalogue.json) |

## §3. Finite volume at a vertex of maximum height

Lemmas 3.1–3.2 prove the descent. Lemma 3.4 gives the geometric
comparisons and their finite reductions. In [§3.4](../../arxiv/linear_programming_dimension_bounds/main.pdf#page=53)
projection onto a cone or a convex hull gives a symmetric LP and
a single bound on the gap. The largest bound over the 5,706 systems
is exactly zero. Independent author review of the revised proof is pending.
[Exact LP optima](../../results/section_lp_20261221/optima.json) ·
[Rational comparison data](../../results/section_geometry_20261222/geometry.jsonl.gz) ·
[Arithmetic check](../../results/section_final_independent_20261222.json)

## §§4–6. Compact and compact arithmetic polytopes

For the two compact bounds, fix the original tangent vector at the
farthest vertex. Its squared projections onto orthogonal components are
nonnegative and sum to less than one. Each inequality has a rational
lower bound and lists the components it uses. In the intersection graph,
two inequalities are adjacent exactly when they use a common component.
An independent set therefore counts each squared projection at most
once. A total lower bound of one already contradicts the strict upper
bound. In the rank-16 class $A_{11}+I+T_4$, for example, one
inequality uses $A_{11}$ and $I$ together and gives $18/25$.
A second uses $T_4$ alone and gives $2/7$. Their sum is $176/175$.
[§4 of the manuscript](../../arxiv/linear_programming_dimension_bounds/main.tex)

## Dimension ranges and verification

Section 7 explains the exclusions in all higher dimensions. Section 8
records the exact verification, and Appendix A identifies the sources
and reproduction files. For the compact bounds the published witness names
the selected rows in each of 750 classes and the applicable local exclusion
in each of 167 others. Checking a selection requires its supports and
rational lower bounds. Finding a largest selection or recovering the
original LP multipliers is a separate calculation. The geometric validity
of the local inequalities and the exhaustiveness of the catalogues come
from the written proofs. [Witness](../../repro/lp_dimension_bounds/disjoint_supports.json) ·
[Reproduction](../../repro/lp_dimension_bounds/README.md) ·
[Geometric proofs and supplement](../../arxiv/hyperbolic_coxeter_dimension_bounds/ADDENDA.md)

## Earlier editions

[Hexagon v2 at commit `4bf50d76`](https://github.com/sashakolpakov/CoxeterPolytopes/tree/4bf50d7630336a1908c29257bb24455668eb835b/arxiv/linear_programming_dimension_bounds)
is the 3 December edition with the corner-weight proof of 57.
Its [submission receipt](../../release/linear_programming_dimension_bounds/hexagon_v2_20261203.json),
[finite-volume records](../../notes/lp/existing_proof_lp_recovery_results_20261118.md)
and [graph certificate replay](../../results/lp_graph_v2_witness_replay_20261203.json)
identify the evidence for that edition.

The four-file working edition reviewed on 18 November and its PDF are
preserved at commit `60303a81`. Its dated review and build reports refer
to that checkout. The 36-page arXiv v1 is a later edition.
[November working source and PDF](https://github.com/sashakolpakov/CoxeterPolytopes/tree/60303a812fd7cb4e590cdc287810e26a291b4c25/manuscripts/linear_programming_dimension_bounds) ·
[Working-edition review](../../audit/lp_manuscript_citation_ack_completion_20261118.json) ·
[arXiv v1 source and PDF](https://github.com/sashakolpakov/CoxeterPolytopes/tree/53390290aed186f8040d1fa37ebe7d21ea8dddbb/arxiv/linear_programming_dimension_bounds)
