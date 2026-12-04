# Linear programming certificates for dimension bounds of hyperbolic Coxeter polytopes

The reference text is Alexander Kolpakov’s 35-page Hexagon v2. The
submission and the working manuscript share one TeX source. Edit that source
when changing the proof. [Manuscript](../../arxiv/linear_programming_dimension_bounds/main.pdf) ·
[TeX and bibliography](../../arxiv/linear_programming_dimension_bounds/README.md)

## Which proof to follow

| Bound | Argument in the manuscript | Evidence |
| --- | --- | --- |
| Finite volume, 57 | In §3, sum the corner weights over two-faces and then over vertices. The rank-58 networks, ideal-vertex estimates and higher-dimensional inequalities contradict the strict incidence inequality throughout the tail. | [Finite-volume certificate records](../../notes/lp/existing_proof_lp_recovery_results_20261118.md) |
| Compact, 17 | In §§4–5, an actual polytope of dimension 18 through 29 gives a configuration in the compact catalogue. Local theorems exclude 151 classes. Each of the remaining 678 has a set of inequalities with disjoint supports and total lower bound at least one. Vinberg’s upper bound covers larger dimensions. | [Compact catalogue and premises](../../results/existing_proof_compact17_energy_master01_20261118/catalogue.json) |
| Compact arithmetic, 15 | In §6, the field and diagram reductions supply the classes at ranks 16 and 17. Local theorems exclude 16 additional classes and disjoint inequalities exclude 72. Dimensions 18 and higher use the compact argument. | [Combined catalogue and premises](../../results/existing_proof_arithmetic15_energy_master01_20261118/catalogue.json) |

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

Section 8 records the exact verification. The published witness names
the selected rows in each of 750 classes and the applicable local exclusion
in each of 167 others. Checking a selection requires its supports and
rational lower bounds. Finding a largest selection or recovering the
original LP multipliers is a separate calculation. The geometric validity
of the local inequalities and the exhaustiveness of the catalogues come
from the written proofs. [Witness](../../repro/lp_dimension_bounds/disjoint_supports.json) ·
[Reproduction](../../repro/lp_dimension_bounds/README.md) ·
[Geometric proofs and supplement](../../arxiv/hyperbolic_coxeter_dimension_bounds/ADDENDA.md)

## Earlier editions

The four-file working edition reviewed on 18 November and its PDF are
preserved at commit `60303a81`. Its dated review and build reports refer
to that checkout. The 36-page arXiv v1 is a later edition.
[November working source and PDF](https://github.com/sashakolpakov/CoxeterPolytopes/tree/60303a812fd7cb4e590cdc287810e26a291b4c25/manuscripts/linear_programming_dimension_bounds) ·
[Working-edition review](../../audit/lp_manuscript_citation_ack_completion_20261118.json) ·
[arXiv v1 source and PDF](https://github.com/sashakolpakov/CoxeterPolytopes/tree/53390290aed186f8040d1fa37ebe7d21ea8dddbb/arxiv/linear_programming_dimension_bounds)
