# Linear programming certificates for dimension bounds of hyperbolic Coxeter polytopes

Alexander Kolpakov · 3 December 2026 · 35 pages

[Read the manuscript](main.pdf) · [TeX source](main.tex) · [Reproduce the graph certificates](../../repro/lp_dimension_bounds/README.md)

Hexagon lists the 35-page revision as **2611.01157v2**, published. The arXiv record lists the 36-page v1. [arXiv version history](https://arxiv.org/abs/2611.31913)
[Hexagon record](https://hexagonmath.org/abs/2611.01157) · [Submission receipt](../../release/linear_programming_dimension_bounds/hexagon_v2_20261203.json)

The finite-volume proof assigns a weight to each corner. Summing over two-faces and over vertices gives two bounds for the same total. At rank 58, a finite network checks the vertex inequalities. The separate estimates for ideal vertices and higher dimensions complete the exclusion for all dimensions at least 58.

For each compact configuration the local inequalities bound sums of squared projection norms of one fixed tangent vector. Two inequalities are adjacent in the intersection graph when their supports overlap. An independent set whose lower bounds sum to at least one contradicts the strict upper bound on the squared norm. The graph calculation finds such a set for 678 compact configurations and 72 additional arithmetic configurations. The other 167 classes in the combined catalogue are excluded by the cited local theorems. The three dimension bounds are 57, 17 and 15.

## Checking the proof

- The [reading guide](../../notes/lp/LP_READING_GUIDE.md) explains corner weights and works through the compact example in §4.
- The [v2 reproduction guide](../../repro/lp_dimension_bounds/README.md) gives the commands to check the saved inequalities and to find them again from the catalogues. Both exact LP archives are in this repository.
- The [LP proof index](../../notes/lp/README.md) and [original recovery records](../../notes/lp/existing_proof_lp_recovery_results_20261118.md) identify the local geometric and arithmetic inputs, the finite-volume computation and the original rational LP certificates.

## Source and editions

The source consists of `main.tex` and `references.bib`. The matching PDF and compiled bibliography sit alongside them. To build from these files, use pdfLaTeX, BibTeX, and two further pdfLaTeX passes, or `latexmk -pdf main.tex`. The [isolated build receipt](../../release/linear_programming_dimension_bounds/build_graph_v2_20261203.json) and [package receipt](../../release/linear_programming_dimension_bounds/package_graph_v2_20261203.json) identify the canonical files and the three-file source ZIP.

The submitted 36-page edition remains available in [the v1 source tree](https://github.com/sashakolpakov/CoxeterPolytopes/tree/53390290aed186f8040d1fa37ebe7d21ea8dddbb/arxiv/linear_programming_dimension_bounds). The [working reference](../../manuscripts/linear_programming_dimension_bounds/README.md) maps the proof in v2 and links the earlier working edition and its review.
