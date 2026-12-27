# Linear programming certificates for dimension bounds of hyperbolic Coxeter polytopes

Alexander Kolpakov · 25 December 2026 · 74 pages · Local working revision

[Read the manuscript](main.pdf) · [TeX source](main.tex) · [Reproduce the calculations](../../repro/lp_dimension_bounds/README.md)

[Section 3, pp. 4–55](main.pdf#page=4) gives a **sharp finite-volume bound of 21**. Descent rules out a least counterexample in dimension 26 or higher. In dimensions 22–25, marking a vertex of maximum height puts all comparisons in the same Euclidean space. A projection inequality reduces each system to a scalar upper bound. The largest of these bounds is zero, whereas a counterexample would require a positive gap.

Lemmas 3.1–3.2 give the descent. [Lemma 3.4](main.pdf#page=11) derives the geometric comparisons. In [§3.4](main.pdf#page=53), projection onto a cone or a convex hull gives one symmetric LP for both cases. The [exact calculation](../../research/global_formulation/section_results.md) verifies 5,706 systems. The finite reductions use [pinned arithmetic inputs](../../repro/lp_dimension_bounds/README.md), including 28 quadratic checks in dimension 22. Independent author review is pending.

## Compact bounds of 17 and 15 in §§4–6

For each compact configuration the local inequalities bound sums of squared projection norms of one fixed tangent vector. Two inequalities are adjacent in the intersection graph when their supports overlap. An independent set whose lower bounds sum to at least one contradicts the strict upper bound on the squared norm. The graph calculation finds such a set for 678 compact configurations and 72 additional arithmetic configurations. The other 167 classes in the combined catalogue are excluded by the cited local theorems.

The appendix records the separate dimension-ten research calculation. One centre near a diameter endpoint suffices for each hypothetical chamber. The scaled LP is exactly infeasible, and its geometric application is under independent review. [Centre selection and original-row verification](../../research/global_formulation/compact_ten_height_review.md)

## Checking the proof

- The [reading guide](../../notes/lp/LP_READING_GUIDE.md) explains the maximum-height construction and works through the compact example in §4.
- The [reproduction guide](../../repro/lp_dimension_bounds/README.md) gives the commands to check the saved inequalities and to find them again from the catalogues. Both exact LP archives are in this repository.
- For §3, use the [geometric data](../../results/section_geometry_20261222/geometry.jsonl.gz), [short checker](../../scripts/check_section_geometry.py) and [replay instructions](../../research/global_formulation/section_results.md#reproducing-the-calculation).

## Source and editions

The source consists of `main.tex` and `references.bib`. The matching PDF and compiled bibliography sit alongside them. To build from these files, use pdfLaTeX, BibTeX, and two further pdfLaTeX passes, or `latexmk -pdf main.tex`. The [isolated build receipt](../../release/linear_programming_dimension_bounds/build_compactcentre_20261225.json) and [package receipt](../../release/linear_programming_dimension_bounds/package_compactcentre_20261225.json) identify the canonical files and the three-file source ZIP.

This revision has not been submitted. The [35-page edition of 3 December](https://github.com/sashakolpakov/CoxeterPolytopes/tree/4bf50d7630336a1908c29257bb24455668eb835b/arxiv/linear_programming_dimension_bounds) corresponds to [Hexagon 2611.01157v2](https://hexagonmath.org/abs/2611.01157) and its [submission receipt](../../release/linear_programming_dimension_bounds/hexagon_v2_20261203.json).

The [36-page arXiv v1](https://arxiv.org/abs/2611.31913v1) remains available in [the v1 source tree](https://github.com/sashakolpakov/CoxeterPolytopes/tree/53390290aed186f8040d1fa37ebe7d21ea8dddbb/arxiv/linear_programming_dimension_bounds). The [working reference](../../manuscripts/linear_programming_dimension_bounds/README.md) maps the current proof and links the earlier working edition and its review.
