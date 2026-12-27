# Manuscripts

Read the **[paper guide](https://sashakolpakov.github.io/CoxeterPolytopes/papers.html)**
for the mathematical methods, assumptions, figures, page counts and evidence.
The four [prepared arXiv manuscripts](../arxiv/README.md) belong to the
existing three paper families. Each source folder has `main.tex`,
`references.bib` and a generated `main.bbl`.
One combined article joins the finite-volume, compact
and compact arithmetic dimension proofs; the two right-angled articles remain
separate submissions. The LP companion treats a sharp bound of 21 in
finite volume and the two compact bounds of 17 and 15. Each current PDF is kept beside its
source in `arxiv/`.

The [concise 57/17/15 submission edition](../arxiv/hyperbolic_coxeter_dimension_bounds/README.md)
is prepared with online proof addenda. Its source archive is indexed in
[`release/manifest.json`](../release/manifest.json); the
[submission guide](../arxiv/SUBMISSION.md) selects it for the dimension-bound
paper. The [565-page complete edition](addenda/dimension_bounds_20261030/main.pdf)
remains the proof addendum, with its [source](addenda/dimension_bounds_20261030/main.tex).

| Submission | PDF | Complete TeX |
|---|---|---|
| Dimension bounds 57 / 17 / 15 | [45 pages](../arxiv/hyperbolic_coxeter_dimension_bounds/main.pdf) | [main.tex](../arxiv/hyperbolic_coxeter_dimension_bounds/main.tex) |
| Sharp right-angled dimensions 8 / 4 | [6 pages, 2 figures](../arxiv/sharp_dimension_bounds_8_and_4/main.pdf) | [main.tex](../arxiv/sharp_dimension_bounds_8_and_4/main.tex) |
| On the second smallest ideal right-angled hyperbolic four-polytope | [18 pages, 5 figures](../arxiv/ideal_four_dimensional_volume_and_structure/main.pdf) | [main.tex](../arxiv/ideal_four_dimensional_volume_and_structure/main.tex) |
| Linear programming certificates for dimension bounds of hyperbolic Coxeter polytopes | [74 pages](../arxiv/linear_programming_dimension_bounds/main.pdf) | [main.tex](../arxiv/linear_programming_dimension_bounds/main.tex) |

The complete proof addendum has 76 pages of main exposition, followed by the complete
case appendices from page 77. The appendices supply necessary proof steps.
The arithmetic bound uses the general compact theorem within the same document.
Its [contents and proof maps](../arxiv/DIMENSION_BOUNDS.md) identify that dependency.

The [compact RA4 source](compact_ra4_volume_constraints.tex) and
[proof map](../docs/compact_ra4_volume_constraints_reproduce_20261019.md)
provide supporting constraints. The external
[Guo–Zheng preprint](https://arxiv.org/abs/2610.33053) establishes the compact
120-cell minimum; the compact second-volume problem remains open here.

The sources use standard pdfLaTeX and BibTeX. Open `main.tex` in a TeX editor,
or run `latexmk -pdf main.tex` in that paper's folder; no Python is needed.
Figures are inline TikZ; all papers name Alexander
Kolpakov and include an AI-use acknowledgment. The
[edition and reproduction guide](../docs/arxiv_submission_editions_20261028.md)
records the manual build sequence, exact evidence and supporting suite IDs.
The three earlier four-step pdfLaTeX/BibTeX builds passed with zero warnings and no
undefined references or citations.
The LP submission's separate build and package receipts are indexed in
[`release/manifest.json`](../release/manifest.json).

For serial plans and resource rules, use [repro/README.md](../repro/README.md).
Written proof, source audit, exact computation, conditional Lean and PDF
compilation retain separate verification records.

The editions selected by the [six catalogue selections](catalogue.json)
preserve the exact text consumed by recorded checks. They are verification
inputs within the same paper families. Use the
[submission guide](../arxiv/SUBMISSION.md) for the current upload selection.

## LP companion manuscript

The [74-page LP companion](../arxiv/linear_programming_dimension_bounds/main.pdf)
uses a vertex of maximum height in [§3, pp. 4–55](../arxiv/linear_programming_dimension_bounds/main.pdf#page=4).
The descent and the symmetric LP for the remaining systems yield the
sharp bound of **21**. The [proof map](linear_programming_dimension_bounds/README.md)
distinguishes these inputs from the exact checks in dimensions 22–25.

For **17** and **15**, §§4–6 give disjoint selections of local inequalities
in 678 compact classes and 72 additional arithmetic classes. Local
theorems exclude the other 167 classes.
[Named witnesses](../repro/lp_dimension_bounds/disjoint_supports.json) ·
[Verification guide](../repro/lp_dimension_bounds/README.md)

The [short reading guide](../notes/lp/LP_READING_GUIDE.md) explains the variables,
dual certificates and diagram markings. The article states the local
geometric hypotheses, exhaustive configuration classes and numerical
inequalities, and gives worked certificates.
[Submission sources and build instructions](../arxiv/linear_programming_dimension_bounds/README.md)
are kept with the canonical PDF. The
[LP proof index](../notes/lp/README.md) and
[historical recovery records](../notes/lp/existing_proof_lp_recovery_results_20261118.md)
identify the retained formulations, certificates and verification scopes.
The proof map also identifies the archived November editions and Hexagon v2.
