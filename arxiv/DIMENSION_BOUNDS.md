# Dimension bounds: arXiv submission

The [concise submission edition](hyperbolic_coxeter_dimension_bounds/README.md)
combines 57 / 17 / 15 in 45 pages, with the main geometric arguments and a
[GitHub proof catalogue](hyperbolic_coxeter_dimension_bounds/ADDENDA.md)
locating the complete case and computational proofs.
Its package and typesetting status are in [SUBMISSION.md](SUBMISSION.md).
The complete edition described below supplies the geometry and arithmetic
behind the local inequalities and exclusions.

The full source folder contains `main.tex`, `references.bib` and generated
`main.bbl`. All nine figures are inline TikZ. It compiles with pdfLaTeX,
BibTeX and standard TeX packages without files from elsewhere in the repository.

The author is Alexander Kolpakov. The acknowledgment records the use of
OpenAI's GPT-6-astra and GPT-6.1-sol and the author's responsibility for the content.
The repository is cited once in the bibliography using its main URL.

## Contents

The [565-page reading PDF](../manuscripts/addenda/dimension_bounds_20261030/main.pdf)
collects three existing proof families under a common introduction.

| Part | Result or material | Begins on page |
|---|---|---:|
| Introduction | Three dimension bounds, previous work and the methodological split | 1 |
| I | Finite-volume Coxeter polytopes: dimension at most 57 | 5 |
| II | Compact Coxeter polytopes: dimension at most 17 | 19 |
| III | Compact arithmetic Coxeter polytopes: dimension at most 15 | 39 |
| IV | Complete finite-volume proof appendices | 77 |
| V | Complete compact proof appendices | 113 |
| VI | Complete arithmetic proof appendices | 386 |

The first two bounds assume no arithmeticity. The arithmetic bound uses the
independently proved compact bound. Arithmetic reflection lattices automatically
have the quadratic-form model used in that argument.

The length comes from the complete case proofs. The 76-page main exposition is
not a substitute for those appendices. The preliminary finite-volume payment
rule, the compact higher-dimensional tail and the conditioned arithmetic
chain estimates remain because the final proofs use them. Parked refinements
and exploratory attempts to improve the bounds are excluded.

## Mathematical and computational records

The December reading edition records the disjoint-support sum as
`eq:disjoint-certificate` in the article and
`compact:eq:disjoint-certificate` in the supplement. The named inequalities
are read against the complete catalogue. [Working proof map](../manuscripts/linear_programming_dimension_bounds/README.md) ·
[Certificate and reproduction](../repro/lp_dimension_bounds/README.md)

The geometric and arithmetic case proofs draw on these retained sources:

- [Finite volume](../manuscripts/finite_volume57_consolidated.tex), including the reviewed terminal-tail lemma.
- [General compact](../manuscripts/revisions/compact_farthest_vertex_bounds_consolidated.tex), including the complete higher-dimensional tail.
- [Compact arithmetic](../manuscripts/revisions/compact_arithmetic_dimension_bound_consolidated.tex), including the four computed propositions and the direct final dyadic argument.

The detailed proof and computation maps are:

- [Finite-volume proof and reproduction map](../docs/finite_volume57_reproduce.md).
- [Compact-17 proof map](../docs/compact17_consolidated_proof_map_20261025.md).
- [Arithmetic-15 proof map](../docs/compact_arithmetic_consolidation_proof_map_20261025.md).
- [Bugaenko citation check](../docs/bugaenko_golden_lattice_cutoff_authentication_20261026.md).

The exact algorithms, completeness arguments, termination bounds and required
outputs remain in the manuscript. The arithmetic paper's former companion
citations now refer to the compact proof within the same document. The obsolete
Bugaenko source-authentication warning has been replaced by the cited published
theorem; the entire following invariant-lattice argument is retained.

Selected Lean modules verify conditional internal deductions with geometric,
literature and finite-data statements supplied as explicit premises. Preparing
this submission did not rerun mathematical enumerations or Lean modules and does
not claim a new combined mathematical replay. Existing data availability and
execution limits remain documented in the [public-data guide](../repro/PUBLIC_DATA.md).

## Typesetting and editorial checks

The typesetting pipeline uses the paper's `main.tex` and `references.bib` in a
fresh temporary directory, runs pdfLaTeX, BibTeX and two further pdfLaTeX passes,
and retains `main.bbl` alongside the source. The complete PDF is kept beside
its source in `manuscripts/addenda/dimension_bounds_20261030/`.
The manifest and build record distinguish typesetting evidence
from mathematical verification.

The [release manifest](../release/manifest.json) identifies the current
TeX files, compiled bibliographies, PDFs and build records. The independent
assembly review of the 30 October edition compared three main texts and
three appendix groups and checked 667 labels and nine figures. Its dated
manifest and build record identify the original files.
[October source bindings](../results/arxiv_submission_current_manifest_20261030.json) ·
[October supplement build](../results/arxiv_dimensions_bibtex_build_20261030.json)

For ordinary typesetting, open `main.tex` in your TeX editor or run
`latexmk -pdf main.tex` from `manuscripts/addenda/dimension_bounds_20261030/`
for this complete edition, or from the current arXiv folder for the concise one.
The equivalent manual sequence is:

```sh
pdflatex main.tex
bibtex main
pdflatex main.tex
pdflatex main.tex
```

No Python program is needed for this sequence. The repository's own builds
add process monitoring and isolated PDF inspection; those checks do not change
the normal TeX workflow.
