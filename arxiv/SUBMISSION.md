# Submission sources and packages

**The consolidated dimension-bound package is prepared.** The proofread
45-page paper contains all three bounds, their main geometric arguments and
precise references to the GitHub proof catalogue. The article explains the proof strategies and representative geometric and
arithmetic arguments, states the technical propositions, and proves the
global deductions. Complete technical proofs,
computational proofs and reproduction records remain in the repository.
The full supplement supplies the geometric estimates and local exclusions
used in the compact intersection graphs.

There are four prepared manuscripts within the existing three paper families.
Local preparation has not submitted anything
to arXiv. Upload packages belong in the ignored `dist/` directory; the
[release manifest](../release/manifest.json) is the current artifact index.

| Paper | Submission source | Detailed proofs and reading copy |
|---|---|---|
| Dimension bounds **57 / 17 / 15** | [Concise main.tex](hyperbolic_coxeter_dimension_bounds/main.tex) and [bibliography](hyperbolic_coxeter_dimension_bounds/references.bib) | [Addendum map](hyperbolic_coxeter_dimension_bounds/ADDENDA.md), [complete source](../manuscripts/addenda/dimension_bounds_20261030/main.tex), [565-page complete proof PDF](../manuscripts/addenda/dimension_bounds_20261030/main.pdf) |
| Sharp right-angled dimensions **8 / 4** | [main.tex](sharp_dimension_bounds_8_and_4/main.tex), with the bibliography in that folder | [Retained 6-page PDF](sharp_dimension_bounds_8_and_4/main.pdf) |
| Second ideal right-angled four-volume | [main.tex](ideal_four_dimensional_volume_and_structure/main.tex), with the bibliography in that folder | [Retained 18-page PDF](ideal_four_dimensional_volume_and_structure/main.pdf) |
| LP certificates for dimension bounds **21 / 17 / 15** | [main.tex](linear_programming_dimension_bounds/main.tex) and [bibliography](linear_programming_dimension_bounds/references.bib) | [74-page PDF](linear_programming_dimension_bounds/main.pdf), [source and package guide](linear_programming_dimension_bounds/README.md) |

## Combined dimension-bound submission

The concise paper includes the general finite-volume improvement of
Prokhorov, the general compact bound, and the compact arithmetic bound.
Complete case proofs and the reproduction package are referenced at a fixed
repository version. The 565-page edition serves as the full proof addendum.

The latest local source archive is:

```text
dist/CoxeterPolytopes-dimension-bounds-arxiv.zip
dist/CoxeterPolytopes-dimension-bounds-arxiv.zip.sha256
```

The archive contains exactly `main.tex`, `references.bib` and `main.bbl`.
The PDF and compiled bibliography are beside the source. The
[release manifest](../release/manifest.json) identifies the associated
build and the separate complete proof addendum.

**Title:** Dimension bounds for hyperbolic Coxeter polytopes
**Author:** Alexander Kolpakov

The [concise source guide](hyperbolic_coxeter_dimension_bounds/README.md)
contains the standard TeX commands and the monitored repository command.

## Linear programming companion

**Title:** Linear programming certificates for dimension bounds of hyperbolic Coxeter polytopes
**Author:** Alexander Kolpakov

The 74-page working revision of 25 December 2026 gives a
[finite-volume bound of 21 in §3](linear_programming_dimension_bounds/main.pdf#page=4)
using the geometric reductions in §3.3 and the symmetric LP of §3.4.
Independent author review is pending. The compact bounds
of 17 and 15 use disjoint selections of inequalities in 750 classes
and local exclusions in 167 others.
[Witnesses and reproduction](../repro/lp_dimension_bounds/README.md)

This local revision has not been submitted. The [Hexagon v2 receipt](../release/linear_programming_dimension_bounds/hexagon_v2_20261203.json)
identifies the earlier 35-page edition.

The canonical source folder is
[`arxiv/linear_programming_dimension_bounds/`](linear_programming_dimension_bounds/README.md).
It contains a single `main.tex`, `references.bib`, the generated `main.bbl`
and the matching `main.pdf`. The [working reference](../manuscripts/linear_programming_dimension_bounds/README.md)
maps the proof in this edition and links the archived November sources.

The local upload archive and checksum are:

```text
dist/CoxeterPolytopes-linear-programming-dimension-bounds-arxiv.zip
dist/CoxeterPolytopes-linear-programming-dimension-bounds-arxiv.zip.sha256
```

The ZIP contains exactly `main.tex`, `references.bib` and `main.bbl` at
its root. Select `main.tex` and PDFLaTeX on upload. PDFs, editor output,
research data and Lean products are excluded. Build and package receipts
are under `release/linear_programming_dimension_bounds/`, with their current
paths and hashes in the [release manifest](../release/manifest.json).

**Draft comments** 74 pages. Section 3 includes the geometric reductions,
the symmetric LP and its verification. See the reproduction guide at
[github.com/sashakolpakov/CoxeterPolytopes](https://github.com/sashakolpakov/CoxeterPolytopes/tree/main/repro/lp_dimension_bounds).

## Bibliography and compiled editions

Each submission folder contains `main.tex`, `references.bib`, `main.bbl`
and its matching PDF. The
[release manifest](../release/manifest.json) binds the current source/PDF
pairs and build receipts. The [30 October manifest](../results/arxiv_submission_current_manifest_20261030.json)
retains the historical compiled editions; it is not the upload selection.

Standard typesetting uses PDFLaTeX, BibTeX, and two further PDFLaTeX passes.
Figures are inline. Source archives exclude PDFs, TeX intermediates, research
data and Lean products. Mathematical and Lean verification retain their
separate recorded scopes in the [reproduction guide](../repro/README.md).

## Upload metadata for the dimension-bound article

**Comments:** 45 pages; complete proof addenda, computational proofs and
reproduction package at https://github.com/sashakolpakov/CoxeterPolytopes.

Select `main.tex` as the primary source and PDFLaTeX as the compiler.
The upload ZIP contains exactly the three source/bibliography files listed
above. The [proof catalogue](hyperbolic_coxeter_dimension_bounds/ADDENDA.md#what-is-in-the-article-and-what-remains-online)
identifies the central arguments and the technical proofs retained online.
The [current reproduction and Lean companion](../repro/dimension_bounds/README.md)
provides the proposition-to-checker map and public-checkout instructions.
