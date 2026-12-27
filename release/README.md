# Current manuscript artifacts

[`manifest.json`](manifest.json) is the current index of four prepared
manuscripts within the existing three paper families, retained compiled
editions and local upload packages. [`arxiv/SUBMISSION.md`](../arxiv/SUBMISSION.md) selects
the source to use for each submission.

`dimension_bounds/` contains the concise edition's preparation and
typesetting and sampled visual-review receipts. `right_angled_sharp/`
records the matching refreshed PDF build.
`linear_programming_dimension_bounds/` records the LP companion's isolated
pdfLaTeX/BibTeX build and three-file source package. Its prior reviewed
working source and PDF are pinned to a Git revision in the
[edition history](../manuscripts/linear_programming_dimension_bounds/README.md).
The two December geometric reading editions use the support intersection
graphs alongside the local case proofs in the supplement. Generated upload ZIPs and checksums live only in
ignored `dist/`; each current PDF is beside its source in `arxiv/`.

The 74-page working revision of 25 December uses the maximum-height
argument in §3 and specifies the centre for the compact dimension-ten
certificate in the verification section. The source package is local.
[PDF build](linear_programming_dimension_bounds/build_compactcentre_20261225.json) · [Package check](linear_programming_dimension_bounds/package_compactcentre_20261225.json)
The [v2 submission receipt](linear_programming_dimension_bounds/hexagon_v2_20261203.json)
binds the 35-page LP manuscript to Hexagon 2611.01157v2.
The [Hexagon submission history](hexagon/README.md) links the earlier
submission and correction receipts.
The [v2 proof data and replay commands](../repro/lp_dimension_bounds/README.md)
and the [LP proof index](../notes/lp/README.md) identify the computations
used for the three bounds. The November build and package receipts remain
the records of the preceding edition.

This manuscript artifact index is separate from the research-data release.
No bulk research asset has been uploaded, and the existing bulk-data
manifest and uploader are unchanged.

The December geometric edition and its supplement use the LP support graphs. [Geometric article build](dimension_bounds/build_graph_release_20261204.json) · [Supplement build](dimension_bounds/build_graph_supplement_20261204.json) · [Lean release](../results/lp_lean_release_20261204/manifest.json) · [Documentation build](dimension_bounds/graph_documentation_20261204.json)
