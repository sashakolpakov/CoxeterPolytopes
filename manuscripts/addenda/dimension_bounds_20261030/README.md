# Complete proofs for the dimension bounds 57/17/15

[Read the 565-page supplement](main.pdf) or open its [TeX source](main.tex).
The [shorter article](../../../arxiv/hyperbolic_coxeter_dimension_bounds/main.pdf)
explains the main arguments; this supplement includes all the detailed case proofs.

Both editions received a prose revision on 5 November. On 4 December they
adopted the support intersection graphs for the compact and compact
arithmetic conclusions. The case analyses supply the local norm bounds
and the configurations excluded outright. [Graph witnesses and verification](../../../repro/lp_dimension_bounds/README.md).
The
[original 30 October edition](https://github.com/sashakolpakov/CoxeterPolytopes/tree/36eeaddf646eff25d4990c9ab730a20ada21f80f/arxiv/hyperbolic_coxeter_dimension_bounds)
remains available in repository history. Historical computations continue to
refer to their original inputs.

The [proof guide](../../../arxiv/hyperbolic_coxeter_dimension_bounds/ADDENDA.md)
locates the supplementary results used by the shorter article. The
[reproduction guide](../../../repro/dimension_bounds/README.md) gives the
programs, required data and selected Lean proofs.

The source uses standard pdfLaTeX and BibTeX. To build it in this directory:

```sh
pdflatex -no-shell-escape main.tex
bibtex main
pdflatex -no-shell-escape main.tex
pdflatex -no-shell-escape main.tex
```

Repository builds use the monitored runner described in the reproduction guide.
Only the final PDF and bibliography are retained beside the source.
