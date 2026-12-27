# Local cap inequalities in the ideal branch

[The extractor](section_ideal.py) reads the replay of Part III in
`second/ideal` at [revision e62f75c](https://github.com/GeoTopChristy/CoxeterDimBound/tree/e62f75c70099f1cfea315871f10e6ac839b3c90f/second/ideal).
Its caller must verify the pinned source and the relevant replay receipts
before passing the work directory. The family and one-based JSONL line
number identify each input. A dimension of zero indicates a local test
shared across cases. A positive dimension is the link rank plus one.
The single moving `E8` is absent from the `moves` row string and must be
included in that sum.

## Conditional geometric lift

Use the marked ideal maximum, upper half-space frame, unit squared
distances and factor heights of [the variance note](extremal_ideal.md).
The cap construction uses the original finite denominator 2. Fix the
same remaining factor coordinates throughout a local comparison. Suppose
their contribution \(w\) to \(d\), including \(z_0^2\), exceeds \(V_0\).
Typically these coordinates maximize over the selected positions, so
variance and \(z_0^2>0\) give this strict inequality. For a conditional
threshold test the hypothesis is explicitly \(w>V_0\). Excluding it
proves the weak upper bound \(w\le V_0\).

Let the one or two moving squared heights satisfy \(H\ge A>0\) and
\(J\ge B>0\), omitting the second variable when absent. Choose a common
origin at one tested position. In each moving Euclidean factor translate
both the positions and the projection of \(q\) by this origin. Contract
the first factor by \(\sqrt{A/H}\) and the second by \(\sqrt{B/J}\).
This gives positions \(u_{ij}\) and **one** projected vector \(x\).
The contraction cannot increase any squared distance. Therefore
\[
 \|u_{ij}-u_{kl}\|^2=A D_{ik}+B D'_{jl},\qquad
 (w-V_0)+\|x-u_{ij}\|^2\le d(i,j)-V_0 .
\]
Here \(D,D'\) are unit-height squared distances from the grounded
marked Laplacian in `geometry.Factor`. The extractor uses polarization
to recover the Gram matrix.

For each actual cap \(d(i,j)\le C_{ij}\), the chart has
\(b_{ij}=(\|u_{ij}\|^2+V_0-C_{ij})/2\) and budget zero. In the
common notation the branch requires
\[
 (w-V_0)+\|x\|^2\le 2u_{ij}\cdot x-2b_{ij}.
\]
The strict slack is \(w-V_0\), which need not equal \(z_0^2\).
If a comparison only bounds a probability average, take the same
average of the normals and constants. In particular, the squared
norm in the constant is averaged **before** combining directions.
The lower bound on \(w\) in the irreducible fork calculation is zero.

## Source of the caps

The following counts specify the intended coverage of the replay's
weighted tests. The generator checks them when fully consumed.
It keeps the position indices from each previously used support and
discards the old multipliers and margins. Using fewer simultaneous
inequalities gives a valid relaxation. The generator does not use
`cert.witness`, search for old weights or run an upstream driver.

| Records | Count | Premises and reconstructed local bounds |
|---|---:|---|
| `fork` with `terms` | 35 | `fork.exclude` gives individual caps or the single joint comparison \(d(j)+L d(i)\le3+L\) with \(L=D_{ij}\), divided by \(1+L\). The change of cusp retains the original maximum. |
| `supports` with `proof` | 96 | `supports.testset` gives the outside threshold and active factor. `k2_z` reconstructs the center displacement and squared inverse radius from the specified contacts. `local` supplies the interval conversion for the outside displacement and squared height. |
| `four` with `proof` | 139 | `centres.check_four` fixes the \(F_4\) center, contact and radius squared two. A one-factor threshold test uses its specified \(M\). The second-factor case uses the given ratio interval and remaining unit variances. |
| `moves` with `proof` | 2,093 | `single.consider` uses the \(E_8\) height band, companion factor, ratio interval, tangency indicator and maximizing position. The subset cases also use the additional centers and the conditional mean comparison on the selected set. |
| `single_end` with `proof` | 3 | `single.ends` uses both prescribed spheres on the \(E_8,B_{13}\) product at unit heights. |
| `corner` with `proof` | 2,768 | `corner.first` and `joint` give single- and two-factor caps in each retained rectangle. The low rectangles use the variance-tightened upper height and any interval-factor increment. The two special \(B_{19},G_2\) tests use the explicit bounds in `endcases`. |

The numerical constants here are rational enclosures. In particular
`geometry.Factor.m` stores **squared** marks. The helper functions
`cert.one`, `grid`, `farther`, `improve` and `single.costs`
implement the source's simultaneous endpoint and gap bounds, with
tangency retained on the appropriate branches. The helpers load in a
private namespace from the verified Python files. The input JSONL
records are generated replay outputs and require their own provenance
checks in addition to source verification.

The 5,099 box tests and 35 fork comparisons are conditional local
problems. Other source steps include seed classification, contact and
height coverage, changes of cusp, the concavity estimates, the polynomial
comparisons, geometric exclusions without weights, and routing of
deferred cases. Those premises still require their separate justification.
Local cap extraction alone does not certify complete coverage or a
global dimension bound.
