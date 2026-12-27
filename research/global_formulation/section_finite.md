# The ten final disconnected cases

Use `charts(work)` in `section_finite.py` after `verify_sources` on the pinned
Guo–Kolpakov–Zheng checkout. These are local input inequalities for a new
multiplier search. Their validity and their coverage depend on the geometry
of Part III, the component prices carried into the stated tables, and the
preceding eliminations. The generator produces no exclusion by itself.

## Common convention

Fix one finite height maximizer and its original vector \(x\), with
\(d=1-\|x\|^2>0\). A chart uses either this vector or its orthogonal
projection \(y\) onto the tested coordinates. Its data mean
\[
 u_i\cdot y\ge b_i,\qquad G_{ij}=u_i\cdot u_j,\qquad
 \|y\|^2+d\le B.
\]
The field `budget` is \(B\). On partial supports deduct only the guaranteed
energies of the omitted components from one. Thus any nonnegative rational
\(\lambda\) with \(2\lambda^\top b-\lambda^\top G\lambda\ge B\) suffices,
including equality. Rows of one chart apply simultaneously. Distinct charts
are covering alternatives and can overlap. An actual mark may choose a single
applicable alternative. Do not pool rows from different charts.

For affine forms \(c+A X\ge0\) the code takes \(b=-c\) and \(G=A C A^\top\)
where \(C\) is the Gram matrix of the coordinate functionals. This product
uses integer numerators and a shared denominator. Only constant tautologies
are removed. Source modules are temporarily imported by their original
names under the serial caller. No output file or worker entry point is used.

## Hypotheses at the four boundaries

* **Dimension 22.** The two `elm22` parents are \(B_{21}+a_1\) and
  \(D_{21}+a_1\). Use Part III's `ash` exclusion of the finite endpoint
  and first ideal completion, and the reduction of the remaining completion
  to \(N=(p-f)/2\). The second cusp and the section displacement arguments
  give the 27 alternatives per type from `late/oak.Chart.alternatives`.
  The forms have interval coefficients. In the original coordinates
  \(X_j=\sqrt2\,x\cdot T_j\) and \(v=x\cdot f\), every coordinate is
  nonnegative by the chamber inequalities. For \(D\) the two signed
  terminal tests are averaged and the final prefix becomes the penultimate
  one. Replacing the constant and each coefficient by its upper endpoint
  therefore weakens the inequality. This is done before changing basis.
  For the ordinary prefixes \(C_{ij}=2\min(i,j)\), with a separate unit
  coordinate for \(v\).
* **Dimension 23.** Use the four typed parents of `iris23` and the
  manuscript's subsection “The four rows in dimension 23”. The tree
  topology in `top23.json` supplies the wall presence splits. In
  `late/forest_end.core` and `late/dual.tree` replace the numerical
  validation calls by collectors, preserving the source's row scaling,
  compatibility tests, and branch ordering. Each tree leaf uses the
  corresponding single component and \(B=1-\sum_{k\ne i}P_k/10^9\).
  For \(A_{10}\) this is \(442627420/10^9\). In the two middle parents
  the designated \(D_9\) is the second component. Its tree assumes absence
  of the third-node pure half contact. Presence instead gives the affine
  completion at the first edge. The external partition and scale argument
  in “The last four rows in dimension 23” supplies 129 and 27 joint
  alternatives respectively, each with \(B=1\). In the double \(D_9\)
  case the same absence test applies by interchange if only one copy has
  the contact. Use the block diagonal matrix of `basis.shape(t)[1]` in
  the generator's order. These are the scaled dual coordinates already
  used by the source's outward rational comparisons.

  For the ordinary \(d_9+X_8+B_6\) parent the exceptional ideal direction
  and the pure fork contact of squared height \(1/8\) are excluded upstream.
  The remaining first-node label-five wall gives a fourth stem direction
  with squared factor \(4-2/\cos^2(\pi/5)>47/50\). The single row uses
  that unit direction and the rounded lower bound for \(J(\sqrt{47/50})\)
  supplied by `basis.price`. Deduct the \(X_8,B_6\) prices only.
* **Dimensions 24 and 25.** The two `rim` parents at each dimension
  already require the short completion at \(N=(p-f)/2\). Use the manuscript's
  completion lists, simultaneous fork comparisons, common minimizing index
  and derivative alternatives at positions \(8,12,16,20\). The rational
  forms from `tail/tangent.linear` cover 23 and 19 alternatives respectively
  for each parent. The prefix metric is the same as above. After the signed
  tests at a fork, setting the last spatial coordinate to zero realizes
  their average and can only decrease the energy. Allowing that coordinate
  to vary freely in the projected system is a relaxation.
* **Remaining \(D_{24}\) fork.** The extra radius-two case at position 16
  uses the auxiliary \(A_{17}\) completion in “The two extra frames”.
  Its multiplier is at least two or equals one. The two lists in
  `spinend25.json` specify comparison positions and walls. Only their tags
  are used. The frame and each comparison are reconstructed by
  `tail/spin.verify` and `term`. In their Lorentz convention \(p^2=-2\),
  so projecting \(\sqrt2 z_i\) to \(p^\perp\) gives
  \(G_{ij}=2\langle z_i,z_j\rangle+\langle p,z_i\rangle\langle p,z_j\rangle\).
  The lower bound is \(-\langle p,z_i\rangle-t_i\), with the source's
  upper rounding of \(t_i\). Both charts use \(B=1\).

The `top23` and `spinend25` data select a topology or comparison positions.
Their saved multipliers and final numerical bounds play no role. Verification
of newly chosen multipliers remains a separate step.
