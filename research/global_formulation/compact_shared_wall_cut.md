# A shared wall forces a positive contribution to the diameter-endpoint SDP

Use the measure of the fixed dimension-nine diameter model and the three retained marks of [its parent](compact_diameter_transverse_mark.md). At either endpoint let \(M\) denote the event that the same wall closes edges two and three of the one-based \(D_9\) stem. All other endpoint types give zero occupation to this event. The two possible labels and the three edge times on the event follow from the [shared-wall calculation](compact_d9_shared_opening_atoms.md). Let \(a_4,a_5\) be the integrated occupations of the two labels. Add their nonnegativity and \(a_4+a_5=M\). These quantities exist for every hypothetical chamber in dimension nine with any number of facets, under the same parent geometric hypotheses.

For each of the original 33 square matrices described in the [joint occupation test](compact_shared_wall_laws.md), take its integral \(B\) and its atomic evaluations \(B_m\) on these two events. The complement supplies the positive semidefinite residual \(B-a_4 B_4-a_5 B_5\). For a rational model, each \(B_m\) may be replaced by a rational lower matrix \(L_m\preceq B_m\). Outward elementwise intervals and a diagonal allowance at least the maximum absolute error row sum give this inequality by diagonal dominance. The resulting rational constraint is \(B-a_4 L_4-a_5 L_5\succeq0\). One and the same \(a_4,a_5\) are used throughout.

## A separating scalar in the original coordinates

Set \(w=\tanh(L_1/2)\), \(t=\tanh L_2\). The inherited interval for \(w\) is \([l,h]\), and \(u\) is the inherited upper bound on \(t\). The two-by-two original block named in the [row generator](compact_shared_wall_cut.py) is the integral of

\[
  \frac{(u-t)(w-l)(h-w)}{(1+w^2)^2}
  \begin{pmatrix}1&w\\w&w^2\end{pmatrix}.
\]

It is positive semidefinite on all occurrences. Fix \(q=(42112289,-90700359)/10^8\). At either shared-wall label, substitution of the explicit \(L_1,L_2\) gives the strictly positive rational lower bound \(3019/200000000000\) on the quadratic form in \(q\). The generator bounds each radical by comparing integer squares at 128 binary places. It also reconstructs each coefficient of the original two-by-two block from the six half-edge moments and the mixed moments. Integrating the lower bound on the two marked events and zero on the complement gives

\[
  q^\top Bq\ \ge\ \frac{3019}{200000000000}\,M .
\]

The original feasible assignment violates this inequality even if every shared occurrence is put in whichever of the two labels makes its contribution smaller. Thus a failure of that assignment does not depend on an arbitrary choice of the new occupations. The two labels are both allowed in the new model. In the known compact eight-dimensional control the rank-nine event has zero occupation. Dimension-nine local controls evaluate both actual label formulas and the nonnegative integrand on its full interval. The scientific input retains the original objective and all 26 feature potentials.
