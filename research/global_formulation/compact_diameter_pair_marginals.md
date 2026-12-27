# Projected diameter-endpoint moments

Use the diameter pair, endpoint selection and two oriented lifts of the [joint endpoint formulation](compact_diameter_pair.md). The three occupation measures represent the two equal-type cases and both orientations of the mixed-type case. The parent arrays, component marginals, endpoint energy equalities, discrete height gaps and signed wall-contact inequalities are retained.

For each pair keep the order-20 moment matrix of \((1,r,f,g)\). For each of the 81 pairs \(i,j\), keep the principal moment matrix of \((1,r,f_i,g_j,Z_{ij})\). Both are positive semidefinite on the actual occupation measure. For each \(i,j\) these matrices contain the second moments needed for the original wall-sign, interval and discreteness inequalities. All endpoint height moments used by the original flow coordinates are present.

Let \(m\) be the mass of one oriented occupation cell, write bars for its integrals, and put \(Q_f=\overline{ff^\top}\) and \(d=\overline{r^2}\). At \(q\) take the nine normals \(e_j\), the nine tangent vectors \(r\,\mathrm{proj}_{q^\perp}(n_i)\), and \(\mathrm{proj}_{q^\perp}(-rp)=q-rp\). Integrating their positive semidefinite Euclidean Gram matrix gives
\[
\begin{pmatrix}
  m B & -\overline Z^\top & \bar g\\
  -\overline Z & dA+Q_f & -\bar f\\
  \bar g^\top&-\bar f^\top &m-d
\end{pmatrix}\succeq0 .
\]
Exchange \(p\) and \(q\) to obtain the second order-19 condition. At each individual geometric observation the lower-right Schur complement against the normal basis vanishes. The H8 control checks each entry of that identity in both orientations. For averaged data the complement need only be positive semidefinite. This formulation omits the off-diagonal products of distinct cross-Gram entries. It is a separately registered outer relaxation of the full endpoint formulation, with the same literal scientific parent.

There are 615 new coordinates for the mixed pair. Its 20 height coordinates including the constant contribute 210 unordered products. Each of its 81 cross entries adds five products with \(1,r,f_i,g_j,Z_{ij}\). For each same-type case the reversal identifies all but 327 coordinate orbits. Together these give 1,269 new coordinates before equality elimination. A feasible point describes allowed moments of this relaxation. Infeasibility excludes all oriented endpoint pairs, conditional on the geometric premises of the common parent.
