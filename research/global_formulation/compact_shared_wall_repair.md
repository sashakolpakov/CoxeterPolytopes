# A feasible point for the shared-wall SDP in dimension nine

The registered model admits a rational solution with strictly positive occupation \(M\) on the wall closing the second and third edges at a \(D_9\) diameter endpoint. The recovered occupations are

\[
   a_4=M=\frac{505072142087687}{2250154559897956},\qquad a_5=0 .
\]

All 33 residual-matrix conditions use these same occupations. The full scientific input has 52,634 variables, 16,148 equalities and 192,565 cones. The recovery checked every equality and cone in the original coordinates. [Registration](../../results/compact_distance_20261223/n9/sharedWall1sdp/result.json) · [Exact recovery](../../results/compact_distance_20261223/n9/sharedWall1sdp/neighbourRepair1/result.json) · [Rational assignment](../../results/compact_distance_20261223/n9/sharedWall1sdp/neighbourRepair1/original_point.exact.json)

The [original-coordinate scalar row](compact_shared_wall_cut.md) has slack approximately \(-1.37146910507\,10^{-9}\) at the previous point and \(+9.41534705955\,10^{-10}\) at this one. Evaluating its eleven rational coefficients at the two assignments gives the exact difference

\[
\frac{23036297752524639152563811490612099462017691653}
{9959472458605000000000000000000000000000000000000000000}.
\]

This gain came entirely from a change in the distribution of edge lengths. On the section fixing those length moments, the retained opening inequality requires \(M\ge0.15670766\ldots\), while the new scalar row gives \(M\le0.13360524\ldots\). The repair keeps the original \(M\) and changes the expectation on the left of that scalar row. The 29 archived assignments examined before the repair included 23 with positive \(M\), each of which violated the row. [Fixed-moment obstruction](../../results/compact_distance_20261223/n9/sharedWall1sdp/massRepair1/result.json) · [Archived row evaluations](../../results/compact_shared_wall_candidate_comparisons_20261226.json)

## The coordinates that changed

There were 61 changes among the inherited coordinates, together with the two new occupations above. In this table all indices are the zero-based indices used in the scientific input. \(i j\) denotes the pair \((i,j)\) of indices within a table.

| Coordinate family | Entries that changed | Count |
|---|---|---:|
| Half-edge and third moments | \(\mathrm W_i\) and \(\mathrm{angle\_third}_i\), \(i=0,1,2\) | 6 |
| Ordered neighbor moments | All three entries \(k=0,1,2\) for each ordered pair of distinct axes in \(\{0,1,2\}\) | 18 |
| \(\mathrm{law}_{D9,0,2,\mathrm{right}}\) | \(04;\ 12,13,14;\ 21,22,23,24;\ 31,32,33,34;\ 40,41,42,43,44\) | 17 |
| \(\mathrm{law}_{D9,1,3,\mathrm{left}}\) | \(22,23,24;\ 32,33,34;\ 40,42,43,44\) | 10 |
| \(\mathrm{law}_{D9,2,4,\mathrm{left}}\) | \(22,23,24;\ 32,33,34;\ 40,42,43,44\) | 10 |

In particular, both assignments use exactly the same conditional \(D_9\) wall heights, the same diameter data and the same transverse mark. The changes occurred in an exact 52-dimensional kernel of the inherited equalities on the 101 trial coordinates. The rational candidate passed all original matrices on the eighteenth iteration. [Previous three-mark assignment](../../results/compact_distance_20261223/n9/transverseMark1sdp/lift_sphereSupported1/original_point.exact.json) · [Affected cone counts and iteration record](../../results/compact_distance_20261223/n9/sharedWall1sdp/neighbourRepair1/result.json)

## A direct test using the same wall and centre

There is a further pointwise incidence constraint to test at this assignment. At the marked endpoint \(p\), let \(C\) be the inverse unit-normal Gram matrix. In this paragraph positions on the stem start at one. For a shared wall with label \(m\), its contact column \(\beta_m\) has entries \(\cos(\pi/m)\) at position 2 and \(1/2\) at position 3. All other entries vanish. Put \(D_m=\beta_m^\top C\beta_m-1\). Its outward unit normal has tangent component \(-\sum_j(C\beta_m)_j n_j\) and time component \(\sqrt{D_m}\,p\).

Write \(x\) for the original normalized centre displacement and \(f_j=-\langle x,n_j\rangle\) for its wall heights. The centre satisfies this particular wall's halfspace, so \(\beta_m^\top C f\le\sqrt{D_m}\). Let \(h_m\) be the integral of the nine heights on the label-\(m\) subevent. Applying the same inequality before averaging gives

\[
  h_4+h_5=h_M,\qquad
  0\le h_{m,j}\le(21/50)a_m,\qquad
  \beta_m^\top C h_m\le\sqrt{D_m}\,a_m .
\]

Here \(h_M\) comprises the nine existing coordinates \(\mathrm{flow\_D9\_wall\_6\_0\_height}_j\). At the recovered point \(a_5=0\), so \(h_4=h_M\). This leaves a direct order-four comparison on its saved heights.

The same centre, approaching the opposite diameter endpoint, also sees \(p\) at least as far away as each neighbor \(p_i\). If \(X_i=(Cf)_i/\sqrt{C_{ii}}\), the ratio of the two hyperbolic distance cosines is \(\cosh L_i-X_i\sinh L_i\le1\). Thus for the same mass and the same height integral,

\[
   \frac{(Ch_m)_i}{\sqrt{C_{ii}}}\ \ge\
   a_m\,\tanh(L_i(m)/2)\qquad(i=1,2,3).
\]

All four comparisons have determined signs at the saved point. The [checker](../../scripts/check_compact_shared_wall_centre.py) reconstructs the inverse Gram, evaluates each radical in outward arithmetic and delivers rational enclosures for the integral slacks. [Four comparisons on the recovered assignment](../../results/compact_shared_wall_centre_20261226.json)
