# Distinct length intervals on five orthogonal pure singleton edges

Use the [clipped-box comparison](compact_pure_axes_boxes.md) on each residual interval box for five edges, with ordered endpoint bounds \(l_i\le t_i\le h_i\). On a further unit edge axis \(e\) in the orthogonal spherical complement, the collar supplies the common rational length floor \(a\le\tanh L_e\), with \(a^2\le(1-h_1^2)/(1+3h_1^2)\) and \(a\) chosen by a downward integer square root. No orthogonality assumption is made for the closing wall on this sixth edge.

For any \(0\le y_i\le l_i\), \(r=1-\sum h_i y_i\ge0\), both \(x=y\) and \(x=y+ra e\) are compulsory Klein points. For the second point put \(s=1-\sum t_i y_i\ge r\). If \(s>0\), the formula
\[
 v+x=s\bigl(v+(ra/s)e\bigr)+\sum_i (y_i/\cosh L_i)w_i
\]
expresses it as a positive combination of a point on the actual sixth edge and the five pure closing normals. All additional walls pair nonpositively. The known five pure walls satisfy their inequalities by \(y_i\le l_i\). The old incident walls do as well. If \(s=0\), then \(r=0\) and the pure-axis result applies. The norm is at most one, since \(\sum y_i^2\le1-r\) and \((ra)^2\le r\); a limiting null point supplies the Klein comparison by continuity.

The [residual checker](../../scripts/check_compact_five_pure_box_duals.py) selects all clipped corners by setting a subset of coordinates to their lower endpoint \(l_i\), and optionally spending the whole remaining sum on one more coordinate. For each cell it verifies the weighted common-line obstruction using only rational Gram coordinates. Every positive certificate contains all nonzero weights, the six positive elimination pivots of \(I-A\) and the strictly positive value of \(\operatorname{tr}A-1-b^\top(I+A)^{-1}b\). A local numerical weight proposal with a nonpositive verified bound leaves the cell open.
