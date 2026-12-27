# A finite cutoff for the second bond at a marked \(D_9\) diameter endpoint

**If the second opening is finite, its Coxeter order is at most 95.** Here the second edge means the one releasing the second normal from the long tip of the \(D_9\) diagram. The conclusion allows every facet count and uses the same diameter endpoints as the fixed-nine model. The [ridge displacement](compact_d9_second_bond_gap.md) excludes the fork attachment already for order at least 71. For the long-tip attachment it controls three other edges at the original vertex, which would then have to share an impossible wall. The proof below also gives an order bound of 1599 using the elementary ridge projection alone, independently of the seven-dimensional radius estimate.

## Direction towards the high-order ridge

Take a long-tip second opening of order \(m\ge96\). Use the outward simple stem normals \(n_i=(-e_i+e_{i+1})/\sqrt2\), numbered from one. In the notation of the [ridge displacement proof](compact_d9_second_bond_gap.md) let \(N=n_2\), \(W\) be the entering wall, \(\gamma=\cos(\pi/m)\), \(s=2\sin(\pi/(2m))\), and \(W+N=hp+V\). Then

\[
  h^2=4\gamma^2+4\gamma+1/2,\qquad
  V=(2\gamma+1,2\gamma,2,0,\ldots,0)/\sqrt2.
\]

Indeed, the contacts of \(W\) with the old normals are \(\gamma\) at \(n_2\), \(1/2\) at \(n_3\), and zero elsewhere. Its spatial part is \((2\gamma+1,2\gamma+1,1,0,\ldots,0)/\sqrt2\), and adding \(N\) gives the displayed expression. In the limit \(\gamma\to1\), \(U=V/\|V\|\) tends to \((3,2,2,0,\ldots,0)/\sqrt{17}\).

Write \(H=rq-p\) for the true far endpoint, \(r=1/\cosh\Delta\). We have \(\|H\|<1\), \(\|V\|^2=h^2+s^2\), and \(H\cdot V\ge h-Bs\). The preceding proof allows \(B=\varphi s\) with the dimension-seven radius estimate, or \(B=1\) by the plain diameter comparison. Here \(h-Bs>0\). In particular the norm of the component of \(H\) orthogonal to \(U\) is at most

\[
  \sqrt{1-(h-Bs)^2/(h^2+s^2)}
  \le \frac{\sqrt{s^2+2hBs}}{h}.
\]

For any unit edge direction \(d\) below, \(C=U\cdot d>0\). Its actual axial height is therefore bounded by \(H\cdot d\le C+\sqrt{1-C^2}\,\sqrt{s^2+2hBs}/h\).

## Three short sides require an impossible common wall

In this paragraph use the zero-based indices \(5,6,7,8\) of the [third-edge cap](compact_d9_third_edge_cap.md), where \(6\) is the trivalent node and \(7,8\) are its two fork leaves. At the hub, \(d_6=(e_1+\cdots+e_7)/\sqrt7\). The leaves have directions \((e_1+\cdots+e_8\pm e_9)/3\). Thus

\[
 C_j=\frac{4\gamma+3}{\sqrt{j(8\gamma^2+4\gamma+5)}},
 \qquad j=7\text{ at the hub},\quad j=9\text{ at either leaf}.
\]

For \(m\ge96\), \(\gamma>999/1000\) by \(\pi<22/7\), and \(291/100<h<3\). The derivative of \((4\gamma+3)/\sqrt{8\gamma^2+4\gamma+5}\) has the sign of \(14-16\gamma\). Evaluating the endpoints of this interval, \(C_7<642/1000\), \(C_9<567/1000\), and their respective perpendicular components are less than \(77/100\) and \(83/100\). Since \(\sqrt{1+6\varphi}<82/25\), the displacement bound gives

\[
 H\cdot d_6<671/1000<\frac{\sqrt6}{\sqrt7+1},\qquad
 H\cdot d_7, H\cdot d_8<598/1000<\frac{\sqrt7}{3+\sqrt2}.
\]

These same three strict comparisons hold for \(m\ge1600\) even using \(B=1\), by substituting \(s\le22/(7\cdot1600)\) in the displayed square-root bound. The [rational checker](../../scripts/check_compact_d9_second_order_cutoff.py) verifies both sets of inequalities.

Each actual half-length tangent is at most its axial height. If the two-face on directions 5 and 6 had at least four sides, its side on direction 6 would have \(\tanh L_6>d_5\cdot d_6=\sqrt{6/7}\), contrary to the first comparison. Likewise the faces on 6 and either leaf must be triangles. The three triangles give one and the same entering wall at all four edges. The four released old nodes form a \(D_4\). Its union with the entering wall would have to be a Lannér diagram of order five, whereas deleting an unattached fork leaf forces its squared projection onto this \(D_4\) to be at most one. The geometric derivation and the inverse-Gram audit of this contradiction apply to the three half-angle comparisons at any \(D_9\) vertex. [Four-wall contradiction](compact_d9_third_edge_cap.md) · [Exact local Gram checks](../../results/compact_d9_third_edge_cap_20261226.json)

The earlier finite profile filter at order 16,000 also left no second edge among its survivors. This direct argument bounds the single specified bond for every choice of the other walls. The remaining finite orders and the disjoint second opening still require their own tests. [Earlier retained-label filter](../../results/compact_single_ridge_retained_labels_20261226.json)
