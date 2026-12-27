# The unshared finite second edge at a \(D_9\) diameter endpoint

Consider the actual second opposite \(W\) at a \(D_9\) diameter endpoint \(p\), with the stem numbered from one. Suppose the opening is finite and this wall closes the second axis alone. Its event is the existing mask \((2,0)\) in the zero-based bit convention. The retained \(D_7\) has either a simple long-tip attachment at \(n_3\) or a simple fork-leaf attachment. Its old contact at \(n_2\) has magnitude \(\gamma=\cos(\pi/m)\) with \(m\ge4\), and \(W\) is perpendicular to \(n_1\). [Retained-edge derivation](compact_walls/joint_returns.md#a-disjoint-opening-at-the-long-tip-of-d_9)

For a long-tip attachment, remove \(n_3\) from the original nine walls and add \(W\). The resulting diagram is \(D_6\) disjoint from the three-node path \(n_1,n_2,W\), with successive orders \(3,m\). At \(m=4,5\) this diagram is elliptic. Its nine walls meet at a finite vertex. Indeed the orthogonal projection of an interior hyperboloid vector onto their orthogonal complement adds a nonnegative combination of their normals, preserves every other strict wall inequality, and yields a future timelike vector after projection. The vertex lies on the third edge out of \(p\); its entering wall is \(W\). This contradicts the mask. At \(m=6\) the three-node path itself is parabolic, excluded by compactness. Thus any long-tip attachment with this mask has \(m\ge7\). [Wall masks](compact_d9_opening_rows.md#second-wall-masks)

Write \(L_2\) for the length of the second edge and \(\rho=\operatorname{sech}L_2\). The actual two-edge identities \(t_1t_2=1/\sqrt2\), \(t_1^2=1-y_1^2/2\) and \(y_1^2=2(P^2+u-1)/(2P^2+u-1)\) give
\[
 \rho^2=\frac{1-u}{2P^2}, \qquad P^2=2(\gamma+c)^2 .
\]
Here \((c,u)=(1/2,1/2)\) on the long tip and \((1/4,7/8)\) on a fork leaf. Thus \(\rho^2\le1/[2(2\cos(\pi/7)+1)^2]\) on the long tip and \(\rho^2\le1/[32(1/\sqrt2+1/4)^2]\) on a fork. Since \(w_2=\tanh(L_2/2)=\sqrt{(1-\rho)/(1+\rho)}\), the [exact checker](../../scripts/check_compact_d9_finite_unshared_axis.py) rounds the smaller floor down rationally.

The same diameter comparison gives \(x_2\ge w_2\), where \(x_2=(Cf)_1/2\) in zero-based code indices. Multiplication by the existing event indicator and integration yields a scalar row involving only \(\texttt{flow_D9_wall_2_0_mass}\) and its nine original conditional height coordinates. Consequently the row survives every change to edge times, higher moments and conditional angle tables that preserves those ten inputs. It applies to every facet count and every finite order on this event.
