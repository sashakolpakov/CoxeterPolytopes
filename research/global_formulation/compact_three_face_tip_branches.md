# The two long-tip alternatives above the singleton three-face

Take the [thirteen fixed walls](compact_positive_singleton_face_line.md) at its \(D_6+3A_1\) vertex \(v\). Put \(s^2=1/\sqrt2,\ p=1/(2s),\ c=\sqrt{1+s^2},\ d=\sqrt{1+p^2}\). An exterior wall of height \(h=-v\cdot Q\) has short-axis magnitude \(b\) and opposite-cap magnitude \(ph-db\). On each long singleton it likewise gives \(b'\) and \(sh-cb'\). Every positive magnitude is \(\cos(\pi/m)\), \(m\ge3\), or exceeds 1.

The [three-face height calculation](compact_thirteen_wall_d6_fibres.md) shows that below \(E=\sqrt2s\) only \(h=s\) can occur. At \(s\) all three singleton contacts vanish and the only \(D_6\) contact is the order-eight bond at long tip 0. In the standard orthonormal \(D_6\) coordinates \(x_1\ge x_2\ge x_3\ge x_4\ge x_5\ge |x_6|\), this means the unique possible lower wall is
\[
                  Q_0=sv+ce_1 .
\]
Indeed \(e_1\) is the unit fundamental direction of node 0, and the unit-normal equation fixes the positive coefficient \(c\). The coefficient on the old node is \(c/\sqrt2=\cos(\pi/8)\).

In fact every other wall outside the thirteen has height at least
\[
                         H=\frac{\cos(\pi/5)}{p}.
\]
For \(E\le h<H\) the short contact obeys \(b\le ph/d<1/\sqrt2\), forcing \(b=0\) or \(1/2\). A simple contact gives \(0<ph-d/2<1/2\). If \(b=0\), then \(ph\in[1/\sqrt2,\cos(\pi/5))\) forces \(h=E\). At this height \(sh=1\) and \(b'\le1/c<\cos(\pi/5)\). A zero contact yields the forbidden parallel magnitude 1. The magnitudes \(b'=1/2,1/\sqrt2\) both give \(0<1-cb'<1/2\). These alternatives exhaust the spectrum.

This yields two geometric branches. If \(Q_0\) occurs, adjoin it to the three pure singleton cap normals. The four spatial cap directions \(e_i\) are orthonormal. The remaining five coordinates obey the old \(D_6\) chamber inequalities, in particular \(x_2\le x_1\). The four-singleton theorem cannot be invoked directly here: a nonzero point with \(x_1=0\) is impossible in the remaining \(D_5\) cone. If \(Q_0\) is absent, use only the three singleton caps. In both cases every unspecified wall now has height at least \(H\). All the other known mirrors are checked separately.

An explicit family of compulsory points captures the mixed effect of the height and caps. Let \(R\le H/\sqrt{1+H^2}\), \(t_i=s_i/c_i\), and \(u_i\ge0\), with \(\alpha=1-\sum_i t_iu_i\ge0\). At spatial point \(x\), suppose
\[
             \Big\|x-\sum_i u_i e_i\Big\|\le R\alpha .
\]
The unnormalized vector \(v+x\) is a sum of \(\sum_i(u_i/c_i)Q_i\) and a residual vector \(\alpha v+x-\sum_i u_i e_i\). All products of the first term with an unspecified facet normal are nonpositive. For any such normal its spatial part has magnitude \(\sqrt{1+h^2}\); the residual product is at most \(-\alpha h+R\alpha\sqrt{1+h^2}\le0\). Thus the displayed inequality and the known chamber halfspaces suffice. If the point has norm below one it belongs to every compact completion in that branch. A point with norm at least one would supply an ideal ray, by taking the segment from zero.

The [worker](../../scripts/check_compact_three_face_tip_branches.py) uses rational upper bounds \(T_i\) on \(t_i\) and rational \(R>4/5\). For a chosen coordinate vector \(z\) in the cap directions it evaluates
\[
 R^2(1-T\cdot u)^2-\|z-u\|^2
\]
at explicit nonnegative \(u\) with nonnegative time coefficient. Each nonnegative value bounds from below the squared available radius in the perpendicular coordinates. It constructs points on several \(D_6\) or \(D_5\) directions and retains the original 129 compulsory comparisons. The check uses \(0\le z_i\le t_i\), the actual polar inequality on the three singleton directions, and the original \(D_6\) chamber inequalities. When \(Q_0\) occurs it also checks \(x_1\le s/c\). The finite test can certify either a rational line on these points or a common-line obstruction on every compact completion in the branch, using the exact moment matrix. Failure to find either leaves that branch unresolved.

Both alternatives already contradict the [earlier line](compact_three_face_continuum_line.md) and its rational perturbation. The branch without \(Q_0\) supplies \(R e_1\). With \(Q_0\), the point \((s/c)(e_1+d_7)\), for the long singleton direction \(d_7\), lies in the chamber since its two cap coefficients have total time \(2(s/c)^2<1\). It lies on both cap walls by their defining equalities. All other wall products are nonpositive by the representation as a positive sum of the two cap normals and \(v\). Both points violate the required distance comparison for the saved lines, with strictly negative rational margins after inward rounding.
