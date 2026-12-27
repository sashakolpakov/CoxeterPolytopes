# Three singleton owners and the \(D_6\) long-tip edge at a transverse maximum

Use the numbered \(D_6+3A_1\) diagram and the actual endpoints \(p,q,v\) of the [complementary collar](compact_cross_component_collar.md). Put \(S=X+Y\), \(r_*=10^{-4}\), \(a_*=b_*=(1+r_*)/2\), and \(\mu=(S_6+S_7+S_8)/3\). No compact chamber at that simultaneous maximum can satisfy
\[
 |a-a_*|,|b-a_*|,|r-r_*|<10^{-10},\qquad
 S_3>2.179,\qquad S_0/\sqrt2<.403,\qquad
 V=\sum_{i=6}^8(S_i-\mu)^2<.000224 .
\]
This condition is unchanged by permuting the three singleton axes. It gives a bound at every allowed mean singleton height. The remaining \(D_6\) heights and the individual endpoint allocations are free.

Write \(y_i=S_i/\sqrt{C_{ii}}\) for a unit-dual sum, \(C=G^{-1}\), \(t_i=\tanh L_i,\ x_i=\sinh L_i\). Use \(T,R,A,B,J,r_\pm,a_\pm\) from the collar proof, so \(t_i\le T(y_i)\) and \(g_i/t_i\ge R(S_i)\) on each singleton for \(g_i=S_i/(a+b)\). The two-endpoint identities give
\[
 S^\top G S=(a+b)^2-2r-2r^2 .
\]
The \(D_6\) contribution is at least \(S_3^2/C_{33}=S_3^2/8\) by Cauchy–Schwarz, and the singleton contribution is at least \(3\mu^2\). Thus \(\mu<.3682\). Every singleton has \(x_i<.89\). The long-tip edge has \(t_0<1/\sqrt2\).

## No core or singleton attachment can occur

If a single wall \(w=hv+u\) were to close two singleton edges \(i,j\), its two endpoint halfspaces would imply \(g_i/t_i+g_j/t_j\le1\). Every pair has at least one \(t\ge.21\) by the universal short-edge collar. Since \(T(.1)<.21\), at least one of \(S_i,S_j\) exceeds .1. This is impossible since \(R(0)+R(.1)>1\). All three actual owners are distinct. [Short-edge theorem](compact_universal_short_edges.md) [Pair comparison](compact_short_edge_matching.md)

For a contact from the owner of \(i\) to the retained old singleton \(j\), their distinct normals give \(h_i\ge1/(2t_j)\). The contact contributes at least \(1/4\) to the retention cost \(P_i<1\), while \(h_i=x_i\sqrt{1-P_i}\). A necessary condition is therefore \(x_i t_j\ge1/\sqrt3\). The following uniform comparison excludes it. If \(u=S_i-\mu\), the zero-sum condition and dispersion bound \(H=.000224\) give
\[
 |u|\le\sqrt{2H/3},\qquad
 S_j-\mu\le-u/2+\sqrt{(H-3u^2/2)/2}.
\]
Divide the first interval, enlarged by an outward rational square root, into 128 closed intervals \([l,h]\). On each interval use the upper heights \(.3682+h\) and \(.3682-l/2+\sqrt{(H-3\min_{[l,h]}u^2/2)/2}\). Applying \(T\) and the increasing map \(t\mapsto t^2/(1-t^2)\) gives \(3x_i^2t_j^2<1\) on every nonempty interval. This uses both coordinates on the same observation, for each of the six ordered pairs.

An owner involving the \(D_6\) core has a single simple contact to a diagonal-2 or diagonal-3 core node, by the finite retained-cost argument in the complementary collar. The diagonal-3 case has \(P_i=3/4\), which forces \(x_i^2\ge1\) from the discrete released cosine. Thus the only possible contact is simple to the long tip 0. Here \(P_i=1/2\) and the released cosine squared is \((1+x_i^2)/2<1\). Replacing tip 0 by this owner gives the finite orthogonal sum \(D_5+I_2(m_i)+2A_1\). This spherical replacement is a genuine vertex. Projection of a strict chamber point off its nine normals, followed by normalization, gives a finite vertex with all other products negative by inverse Gram positivity and acuteness. Hence the very same wall closes the long-tip edge. Its spatial projection on that edge direction is \(1/\sqrt2\), since \(c_0=1/2,\ C_{00}=2\) and the singleton component is orthogonal. Consequently \(t_0=\sqrt2h_i=x_i\), and \(h_i<1/2\).

Any other singleton owner with a core contact would now have to close that same long-tip edge. Distinct owners cannot both do so. The remaining two owners therefore avoid the core and, as proved above, have no retained singleton contacts. They have zero spatial overlap with the first owner. Its Gram magnitude with either is \(h_i h_j<1/2\) since \(h_i<1/2,\ h_j\le x_j<1\). This strictly positive magnitude violates the Coxeter gap. Thus all three walls are pure.

## A compulsory second point on one common line

The three pairwise owner magnitudes are \(x_i x_j>0\). Each is below \(.89^2<\cos(\pi/5)\), so belongs to \(\{1/2,1/\sqrt2\}\). Three simple bonds would be parabolic. Exactly two bonds of order four would give squared height one at their common endpoint by the identity \(x_i^2=(x_ix_j)(x_ix_k)/(x_jx_k)\), contrary to \(x_i<.89\). When there is one bond of order four, its ends have equal heights by the two simple bonds to the third owner. When all three orders are four, all three heights are equal. In each remaining case take an order-four pair \(i,j\). Then \(x_i=x_j=2^{-1/4}\) and \(t_i=t_j=\sqrt{\sqrt2-1}\).

Put \(z=.6435(d_i+d_j)\) and \(n=\|z\|^2\). The timelike ray \(v+z\) belongs to the chamber. The two pure inequalities hold by the lower bound on \(t_i,t_j\). For every other wall, express \(v+z\) as \((1-.6435(t_i+t_j))v+.6435\sum_{l=i,j}w_l/\cosh L_l\). These coefficients are nonnegative. Its normalized point must be in the transverse tube since squared distance to the line attains its maximum on vertices. [Compulsory points and tube comparison](compact_central_singleton_owners.md)

Write \(P,Q\) for the two scaled endpoint tangent projections on \(z\). Then \(0\le P+Q\le K=2(.6435)(.3682+\sqrt{2H/3})\) and \((P-Q)^2\le Jn\). The sign of the increase in squared transverse distance is bounded below by
\[
 (2a_-^2-2r_+a_+^2)n+(1-r_+)K^2/2-2a_+K-(1+r_+)Jn/2>0.
\]
Indeed the quadratic in \(P+Q\) decreases through \(K\). This contradicts the common farthest choice of \(v\).

## Exact row and scope

Use the same 36 Gram gates and three scalar gates as the complementary collar. Add
\[
 \frac{(S_3-2.1815)^2}{.0025^2}+
 \frac{(S_0/H_0-.39)^2}{.013^2}+
 \frac{V}{.000224},\qquad H_0=\lfloor10^4\sqrt2\rfloor/10^4.
\]
A sum below one forces the fixed numbered Gram and every displayed hypothesis, so its cell expectation minus mass is nonnegative. The resulting three affine rows use existing second moments only. At other spherical types the Gram gaps already prevent a sum below one. The [row compiler](compact_balanced_singleton_collar.py) verifies the rational inequalities and returns a bound for each contact slice. The row applies for arbitrary input orientations and every compact dimension-nine facet count.
