# Pure first pair and three exceptional tips in compact dimension nine

This child of the [remaining openings model](compact_nine_remaining.md)
keeps the same two oriented ends of one [selected diameter](compact_diameter_pair.md)
with weights one half. Every hypothetical compact nine-dimensional chamber
in the parent domain has this choice. Use all original variables,
equations, cones, shared walls, rank and incidence conditions and all 26
free feature potentials. There is no facet or dihedral order cutoff.
The comparisons below hold at each applicable end. Give them zero weight
at an end of the other type and integrate over the same measure as the
parent. The [geometric exclusions](compact_nine_prism_results.md) and
their inherited inputs await independent author review.

## One real parameter at the classical end

The [order-four cover](../../results/compact_nine_prism_results_20261227.json)
leaves only [two pure openings](compact_d9_pure_slices.md). In the parent
notation the finite shared mass, all five [tilted moments](compact_d9_tilted_second_support.md)
and the squared second residual vanish. The new edge ends at the foot on
the second wall. Thus [the distance quantities](compact_distances.md)
satisfy \(Z_2=T_2\) and its scale is \(\operatorname{sech} L_2=1-2Y_2\)
pointwise. Code indices start at zero.

Put \(u=t_2=\tanh L_2\), \(t_1t_2=1/\sqrt2\).
Then \(64/79\le u^2\le15/16\). Expanding the product of the distances
to these two bounds and dividing by \(u^2>0\) gives
\(1920t_1^2+1264t_2^2\le2209\). For either order of the two indices
write \(w=\tanh(L_i/2)\). In the [half-angle basis](compact_conditional_moments.py)
\(y_r=w^r/(1+w^2)^2,\ U_r=t_j y_r\). Thus
\[
 2U_{r+1}=(y_r+y_{r+2})/\sqrt2,\qquad 0\le r\le3 .
\]
Enclose the constant in both directions since the multiplier is nonnegative.

For the outward rational interval \([a,b]\) enclosing the range of \(u\),
let \(m_k=\int u^{k-2}\) for \(0\le k\le4\). In order these are the
integrals of \(2t_1^2,\sqrt2 t_1,1,t_2,t_2^2\).
The two-by-two matrix with index \(k=i+j,\ 0\le i,j\le1\) and entries
\((a+b)m_{k+1}-abm_k-m_{k+2}\) is positive semidefinite. Its integrand
is \((u-a)(b-u)(1,u)^\top(1,u)/u^2\).
Only \(m_1\) requires rounding. With absolute error at most
\(\epsilon N_{D_9}\), \(\epsilon=10^{-12}\), the entry errors are bounded
by \(2\epsilon,\epsilon,0\) times that mass in the upper triangle.
Adding \(3\epsilon N_{D_9}\) on both diagonals makes the change
positive semidefinite by diagonal dominance.

## The exceptional end

Use the [mask partition](compact_e8_first_masks.md) of the long tip
into finite masks 1 and 3 and dotted mask 1, with masses \(A,B,C\).
The squared singleton time is bounded below on the respective events
by \(1/13,1/49,4/625\) by the mask argument and the
[singleton comparison](compact_e8_singleton_chord.md). Integrate these
bounds for the four increasing functions giving \(T,T^2,W,Y\), rounding
each coefficient down.

At each tip \(i\) write \(H_{ik}=R_i\cdot U_k\) and
\(L_i=\ell_i^2=1-t_i^2+|R_i|^2\), with \(\ell_i\) the axial wall scale.
Here the subscripts \(4,6,7\) are the component indices. For the long
tip the [parent bound](compact_nine_remaining.md) is
\(L_4+1.28H_{43}\le.309\). On a dotted opening the
[scale formulas](compact_e8_long_tip_transverse_budget.md) improve the
right side to \(1/4\). In fact on a perpendicular opening
\(H_{43}=0,\ell_4=1/(2\gamma)\), and on an attached opening
\(H_{43}=\sqrt3\ell_4/4,\ell_4=1/(2\gamma+3/2)\) for released magnitude
\(\gamma\). Use \(\gamma>1\) for dotted openings. Conversely on finite
openings \(\gamma<1\) implies
\(\ell_4+1.733H_{43}\ge1/2\) and \(L_4+1.361H_{43}\ge1/4\).
These follow at \(\ell_4=1/2\) or \(2/7\) and increase thereafter.
Also \(\ell_4-2.309H_{43}\ge0\), with lower bound \(1/2\) on finite
mask 1, which is perpendicular to the old retained component.

For the other tips use the [complete extensions](compact_e8_tip_residual_ratio.md).
Deleting 6 or 7 leaves a connected \(D_7\) or \(A_7\) respectively.
Only one attachment is possible, since two give a cycle. For inverse
unit Gram \(G\), write \(d=G_{ii}\), \(P_{jk}=G_{jk}-G_{ji}G_{ik}/d\).
An attachment of magnitude \(b\) to old node \(j\) requires
\(b^2P_{jj}<1\). This allows single bonds and, only for \(i=7\),
a double at 4 or 6. The [heavy contact rule](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8)
requires \(\gamma\ge1/\sqrt2\) for a simple attachment.
With no attachment the lower bound is \(\cos(\pi/5)\). Indeed a
sole double at any tip gives an affine subdiagram on the new wall,
that arm, the hub and the initial node of each other arm. A null
vector has entries \(1,\sqrt2,1/\sqrt2\) at the new node, along
the arm including the hub, and at the two leaves respectively.
This also excludes \(\gamma=0\) for a double attachment.
For a double at 4 with \(i=7\), the value \(\gamma=1/2\) creates the
affine path \(3,4,T,7,0\) with bond orders \(3,4,3,3\). Its leading
determinants are \(1,3/4,1/4,1/16,0\). Thus use the lower bound
\(1/\sqrt2\) there and \(1/2\) for the double at 6.

For every allowed column, including \(b=0\) with the corresponding
terms omitted, projection gives
\[
 \ell_i=\frac{\sqrt d}{d\gamma+G_{ij}b},\qquad
 H_{ik}=\ell_i b P_{jk}/\sqrt{G_{kk}} .
\]
These expressions are independent of any singleton contact.
The [generator](compact_nine_pure_openings.py) checks all columns
using outward rational bounds at the least allowed \(\gamma\), and
again at 1 for a dotted opening. All terms decrease with \(\gamma\).
A dotted wall cannot close any other edge, since that would require
it to meet its disjoint released wall. Writing \(D_i\) for this indicator
gives the following pointwise inequalities.
\[
 \begin{aligned}
 L_6+1.55H_{65}+.058D_6&\le.191,\\
 L_6+H_{67}&\le.191,\\
 L_7+.11H_{74}+.19H_{76}+.033D_7&\le.0955.
 \end{aligned}
\]
The local controls check the inverse Gram, every permitted attachment,
both pure length endpoints, the original parent identities and projection
regressions. These necessary conditions make no assertion that each
column occurs or that the SDP is infeasible.
