# Compact nine through two endpoint types

**The scalar and diagonal conditions admit the whole strict diameter
interval on \(D_9\) alone.** The [two exact witnesses](#the-entire-strict-interval)
also enforce both radius matrices after interpolation. The full SDP
remains undecided. Compact dimension nine stays open and the accepted
bounds are unchanged.

## What the proof needs

The [dimension-ten proof](compact_ten_height_review.md) uses a farthest
vertex. Its three rank inequalities sum to \(E\ge1\), contradicting
\(E<1\). The long calculation is in establishing those inequalities,
before taking the sum. The final LP has a three-row certificate.

In nine, write \(m_R\) for the mass of rank pattern \(R\) and \(s_R\)
for its integrated energy. The [31-type reduction](compact_nine_energy_attempt.md)
has the same three obligations.

| Ranks | Covered types | Needed for \(s_R\ge m_R\) |
|---|---:|---|
| \(0,2,7\) | 24/24 | Complete under the inherited assumptions |
| \(0,0,9\) | 2/3 | Exclude the pure first pair at \(D_9\) |
| \(0,1,8\) | 3/4 | Exclude \(E_8+A_1\) |

For the [chosen diameter pair](compact_diameter_pair.md) put equal
mass on the two orientations. Let \(D=1-E\) and write \(d_i=m_i-s_i\)
for the deficits of the two surviving frames. At a genuine chamber
\(D=\operatorname{sech}^2\Delta>0\), \(d_i=m_iD\) and \(\sum_i m_i=1\).
Thus the same proof can finish either by covering both outstanding rows
or by a **single joint inequality \(d_1+d_2\le0\)**. This explains
the target of the global calculation. All geometric reductions are
conditional on the cited sources, with independent author review pending.

## What the model keeps

1. The [wall incidence conditions](compact_wall_flow.md) assign one
   height vector and one collection of moments to each maximum. A wall
   closing several edges contributes consistently to all of them.
2. The [Gram projection](compact_scalar_gram_projection.md) uses the
   scalar model's coordinates and the supported positive semidefinite
   conditions. Sharing these coordinates is essential for a joint test.
3. The [new geometric comparisons](compact_nine_pure_openings.md)
   use a single length parameter for the first two \(D_9\) walls, and
   the singleton speed and three tip scales at \(E_8+A_1\). All are
   integrated against the existing endpoint measures.

The [registration](../../results/compact_distance_20261223/n9/pureOpenings1sdp/registration/result.json)
retains every parent constraint and all 26 free potentials. The
[new rows](compact_nine_pure_openings.py) introduce no variable.
Nine identities set the finite or tilted second-wall terms to zero and
identify the perpendicular distance and scale. Sixteen scalar
inequalities enclose eight half-angle identities. A secant and one
two-by-two positive semidefinite block use the full pure interval.
The eleven exceptional inequalities come from the singleton and the
three tips. In the tip bounds the scale and tilted terms are
nonincreasing with the released contact at fixed dotted status.

| Stage | Variables | Equations | Cones |
|---|---:|---:|---:|
| [Scalar parent](../../results/compact_distance_20261223/n9/contactJung1lp/result.json) | 17,334 | 12,374 | 127,256 |
| [Gram projection](../../results/compact_distance_20261223/n9/scalarGramProjection1sdp/result.json) | 17,335 | 12,374 | 132,507 |
| [Previous input](../../results/compact_distance_20261223/n9/remainingOpenings1sdp/result.json) | 17,349 | 12,383 | 133,039 |
| [Pure first pair](../../results/compact_distance_20261223/n9/pureOpenings1sdp/result.json) | 17,349 | 12,392 | 133,068 |
| [Previous reduced model](../../results/compact_distance_20261223/n9/remainingOpenings1sdp/pass2/result.json) | 1,825 | 0 | 27,852 |
| [New reduced model](../../results/compact_distance_20261223/n9/pureOpenings1sdp/pass2/result.json) | 1,778 | 0 | 27,188 |

The [first pass](../../results/compact_distance_20261223/n9/pureOpenings1sdp/warm1/result.json)
exposed 103 additional equations of rank 50. The second pass closed
these implications. The [full replay](../../results/compact_distance_20261223/n9/pureOpenings1sdp/verified1/result.json)
reconstructed every original coordinate. The [structure check](../../scripts/check_compact_pure_openings_structure.py)
composed the two verified maps and assigned each target to its earliest
original representative. All 29 new cones remain distinct in this
reduction. This count gives no minimality or independence claim.

| First source of each reduced cone | Scalars | Matrices |
|---|---:|---:|
| Initial scalar model | 25,911 | 0 |
| Gram projection | 2 | 992 |
| Subsequent constraints through the previous model | 52 | 202 |
| Pure first pair | 17 | 1 |
| Exceptional singleton and tips | 11 | 0 |
| Total | 25,993 | 1,195 |

The [conditioned input](../../results/compact_distance_20261223/n9/pureOpenings1sdp/ready1/result.json)
has largest matrix order 17. The [previous input](../../results/compact_distance_20261223/n9/remainingOpenings1sdp/ready1/result.json)
had 26,612 scalars and 1,240 matrices of order at most 18.

## Eliminating the radius on paper

The [exact source check](../../results/compact_nine_pure_structure_20261227.json)
found the finite radius coordinate \(t\) in four blocks and no equations.
It matched every entry of the following matrices. With
\(m_i,d_i\) in the flow coordinates, they are
\[
 \begin{pmatrix}D&1\\1&t\end{pmatrix}\succeq0,\qquad
 \begin{pmatrix}t&m_1&m_2\\m_1&d_1&0\\m_2&0&d_2\end{pmatrix}\succeq0,
 \qquad
 t\ge375/2,\quad t\ge375/2-(662799/10000)N_{D_9}.
\]
For any fixed assignment of the other coordinates satisfying their
constraints, **a finite \(t\) exists exactly when**
\[
 D>0,\qquad d_i\ge0,\qquad d_i=0\ \Longrightarrow\ m_i=0 .
\]
Indeed a zero diagonal in a positive semidefinite matrix forces its row
to vanish. After deleting such rows, the Schur complements require only
\(t\ge1/D\) and \(t\ge\sum_{d_i>0}m_i^2/d_i\). Take the maximum of those
two lower bounds and the two scalar bounds. This proves both directions.
The distinction between \(t\ge1/D\) in the relaxation and equality on
an actual chamber matters.

One can now express the test in the [scaling of dimension ten](compact_walls/linear_program.md#a-feasibility-test-without-a-strict-inequality).
Homogenize every remaining row, replacing its constant by that constant
times a mass \(M\). Require \(M\ge1\) and \(\widehat D\ge1\). For each
of the two frames either set \(\widehat m_i=0,\ \widehat d_i\ge0\),
or require \(\widehat d_i\ge1\). To lift a normalized assignment,
multiply by any \(M\) at least one, \(1/D\), and \(1/d_i\) for each
positive deficit. Conversely divide by \(M\) and use the finite choice
of \(t\) above. Thus strictness can be handled by finitely many closed
support cases. On an actual chamber only the two pure choices and the
mixed pair arise. In fact the choice \(M=2/D\) on an actual pair gives
\[
  (\widehat d_1,\widehat d_2)\in\{(2,0),(1,1),(0,2)\},
  \qquad \widehat m_i=M\widehat d_i/2 .
\]
This last identity is linear once a case is fixed. It uses a single
physical diameter, so it need not hold on arbitrary convex combinations.
The registered solver input keeps all four radius blocks.

## SDPA and original-coordinate checks

The [preflight](../../results/compact_distance_20261223/n9/pureOpenings1sdp/ready1/solver_ready.json)
passed. [SDPA](../../results/compact_distance_20261223/n9/pureOpenings1sdp/native1/solver.stdout)
stopped at iteration 39 in phase pFEAS when the step became too small.
The gap was approximately \(1.83\cdot10^{-8}\). The auxiliary margin
and the phase do not decide feasibility.

The [exact check](../../scripts/check_compact_pure_openings_native.py)
evaluated the saved decimals through the original substitution map.
The [record](../../results/compact_distance_20261223/n9/pureOpenings1sdp/literal1/result.json)
shows that all 12,392 equations pass. Of the original scalar
inequalities, 127,311 pass and 34 fail. Of the original matrices,
5,596 pass and 127 fail. The worst scalar slack is approximately
\(-3.91\cdot10^{-9}\) on the fourth half-angle identity in the
first orientation. The new interval matrix passes, whereas the
previous point failed that matrix and 21 of the 37 new scalar
conditions including equations. Neither saved point proves feasibility.
The run supplied no infeasibility certificate.

## How far the linear proof goes

The [linear test](../../scripts/check_compact_pure_openings_linear.py)
asks whether scalar rows and matrix diagonals can already give a
contradiction. It uses the verified substitutions of the **same**
registered SDP. In particular these include every linear identity
exposed by the matrix reductions. Test every original scalar row and
every original matrix diagonal in those coordinates. Only nonnegative
constants and exact positive multiples are discarded in this step.
The [input](../../results/compact_distance_20261223/n9/pureOpenings1sdp/linear1/input.json)
has 26,845 distinct rows in 1,778 coordinates, obtained from
127,345 scalar rows and 16,180 matrix diagonals.

The [rational primal and dual checks](../../results/compact_distance_20261223/n9/pureOpenings1sdp/linear1/result.json)
give
\[
                  \max D = 2/375 .
\]
The two nonzero dual multipliers are both one. The rows are the two
frame support bounds \(s_i\ge(373/375)m_i\). Adding them gives
\(E\ge373/375\), exactly the bound already supplied as input.
The [matching witness](../../results/compact_distance_20261223/n9/pureOpenings1sdp/linear1/witness.json)
has \(m_{D_9}=1,\ m_{E_8+A_1}=0,\ t=375/2\). It satisfies both
radius matrices. The original-coordinate check rejects 274 other
matrix blocks. For instance the new interval matrix has both
diagonal entries zero and a nonzero off-diagonal entry. Its determinant
is strictly negative. Thus one must distinguish the LP optimum from
the undecided SDP.

## The entire strict interval

The boundary value alone would leave open a proof exploiting the strict
diameter bound. On exactly the same linear rows the
[second solve](../../scripts/check_compact_pure_openings_interval.py)
maximizes \(N_{D_9}-D\). Its [exact optimum](../../results/compact_distance_20261223/n9/pureOpenings1sdp/linearInterval1/soplex/result.json)
is one. The [limit witness](../../results/compact_distance_20261223/n9/pureOpenings1sdp/linearInterval1/limit.json)
has \(N_{D_9}=1,\ D=0\). This limiting assignment has no finite physical
radius. The [interval checker](../../results/compact_distance_20261223/n9/pureOpenings1sdp/linearInterval1/result.json)
checked both witnesses against the 12,392 original equations and all
143,525 original diagonal entries, including the scalar inequalities.
It also traced the two upper-bound multipliers to their original rows.

Write \(x_0,x_*\) for the two assignments at \(0,2/375\). For any
\(0<D<2/375\), set \(\lambda=375D/2\). Use the coordinates
\[
              x=(1-\lambda)x_0+\lambda x_*,\qquad t=1/D,
\]
where the displayed \(t\) replaces just that one coordinate of \(x\).
All equations and scalar or diagonal inequalities independent of \(t\)
follow by linearity. The endpoint masses are \((1,0)\), the deficits
are \((D,0)\), and \(1/D>375/2\). The two scalar bounds on \(t\)
hold, and the two radius matrices reduce up to permutation and a zero
row and column to
\[
 \begin{pmatrix}D&1\\1&1/D\end{pmatrix}
 =(\sqrt D,1/\sqrt D)^\top(\sqrt D,1/\sqrt D).
\]
This verifies every occurrence of the replaced coordinate. It also
implies that no reweighting of these linear rows or tightening of the
diameter ceiling to a smaller positive number can yield the desired
contradiction. The proof uses no exceptional mass. Additional conditions
that vanish identically at pure \(D_9\) therefore cannot close this
linear test. Any use of other off-diagonal matrix relations requires
its own argument.

The two SoPlex searches use only consequences of the preflight-verified
input. The first [watchdog record](../../results/compact9_pure_linear1_20261227.json)
reports the full cone census, and the [second](../../results/compact9_pure_interval1_20261227.json)
records the interval checks. These statements concern necessary moment
data. No assignment here is claimed to be a realizable chamber.
