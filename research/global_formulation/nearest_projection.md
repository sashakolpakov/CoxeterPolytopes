# What remains of the nearest-wall LP

The [geometric reduction](nearest_wall.md) starts with the least
positive vertex–wall slack in the Klein ball. It excludes an ideal
mark. The [connected argument](nearest_connected.md) and the
component prices exclude a connected finite mark and every mark
with nearest-wall parameter \(A\ge4/3\). The [mixed-direction
argument](nearest_mixed.md) explains why retaining all polygons
through the mark still loses essential constraints.

These results do not assume the external branch calculations or their
initial component prices. They are research arguments under review.
The open case is a disconnected mark with \(A<4/3\). The following
projection further restricts which large components the nearest wall
can meet.

## A component carrying more than one unit of squared norm

Keep the notation of the geometric reduction. For any component \(T\)
let \(Q=\|v_T\|^2\), \(R=\|v-v_T\|^2\). Suppose \(Q>1\).
Every direction outside \(T\) is uncut by \(c\), since deleting
its node retains cost at least \(Q\). Thus
\(A x\cdot(v-v_T)\ge R\) by (4) and the nonnegative coefficients
of \(v-v_T\). This spends at least \(R/A^2\) of the energy outside
\(T\). Put
\[
                D=\sqrt{Q-1},\qquad X=A x_T/D .
\]
As \(A^2=D^2+R\), we have \(\|X\|<1\). Within \(T\),
\[
 D X\cdot u_i\ge D-1/d_i,\qquad
 D X\cdot u_i\ge b_i\quad(b_i<D),\qquad
 \sum_{i\in T:\ b_i\ge D}\beta_i>1 .
\]
The last inequality follows from (5), since all originally cut
directions are in \(T\) and \(D\le A\). These are exactly the three
inputs to the connected proof. The rescaling is a substitution in
the original inequalities, with no change of interior point or
assertion that a component defines a new Coxeter polytope.

Consequently \(Q\le1\) for all components of rank at least 22.
The same conclusion holds at **rank 21** as follows.

* For \(B_{21},D_{21}\) use \(Q\le1+A^2<25/9\). A single fork
  contact in \(D\) costs at least \(21/8\), ruling out any second
  contact since that adds at least \(1/2\). A lone fork contact
  would have to exceed one. The stem argument is unchanged, using
  indices 2 and 19 at the end. The contradiction is
  \(1+\sqrt{1/2-1/38}>\sqrt{2+2\sqrt{2/19}}\).
* For \(A_{21}\) take \(N=22\) in the connected proof. The cost
  \(3-2/N\) of three halves and the minimum adjacent cost
  \(2+\sqrt2-2(1+1/\sqrt2)^2/N\) already exceed \(25/9\).
  For two contacts at most one each, the deletion argument still
  gives \(i=1,\ j=N-k,\ k\le4\). The minimum at \(k=5,N-2\)
  exceeds \(25/9\) by direct substitution. Here \(j\ge18\)
  suffices to force \(\beta_1=1/\sqrt2\). The interior deletion
  bounds still hold, replacing \(19/40\) by \(9/19\) at node 3.
  For a single large contact the final two-direction test still
  uses a difference of squares above \(3/10\) and a cosine below
  \(3/20\). With a second contact its index is 21, as before.
  The final comparison with indices \(2,19,11\) gives
  \[
   \frac32+\frac34(1-\sqrt{22/114}-1/(2\sqrt{11}))
   >\sqrt{9/4+2\sqrt{6/380}+\sqrt{1/10}+\sqrt{3/19}} .
  \]
  This uses \(D<4/3\).

For \(B_r,D_r\) the argument even works from \(r=15\). A fork
contact plus a stem contact costs at least \(r/8+1/2+1/2\)
including the cross term. Two fork contacts already cost at least
\(r/4\). The last comparison uses nodes 2 and 13, since
\(1+\sqrt{1/2-1/26}>\sqrt{2+2\sqrt{2/13}}\).

## Consequence for a long component next to an isolated wall

For \(B_r,D_r\) of rank at least 15, \(Q\le1\) leaves exactly the
following possibilities before other tests.
There are no contacts, one half contact at stem node 1, one
\(1/\sqrt2\) contact there, or one half contact at stem node 2.
Indeed the first two inverse diagonals are 2 and 4, the rest exceed
4 and all cross terms are nonnegative.

If the remaining diagram consists of one isolated wall \(f\), write
\(\gamma\) for its contact with \(c\). Then \(A^2=Q+\gamma^2-1\).
When \(Q=1\) the isolated edge ends at a cusp with representative
\(p-f\) because \(A=\gamma\). The known large component together
with \(c\) gives a full affine diagram there. We exclude this case below at rank at least 21.
When \(Q=1/2\) one needs \(\gamma>1/\sqrt2\).
When \(Q=0\) one needs \(\gamma>1\). These latter inequalities
alone do not contradict the energy bound. In particular the isolated
ultraparallel wall still allows arbitrarily small \(A\) in the local
projection.

## The case \(Q=1\) next to an isolated wall is impossible for \(r\ge21\)

Here we assume the entire vertex diagram is \(B_r+A_1\) or \(D_r+A_1\).
The equality \(b_f=A=\gamma\) forces the cusp along \(p-f\).
In its link the new wall \(c\) completes the large connected diagram.
Its kernel with minimum mark one gives \(N=m_c(p-f)\), where
\(m_c\ge1\), by comparing the time coordinates at \(p\).

The two-sample argument can use *internal* nodes of the affine diagram.
In the chart at \(N\) the factor has height one. For a pair of nodes
of marks \(m_i,m_j\) and squared distance \(l\), averaging (2) with
the coefficient \(F(N)\) retained gives
\(F(N)l/4<1/m_i+1/m_j\).

* Attaching a 4-bond to the first stem node of \(B_r\) gives
  \(\widetilde C_r\). Take the two inner neighbors of the ends,
  with marks \(\sqrt2\) and squared distance \(r-2\).
* Attaching a 4-bond there in \(D_r\), or a simple bond at node 2
  of \(B_r\), gives \(\widetilde B_r\). Attaching a simple bond at
  node 2 of \(D_r\) gives \(\widetilde D_r\). Along the stem of
  mark-two nodes one has at least \(r-4\) steps of resistance \(1/2\).
  Use the two extremes of this stem.

Consequently
\[
 A(1-y_f)=F(p-f)\le F(N)<8/(r-4)\le8/17.
\]
At \(A=1/2\), if \(b_1=1\), (4) gives \(Ay_1\ge1-1/\sqrt2>A^2\),
contradicting \(x\cdot v<A\) since \(v_T=u_1\).
If \(b_2=1\) then \(Ay_2\ge1-1/2=A\), also impossible.

At \(A=1/\sqrt2\) use \(j=3\) if \(v_T=u_1\) and \(j=5\) if
\(v_T=u_2\). These nodes are uncut. The adjacent estimates are
\[
 y_j\ge\sqrt{2/3}\ \text{or}\ \sqrt{4/5},\quad
 y_{19}\ge1-1/\sqrt{19},\qquad y_f>1-8\sqrt2/17.
\]
In either case
\((y_j+y_{19})^2/(2+2\sqrt{j/19})+y_f^2>1\), impossible.

For \(A>1/\sqrt2\), take \(j\in\{1,2\}\) with \(b_j=1/\sqrt2\).
It is uncut. Put \(t=1/A\). Then \(y_j+y_{19}\ge1+0.54t\) and
\(y_f>1-0.471t>0\). As \(\sqrt{2/19}<1/3\),
\[
 \|x\|^2\ge (y_j+y_{19})^2/\|u_j+u_{19}\|^2+y_f^2
 >\tfrac38(1+0.54t)^2+(1-0.471t)^2>1 .
\]
Subtracting one gives a quadratic of negative discriminant with
positive leading coefficient. This exhausts the spectrum of \(\gamma\).

## Reproduction

Each entry below is a separate exact arithmetic check under the
shared watchdog. The geometric arguments require written review.

| Check | Source | Execution |
|---|---|---|
| Two-sample cusp LP, connected constants, rank prices, one-edge obstruction | [Checker](../../scripts/check_nearest_wall.py) | [Receipt](../../results/extremal_nearest_wall_20261221.json) |
| Two-face obstruction and triple LP | [Checker](../../scripts/check_nearest_mixed.py) | [Receipt](../../results/extremal_nearest_mixed_20261221.json) |
| Large-component projection and isolated-wall cusp | [Checker](../../scripts/check_nearest_projection.py) | [Receipt](../../results/extremal_nearest_projection_20261221.json) |

Run each with the corresponding script path under
`python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py --parent-lock --`.
The checkers test arithmetic implications of the written deductions. None of these checks calls
a numerical solver or the authors' verifier. The accepted bounds remain
unchanged.
