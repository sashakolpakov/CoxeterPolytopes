# One LP for the finite and ideal comparisons

This is a conditional argument for the finite-volume bound 21. It uses
the local geometric reductions of Guo, Kolpakov and Zheng, Part III,
in the [supplied edition](extremal_vertex_transfer.md). The geometric
reduction is substantial. The LP below provides a common last step and
new rational multipliers for the comparisons specified below. The
remaining reductions are explicit hypotheses. No global bound has
been updated.

## Why choose a vertex first?

At a vertex of a polytope all incident edges are tested from the same
point. For instance two cutting walls can force a third vertex on a
two-face. Its comparison involves *both* original directions. Counting
the directions independently loses that constraint. The
[rank experiment](rank_flow_results.md) shows that the aggregate
Section 3 incidence block can be filled independently of every
choice of the marked vertex in that projection.

Instead fix an interior unit time vector \(z\). At a finite vertex
use its unit vector \(p\) and height \(-z\cdot p/2\). At a cusp use
the least affine null sum \(\nu\) with each factor's smallest mark
normalized to one, and height \(-z\cdot\nu\). Mark one maximum.
Changing coordinates preserves the mark and the same \(z\). Each
application of dimension descent starts this construction afresh
on the smaller polytope. The separate \(38/25\) comparison is unused.

### Finite maximum

Write \(z=E(p-x)\), with \(E=-z\cdot p\). In \(p^\perp\) we have
\(d=E^{-2}>0,\ \|x\|^2+d=1\). A finite comparison point on the
ray \(p-u\) gives, after normalizing it,
\[
             u\cdot x\ge 1-\sqrt{1-\|u\|^2}.
\]
A cusp represented by \(s(p-u)\), \(\|u\|=1\), gives
\(u\cdot x\ge 1-1/(2s)\). The same rule applies after expressing
comparisons in another cusp frame back in the original coordinates.
The positions must be justified against every wall. These equations
do not license inserting arbitrary points of the unit ball.

A local alternative, here called a chart, is a system of simultaneous
comparisons. Keep a projection of the same \(x\), also denoted by \(x\),
if some components have already been charged. Let \(B\) be one minus
the guaranteed cost of the omitted components. The data of a chart are
\[
      u_i\cdot x\ge b_i,\qquad d+\|x\|^2\le B,\qquad
      G_{ij}=u_i\cdot u_j .                                      \tag{F}
\]
For example the displacements at an ideal neighbor of an isolated wall
are affine functions of the prefix sums \(X_j=\sqrt2\sum_{i\le j}x_i\)
and the isolated coordinate \(v\). Their Gram matrix before the affine
change is \(2\min(i,j)\) on the prefixes, with a separate unit entry
for \(v\). If the rows are \(AX\ge b\), their Gram matrix is \(ACA^t\)
for this prefix matrix \(C\). This allows the same test for all changes
of frame without fitting a new interior vector to each row.

### Ideal maximum

Send the normalized maximum to infinity. The horizontal link is a
product of Euclidean simplices. At a product position \(U_i\), a
bound on the cutting height gives a cap
\(w+\|q-U_i\|^2\le C_i\). The constant \(w\) includes the squared
vertical height of \(z\) and the same fixed outside contribution.
Choose the prescribed lower bound \(V_0<w\). Translate to one common
origin, and contract each moving factor from its actual height to
the lower height of its interval. This can only decrease squared
distances. Call the resulting centers \(u_i\) and the transformed
projection of \(q\) the vector \(x\). With \(d=w-V_0>0\) we obtain
\[
 d+\|x\|^2\le 2u_i\cdot x-2b_i,\qquad
 2b_i=\|u_i\|^2+V_0-C_i,\qquad G_{ij}=u_i\cdot u_j .             \tag{I}
\]
Here \(B=0\). Polarization determines \(G\) from the contracted
squared distances. If only an average cap is valid, take that average
of both sides of (I) as **one row**. In particular the constant
contains the average of squared norms.

## Coverage used in this calculation

The [descent proof](rank_flow.md#removing-the-infinite-tail) reduces any
counterexample in \(n\ge22\) to one in dimensions 22 through 25.
Descent uses only the indicated Coxeter faces. This step never assumes
a terminal exclusion. The verified rank arithmetic includes a uniform
tail comparison and the mixed rank-21 alternatives.

For the four terminal dimensions the **conditional input** is that
a hypothetical maximum reaches at least one of the following systems.
Use the original height and the full classification throughout.
The original [source replay](extremal_lp.md#what-the-replay-establishes)
supplies the finite-data checks of the intermediate eliminations.
No unlisted branch is discarded on account of its absence from one
of the files.

* [Connected finite](section_connected.md). On \(A_n\) use the
  polygon lemma and the common-wall classification, then the first
  layer containing a present discount wall. A final layer retains
  all unassigned walls. On \(B_n,D_n\) use the authors' intermediate
  reductions through the last two \(D_{25}\) alternatives and their
  wall forcing. The exact 25 terminal comparisons are rebuilt here.
* [Disconnected finite](section_finite.md). Use the component
  classification, prices and all prior eliminations up to the
  two, four, two and two rows of the last column of the disconnected
  table. These include the interval coverage for the unbounded
  dihedral family. Also use the finite and first ideal eliminations
  at the isolated edge in dimension 22. The local comparisons cover
  the remaining alternatives, including the absence and presence
  of the forced \(D_9\) contact in dimension 23 and both auxiliary
  frames in dimension 25. Simultaneous components are charged only
  once, in the order of the original blocks.
* [Ideal](section_ideal.md). Use the source's variance filter,
  contact and height partitions, nonweighted tests, derivative and
  polynomial exclusions, geometric changes of cusp and the routing
  of every deferred case. Keep the weighted comparisons as obligations.
  This includes the one-factor threshold implications used en route.
  If a threshold \(w\le V_0\) fails, the corresponding test has
  \(w-V_0>0\). If it holds, continue to the next implication.
  At the final variance tests the strictly positive vertical height
  gives the gap. A shared auxiliary test is included in every dimension
  in which it can be needed. The common incidence counts still refer
  to the original terminal polytope.

Equivalently follow the reduction until the first required comparison
whose conclusion fails. All its hypotheses then hold. If every
auxiliary conclusion holds, follow the resulting terminal comparison.
For a disjunction take one applicable alternative, with ties broken
once. The comparison vectors within it refer to one configuration.
The geometry justifying these implications and the exhaustiveness of
the reductions are external to the LP. The intermediate computations
use the [pinned version](extremal_lp.md#how-to-reproduce-the-arithmetic)
and its recorded 60-job replay. Hash binding and matching a named
transition give provenance only. The LP cannot test the completeness
of a geometric classification.

## Remove the coordinates

For any chart choose fixed nonnegative multipliers \(\lambda_i\).
In (I) require \(\sum\lambda_i=1\). Define
\[
 v=\sum_i\lambda_i u_i,\qquad
 a=\lambda^\top b,\qquad q=\lambda^\top G\lambda,\qquad
 y=v\cdot x,\quad t=\|x\|^2 .
\]
The sole supporting inequality is the expanded square
\[
                    t-2y+q=\|x-v\|^2\ge0 .
\]
For (F) the other two rows are \(y\ge a,\ d+t\le B\).
For (I) the other row is \(d+t\le 2y-2a\). Thus the same linear
combination gives \(d\le B-2a+q\) in either case. The correct
quantity to make small is \(q-2a\). The full Gram matrix enters
before the projection to these two numbers.

[The square generator](section_squares.py) builds multipliers by
projecting on a set of active directions, adjoining a violated row
and removing a direction if its coefficient reaches zero. The ideal
calculation borders the linear system by the unit-sum equation.
Floating arithmetic can suggest a vector. The retained vector is
rational and its full linear term and squared norm are recomputed
over the rationals. Optimality of this auxiliary construction is
unnecessary. All original comparisons and the zero coefficients are
recoverable. The [separate arithmetic audit](../../scripts/audit_section_squares.py)
expands diagonal and off-diagonal terms independently. As a cross-check
of the ideal coefficient reconstruction it also substitutes the prior
weights after generating the new ones.

## The reduced LP and its solution

Keep the three sectors \(k\) (connected finite, disconnected finite,
ideal), each with mass \(r_k\). For each chart \(j\) in that sector
use mass \(m_j\ge0\), with \(\sum_{j\in k}m_j=r_k,\ \sum_k r_k=1\).
The two new moments \(Y_k,T_k\) sum \(y,t\) in the sector.
Write \(A_k=\sum_{j\in k}a_jm_j,\ Q_k=\sum_{j\in k}q_jm_j\).
Use just these inequalities beyond mass conservation and nonnegativity.
\[
\begin{aligned}
 T_k-2Y_k+Q_k&\ge0 &&\text{in each sector},\\
 Y_k-A_k&\ge0 &&\text{in the two finite sectors},\\
 s+\sum_k T_k&\le\sum_{j\ {\rm finite}} B_jm_j+2Y_{\rm ideal}-2A_{\rm ideal}.
\end{aligned}
\]
Maximize the signed slack \(s\). For the actual lift put unit mass on
one applicable chart. Take \(s\) to be the smaller of its positive
gap \(d\) and the old true gap in [the rank LP](rank_flow.md).
In the implementation \(s\) is the old joint budget variable.
All other old comparisons may use the same smaller gap. Keep the full
original rank flow, the face counts, common incidence marginals and
all 26 unrestricted feature potentials. Mixtures integrate these
values, including zero moments in unused sectors. There is no
uniform positive gap assumption. For a finite mark using only some
components, \(T_k\) is the tested energy on that support.

Put \(h_j=B_j-2a_j+q_j\), \(h=\max_j h_j\). Multiply the square
rows by one, the two finite projection rows by two, and the final cap
by one. Add the mass rows with coefficients \(h-h_j\) and the total
conservation equality \(1-\sum m_j=0\) with coefficient \(h\).
The result is \(h-s\ge0\). In the original LP total conservation is
the sum of the three chart balances and the source flow equation.
No incidence multipliers are needed. For a sector-specific run subtract
100 times the other two sector masses from the objective and use the
corresponding reduced costs. Each maximizing sector is checked.

For the matching formal primal take one maximizing chart and put
\(Y=a_j,\ T=2a_j-q_j,\ s=h_j\) in the active sector, using a feasible
path with the same sector in the old LP. All new inequalities are
tight there. This proves exactness of the reduction for the projected
objective. A formal point need not solve the unprojected geometry.
Each raw LP row and the full dual identity are checked in
[the driver](../../scripts/run_section_lp.py).

If \(h\le0\) in each of the four terminal dimensions, positive geometric
slack is impossible. The descending alternative then rules out every
larger dimension, giving \(n\le21\) under the specified inputs. This
upper-bound argument does not construct the dimension-21 example.
See the [computational record](section_results.md) for the outcomes
and the dependency boundary.
