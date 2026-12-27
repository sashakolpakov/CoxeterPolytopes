# Can the finite-volume LP reach 21?

Research note, 21 December 2026. The accepted bounds remain 57/17/15.
This is a comparison of proof methods and a check of specific arithmetic
implications. No solver input has been changed or registered.

The [follow-up calculation](extremal_lp.md) gives a common LP
inequality for both kinds of vertex and reports the separate replay
of the Part III inputs. The scope below is the initial comparison.

The source is Guo, Kolpakov and Zheng, *Dimension bounds for finite-volume
hyperbolic Coxeter polytopes*, December 2026, §3 and Part III, in the supplied
`main_2.tex` (SHA-256
`c44ca732f172292f23185d70df26cb50c4e7ebaf990b49c63efef73d59b25acc`).
The numbered Section 3 compares edges and three-faces. Its displayed
Prokhorov comparison already has a negative lower estimate at 22,
\(1/4-12/18-15/76<0\), even before comparing with a positive upper
estimate. The route to 21 is in Part III. It uses the same kind of energy
budget as the compact part of [our LP article](../../arxiv/linear_programming_dimension_bounds/main.tex).

## An exact obstruction to changing the corner weights alone

Consider extending the **formal** corner problem of our LP article, §3
(labels `fv:incidence-primal`, `fv:features`, `fv:377`), to each
\(22\le n\le57\). Keep the ordinary tables and the two local conditions
\(a_0\ge0,\ 3a_0+2a_1\ge2\), with all 26 coefficients free.
The following calculation concerns this extension only. The published
sufficiency theorem for \(n\ge58\) is not assumed at smaller ranks.

For example, an abstract triangle of angles \(\pi/2,\pi/4,\pi/5\)
orthogonal to a common support of \(n-2\) mutually orthogonal walls has
marked components \(A_1+A_1,B_2,I_2(5)\) at its corners. Its vector is
\(3u_0+2u_1\). A right corner with all components isolated gives \(u_0\).
These are local columns. No completion to a polytope is being asserted.

Set \(k=\lfloor(n-18)/17\rfloor\) and take the formal forest
\(kD_{17}+D_{n-17k}\). Its vector is \(C u_0+S u_1\), where
\(C=\binom n2\). The contextual indicators vanish, including the
\(D_{28}\) indicator which needs two rank-15 components. No ordinary
cross term occurs. From the [ordinary tables](../../manuscripts/finite_volume57_consolidated.tex)
under “Finite same-component entries”,
\[
 S=k\frac{227}{2}+B(D_{n-17k}),\qquad
 B(D_r)=8r-32-[r\ge20]-\sum_{j=20}^{22}(r-j)_+\quad(r\ge18).
\]
For all 36 dimensions \(C-3S/2\ge0\) and \(S>\beta_n\). Consequently
\[
 Ca_0+Sa_1-S
 =(C-3S/2)a_0+\tfrac S2(3a_0+2a_1-2)\ \ge0 .
\]
Equivalently, use one such vertex, \(S/2\) triangles and \(C-3S/2\)
residual corners. Divide by \(S-\beta_n\) to get **unit excess and exact
feature balance** in the three-column relaxation.

| \(n\) | \(S\) | \(\beta_n\) | Excess before division |
|---|---:|---:|---:|
|22|140|44|96|
|23|145|99/2|191/2|
|24|150|54|96|
|25|155|60|95|
|57|372|364|8|

At 22 this gives 70 triangles and 21 residual corners per formal vertex.
The triangle corners need not belong to the proposed vertex diagram.
This is exactly the information lost by summing features. No feasibility
statement follows for the stronger global incidence LP. In particular this
example gives no obstruction to constraints matching shared support diagrams.

## Even the aggregate edge comparison can share these counts

Use the final inequalities `ext:eq:coupled` of Part I, which build on the
numbered Section 3. In the projected problem retain the simple-vertex
incidences through dimension three. Take bad fraction \(b=0\).
The following second balance gives a common rational solution in **every**
dimension 22–57. All counts are normalized per formal finite vertex.

Use \(t=(\beta_n+1)/2\) of the same triangle and no quadrilaterals.
Put \(z_1=S-2t\) corners of vector \(u_0+u_1\) and
\(z_0=C-3t-z_1\) of vector \(u_0\) on pentagons. For the former take
a marked \(A_2\) with isolated support, for the latter two isolated
marks. These counts are nonnegative since \(C\ge3S/2\) and \(S-\beta_n\ge1\)
in the checked range. They balance
all features. The two-face count and excess are
\[
 f_2=t+(z_0+z_1)/5=(C+\beta_n+1)/5,\qquad
 5f_2-C-\beta_n=1 .
\]
Write \(f_{ij}\) for the number of incident \(i,j\)-face pairs. Set
\[
 f_1=n/2,\quad f_{13}=f_1\binom{n-1}{2},\quad f_{23}=(n-2)f_2,
 \qquad f_3=(3f_{23}-f_{13})/6 .
\]
Then \(2f_{13}=3\binom n3\), and \(A=f_{23}/f_3,\ B=f_{13}/f_3\)
satisfy \(B=3A-6\), the Euler equality for simple three-faces.
Also \(A=6/(3-C/(2f_2))\). Replacing \(f_2\) by
\((C+\beta_n)/5\) gives the paper's \(u_{n,3}\) by either parity
formula. Our larger \(f_2\) gives \(A<u_{n,3}\), and \(C>4\beta_n+4\)
gives \(A>6\). In particular the corrected upper bound
\(A\le u_{n,3}+\varepsilon_n B\) holds. Finally
\[
 \lambda_n=\frac{2}{n-2}\left(\frac{73}{12}-\frac{23}{4(n-1)}\right)
 >1/5,\qquad 7-A<1<\lambda_n B.
\]
Thus the **aggregate** average weight \(a_w=1\) works. The common scale
can be enlarged to meet any fixed lower bound on positive excess.
There is no assignment here of individual edge weights, cusp populations,
or compatible three-face types. A stronger model can use such data.

## How to reduce the target to four dimensions

Take a hypothetical polytope in any dimension at least 22. In dimensions
at least 26 descend whenever possible using a finite \(I_2(m)\), \(m\ge4\),
or, in the absence of such edges, an induced \(D_4\). Part III
(`three:sub:coxeter-faces`) verifies the projected angles and finite volume.
Parallel pairs do not qualify. The resulting dimension is still at least
22. This needs no inheritance claim for arbitrary faces. It suffices to
rule out stopping above 25, so the rank-21 compatibility split in the
source's stronger descent theorem can be avoided.

At each stage choose one interior point \(z\). For each cusp \(u\) normalize
each affine kernel to minimum mark one and take the shortest positive
multiple \(\nu_u\) among the resulting null sums on that ray. Mark a single
vertex maximizing
\[
 H_z(p)=-\langle z,p\rangle/2\quad\text{(finite)},\qquad
 H_z(u)=-\langle z,\nu_u\rangle\quad\text{(ideal)}.
\]
Ties may be broken arbitrarily. In the absence of both descent diagrams,
Part III, `three:prop:cycle`, gives only affine A factors at an ideal
maximum. The cap \(\mathbb E d(X)\le3\) contradicts the variance bound
\(\mathbb E d(X)>(n-1)/6\).

At a finite maximum the components in this case are chains. Write
\(z=E(p-x)\) with \(E=-\langle z,p\rangle\), and
\(e_T=\|x_T\|^2\) for the projection onto component \(T\).
The following smaller certificate uses the adjacent-pair alternatives
`three:eq:four` and the short-chain and exceptional-direction arguments
of `three:sec:chains` as geometric premises. It needs only one pair
per end up to rank 21 and two thereafter.

Let \(N=r+1,\ V_i=(u_i+u_{i+1})/2\), where \(u_i\) is the normalized
dual of the \(i\)-th chain normal, and let \(V'_i\) be its reflection
in the chain numbering. Put \(S_{ij}=V_i\cdot(V_j+V'_j)\). If \(L_i\)
bounds both corresponding projections of \(x\) from below, expanding
the squared distance to \(\sum_i w_i(V_i+V'_i)\) gives
\[
 e_T\ge 4w^\top L-2w^\top S w,\qquad w\ge0 .
\]
In a one-pair row take the lower enclosure of \(L_i\) divided by the
upper enclosure of \(S_{ii}\). In the last row take \(w=(42,26)/100\).
The table rounds down further.

| Ranks | Pair indices from each end | Energy at least |
|---|---|---:|
|4|1|0.195|
|5–6|1|0.2401|
|7–11|3|0.45|
|12–17|3|0.70|
|18–21|3|0.841|
|22 and up|3, 8|1.001|

For completeness, the monotonicity in the proof of `three:lem:long`
applies from the first rank of **each** row. At fixed \(i\), both
\(D_i=2i(N-i)/N\) and \(K=K_{i,i+1}\) increase. The polygon bound
\(P(K)\) increases by the derivative there. For the two finite endpoints
the squared argument of \(J\) is
\(1-2l(l+1)/((2l-1)^2 D_i)\) with \(l=N-i\).
For the other endpoint replace \(l\) by \(i+1\) and \(D_i\) by \(D_{i+1}\).
Both arguments increase. The mixed bounds increase too, since the
reversed index can only switch from \(J(K)\) up to \(K\). All used
nodes lie in the first half, possibly including the midpoint. For
\(a\le b\) there,
\[
 K_{ab}+K_{a,N-b}
 =\sqrt{a/b}\,(1-a/N)^{-1/2}(1-b/N)^{-1/2}
\]
decreases with \(N\). Hence every \(S_{ij}\) decreases, and the same
multipliers work throughout the row.

For \(r=1,2,3\), put \(q_r=1/5,1/4,1/3\), respectively.
The source gives each nonexceptional end projection at least
\(J(\sqrt{q_r})\), with \(J(t)=t/(1+\sqrt{1-t^2})\).
Two ends together give \(2rJ(\sqrt{q_r})^2/(r+1)>r/25\)
(the same formula works for one singleton). With an exceptional end
use the other end alone for \(r=2,3\), or zero for \(r=1\).
There is at most one such loss across the vertex.

Thus ranks at least 22 are impossible. If \(c_r\) counts the other
components and \(h\le1\) counts losses, the remaining linear combination is
\[
 1>\sum_T e_T\ \ge\ \frac{\sum_r r c_r-h}{25}
 \ \ge\ \frac{n-1}{25}\ \ge\ 1 .
\]
This verifies the summation for \(n\ge26\) conditional on those local
inequalities. Both descent diagrams must be allowed again at 22–25.

## LP certificates at the stopping dimension

The lift above sends every hypothetical counterexample to a terminal
polytope, preserving the comparison at **one marked vertex of that
polytope**. Ordinary incidence counts, if retained, must also be taken
on that same polytope. One may normalize by polytope mass one, select
one dimension and one maximum, and split its mass by valid geometric
alternatives. If alternatives overlap, choose the first applicable one.
In a sum of such lifts the child masses sum to the parent mass. Every
marked count is dominated by the corresponding total count in the same
units. When using the original LP normalization instead, the mark gets
the same positive scaling as the other counts. A closed relaxation with
zero marked mass would lose the argument.

Two kinds of linear certificates apply on a branch with mass \(m\).

* **Finite maximum.** For a set of components \(I\), write \(e_I\)
  for their summed energy times the mass. For directions \(U_j\) supported
  on \(I\), let \(G\) be their Gram matrix. From \(x\cdot U_j\ge b_j\)
  and any fixed nonnegative multiplier vector \(\lambda\), obtain
  \[
    e_I\ge m(2\lambda^\top b-\lambda^\top G\lambda).
  \]
  Use lower bounds on \(b\) and upper bounds on \(G\). Nonnegative
  combinations of rows with total coverage at most one per component
  cannot exceed the total energy. Every cut must use the original \(x\).
  For example, the source's first final dimension-23 branch
  (`three:sub:rank23`) gives disjoint bounds on \(A_{10},D_8,D_4,A_1\).
  In units of \(10^{-9}\) their numerators sum to
  \(442627420+300013269+171572874+85786437=10^9\).
  Conditional on those four bounds, the multiplier one on each row
  suffices. Keep the slack \(m-\sum_T e_T=m/E^2>0\) for a positive
  point mass. Rounding away equality would miss the contradiction.
* **Ideal maximum.** Use the normalization of `three:sub:height`.
  With \(H_T=h_T^2\ge1\) the squared scale of a cusp simplex,
  and \(V_T\) its unit variance, take moments \(m H_T\) and \(m z_0^2\)
  for the upper half-space height \(z_0\) of \(z\). Then
  \[
   \sum_T m H_T V_T + m z_0^2\le (4\sqrt2-2)m .
  \]
  More generally, take a fixed probability vector \(w_{ij}\) on
  positions in two factors, with marginals \(p,q\), and upper bounds
  \(C_{ij}\) for \(d_{ij}\) at those positions. With the other factors
  at their farthest selected positions and their variance sum bounded
  below by \(V_0\), the row from `three:eq:weighted` is
  \[
  m z_0^2+m V_0+(mH_1)\sum_{i<k}p_i p_k D_{ik}
     +(mH_2)\sum_{j<l}q_j q_l D'_{jl}
     \le m\sum_{ij} w_{ij} C_{ij}.
  \]
  The distances are squared unit distances. Fixing the weights makes
  this linear. One must justify the caps simultaneously, including
  possible tangencies and the identities of common hemispheres.

To see the size of the gap, write \(V=\sum V_T\), \(P=\sum P_T\)
for the variance and cover correction of `three:eq:seed`. The seed
requires \(V<3.657\) and \(V<3+0.657\max(0,1-P)\). Even the irreducible
\(\widetilde B_{21}\) has \(V=441/160<3\). The exact counts after
both tests are

| Dimension | 22 | 23 | 24 | 25 |
|---|---:|---:|---:|---:|
| Formal cusp products | 1,424 | 1,056 | 747 | 548 |

The checker multiplies the geometric series for each affine factor,
retaining only rank, \(V\) and \(\min(1,P)\) and their multiplicities.
Both tests are monotone under adding a factor. With \(P\) capped at one
the second test implies the first. The input coefficients are the
manuscript's measure table and the closed cover values in
[the pinned ideal seed check](https://github.com/GeoTopChristy/CoxeterDimBound/blob/e62f75c70099f1cfea315871f10e6ac839b3c90f/partIII/idealseed.py).
This recomputes the counts, assuming those coefficients.

The remaining work for a 21 certificate is the complete derivation of
the branch conditions and coverage, including the ideal height intervals,
connected common-wall tests, disconnected component interactions and
changes of cusp. Terminal exclusions alone cannot justify their parent
branches. The [detailed appendices](https://github.com/GeoTopChristy/CoxeterDimBound-Proofs/blob/be8d957500c78d456587a4977d7e92b84082a5f1/Detailed-appendices.pdf)
and [second implementation](https://github.com/GeoTopChristy/CoxeterDimBound/blob/e62f75c70099f1cfea315871f10e6ac839b3c90f/second/README.md)
are external to the ZIP. They have not been fully audited or replayed here.
Importing all their geometric exclusions would make the LP conclusion
conditional on that proof. No feasibility or infeasibility of a new
global solver model is claimed.

## Arithmetic replay

[Checker](../../scripts/check_extremal_vertex_transfer.py) ·
[Execution including shared face counts](../../results/extremal_vertex_transfer_coupled_20261221.json) ·
[Corrected corner-only comparison](../../results/extremal_vertex_transfer_v2_20261221.json).
The earlier `extremal_vertex_transfer_20261221.json` used the even
allowance at the preceding rank for odd dimensions and is superseded.
The corrected checker also computes the allowance directly from the
simplex link. It rounds radicals outward at denominator \(10^{10}\)
and checks the six starting ranks. The geometric premises, monotonicity
and the interpretation of feature columns are written arguments.

```sh
python3 -B scripts/run_bounded_scientific_5gb_20261122.py --parent-lock -- scripts/check_extremal_vertex_transfer.py
```
