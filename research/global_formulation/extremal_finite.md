# Energy inequalities at one finite maximum

This research note gives a component LP for the finite branch of the
[extremal vertex argument](extremal_vertex_transfer.md). It derives two
uniform rows for a marked finite maximum of rank \(n\),
\[
 c\le 11,\qquad k\le 10\quad(n\ge12),
\]
where \(c\) counts all connected components of its diagram and \(k\)
counts the singleton components. The first inequality holds in every
rank. Neither row can be imposed on the whole finite vertex population
by this argument. The derivation is pending independent source review.

The geometric inputs are the finite vertex and cusp descriptions and
the Coxeter wall spectrum used in Guo, Kolpakov and Zheng, Part III
of the supplied manuscript. The relevant source labels are
`three:sub:height`, `three:sec:finite` and `three:lem:exception`.
We give the comparison and exceptional component arguments below because
the count bound needs them for arbitrary ranks. The additional step is
to compare two or three short directions simultaneously across
components. The final improvement from twelve to eleven components
uses the affine mark table as well.

## The marked vertex and the energy LP

Take a finite-volume hyperbolic Coxeter polytope and any unit future
interior point \(z\) in the hyperboloid model. The wall normals are
outward and unit. For distinct walls their negative inner product is
zero, a cosine \(\cos(\pi/m)\) for integral \(m\ge3\), or at least one.
In particular a positive contact is at least \(1/2\).

At each cusp \(u\), form the null sum of the wall normals of each
affine factor using its positive kernel vector with smallest entry one.
All these sums lie on the same future ray. Take the smallest multiple
\(\nu_u\) among them. If a wall \(a\) misses \(u\), then
\(-\langle\nu_u,a\rangle\ge1/2\). Indeed, the expansion consists of
nonnegative contacts times coefficients at least one and at least one
contact is positive. Expanding a second cusp's sum in the same way
gives \(-\langle\nu_u,\nu_{u'}\rangle\ge1/2\) for distinct cusps.

Mark one vertex maximizing \(-\langle z,p\rangle/2\) at finite
vertices and \(-\langle z,\nu_u\rangle\) at cusps, breaking ties
arbitrarily. The companion note treats the ideal alternative. Assume
the mark \(p\) is finite. Write
\[
 E=-\langle z,p\rangle,\qquad z=E(p-x),\qquad
 x\in p^\perp,\qquad \sum_T \|x_T\|^2=1-E^{-2}.
\]
Here \(x_T\) is the projection of this **same** vector \(x\) onto the
span of component \(T\) of the positive definite vertex diagram.
These mutually orthogonal spaces span \(p^\perp\). Components range
over the full finite Coxeter classification, with all ranks of the
classical series, all dihedral labels and all exceptional types.
Their ranks sum to \(n\).

Give the marked branch mass \(m>0\), energy variables
\(e_T=m\|x_T\|^2\) and slack \(s=m/E^2\). Thus
\[
 e_T\ge0,\qquad s>0,\qquad \sum_T e_T+s=m .
\]
For directions \(U_i\) supported on components \(I\), let
\(G_{ij}=U_i\cdot U_j\). Suppose \(x\cdot U_i\ge a_i\) throughout
the branch. For fixed multipliers \(\lambda_i\ge0\), expand the
squared distance from \(\sum_{T\in I}x_T\) to \(\sum_i\lambda_i U_i\).
It gives a linear inequality
\[
 \sum_{T\in I}e_T\ \ge\ m(2\lambda^\top a-\lambda^\top G\lambda).
\]
Lower enclosures of \(a\) and entrywise upper enclosures of \(G\)
give a valid constant on the right. Bounds supported on overlapping
sets can be combined with nonnegative weights if the weights covering
each component sum to at most one. A combined right side of **exactly**
\(m\) forces \(s=0\), excluding the branch. In a closed LP one may
prove \(s\le0\) with \(s\ge0\) and use positivity only in the actual
lift. No uniform numerical lower bound on \(s/m\) is needed.

## Directions and outside contacts

Denote the \(n\) incident normals by \(f_i\), the inverse of their
Gram matrix by \(C\), and the dual basis by \(\omega_i\). Set
\(d_i=\sqrt{C_{ii}}\), \(u_i=\omega_i/d_i\), \(y_i=x\cdot u_i\).
Both \(C\) and each Schur complement
\(C_{kl}-C_{ki}C_{il}/C_{ii}\) are entrywise nonnegative. Indeed the
latter matrix on the remaining nodes is the inverse of the Gram
matrix with node \(i\) deleted. Each such Gram matrix equals \(I-B\)
with \(B\) nonnegative symmetric of spectral radius below one, so its
inverse is the sum of powers of \(B\). Consequently for two nonnegative
linear combinations \(v,w\) of dual vectors on a component \(T\),
\[
 v\cdot w\ge(v\cdot u_i)(w\cdot u_i)\qquad(i\in T).
\]
The coefficients of \(x\) are \(x\cdot f_i>0\) by interiority.

Write a missing wall as \(a=Ap-v\), with \(A>0\),
\(v=\sum_i\beta_i\omega_i\), \(\beta_i=-\langle a,f_i\rangle\ge0\).
Then \(\|v\|^2=1+A^2\), \(x\cdot v<A\). Write \(b_i=v\cdot u_i\).
Distinct missing walls satisfy \(AA'\ge v\cdot v'\ge b_i b'_i\).
Along the edge ray \(p-tu_i\), \(0\le t\le1\), the wall pairs as
\(-A+tb_i\). If \(b_i>A\), no other missing wall can cut first by
the preceding inequality, and the incident walls all pair
nonpositively. Thus \(t=A/b_i\) gives the actual finite endpoint after
normalization. Comparing with \(p\) yields
\[
 y_i\ge J(t)=\frac{t}{1+\sqrt{1-t^2}}.
\]
For an ideal endpoint with minimal vector \(s_i(p-u_i)\) the same
comparison gives \(s_i(1-y_i)\le1/2\).

Call a missing wall pure on \(T\) if \(v\) is supported only on \(T\),
and mixed if \(v\) meets several components.
Call \(T\) exceptional if a pure wall on \(T\) has
\(A^2<1/2\), or an ideal direction \(i\in T\) has \(s_i^2<1/2\).
At most one component is exceptional. Two witnesses on distinct
components would have contact \(-\langle v,w\rangle\) equal to the product
of their time coefficients, strictly between zero and \(1/2\), which
violates the wall or cusp gap.

For a wall cutting direction \(i\in T\) at a finite endpoint let
\(q_S=\|v_S\|^2\) and \(q=\sum_{S\ne T}q_S\). Then
\[
 b_i^2\le 1+A^2-q,\quad q<1,\quad q_S\le A^2\quad(S\ne T).
\]
For the last assertion, the finite endpoint retains each outside
component \(S\). The new wall attaches there at most once because
the new elliptic diagram is a forest. If it attaches at \(j\), then
\(q_S=\beta_j^2 C_{jj}=b_j^2\). If also \(b_j>A\), then both
\(x_T\cdot v_T\ge b_iJ(A/b_i)>A/2\) and
\(x_S\cdot v_S\ge b_jJ(A/b_j)>A/2\), contrary to \(x\cdot v<A\).
Every positive \(q_S\) is at least \(1/4\). It is at least \(1/3\)
unless \(S\) is a singleton with half contact. Indeed a nonsingleton
has \(C_{jj}\ge4/3\) by restricting the inverse series to \(j\) and
one neighbor, and the next contact after \(1/2\) is \(1/\sqrt2\).

Put \(\alpha=1-1/\sqrt2\). On a nonexceptional component, an ideal
direction has \(y_i\ge\alpha\). A pure finite cut has
\(t^2\ge A^2/(1+A^2)\ge1/3\). A mixed finite cut has
\(A^2\ge1/4\), \(b_i^2\le A^2+3/4\le4A^2\). In particular every
nonexceptional component contributes at least
\(J(1/2)^2=7-4\sqrt3>1/14\) to \(\|x\|^2\).

## Simultaneous direction bounds

Write \(\gamma=J(1/\sqrt3)=\sqrt3-\sqrt2>\alpha\).
Consider a direction \(i\) in a nonexceptional component \(T\)
with finite endpoint and \(y_i<\gamma\). Its cut must be mixed
with \(1/4\le t_i^2<1/3\). Put \(M=\max_{S\ne T}q_S\).
The outside bounds give
\[
 \frac13>t_i^2\ge\frac{A^2}{1-q+A^2}\ge\frac{M}{1-q+M},
 \qquad 2M+q<1 .
\]
Two positive outside contributions would give \(2M+q\ge1\).
Thus the only outside contact is \(1/2\) on a singleton \(j\).
Since \(q=1/4\), the cutting wall has the form
\[
 a_i=A_i p-f_j/2-v_i,\qquad 1/4\le A_i^2<3/8,\qquad
 \|v_i\|^2=3/4+A_i^2\ge1,\qquad t_i=A_i/(v_i\cdot u_i) .
\]
Here \(v_i\) denotes the projection onto \(T\) alone.

If there is an exceptional component \(U\), the outside singleton
of **every** such short finite direction must be \(U\) itself.
Otherwise its cutting wall is spatially orthogonal to the witness
on \(U\), giving a positive contact strictly less than
\(\sqrt{3/8}/\sqrt2<1/2\). In particular an exceptional component
of rank at least two rules out these short directions entirely.

Take a set \(I\) of \(r=2\) or \(3\) such directions, one per
distinct nonexceptional component. Their cutting walls are distinct,
since the component supporting the projection of norm at least one
is unique. The outside singleton of any one wall cannot be the
component of another direction. Indeed if \(j\) is the singleton
for \(i\) and \(i'=j\) is another chosen direction, then
\(v_{i'}=\|v_{i'}\|f_j\). The two spatial parts have inner product
at least \(1/2\), exceeding \(A_i A_{i'}<3/8\).

Replace each \(f_i\) for \(i\in I\) by \(a_i\) and put
\[
 W=p-\sum_{i\in I}t_i u_i,\qquad D=\sum_{i\in I}t_i^2\in[r/4,r/3).
\]
The retained and inserted walls pair to zero with \(W\). They are
independent since the inserted walls pair diagonally and nontrivially
with the \(u_i\) for \(i\in I\). The removed normals pair strictly
negatively with \(W\).
For **every other** missing wall \(a=Ap-v\), the wall comparison and
the Schur inequality give, for each \(i\in I\) with outside singleton \(j\),
\[
 AA_i\ge v\cdot(v_i+f_j/2)\ge
 (v\cdot u_i)(v_i\cdot u_i)=(v\cdot u_i)A_i/t_i.
\]
Thus \(v\cdot u_i\le At_i\) and
\(\langle W,a\rangle\le-A(1-D)<0\). This verifies all original walls,
so \(W/\sqrt{1-D}\) is an actual finite vertex. Comparing it with
the original maximum gives
\[
 \sum_{i\in I} t_i y_i\ge1-\sqrt{1-D}
 =\sqrt D\, J(\sqrt D)
 \ge\frac{J(\sqrt r/2)}{\sqrt r}\sum_{i\in I} t_i .
\]
The last step uses \(\sum_i t_i\le\sqrt{rD}\) and monotonicity of
\(J\). For two directions the coefficient is \(\alpha\). For three
it is \(1/3>\gamma\).

It follows that at most one nonexceptional component has **any**
direction with \(y_i<\alpha\), since ideal endpoints already give
\(y_i\ge\alpha\). At most two nonexceptional components have a
**finite** direction with \(y_i<\gamma\). These conclusions hold
independently of the number of components. All the direction floors
on the remaining components hold simultaneously for the original \(x\).

## A uniform count bound

Each nonexceptional component with all \(y_i\ge\alpha\) contributes
at least \(\alpha^2=3/2-\sqrt2>17/200\). If there were at least
twelve nonexceptional components, we would have
\[
 1>\|x\|^2\ge 11\alpha^2+J(1/2)^2
   >11\cdot17/200+1/14=1409/1400>1 .
\]
Hence \(c\le12\). If \(n\ge13\), at least one component has rank
greater than one and \(k\le11\).

## The stronger ideal floor in the presence of an exception

Suppose an exceptional component \(U\) exists. At an ideal endpoint
in any other component, pairing \(s_i(p-u_i)\) with the exceptional
witness on \(U\) gives contact \(s_i h\), where
\(0<h<1/\sqrt2\) is its time coefficient. This is positive, so
the wall or cusp gap gives \(s_i>1/\sqrt2\). We show that the
next possible scale is at least \(\sqrt{3/5}\).

In the affine factor giving this minimal vector, let \(\mu_a\)
be the normalized marks. Pair the null sum with the omitted normal
\(f_i\). Since \(u_i\cdot f_i=1/d_i\), this gives
\[
 s_i/d_i=\sum_a\mu_a\beta(a,f_i).
\]
The sum includes all walls of the factor, including retained walls.
Two or more positive terms give \(s_i\ge1\). With a single positive
term, write \(s_i=d_i\mu\beta\) using its mark and contact.

Two gaps in these factors suffice.

* The normalized marks are \(1,\sqrt2\) or at least \(\sqrt3\).
  This follows from the affine diagrams with unit wall normals.
  In types \(\widetilde A,\widetilde D,\widetilde E\) the usual
  positive integral marks have minimum one, including the parallel
  pair. The fork in \(\widetilde B\) has leaves marked one, a stem
  marked two and a terminal mark \(\sqrt2\) at the double bond.
  Type \(\widetilde C\) has end marks one and interior marks
  \(\sqrt2\). Along \(\widetilde F_4\) and \(\widetilde G_2\) the
  lists are \((1,2,3,2\sqrt2,\sqrt2)\) and \((1,2,\sqrt3)\),
  respectively. These solve the unit Gram kernel equations and
  exhaust the connected affine diagrams.
* Every elliptic inverse diagonal \(D=d_i^2\) is one or at least
  \(4/3\), and if \(D>2\) then \(D\ge12/5\). For the second gap,
  remove \(i\) from its tree. At each former neighbor \(j\), write
  \(D'_j\) for the inverse diagonal in the remaining component and
  \(b_j\) for the bond cosine. The Schur formula gives
  \(D=(1-P)^{-1}\) with \(P=\sum_j b_j^2 D'_j\).
  Suppose \(P>1/2\). For three or more neighbors \(P\ge3/4\).
  For two, either one bond is at least \(1/\sqrt2\), or both are
  half contacts and at least one diagonal is \(\ge4/3\).
  Thus \(P\ge7/12\). For a single bond of label at least five,
  \(P\ge\cos^2(\pi/5)>7/12\). For a label four, \(D'_j>1\) gives
  \(P\ge2/3\). For a half contact, \(D'_j>2\) gives
  \(P\ge(12/5)/4\) by induction on the rank, starting at a singleton.
  In every case \(P\ge7/12\), as required.

In the one-term case, if \(\beta\ge\cos(\pi/5)\), then
\(s_i\ge\cos(\pi/5)>\sqrt{3/5}\). For \(\beta=1/\sqrt2\), one of
\(d_i,\mu\) exceeds one, giving \(s_i\ge\sqrt{2/3}\).
For \(\beta=1/2\), we have \(d_i\mu>\sqrt2\). If \(\mu=1\) then
\(d_i^2\ge12/5\). If \(\mu=\sqrt2\) then \(d_i^2\ge4/3\).
The remaining marks are at least \(\sqrt3\). Thus \(s_i\ge\sqrt{3/5}\)
throughout, so \(y_i\ge1-1/(2s_i)>1/3>\gamma\).

If \(c=12\), the preceding count bound forces exactly one exceptional
component. Among the eleven other components at most two can now
have **any** direction below \(\gamma\). Since
\(\gamma^2=5-2\sqrt6>1/10\), this would imply
\[
 1>\|x\|^2\ge9\gamma^2+2J(1/2)^2
   >9/10+2/14>1.
\]
Therefore \(c\le11\), giving \(k\le10\) for \(n\ge12\).

## One shared allowance for short directions

Suppose \(U\) is specified exceptional. Write \(y_T=\min_{i\in T}y_i\)
for each other component. The previous arguments show that
\[
 \sum_{T\ne U}(\gamma^2-y_T^2)_+\le2(\gamma^2-\alpha^2).
\]
If two components have \(y_T<\gamma\), take one minimizing direction
in each. They are finite. The joint comparison gives
\(t_1y_1+t_2y_2\ge1-\sqrt{1-t_1^2-t_2^2}\).
Subtract the left side from the right. Each partial derivative
\(t_i/\sqrt{1-t_1^2-t_2^2}-y_i\) is positive throughout the rectangle
from \((1/2,1/2)\) to the given tangents. At the lower corner the
difference is still nonpositive. This gives \(y_1+y_2\ge2\alpha\),
hence \(y_1^2+y_2^2\ge2\alpha^2\). For just one such component
use \(y_T\ge J(1/2)=2\alpha-\gamma\) and
\(\gamma^2+J(1/2)^2\ge2\alpha^2\). Three are impossible.

In particular, in the case with two short directions the independent
floors \(J(1/2),\alpha\) cannot both be attained. If \(U\) is not a
singleton the left hand side vanishes.

## A rank dependent row for the classical series

Suppose every direction of \(T\) has \(y_i\ge\delta\ge0\).
For \(T=A_r,B_r,D_r\), put \(\Delta_i=\sqrt i-\sqrt{i-1}\) and
\(L_r=\sum_{i=1}^r\Delta_i^2\). A uniform component row is
\[
 e_T\ge m\delta^2 L_r.
\]
To see this in type \(B_r\), use the usual orthonormal coordinates
in which \(u_i=(\epsilon_1+\cdots+\epsilon_i)/\sqrt i\).
The decreasing vector \((\Delta_1,\ldots,\Delta_r)\) is
\(\sum_i\lambda_i u_i\) for
\(\lambda_i=\sqrt i(\Delta_i-\Delta_{i+1})\ge0\), taking
\(\Delta_{r+1}=0\) in this formula. Its squared norm and the sum of
the multipliers both equal \(L_r\). Apply the energy inequality
with weights \(\delta\lambda_i\). For \(A_r\), the normalized
inverse Gram entry at \(i\le j\) is
\[
 \sqrt{\frac{i(r+1-j)}{j(r+1-i)}}\le\sqrt{i/j},
\]
bounded above by the \(B_r\) entry, so the same weights suffice.

One can sharpen the \(A_r\) estimate. Write \(N=r+1\),
\(h_i=\sqrt{i(N-i)/N}\), \(0\le i\le N\), and
\(g_i=h_i-h_{i-1}\). In the sum-zero realization of \(A_r\), the
normalized directions are the centered prefix vectors divided by
\(h_i\). Thus the first \(i\) coordinates of \(x_T\) have sum at
least \(\delta h_i\). Concavity of \(h\) makes \(g\) decreasing.
Summation by parts gives
\[
 x_T\cdot g\ge\delta\sum_{i=1}^{N-1}(g_i-g_{i+1})h_i
 =\delta\|g\|^2 .
\]
Use \(\delta g\) in the square to get \(e_T\ge m\delta^2\|g\|^2\).
This is sharp for the direction constraints alone since
\(x_T=\delta g\) attains every prefix bound. For lower enclosures
it suffices to double the sum of the first \(\lfloor N/2\rfloor\)
squared increments by antisymmetry.

For \(D_r\) use the first \(r-2\) prefix directions and both fork
directions
\((\epsilon_1+\cdots+\epsilon_{r-1}\pm\epsilon_r)/\sqrt r\).
Averaging the latter gives a bound \(\delta\sqrt r\) for the
sum of the first \(r-1\) coordinates of \(x_T\). Apply the
\(B_{r-1}\) weights to the prefixes through length \(r-1\).
The stronger last bound adds \(2\delta^2\Delta_{r-1}\Delta_r\)
to the unscaled energy estimate \(\delta^2 L_{r-1}\), which
covers the missing term \(\delta^2\Delta_r^2\).

Here one may take \(\delta=J(1/2)\) on any nonexceptional component,
\(\alpha\) outside the one possible further loss, and \(\gamma\)
outside two possible further losses if an exceptional component
exists. Keep these classes attached to the same marked vertex.
The count bounds and the original squared-distance inequality
continue to apply to every other type.

## Use and limits

With \(M_f\) the total mass of finite marks and \(C_f,K_f\) the
summed component and singleton counts of those marks, the two rows
are \(C_f\le11 M_f\) and \(K_f\le10 M_f\) throughout the target range.
Each actual polytope contributes one mark, scaled in the same units
as its ordinary incidence counts. An ideal mark contributes zero to
these three coordinates. Counts for each marked type must come from
the corresponding population of the same polytope. These rows leave
all 26 incidence potentials free.

The count bound alone leaves every connected type at ranks 22–25
and many disconnected types. Completing an exclusion would require
the shared-wall and cusp comparisons, a coverage proof for the
geometric alternatives, and exact verification of all resulting
inequalities. This note supplies no registration, solver outcome or
change to the accepted bounds.
