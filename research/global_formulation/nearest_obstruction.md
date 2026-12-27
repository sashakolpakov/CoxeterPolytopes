# An obstruction after the mixed-direction cuts

The [nearest-wall reduction](nearest_wall.md), [component projection](nearest_projection.md)
and [simultaneous cuts](nearest_mixed.md) still allow the following
one-parameter family of local data. It isolates a missing condition in
the proposed LP. None of these examples has finite volume.

## A narrow direction beside a large component

Use \(B_{21}+A_1\). The first component has unit normals
\(f_i=(\epsilon_i-\epsilon_{i+1})/\sqrt2\) for \(i<21\) and
\(f_{21}=\epsilon_{21}\). Its normalized dual vectors are
\(u_i=(\epsilon_1+\cdots+\epsilon_i)/\sqrt i\), with
\(d_i=\sqrt{2i}\) for \(i<21\) and \(d_{21}=\sqrt{21}\).
Let \(f\) denote the additional orthogonal unit normal.
Take the 22 opposing walls
\[
 c=Ap-\sqrt{1+A^2}\,f,\qquad
 g_i=G p-D u_i,\qquad
 G\ge50,\quad A=1/(2G),\quad D=\sqrt{1+G^2}.
\]
Define
\[
 x=\frac A2 f+\frac{73}{100}
 \sum_{j=1}^{21}(\sqrt j-\sqrt{j-1})\,\epsilon_j .
\]
The squared norm is less than one and \(x\cdot u_i=73/100\) at
every node. The differences decrease strictly. Thus \(p-x\)
represents an interior point, since also \(x\cdot f<A/\sqrt{1+A^2}\)
and \(73/100<G/D\).

Write \(K_{ij}=u_i\cdot u_j\). For distinct indices,
\(K_{ij}\le\sqrt{20/21}<0.976\).
The negative Gram entries between distinct \(g_i,g_j\) are
\(G^2-D^2 K_{ij}>1\). Each \(g_i\) has contact \(D/d_i>1\)
with \(f_i\) and is orthogonal to all other incident normals.
The contact between \(c\) and each \(g_i\) is \(1/2\), and that
between \(c,f\) exceeds one. Hence all contacts are Coxeter contacts.
There is no connected affine subset. After excluding indefinite
pairs, at most one \(g_i\) is present and its only possible bond is
with \(c\). What remains is spherical.

## Every finite corner and each known cut

Write \(s=A/\sqrt{1+A^2}\), \(t=G/D\).
The finite vertices have Klein coordinates
\[
 w=b f\quad\text{or}\quad w=b f+t u_i,\qquad b\in\{0,s\}
\]
in the convention \(p-w\). Indeed at most one opposing wall from
the large component is possible and it can replace only its own node.
The displayed corners are timelike because \(s^2+t^2<1\).
Use \(F(p-w)=A(1-x\cdot w)\).

At the origin every positive slack is at least \(A\). At \(s f\)
the comparison with \(f\) follows from
\(\sqrt{1+A^2}\le1+A^2/2\). For the other corners,
\(F\le A(1-0.73t)<0.271 A\). Their positive slacks are \(s\) or
\(A\), \(t/d_i\) and \(G(1-K_{ij})\) for \(j\ne i\), all larger.
Thus this is the actual minimum on the finite corners of the
displayed arrangement. At \(p\), the nearest wall \(c\) has large
component cost \(Q=0\).

In (7) the cap \(G/(1+Dd_i)\) exceeds \(A\), as does
\(1/\|\omega_i+\omega_j\|\). The resulting lower price is zero.
For (8) no two distinct \(g_i,g_j\) have the required cross
orthogonality, and the corners involving \(c,g_i\) lie inside the
ball. Equation (9) has no known affine subdiagram to use.
Thus none of these rows excludes the family.

## Even the next edge comparisons have room

Consider an edge starting at \(w=b f+t u_i\) and dropping another
large-component node \(j\). Put
\[
 K=K_{ij},\quad S=\sqrt{1-K^2},\quad
 U=(u_j-Ku_i)/S,\quad R=\sqrt{1-b^2-t^2}.
\]
The ray reaches the sphere at \(w'=b f+t u_i+R U\). We check (1)
there as a one-edge test, without assuming this is a genuine cusp.
The two nonzero large-component coefficients in the normalized dual
basis are \(t-KR/S, R/S\), both positive. All unchanged incident walls
still pair to zero. The new positive slacks at \(f_i,f_j\) are
\[
 (t-KR/S)/d_i,\qquad R/(S d_j).
\]
Here \(S\ge1/\sqrt{21}\), \(R\le1/50\) and
\[
  R/A\ \ge\ \sqrt{3/((1+1/G^2)(1+1/(4G^2)))} > 1.731 .
\]
In particular both slacks exceed \(0.271 A\).
The wall \(g_i\) still pairs to zero. At every other \(g_k\) the slack
is at least \(D(t(1-0.976)-R)>0.271 A\) by Cauchy–Schwarz.
The singleton slacks are unchanged. Since
\(x\cdot U=0.73(1-K)/S\ge0\),
\(F(p-w')\le A(1-0.73t)<0.271 A\). This verifies the
point against every original wall, including the height tests.
It even leaves room for a finite endpoint just short of this ray
by continuity. No new cutting wall has been supplied.

## What the LP is missing

The chamber has an open patch at infinity. For instance take the
unit direction proportional to \(u_1+u_{21}\). Its cosine with
\(u_i\) is
\[
  (1/\sqrt i+\sqrt{i/21})/\sqrt{2+2/\sqrt{21}}
  \le\sqrt{(1+1/\sqrt{21})/2}<t .
\]
The numerator is convex as a function of \(\sqrt i\) and maximal
at an endpoint. A small perturbation towards \(x\), renormalized,
makes all incident and singleton inequalities strict while preserving
the strict comparisons with the \(g_i\).

A genuine finite-volume chamber has to close this patch with additional
walls. Conditions (1) at the indicated points alone do not require the
new walls to exist, share contacts, or complete the necessary parabolic
diagrams. A proof using this normalization needs to enforce that
compatibility or derive a different necessary inequality. The example
obstructs this projection only. It says nothing about the feasibility of
a complete incidence LP with additional constraints.
