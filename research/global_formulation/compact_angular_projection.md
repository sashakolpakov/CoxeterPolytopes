# One comparison at every retained rank

Let \(z\) be the same interior timelike vector throughout a compact
Coxeter chamber. For each spherical set \(A\), let \(M_A\) be the
squared height of the projection of \(z\) off its unit normals. Thus
\(M_\varnothing=-z^2>0\) and \(M_A=-z^2+f_A^\top C_A f_A\), where
\(f_i=-z\cdot n_i\) and \(C_A\) is the inverse Gram. At a vertex with
walls \(I\), \(M_I=H^2\). Adjoining walls can only increase \(M_A\).

## The two ends of an edge

Write \(i,j\) for its exchanged walls and \(K\) for the other \(n-1\)
walls. Keep **any** subset \(R\subseteq K\). Project the two normals off
\(R\), without normalizing them. Call the projected normals \(v,w\),
with squares \(a,b>0\) and product \(-q\le0\). Use
\[
 u=-z\cdot v,\quad t=-z\cdot w,\quad
 M=M_R,\quad c=1/a,\quad d=1/b.
\]
In particular \(c=(C_{R+i})_{ii}\) and \(d=(C_{R+j})_{jj}\).
The three measured heights are \(M,M_i=M+c u^2,M_j=M+d t^2\).
The Euclidean Gram of \(v,w\) after further projecting them
perpendicularly to the projection of \(z\) is positive semidefinite.
Its determinant, multiplied by \(M\), is
\[
        (ab-q^2)M+b u^2+a t^2+2qut\ge0.
\]
Adding \(q(u-t)^2\) and dividing by \((a+q)(b+q)\) gives
\[
                 \boxed{\quad M\le\frac{M_i}{1+qc}
                                     +\frac{M_j}{1+qd}.\quad}       \tag{1}
\]
This works also when the walls meet. If they are disjoint then
\(q\ge1\) by inverse positivity, so one may use one in its place.
No distance cutoff, classification of the projected face or
projection of its edges is required.

## A choice of linear functionals

Fix \(\theta>0\) and \(\lambda\ge0\), using \(\lambda=0\)
when \(\theta<1\). Write
\[
 h_p(c)=\frac{pc-1}{pc+1},\qquad
 A(c)=\frac1{1+\lambda h_\theta(c)},\qquad
 P_i=A(c)\left(M-\frac{2M_i}{1+\theta c}\right).
\]
Define \(P_j\) with \(d,M_j\). For \(0\le q_0\le q\),
\[
          P_i+P_j\ \le\ 2 (1-q_0/\theta)_+ M.                  \tag{2}
\]
For \(\lambda=0\) this follows immediately from (1) and
\(1/(1+\theta c)\ge(p/\theta)/(1+pc)\) for
\(p=\min(q_0,\theta)\).

Here are the details for unequal weights. For \(0<p\le\theta\)
the function \(A(c)\) is decreasing and \(A(c)h_p(c)\) is increasing
on \(c\ge1\). Where \(h_p(c)\le0\) this is immediate. Else use
\(h'_p/h_p=2p/(p^2c^2-1)\ge h'_\theta/h_\theta\).
Put \(A=A(c), B=A(d), h=h_p(c), k=h_p(d)\).
Then
\[
 (A-B)(Ah-Bk)\le0,\qquad
              (A+B)(Ah+Bk)\le 2AB(h+k).
\]
We claim
\[
 A\left(M-\frac{2M_i}{1+pc}\right)
 +B\left(M-\frac{2M_j}{1+pd}\right)\le0.                       \tag{3}
\]
It suffices to consider \(Ah+Bk>0\) and hence \(p^2>ab\).
The Euclidean Gram comparison with \(p\) replacing \(q\) holds
by concavity of its determinant in that entry and validity at
zero and \(q\). Thus
\[
 (p^2-ab)M\le b u^2+a t^2+2put .
\]
To absorb the right side we need
\[
  \frac{2A}{a+p}u^2+\frac{2B}{b+p}t^2
      \ \ge\ \frac{Ah+Bk}{p^2-ab}(b u^2+a t^2+2put).
\]
Indeed the determinant after subtracting the right form is nonnegative
exactly when \((A+B)(Ah+Bk)\le2AB(h+k)\), by expansion.
At least one direction of the right form is negative, so the
difference is positive semidefinite. This proves (3). Use (3)
with \(p=\min(q_0,\theta)\), multiply by \(p/\theta\) and use
\(A,B\le1\) to prove (2). For \(p=0\) simply drop the negative terms.

## Summation without vertex lists

Fix \(s=|R|+1\) from 1 through \(n\). Every actual edge spends
each set \(R\) once in (2). At each vertex the left terms therefore
run over every subset \(S\subseteq I\) of size \(s\), and every
node \(i\in S\), with \(R=S-i\). This is a linear comparison in
the [global observations](compact_angular_model.md).

To form its left side, take an occurrence \(T\) and a nonempty
subset \(U\) of that occurrence. Use all \(i\in U\). Each has
\(c=(C_U)_{ii}\). The internal contribution is
\[
     A(c)\, f_T^\top
       \left(C_{U-i}-\frac{2C_U}{1+\theta c}\right) f_T .
\]
Submatrices are extended by zeros. The remaining term is
\(A(c)h_\theta(c)\) times the sum of the constant \(-z^2\)
and the energies on the parts of the other components in \(S\).
The term on \(T\) and the constant are taken \(\binom{o}{l}\)
times, \(o=n-|T|,\ l=s-|U|\).

For a second occurrence \(D\) outside \(T\), the fraction of its
energy remaining on average over all \(l\)-subsets is between
\[
 \max\left(0,\frac{\binom{o-|D|}{l-|D|}}{\binom{o}{l}},
              1-\frac{o-l}{o}\Lambda_D\right)
      \quad\text{and}\quad l/o ,
\]
where \(\Lambda_D\) bounds the largest eigenvalue of the Gram
of its unit duals. The [walk expansion](compact_angular_walks.md)
proves this directly. Every nonempty walk survives if all of \(D\)
is kept. It needs at least its first node, and the loss is bounded
above by summing the loss at each deleted node separately.
That last sum is bounded by the [spectral inequality](compact_angular_perspective.md)
on its squared axis heights. Use the appropriate end according to
the sign of the coefficient. The observations already count the
second energy once per ordered pair. The remaining constant
is recovered by subtracting the energy in \(T\) and all other
energies from its total mass.

When \(T\) is the pooled dihedral, \(U=T\) gives \(c\ge
1/\sin^2(\pi/5)\). Discard the nonnegative singleton contribution
and bound the negative coefficient of the full energy at this
lower limit. On singleton subsets together use
\(f_1^2+f_2^2\le\sin^2(\pi/5)e_T\). In all other types bound
the inverses both ways and round each final coefficient of
a nonnegative observation downward. The functions \(A(c)h_\theta(c)\)
and \(-2A(c)/(1+\theta c)\) are increasing in \(c\) in the stated
range.

## The correction for arbitrary labels

Use the [same minimal empty intersection](compact_angular_groups.md)
as the other rows of each group simplex. Its nodes other than
\(i,j\) lie in \(K\). For \(R\) retaining a given subset of these
nodes, clear just that subset when calculating \(q_0\). Inverse
positivity bounds \(q\) from below by this value. For a dotted
contact use one and for folded labels use the lower endpoint.
Count each choice by the binomial coefficient for filling the
remaining places of \(R\) from the rest of \(K\).

In (2) bound \(M_R\) by \(M_K\), the common edge height.
When other sides of the group simplex are also omitted one can
instead use the measured height of the smallest face containing
this edge and the vertices corresponding to those omissions.
This retains the height at which the contact is actually recorded.
At \(\theta=1\) the correction vanishes on every disjoint exchange.

The [control](../../scripts/check_compact_angular_projection.py)
checks the determinant comparison and the two linear prices at
the known eight-dimensional chamber, over the full range of
retained subsets. Integrated LP rows have a separate check on
the original measured variables. The argument remains subject to
independent review.
