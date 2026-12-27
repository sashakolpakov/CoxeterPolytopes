# A maximum with weights on the components

Fix an interior unit vector \(z\) of a compact chamber of dimension
\(n=9\) or \(10\). At each vertex \(p\) let \(I\) be its spherical
diagram, \(G_I\) its unit Gram and \(H_p=-z\cdot p\).
For any positive weights \(w(T)\) on the irreducible spherical
components, take a vertex maximizing
\[
                    H_p\prod_{T\subset I} w(T)
\]
over the vertices. Here each occurrence is a factor.
A weighted maximum need not be a farthest vertex.
Only the weight comparisons below, acuteness and the original
compact chamber are used. Each choice of the weights has its own
maximum. One cannot add inequalities from two different maxima
as if they held at a single vertex.

## Cancellation on an edge

Release node \(i\) in component \(T\), ending at \(q\) on a new
wall \(h\) in component \(U\). Delete \(i\) from \(T\) and take
the quotient
\[
               W(T,i)=w(T)\Big/\prod_{D\subset T-i}w(D),
\]
using all components after the deletion. The full set of retaining
walls is identical at the two ends. Cancelling their weights gives
\[
              \frac{H_q}{H_p}
                   \le \rho=\frac{W(T,i)}{W(U,h)} .
\]
The test uses \(w(T)=\det(G_T)^\lambda\). On a dihedral of label
at least five use the weight for five. For the determinant in
the weight alone, take the inverse diagonals \(a,b\) at the
two marks, using the same convention. A two-node component
in a larger spherical tree can have label at most five, so
the substituted weights still cancel at the retained components.
The cofactor formula gives \(\rho=(b/a)^\lambda\).

Let \(Y_i=X_i/H_p\) where \(X_i=-z\cdot U_i\) uses the old
unit dual \(U_i\). For \(c=\cosh L>1\) one has
\(H_q/H_p=c-Y_i\sqrt{c^2-1}\). Given \(c^2\ge s\ge1\)
and \(\rho\le q_0\), this implies
\[
              Y_i\ge \max\left(0,\frac{c-q_0}{\sqrt{c^2-1}}\right).
\]
If \(q_0^2\ge s\) use zero. If \(s q_0^2\le1\) use
\(\sqrt{1-q_0^2}\). Otherwise use the displayed bound at
\(c=\sqrt s\). The derivative has the sign of \(c q_0-1\).
For the ratio \(Y_i/\tanh L\), use \(\sqrt s/(1+\sqrt s)\)
when \(q_0\le1\). When \(q_0>1\), use zero if \(s\le q_0^2\)
and \((s-q_0\sqrt s)/(s-1)\) otherwise, since
\(c(c-q_0)/(c^2-1)\) is then increasing.

## Directions acquired by the same wall

If several directions acquire \(h\), take any one of them in
each of the old components in which they occur. Their unit duals
are mutually orthogonal. The negative products of \(n_h\)
with the old walls are nonnegative. In the decomposition
\(n_h=\gamma(p-d_h)\) of the
[direction comparison](compact_angular_directions.md), one has
\(d_h\cdot U_i=1/\tanh L_i\). In each chosen component
orthogonally project \(d_h\) and \(x=p-z/H_p\) off the chosen
\(U_i\). The two residuals have nonnegative products with
all remaining old normals, and hence with each other by inverse
positivity. The same holds on any unchosen component. Thus
\[
          \sum_{\text{chosen }i}\frac{Y_i}{\tanh L_i}
             \le d_h\cdot x < 1.
\]
The strict inequality is the original wall inequality at \(z\).
Choose the largest compulsory contribution in each component
and reject a choice when the sum of the lower estimates reaches
one. In particular at \(\lambda=0\) marks in different components
are impossible. With other weights the test must be made anew.

Use the [full contact comparison](compact_angular_affine.md)
for a singleton with a finite exchange, and the
[branch length lower bound](compact_angular_strips.md) with
\(\mu\ge1\) for a disjoint exchange. For a larger group use
each [common projected matrix](compact_angular_completion.md).
At each deletion use all possible rooted reverse components
and the corresponding upper bound on \(\rho\). The edge length
intervals come from the same simplex. Thus finite labels beyond
six and arbitrary distances between disjoint walls are included.

## A scalar lower bound

In one occurrence \(T\), each group supplies a subset of marked
directions and lower bounds \(d_i\le Y_i\) on that subset.
These nonempty subsets partition the component. For fixed
\(\ell_i\ge0\), find the minimum \(D\) of \(\sum_i\ell_i d_i\)
by taking the first uncovered node and trying every marking
which contains it and avoids the covered nodes. On a given
marking a coordinatewise larger lower vector may be omitted
when computing this minimum.

If \(K\) is the Gram of the unit duals, Cauchy's inequality gives
\[
        \|\operatorname{proj}_T x\|^2
                    \ge \frac{D^2}{\ell^\top K\ell} .
\]
Use zero for a zero test vector. The
[arithmetic test](../../scripts/check_compact_angular_maximum.py)
proposes nonnegative integer vectors by a finite recurrence.
It checks the chosen vector on every original marking and
rounds the Gram entries up. The reported price uses only this
last comparison and has no optimality claim. An empty family
of covers permits any price since the component cannot occur.

For a fixed choice of the vertex weights, sum the resulting prices
over the components by a recurrence on remaining rank. Start at
zero and at rank \(r\) take the minimum over all types of rank
at most \(r\) of their price plus the entry at the remaining
rank. All components are orthogonal, so a global minimum at least
one would contradict \(\|x\|^2<1\). A smaller number leaves the
test open. This calculation tests scalar inequalities on the
whole family. It does not modify a registered LP or SDP.
