# A face count for the same heights

Let \(P\) be a compact hyperbolic Coxeter chamber in dimension
\(n\), and choose one interior point \(z\) as in
[the angular model](compact_angular_model.md). We continue to
divide every sum by \(M=\sum_p H_p^2\). At each face with
retained walls \(S\) the common squared height is
\[
      Z_S^2=\delta+ f_S^\top C_S f_S,\qquad C_S=G_S^{-1}.
\]
We need a lower bound for the sum of \(Z_S^2\) once per polygon.
The unweighted face count by itself does not justify using this
weight. The following construction applies the unweighted count
in every face that contributes to \(Z_S^2\).

## The common weights on subfaces

Give the whole polytope weight \(w_\varnothing=\delta\).
For a nonempty set of meeting walls \(J\), let \(w_J\)
be the contribution to \(f_J^\top C_J f_J\) from walks
visiting exactly \(J\). The walk of length zero counts. More
explicitly, let \(A=1-G_J\), where \(1\) denotes the identity
matrix. A walk from \(a\) to \(b\) contributes \(f_a f_b\)
times the product of its entries of \(A\).
Since \(A\) is symmetric and entrywise nonnegative and
\(1-A\) is positive definite, its spectral radius is below
one. Thus \(C_J=\sum_{k\ge0}A^k\) and all contributions
are nonnegative. The same walk in any larger spherical
diagram has exactly the same weight. Consequently
\[
                         Z_S^2=\sum_{J\subseteq S}w_J.
\]
Each nonzero \(w_J\) with \(J\ne\varnothing\) is supported on
a connected subset of **one component**. Its value can be found
without listing any walks. A connected subgraph of a tree
contains the whole tree if it contains all its leaves. Hence
for the leaves \(B\) of \(J\), with a singleton its own leaf,
\[
    w_J=\sum_{L\subseteq B}(-1)^{|L|}
             f_{J-L}^\top C_{J-L} f_{J-L}.
\]
The empty quadratic form is zero. Each irreducible spherical
diagram has at most three leaves, as does each of its subtrees.
The formula uses at most eight principal inverses per subset.

Let \(V_a\) count, at the vertices, the total \(w_J\) with
\(n-|J|=a\). In particular \(V_n=\delta\,\#V/M\) and
\(\sum V_a=1\). More generally for \(j=0,1,2\)
\[
       \sum_{\dim F=j}(\#\text{vertices of }F)\,Z_F^2/M
                         =\sum_{a\ge j}\binom aj V_a .             \tag{1}
\]
Indeed at a vertex of the \(a\)-face \(P_J\) exactly
\(\binom aj\) of its \(j\)-faces contain the vertex.
The same observation gives an implementation check using the
edge and corner marginals of the angular model.

## The polygon charge

Write \(F_*=M^{-1}\sum_{\dim F=2}Z_F^2\), the total of the
angular variables, and let \(T_*,Q_*\) be the analogous totals
on triangles and quadrilaterals. Every simple convex \(a\)-polytope
with \(v\) vertices has
\[
       f_2\ \ge\ b_a v,\qquad
       b_a=\frac{a(a-2)+\mathbf1_{a\text{ odd}}}{8} .
\]
For \(a<2\) this just says \(0\ge0\). Otherwise orient the
edges by a generic linear functional in a bounded affine model.
If \(k\) edges point upwards at a vertex, exactly
\(\binom k2\) polygons have their minimum there and
\(\binom{a-k}2\) have their maximum there. The sum of these
two binomials is at least \(2b_a\), with equality only at
the middle index or indices. For \(a\ge2\) the top and
bottom vertices give strict inequality.

Apply this count to each \(P_J\), weighted by \(w_J/M\).
Interchange the two sums using the walk decomposition. This gives
\[
   \boxed{\quad
   \sum_a b_a V_a \le F_*
       \le \frac15\left( \sum_a\binom a2 V_a+2T_*+Q_*\right).
   \quad}                                                       \tag{2}
\]
The lower bound is strict for any actual chamber of dimension at
least two because \(\delta>0\). The upper bound counts polygon
corners and charges at least five corners on every longer polygon.
No angle of a smaller face has been assumed Coxeter.

There is a coarse version that uses no new coordinates. Let
\(B=\sum_{\mathrm{corners}} Z_F^2/M\) and
\(E=\sum_{\mathrm{oriented\ edges}} Z_e^2/M\).
Then
\[
               8F_*\ \ge\ 2 B-E+\mathbf1_{n\text{ odd}}V_n .
\]
Indeed (1) gives \(2B-E=\sum a(a-2)V_a\). In particular the
unweighted face count remains available when the support of
the walk is forgotten.

## A row with no extra variables

Let \(U=\sum_{a\text{ odd}}V_a\). From (2),
\[
            8(2T_*+Q_*)\ \ge\ 2B-5E+5U.                      \tag{3}
\]
Besides \(V_n\) for odd \(n\), the term \(U\) is the trace of
each component's matrix of height products against the sum of
the walk matrices on its eligible subtrees. The walk matrices
are entrywise nonnegative by the walk expansion even for
off-diagonal coefficients. Evaluate the leaf formula by enclosing
each principal inverse, taking upper bounds on subtracted terms.
Only lower bounds on \(U\) are needed in (3).

For a pooled dihedral with cosine \(k\), the two singletons
have weight \(f_1^2+f_2^2\). This is at most \((1-k^2)e\),
where \(e\) denotes the component energy, by the inverse
of the two-by-two Gram and \(f_1 f_2\ge0\). Thus its two-node
contribution is at least \(k_0^2 e\) for
\(k_0=\cos(\pi/5)\). Use this lower bound when \(n\) is odd
and zero when \(n\) is even.
