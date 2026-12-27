# One displacement bound at every vertex

This is a proposed strengthening of the [common LP and SDP](compact_wall_flow.md).
Fix \(F\) once, with positive heights on the unit wall normals
and maximum one on the chamber. At **any** vertex \(q\), including
an endpoint away from the maximum, write \(H=F(q)\). Let \(D\) be
any chosen subset of incident walls. We will obtain, for each
nonempty \(T\subset D\), a number \(t\) for which
\[
                H\le\sqrt{1-t^2}+t\|\operatorname{proj}_{L_T}F\|,
                \qquad L_T=\operatorname{span}\{U_j:j\in T\}.       \tag{1}
\]
Here \(U_j\) are unit duals in the **whole incident frame** at
\(q\). The projection denotes the norm of the restricted linear
functional on the Euclidean subspace \(L_T\). The computation of
\(t\) uses just the Gram matrix on \(D\). No type of vertex is
assumed at the other end of any edge.

The idea is to certify a displacement in this span whose
length has hyperbolic tangent at least \(t\). The segment in the chamber
then includes \((q-tu)/\sqrt{1-t^2}\) for a unit \(u\in L_T\).
Applying \(F\le1\) proves (1). A second vertex never has to
maximize the functional.

## Why restoring walls can only lengthen an edge

For a new unit wall \(c\) at positive distance from \(q\), let
\(\beta_j=-c\cdot n_j\ge0\) on the whole old incident set \(I\).
For any \(A\subset I\) put
\[
              v(A)=\beta_A^\top G_A^{-1}\beta_A .
\]
This is the sum of all walks in \(A\) with endpoint factors
\(\beta\) and step weights from \(1-G_A\), where \(1\) is the
identity. Indeed \(G_A\) is positive definite and the symmetric
nonnegative matrix \(1-G_A\) has spectral radius below one.
All summands are nonnegative.

If \(c\) closes axis \(i\), its squared time at \(q\) is
\(s^2=v(I)-1>0\). After projecting off the other old walls its
squared length is \(1-v(I\setminus i)>0\). The
[edge formula](compact_projection.md#one-point-one-energy-budget)
therefore gives
\[
           \tanh^2 L_i=\frac{s^2}{s^2+1-v(I\setminus i)} .          \tag{2}
\]
Restoring old normals increases both \(v\)'s weakly. The same
is true of increasing any of the nonnegative step or endpoint
weights while the old Gram stays positive definite. Thus one
can bound the right side from below using a smaller set.

More precisely fix \(A\subset I\) and put \(W=A\cap D\).
In addition to all walks in \(A\) count the walks in \(D\) which
visit \(D\setminus W\) and have both endpoints in \(W\). With
\(C_D=G_D^{-1}\) this gives
\[
         v(I)\ge v(A)+\beta_W^\top((C_D)_{WW}-C_W)\beta_W.         \tag{3}
\]
The same formula holds after deleting \(i\) from every set.
The two contributions on the right are sums of nonnegative
walks separately. This justifies using the same lowered weights
in the two terms of the matrix difference. It does not require
\(D\) to be a whole component or require an auxiliary face to
be Coxeter.

## When all the selected directions end on one wall

Suppose \(c\) closes every axis in \(T\). The old incident
diagram enlarged by \(c\) is indefinite. A minimal nonspherical
subset is a Lannér diagram by compactness. It contains \(c\)
and every member of \(T\), because deletion of any one of these
members gives a positive definite diagram at the corresponding
vertex. Write this minimal subset as \(A\cup\{c\}\). Its order is
at most five. In particular \(T\subseteq W\), so \(|T|\le4\).
The [generator](compact_endpoint_reach.py) uses all these small
diagrams, every choice of the marked wall and every ordered
nonempty old subset \(W\). A copy is permitted wherever its
old labels on \(W\) agree with those of \(D\). No condition
is imposed on contacts outside this intersection.

For each such copy evaluate (3) and its deleted versions. Discard
a proposed closing direction if its deleted lower bound is at
least one. For each subset of the remaining directions in \(W\)
keep the largest lower bound from (2) over its members. Then take
the minimum over copies for that subset. Every actual common
closing wall occurs in this test. Allowing extra copies only
weakens the bound. If there are no copies the shared alternative
is impossible.

### Why there is no label cutoff

* For order two use the lower contact one for every disjoint
  pair. A zero lower estimate of \(s^2\) is allowed.
* For order three all labels are finite, and the sum of their
  reciprocals is less than one. Replacing every label above
  seven by seven preserves this condition. Indeed in the
  presence of such a label the other two cannot both be two.
  Replacing the cosine at seven by \(9/10\) still leaves the
  triangle indefinite since \((9/10)^2+(1/2)^2>1\). To see
  that the replacement decreases the cosine, the root
  \(x=\cos(\pi/7)>1/2\) of \(8x^3-4x^2-4x+1=0\) lies past
  \(9/10\), by the sign there and the derivative.
* At orders four and five a label of at least six and a
  neighboring bond would already give a nonspherical triple.
  The connected positive-bond graph must be a tree or a
  chordless cycle. Any proper cycle is nonspherical by the
  all-ones vector, and a chord gives a shorter cycle. Test
  all these graphs with labels three through five by retaining
  precisely negative determinant with positive definite
  single-vertex deletions.

For this last test \(\det(2G)\) is an algebraic integer in
\(\mathbb Q(\sqrt2,\sqrt5)\). Each conjugate has absolute value at
most \(5!\,2^5=3840\) by the expansion of the determinant. If it
is nonzero, its absolute value is at least \(3840^{-3}\).
The code encloses the signed determinant by integer interval
arithmetic. Whenever an enclosure straddles zero it checks its
width against this bound. The [test driver](../../scripts/check_compact_endpoint_reach.py)
checks the resulting lengths on every measured common closing
set in its selected old subsets. It includes all singleton tests
at the 41 measured vertices.

## When two closing walls differ

Form a maximum bottleneck spanning tree on \(T\) with weights
given by the lower correlations of the unit duals in \(D\).
Let \(k\) be its smallest weight. These are also lower bounds for
the correlations at the whole vertex. Indeed eliminating all
other normals except a pair subtracts nonnegative entries from
their two-by-two Gram. The correlation is the negative of the
off-diagonal entry divided by the geometric mean of the two
diagonals. Enlarging the eliminated set or raising the contact
weights can only increase this ratio, by the same walk sums.

Some tree edge has different closing walls. The [two-direction
construction](compact_projection.md#releasing-two-directions)
gives a feasible displacement in that plane with squared
hyperbolic tangent at least \(2k/(1+k)\). This construction uses
acuteness and checks all the other walls. It uses no maximality
of \(q\). The proof of (1) now takes the lesser of this number
and the shared-wall estimate for the squared tangent. For a
singleton only the shared-wall estimate is needed.

In applying (1), omit a subset if a smaller subset already
certifies as long a step. Indeed its displacement is still in
the larger span. Omitting a comparison never removes a possible
actual lift.

## Carrying one height through every step

Apply the construction at the maximum \(p\) and at the other
endpoint of **each** edge \(i\) through \(p\). At \(p\) take
\(D\) to be any of the original large components. On moving
across edge \(i\), take \(D\) to be any connected component
of that original component with \(i\) deleted. The implementation
does this for the \(A,B,D,E\) components of rank at least three
in the [whole incident scope](compact_wall_flow.md#which-chambers-enter).
All other comparisons of the parent are kept.

Write \(f_j=F(n_j)\) on \(D\), let \(\omega_j\) be the unnormalized
duals in \(D\), and extend \(G_{D\setminus T}^{-1}\) by zeros.
The norm of \(F\) on the span of the \(\omega_j\) for \(j\in T\)
is \(R_T\), where
\[
       P=C_D-G_{D\setminus T}^{-1},\qquad R_T^2=f^\top P f,\qquad
       R_T\le\sum_{j\in D}\sqrt{P_{jj}}f_j.
\]
Indeed that span is perpendicular to the normals in \(D\setminus T\).
Orthogonal projection and the triangle inequality give the formulas.
All entries of \(P\) are nonnegative sums of walks meeting \(T\).
This also gives entrywise upper bounds by using upper contact
weights throughout the difference, with a positive definite
upper-weight system checked by the inverse computation.

At \(p\) use \(H=1\) in (1). At the far endpoint \(q\) of \(i\)
keep the [edge observations](compact_edge_measure.md#a-three-part-decomposition-of-a-single-edge).
Write \(c\) for the new wall and \(S\) for all retained old
walls. Let
\[
 h=G_S^{-1}\beta,\quad k^2=1-\beta^\top h,\quad
 V=(c+\textstyle\sum h_j n_j)/k,\quad y=F(V).
\]
Then \(V\) is a unit dual at \(q\), perpendicular to the retained
normal space. The unnormalized duals at \(q\) corresponding to
\(j\in D\) are \(\omega_j+(h_j/k)V\), as can be checked by
their products with the incident walls. For a unit vector in
their span the absolute value of its \(V\) coefficient is at most
\(\sqrt{1-k^2}\). In fact if the coefficient is \(b\), the
orthogonal part has norm \(\sqrt{1-b^2}\). Its product with
\(\sum h_j n_j\) is \(kb\). Cauchy proves the bound. When \(c\)
has no retained contact on \(D\), this coefficient vanishes.

For a length class \(a\), take \(\gamma_a=0\) if the recorded
upper coefficients of all \(h_j\) on \(D\) vanish. Otherwise
take an upper bound for \(\sqrt{1-k^2}\) on this class.
The horizontal part in any displacement in \(L_T\) belongs
to the span used for \(R_T\) and has length at most one.
As \(y\ge0\), (1) at this same endpoint implies
\[
                F(q)\le r+t(R_T+\gamma_a y),\qquad
                r\ge\sqrt{1-t^2}.
\]
Here a lower estimate for \(t\) selects a shorter displacement.
The right side uses a rounded upper estimate for \(r\).

## The LP and matrix rows

For one original component let \(m\) be its number of
occurrences, \(e=\int f^\top P f\) and
\(b=\sum\sqrt{P_{jj}}\int f_j\). Both are linear in the
old observations. At \(p\) impose \(b\ge\lambda m\) and
\(e\ge\lambda^2 m\), with \(\lambda=(1-r)/t\) when \(t>0\).
At the other endpoint the edge classes give the two integrals
in
\[
       L=\frac{\int F(q)-r m}{t}-\sum_a\gamma_a\int_a y .
\]
Then \(b\ge L\), and for every \(v\ge0\),
\[
             e+v^2m\ge2vL.
\]
Indeed \(L\le\int R_T\), so the latter row follows by
integrating \((R_T-v)^2\). The LP uses \(v=\lambda/2,\lambda\).
For the SDP introduce \(u\ge L\) and use
\[
                     \begin{pmatrix}m&u\\u&e\end{pmatrix}\succeq0 .
\]
The choice \(u=\int R_T\) works by Cauchy. Existence of such a
scalar is equivalent to the full family of inequalities for all
\(v\ge0\) when \(m,e\ge0\), including \(m=0\).

All means and squares refer to the original components in their
fixed labellings. Every occurrence uses the height at the same
other endpoint in all its comparisons. The mass-zero reference
sets all of these new variables to zero. This construction
requires the geometric and source review of the inherited
assumptions as well as the new comparisons.
