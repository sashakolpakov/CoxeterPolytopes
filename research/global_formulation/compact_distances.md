# A compact LP and its distance relaxation

This is a separate fixed-dimension construction for each \(n=9,10\).
It counts one marked farthest vertex and all its incident two-faces.
The earlier finite-volume model starts in dimension 40 with different
measures. Within the new scope each step retains all earlier equations
and cones.

## Lifting a chamber to the counting LP

Choose any strict interior point and a farthest vertex \(p\). Use the
normals and the same vector \(x\) as in the [projection argument](compact_projection.md).
Use every spherical type of rank at most \(n\), since the ranks sum
to \(n\). The class \(I_2\) means all dihedral labels from 5 on.
Labels 3 and 4 give \(A_2,B_2\). All affine populations vanish by
compactness.

For each type \(D\), let \(N_D\) be its multiplicity and \(E_D\) the
sum of the energies of its components. Let \(P_{DF}\) count ordered
pairs of distinct components of types \(D,F\), so \(P_{DF}=P_{FD}\).
Let \(V_{DF}\) sum the first energy over these pairs with multiplicity.
For each fixed first component the other ranks sum to \(n-r_D\).
Thus
\[
 \sum_F r_F P_{DF}=(n-r_D)N_D,\quad
 \sum_F r_F V_{DF}=(n-r_D)E_D,\quad
 E_D+\sum_F V_{FD}\le N_D.
\]
The last inequality sums the total energy bound with each first
component distinguished in turn. At most four components occur by
the projection argument.

Use its component floors \(b_D\) in both \(E_D\ge b_D N_D\)
and \(V_{DF}\ge b_D P_{DF}\), with \(b_{A_1}=0\) and \(b_D=.09\)
in rank two. The bound for two components is \(2-\sqrt3\) for
two singletons and at least \(\sqrt3-\sqrt2\) otherwise. For any
\(0\le a\le .077\) at most one component of rank one or two has
energy below \(a\) times its rank. Two such components would have
sum below \(2a\) for two singletons or \(4a\) otherwise.
Even one has shortfall at most \(a\), since \(.09\ge a\).
This proves
\[
 \sum_{r_D\le2}E_D\ge
 a\left(\sum_{r_D\le2}r_DN_D-1+\sum_{r_D=n}N_D\right).
\]
The rank-\(n\) correction is exact since then there is no other
component. Use this at \(.077\) and \(b_{A_{n-1}}/(n-1)\).

### All 26 potentials

An unordered pair of directions at \(p\) marks a corner of one
polygon. Sum the 26 intrinsic feature vectors at these corners.
Equate this sum coordinate by coordinate to the sum of the 26 atom
vectors with their occupation masses. Use the
[literal weights](../../scripts/finite57_literal_weights_audit_20261024.py)
and [unchanged atoms](data.py). In these dimensions the ordinary
same-component weight is one on every pair. The ordinary cross
weight is the sum on both sets of marked nodes, charged with half
the ordered pair count even for identical types. All corner weights
lie in \([0,1]\), so any excess mass above the charged part goes to
the neutral atom. Ideal features vanish and every contextual feature
requires more rank than is available. These are support restrictions
on the primal measures. The dual multipliers for all 26 equalities
remain free. These are only the corners at the chosen vertex.

## Distance variables

For each occurrence of \(D\) and every local direction \(i\), take
\[
 X_i=x\cdot U_i,\quad T_i=\tanh L_i,\quad W_i=\tanh(L_i/2),\quad
 Y_i=(1-\operatorname{sech} L_i)/2,\quad Z_i=\tanh d(p,c_i).
\]
The model sums each quantity over occurrences in a fixed labelling.
Pointwise formulas have \(N_D=1\). The interval \([0,1]\) includes
the limit of every unbounded distance.

Write \(K_{ij}=U_i\cdot U_j\). For its enclosure \(L,U\) invert
the two bounding spherical Gram matrices. Inverse positivity gives
monotonicity and the outward upper system passes the positive pivot
test. For the dihedral tail use \([\cos(\pi/5),1]\) with the left
endpoint rounded down. Write \(k_*\) for the minimum lower entry.
For \(c_i=s_i p-v_i\),
\[
 Z_i/T_i=(v_i\cdot U_i)/|v_i|\ge k_*\sqrt\lambda,\qquad
 \lambda=\begin{cases}1&r_D=n,\\1/2&r_D<n.\end{cases}
\]
Indeed (3b) and its proof give native squared norm above one and
foreign squared norm below one. The native part lies in the positive
dual cone. Also \(Z_i\le T_i\).

Strict interiority and the endpoint comparison give
\(0\le W_i\le X_i\le T_i\). For the upper bound, the part of \(v_i\)
orthogonal to \(U_i\) is a nonnegative combination of retained old
normals. For \(0\le q\le1\), concavity of \(2u/(1+u^2)\) gives
\[
 (1+q^2)^2 T_i\le 2(1-q^2)W_i+4q^3.
\]
Use this and \(e_D\ge2q X_i-q^2\) at \(q=1/4,1/2,3/4\).
The two-axis estimate is \(e_D\ge X_i+X_j-(1+K_{ij})/2\).

Put \(\delta_{ij}=1\) for distinct opposite walls and zero otherwise.
This also indicates whether the polygon has more than three sides.
A wall closes at most four directions. Thus each node has at most
three tied partners, there are at most
\(6\lfloor r/4\rfloor+\binom{r\bmod4}2\) tied pairs, and at most
\(r-\lceil r/4\rceil\) tied bonds. The last bound counts edges of a
forest in each tied class.

For distinct opposites, acuteness and inverse positivity yield
\[
 T_iT_j\ge K_{ij},\qquad Z_i Z_j\ge \lambda k_*.
\]
For the second use \(s_i s_j\ge v_i\cdot v_j\), keeping only the
native parts. For common opposites \(Z_i=Z_j\). The LP uses the
sum bounds from AM–GM and \(|Z_i-Z_j|\le\delta_{ij}\).
By (2) the energy is at least \(J(K_{ij})\delta_{ij}\).
The projection of \(x\) to this plane is a nonnegative combination
of its two directions by the Schur identity. Thus \(X_i\ge K_{ij}X_j\),
and the triangle inequality gives
\[
 X_i+X_j\ge(1+K_{ij})\sqrt{J(K_{ij})}\,\delta_{ij}.
\]
All rounding weakens necessary inequalities.

## The semidefinite extension

Set \(u=W_i\) before summation. Let \(y_j\) be the sum of
\(u^j/(1+u^2)\) for \(0\le j\le3\). Then
\[
 (y_0,y_1,y_2,y_3)=(N_D-Y_i,\ T_i/2,\ Y_i,\ W_i-T_i/2).
\]
For each edge add the two blocks
\[
 \begin{pmatrix}y_1&y_2\\y_2&y_3\end{pmatrix}\succeq0,\qquad
 \begin{pmatrix}y_0-y_1&y_1-y_2\\y_1-y_2&y_2-y_3\end{pmatrix}\succeq0.
\]
They are sums of outer products of \((1,u)\) weighted by
\(u/(1+u^2)\) and \((1-u)/(1+u^2)\). This includes \(u=1\).

For each pair add blocks with diagonals \(T_i,T_j\) and \(Z_i,Z_j\)
and off-diagonals \(\sqrt{L_{ij}}\delta_{ij}\) and
\(\sqrt{\lambda k_*}\delta_{ij}\) respectively, rounding the roots
down. The product inequalities give positive semidefiniteness
pointwise, so it holds after summation. Finally add a common Gram block
\[
             \begin{pmatrix} E_D& X^t\\ X& N_D K^+\end{pmatrix}\succeq0.
\]
Before enclosure this sums the Gram matrices of the native
part of the same \(x\) and the old unit duals. For \(K^+\) use the
midpoint of the correlation enclosure plus the diagonal of its
row sums of half-widths. The difference \(K^+-K\) is symmetric
diagonally dominant with nonnegative diagonal. No independence of
opposite walls or rank-one recovery is assumed.

## What the first relaxation tests

The direct certificate takes \(a=b_{A_{n-1}}/(n-1)\) and adds the
small-rank inequality, the other component floors, nonnegative counts
with their surplus coefficients and \(a\) times the rank equality.
The result is exactly \(\sum E_D-b_{A_{n-1}}\).
The proposed outer point uses \(A_{n-1}\) and a singleton,
with a fractional distinct-wall indicator on the large component
and zero limiting length on the singleton. Check it against every
original scalar and matrix entry. Such an assignment cannot describe
a compact chamber. A very short singleton also constrains the
distances on the other component.
