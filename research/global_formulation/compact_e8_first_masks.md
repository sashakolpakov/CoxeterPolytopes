# The finite long-tip wall of an E8 edge

Use one marked \(E_8+A_1\) vertex in dimension nine. Write \(n_1,\ldots,n_8\)
for the old \(E_8\) normals, numbered starting at the tip of its longest
arm. The singleton has normal \(n_9\). Let \(w\) close the long-tip edge
and put \(\gamma=-w\cdot n_1\), \(b=-w\cdot n_9\).
A dotted opening has negative product less than \(-1\). It cannot close any
other direction, since every other replacement would retain \(n_1,w\).
Its mask is 1.

Consider a finite first opening with \(\gamma=\cos(\pi/m)\) and \(m\ge2\).
The vertex across that edge retains the old \(E_7=E_8-\{n_1\}\) and
\(n_9\). Its nine normals have positive definite Gram. For
\(\beta_j=-w\cdot n_j\), this gives
\[
  \beta_{E_7}^\top G_{E_7}^{-1}\beta_{E_7}+b^2<1 .
\]
The seven inverse diagonal entries in order \(n_2,\ldots,n_8\) are
\(3,8,15,24,12,4,7\). All inverse entries are nonnegative. Any nonzero
contact has magnitude at least \(1/2\), and the next possible magnitude
is \(1/\sqrt2\). Exactly two families can survive this test.

* If there is an \(E_7\) contact then it is the sole simple bond to
  \(n_2\), and \(b=0\). For \(m=2\), the nodes \(n_1,w,n_2,n_3,n_4,n_5,
  n_6,n_8\) form the simply laced affine tree with paired leaves at each
  end. For \(m=3\), \(w,n_1,n_2\) form an affine triangle. Compactness
  excludes both. For \(m\ge4\) that triangle is indefinite, so releasing
  any old node other than \(n_1,n_2\) cannot give a spherical replacement.
  Releasing \(n_2\) leaves \(I_2(m),E_6,A_1\), mutually perpendicular.
  Hence the mask is 3.
* If \(w\) is perpendicular to \(E_7\), its squared projection onto
  \(E_8\) is \(K=4\gamma^2\). It cannot have \(\gamma=0\), since
  \(w\) would then be perpendicular to \(E_8\) and the new nine-set
  with \(n_1\) would be spherical, contrary to its role as the opposite
  on the long-tip edge. More explicitly \(w\) retaining \(E_7,n_9\)
  has \(b<1\), so the ten-set would be positive definite in the
  nine-dimensional positive index. The
  [exterior-wall estimate](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8)
  therefore gives \(K\ge(3+\sqrt5)/2\) and \(m\ge5\). For
  \(m\ge6\), the three-node chain \(w,n_1,n_2\) already has determinant
  \(1-\gamma^2-1/4\le0\). For \(m=5\), the case \(b=0\) is
  the pure finite label-five opening excluded by the
  [completed ambient ledger](../../scripts/check_compact_first_openings.py).
  With \(b>0\) the chain \(n_9,w,n_1,n_2\) has labels at least
  \((3,5,3)\). Its Gram on \((1,2,2,1)\) is at most
  \(6-8\cos(\pi/5)<0\). This excludes every replacement releasing
  axes three through eight. Releasing axis nine retains the whole \(E_8\)
  and adds \(w\), with negative Schur pivot \(1-K\).
  When \(b=0\), releasing \(n_2\) leaves
  mutually perpendicular \(I_2(m),E_6,A_1\) for every remaining finite
  \(m\). Consequently the sole-mask-1 finite event in this family
  requires \(b>0\).

The masks refer to actual chamber edges. For a spherical replacement,
orthogonal projection of a strict centre off its normals gives a timelike
point with all remaining wall products negative, by acuteness and inverse
positivity. Normalization gives the vertex across the retained edge. Conversely
all vertex replacements are spherical. The argument applies to unbounded
finite labels and to the closed first-opening intervals already handled in
the [source-bound sectional replay](compact_nine_sectional.md).

In the attached family \(C_{11}=4,C_{12}=6,C_{22}=12\) give
\(K=4\gamma^2+6\gamma+3\le13\). In the perpendicular family \(K\le4\).
The two ends of the singleton edge are perpendicular to \(E_8\). If its
length is \(L\), the normalized projection of \(w\) onto its line is a
point of that edge. Its contacts with the two end walls are
\(\sqrt{K-1}\sinh u,\sqrt{K-1}\sinh(L-u)\). At least one is positive
and therefore at least one half. This gives
\(\tanh^2 L\ge1/(4(K-1)+1)\). Thus the squared tangent is at least
\(1/13\) on finite mask 1 and \(1/49\) on finite mask 3. The four
payments integrate these bounds for the monotone observables
\(t,t^2,\tanh(L/2),(1-\operatorname{sech}L)/2\).

There is also a relation valid on every finite and dotted first-wall
alternative. The two-end estimate applies to every exterior wall contacting
\(E_8\), so the [tube displacement](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8)
ensures \(\sinh L_i\sinh L\ge1/2\) for each of its eight axes.
Writing \(t_i=\tanh L_i\), this is equivalently
\[
       (1+3t_i^2)(1+3t^2)\ge4 .
\]
Integrating the corresponding order-two PSD matrix with off-diagonal two
gives eight blocks coupling the actual singleton and \(E_8\) squared times.

The [control](compact_e8_first_masks.py) verifies the inverse diagonals,
two positive affine null vectors and the four-node indefinite comparison.
At each actual eight-dimensional maximum it checks every proposed long-tip
replacement by an exact Gram test and compares the result to the stored
vertex list. The special pure label-five alternative remains eligible there.
Only the replayed nine-dimensional source excludes it. Geometric review
of the inputs remains pending.
