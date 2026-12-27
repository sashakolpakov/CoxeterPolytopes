# Closing the cusp by moving one dihedral angle

The 12-wall Coxeter nine-face with cusp link
\(\widetilde E_7\times\widetilde A_1\) admits a continuous hyperbolic
deformation to a compact polytope if the original angle at walls 2
and 3 is released. The other 62 original meeting angles are fixed.
Every compact member on this side has an angle strictly between
\(\pi/3\) and \(\pi/2\). All wall numbers below use the original
zero-based ordering. [Original coordinates and Gram matrix](../../results/conway_nine_a14_a2_20261225.json)

## Ten basis mirrors and two polars

Use the nine-wall path
\[
8,\ 6,\ 0,\ 9,\ 2,\ 11,\ 7,\ 4,\ 10
\]
and its pendant wall 3, attached to the middle node 2. At the original
parameter, these ten walls have simply-laced Cartan matrix \(B(1)\).
The two remaining walls, 1 and 5, pair nontrivially only with the
right and left endpoints respectively among these ten. After dividing
the saved parent Gram by 45, both pairings equal \(-1\).

Keep the path block \(C\) equal to the \(A_9\) Cartan matrix. Keep the
pendant bond \(-1\) and give wall 3 squared norm \(2/k\). This defines
\(B(k)\). In a realization with these basis normals, take the remaining
two normals to be the negatives of the \(B(k)\)-dual endpoint basis
vectors. These depend continuously on \(k\) wherever \(B(k)\) is
invertible with the same inertia and the dual endpoints are spacelike.
The twelve hyperplanes then move continuously up to ambient isometry.
At \(k=1\) they reproduce the original Gram exactly.

In this convention the original long meeting angles determine \(B(1)\).
Each short normal is orthogonal to nine specified basis normals, hence
is proportional to the dual of the remaining one. Normalization and
outward sign recover the short normals uniquely. Thus preserving all
63 original meeting angles fixes the full Gram up to positive normal
scalings, and fixes the chamber up to isometry.

## The compact interval

Index the path from 1 to 9 in its displayed order. Then
\[
 (C^{-1})_{ij}
 =\frac{\min(i,j)(10-\max(i,j))}{10},\qquad
 \sigma=\frac2k-(C^{-1})_{55}=\frac2k-\frac52.
\]
The path is positive definite and the Schur complement of the pendant
wall is \(\sigma<0\) for \(k>4/5\). Thus \(B(k)\) has signature
\((9,1)\). The inverse restricted to the path is
\(C^{-1}+\sigma^{-1}C^{-1}_{\bullet5}C^{-1}_{5\bullet}\).
Its common diagonal at the two ends and its pairing between them are
\[
 d=\frac{9-10k}{10(1-5k/4)},\qquad
 h=\frac{1}{10(1-5k/4)},\qquad \frac hd=\frac1{9-10k}.
\]
The remaining inverse entries involving the pendant node are
\(\sigma^{-1}C^{-1}_{j5}\) and \(\sigma^{-1}\). For \(9/10<k<1\)
one has \(d>0\), \(h<-d\), and all other inverse diagonals are
strictly negative. Both endpoint rows have strictly negative
off-diagonal entries. For these last signs it suffices to substitute
\(k=1\) in the path inverse formula, since the correction term
becomes strictly more negative as \(k\) decreases in this interval.

In coordinates \(y_i=-\langle x,n_i\rangle\) for the ten basis walls,
the initial projective set is the simplex of nonnegative \(y\), with
vertex rays \(x_i=-n^i\) in the dual basis. The eight non-endpoint
rays are timelike and satisfy both additional polar inequalities
strictly. Choose their common future orientation using the positive
vector of the least eigenvalue of \(B(k)\), whose corresponding
combination of basis normals is timelike and pairs negatively with
each vertex ray. Each polar removes precisely its own spacelike
endpoint. The two polar boundaries are disjoint inside the simplex,
since the sum of their linear forms is strictly negative on each
simplex ray; at each endpoint its value is \(d+h<0\).

The new vertex on the edge from spacelike endpoint \(x_i\) toward
any other vertex \(x_j\) is represented by
\[
 x_j-\frac{\langle x_i,x_j\rangle}{d}\,x_i .
\]
Its norm is strictly negative when \(x_j\) is timelike. When \(x_j\)
is the other spacelike endpoint its norm is \(d-h^2/d<0\). Every
new vertex is future-directed since the coefficients in this
combination are positive. The polytope has eight old timelike
vertices and nine new vertices at each truncation. All 26 are finite,
so the polytope is compact.

For \(k=19/20\) the two short mirrors are at distance
\(\operatorname{arcosh}2\), while
\[
 \cos\theta_{23}=\sqrt{19/80}.
\]
All other meeting angles are 54 right angles and eight angles of
\(\pi/3\). Every Gram entry is rational before normal normalization.
The exact checker tests all 220 nine-wall subsets for projective
extreme rays, all 66 wall pairs for actual incidence, and the
Lorentz norms and orientations of all vertices.
[Compact example and full Gram](../../results/conway_single_angle_mirror_motion_20261225.json) · [Checker](../../scripts/check_conway_single_angle_mirror_motion.py)

## Other values of the motion parameter

On the connected branch through the original chamber the dual
endpoint normals are spacelike for \(k>9/10\). If \(9/10<k<1\),
the meeting angle at 2 and 3 lies strictly between \(\pi/3\)
and \(\pi/2\). If \(1<k<2\), this angle lies strictly between
\(\pi/4\) and \(\pi/3\). For \(k\ge2\) the two short walls meet with
\(\cos\theta_{15}=1/(10k-9)\in(0,1/11]\); again this angle lies
strictly between \(\pi/3\) and \(\pi/2\).

These tests concern actual ridges. For every parameter on this
branch the least eigenvalue of the irreducible matrix \(B(k)\) has
a strictly positive eigenvector. Its combination of the long normals
is a timelike vector pairing strictly negatively with every long
and short normal. Orthogonally projecting this interior vector away
from a positive-definite pair of normals gives a point strict at
every other wall, by the nonnegative inverse Gram matrix of the pair
and the nonpositive off-diagonal products. This supplies the ridge.
Consequently the one-angle family has precisely one Coxeter member,
at its original one-cusped parameter \(k=1\).
