# Additional tests on the unfinished common-wall intervals

The [initial test](compact_common_frames.md) uses the two original
\(D_9\) frames and the same diameter \(d=\cosh\Delta\), with
\(d^2\le375/2\). The [second checker](../../scripts/check_compact_common_frames_refined.py)
binds that input and starts each unfinished identification again
from its entire contact box. In either orientation let \(n_i\)
be a missing wall at \(p\), with contact vector \(b_i\) against
the walls through \(q\), and height \(h_i=-q\cdot n_i\).

## Spherical submatrices and an added normal

For any nonempty subset of the nine walls at \(q\), let \(G\)
denote its unit Gram matrix. It is positive definite. If
\(b^\top G^{-1}b=1\) for the restriction of \(b_i\) to this subset,
the added normal gives a singular positive semidefinite diagram.
Indeed the Schur complement vanishes. The old normals have
nonpositive off-diagonal products and \(G^{-1}\) is entrywise
nonnegative. The null combination with coefficient 1 on the
added wall and coefficients \(G^{-1}b\) on the others therefore
has nonpositive product with every wall. Its product with a strict
interior point is negative, so it gives an ideal direction, which
compactness excludes.

The test uses any subset on which all positive contacts are simple,
or all have order four. In these cases the squared magnitude is
\(1/4\) or \(2/4\), and the entire calculation uses rationals. An
interval lying in the enclosure of the order-four value can only
contain that value among allowed contacts. Deletions remove a whole
isolated label from the end of an interval. No rounding of a
nonsingular Gram to a singular one is used.

## Wall heights and first entering walls

The [small-height proof](compact_d9_overlap.md#at-most-one-small-height)
gives \(h_i\ge1.72\) if there are at least two positive contacts or
a contact on stems 2 through 7. The only smaller alternatives are
the first entering wall at \(q\), or one leaf contact with magnitude
at least \(\cos(\pi/5)>.809\). The second gives
\(h_i^2\ge4.5(.809)^2-1>1.39^2\). The first has just one contact,
at stem 1, of magnitude greater than one. Conversely, a wall with
just that contact is the first entering wall, since distinct
outward unit normals with the same spatial direction would have
positive product.

Write \(W=(tq+e_1)/\sqrt{1-t^2}\) for that entering wall,
\(1/\sqrt2<t\le\sqrt{79/128}\). Let \(X\) be the first projection
**at \(q\)**, computed using the opposite heights \(k\). Containment
requires \(X\le t\). If \(W\) misses \(p\) then its height
\(d(t-X)/\sqrt{1-t^2}\) exceeds one, by the same small-height proof
applied to any wall missing a marked \(D_9\) end. Consequently
\[
 X>\sqrt{79/128}-\sqrt{49/128}/d
 \quad\Longrightarrow\quad W\text{ is incident to }p.
\]
Then \(t=X\) and \(W\) must be one of the missing normals at \(p\).
Whenever the sole stem-1 contact is forced, its height also gives
\(t=h_i/\sqrt{1+h_i^2}\). For each remaining wall known to differ
from \(W\), put
\[
 Z_i=(2\sum_{j=1}^7 b_{ij}+b_{i8}+b_{i9})/\sqrt2 .
\]
The single speed \(t\) must satisfy \(t\ge Z_i/h_i\), and
\(th_i-Z_i\) belongs to the Coxeter contact spectrum multiplied
by \(\sqrt{1-t^2}\). The checker encloses both sides from the same
speed interval and tests intersection. It permits the entire range
of magnitudes above .9.

Finally a finite heavy contact \(u\) obeys
\(5h_i^2\le(d^2-5)(1-u^2)\) by the
[ridge projection](compact_d9_second_bond_gap.md#projection-onto-the-physical-ridge).
A dotted one gives \(u^2(d^2-h_i^2)\ge d^2\) from the
[foot in the chamber](compact_pair_deficit.md#the-d_7-intersection).
The two inequalities use outward bounds on \(h_i\) and \(d^2\).
All truncations in the checker use integer arithmetic in the
original grid units, with lower bounds rounded down and upper
bounds rounded up. Node and width limits retain unresolved cases.
