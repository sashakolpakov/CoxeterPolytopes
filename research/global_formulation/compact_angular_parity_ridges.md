# Pairing corners on polygons with a large connected retaining diagram

**Research proposal pending review.** Consider every compact hyperbolic
Coxeter chamber of dimension nine or ten, with the same ordinary counts,
common scale and 26 free feature prices as in the
[face series](compact_angular_face_series.md). The argument uses the
actual walls at each polygon. It needs neither a diameter hypothesis
nor any restriction on the number of facets or on dihedral labels.

## Counting the pairs

Let \(M_{r,T}\) count occurrences of component \(T\) on faces of
codimension \(r\). Fix one of the types \(R\) below. A polygon retaining
\(R\) has \(n-2\) retaining walls, all in this one component. Put
\(N_R=M_{n-2,R}\). At each side, the side wall is the unique additional
wall through the edge. Call the side attached if its wall has a bond
to \(R\). Mark the two ends of every attached side.

The following table gives the possible diagrams after adding an
attached side wall, and the number \(H_R\) of marked corners across
the polygons. Write \(m_T=M_{n,T}\).

| \(n\) | \(R\) | Connected extension | \(H_R\) |
|---|---|---|---|
| 9 | \(B_7\) | \(B_8\) | \(m_{B_9}+m_{B_8}\) |
| 9 | \(D_7\) | \(D_8,E_8\) | \(m_{D_9}+m_{D_8}+m_{E_8}\) |
| 9 | \(E_7\) | \(E_8\) | \(m_{E_8}\) |
| 10 | \(D_8\) | \(D_9\) | \(m_{D_{10}}+m_{D_9}\) |

Indeed every vertex is simple with a spherical diagram. In the
finite irreducible diagrams of these ranks a connected \(B_7\) can
grow only at the simple end of the path. A \(D_k\) here has fork
arms of lengths \(1,1,k-3\). It can grow along the long arm, and
\(D_7\) can also grow to \(E_8\) with arms \(1,2,4\). The only
extension of \(E_7\), with arms \(1,2,3\), is \(E_8\).
At rank nine or ten the only connected extensions through two
added nodes in the table are \(B_9,D_9,D_{10}\). In each such
extension the two extra nodes are consecutive at the long end,
so exactly one touches \(R\). In a rank-\((n-1)\) component the
other node is isolated. Thus two attached sides cannot be consecutive.

The retained copy of each given \(R\) is unique in each contributing
vertex diagram. In particular \(E_8\) contains one \(D_7\) and one
\(E_7\), obtained by shortening different arms. These give corners of
different polygons and are counted in their respective rows. This
proves the multiplicities in the table. Equivalently these are the
[short-corner marks](compact_angular_short_corners.md) restricted
to the indicated polygon incidences.

At an unmarked corner both side walls are perpendicular to \(R\).
Thus \(R\) is a whole component of the vertex diagram, and conversely
each such component gives one unmarked corner. Put \(U_R=m_R\).
The total number of corners is \(C_R=H_R+U_R\). On each polygon
the number of marked corners is even, since they occur in disjoint
pairs. A triangle must therefore have at least one unmarked corner.
All other polygons have at least four corners. Summing gives
\[
                 4N_R\ \le\ C_R+U_R=H_R+2U_R .                 \tag{1}
\]

## Only an unmarked corner with a heavy bond need pay

Call an unmarked corner heavy when its two side walls have label
at least four. Its polygon angle is the actual dihedral angle of
these walls, since both are perpendicular to \(R\).

At a marked corner the angle is \(\pi/2\) when the additional
node outside the connected extension is isolated. In the connected
rank-\(n\) case the angle is \(\pi/4\). To see this, number the
stem of \(B_n\) or \(D_n\) from the long tip. The two released
nodes are \(1,2\). Their unit edge directions are the negatives of
the normalized duals, which in the usual orthonormal realization
are \(e_1,(e_1+e_2)/\sqrt2\) before negation. This gives the angle,
and the two released walls have a simple bond.

A triangle with no attached side has all three corners unmarked.
If none were heavy its angle sum would be at least \(\pi\).

A triangle with an attached side has just one such side and just
one unmarked corner. Suppose this corner had label two or three. A right
angle at either marked corner would already put the sum above
\(\pi\), and label two is impossible even with two angles of
\(\pi/4\). This leaves two angles of \(\pi/4\) and label three.
All three original side walls then have pairwise simple bonds.
Their unit normals sum to a null vector with nonpositive product
against every original wall normal. Its product with an interior
point is strictly negative, so it is nonzero and future pointing.
This gives an ideal point in the closure of the chamber, impossible
by compactness. This argument uses the three side walls alone, so
it also applies when \(R=B_7\) contains a double bond.

Consequently every triangle has a heavy unmarked corner. If \(Q_R\)
counts these corners on **all** the polygons, then
\[
                \boxed{\,4N_R\le H_R+U_R+Q_R\,}.                \tag{2}
\]
This implies (1) since \(Q_R\le U_R\). The proof of (2) uses the
angle calculation only for these four retaining types.

## A second comparison including pentagons

Let \(A_R\) count the marked corners with angle \(\pi/4\).
These are exactly the connected ambient components of full rank
in the corresponding row of the table. In particular \(A_{E_7}=0\).
On a polygon with \(t\) sides and \(u\) unmarked corners,
\(t-u\) is even. Thus a pentagon has at least one unmarked
corner. A quadrilateral either has at least two or is entirely
marked. In the latter case it needs at least one acute corner
by strict positivity of area. A triangle either has three unmarked
corners or has one and needs at least one acute marked corner,
since two right angles are impossible. In every case
\(t+u+2a\ge6\), where \(a\) counts the acute marked corners
on that polygon. Hence
\[
       6N_R\le H_R+2U_R+2A_R,\qquad
       6N_{E_7}\le m_{E_8}+2m_{E_7}.                            \tag{3}
\]

## Existing columns

Use `face_single_{r}_{T}` for \(M_{r,T}\). For \(Q_R\) use
\[
   Q_R=\sum_{L\in\{B_2,I_2,L_2,Z_2\}}
           \mathtt{face\_twice}_{n,\operatorname{sort}(R,L)} .
\]
Here \(B_2,I_2\) are the model codes for labels four and five,
and \(L_2,Z_2\) are the two tags for physical labels at least six
in the [component schema](compact_angular_curvature.py). Their
weights sum to one on each such bond. Use the same sorted pair
as in [the column constructor](compact_angular_face_series.py).
The two components have distinct ranks and exhaust the vertex, so
the stored pair contributes once with no factor of two. For example
the first summand for \(D_8\) is `face_twice_10_B2_D8`.

All sums can be multiplied by the ordinary common weight before
averaging. Equations (1)–(3) give linear comparisons on the existing
columns. They limit how many corners of one retaining type can be
marked. They give no lower bound on the fraction of marked vertices
in the chamber or exclusion of either dimension.
