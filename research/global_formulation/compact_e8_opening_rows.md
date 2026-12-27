# The transverse parts of all eight openings at \(E_8+A_1\)

Keep the same marked vertex, centre and wall measures as in the
[surviving-opening SDP](compact_surviving_openings.md). Use the component
numbering of the [parent Gram matrices](data.py). The branch is zero,
the four-node arm is 1 through 4, the two-node arm is 5 and 6, and
the one-node arm is 7. Thus the long tip is component axis 4 and
frame axis 0. The singleton normal is denoted by \(n\).

For every component axis \(i\), write \(U_i\) for its unit dual,
\(t_i=\tanh L_i\), \(r_i=\operatorname{sech}L_i\), and
\(\ell_iw_i=t_i p-U_i-R_i\), with \(R_i\perp U_i\).
Let \(s=\tanh L_{A_1}\). The wall opposite the singleton has unit
normal \(v=\sinh(L_{A_1})p-\cosh(L_{A_1})n\). It is distinct
from \(w_i\), since it closes only the singleton edge. The latter
fact follows also by projecting this pure singleton wall along
every old \(E_8\) dual, where its slope vanishes. If
\(b=-w_i\cdot n\), then acuteness with \(v\) gives

\[
                 0\le \ell_i b\le t_i s\le s .                 \tag{1}
\]

## A common time floor and two transverse-square bounds

The [E8 normal displacement proof](compact_walls/joint_returns.md)
gives \(K\ge\varphi^2\), \(\varphi=(1+\sqrt5)/2\), for the
squared \(E_8\) projection of every exterior wall contacting that
component. Each \(w_i\) does contact it. Otherwise its normal lies
in the Lorentz plane of the \(E_8\) edge. Project a point of its
facet onto that plane and normalize. The point remains in the chamber
by inverse positivity at the spherical walls and acuteness with
every other wall. It is still on \(w_i\), so this wall meets the
physical edge. The only end walls are \(n,v\), neither of which is
\(w_i\). Equivalently, the pure opposite \(v\) has no slope along
any of the eight \(E_8\) axes.

Put \(d=R_i\cdot n=\ell_i b\). Orthogonality to \(U_i\) gives
\(K\ell_i^2=1+|R_i|^2-d^2\) and \(\ell_i^2=1-t_i^2+|R_i|^2\).
Dropping the nonnegative square from the resulting upper bound yields

\[
 t_i^2\ge1/\varphi,\qquad |R_i|^2\le\varphi t_i^2-1,
 \qquad \ell_i^2\le (\varphi-1)t_i^2.
\]

The distance observation \(z_i=t_i/\sqrt{t_i^2+\ell_i^2}\) is thus
at least \(1/\sqrt\varphi\). There is also a bound from the length
of the singleton edge. At least one of \(b=-w_i\cdot n\),
\(b'=-w_i\cdot v\) is positive. If both were zero, \(w_i\) would
lie in the positive span space of \(E_8\); its coefficients in the
old normal basis would all be nonpositive by inverse positivity and
its contacts. Such a nonzero vector has positive product with a
strict interior point. Every positive contact here is at least
\(1/2\). Direct product with \(v\) gives
\(t_i s=\ell_i(b+\sqrt{1-s^2}\,b')\), hence
\((1-s^2)\ell_i^2\le 4s^2t_i^2\). Combining both bounds yields

\[
 \ell_i^2\le(3+\varphi)t_i^2s^2\le(3+\varphi)s^2,
 \qquad t_i^2\ge(1-s^2)/(1+3s^2).
\]

The second inequality uses \(1-t_i^2\le\ell_i^2\).
Tangent lines to the convex function \((1-x)/(1+3x)\) give the
linear comparisons between the two observed squared times. The
individual first-moment scale bounds follow by taking square roots
before integration. The regression uses the full \(E_8\) projection
at both actual example maxima and verifies the short-edge estimate
against the original walls with a nonzero end contact.

## The long tip

Deleting axis 4 from \(E_8\) leaves \(E_7\). In a spherical vertex
the only possible connected addition to \(E_7\) is one simple bond
at the tip of its three-node arm to produce \(E_8\). This is old
node 3. The \(E_7\) inverse unit Gram diagonal at this node is 3.
For example \(E_6\) obtained by deleting that node has determinant
\(3/2^6\), and \(E_7\) has determinant \(2/2^7\), giving this
cofactor ratio. Thus the squared projection of \(w_i\) onto the
retained \(E_7\) is \(3/4\) when a contact occurs. In that case it
is orthogonal to \(n\), since \(E_8\) has no connected spherical
extension. The retained projection of \(\ell_i w_i\) is \(-R_i\)
and \(\ell_i^2=r_i^2+|R_i|^2\), hence \(\ell_i=2r_i\) and
\(|R_i|^2=3r_i^2\). Without an \(E_7\) contact the transverse
vector is \(\ell_i b n\), so (1) applies directly. In particular

\[
              |R_4|^2\le3r_4^2+s^2,\qquad
                   \ell_4\le2r_4+s .
\]

There is also a restriction on all seven products \(R_4\cdot U_j\).
Put \(C=G_{E_8}^{-1}\), \(D=G_{E_7}^{-1}\), \(d_j=\sqrt{C_{jj}}\).
On the connected extension \(R_4=r_4\sum_{j\ne4} D_{j3}n_j\),
so these seven products equal \(r_4D_{j3}/d_j\). On every other
extension they all vanish. Consequently the seven integrated products
are proportional to \((D_{j3}/d_j)_{j\ne4}\) with common factor
between zero and \(\int r_4\). The code bounds these ratios in both
directions using rational enclosures and the nonnegative observations.

## The complete extension at each axis

After deleting an arbitrary \(i\), the retained walls have the full
diagram \((E_8-i)+A_1\). The component containing \(w_i\) at the
other endpoint determines the following alternatives.

* If it is a singleton, \(R_i=0\).
* If it is dihedral, its other node must be an isolated node of the
  retaining diagram. For the separate physical singleton use (1).
  For an isolated old \(E_8\) node \(j\) one has \(R_i=a n_j\),
  \(a\ge0\). That node was adjacent to \(i\) by a simple bond,
  so \(0\le-\ell_i w_i\cdot n_i=1/d_i-a/2\). Also
  \(a=d_j(R_i\cdot U_j)\). This treats every finite dihedral label
  without truncation.
* In rank at least three, let \(Q_i\) bound the inverse unit Gram
  diagonal at the entering node over every possible finite component.
  Schur complementation off the retained normals gives
  \(\ell_i^2\le Q_i r_i^2\) and \(|R_i|^2\le(Q_i-1)r_i^2\).

To find \(Q_i\), the [generator](compact_e8_opening_rows.py) takes every
connected spherical type of ranks three through nine, and every choice
of its distinguished node. Deleting that node must remove each
multiple bond and leave a submultiset of the retaining components.
Simple trees are identified by the least of their rooted encodings.
All components outside the one containing \(w_i\) stay in the
retained diagram. Thus every actual extension contributes a tested
diagonal, including when \(w_i\) connects several old components.
Inverse enclosures follow from inverse positivity and increasing the
off-diagonal contact magnitudes. For \(B_r\) the standard prefix
roots give diagonals \(2(j+1)\) at zero-based \(j<r-1\) and
\(r\) at \(r-1\). The maximal diagonals at the three tips 4, 6, 7
are respectively 4, 8, 16.

Use the three alternatives in the same moments. With \(J_i\) the
isolated nodes of \(E_8-i\), one obtains

\[
 \begin{split}
 |R_i|^2&\le (Q_i-1)r_i^2+s^2+
                  \sum_{j\in J_i}(2d_j/d_i)(R_i\cdot U_j),\\
 \ell_i&\le \sqrt{Q_i}\,r_i+s+\sum_{j\in J_i}d_j(R_i\cdot U_j).
 \end{split}
\]

If \(J_i\) is nonempty, its summed terms can alternatively be
bounded by \(4/d_i^2\) and \(2/d_i\), respectively. For any
\(k\ne i\) outside \(J_i\), both kinds of dihedral transverse vector
have zero inner product with \(U_k\). Otherwise resolving \(U_k\)
perpendicular to \(U_i\) gives
\(R_i\cdot U_k\le\sqrt{(Q_i-1)(1-(U_i\cdot U_k)^2)}\,r_i\).
All terms refer to the original marked occurrence. The stored \(E_8\)
and singleton masses agree, \(\int r_i=m-2Y_i\), and the old
time-product entry gives \(\int r_i^2=m-\int t_i^2\).

The local control computes the actual edge length, wall scale and
transverse square from the full eight-dimensional example at both
marked \(E_8\) vertices. It checks all eight deletion types at each
vertex and the long-tip equality. Independently, it checks (1) against
every other original wall for each actual edge whose two end walls
are both perpendicular to its retaining walls. The example supplies
these local comparisons without a dimension-nine realization.
