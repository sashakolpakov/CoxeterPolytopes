# Packing the sides of the polygon retained by \(E_7\)

Let \(p,q\) be a marked diameter pair in a compact Coxeter nine-polytope,
with \(E_8+A_1\) at \(p\). Write \(K\) for the length of its \(E_8\)
edge, \(n,n'\) for the two singleton normals, and \(N\) for the long tip
of \(E_8\). The seven old walls other than \(N,n\) form \(J=E_7\).
They retain a compact polygon \(B\). Three sides come from \(n,N,n'\).
Call the other sides exterior. Let \(h\) count **all** exterior sides
whose original wall is perpendicular to \(J\).

Write \(r=\operatorname{sech} d(p,q)\), \(F(Z)=-rq\cdot Z\) and
\(d=-U_4\) for the unit inward long-tip direction in
[component numbering](compact_e8_opening_rows.md).
Use \(X_4=-F(d)\), \(X_9=F(n)\), and \(a=\sqrt{1-X_9^2}\).
The [marked wall bound](compact_surviving_openings.md) and its
[diameter specialization](compact_diameter_pair.md) give
\(0\le F(T)\le c=21/50\) on every original unit wall.

Then \(h\ge1\). If \(h\ge2\), put \(v=\operatorname{sech}(K/(h-1))\).
The same height functional on all these sides gives

\[
            X_4\ \ge\ a\sqrt{(1+v)/2}-c\sqrt{1-v}.                  \tag{1}
\]

In particular if (1) fails at \(h=2\) then \(B\) has at most six
sides. There is a more specific conclusion on the region
\(X_4\le4/5,\ X_9\le11/100\). The polygon must be a quadrilateral
whose one exterior wall closes the long tip at both ends. Its only
nonzero singleton contact is a simple bond, and its contact to \(N\)
is dotted with magnitude strictly between \(\sqrt6/2\) and
\(\sqrt{10}/2\).

## All sides on one interval

Each exterior side has a unique original wall \(T\) by simplicity.
Conversely an original wall outside \(E_8,n,n'\) contributes such a
side exactly when \(J+T\) is spherical. For sufficiency, projecting a
strict interior point off the eight normals adds a nonnegative
combination of them by inverse positivity. The projection remains
future timelike and satisfies all other wall inequalities strictly.
Normalizing it gives a point in the relative interior of the side.
Necessity follows from sphericity at an incident vertex.

By the [spherical extensions of \(E_7\)](compact_e8_first_masks.md),
an exterior side is of type \(P\) when perpendicular to \(J\), or type
\(A\) when it attaches by a simple bond to make \(E_8\).
Two consecutive \(A\)'s are impossible. Indeed an \(E_8\) component at
a vertex has every remaining node perpendicular to it. An \(A\) at
either end of the exterior path must likewise be perpendicular to the
incident singleton. A lone \(A\) would be perpendicular to both
singletons, impossible by the [two-end formulas](compact_e8_two_end.md).
There is an exterior side since \(n,n'\) are disjoint. This proves
\(h\ge1\). For \(h=1\) the only possible paths, from \(n\) to \(n'\),
are
\[
                    P,\qquad AP,\qquad PA,\qquad APA .
\]

Write \(Y(u)=\cosh u\,p-\sinh u\,n\), \(0\le u\le K\), for the
physical \(E_8\) edge. For a wall \(T\) let \(D_T\) be its squared
\(E_8\) projection minus one. Its projection off \(E_8\) is
\(\sqrt{D_T}\,Y(u_T)\), where \(D_T>0\) and \(0\le u_T\le K\)
by the [exterior projection argument](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8).
Explicitly,
\[
 -n\cdot T=\sqrt{D_T}\sinh u_T,\qquad
 -n'\cdot T=\sqrt{D_T}\sinh(K-u_T).
\]
The projection off \(J\) has positive norm \(\lambda_T\), equal
to \(1\) for \(P\) and \(1/2\) for \(A\). Indeed the attached
node of \(J\) has inverse diagonal 3, so that the removed square is
\(3/4\). Its normalization \(\bar T\) is
\[
 \bar T=\sinh L_T\,Y(u_T)+\cosh L_T\,d,\qquad
 \sinh L_T=\sqrt{D_T}/\lambda_T .
\]
The coefficient of \(d\) is positive by inverse positivity on \(E_8\)
and the nonempty contact of \(T\) to it.

For any two such walls \(T,V\), the two projections before normalization
have product \(T\cdot V-\beta_T^\mathsf{T}G_J^{-1}\beta_V\),
where \(\beta_T=(-e\cdot T)_{e\in J}\) and \(G_J\) is the unit
Gram matrix. This is nonpositive when \(T\ne V\).
Define \(R_T>0\) by \(\sinh R_T=1/\sinh L_T\), so
\(\cosh R_T=\coth L_T\). The product inequality becomes
\[
            \cosh(u_T-u_V)\ \ge\ \cosh R_T\cosh R_V .              \tag{2}
\]
This applies to nonconsecutive sides and to walls missing every old
edge at \(p\). In particular all the \(u_T\) are distinct.

## Combining the two heights

Put \(\tau=\operatorname{arctanh} X_9\). Then
\(F(Y(u))=a\cosh(u-\tau)\). For a \(P\) wall, \(\bar T=T\) and
the height cap divided by \(\sinh L_T\) gives
\[
             a\cosh(u_T-\tau)
               \le X_4\cosh R_T+c\sinh R_T .                       \tag{3}
\]
Take two \(P\)'s a distance \(\delta=|u_T-u_V|\) apart in the
interval. Divide (3) by \(\cosh R_T\), and similarly for \(V\).
The mean of the left sides is at least
\[
 \frac{a\cosh(\delta/2)}{\sqrt{\cosh R_T\cosh R_V}}
          \ \ge\ a\sqrt{(1+\operatorname{sech}\delta)/2}
\]
by AM–GM, the product formula for the two hyperbolic cosines about
their common midpoint, and (2). The mean of \(\tanh R_T,\tanh R_V\)
is at most their root mean square, which is at most
\(\sqrt{1-\operatorname{sech}\delta}\) by AM–GM on the squared
secants and (2). This proves (1) with \(v=\operatorname{sech}\delta\).
Among \(h\) points in \([0,K]\) at least two are separated by at most
\(K/(h-1)\). The lower bound increases with \(v\), proving (1).

In the path \(APA\) the first and last centers are \(0,K\) by the
singleton orthogonalities. Applying (2) to the middle \(P\) and
the nearer \(A\) gives \(R_P<K/2\). Hence (3) implies the additional
strict inequality
\[
                X_4>a\operatorname{sech}(K/2)-c\tanh(K/2).
\]

## A restriction on every pair of exterior facets

The same argument also applies to all original facets outside
\(E_8,n,n'\), including those disjoint from \(B\). For such a wall
write
\[
 T=\sqrt{D_T}\,Y(u_T)+\sqrt{1+D_T}\,g_T,\qquad
 \rho_T=-F(g_T),\qquad
 \sinh S_T=1/\sqrt{D_T}.
\]
Here \(g_T\) is a unit vector in the entire \(E_8\) span.
For a \(P\) wall one has \(g_T=d,\ \rho_T=X_4,\ S_T=R_T\).
At every other wall this calculation uses its full spatial projection.
Each \(\rho_T\) is nonnegative by inverse positivity and the signs of
the contacts with the eight old walls.

Take distinct \(T,V\), with \(k=g_T\cdot g_V>0\) by the positive
inverse of the connected \(E_8\) Gram. Acuteness and the two individual
unit height bounds give
\[
 \begin{split}
 k\cosh S_T\cosh S_V&\le\cosh\delta,\qquad
      \delta=|u_T-u_V|,\\
 \frac{a\cosh(u_T-\tau)}{\cosh S_T}&\le\rho_T+c\tanh S_T,
 \end{split}
\]
and the same inequality with \(V\) in place of \(T\). Taking the mean
as above yields
\[
 \frac{\rho_T+\rho_V}{2}
   \ge a\sqrt{\frac{k(1+\operatorname{sech}\delta)}2}
              -c\sqrt{1-k\operatorname{sech}\delta}.                \tag{5}
\]
Consequently, if \(l\ge2\) exterior facets have pairwise directional
products at least \(k_0>0\) and all have \(\rho_T\le z\), then \(z\)
is at least the right side of (5) with \(k=k_0,\ \delta=K/(l-1)\).
This follows by choosing a closest pair of the \(l\) centers on the
same interval. Coincident centers are allowed here.

For instance if \(X_9\le11/100\), at most one facet in any group with
pairwise products at least \(49/50\) can have \(\rho_T\le 22/25\).
Indeed \(a>.993\), \(\operatorname{sech} K>40/41\), so the positive
term in (5) exceeds \(.993\cdot.983\) and the subtracted term is
less than \(.42\cdot.210\). This restriction uses no information about
which edges, if any, meet the facets.

## A test for any attached side and a forced quadrilateral

For any side, the point
\[
 Z_T=\cosh L_T\,Y(u_T)+\sinh L_T\,d
     =\operatorname{sech}L_T\,Y(u_T)+\tanh L_T\,\bar T
\]
belongs to the chamber. It is future unit timelike, perpendicular to
\(J,T\), and the second expression has nonpositive product with
every other original wall. In fact \(\bar T\) is a positive multiple
of \(T\) plus a nonnegative combination of \(J\). Thus \(F(Z_T)\le1\)
by diametrality. With \(C_T=\cosh L_T\) this implies
\[
                  X_4\ge\frac{a C_T-1}{\sqrt{C_T^2-1}} .            \tag{4}
\]
For an attached side, \(\gamma=-N\cdot T\ge1/\sqrt2\).
The affine tree and affine triangle excluding \(0,1/2\) use just
\(E_8,T\), as in the [long-tip mask proof](compact_e8_first_masks.md).
The same old inverse entries \(4,6\) give
\(C_T=(2\gamma+3/2)/\lambda_T=4\gamma+3\ge3+2\sqrt2\).
The right side of (4) increases with \(C_T>1\), since its derivative
has numerator \(C_T-a\).

Suppose \(X_4\le4/5,\ X_9\le11/100\). Then \(a>993/1000\) and
\(\tanh(K/2)\le X_9\) by the distance comparison at \(Y(K)\).
Thus \(\cosh K<1.025\), \(\sinh K<.223\).
For an attached side (4) would give
\(X_4>a-1/(3+2\sqrt2)>4/5\). Two perpendicular sides would give
\(v>40/41\) in (1), also impossible. The one remaining \(P\) is
adjacent to both singleton sides in the polygon and closes both
long-tip edges.

For this wall the two singleton contacts are finite and at least
one is positive. If both are positive, each is at least \(1/2\),
so \(\sinh R_P\le2\sinh(K/2)\). If either is at least \(1/\sqrt2\),
then \(\sinh R_P\le\sqrt2\sinh K\). In both cases
\(\sinh R_P<.316\), contradicting
\[
 .993<a\le (4/5)\sqrt{1+.316^2}+.42\cdot.316<.993
\]
from (3). The only possibility left is a single contact \(1/2\).
Now \(\sinh R_P=2\sinh K\) and (3) similarly excludes
\(\sinh R_P\le1/3\). Hence
\[
        5<D_P=1/(4\sinh^2 K)<9,\qquad
        -N\cdot P=\sqrt{1+D_P}/2.
\]
Here \(P\) in the last product denotes the original unit wall normal.
This proves the stated restriction, without asserting that a chamber
realizes this quadrilateral.

## A gap for every other exterior wall

Keep \(X_4\le4/5,\ X_9\le11/100\), and denote the forced wall by
\(W\), with \(D_*=D_W=1/(4\sinh^2 K)\). Every wall \(T\) outside
\(E_8,n,n'\) satisfies
\[
                    D_T=D_*\quad\text{or}\quad D_T\ge2D_* .
\]
Indeed one singleton contact at least \(1/\sqrt2\) suffices for the
second alternative. With two positive contacts the smaller of the two
distances \(u_T,K-u_T\) is at most \(K/2\), giving
\(D_T\ge1/(4\sinh^2(K/2))>4D_*\). One simple contact with the other
zero gives the first alternative, with center \(0\) or \(K\).

At \(D_T=D_*\) the only possibilities are **\(W\) and at most one
other wall, contacting \(E_8\) solely at its middle tip**. To see
this let \(\beta_i\) be the eight contact magnitudes of \(T\) and
let \(C\) be the inverse unit Gram. Then
\[
 6<M=\beta^{\mathsf T}C\beta=1+D_*<10 .
\]
Some \(\beta_i\ge1/\sqrt2\) by the
[simply laced obstruction](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8).
In component order \(0,\ldots,7\) the needed inverse entries are
\[
\begin{array}{c|rrrrrrrr}
 &0&1&2&3&4&5&6&7\\ \hline
 C_{ii}&60&40&24&12&4&28&8&16\\
 C_{4i}&12&10&8&6&4&8&4&6\\
 C_{6i}&20&16&12&8&4&14&8&10
\end{array}
\]
All off-diagonal entries avoiding node 4 are at least eight.
For direct verification, the central inverse entry is 60, and a node
at position \(j\) on an arm of length \(l\) has multiplier
\((l+1-j)/(l+1)\), with multiplier one at the center. The inverse
entry is 60 times the two multipliers, plus
\(2\min(i,j)(l+1-\max(i,j))/(l+1)\) for positions \(i,j\) on the
same arm. This follows by eliminating the three paths.

Two contacts off node 4 already cost at least
\((8+12+2\cdot8)/4=9\) before including the heavy bond.
If one of them is heavy its diagonal increases that cost by at least
two. Otherwise the additional heavy node costs at least two.
Thus at most one contact occurs off 4. A contact only at 4 gives
the unique \(P\) side \(W\).

For \(T\ne W\) at the first level the full product with \(W\) gives
\[
  -W\cdot T=D_*-\sqrt M\,(C\beta)_4/2+e,\qquad
  e=0\quad\text{or}\quad e=\frac{1/4}{\sqrt{1+1/(4D_*)}+1}
                                  \in(.12,.125).
\]
These are the two possible separations of the centers. The second
case follows from \(D_*(\cosh K-1)\).

* For a sole contact off 4 the diagonal leaves only \(3,6,7\).
  At 7 the only possible magnitude is \(1/\sqrt2\). This is affine
  on \(T,7,0,1,5\), with positive null vector
  \((1/\sqrt2,1,1,1/2,1/2)\). At 3 we have
  \(M=12\beta_3^2>6\), so \(\beta_3\ge\cos(\pi/5)\) and \(M>7.85\).
  Then \(-W\cdot T=(1-\sqrt3/2)M-1+e\) lies strictly between
  zero and \(1/2\).
* If 4 and one other node occur, the other must be \(3,6,7\)
  by the diagonal and cross terms. At 7 even the smaller assignment
  of a heavy bond and a simple bond costs \(2+4+3\sqrt2>10\).
  At 3 a heavy contact costs at least \(1+6+3\sqrt2>10\).
  A simple contact there makes \(T\) an attached side, already
  excluded. A simple contact at 6 gives a zero Schur complement on
  \(J+T\) since \((8-4^2/4)/4=1\), excluded by compactness.
  If 6 is heavy and 4 also heavy the cost is at least ten.
  This leaves \(\beta_4=1/2\), \(\beta_6=b\), where
  \(M=1+8b^2+4b<10\) forces \(b=1/\sqrt2\) or \(\cos(\pi/5)\).
  The quantity \(M-1-\sqrt M(1+2b)\) lies in \((.05,.09)\) or
  \((.40,.43)\), respectively, by substitution using
  \(1.4142<\sqrt2<1.4143,\ 2.2360<\sqrt5<2.2361\).
  Adding either possible \(e\) misses the Coxeter spectrum in both
  cases.

Two walls contacting solely 6 at this level would have identical
spatial projections and hence product at least
\(M-D_*\cosh K>1-.125>0\), also impossible. For this sole possible
extra wall \(\beta_6^2=M/8>3/4\). Deleting any of
\(i=0,1,2,3,7\) leaves inverse diagonal
\(8-C_{6i}^2/C_{ii}\ge4/3\) at 6, so the replacement cannot be
spherical. The wall \(W\) cannot close any of those edges either
since it is disjoint from \(N\). Consequently the closers on all
five axes at **both** ends have \(D_T\ge2D_*>10\). Their edge
lengths have hyperbolic sine greater than \(\sqrt{10}\), since
the distance to the closing hyperplane already has hyperbolic sine
at least \(\sqrt{D_T}\).

## Relation to the existing calculations

The [two-end comparison](compact_e8_two_end.md) uses the same
single interval and compares the two actual endpoint closers.
The [strip comparison](compact_angular_strip_transfer.md#an-e_8-with-all-its-exterior-directions)
handles two matching \(E_8\) continuations in an aggregate over
vertices. The [polygon height method](compact_walls/projections.md#seeing-the-polygon-from-its-projected-centre)
uses the projected centre and the unit height cap at perpendicular
sides. Here (1) combines the cap with the separation of every pair
of perpendicular exterior sides on one fixed edge, including those
which do not occur at either endpoint. The argument is conditional
on the cited marked height estimate and awaits independent review.
It changes no registered model or accepted dimension bound.
