# A distance constraint after projecting off other walls

Fix an interior point and a farthest vertex with the
[projection notation](compact_projection.md). For now put
\(E=|x|^2\), \(F(Y)=-(p-x)\cdot Y\). Every feasible unit point
has \(F\le1\), and the distances \(F(c)\) on actual outward
normals are strictly positive. We need no assumption on the
diameter or on the number of walls.

Take any set of distinct walls with positive definite Gram
matrix \(G\), with normals \(d_i\). Let \(f\) be another wall
and write
\[
       g_i=-f\cdot d_i,\qquad a=G^{-1}g,\qquad
       D=f+\sum_i a_i d_i,\qquad h=f^2-g^t a .
\]
One can use arbitrary positive scales on the normals. Then
\(a\ge0\), \(D\) is perpendicular to every \(d_i\) and
\(D^2=D\cdot f=h\). Write \(b_i=F(d_i)\).
The comparison is
\[
 \begin{aligned}
 h>0 &\implies b^tG^{-1}b+F(D)^2/h\le E,\\
 h<0 &\implies F(D)^2\le -h.
 \end{aligned}                                             \tag{1}
\]
The zero case is impossible. In both cases the same distance sum
\(F(D)=F(f)+a^t b\) occurs, including every use of any given wall.

For \(h>0\), the full Gram matrix on these walls and \(f\)
is positive definite by Schur complementation. Project \(p-x\)
perpendicularly off all of them. Equivalently, first add
\(\sum_i(G^{-1}b)_i d_i\), then \(F(D)D/h\). The added
coefficients are nonnegative. Products with all these walls
vanish, and the inequalities on *every other wall* follow by
acuteness. The projected vector is future timelike, with negative
square and \(F\)-value both equal to
\(1-E+b^tG^{-1}b+F(D)^2/h\). Normalize and use \(F\le1\).

For \(h\le0\), \(D\) itself satisfies the wall inequalities.
It annihilates each \(d_i\), has product \(h\le0\) with \(f\),
and all other products are nonpositive by acuteness. It is nonzero
and future pointing since \(F(D)>0\). The null case would give
a point at infinity. In the timelike case normalize to obtain
the second inequality.

The same argument applies after projecting all the normals off
a common retained set of old walls. Each projected normal is the
original one plus a nonnegative combination of the retained normals.
It has the original products with other vectors perpendicular to
the retained set. Products between distinct projected normals
are nonpositive. One may first clear every old component outside
the one under study. This changes \(p-x\) to \(p-x_D\) in the
orthogonal complement and permits using the component cap \(e_D\)
in place of \(E\), since all points compared lie in the retained
face. The argument works even when the projected face is not
Coxeter.

## A small SDP and the corresponding linear test

If \(E\le u\), \(l\le h\le r\), define
\(B=\max(0,ur,-l)\). For any componentwise lower enclosure
\(0\le a^-\le a\), put \(m=F(f)+(a^-)^tb\).
In particular
\[
       \begin{pmatrix}B&m\\m&1\end{pmatrix}\succeq0,
       \qquad m\le\sqrt B .                                 \tag{2}
\]
The linear upper bound is exact for a fixed \(B\) since \(m\)
is nonnegative. Taking expectations before the square root
gives a valid matrix constraint on moments. On a region with
\(h>0\) the first line of (1) permits keeping the contributions
of the other walls as well.

For one or two held normals the
[local inequalities](../../scripts/compact_residual_rows.py) use
(2) with closed interval bounds. Increasing any entry of the
nonnegative vector of contacts or decreasing any entry of
the held Gram matrix increases the solution \(a\), as long as
the smaller matrix remains positive definite. This follows by
multiplication by its nonnegative inverse. With two held
normals use the two endpoint matrices, checking their positive
determinants. If the test is inconclusive the row can be omitted.
All normals in the calculation are actual walls of the same
chamber. A row involving two or three opposite walls is used
only when a common opposite among them has been ruled out.
