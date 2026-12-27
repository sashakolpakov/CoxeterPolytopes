# Keeping the same coordinate sum on both sides

Here is a stronger form of the [face inequality](nearest_face.md).
It excludes the [residual example](nearest_residual.md) even though
that example passes the separate lower bounds on every face in scope.

## An interval and two linear tests

In the notation of the face inequality put
\[
 L=d_J^\top\ell,\quad L_0=\alpha P,\quad
 L_1=\sqrt{d_J^\top C_{JJ}^{-1}d_J}.
\]
The face contains the guaranteed point with \(L=L_0>0\).
Take a vertex maximizing \(L\) on that face. It exists by finite
volume and the finite or ideal vertex description. At this vertex
\(L_0\le L\le L_1\), the latter bound by Cauchy–Schwarz and
\(\ell^\top C_{JJ}\ell\le1\). Any weaker positive lower bound or
larger upper bound also suffices.

Use the comparison at this **same** vertex. As before, every
positive \(\ell_i\) is at least \(F(q-w)\), so
\[
                 1\ge F(q-w)L .
\]
Take \(B=F(q)\) and an upper bound \(a\ge0\) on every
\(F(\omega_i)/d_i\), \(i\in J\). Then \(F(w)\le aL\).
Consequently \(1\ge BL-aL^2\). The right side is concave on the
interval. At least one of the following linear inequalities must hold
when the endpoints are fixed.
\[
                  B\le 1/L_0+aL_0,\qquad
                  B\le 1/L_1+aL_1 .                         \tag{18}
\]
These are alternatives. Requiring both would incorrectly strengthen
the condition. For a fixed upper bound on \(a\) one can simply use
the larger right side. More generally use a common constant lower
bound on \(L_0\) and upper bound on \(L_1\) throughout the alternative
under consideration. No quadratic variables are needed in the LP.
Another valid version uses \(F(w)\le c+aL\) and replaces \(B\) by
\(B-c\). For instance one can project the functional onto the
direction representing \(L\) and bound the residual by its norm.

## One face suffices in the example

Use a corner with both \(c\) and \(g_i\) incident, represented by
\(q=(p-sf-t f_i)/\sqrt{1-s^2-t^2}\). Take any 16 of the unchanged
singleton directions. Throughout this face,
\[
    L=\sum w_j,\qquad F(q-w)=B-\tfrac{63}{800}L,\qquad
    B=\frac{(3/8)(1-s/4-21t/100)}{\sqrt{1-s^2-t^2}}
        >57/100 .
\]
The point with all 16 coordinates \(1/5\) is guaranteed.
Indeed use \(h=57/100\) in the proof of the face inequality.
Here \(u=\mathbf1\) is feasible, \(P=16\), and
\(1/5\le h/(2(1+h^2))\),
\(16/25\le1/(1+h^2)\). These comparisons check every possible
additional wall via its minimum slack and contacts. Thus we may
take \(L_0=16/5\), \(L_1=4\).
The two right sides in (18) are
\[
       5/16+(63/800)(16/5)=1129/2000,\qquad
       1/4+(63/800)4=113/200 .
\]
Both are below \(57/100\), a contradiction. Equivalently all
vertices have coordinate sum strictly less than \(16/5\), while a
guaranteed point in their convex hull has that sum.

The [check](../../scripts/check_nearest_interval.py) uses rational
enclosures. This excludes any finite-volume completion preserving
the displayed mark and center. A change of center changes both
\(B\) and \(a\). The argument supplies a new row for the general
problem but does not by itself cover the remaining disconnected
marks.
