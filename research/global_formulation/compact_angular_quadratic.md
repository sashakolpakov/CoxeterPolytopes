# One centre and a quadratic maximum

Fix one vector \(z\) in the open cone over a compact Coxeter chamber.
Set \(F=-z\cdot{}\) and \(\delta=-z^2>0\). At a vertex let \(I\)
be its incident walls, \(G_I\) their unit Gram matrix, and
\(f=(F(n_i))_{i\in I}\). Thus \(f\) is positive. For a number
\(0\le r\le1\) write
\[
   G_I(r)=(1-r)\,\mathrm{Id}+rG_I,\qquad C_I(r)=G_I(r)^{-1}.
\]
This inverse exists and is entrywise nonnegative. The first
assertion follows by convexity of positive definiteness, and the
second by summing powers of \(r(\mathrm{Id}-G_I)\). Write \(C_I=C_I(1)\).

Choose a vertex \(p\) maximizing \(f^\top C_I(r) f\). At zero
this is the sum of squared wall heights. At one this is
\(H^2-\delta\) with \(H=F(p)\), so the maximum is a farthest
vertex. Each choice of \(r\) requires its own maximum. Other
than at \(r=1\) no comparison of the distances to different
vertices is assumed.

## Cancellation along an edge

Release \(i\in I\), let \(R=I-i\), and let \(h\) be the new wall.
Write \(u_j=-n_j\cdot n_h\) on \(I\). Set
\[
  W_i(r)=\frac{(C_I(r) f)_i}{\sqrt{C_I(r)_{ii}}},\qquad
  B_h(r)=1-r^2u_R^\top C_R(r)u_R>0 .
\]
The last inequality holds by sphericity at the new endpoint.
The increase of the quadratic from \(R\) to \(I\) is exactly
\(W_i(r)^2\), by the formula for a block inverse. At the
other end the same increase is
\((F(n_h)+r u_R^\top C_R(r)f_R)^2/B_h(r)\).
All heights and both numerators are nonnegative. Taking
square roots gives
\[
             F(n_h)+r u_R^\top C_R(r)f_R
                         \le\sqrt{B_h(r)}\,W_i(r).             \tag{1}
\]
In particular at zero this says \(F(n_h)\le f_i\), even if
\(h\) enters on several edges. In that case all these comparisons
hold for the same \(F(n_h)\).

## Linear conditions in the original coordinates

Write \(g=u^\top C_Iu-1\). At the original vertex the unit normal is
\[
       n_h=\sqrt g\,p-\sum_{j\in I}(C_Iu)_j n_j .
\]
Indeed its scalar products with the old normals determine its spatial
part, and its product with \(p\) is strictly negative. In particular
\(g>0\). Let \(x_j=f_j/H\). The whole system at the chosen vertex
uses one vector \(x\) with \(x^\top C_I x<1\). A necessary inequality
for each actual entering wall and each of its marks is
\[
 \boxed{\quad
 \sqrt g\ \le\
 u^\top C_I x-r u_R^\top C_R(r)x_R
       +\sqrt{B_h(r)}\,\frac{(C_I(r)x)_i}{\sqrt{C_I(r)_{ii}}}.
       \quad}                                                \tag{2}
\]
This is linear in the same normalized wall heights for every
edge. It can also be squared on the nonnegative orthant. To see
the sign put \(a=C_{I,ii}\), \(X_i=(C_I x)_i/\sqrt a\) and
\(A=(C_I u)_i/\sqrt a\). Then
\[
 u^\top C_I x-r u_R^\top C_R(r)x_R
   = A X_i+(1-r)u_R^\top C_R C_R(r)x_R .
\]
Here we used \(C_R-rC_R(r)=(1-r)C_R C_R(r)\).
Consequently a matrix of second moments of \(x\) also gives
a linear test, with the same moments of \(x\) shared across marks.
At \(r=1\), (2) reduces to \(X_i\ge\tanh(L_i/2)\), since
\(A^2=g+B_h(1)\), \(X_i\) is the normalized dual height and
\(\cosh L_i=A/\sqrt{B_h(1)}\).

## Disjoint exchanged walls

For a disjoint exchange one may **always set \(u_i=1\)** in (2),
keeping the retained contacts. With \(\mu=u_i\) the left side
is \(\sqrt{A^2-B_h(1)}\), and \(A\) increases with slope
\(\sqrt a\) in \(\mu\). The right side increases with slope
\(\sqrt a X_i<\sqrt a\). The derivative of the left side exceeds
\(\sqrt a\) wherever the radicand is positive. At \(\mu=1\) the
radicand is nonnegative because \(A\ge\sqrt a\ge1\) and
\(B_h(1)\le1\). Continuity thus proves the claim also at a
zero radicand. This reduction uses the single strict norm bound,
and requires no upper bound on any disjoint distance.

A further consequence is useful when the **same** disjoint
opening is tested against other inequalities. Let \(b\ge1\) be
any lower bound on \(\mu\) obtained independently. At \(b\) put
\(A_b=(C_I u)_i/\sqrt a\) and \(s_b=\sqrt{A_b^2-B_h(1)}\).
The slack of (2) there is at least
\((\mu-b)\sqrt a(1-X_i)\), by the same comparison of slopes.
In a cell with a fixed upper bound on \(X_i\) below one this
also bounds the allowed increase of \(\mu\).

Equation (2) is a necessary geometric comparison. By itself it
does not exclude a dimension. In particular the endpoint zero
may not be combined with the usual farthest argument at the same
vertex. Independent review is pending.

## A check with no meeting label above three

For this auxiliary test only, suppose that all meeting labels are
two or three. Then every exchange is disjoint, by the
[flag argument](compact_angular_uniform.md). Fix a component \(T\)
of \(I\). At a mark \(i\) in it, set \(u_i=1\), and use all
possibilities for the remaining contacts on \(T\). At most
three can be nonzero since each costs at least \(1/4\) at
the other endpoint. Every nonzero one is \(1/2\). With
\(J=T-i\), require \(u_J^\top C_J u_J<1\).

For the components \(O\) outside \(T\), put
\[
 e=x_T^\top C_T x_T,\quad
 q=u_O^\top C_Ou_O,\quad g_T=u_T^\top C_Tu_T-1\ge0.
\]
Use \(k\le1\) bounding the largest eigenvalue of
\((1-r)C_D(r)\) on every component of available rank in \(O\).
Such a bound follows from the positive row ratios used for
[component energies](compact_angular_perspective.md).
One itself is valid since \(G_D(r)\succeq(1-r)\mathrm{Id}\).
Use zero if the outside is empty. The two inverse matrices
commute. Thus
\[
 (1-r)u_O^\top C_O C_O(r)x_O\le k\sqrt{q(1-e)} .
\]
Ignore the outside contacts in \(B_h(r)\), which can only
increase the upper bound in (2). Denote by \(v x_T\) its
remaining right side. It follows that
\[
  v x_T\ge \sqrt{g_T+q}-k\sqrt{q(1-e)}
      \ge \sqrt{g_T}\sqrt{1-k^2(1-e)} .
\]
The last step is Cauchy's inequality on two coordinates.
Rescale \(x_T\) by dividing by \(\sqrt{1-k^2(1-e)}\), which
is positive since \(e>0\). The vector \(y\) so obtained has
\(y^\top C_Ty\le1\), and \(v y\ge\sqrt{g_T}\). The vector
\(v\) can be increased coordinatewise because \(y\ge0\).

For any fixed row \(w\), let \(A=vG_Tv^\top,\ B=vG_Tw^\top,\ D=wG_Tw^\top\).
If \(A<g_T\) the contact cannot occur. When \(B>0\) and
\(B^2>D(A-g_T)\), projection on the line of \(v\) and
Cauchy on the perpendicular give
\[
        w y\ge\frac{B\sqrt{g_T}-
             \sqrt{(AD-B^2)(A-g_T)}}{A}.
\]
Indeed the projected bound increases with \(v y\ge0\).
Otherwise use zero for the nonnegative rows \(w\) considered
here. Take the minimum \(a_i\) for each fixed \(w_i\) over
all contacts. For any nonnegative coefficients \(\ell_i\),
\[
 y^\top C_Ty \ge
 P=\frac{(\sum_i\ell_i a_i)^2}
         {\|\sum_i\ell_i w_i\|_{G_T}^2},\qquad
 e \ge \frac{P(1-k^2)}{1-Pk^2}\quad(P<1).
\]
If \(P\ge1\) and \(k<1\), or if \(P>1\), the component is
impossible. Sum the component estimates by the
[rank recurrence](compact_angular_profile.md). The charges at
the same \(r\) can be summed. The comparison before dividing by
the norm is a linear constraint validated at all openings, and
no optimality of the proposed coefficients is used. Only a
complete sum at least one could exclude the simply laced case.
A zero charge on isolated directions is allowed by this test.

The [checker](../../scripts/check_compact_angular_quadratic.py)
compares (1), (2) and the cancellation identities at all maxima
of several quadratic forms on the eight-dimensional example.
The separate component test keeps its stated restriction on
labels. Neither test uses an optimization solver.
