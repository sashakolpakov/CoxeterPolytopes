# Displacement from the \(E_6\) cube excludes all three patterns

Assume the low-height region \(X_4\le4/5,\ X_9\le11/100\) at the
marked \(E_8+A_1\) diameter end. Under the inputs of the
[quadrilateral argument](compact_e7_side_packing.md), **at least
one of the two continuations at \(W\) attaches to the retained \(E_6\)**.
Indeed, otherwise the [two-corner argument](compact_e6_two_corners.md)
forces the retained three-face to be a cube. We exclude each of its
[three contact patterns](compact_e6_cube_contacts.md) below. No new
radius estimate for a projected face is needed.

## One direction above every point of the top

Write \(S\) for the six defining normals of the cube. They form
\(E_6\) with central node 0, two arms of length two and one of
length one. Use the old component indices and the inverse unit Gram
\(H=G_S^{-1}\). Let \(v\) be the unit inward dual of the central
node within \(S\). We claim that at **every** unit point \(y\)
of the cube on \(T\), the point
\[
             Z=\frac{y+t v}{\sqrt{1-t^2}},\qquad t=\sqrt{41/50}
                                                                    \tag{1}
\]
belongs to the original nine-chamber. Here \(T\) is the side of
the cube opposite \(M\). We check all original wall inequalities.

The six defining walls have the correct signs by duality. The five
sides \(N,W,T,n_0,n_1\) perpendicular to \(S\) keep their signs.
The squared projection of \(M\) to \(S\) is \(2/3\), from its
simple bond at a tip with inverse diagonal \(8/3\). Its projection
\(\bar M\) to \(S^\perp\) has square \(1/3\) and
\(\bar M\cdot T=-\beta\) with \(\beta>1\).
Thus \(\bar M+\beta T\) is timelike of square \(1/3-\beta^2\).
Its product with \(y\) equals \(M\cdot y\le0\), so it is future
pointing. Reverse Lorentz Cauchy gives
\(-M\cdot y\ge\sqrt{\beta^2-1/3}>\sqrt{2/3}\ge M\cdot v\).

For any remaining wall \(L\), write \(\eta=(-L\cdot e)_{e\in S}\)
and \(J=\eta^\mathsf{T}H\eta\). Then \(J>1\). A positive pivot
\(1-J\) would make \(S+L\) spherical and give a seventh side
of the cube by the [projection criterion](compact_e7_side_packing.md#all-sides-on-one-interval).
A zero pivot would give a parabolic subdiagram. Therefore
\(-L\cdot y\ge\sqrt{J-1}\) by the same timelike argument.
Write \(J'\) for the squared projection on the five normals in
\(S-\{0\}\). Then \((L\cdot v)^2=J-J'\), so (1) follows at
this wall if
\[
                         J-1\ge (41/50)(J-J').                     \tag{2}
\]
It holds for \(J'\ge1\). For \(J'<1\) the ratio
\((J-1)/(J-J')\) increases in both variables.

For completeness the central inverse diagonal is \(12\), those on
either two-node arm are \(20/3,8/3\), and the one-node arm has
diagonal \(4\). The smallest off-diagonal entry is \(4/3\), and
the central row has off-diagonal entries at least \(4\). These
follow by eliminating the three paths as in the
[inverse entry formula](compact_e7_side_packing.md#a-gap-for-every-other-exterior-wall)
with central entry \(12\). After removing the center the inverse
diagonals are \(4/3\) on each two-node arm and \(1\) on the
remaining node.

Some contact has magnitude at least \(1/\sqrt2\). Otherwise the
nonspherical simply laced diagram has an affine subdiagram, impossible
by [compactness](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8).

* With at least two positive contacts including the central one,
  \(J\ge3+4/3+4/\sqrt2>6\) if the central contact is simple.
  A heavy central contact alone contributes at least six.
  Thus (2) follows even with \(J'=0\).
* With at least two positive contacts away from the center and none
  at the center, \(J\ge2+4/(3\sqrt2)>5/2\) and \(J'\ge3/4\).
  The ratio is at least \(6/7\).
* For a single contact its order cannot be four. Take the path
  from that node to the center, the two other neighbors of the
  center, and \(L\). For a central contact take any two neighbors.
  A positive null vector has coefficient one along the path,
  \(1/2\) at the two leaves and \(1/\sqrt2\) at \(L\), giving
  an affine diagram. Thus the squared contact is at least
  \(\cos^2(\pi/5)>13/20\), including the dotted case.
  At the center \(J>6\). On a two-node arm use
  \(J\ge(8/3)(13/20)\), \(J'\ge(4/3)(13/20)\), giving ratio
  at least \(11/13\). On the short arm use \(J\ge4(13/20)\)
  and \(J'\ge13/20\), giving ratio at least \(32/39>41/50\).

This proves (1). The check uses the full list of cube sides
and therefore applies only after the cube has been forced.

## The same diameter functional at the top corners

Put \(x=X_4\), let \(d\) be its inward unit edge direction,
and let \(V\) be the inward long-tip unit dual of the retained
\(E_7=S+M\). Write \(z=-F(V)\), using the original
\(F(Y)=-q\cdot Y/\cosh\Delta\). The two tangent directions
\(d,V\) are perpendicular and
\(N=-d/2+\sqrt3 V/2\). Thus
\[
        0\le x\le.8,\qquad 0\le z\le x/\sqrt3<.462.
\]
Nonnegativity uses inverse positivity and the original wall signs.
The directions \(d,V,v\) and the old singleton are orthonormal
at the marked endpoint. Also \(X_9>.08\) since
\(\tanh(K/2)\le X_9\) and \(\sinh K=1/(2\sqrt D)>1/6\).
The squared tangent norm of the original scaled diameter vector
is less than one. Applying \(F(Z)\le1\) to (1) gives
\[
             F(y)\le \sqrt{.18}+\sqrt{.82}\sqrt{1-.08^2-x^2-z^2}.
                                                                    \tag{3}
\]

Use \(p_i\) for the singleton endpoints on \(N,n_i\), with
\(n_0\perp W,\ -n_1\cdot W=1/2\) as in the
[two-corner argument](compact_e6_two_corners.md). Write \(Q_i\)
for the corresponding corners on \(W,n_i\), and \(y_i\) for the
corners on \(W,n_i,T\). Set \(A=\sqrt{D+1}\).
Resolving \(W=\sqrt D\,p_0+A d\) in the two singleton frames gives
\[
 Q_0=A p_0+\sqrt D\,d,\qquad
 Q_1=\frac{2}{\sqrt3}\left(A p_1+\sqrt{D+1/4}\,d\right).
\]
Indeed \(p_0=\cosh K\,p_1-\sinh K\,n_1\) and
\(W+n_1/2=\sqrt{D+1/4}\,p_1+A d\).
Both \(F(p_i)>.99585\) by the
[endpoint height estimate](compact_e6_two_corners.md#coordinates-for-a-continuation).

The entering wall has \(P=T\cdot V=\sqrt3\beta>\sqrt3\),
since \(T\perp S\) and the inverse diagonal of \(M\) in \(E_7\)
is three. Put \(\alpha_i^2=1-\|\Pi_{\langle W,n_i\rangle}T\|^2\).
Projection onto the two-plane of the edge from \(Q_i\) to \(y_i\)
and the unit norm of \(T\) give
\[
 y_i=\frac{P Q_i+\sqrt{P^2-\alpha_i^2}\,V}{\alpha_i},\qquad
 F(y_i)=\frac{P F(Q_i)-\sqrt{P^2-\alpha_i^2}\,z}{\alpha_i}.          \tag{4}
\]
In particular
\(\alpha_0^2=1-c^2-b_0^2\) and
\(\alpha_1^2=1-(4/3)(c^2+cb_1+b_1^2)\).

It suffices to contradict (3) at \(x=.8,\ z=.462\), using (4).
For fixed \(D,P,\alpha_i\) replace \(F(p_i)\) by its lower bound.
The resulting lower bound in (4) minus the right side of (3)
decreases in each variable on the rectangle. Indeed the slopes
from (4) are at most \(-\sqrt3\sqrt5\) and \(-\sqrt2\),
respectively. The derivatives contributed by subtracting the square
root in (3) are less than 2 and \(1.13\), respectively, since
\(\sqrt{1-.08^2-.8^2-.462^2}>.374\). At this corner the right
side of (3) is below \(.764\).

## The three rows

In the following comparisons \(x=.8,\ z=.462\). Each lower bound
on \(F(Q_i)\) from the displayed formulas increases with \(D>5\),
by differentiation. For fixed \(F(Q_i)\ge.65\) and
\(\alpha_i\le1\), the expression in (4) increases with
\(P\ge\sqrt3\), since \(.65>.462\sqrt{3/2}\).

* First row, \(c=1/2,\ b_0=1/\sqrt2\).
  We have \(D>6\), since the increasing positive expression
  \(\sqrt{D(2D+.5)}-\sqrt{.75(D+1)(2D+1)}\) for \(c\)
  is less than \(1/2\) at \(D=6\).
  Thus \(P=\sqrt{2D+1}/2>1.8,\ \alpha_0=1/2\), and
  \(F(Q_0)>.99585\sqrt7-.8\sqrt6>.675\).
  Formula (4) gives
  \(F(y_0)>2(1.8\cdot.675-.462\sqrt{1.8^2-.25})>.82\).
* Second row, \(c=1/2,\ b_0=\cos(\pi/5)\).
  Then \(\alpha_0<.31\) and
  \(F(Q_0)>.99585\sqrt6-.8\sqrt5>.65\).
  Hence \(F(y_0)>\sqrt3(.65-.462)/.31>1\).
* Third row, \(\gamma=1/2,\ c=0,\ b_0=b_1=1/2\).
  Here \(4D<R=2D(1+\cosh K)<4D+.25\). The equation \(c=0\)
  from the [cube contacts](compact_e6_cube_contacts.md) gives
  \[
   \sqrt{D/(D+1)}
     =\frac{\sqrt{.75(R+.75)}+.25}{\sqrt{R+.25}} .
  \]
  The right side decreases with \(R\) and at \(R=24.05\)
  exceeds \(\sqrt{5.95/6.95}\). Thus \(D>5.95\) and
  \(P=\sqrt{R+.75}/2-\sqrt3/4>2.044\).
  Now \(\alpha_1=\sqrt{2/3}\) and
  \[
   F(Q_1)>\frac2{\sqrt3}
       \left(.99585\sqrt{6.95}-.8\sqrt{6.2}\right)>.731 .
  \]
  Consequently
  \[
    F(y_1)>
    \frac{2.044\cdot.731-.462\sqrt{2.044^2-2/3}}{\sqrt{2/3}}
       >.768 .
  \]

All three violate (3). The proof assumes neither extremality at
the outer vertices nor any Coxeter property for an arbitrary
projected face. It leaves the cases in which a continuing wall
attaches to \(E_6\). The geometric inputs and deductions await
independent review.
