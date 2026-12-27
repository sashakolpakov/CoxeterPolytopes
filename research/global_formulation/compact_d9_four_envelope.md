# Simultaneous comparisons for all twelve pairs of prism edges

Keep the [order-four configuration](compact_d9_four_d8.md) at the
selected \(D_9\) endpoint. For two vertices \(z_0,z_1\) having the
same inward unit tangent \(d\) to their respective edges write
\[
 H_j=F(z_j),\quad H=(H_0+H_1)/2,\quad X=-F(d),\quad
 t_j=\tanh L_j .
\]
The [point on the chord](compact_d9_four_chord.md) bounds \(H-X\)
if their closers differ. Here we cover both possibilities without
having to choose a closer in the final inequality. Use the same
functional on every axis and both pairs of vertices. In particular
\(0\le X\le1\). The lower bound follows since an inward dual is
a nonpositive combination of incident normals. The upper bound
follows by projecting the timelike centre onto \(z_j^\perp\).
Evaluation at the two other endpoints gives
\[
 H_j\le t_j X+\sqrt{1-t_j^2},\qquad
 H-X\le\sqrt{1-t_0t_1}.
\]
The last step uses Cauchy and \(t_0^2+t_1^2\ge 2t_0t_1\).
If \(t_0t_1\ge P>1/\sqrt2\), then also
\[
 H\le \sqrt P X+\sqrt{1-P}.
\]
Indeed \(uX+\sqrt{1-u^2}\) is concave on \([0,1]\) and decreasing
on \([1/\sqrt2,1]\). Its evaluation at the mean of the two tangents
is thus at most its evaluation at \(\sqrt P\).

## The six \(D_6\) directions

Use the [vertices \(Z,Y\)](compact_d9_four_opposite.md), in that order.
Here \(k=-Z\cdot Y\), \(\sigma=\sqrt{k^2-1}\).
At a common closer the last calculation there gives product greater
than \(.744\) using \(x>1.99\), hence \(H-X<.507\).

For distinct closers write \(M=\sqrt{.285}\). The three walls
\(n_1,n_2,W_2\) form \(B_3\). Their face is a compact Coxeter
six-face by the same [face theorem](compact_walls/projections.md)
as in the marked reductions. The projected centre lies on this face
by inverse positivity and acuteness. The [six-dimensional floor](compact_nine_energy_attempt.md)
of \(.715\) used in the original coverage implies that the squared
normal component is at most \(.285\). Indeed if its norm is \(B\),
the projected timelike vector has squared length \(-r^2-B^2\), and
some face point has \(F\ge\sqrt{r^2+B^2}/\sqrt{.285}\).
In particular \(-F(U)\le M\) for the unit vector \(U\) in that span.
Also \(F(W_1)\le.42<M\). The two frame equations give
\[
 H_0\le kH_1,\quad H_1\le kH_0,\qquad
 kH_0-H_1\le\sigma M,\quad kH_1-H_0\le\sigma M .
\]
If \(H_0\ge H_1\), combine \(H_0\ge k(H_0-H_1)/(k-1)\)
with the third inequality, and exchange the roles otherwise.
Thus \(|H_0-H_1|\le\sigma M/(k+1)\). Substitution in the chord
inequality gives the **unconditional** comparison on all six axes
\[
         H-X\le\sqrt{(k-1)/2+(.285/4)(k-1)/(k+1)}<.507
\]
on the distinct branch, with the same final upper bound already
proved on the common branch.

## The six remaining \(D_8\) directions

Use the [short-edge notation and spherical deletion test](compact_d9_four_d8.md).
Here \(c=-z_0\cdot z_1\), \(\delta=(1-1/c)/2\), and the distinct
case gives \(H-X<.161\). At a common closer \(T\) with no retained
\(D_8\) contact, the normal is
\[
              T=P_j z_j-u_j a_j+\sqrt Q d ,
\]
where \(a_0=n_1,\ a_1=W_1\) and \(u_j=-a_j\cdot T\).
For \(u_j=0\) use the cap \(F(T)\le.42\). For a multiple bond
\(u_j\ge1/\sqrt2\), the [seven-face projection](compact_high_second_hub.md)
gives \(F(T)+u_j F(a_j)\le\sqrt{(1-u_j^2)/5}\).
As \(1-t_j^2=(1-u_j^2)/Q\), this yields
\[
 H-X\le\delta+1-t_j+M_j\sqrt{1-t_j^2},\qquad
 M_j=.42\ \text{or}\ 1/\sqrt5
\]
in the two respective cases. We used \(H-H_j\le\delta\) and
\(H_j\le1\). With any end order at least five,
\[
 1-t_j^2\le
 \frac{1-\cos^2(\pi/5)}{1+4(1+\sqrt2)\cos^2(\pi/5)} .
\]
Substitution gives loss below \(.161\). This estimate covers even
two positive contacts with unbounded orders, without using a finite
cutoff.

There is also a direct test when both end contacts are simple.
For any \(B=0\), the component of \(T\) in the edge plane is
\((\alpha z_1+\beta z_0)/\sinh K\). This follows from the two
end contacts or by eliminating \(a\) in the expression at \(z_0\).
Hence with \(I=1/(\sqrt Q\sinh K)\), the same wall cap gives
\[
 H-X\le\max(0,1-I(\alpha+\beta))
       +I|\alpha-\beta|\delta+.42/\sqrt Q .
\]
This retains the cancellation for equal end contacts.

The [checker](../../scripts/check_compact_d9_four_d8.py) also treats
every common closer with any positive retained \(D_8\) contact,
including those of high product. In this case the strict pivot puts
all retained and both end orders at most five. With no retained
contact it includes every pair of end orders at most four. It
computes the smallest available loss for each surviving interval
and takes the maximum of its upward roundings and \(.161\).
The additional high-order tests for the individual tangent and
product bounds retain the original [low-product coverage](compact_d9_four_d8.md).
The two end contacts cannot both vanish. Outer possibilities do not
assert realizability. The arguments and their inputs require
independent author review.
