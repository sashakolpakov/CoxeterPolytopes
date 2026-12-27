# The walls perpendicular to the retained \(E_6\)

Assume the marked \(E_8+A_1\) frame and the region
\(X_4\le4/5,\ X_9\le11/100\) of the
[quadrilateral argument](compact_e7_side_packing.md).
Keep the diameter functional \(F(Z)=-q\cdot Z/\cosh\Delta\) of that
argument. Use component indices \(4,3\) for the long tip \(N\) and
its neighbor \(M\). The other six \(E_8\) walls form an \(E_6\).
The quadrilateral has singleton sides \(n,n'\) and the disjoint sides
\(N,W\), where \(W\) is perpendicular to this \(E_6\) and to \(M\).
Write \(K\) for the singleton length and \(D=1/(4\sinh^2 K)\).

Consider any original wall \(T\) perpendicular to the six walls,
outside \(E_8,n,n',W\). Use
\[
 \beta=-M\cdot T,\quad \gamma=-N\cdot T,\quad c=-W\cdot T,\quad
 b=-n\cdot T,\quad b'=-n'\cdot T.
\]
Then every finite bond from \(T\) to \(n,n'\) has order at most
five. A bond of order four or five forces perpendicularity to the
other singleton. Also
\[
                  \gamma c>0\quad\Longrightarrow\quad
                         \gamma=c=1/2.                              \tag{1}
\]
These are restrictions on every such original wall, including ones
that close no edge at the marked vertex. They use the
[height cap on original unit walls](compact_surviving_openings.md)
and the [seven-face projection bound](compact_long_tip_circuits.md#spherical-replacement-and-the-two-singleton-walls).

## The height comparison

Write \(R\) for the squared projection of \(T\) on \(E_8\) minus one.
The [gap for exterior walls](compact_e7_side_packing.md#a-gap-for-every-other-exterior-wall)
gives \(R\ge2D>10\). The possible exception there contacts the
middle tip, one of the six perpendicular walls required here.
We have \(\beta>0\), since otherwise \(T\) would be another side
of the quadrilateral. In fact \(3\beta^2>1\). A smaller value gives
a spherical extension of the retained \(E_7\), also another side,
and equality is parabolic. The value \(\beta=1/\sqrt2\) is excluded
by the affine fork on \(T,3,2,1,0,5,7\), with positive null entries
\(1/\sqrt2,1,1,1,1,1/2,1/2\) in that order. Thus
\(\beta\ge\cos(\pi/5)\).

Let \(U_i\) be the old positive unit duals, so \(X_i=F(U_i)\).
Since \(N=2U_4-\sqrt3\,U_3\), the wall inequality \(F(N)\ge0\)
implies \(X_3\le2X_4/\sqrt3\). The two nonzero positions allowed
in the \(E_8\) contacts of \(T\) give spatial projection
\(-\sqrt{12}\beta U_3-2\gamma U_4\). Its square is
\[
            R+1=12\beta^2+12\beta\gamma+4\gamma^2
                =3(2\beta+\gamma)^2+\gamma^2 .
\]
The remaining projection is \(\sqrt R\,Y(u)\) with \(Y(u)\) on the
singleton edge. Since \(F(Y(u))\ge a=\sqrt{1-X_9^2}>.9939\),
\[
 \begin{split}
 F(T)&\ge a\sqrt R-2X_4(2\beta+\gamma)\\
     &>.9939\sqrt R-.9238\sqrt{R+1-\gamma^2}.                     \tag{2}
 \end{split}
\]
The same comparison with \(W\) gives
\(F(W)>.9939\sqrt D-.8\sqrt{D+1}\).
By the unit height cap \(21/50\) we obtain
\[
 D<8.25,\qquad R<50,\qquad
          R<45.5\quad\text{if }\gamma\ge1/2 .
\]
For these tests substitute \(D=8.25\), or \(R=50,\gamma=0\),
or \(R=45.5,\gamma=1/2\) in the respective lower bounds.
Each exceeds \(21/50\), and each of these three fixed expressions
is increasing in its squared distance variable.

## Contacts with the singletons

The two singleton heights are \(X_9,\ \sinh K-X_9\cosh K\).
The second is at most the first by \(\tanh(K/2)\le X_9\).
Consequently both are greater than
\[
             \frac1{2\sqrt D}-1.025\cdot.11 >.053 ,
\]
using \(\cosh K<1.025,\ D<9\).
For a singleton \(S\) with finite contact \(z=-S\cdot T\) of
order at least four, the projection of the diameter vector on
\(\langle S,T\rangle\) has squared norm at most \(1/5\).
Completing the square in the inverse Gram gives
\[
             F(T)\le\sqrt{(1-z^2)/5}-zF(S).                       \tag{3}
\]
The singleton contact formula gives \(R\ge4z^2D\).

If the order is at least six then \(R\ge3D\). When \(D\le5.8\)
both singleton heights exceed \(.094\). The upper bound in (3)
is less than \(.143\), while (2) with \(R>15\) gives
\(F(T)>.15\). When \(D\ge5.8\), (3) gives \(F(T)<.178\),
while (2) with \(R\ge17.4\) gives \(F(T)>.178\).
Here and below the lower bound with \(\gamma=0\) in (2) increases
with \(R\).

If one finite order is at least four and the other contact is
positive, then
\[
 \sqrt R\,\sinh K\ge b+b'\ge1/\sqrt2+1/2 .
\]
Indeed the two contacts divide \(K\) into two nonnegative lengths,
and their hyperbolic sines sum to at most \(\sinh K\).
Thus \(R\ge4D(1/\sqrt2+1/2)^2>29\).
Now (2) gives \(F(T)>.28\), whereas (3) gives
\(F(T)<1/\sqrt{10}-.053/\sqrt2<.28\).

## Contacts with both disjoint sides

Suppose \(\gamma,c>0\). Both are at least \(1/2\).
Using the two positions on the singleton edge and their separation
at most \(K\), the product of \(W,T\) gives
\[
 \begin{split}
 c&\le\sqrt{DR}\cosh K-\sqrt{D+1}\,(3\beta+2\gamma)\\
  &=\sqrt{(D+1/4)R}-
      \sqrt{D+1}\left(\frac{\sqrt3}{2}\sqrt{R+1-\gamma^2}
                                    +\frac\gamma2\right)
       =:U(D,R,\gamma).
 \end{split}
\]
For fixed \(D,R\) this decreases up to \(\gamma=\sqrt{R+1}/2\),
which exceeds the actual \(\gamma\) since \(\beta>0\).
After replacing \(\gamma\) by \(1/2\) or \(1/\sqrt2\) as a
lower bound, \(U\) increases with \(R\) since \(D>5\) and
\(D+1/4>3(D+1)/4\). It increases with \(D\) wherever positive.
In fact its derivative there is positive by dividing the two
terms of \(U\) by \(2(D+1/4)\) and \(2(D+1)\), respectively.
These substitutions give
\[
                 c\le U(8.25,45.5,1/2)<1 .
\]
Thus \(c\) is finite. If \(c\ge1/\sqrt2\), the ridge \(W,T\)
gives \(F(T)\le1/\sqrt{10}\). Formula (2) with \(\gamma\ge1/2\)
then forces \(R<31\), so
\(c\le U(8.25,31,1/2)<.7\), impossible. Consequently \(c=1/2\).

If \(1/\sqrt2\le\gamma<1\), the ridge \(N,T\) gives the same
bound \(R<31\), and \(U(8.25,31,1/\sqrt2)<1/2\).
If \(\gamma\ge1\), (2) gives \(F(T)>.0701\sqrt R\), hence \(R<36\).
Now \(U(8.25,36,1)<1/2\). The monotonicity in \(R\) used here
still holds at \(\gamma=1\) by the same derivative comparison.
This proves (1).

The restrictions leave open walls attaching to the retained \(E_6\)
and configurations with either of the disjoint-side contacts zero.
No change to a registered model or dimension bound follows without
the remaining geometry and independent review.
