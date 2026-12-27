# Three contact patterns in the retained \(E_6\) cube

Assume the [two perpendicular continuations](compact_e6_two_corners.md)
at the outer side of the quadrilateral. The retained \(E_6\) face is
then a cube. Use its six original unit walls \(N,W,M,T,n_0,n_1\),
with \(n_0\perp W\) and \(-n_1\cdot W=1/2\). As before, set
\(\beta=-M\cdot T,\ \gamma=-N\cdot T,\ c=-W\cdot T,\ b_j=-n_j\cdot T\).

The two walls \(M,T\) must be disjoint in the ambient chamber,
\(\beta>1\). The remaining contacts of \(T\) belong to this table.

| \(\gamma\) | \(c\) | \(b_0\) | \(b_1\) |
|---:|---:|---:|---:|
| \(0\) | \(1/2\) | \(1/\sqrt2\) | \(0\) |
| \(0\) | \(1/2\) | \(\cos(\pi/5)\) | \(0\) |
| \(1/2\) | \(0\) | \(1/2\) | \(1/2\) |

The argument concerns the original walls even though the three-face
also has projected side normals. No existence is asserted for the
three patterns.

## Restrictions at the four corners on \(T\)

Keep \(5<D<8.25,\ R\ge2D,\ C=\sqrt{1+1/(4D)}\) and
\[
 U=3\beta+2\gamma
  =\frac{\sqrt3}2\sqrt{R+1-\gamma^2}+\frac{\gamma}2,\qquad
 c=\sqrt{D(R+b_0^2)}-\sqrt{D+1}\,U
\]
from [the projection identities](compact_e6_two_corners.md#coordinates-for-a-continuation).
Both \(b_j\) are finite. By the
[singleton restrictions](compact_e6_side_height.md#contacts-with-the-singletons)
they are either both \(1/2\) or exactly one is positive, with
magnitude \(b=1/\sqrt2\) or \(\cos(\pi/5)\). Indeed one simple
bond alone would give \(R=D\). We already know
\(\gamma\in\{0,1/2,1/\sqrt2\}\) and that if both \(\gamma,c\)
are positive they are both \(1/2\).

If both \(b_j=1/2\), the spherical corner \(W,n_1,T\) requires
\(c^2+c/2+1/4<3/4\), so \(c=0\). Here \(R=2D(1+C)>4D\).
If \(\gamma=1/\sqrt2\), the [ridge estimate at \(N,T\)](compact_e6_two_corners.md#bounds-on-the-n-contact)
gives \(R<27\), hence \(D<6.75\). But
\[
 \frac U{\sqrt R}\ge\frac{\sqrt3}2\sqrt{1+.5/27}
                  +\frac{1}{2\sqrt{54}}>.941,\qquad
 \frac{U^2}{R}=\frac{D}{D+1}(1+.25/R)
             <\frac{6.75}{7.75}(1+.25/20)<.94^2 .
\]
If \(\gamma=0\), then
\(U^2/R=(3/4)(1+1/R)<.788\), but \(D/(D+1)>5/6\).
This gives the last row of the table. Since
\(R=12\beta^2+6\beta>20\), it requires \(\beta>1\).

For a single positive \(b\), \(R=4b^2D<21.7\).
The [cube argument](compact_e6_two_corners.md#completing-the-cube)
already excludes \(\gamma=1/\sqrt2\) when either \(b_j\ge1/\sqrt2\).
The case \(\gamma=c=1/2\) is impossible by the
[upper bound for the disjoint-side contact](compact_e6_side_height.md#contacts-with-both-disjoint-sides).
At \(D=8.25,\ R=21.7\) that bound is
\[
 \sqrt{8.5\cdot21.7}
       -\sqrt{9.25}\big(\sqrt{.75(21.7+.75)}+.25\big)<.35 .
\]
If \(\gamma=0\), then \(c>0\). Indeed \(c=0\) would require
\(D/(D+1)\le(3/4)(1+1/R)<.825\).
Now \(b_1=0\) by \(c^2+c b_1+b_1^2<3/4\), and
\(c^2+b_0^2<1\) forces \(c=1/2\).
These give the first two rows. Here \(R=12\beta^2-1>10\),
so finite \(\beta\) would have order at least eleven, since
\(\cos^2(\pi/10)<11/12\). For \(b_0=\cos(\pi/5)\),
\(R>13\) excludes a finite bond immediately. For \(b_0=1/\sqrt2\)
and \(R\le11\), the formula with \(D=R/2\) gives
\[
 c=\sqrt{(R/2+1/4)R}-\sqrt{(3/4)(R/2+1)(R+1)}
 \le \sqrt{5.75\cdot11}-\sqrt{(3/4)\cdot6.5\cdot12}<1/2 .
\]
The difference increases in both variables wherever positive,
as in the preceding disjoint-side estimate. Thus \(\beta>1\)
in these two rows also.

## The remaining single-contact alternative

Suppose \(\gamma=1/2,\ c=0\), with one positive singleton contact
\(b\). Now \(R=12\beta^2+6\beta\).
If \(\beta>1\) then \(R>18\), hence \(b=\cos(\pi/5)\) since
\(2D<16.5\). The [endpoint improvement](compact_e6_two_corners.md#coordinates-for-a-continuation)
and the [singleton ridge inequality](compact_e6_side_height.md#contacts-with-the-singletons)
give contradictory bounds
\[
 \begin{split}
 F(T)&>.99585\sqrt{18}-.9238\sqrt{18.75}>.221,\\
 F(T)&<.263-.809\cdot.053<.221 .
 \end{split}
\]

The remaining \(\beta\) is finite of order \(m\ge5\)
by the [retained fork test](compact_e6_side_height.md#the-height-comparison).
Order six makes an affine chain on \(T,M\) and the old node 2
adjacent to \(M\) in the retained \(E_6\).
For \(m\ge8\), \(R>15.7\), hence
\(F(T)>.9939\sqrt{15.7}-.9238\sqrt{16.45}>.19\).
But the multiple bond \(M,T\) gives
\(F(T)\le\sin(\pi/8)/\sqrt5<.172\).

Finally put \(\epsilon=1\) for \(b_0=b\) and \(0\) otherwise.
Substitution of \(D=R/(4b^2)\), \(U=3\beta+1\) into \(c=0\) gives
\[
           b^2=\frac{R(3\beta^2-1)}{4(3\beta+1)^2-\epsilon R}.
\]
For \(m=5\), the right side is below \(.4\) in both cases.
For \(m=7\) it is in \((.38,.42)\) at \(\epsilon=0\) and
\((.53,.57)\) at \(\epsilon=1\). These rational enclosures follow
by inserting \(.809<\cos(\pi/5)<.810\) or
\(.900<\cos(\pi/7)<.902\) in the positive factors.
The latter cosine is the root above \(.8\) of
\(8x^3-4x^2-4x+1=0\), obtained from the seventh roots of unity.
Neither possible \(b^2\) is in the indicated ranges.
This eliminates the last alternative, under the same geometric
inputs as the cube reduction.
