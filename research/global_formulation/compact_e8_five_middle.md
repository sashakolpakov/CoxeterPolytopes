# Two order-five singleton cases and the reversed order-eight case

Use the [perpendicular singleton cases](compact_e8_singleton_slices.md)
at a marked \(E_8+A_1\) diameter end \(p\), with its original functional
\(F\) normalized by \(F(p)=1\). The notation \(m,j,l\) specifies
the three contacts of the long-tip closer \(W\) with the long tip
\(N\) and the singleton walls \(n,n'\), of orders \(m,j,l\).
All three cases below have \(j=3\). In component numbering the long
and middle tips are 4 and 6. Put
\[
 c_i=\cos(\pi/i),\quad d=4c_m^2-1,\quad k=1+d,\quad
 P_W=-W\cdot p=\sqrt{d+1/4}.
\]

* The case \(5,3,3\) is impossible.
* In \(5,3,2\) the middle opening must be disjoint.
* In \(8,3,2\) a finite middle opening requires a simple attachment
  at 5 or 7, perpendicularity to \(n\), and disjointness from \(W\).

The last case interchanges the singleton contacts of the
[pure order-eight case](compact_e8_eight_middle.md). Only \(p\) is
assumed marked. These claims and their geometric inputs await independent review.

## The height of the singleton on an \(H_3\) face

For any three original walls with diagram \(H_3\), let \(G\) be their
unit Gram and \(f\) their three heights under \(F\). The compact
six-face exists by projecting a strict interior point off the spherical
triple and normalizing. Inverse positivity and acuteness preserve all
remaining strict inequalities. This face is Coxeter by the
[removal theorem for a connected triple with a multiple bond](compact_walls/projections.md).
Indeed at a ridge of the six-face the two extra walls and the
triple have spherical Gram. A connected finite diagram strictly
extending \(H_3\) must be \(H_4\). Thus at most one extra wall
attaches to the triple. When one does, the other is orthogonal to
the entire \(H_4\), giving a right angle after projection.
When neither attaches, the angle is unchanged.
Project the scaled centre off the three normals. Its negative square
increases by \(f^\mathsf T G^{-1}f\). The normalized projection belongs
to the face by the same argument, with non-strict inequalities.
The [six-dimensional floor](compact_walls/projections.md#full-coverage-at-143-over-200)
gives a point of that face at distance cosine at least
\((1-143/200)^{-1/2}\) from the normalized projection. This holds
also for a boundary centre by continuity. Since \(F\le1\) throughout
the chamber and projection preserves its values on the face,
\[
                 f^\mathsf T G^{-1}f\le 57/200 .
\]
This is the [ridge argument](compact_walls/diameter_walls.md) on a
specific triple. The checker reads the existing
[six-dimensional audit](../../results/compact_rad6scope1_20261223.json)
as an input.

At order five put \(d=\varphi=(1+\sqrt5)/2=\sqrt{k}\) and
\(\delta=3/4-c_5^2>0\). For \(5,3,3\) the singleton length is
\(K=2\operatorname{arsinh}(1/(2\sqrt d))\). In the \(H_3\) chain
\(n,W,N\) the inverse diagonal at \(n\) is \((1-c_5^2)/\delta\).
As the heights and inverse entries are nonnegative,
\[
 f^\mathsf T G^{-1}f\ \ge\
 \frac{1-c_5^2}{\delta}\tanh^2(K/2)
 =\frac{1-c_5^2}{4\delta(d+1/4)}>57/200.
\]
Here \(F(n)\ge\tanh(K/2)\) follows by evaluating \(F\) at the other
singleton endpoint. For \(5,3,2\) the length is half as large.
In this case **\(n\) cannot be the middle node of an \(H_3\)**,
since its central inverse diagonal would give
\[
 \frac{F(n)^2}{\delta}
 \ \ge\ \frac{1}{4\delta(\sqrt{d+1/4}+\sqrt d)^2}>57/200.
\]

## Middle contacts

Let \(T\) be the middle closer, \(a=-T\cdot n_6\), \(b=-T\cdot n\).
Suppose its opening is finite. The [retained \(D_7\) test](compact_e8_eight_middle.md#two-contacts-of-the-middle-closer)
gives \(a=c_r\) with \(r\ge4\). Elsewhere on \(E_8\) the wall \(T\)
has at most one simple attachment at \(i=4,5,7\). For the inverse
unit Gram \(C\) set
\[
 z=2a+C_{6i}/8,\qquad B=(C_{ii}-C_{6i}^2/8)/4,
\]
omitting all terms involving \(i\) in its absence. Then \(B+b^2<1\).
The projection of \(W\) along the singleton normal is \(-n/2\),
so the exact contact is
\[
 v=-W\cdot T=P_W\sqrt{2z^2+B+b^2-1}-b/2
                        -\sqrt{k}(2a+C_{4i}/4).
\]
For fixed \(b\) this increases with \(a\), since the derivative of
the first term exceeds \(2\sqrt2 P_W>2\sqrt{k}\).
No value strictly between successive \(c_s,c_{s+1}\) is possible.

### Case \(5,3,2\)

At \(i=4\), \(v<\sqrt2 P_W(2a+1/2)-\varphi(2a+1)\),
negative even at \(a=1\). At \(i=5,7\) we have \(B=7/8,\ b=0\) and
\[
 v=P_W\sqrt{2z^2-1/8}-\sqrt{k}(z+1/4).
\]
The strict spectral gaps follow by evaluating the endpoints of each
range, taking \(a=1\) for the infinite tail.

| Attachment \(i\) | Middle order \(r\) | Gap containing \(v\) |
|---|---|---|
| 5 | 4–7 | \((c_3,c_4)\) |
| 5 | \(\ge8\) | \((c_4,c_5)\) |
| 7 | 4–5 | \((0,c_3)\) |
| 7 | \(\ge6\) | \((c_3,c_4)\) |

Without attachment \(a=c_4\) gives an
[affine subdiagram](compact_e8_five_closers.md). Indeed the old Gram
on \(6,5,0,1,7\) takes \(w=(2,2,2,1,1)\) to the first coordinate
vector. Adding \(T\) gives a positive null vector \((w/\sqrt2,1)\).
Thus \(a\ge c_5=\varphi/2\). Now
\[
 v=P_W\sqrt{8a^2-1+b^2}-b/2-2\varphi a
     \ge\sqrt{\varphi(8a^2-1)}-2\varphi a\ge0 .
\]
The first inequality minimizes in \(b\), with equality only for
\(b=\sqrt{8a^2-1}/(2\sqrt\varphi)\). The second follows by squaring
and using \(\varphi^2=\varphi+1\), with equality only at \(a=c_5\).
Also \(v<1/2\), since it increases in \(a\) and is convex in \(b\)
and the two corners \((a,b)=(1,0),(1,1)\) give this strict bound.
Consequently \(v=0\), \(a=b=c_5\). But \(W,n,T\) would be the
forbidden \(H_3\) centred at \(n\). This finishes the finite cases.

### Case \(8,3,2\)

Without attachment the [squared singleton test](compact_e8_eight_middle.md#gaps-in-the-angle-spectrum)
uses \((8a^2-1)/(4d)\), symmetric under exchange of the two singleton
ends. Its three gaps apply directly. At \(i=4\) we have
\[
 v=P_W\sqrt{8a^2+4a+b^2}-b/2-\sqrt{k}(2a+1).
\]
For \(b=1/2\) this is negative at \(a=1\). For \(b=0\) it is
negative at \(c_6\), positive at \(c_7\), and below \(1/2\) at one.
These exhaust \(b^2<1/2\).

For \(i=5,7\) use the same expression in \(z\) as above with
\(d=1+\sqrt2\). The [rational checker](../../scripts/check_compact_e8_five_middle.py)
starts at order four and records the exact gap at each successive
integer until the first \(v>1\). Strict increase then treats every
larger order. For an interval \([l,h]\) in the finite part it finds
the first nonpositive leading determinant on a path with diagonal
\(2h\) and off-diagonal \(-1\), requires strict negativity, and
verifies positivity at \(l\) for every smaller path. The largest
eigenvalue of the adjacency matrix on \(s-1\) nodes is \(2c_s\),
so this proves a strict gap. Both search limits in the checker
require an explicit successful comparison. The surviving disjoint
contacts at larger orders and dotted middle openings remain unresolved.
