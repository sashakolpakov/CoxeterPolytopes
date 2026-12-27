# How much length remains after cutting off the ends of each side

The [rows](compact_angular_corner_lengths.py) concern every polygon with
four or more sides in a compact hyperbolic Coxeter chamber of dimension
nine or ten. We also use them for the eight-dimensional control. Keep the
same interior vector, face projections, incidence multiplicities, common
scale and all 26 free feature prices of the [angular model](compact_angular_model.md).
Only the existing [size measurements](compact_angular_sizes.md) are needed.
The argument uses nonobtuse plane angles. These angles need not be Coxeter
angles. The proposed extension awaits independent geometric review.

The [combined generator](compact_angular_face_comparisons.py) takes the
union of these rows, the [sector comparisons](compact_angular_sector_variance.md)
and the [even-face comparisons](compact_angular_flux_balance.md).
Every family uses the same chamber and center. Its control uses
one reconstruction of the height and incidence data for all the rows,
and tests the sector distances separately.

## A lower bound at one corner

At a vertex of the polygon let \(k\) be the cosine of its interior angle.
From every side of length \(L\) subtract the two radii \(r(k)=\operatorname{artanh}k\)
at its ends. Denote the remainder by \(T\). At the chosen vertex let
\(T_1,T_2\) be the two remainders. Let \(w\) be the cosine at the opposite
vertex of a quadrilateral and put \(w=1\) for all larger polygons. Then
\[
 T_i>0,\qquad \frac{T_1+T_2}{2}\ \ge\
 f(k,w)=\log\frac{\sqrt{1+w}+\sqrt{k+w}}{\sqrt{1+k}}.       \tag{1}
\]
In particular a polygon with at least five sides has at least
\(\log 2\) per side left over on average, however small its angles.

Here is a direct calculation with the side normals. The
[projection argument](compact_angular_disks.md) gives a negative
inner product strictly below \(-1\) for nonconsecutive supporting lines.
Equivalently in a compact nonobtuse polygon, projection onto a side line
lands in the segment by the perpendiculars at its endpoints. The closest
pair on two nonconsecutive segments therefore gives a common perpendicular
of positive length.

Let \(u,v\) be the cosines at the two neighbors. Put \(u_1=u,u_2=v\),
\(s=\sqrt{1-k^2}\), and
\[
 A_i=\cosh(r(k)+T_i)+u_i\sinh(r(k)+T_i),\quad
 B_i=\sinh(r(k)+T_i)+u_i\cosh(r(k)+T_i).
\]
These are \(\sqrt{1-u_i^2}\) times \(\cosh L_i,\sinh L_i\).
For the two outgoing unit tangents \(e_i\) at the hyperboloid point \(p\)
write \(a_i=(e_j-ke_i)/s\) with \(j\ne i\). The next outward normals
are \(N_i=B_i p+A_i e_i+u_i a_i\) as in the
[two-edge calculation](compact_angular_speed.md). Comparing \(N_i\)
with \(-a_j\) gives \(sA_i>1+ku_i\), so \(T_i>0\). Also
\[
 q=-N_1\cdot N_2=B_1 B_2-kA_1 A_2-s(vA_1+uA_2)+kuv.
\]
Here \(q=w\) in a quadrilateral and \(q>1\) otherwise.

Geometrically, shortening the side by the far radius \(r(u_i)\)
replaces the next line by a perpendicular with the same forward ideal
endpoint. In fact, at distance \(D_i=L_i-r(u_i)\) let \(p_i\) be the
point of the side and \(n_i\) its forward unit tangent. Then
\(N_i=n_i+u_i(p_i+a_i)\). The future null vector \(p_i+a_i\) represents
an ideal endpoint of both lines. This explains the subtraction.
The following factorization keeps track of which lines intersect.

Set \(x=e^{T_1},y=e^{T_2},P=xy,d=(1-k)/(1+k)\). Expanding gives
\[
\begin{aligned}
 2(1+d)P(q-1)&=(P-x-y-d)\,B,\\
 B&=(1+u)(1+v)P+(1+u)(1-v)x\\
   &\quad +(1-u)(1+v)y-d(1-u)(1-v).
\end{aligned}
\]
The bracket \(B\) is positive and increasing in both neighboring
cosines. For example \(\partial_u B=(1+v)(P-y)+(1-v)(x+d)>0\).
If \(q\ge1\) then \(P\ge x+y+d\ge2\sqrt P+d\), proving (1) with
\(w=1\). Otherwise the first factor is negative, so replacing
\(u,v\) by zero can only increase \(q\). It follows that
\[
 2(1+d)w\le P+d^2/P-x/y-y/x\le P+d^2/P-2.
\]
Since \(P\ge1\ge d\), solving this quadratic inequality gives
\(\sqrt P\ge(\sqrt{1+w}+\sqrt{k+w})/\sqrt{1+k}\), as claimed.

## Summing the two ends of each side

Choose any lower cosine \(\ell\) from the corner's size class. For a
direct bond one can always use at least \(1/2\). In the Schur complement
on the two side normals, eliminating the retaining walls decreases the
off-diagonal entry weakly and leaves both diagonal entries in \((0,1]\).
Thus normalization only increases the negative of the mixed product.
It is enough
to use \(r(\ell)\) when subtracting each radius. With these new remainders,
(1) holds with \(\ell\) and the corresponding opposite lower value.
Indeed lowering either neighbor's cosine increases the remainder, and
\(r(k)+f(k,w)=\log((\sqrt{1+w}+\sqrt{k+w})/\sqrt{1-k})\) increases
in both arguments. In the rest of the proof use these lower values.

Write \(S(k,w)=\sinh f(k,w)\). On a quadrilateral we can charge
\(S(k,k)\) at each corner after adding opposite pairs. To see this,
\[
 \partial_w S(k,w)=\frac{\cosh f(k,w)}{2\sqrt{(1+w)(k+w)}} .
\]
It decreases in \(k\), since \(f\ge0\) and
\(\partial_k f\le1/(2(k+w))\). Integration on a square gives
\(S(k,w)+S(w,k)\ge S(k,k)+S(w,w)\), with zero endpoints by
continuity. Convexity of \(\sinh\) on the nonnegative half-line and (1)
now give
\[
       \sum_{\rm sides}\sinh T \ \ge\ \sum_{\rm corners} C(\ell),
 \qquad C(\ell)=\tfrac12(p_0-p_0^{-1}),\quad
 p_0=1+\sqrt{\frac{2}{1+\ell}
   \begin{cases}\ell&\text{four sides},\\1&\text{at least five}.\end{cases}}
                                                               \tag{2}
\]
Each side occurs twice on summing the half-sums in (1).

Let \(z\) be the polygon's squared projection height and \(e\ge z\)
the squared height on a side. The projection foot lies on that side.
Let \(a,b'\) be its two distances to the endpoints and set
\(t=a-r(\ell)\), \(t'=b'-r(\ell')\). Either term may be negative.
Their sum is the positive remainder \(T\), so
\[
 \tfrac e2(\sinh(2t)+\sinh(2t'))=e\sinh T\cosh(t-t')
 \ge z\sinh T .
\]
This uses the same \(e\) at the two ends. At the first end put
\(X^2=e\sinh^2a,\ H^2=e+X^2\), so \(X,H\ge0\). For any \(0<h<1\)
the inequality \(2HX\le hH^2+X^2/h\) gives
\[
 \tfrac e2\sinh(2t)
 =\frac{(1+\ell^2)HX-\ell(H^2+X^2)}{1-\ell^2}
 \ \le\ A e+B X^2,
\quad
 A=\frac{(1+\ell^2)h/2-\ell}{1-\ell^2},\quad
 B=\frac{(1+\ell^2)(h+1/h)/2-2\ell}{1-\ell^2}.
\]
At a corner the two values of \(e\) sum to \(2z+b\), and the two
values of \(X^2\) sum to \(b+2c\) in the size measurements. Thus (2)
gives the linear row
\[
       \sum_{\rm corners}
       \big[(2A-C(\ell))z+(A+B)b+2Bc\big]\ge0 .             \tag{3}
\]
Sum over polygons of the same size class and number of retaining
components. All sides of every such polygon are present. The parameters
\(h\) may vary by corner class. The generator uses rational tangents
and rounds the square root in (2) down. It rounds each final coefficient
up since \(z,b,c\) are nonnegative. The lower cosine is strictly below
one, even in a class whose upper endpoint is one. There is no upper
cutoff on labels, side lengths or the number of sides.
