# Disjoint corner kites and the polygon flux

**Proposed lemma, pending independent review.** For polygons with at least
four sides the [disjoint circular sectors](compact_angular_sector_variance.md)
can be enlarged to geodesic kites. The increase gives an explicit positive
correction at every strictly acute angle. It uses the original size,
width and turn columns of the angular model, with the same common center,
normalization, parent inequalities and 26 free feature coefficients. This
applies to all compact hyperbolic Coxeter chambers in dimensions nine and
ten and to the control in dimension eight. The separate exceptional
packing for triangles is unchanged. The two packings must be used
independently.

Let \(X\) be such a polygon. At a vertex \(p\) put
\[
 \theta=\angle_p X,\quad k=\cos\theta,\quad s=\sin\theta,\quad
 \alpha=\theta/2,\quad h=\cos\alpha,\quad m=\sin\alpha,\quad
 r=\operatorname{artanh}k .
\]
All angles are nonobtuse. Indeed clearing the retaining normals by
the Schur complement preserves nonpositive mixed products of original
walls because the inverse retaining Gram is entrywise nonnegative.
Normalize the projected side normals to square one. The projection of
the one interior vector \(z\) onto the Lorentz span of \(X\) is denoted
by \(z_X\). Its normalization is interior, since projection adds
nonnegative multiples of the retaining normals and leaves every other
wall inequality strict. Use
\[
 H(x)=-z\cdot x,\qquad W=-z_X^2,\qquad
 A=H(p),\qquad g^2=A^2-W=b_p+c_p .
\]
Here \(b_p,c_p\) are the [two corner measurements](compact_angular_polygon_flux.md).
The boundary contribution \(L_p\) of the two half-sides at \(p\)
satisfies \(0\le L_p\le s g^2\). We use unnormalized area throughout.
In these units the [boundary integral](compact_angular_sectors.md) is
\[
 3\int_X(H^2-W)\,dA=\sum_p L_p-2W\operatorname{area}(X).            \tag{1}
\]
For \(k>0\), \(L_p=sc_p/k\). At a right angle use the measured
width minus \(W\). The right-angle kite consists just of \(p\).

## The geometric enlargement

In each incident side mark the point at distance \(r\) from \(p\).
At both marks cut by the perpendicular line, keeping the half-plane
of \(p\). Inside the corner the two cuts meet on its bisector. Indeed,
at polar angle \(\phi\) measured from the bisector, the radial extent
\(R(\phi)\) of the intersection satisfies
\[
 \tanh R(\phi)=\frac{k}{\cos(\alpha-|\phi|)},\qquad
       -\alpha\le\phi\le\alpha .                                   \tag{2}
\]
To see this, the perpendicular at distance \(r\) along a unit ray
\(e\) has normal \(p\sinh r+e\cosh r\). Take its product with the
point at polar distance \(R\), using the closer of the two side rays.
Since \(k<h\) at an acute angle, the intersection is finite. The
resulting kite \(K_p\) contains the circular sector of radius \(r\)
and lies in the disk of radius \(t=\operatorname{artanh}(k/h)\).

The [side and diagonal comparisons](compact_angular_sector_variance.md#separation-of-two-sectors)
give
\[
 d(p,q)\ge r_p+r_q\quad\text{for neighbors},\qquad
 \cosh d(p,q)\ge \exp(r_p+r_q)\quad\text{for nonneighbors}.
\]
They use only the mixed products of the projected side normals,
which are at most zero and at most \(-1\) on nonconsecutive sides.
In the latter case a positive definite pair Gram would let us project
an interior point onto both sides, still strictly inside all other
side inequalities, contradicting nonconsecutiveness.

We check every side of the polygon against \(K_p\).

* If a side is nonconsecutive to both incident sides, its unit outward
  normal \(n\) has products \(-a_1,-a_2\) with their normals,
  with both \(a_i\ge1\). Resolving \(n\) along \(p\) and the two
  incident normals gives
  \[
    (-p\cdot n)^2
      =\frac{a_1^2+2ka_1a_2+a_2^2}{1-k^2}-1
      \ge\frac{1+k}{1-k}.
  \]
  Thus the distance to its supporting line is at least
  \(\operatorname{artanh}h\ge t\), since \(k\le h^2\).
* Otherwise the side meets a neighbor \(q\) on an edge \(pq\).
  The perpendicular cut on this edge is at distance
  \(d(p,q)-r_p\ge r_q\) from \(q\). The product in absolute value
  of its unit normal and the other side's unit normal is
  \(\sin\theta_q\cosh(d(p,q)-r_p)\ge1\), by resolving in the
  frame of \(pq\) at \(q\). Hence the two lines do not cross.
  The other side goes through \(q\) on the far side of the cut.
  If \(q\) is itself the mark and its angle is right, the lines
  coincide. In all cases the half-plane of the cut containing \(p\)
  is inside the required side inequality.

The two incident sides are already imposed. Thus \(K_p\subseteq X\).
Kites at adjacent vertices have disjoint interiors by the two ordered
perpendiculars on their common edge. For nonadjacent ones,
\[
 \cosh(2t)=\frac{h^2+k^2}{h^2-k^2}
              \le\frac{1+k}{1-k}=e^{2r},
\]
again since \(k\le h^2\). Convexity of \(\log\cosh\) gives
\(\cosh(t_p+t_q)\le\sqrt{\cosh(2t_p)\cosh(2t_q)}
\le e^{r_p+r_q}\). The diagonal comparison separates the two disks
of radii \(t_p,t_q\). All kite interiors are therefore disjoint.

## An exact formula from the four boundary segments

Use orthonormal tangent directions \(e,f\) at \(p\), with \(e\)
along the bisector. Write \(z_X=A p+u e+v f\), so \(u^2+v^2=g^2\).
Put \(e_\pm=h e\pm m f\), \(n_\pm=m e\mp h f\) and
\(x_\pm=h u\pm m v,\ y_\pm=m u\mp h v\). The sign of \(n_\pm\)
points from the corresponding side into the corner. Set
\[
 C=\cosh r=1/s,\quad S=\sinh r=k/s,\quad
 D=\cosh b=\frac{1+k}{\sqrt{1+2k}},\quad
 T=\sinh b=\frac{k}{\sqrt{1+2k}},
\]
where \(b\) is the length from each mark \(Q_\pm=Cp+S e_\pm\) to
the apex. Indeed the apex is \(D Q_\pm+T n_\pm\), and its transverse
coordinate vanishes when \(T/D=S m/h\). By the right-triangle
angle rule the half-angle at the apex has cosine \(C m=1/(2h)\).
The area by angle defect is
\[
 a=\operatorname{area}(K_p)=\pi-\theta-2\arccos(1/(2h)).
\]

Along the side from \(p\) to \(Q_\pm\), the outward derivative of
\(H\) is \(y_\pm\) and its line integral is
\(AS-x_\pm(C-1)\). Along the perpendicular segment the outward
conormal is \(S p+C e_\pm\). The derivative is \(AS-Cx_\pm\),
and the line integral of \(H\) is
\((AC-Sx_\pm)T-y_\pm(D-1)\). These follow by writing a unit
geodesic as \(P\cosh l+E\sinh l\). Since
\(\operatorname{div}(H\nabla H)=3H^2-W\),
\[
\begin{aligned}
 3\int_{K_p}(H^2-W)\,dA
 &=\sum_{\pm}\big\{y_\pm[AS-x_\pm(C-1)]\\
 &\hspace{35mm}+(AS-Cx_\pm)[(AC-Sx_\pm)T-y_\pm(D-1)]\big\}-2Wa\\
 &=P A^2-2Q A u+Uu^2+Vv^2 ,                                      \tag{3}\\
 w&=(1-k)\sqrt{1+2k},\\
 P&=\frac{2k^2}{(1+k)w}-2a,\qquad Q=\frac{k}{h}(1/w-1),\\
 U&=s-2+1/w+2a,\qquad V=2-s-\frac{\sqrt{1+2k}}{1+k}+2a .
\end{aligned}
\]
The last equality uses \(W=A^2-u^2-v^2\).

At fixed \(A,g\) the minimum is attained at \(u=g,v=0\). Indeed,
in polar coordinates \((l,\phi)\) the difference \(U-V\) integrates
\(3\sinh^2 l\cos(2\phi)\) and \(Q\) integrates
\(3\cosh l\sinh l\cos\phi\), both with area measure. Thus
\(0\le U-V\le Q\) since \(|\phi|\le\pi/4\).
The expression at \(u,v\) minus that at \(g,0\) is
\((g-u)[2QA-(U-V)(g+u)]\ge0\). For \(k>0\), \(P>0\) since
it integrates \(3\sinh^2 l\). Completing the square gives the
coefficient \((U-Q^2/P)/s\) on \(s g^2\). One may instead keep
the heights and replace the minimum by
\((P-Qy)A^2+(U-Q/y)g^2\) for any \(y>0\).

## A monotone coefficient for every dihedral label

The following simpler lower bound avoids cancellation near \(k=1\).
Define
\[
 \boxed{\displaystyle
 \alpha_K(k)=\frac{\theta}{s}\frac{1-s}{1+2s}
 \left[1+\frac{s}{4}+\frac{5s^2}{12}
 +\frac{s(1+s)}{8(1+2s)}
             \left(1+\frac{3s+5s^2}{40}\right)\right].}             \tag{4}
\]
We show that \(3\int_{K_p}(H^2-W)\,dA\ge\alpha_K(k)s g^2\).
By the minimization in (3) take \(u=g,v=0\). Fix a ray \(\phi\),
write \(X_0=\cosh R(\phi)\) and use \(x=\cosh l\) to integrate in
the radial variable. The area element is \(dx\,d\phi\). Put
\[
 B=(X_0-1)^2(X_0+2)/3,\qquad D_0=(X_0^2-1)^{3/2}/3 .
\]
The integral on that ray is
\[
 B A^2-2D_0 A g\cos\phi+
             (X_0-1+B\cos^2\phi)g^2 .
\]
Complete the square in \(A\) separately on each ray. Three times
the remaining coefficient of \(g^2\) simplifies to
\[
 \frac{X_0-1}{X_0+2}\left[1+(3X_0+5)\sin^2\phi\right].
\]
Let \(y=|\phi|/\alpha\) and \(f(x)=(1-x)/(1+2x)\). From (2),
\[
 X_0^{-1}=\sqrt{s^2-k^2\tan^2(\alpha-|\phi|)}
           \le s-\frac{s k^2}{8}(1-y)^2 .
\]
Here \(\tan x\ge x\), \(\alpha\ge s/2\), and the square root
is concave. By the tangent to the convex decreasing \(f\),
\[
 f(X_0^{-1})\ge f(s)
        \left[1+\frac{3s(1+s)}{8(1+2s)}(1-y)^2\right].
\]
Also \(X_0\ge1/s\) and \(\sin|\phi|\ge y\sin\alpha\ge ys/2\).
Multiply the nonnegative bounds and integrate in \(y\) from zero
to one. The means of \(y^2,(1-y)^2,y^2(1-y)^2\) are
\(1/3,1/3,1/30\), respectively. The angular integral has factor
\(\theta\), giving exactly (4) after division by \(s\).

As \(s\) runs from zero to one, the prefactor in (4) has logarithmic
derivative at most
\[
 \frac{s}{1-s^2}-\frac1{1-s}-\frac2{1+2s}
             =-\frac1{1-s^2}-\frac2{1+2s}\le-5/3 .
\]
This uses \(\theta=\arcsin s\ge s\). In the bracket the function
\(s(1+s)/(1+2s)\) and its derivative are both at most one.
Thus the bracket is at least one and its derivative is at most
\(13/12+(6/5+13/40)/8<5/3\). Hence \(\alpha_K(k)\) increases
strictly from zero to one as \(k\) increases from zero to one.
For a pooled interval use its lower cosine endpoint. A rational lower
price follows by taking lower endpoints for the angle and the
nonnegative numerator factors and upper endpoints for denominators,
using an upper bound on \(s\) in \(1-s\). No finite cutoff on labels
is necessary. This monotonicity argument concerns (4).

The exact square-completion coefficient also tends to one. Indeed
it dominates (4), and substituting \(A=g\) in the quadratic bound
gives the upper estimate
\[
 (U-Q^2/P)/s\le (P+U-2Q)/s
        =1+\frac{-2v_0+v_0^2/w}{s}\le1,\qquad v_0=1-k/h,
\]
since \(0\le v_0\le1-k\le w\). This substitution only evaluates
the polynomial.

By (1), disjointness and \(L_p\le s_p g_p^2\),
\[
 2W\operatorname{area}(X)\le\sum_p (1-\alpha_K(k_p))L_p .
\]
The last summand inside the bracket of (4) improves the
[circular-sector discount](compact_angular_sector_variance.md) strictly
at every strictly acute angle. For a cosine bin bounded below by
\(l>0\), replace \(L_p\) by the upper price
\(\sqrt{1-l^2}\,c_p/l\) after multiplying by \(1-\alpha_K(l)\).
This coefficient is independent of the ordinary mass. Thus the
improvement survives on the LP boundary \(\sigma=0\) whenever
such a bin carries positive measured flux. It need not exclude
that boundary by itself.

## A correction to the height-dependent sector bounds

One can also keep any lower bound on the original circular sector
and charge the extra part \(K_p\setminus\{l\le r\}\) separately.
At each polar point the transverse component of the tangential
projection of \(z_X\) is \(-u\sin\phi+v\cos\phi\), whose square
is at most \(H^2-W\). The mean of the squares at \(\pm\phi\) is
\(u^2\sin^2\phi+v^2\cos^2\phi\ge g^2\sin^2\phi\). In (2) use
\(\alpha\ge\sin\alpha=s/(2h)\) to get
\[
 X_0-1/s\ge\frac{k^2(1-y)^2}{8s h^2},\qquad
 \sin^2\phi\ge\frac{s^2 y^2}{4h^2}.
\]
The first inequality follows from
\((1-x)^{-1/2}\ge1+x/2\). Multiplying and integrating gives
\[
 3\int_{K_p\setminus\{l\le r\}}(H^2-W)\,dA
       \ge \frac{\theta s k^2}{80(1+k)^2}(b_p+c_p).
\]
For \(0<l_0\le k\le h_0<1\) use \(\arccos h_0\),
\(\sqrt{1-h_0^2}\), and \(l_0^2/(1+l_0)^2\) in this price.
This improves the finite-bin angular mean comparisons even at
\(\sigma=0\) if \(b_p+c_p\) has positive mass. In the normalized
rows divide the gain by \(2\pi\) for three times the integral.
The shell correction and (4) are alternative charges on the same
kite. Adding them together would count the extra region twice.
