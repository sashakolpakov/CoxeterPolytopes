# Polygon turns with a marked component

Fix a compact hyperbolic Coxeter chamber in dimension \(n=9\) or \(10\).
The same construction applies to the dimension-eight control. Choose
one interior centre \(z\) in the future timelike cone and put
\(F(y)=-z\cdot y\), \(\delta=-z^2\). Use the
[angular model](compact_angular_model.md) and its
[ordered component pairs](compact_angular_retentions.md). The new
inequalities use only columns already present in these models.

## A mark that goes around a polygon

At a vertex with incident walls \(I\), releasing directions \(i,j\)
leaves the walls \(S=I\setminus\{i,j\}\) of a polygon. Its diagram
on \(S\) is the same at all corners. Mark an occurrence of a connected
component of type \(U\) in that diagram. A polygon with three such
components is counted three times. This works even if the component
joins other walls at a vertex and breaks into pieces at the next one.

All dihedral components of label at least five use the single type
\(I_2\) of the angular model. In particular a bond of label five left
over from \(H_3\) or \(H_4\) gives the same mark as an isolated bond of
label six or greater. A dihedral component of any such label becomes
\(A_1\) after one deletion and disappears after two. Thus the type
calculation may represent an isolated bond of label at least five by
five. The metric calculation below retains the whole interval of
possible cosines.

More generally one may weight a polygon by any nonnegative function
of \(S\). For instance the number of retained bonds of label four is
the sum of the marks for types \(B_r,F_4\), and the number of bonds of
label at least five is the corresponding sum for \(I_2,H_3,H_4\).
Each such bond marks a codimension-two face containing the polygon.
The calculation uses only the polygon geometry inside the given
chamber. It requires no Coxeter property of that containing face.

## Two inequalities on the same polygon

Write \(H=F(p)\) at vertex \(p\), \(X_i=F(U_i)\) for the unit
duals of the incident normals, and \(k=U_i\cdot U_j\).
The interior angle of the polygon at this corner is \(\arccos k\).
The inverse Gram matrix has strictly positive entries within each
connected component and zero entries between components, by its
nonnegative walk series. Thus \(k>0\) precisely when the two releases
are in one component. Call such a corner acute. Every other corner
is right. A hyperbolic triangle has angle sum less than \(\pi\), so
two right corners are impossible. A quadrilateral has angle sum less
than \(2\pi\), so it has at least one acute corner. Consequently an
\(m\)-gon has at least \(\max(0,5-m)\) acute corners.

Use the common squared height
\[
 Z^2=\delta+f_S^\top G_S^{-1}f_S,\qquad f_s=F(n_s),
 \qquad D=\frac{(1-k)H^2-(X_i-X_j)^2}{1+k}
\]
with unit outward normals \(n_s\). As in the
[projection argument](compact_all_vertices.md), adding the combination
\(G_S^{-1}f_S\) of retained normals to \(z\) gives a timelike projection
of square \(-Z^2\). The coefficients are nonnegative and every
other wall still has negative inner product with the projection.
The normalized projection \(O\) lies in the polygon interior. The
same argument with one further retained wall puts each perpendicular
foot in the interior of its side. In the Klein model centred at \(O\)
these rays have the directions of the Euclidean outward side normals.
Thus the successive angles \(\Delta\) between them are exterior angles
of a convex polygon. Each lies in \((0,\pi)\) and their sum is \(2\pi\).

For completeness, let \(u,v\) be the two outward unit side normals
in the polygon plane and let \(a=F(u)/Z,\ b=F(v)/Z\). We have
\(u\cdot v=-k\). Put \(w=ab,\ s=a^2+b^2,\ R=\sqrt{1+s+w^2}\).
Resolving the normals relative to \(O\) gives
\(\cos\Delta=(w-k)/R\). The two unit duals in this plane are
\((u+kv)/\sqrt{1-k^2}\) and \((v+ku)/\sqrt{1-k^2}\).
Using \(H^2/Z^2=1+(s+2kw)/(1-k^2)\) gives
\[
 \frac{D}{Z^2}=\frac{1-k}{1+k}+\frac{ks+2w}{(1+k)^2}
 \ \ge\ \frac{R+w-k}{R-w+k}=\cot^2(\Delta/2).
\]
Indeed the two expressions agree at \(s=2w\). With \(w\) fixed
the derivative of the quotient in \(s\) is
\((k-w)/(R(R-w+k)^2)\le k/(1+k)^2\), since \(R\ge1+w\).

The generator uses charges \(L=h Z^2-b D\), with \(b\ge0\), whose
sum on each polygon is nonpositive. There are two constructions.

1. By convexity of \(\cot^2 x\) on \((0,\pi/2)\),
   \(\sum D\ge m\cot^2(\pi/m)Z^2\). Use
   \[
     b=t,\qquad h=1-4(1-t)\mathbf 1_{k>0},\qquad
     5-2\sqrt5\le t\le 5/7 .
   \]
   For \(m\ge5\), \(t\cot^2(\pi/m)\ge1\). For \(m=4\) one acute
   corner reduces \(\sum h\) to at most \(4t\). For \(m=3\) two
   acute corners reduce it to at most \(8t-5\le t\).
   The code uses the two endpoints, rounding the lower one upward.

2. Put \(r=(1+\mathbf 1_{k>0})/5\), so \(\sum r\ge1\).
   For arbitrary \(u>0\) use
   \[
   h=\frac{\arctan u+u/(2+2u^2)}{\pi}-r,\qquad
   b=\frac{u^3}{(2+2u^2)\pi}.
   \]
   The decreasing convex function \(x\mapsto\arctan(1/\sqrt x)\)
   lies above its tangent at \(1/u^2\). Substitution of \(D/Z^2\)
   gives \(L\le Z^2(\Delta/(2\pi)-r)\), proving the assertion.
   The two choices of \(u\) are positive rational approximations to
   \(\sqrt{(1+k)/(1-k)}\) and three quarters of this quantity,
   using a lower cosine bound. The [tangent routine](compact_angular_dual.md)
   rounds the first coefficient down and the second up.

In both constructions a mark multiplies the entire polygon sum by
the same nonnegative integer. All contributions are divided by the
same \(\sum_p H_p^2\) when entering the LP.

## Counting the marked charges with existing variables

At one vertex write \(A_T=\sum_{i\in T}X_i^2\) for each component
occurrence \(T\). Let \(h_0,b_0\) be the coefficients at a right
corner and \(a_0=h_0-b_0\). If the released directions belong to
distinct components, then \(Z^2=H^2-X_i^2-X_j^2\) and
\[
       L\ \ge\ a_0 H^2-h_0(X_i^2+X_j^2).
\]
For directions in the same component \(T\), use the collective bound
\[
 \sum_{i<j\in T} L_{ij}\ \ge\ B_T H^2+\alpha_T e_T+s_T A_T,\qquad
 e_T=f_T^\top G_T^{-1} f_T.                                      \tag{1}
\]
Its coefficients are constructed below.

Fix a component occurrence \(D_0\) supplying the mark. Write
\(o=n-|D_0|\) and let \(m_U(J)\) count components of type \(U\) in
the induced diagram on \(J\). There are exactly three cases.

* **Neither release in \(D_0\).** This occurrence contributes only
  for \(U=D_0\) as a type. The lower bound on all these charges is
  \[
  \binom{o}{2}a_0H^2+
  \sum_{T\ne D_0}\left[
    \left(B_T-\binom{|T|}{2}a_0\right) H^2+
    \alpha_T e_T+\big(s_T-(o-|T|)h_0\big) A_T
  \right].
  \]
  Each direction of \(T\) has \(o-|T|\) partners outside both
  \(T\) and \(D_0\). The internal pairs of \(T\) use (1).
* **Only \(i\) in \(D_0\).** The other direction is orthogonal to
  \(i\). Sum over \(i\in D_0\) the terms
  \[
  m_U(D_0-i)
  \left[o a_0 H^2-h_0\left(oX_i^2+\sum_{T\ne D_0}A_T\right)\right].
  \]
* **Both releases in \(D_0\).** Use the original projection and
  direction columns to sum
  \(\sum_{i<j\in D_0}m_U(D_0-i-j)(h_{ij} Z^2-b_{ij}D_{ij})\).

All inequalities \(T\ne D_0\) here distinguish occurrences. Two
copies of the same type produce two ordered pairs. At fixed component
count \(c\), the ordered pair integrals of \(H^2,e_T,A_T\) are the
columns named `pair`, `charge`, `retained_forward`.
The mass column is symmetric and uses sorted types. The other two
use \(T\) first. The single-component columns `copies` and `axis`
integrate \(H^2\) and \(X_i^2\). Summing over supplying occurrences
and vertices counts each marked corner once. The generator negates
the lower bound on the nonpositive sum to give a nonnegative row.

## Conditional coefficients in (1)

For a single node all three coefficients vanish. For a dihedral pair
of label at least five, \(Z^2=H^2-e_T\) and
\(D\le(1-k_0)H^2/(1+k_0)\) with \(k_0\le(1+\sqrt5)/4\).
Use \(B_T=h-b(1-k_0)/(1+k_0),\ \alpha_T=-h,\ s_T=0\).
This remains valid as the label tends to infinity.

For every other type put \(C=G_T^{-1}\),
\(v_i=C_{i,*}/\sqrt{C_{ii}}\), \(W=\sum_i v_i^\top v_i\).
Then \(A_T=f_T^\top W f_T\). Extend the inverse on \(T-i-j\)
by zeros to a matrix \(C_{ij}'\). Since the other components are
unchanged, \(H^2-Z^2=f_T^\top(C-C_{ij}')f_T\). The exact sum of
internal charges is \(B_T H^2+f_T^\top M f_T\), where
\[
 \begin{aligned}
 B_T&=\sum_{i<j}\left(h_{ij}-b_{ij}\frac{1-k_{ij}}{1+k_{ij}}\right),\\
 M&=\sum_{i<j}\left[-h_{ij}(C-C_{ij}')+
 \frac{b_{ij}}{1+k_{ij}}(v_i-v_j)^\top(v_i-v_j)\right].
 \end{aligned}
\]
Every entry of \(C\) is positive. To prove (1) it therefore suffices
to place the line \(y=\alpha_T+s_T x\) below all the points
\((W_{ad}/C_{ad},M_{ad}/C_{ad})\). Indeed this gives an entrywise
bound on \(M\), which may be evaluated on \(f_T\ge0\).

The code uses the [outward matrix intervals](compact_angular_dual.md).
It bounds \(B_T\) below and, for each point, keeps both endpoints of
the horizontal interval at a common lower ordinate. Both signs of
\(h_{ij}\) and of the difference products are handled before division.
The slope is proposed from the lower convex hull near the trace ratio
\(\operatorname{tr} W/\operatorname{tr} C\). After rounding the slope,
the intercept is recomputed by minimizing \(y-s_T x\) over **all**
endpoints and rounding down. This last step certifies the line
independently of the slope choice.

The fixture control reconstructs the common squared heights and
mark multisets at every corner of the stored compact eight-dimensional
example. It evaluates the generated inequalities in \(\mathbb Q(\sqrt5)\)
using a lower bound on each direction term. In the notation of
[the two side distances](compact_angular_unequal.md), use the upper
endpoint of the cosine interval in \(D=(1-k)(Z^2+c/k)/(1+k)\).
The control checks \(c\ge0\) and verifies that the coefficient
of every such term is positive when the row is written as
\(L\ge0\). Thus a nonnegative lower estimate suffices.
Exclusion of any dimension requires a separate global certificate.
