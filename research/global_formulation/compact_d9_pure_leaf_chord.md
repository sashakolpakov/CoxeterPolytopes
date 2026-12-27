# Two pure leaves near reciprocal contact .64 at order four

Use the selected diameter pair, opening reductions and the long
attachment of order four at a \(D_9\) end \(p\) as in the
[order-four prism argument](compact_d9_four_face.md). Suppose the
two leaf closers \(T_8,T_9\) have no retained contacts. Put
\(a_i=-T_i\cdot n_i,\ y_i=1/a_i\) for \(i=8,9\).
The following conclusions use the closed band
\[
                    .639\le y_8,y_9\le .641 .
\]
Decimals stand for rational numbers. Write
\(r=\operatorname{sech}d(p,q),\ H=rq-p,\ F(X)=-rq\cdot X\).

**Necessary wall.** The common perpendicular of \(T_8,T_9\)
is an actual edge. Besides the seven old stems it retains a single
wall \(J\) perpendicular to both closers. Among the seven stems,
\(J\) either has no contact or has one simple contact with \(n_1\).
In the second case the two vertices of the edge force a further
linear restriction given below. The band is local and neither
alternative is asserted to occur.

The [polygon test](compact_walls/polygon.hpp) already allows a
wall joining the sides and tests the individual wall height.
The [strip bound](compact_walls/projections.md#a-strip-across-the-common-perpendicular)
uses a point somewhere on the common perpendicular. Here we use
both feet and the ridge at the opposite end of the original third
edge. When the perpendicular itself is a side, we also use the
two edges leaving its ends in the common direction releasing \(n_7\).

## Bounds in the plane of the two leaves

Take the [standard frame](compact_high_second_hub.md#notation-and-two-bounds)
and put \(v=(e_1+\cdots+e_8)/\sqrt8\).
Use signs \(+,-\) for \(8,9\), respectively. Thus
\[
 T_i=h_i p+a_i(2v\pm e_9/\sqrt2),\qquad
 h_i=\sqrt{4.5a_i^2-1},\qquad
 d=-T_8\cdot T_9=h_8h_9-3.5a_8a_9,\qquad D=d^2-1.
\]
We have \(1.56<a_i<1.565,\ 1.433<d<1.45\).
Indeed \(d\) increases in both arguments since \(h_i/a_i>\sqrt{3.5}\)
and \(h_i'>\sqrt{4.5}\). On the diagonal it is \(a_i^2-1\).
Write
\[
 E_8=(dT_8+T_9)/\sqrt D,\qquad E_9=(T_8+dT_9)/\sqrt D .
\]
These are the two feet. They are future unit vectors in the chamber
by direct products with \(T_8,T_9\), acuteness at all other walls
and their signs against \(p\). They retain all seven stems.
The outward unit tangent perpendicular to their chord in the
plane retaining those stems is
\[
 U=\kappa(p+xv+z e_9),\qquad
 f_i=h_i/a_i=\sqrt{4.5-y_i^2},\qquad
 x=(f_8+f_9)/4,\quad z=(f_8-f_9)/\sqrt2,\quad
 \kappa=(x^2+z^2-1)^{-1/2}.
\]
In particular \(p\cdot U<0,\ U\cdot T_i=0\).
By squaring the positive endpoints one obtains
\[
 \begin{gathered}
 2.02215<f_i<2.0228,\quad
 1.011075<x<1.0114,\quad |z|<.00046,\quad 6.60<\kappa<6.71,\\
 1.666<P_i:=-n_i\cdot U=\kappa(x/4\pm z/\sqrt2)<1.7,\quad
 |P_8-P_9|<.00437 .
 \end{gathered}
\]

For the opposite comparison set \(S=H_1+H_2+H_3\),
\(H_j=H\cdot e_j\). At the vertex \(Z\) of the order-four prism
retaining \(n_1,n_2,W_2\), write
\[
 A=(2\sqrt2+3)/\sqrt2,\qquad B=\sqrt{5/2+2\sqrt2},\qquad
 Z=A p+B(e_1+e_2+e_3).
\]
The face retaining this \(B_3\) is compact Coxeter. Indeed
its projected facets have the three attachments in the
[projection table](compact_d9_four_face.md#projecting-off-the-first-three-walls).
The possible normal lengths after projection are \(1,1/\sqrt2,1/2\).
Two attached normals cannot meet after projection, since the
inverse-Gram correction alone reaches the product of these lengths.
With exactly one attached normal a meeting cosine can only be zero
or \(1/\sqrt2\), and two perpendicular-to-\(B_3\) normals keep their
original angle. The projection of \(rq\) off these three walls,
after normalization, is in this face by inverse positivity and
acuteness. Before normalization its negative square is
\(F(Z)^2-\sum_{j=4}^9 H_j^2\). Thus the
[six-dimensional radius estimate](compact_walls/projections.md#full-coverage-at-143-over-200)
and \(F\le1\) on the face give
\[
           (A-BS)^2+S^2/3\le1+57/200 .
\]
In fact the face contains a point at distance cosine at least
\(\sqrt{200/57}\) from that normalization. The left side is
decreasing through \(S=1.45\) and exceeds the right side there.
Hence \(S>1.45\).

For \(|w|\le.07\), Cauchy now gives
\[
 H\cdot v+wH_9\le
 \frac{S+\sqrt{5+8w^2}\sqrt{1-S^2/3}}{\sqrt8}<.948 .
\]
The upper expression decreases in \(S\) on this range, and
using \(w=0\) gives \(H\cdot v<.946\). In particular
\[
                       F(U)>.28,\qquad F(E_i)>.44 .             \tag{1}
\]
For the former use \(6.60(1-1.0114\cdot.946-.00046)>.28\).
For the latter, each foot has time \(c>7.3\) by
\(2.433\sqrt{4.5(1.56)^2-1}/1.05>7.3\); its last coordinate
has absolute value below \(.5\) by
\((1.45\cdot1.565-1.56)/\sqrt{2(1.433^2-1)}<.5\).
The coefficient of \(v\) is positive and exceeds \(7.2\).
Thus the upper comparison with \(|w|<.07\) applies and
\(F(E_i)\ge c-.948\sqrt{c^2-1}>.44\).

## Two rays at the feet

We give the common computation for two applications. Suppose a unit
direction \(V\) perpendicular to both \(T_i\) gives feasible initial
rays at both feet. Write \(\tau_i\) for the tangent of the length
before first reaching a new wall, in the hyperbolic tangent
convention. Denote the corresponding closers by \(R_i\).
Let \(L=\langle T_8,T_9\rangle\) and assume their residual components
in \(L^\perp\cap V^\perp\) have nonnegative mutual product.
In each use this subspace is spanned by the same seven retained
normals, giving the sign by inverse positivity.

If the closers are distinct, then \(\tau_8\tau_9\ge1/d\).
In detail \(E_9=dE_8-\sqrt D\,T_8\). In \(L\) the projected
closers are \(hE_8-bT_8,\ h'E_9-b'T_9\), where \(h,h'>0\)
are their heights at their starting feet and
\(b=-T_8\cdot R_8,\ b'=-T_9\cdot R_9\) are nonnegative.
Neither opposite base wall cuts the ray, since its product starts
strictly negative and \(V\) is perpendicular to it.
Acuteness gives \(b d\le h\sqrt D\) and
\[
 (V\cdot R_8)(V\cdot R_9)
  \le dhh'+dbb'-\sqrt D(hb'+h'b)\le dhh'.
\]
Incidence gives \(\tau_8=h/(V\cdot R_8)\) and its counterpart.

For a shared closer \(R_8=R_9=R\) put
\(l=-T_8\cdot R,\ m=-T_9\cdot R,\ Q=l^2+2dlm+m^2\).
Let \(b_0\) be the squared norm of the residual in
\(L^\perp\cap V^\perp\). The two heights are
\((dl+m)/\sqrt D,(l+dm)/\sqrt D\), so
\[
 \tau_8\tau_9=\frac{(dl+m)(l+dm)}{Q+D(1-b_0)}.
\]
If \(l,m>0\) then \(Q\ge(d+1)/2\) and \(lm\le Q/(2d+2)\).
The numerator is \(dQ-Dlm\), giving
\[
            \tau_8\tau_9\ge\frac{d+1}{4d-2}>.64 .              \tag{2}
\]

## The chord must itself be an edge

Suppose there is no further wall perpendicular to both \(T_i\).
Any additional wall through a foot would meet both \(T_i\)
orthogonally by the positive coefficients of that foot. Thus
both feet admit the direction \(V=U\), retaining the seven stems
and the respective leaf closer. The old stems span the residual
space in the preceding computation. Compactness gives finite ray
lengths. At either foot the endpoint requires
\[
               F(E_i)+\tau_i F(U)\le\sqrt{1-\tau_i^2}.
\]
By (1) this forces \(\tau_i<.77\), since
\(.44+.77\cdot.28>\sqrt{1-.77^2}\). The two-ray comparison
leaves only a common wall with one zero contact. Assume \(l=0\);
then \(m>0\). We have
\[
     \tau_9^2=\frac{d^2m^2}{m^2+D(1-b_0)} .
\]
The wall meets \(T_9\), so \(m^2+b_0<1\) by sphericity with
the seven stems. A nonzero \(b_0\) costs at least \(7/16\)
by the inverse \(A_7\) diagonal. If \(m\ge1/\sqrt2\) or
\(b_0\ge7/16\), then
\(\tau_9^2\ge d^2/(1+(9/4)D)>.77^2\). The only remaining
case is \(m=1/2,\ b_0=0\). Then
\[
 R=\frac{E_8}{2\sqrt D}+\sqrt{1+1/(4D)}\,U,\qquad
 F(R)>.44/(2\cdot1.05)+.28>.42 ,
\]
contrary to the [unit wall cap](compact_surviving_openings.md).

Consequently a further perpendicular wall \(J\) exists. The
midpoint of the chord retains the seven stems and \(J\), and
no further wall since the chord has positive length and the
polytope is simple. At the feet the additional normals are
\(T_8,T_9\) respectively. Thus the chord is an actual edge.

## The only possible attachments

The eight retained normals form a spherical extension of the
path \(n_1,\ldots,n_7\). A cycle is impossible. For a contact
\(\beta\) at position \(j\) the projection cost on the stem
span is \(b_0=\beta^2 j(8-j)/4<1\).
Thus one can have a simple bond at \(1,2,3,5,6,7\), a double
at 1 or 7, or no bond. The residual of \(J\) off the stems
is \(\sqrt{1-b_0}U\), since \(p\cdot J<0\).
The stem component is
\[
   v_j=\sqrt2\beta\left(e_1+\cdots+e_j
                          -\frac{j}{8}(e_1+\cdots+e_8)\right).
\]
Therefore \(c_i=-J\cdot n_i=\sqrt{1-b_0}P_i-j\beta/8\) at
both leaves. For no bond set \(b_0=0,\ v_j=0,\ j\beta=0\).
Here are strict enclosing intervals from the bounds on \(P_i\).

| Stem bond | Interval for \(c_i\) |
|---|---|
| simple 2 | \((.708,.725)\) |
| simple 3 | \((.229,.238)\) |
| simple 5 | \((.104,.113)\) |
| simple 6 | \((.458,.475)\) |
| simple 7 | \((.812,.838)\) |
| double 1 | \((.5005,.514)\) |
| double 7 | \((-.031,-.017)\) |

Each interval misses the Coxeter spectrum. The two alternatives
left require respectively
\[
       F(U)\le .42,\qquad
       \tfrac34 F(U)-(H_1-H\cdot v/\sqrt8)/\sqrt2\le .42 .
\]

## An extra inequality for the simple bond at 1

Now \(J,n_1,\ldots,n_7\) form an \(A_8\). At both feet release
\(n_7\) in this component. Its inward unit dual \(V\) is the
same at both ends and perpendicular to \(T_8,T_9\). The residual
block consists of the first seven nodes of this \(A_8\).
We show
\[
       F(E_8)+F(E_9)\le 1.2+1.6\,rq\cdot V,\qquad
       rq\cdot V=\frac{F(J)+\sum_{j=1}^7(j+1)F(n_j)}6 .       \tag{3}
\]

It suffices first to show \(\tau_8\tau_9>.64\).
For the missing case of (2) suppose there is a common wall
with \(l=0,\ 0<m<1\), interchanging the endpoints if necessary.
Both zero would put a further wall through both feet.
In this case
\[
 R=\frac{m(dT_8+T_9)}{D}+v_R,\qquad
 v_R=-q_0 J-\sum_{j=1}^7 q_j n_j,\qquad q_j\ge0,\qquad
 \|v_R\|^2=1+m^2/D<2 .
\]
The signs follow from inverse positivity, and
\(q_0\le\sqrt{(16/9)\|v_R\|^2}<2\).
The contacts with the two old leaves are
\[
       l_8=a_8dm/D-q_7/2-c_8q_0,\qquad
       l_9=a_9m/D-q_7/2-c_9q_0 .
\]
The shared wall differs from both old leaves because those
have a dotted contact with one of the two retained end walls.
The inverse entries for the last column of \(A_8\) are \(16/9\)
at \(n_7\) and \(2/9\) at \(J\). Thus
\[
   V\cdot n_9=\frac{8/9+2c_9/9}{4/3}>.86,\qquad
   V\cdot R>\frac{dm}{\sqrt D}.
\]
Here \(c_i=.75P_i-1/16>1.187\), and the second inequality is
incidence at the farther foot. The component of \(v_R\)
perpendicular to \(V\) pairs nonnegatively with \(n_9\) by
inverse positivity on the retained seven nodes. Hence
\[
 0\le l_9< m\bigl(1.565/D-.86d/\sqrt D\bigr)<.5
\]
using \(D>1.053\) and \(d/\sqrt D>1.45/1.05\).
This forces \(l_9=0\). But
\[
 .630 m-.007 < l_8-l_9 < .650 m+.007 .
\]
Indeed \((a_8d-a_9)/D=a_8/(d+1)+(a_8-a_9)/D\),
\(|a_8-a_9|<.005\) and \(|c_8-c_9|<.75\cdot .00437\).
For \(m=1/2,1/\sqrt2\) the interval lies strictly between
zero and \(1/2\). For \(m\ge\cos(\pi/5)>.809\) it lies
strictly between \(1/2\) and \(1/\sqrt2\). This proves (2)
for the two actual rays at this edge.

Finally set \(u=rq\cdot V\le1\) by Cauchy in either foot's
tangent space. The endpoint comparison gives
\(F(E_i)\le f(\log\tau_i)\), where
\(f(z)=u e^z+\sqrt{1-e^{2z}}\). On \(.64\le t=e^z<1\),
\[
 f''(z)=ut-\frac{t^2(2-t^2)}{(1-t^2)^{3/2}}<0.
\]
Indeed \(t(2-t^2)>1\) there by concavity and the endpoints
with strict inequality before one. Also \(f\) decreases
for \(t\ge .8\). Each tangent exceeds .64 and their geometric
mean exceeds .8. Concavity gives (3), whose second identity
is the normalized last column of the inverse unit \(A_8\) Gram.

This is a conditional geometric derivation. It requires review
and has not been added to a scientific model.
