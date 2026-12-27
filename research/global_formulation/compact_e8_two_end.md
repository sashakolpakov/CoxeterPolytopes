# Opposite walls at both ends of the held \(E_8\) edge

Let \(K=E_8\) and let its edge have ends \(p,p'\), singleton walls
\(n,n'\) perpendicular to \(K\), length \(L\), and \(y_9=\operatorname{sech}L\).
All walls below are the outward unit normals of the same compact nine-polytope.
Take \(C=G_K^{-1}\). For each wall \(w\) outside \(K,n,n'\) define
\(\beta_w=(-e\cdot w)_{e\in K}\) and \(D_w=\beta_w^{\mathsf T}C\beta_w-1>0\).
The normalized projection of \(w\) to \(K^\perp\) is a point of the edge:
its products with all original walls are nonpositive by acuteness and
inverse positivity. Write \(x_w\in[0,L]\) for its distance from \(p\).
[Exterior-wall projection estimate](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8)

For all such walls, including two copies of the same one,
\[
 -n\cdot w=\sqrt{D_w}\sinh x_w,\qquad
 -n'\cdot w=\sqrt{D_w}\sinh(L-x_w),\qquad
 u\cdot v=\beta_u^{\mathsf T}C\beta_v
              -\sqrt{D_uD_v}\cosh(x_u-x_v).
\]
These follow by taking products in the common Lorentz plane of the edge.
Thus all projected distances are distances on a single real interval.
For example if \(h=\cosh L,\ b_w=-n\cdot w,\ b'_w=-n'\cdot w\), the last
identity takes the algebraic form
\[
 (\beta_u^{\mathsf T}C\beta_v-u\cdot v)(h^2-1)
 =b_u b_v+b'_u b'_v+h(b_u b'_v+b'_u b_v).
\]
This uses the same physical labels and the same \(h\) for all pairs.

## A short opening forces a shared wall

Fix \(i\in K\), set \(R=K-\{i\}\), and let \(u,v\) be the first physical
walls opposite \(i\) at \(p,p'\), respectively. Put \(A_w=(C\beta_w)_i/\sqrt{C_{ii}}\)
and \(B_w=\beta_{w,R}^{\mathsf T}G_R^{-1}\beta_{w,R}\).
The unit tangent \(z_i=-N_K C e_i/\sqrt{C_{ii}}\) is the same at both
ends because the two singleton walls are perpendicular to \(K\). It gives
\(z_i\cdot w=A_w>0\) for these opposites. Zero wall height at the new
end of each actual edge gives the opening parameters
\[
 t_i=\tanh L_i=\frac{\sqrt{D_u}\cosh x_u}{A_u},\qquad
 t'_i=\tanh L'_i=\frac{\sqrt{D_v}\cosh(L-x_v)}{A_v}.
\]
Projection along that unit dual gives
\(\beta_u^{\mathsf T}C\beta_v=A_uA_v+\beta_{u,R}^{\mathsf T}G_R^{-1}\beta_{v,R}\)
and \(D_w=A_w^2+B_w-1\). Here \(B_w<1\) by sphericity of \(R+w\).

For distinct walls acuteness and the pair identity imply
\(A_uA_v\le\sqrt{D_uD_v}\cosh(x_u-x_v)\le h\sqrt{D_uD_v}\). Therefore
\[
            u\ne v\quad\Longrightarrow\quad
                    t_i t'_i\ge y_9,\qquad t_i>y_9,\quad t'_i>y_9.
\]
In particular \(t_i\le y_9\) forces the same wall to close the direction
at the other end. When \(u=v=w\), the two actual spherical vertices
\(R+w+n,\ R+w+n'\) give \(b_w^2,b_w'^2<1-B_w\). At least one of
\(b_w,b'_w\) is positive, hence at least \(1/2\). Thus sharing requires
\(B_w<3/4\), and \(B_w\ge3/4\) forces \(t_i>y_9\). The existing
[opening rows](compact_e8_opening_rows.md) record \(t_i\) at the marked
end. The comparison here also uses the physical identity of the wall
at the adjacent endpoint, which need not maximize the chosen functional.

## Finite openings at the long tip

Now \(i=\ell\) is the long tip. At either end a spherical replacement
retaining \(R=E_7\) has its new wall perpendicular to \(R\), or attached
by one simple bond to the old neighbor \(s\) of \(\ell\). Write
\(\gamma=-\ell\cdot w\), finite when \(\gamma=\cos(\pi/m)<1\).
The unit inverse entries \(C_{\ell\ell}=4,C_{\ell s}=6,C_{ss}=12\) give

| Contact to \(R\) | \(A_w\) | \(B_w\) | \(D_w\) |
|---|---:|---:|---:|
| Perpendicular | \(2\gamma\) | \(0\) | \(A_w^2-1\) |
| Attached at \(s\) | \(2\gamma+3/2\) | \(3/4\) | \(A_w^2-1/4\) |

This uses the [complete spherical replacement classification](compact_e8_first_masks.md)
at the two ordinary vertices. No farthest-point condition is used at \(p'\).

* A finite wall perpendicular to \(R\), if distinct from the other closer,
  gives \(h\ge (A_u/\sqrt{D_u})(A_v/\sqrt{D_v})>2/\sqrt3\). Indeed
  \(A_u<2\) on the finite perpendicular side and \(A_v/\sqrt{D_v}>1\)
  for every other closer. Thus \(y_9\ge\sqrt3/2\) forces sharing.
* Two finite attached closers must be distinct since \(B=3/4\). At their
  respective vertices the singleton normal is perpendicular to their
  enlarged \(E_8=R+w\), so their feet are the corresponding endpoints.
  Their cross term from \(R\) is \(3/4\).
  With \(A=A_u,\ A'=A_v\), acuteness gives
  \[
       h\ge\frac{AA'+3/4}{\sqrt{(A^2-1/4)({A'}^2-1/4)}}>\frac{13}{12}.
  \]
  Holding \(A'\) fixed, the derivative has the sign of \(-A'-3A\).
  The expression decreases in both arguments and both are strictly below
  \(7/2\). At \(A=A'=7/2\) its value is \(13/12\).

Consequently, **if \(y_9\ge12/13\) and a finite long-tip wall is attached
to the retained \(E_7\), the opposite-end long-tip wall is dotted.**
If the finite wall is perpendicular to \(E_7\), it is shared. In this
last branch \(D_w<3\). Both endpoint contacts being positive would give
\(L\ge2\operatorname{arsinh}(1/(2\sqrt{D_w}))\) and \(h>7/6\).
Precisely one contact is therefore positive, of square at most
\(D_w(h^2-1)<25/48<\cos^2(\pi/5)\). It has label three or four.

There is a stronger singleton time floor on the attached event.
At \(p\), \(n\cdot w=0\) and \(R+w\) is an \(E_8\) whose long tip is
\(w\). The other singleton \(n'\) has its sole contact with this \(E_8\)
at \(w\); positivity follows from \(L>0\). The exterior-wall projection
bound on this alternate \(E_8\) gives \(4(b'_w)^2\ge4\cos^2(\pi/5)\).
Hence for finite \(\gamma\),
\[
 \tanh^2 L
 =\frac{(b'_w)^2}{D_w+(b'_w)^2}
 \ge\frac{\cos^2(\pi/5)}{D_w+\cos^2(\pi/5)}
 >\frac{\cos^2(\pi/5)}{12+\cos^2(\pi/5)} .
\]
The earlier finite attached estimate used \(1/49\). On a finite
label-eight event above the archived cutoff \(15155/16384>12/13\),
these conditions apply according to the actual \(E_7\) contact. A wall
perpendicular to \(E_7\) can still have a nonzero bond to the physical
singleton. For this label \(D_w=1+\sqrt2\) on the perpendicular branch,
and \(D_w((16384/15155)^2-1)<1/2\); the sole nonzero end contact is
therefore \(1/2\). The attached event permits a dotted closure at the
other end. The source-bound opening ledgers do not exclude a dotted
long-tip closure at this ordinary adjacent endpoint.
[Height coverage](compact_height_certificates.md#the-e_8a_1-case) ·
[Earlier pure label-eight calculation](compact_walls/e8_singleton_length.md).

The [exact control](../../scripts/check_compact_e8_two_end.py) uses the
actual perpendicular edge joining vertices 11 and 12 in the known
eight-dimensional chamber. It constructs the neighboring vertex rays
from the recorded Gram matrix, checks all original wall inequalities,
and compares both physical opposites for each of the seven common axes.
The same-edge identities apply to this lower-dimensional control with
its own spherical retained diagram. It also checks the \(E_8,E_7\)
inverse entries used above.
