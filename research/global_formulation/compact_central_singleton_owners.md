# Mixed singleton neighbours at the two central \(D_6\) marks

Use the three marked singleton axes and the normalization of the [two-node argument](compact_mixed_singleton_owners.md). Define \(B\) there with
\[
 d=(3t/11)(2,4,6,8,4,4),\quad e=7t/11,\quad
 o=(1,2,2)/3\quad\hbox{or}\quad (47,60,60)/97 .
\]
All 36 Gram terms, both endpoint terms, the three scalar terms and \(\epsilon=10^{-10}\) are retained. We prove \(B\ge1\) separately for both choices. Each gives three scalar rows in the original second moments, applying to every actual marked chamber in its diameter cell. Endpoint exchange fixes all six expressions.

## Classification using the three genuine first neighbours

Suppose \(B<1\). The same spectral gaps force the numbered diagram \(D_6+3A_1\). The rational bounds in the previous argument, using the present \(d,e,o\), give the following pointwise enclosures. Each pair gives axis 6 first and either of axes 7 or 8 second. Here \(g_i=(X_i+Y_i)/(a+b),\ U_i\) is the actual transverse edge cap and \(x_i=\sinh L_i\).

| \(o\) | lower bounds for \(g_i\) | upper bounds for \(U_i\) | upper bounds for \(x_i\) |
|---|---|---|---|
| \((1,2,2)/3\) | .198, .412 | .432, .742 | .48, 1.11 |
| \((47,60,60)/97\) | .295, .381 | .583, .697 | .721, .976 |

Every \(g_k\) on \(D_6\) exceeds .544. As before \(w_i=s_i v+u_i\) denotes the closing wall, \(c_k=-n_k\cdot w_i\), \(s_i=x_i\sqrt{1-b_i}\) and \(t_i=s_i/c_i\) at the released singleton. The three owners are distinct since any two satisfy \(g_i/U_i+g_j/U_j>1\).

Axis 6 is pure and no other owner contacts old axis 6. First, any \(D_6\) contact on owner 6 costs \(>.272\) and gives \(b_6\ge1/2\), contradicting \(x_6\sqrt{1-b_6}(1-g_6/U_6)\) with either table row. Next, any contact of an owner \(i\) to a retained singleton \(j\) forces \(s_i\ge1/(2t_j)\). Indeed the spatial overlap of the two distinct owners is at least \(c'_j/2=s_j/(2t_j)\) while \(w_i\cdot w_j\le0\). Its own \(s_i\) is at most \(x_i\sqrt{3/4}\). The table excludes every contact from or into axis 6. This argument allows simultaneous contacts with additional \(D_6\) or singleton axes and arbitrary Coxeter labels.

Both products \(s_6s_j\) for \(j=7,8\) are now positive Coxeter magnitudes below \(1/\sqrt2\), hence both equal \(1/2\). Since axis 6 is pure, \(s_7=s_8=s=1/(2s_6)=1/(2x_6)\). For the first orientation this exceeds the allowed \(x_j\sqrt{3/4}\) with any additional contact, so both remaining walls are pure. For the second orientation it exceeds \(x_j/\sqrt2\), excluding every additional \(D_6\) contact. The only possible other contact is on the remaining large singleton. Its magnitude is at most \(t_j<1/\sqrt2\) by the spatial overlap argument of the two-node proof, hence equals \(1/2\). Reciprocal contacts would have overlap \(>1>s^2\) because each released bond has magnitude \(>1\). There is at most one arrow. With one arrow \(7\to8\), the Gram magnitude to the pure target is \(s^2-\sqrt{1+s^2}/2\), nonnegative and less than \(1/2\), and therefore zero. Reversing 7,8 simply exchanges two equal coordinates of \(o\).

## A compulsory point in each remaining case

When all three walls are pure, \(s^2=-w_7\cdot w_8\) is a positive Coxeter magnitude. If \(s^2=1/2\), the three owners form the affine simple triangle, forbidden in a compact chamber. Thus \(\tau=t_7=t_8\ge\sqrt{\sqrt2-1}>h=6435/10000\). This includes ultraparallel pairs of closing walls. Take \(x=h(d_7+d_8)\). The two known closing-wall inequalities hold since \(h\le\tau\). For all other walls the positive combination
\[
 v+x=(1-2\tau h)v+(h/\sqrt{1+s^2})(w_7+w_8)
\]
proves containment, since \(2\tau h<1\) by the table. The point is timelike. Every point in a compact chamber has line distance bounded by the maximum over its vertices. Indeed the normalized point of a geodesic segment is a positive combination of its endpoints with coefficient sum at most one, so the norm of the transverse projection is bounded by the larger endpoint norm. Iterating gives the bound on the polytope.

For the single-arrow case, \(s^2=(1+\sqrt{17})/8\) and \(s_6=1/(2s)\). The three closing walls meet on the ray \(v+x\) with
\[
 x_6=(1+4s^2)^{-1/2},\quad x_8=s/\sqrt{1+s^2},\quad
 x_7=(s-x_8/2)/\sqrt{3/4+s^2}.
\]
Here \(x=\sum x_i d_i\). All three coordinates are positive and \(\|x\|^2<1\). Write
\(\beta_6=x_6/\sqrt{1+s_6^2},\ \beta_7=x_7/\sqrt{3/4+s^2},\
 \beta_8=(x_8-\beta_7/2)/\sqrt{1+s^2}\).
All are positive. The contact equations give \(\sum\beta_i u_i=x\) and \(u_i\cdot x=s_i\). Thus
\[
 v+x=(1-\|x\|^2)v+\sum\beta_i w_i
\]
satisfies every unknown chamber wall. Its incidences with the three closers and six retained \(D_6\) walls are independent, so it is a finite chamber vertex. Exact interval bounds cover all the displayed square roots.

For both points let \(P=X_s\cdot x,\ Q=Y_s\cdot x\). The sign of the increase of squared transverse distance at \(v+x\) equals the sign of
\[
 (2ab-r(a^2+b^2))\|x\|^2+2PQ-r(P^2+Q^2)
 -2[(b-ra)P+(a-rb)Q].
\]
The checker bounds this expression below by a strictly positive rational, contradicting maximality. Specifically use \(H,J,\lambda_\pm\) from the two-node proof.
Let \(n_\pm\) bound \(\|x\|^2\), \(o_\pm\) bound \(o\cdot x>0\), and put
\[
 L=\lambda_-o_- -\sqrt{(n_+-o_-^2)H},\qquad
 K=\lambda_+o_+ +\sqrt{(n_+-o_-^2)H}.
\]
Then \(0<L\le P+Q\le K,\ (P-Q)^2\le J n_+\). A lower bound for the sign expression is
\((2a_-^2-2r_+a_+^2)n_-+(1-r_+)L^2/2-(1+r_+)Jn_+/2-2a_+K\).
The row compiler and controls use rational arithmetic throughout. [Compiler and endpoint comparisons](compact_central_singleton_owners.py)
