# Three actual closing walls at a common transverse maximum in dimension nine

Let \(p,q\) be diameter endpoints and \(v\) a vertex farthest from their line in a hypothetical compact chamber. All comparisons use this same \(p,q,v\). The marked spherical Gram is \(G\), \(X=G^{-1}l,\ Y=G^{-1}m,\ a=-rp\cdot v,\ b=-rq\cdot v,\ r=1/(-p\cdot q)\). Here \(l_j=-rp\cdot n_j,\ m_j=-rq\cdot n_j\) for outward normals \(n_j\) of the numbered walls through \(v\). Hence \(X,Y\ge0\), \(rp=av-\sum X_j n_j,\ rq=bv-\sum Y_j n_j\). In particular
\[
 X^TGX=a^2-r^2,\quad Y^TGY=b^2-r^2,\quad X^TGY=ab-r.
\]
These are pointwise identities for the geometric lift. The edge length cap below follows by expanding the squared perpendicular projection at the other endpoint of that edge. [Edge cap and conventions](compact_transverse_neighbour_cut.md)

## The row

Put \(r_*=1/10000,\ a_*=(1+r_*)/2,\ t=(1-r_*)/2\).
Let \(o=(47,60,60)/97,\ e=367t/601\), and let \(d\) equal \(t/601\) times
\(66(2,4,4,4,2,2)+132(2,4,6,8,4,4)\).
Write \(C_{ij}=-G_{ij}\), and let \(C^*_{ij}=1/2\) on the five bonds \(01,12,23,34,35\), zero elsewhere (\(i<j\)). For subscripts \(D,s\) select coordinates \(0,\ldots,5\) and \(6,7,8\), respectively. With \(\epsilon=10^{-10}\) set
\[
 B=100\sum_{i<j}(C_{ij}-C_{ij}^*)^2+
 \epsilon^{-2}\left[(a-a_*)^2+(b-a_*)^2+(r-r_*)^2+
 \sum_{F=X,Y}\big(\|F_D-d\|_2^2+(o\cdot F_s-e)^2\big)\right].
\]
We show \(B\ge1\) for every actual mark. Its expectation minus the cell mass is an affine scalar in the existing joint moments. Endpoint exchange fixes the expression. The same inequality applies for all orderings of the walls and in all three diameter cells.

## Which first neighbours can occur

Suppose \(B<1\). The gaps between the bond values \(0,1/2,1/\sqrt2,\ldots\) force the numbered diagram \(D_6+3A_1\). Let \(D=G^{-1}\), \(g_k=(X_k+Y_k)/(a+b)\), and \(i\in\{6,7,8\}\). The actual first neighbour on \(i\) is at distance \(L_i>0\). Set \(x_i=\sinh L_i,\ t_i=\tanh L_i\). By the transverse comparison with this neighbour,
\[
 t_i\le U_i=\frac{2[(b-ra)X_i+(a-rb)Y_i]}
 {2ab-r(a^2+b^2)+2X_iY_i-r(X_i^2+Y_i^2)} .
\]
The denominator is positive. The interval derivation below gives

| \(i\) | \(g_i>\) | \(U_i<\) | \(x_i<\) |
|---|---:|---:|---:|
| 6 | .281 | .57 | .70 |
| 7,8 | .363 | .677 | .925 |

Every \(g_k\) on \(D_6\) exceeds .65. A compact chamber is simple, so the other endpoint on each outgoing edge introduces one facet. For its unit normal \(w_i=s_i v+u_i\), with \(u_i\perp v\), put \(c_k=-n_k\cdot w_i\ge0\). Here \(s_i>0\), \(t_i=s_i/c_i\), and \(\|u_i\|^2=c^TDc=1+s_i^2\). Write \(b_i=c_D^TD_Dc_D+\sum_{j\in s,\ j\ne i}c_j^2\). The old link splits at the singleton \(i\), giving \(s_i=x_i\sqrt{1-b_i}\) and \(b_i<1\). Both endpoints of the diameter belong to the halfspace of \(w_i\), hence \(s_i\ge\sum c_k g_k\). In particular
\[
 \sum_{k\ne i}c_k g_k\le x_i\sqrt{1-b_i}(1-g_i/U_i).
\]

* A common closer on \(i,j\) would give \(g_i/U_i+g_j/U_j\le1\). All three pairs contradict the table.
* Any \(D_6\) contact would cost \(c_k g_k>.325\) and give \(b_i\ge1/2\) since \(D_{kk}\ge2\) and \(D\) is entrywise nonnegative. Two other singleton contacts would cost at least \(\sum_{j\in s,\ j\ne i}g_j/2\) and give \(b_i\ge1/2\). Both lower bounds exceed the right side of the preceding inequality at the displayed extremes. Here and below a contact means a nonzero Gram magnitude.
* If \(j\) is another singleton, its distinct actual closer with bond vector \(c'\) has \(c'_j=s_j/t_j>s_j\). The inequality \(w_i\cdot w_j=-s_is_j+c^TDc'\le0\) forces \(c_j\le s_i\). Thus \(c_j^2\le x_i^2(1-c_j^2)\), so \(c_j\le t_i<1/\sqrt2\). Every positive contact on a retained axis has order three.

Consequently each closer is pure or has one extra contact of magnitude \(1/2\). Write \(i\to j\) in the latter case. With an arrow \(s_i\ge1/2\), so \(c_i^2=3/4+s_i^2\ge1\). Equality would give parallel facets, excluded in a compact chamber. Without an arrow \(c_i^2=1+s_i^2>1\).

Opposite arrows between \(i,j\) are impossible. Their spatial overlap would exceed \((1+1)/2=1\), while \(s_i s_j<1\). For an arrow \(i\to j\), the overlap is exactly one half times the released contact of \(j\): its only extra contact, if present, is on the third axis. Therefore
\(0\le-w_i\cdot w_j=s_i s_j-c'_j/2<.925^2-.5<.5\).
The Coxeter spectrum forces zero, hence \(s_i=1/(2t_j)\). There is no arrow out of 6 since \(.70\sqrt{3/4}<1/(2\cdot.677)\), and none into 6 since \(.925\sqrt{3/4}<1/(2\cdot.57)\).

The pure closer at 6 has zero spatial overlap with the other two. Both \(s_6s_7,s_6s_8\) are positive and \(<.70\cdot.925<1/\sqrt2\). Both equal \(1/2\). Put \(s=s_7=s_8\). If \(7\to8\), its target is pure, so \(s=1/(2t_8)\) and \(t_8=s/\sqrt{1+s^2}\). This gives \(4s^4-s^2-1=0\) and
\[
 t_7^2=\frac{1+\sqrt{17}}{7+\sqrt{17}}>.677^2.
\]
The reversed arrow gives the same contradiction. All three closers are pure.

## The compulsory second vertex

Now \(s^2=-w_7\cdot w_8\) is a positive Coxeter magnitude less than one. Magnitude \(1/2\) would give \(s_6=1/\sqrt2>.70\). Thus \(s^2\ge1/\sqrt2\), for every possible remaining label, and \(\tau=t_7=t_8\ge\sqrt{\sqrt2-1}>.6435\). On these isolated axes the inward unit edge tangents are \(d_i=-n_i\). The ray \(y=v+\tau(d_7+d_8)\) is future timelike since \(s^2<1\). It lies on the seven retained old walls and the two closers. Its expression
\[
 y=(1-2\tau^2)v+\frac{\tau}{\sqrt{1+s^2}}(w_7+w_8)
\]
has positive coefficients. Every other chamber wall has nonpositive product with each term. Thus this is a vertex of the full chamber regardless of further walls. Independence follows from the seven retained old normals orthogonal to the two closers and the positive-definite two-wall Gram.

Put \(P=X_7+X_8,\ Q=Y_7+Y_8\). Expanding the squared perpendicular projection of \(y/\sqrt{1-2\tau^2}\) shows it exceeds the projection at \(v\) precisely when
\[
 \tau[4ab-2r(a^2+b^2)+2PQ-r(P^2+Q^2)]
 -2[(b-ra)P+(a-rb)Q]>0 .
\]
This expansion is the one-edge cap applied to \((d_7+d_8)/\sqrt2\) with Klein edge parameter \(\sqrt2\,\tau\). The following bounds certify strict positivity. This contradicts the choice of \(v\).

## Rational bounds on the full sublevel set

Put \(a_\pm=a_*\pm\epsilon,\ r_\pm=r_*\pm\epsilon,\ \lambda_\pm=2e\pm2\epsilon,\ z=2d\).
Let \(S=X_s+Y_s,\ \lambda=o\cdot S\) and denote the \(D_6\) Gram by \(G_D\). Expanding the three pointwise identities at the beginning, using \(\lambda\ge\lambda_->0\), positivity of \(G_D\), and \(\|(X_D+Y_D)-z\|_\infty<2\epsilon\), gives
\[
 \|S-\lambda o\|^2\le H=(2a_+)^2-2r_-^2-2r_--z^TG_Dz+
 4\epsilon\|G_Dz\|_1-\lambda_-^2,\qquad
 \|X_s-Y_s\|^2\le J=(2\epsilon)^2+2r_+-2r_-^2 .
\]
For each singleton coordinate \(i\) define
\(l_i=\lambda_- o_i-\sqrt{(1-o_i^2)H}\),
\(h_i=\lambda_+ o_i+\sqrt{(1-o_i^2)H}\).
Then \(l_i\le S_i\le h_i\) since \(S-\lambda o\perp o\). The coordinate order of \(o\) here is \(6,7,8\).
With \(A_1=2a_-^2-2r_+a_+^2-(1+r_+)J/2\), \(A_2=(1-r_+)/2\),
\[
 U_i\le \frac{2a_+S_i}{A_1+A_2S_i^2}\le
 \frac{2a_+h_i}{A_1+A_2 h_i^2},\qquad g_i\ge l_i/(2a_+).
\]
The last rational function increases since \(A_1>A_2h_i^2\). The bounds follow by using upward rational square-root enclosures in \(l_i,h_i\).
For the diagonal put \(L=l_7+l_8,\ K=h_7+h_8\). Then \(L\le P+Q\le K,\ (P-Q)^2\le2J\). A strict positive lower bound for the displayed projection comparison is
\[
 .6435[4a_-^2-4r_+a_+^2+(1-r_+)L^2/2-(1+r_+)J]-2a_+ K.
\]
The checker uses exact rational arithmetic for all inequalities, including positivity of the bracket and the strict endpoint and bond gaps. The old 601 point has all penalty terms zero in expectation, including the two singleton-axis projection variances. The row can therefore separate its actual stored moment vector independently of a choice of representing measure. Other parent points must be priced separately. [Row compiler and analytic control](compact_mixed_singleton_owners.py)
