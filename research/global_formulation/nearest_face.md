# One linear constraint for an entire face

The [diagonal argument](nearest_diagonal.md) has a version for every
finite vertex and every choice of released incident walls. Its input
is an inverse Gram matrix. No list of possible vertices of the face is
needed.

## A linear bound on the face

Use the same minimum slack functional \(F\) as in the
[geometric reduction](nearest_wall.md). At a finite unit vertex \(q\)
write \(G\) for the full incident Gram matrix and \(\omega_i\) for
the duals. Set \(C=G^{-1}\) and \(d_i=C_{ii}\) in this note, so
\(d_i\) here is a **squared** length. Release a set \(J\) of incident
walls, retaining the others. Coordinates on the resulting face are
the slacks \(\ell_i\) in the section \(q-w\), where
\(w=\sum_{i\in J}\ell_i\omega_i\), \(\ell\ge0\).
Use \(B=F(q)\), and let \(b\ge0\) be a lower bound on \(F(q-w)\)
throughout the face.

At each vertex a positive \(\ell_i\) is at least \(b\). Since all
entries of \(C\) are nonnegative,
\[
     b\,d_J^\top\ell\le\sum_{i\in J} d_i\ell_i^2
               \le\ell^\top C_{JJ}\ell\le1 .
\]
The two outer expressions give a linear inequality. It extends to the
entire face by convexity, using the same section for finite and ideal
vertices.

## A point that every such face contains

Choose any nonzero vector \(u\) by the following LP. Maximizing \(P\)
gives the strongest row of this form.
\[
             P=d_J^\top u,\qquad u\ge0,\qquad C_{:J}u\le d .
\]
The last inequality includes the retained indices. This small LP is
bounded because each \(u_j\le1\). Set
\[
 h=\min(B,1),\qquad
 \alpha=\min\left\{\frac{h}{2(1+h^2)},\frac1{\sqrt{(1+h^2)P}}\right\}.
\]
Then \(\ell=\alpha u\) is in the face. Indeed its displacement has
squared norm at most \(\alpha^2P\le1/(1+h^2)<1\).
Every incident wall satisfies its required inequality. For a missing
wall \(g=Lq-v\), the contacts \(\beta_i=v\cdot f_i\) are zero or
at least \(1/2\), and \(L\ge B\). Consequently
\[
 v\cdot w=\alpha\beta^\top C_{:J}u
    \le\alpha\beta^\top d
    \le2\alpha\beta^\top C\beta=2\alpha(1+L^2).
\]
For \(h\le L\le1/h\) this is at most \(L\). For \(L\ge1/h\)
use \(v\cdot w\le\sqrt{(1+L^2)/(1+h^2)}\le L\).
This checks every original wall. Evaluating the linear bound at this
one point gives the necessary constraint
\[
                           b\alpha P\le1 .                    \tag{15}
\]

## Eliminating the parameters

At the finite mark \(q=p\), \(B=A\) and we can take
\(b=A(1-\|x_I\|)\), where \(I\) consists of all components meeting
\(J\). In the notation of the [energy LP](nearest_wall_lp.md),
(15) immediately gives
\[
                \sum_{T\in I} e_T
                   \ge m\left(1-\frac1{A\alpha P}\right)_+^2 .
\]
A uniform lower bound on \(A\) suffices since \(A\alpha\) is
nondecreasing. For a different vertex one must transfer the original
\(F\) there. For example, if \(B\ge b>0\) with \(b\le1\), replace
\(h\) in the proof by \(b\). Then (15) implies
\[
                         P\le 2(1+b^2)/b^2 .
\]
Indeed if \(P\) exceeds this threshold, *both* expressions for
\(b\alpha P\) before taking the minimum exceed one.

There are useful explicit feasible choices on a union of components.
The objective adds across them.

* For a singleton take \(u=1\), contributing one.
* A node \(j\) of maximal inverse diagonal in a component gives
  the feasible choice \(u_j=1\), others zero, if
  \(C_{ij}\le C_{ii}\) for every \(i\) in that component. For \(B_r\)
  choose the last simple stem node \(r-1\). Its column has entries
  \(2i\) on the stem and \(\sqrt2(r-1)\) at the terminal node,
  whose diagonal is \(r\). Thus that column needs scaling for \(r\ge4\).
  Scaling it by \(r/(\sqrt2(r-1))\) in that range gives \(\sqrt2 r\).
* For \(A_r\) put \(N=r+1\). Then \(d_i=2i(N-i)/N\).
  The second difference gives \(Gd=(2/N)\mathbf1\), so this choice
  of \(u\) saturates all the rows. It is optimal by symmetry of \(C\)
  and self-duality of these multipliers. Its contribution is
  \(2r(r+2)/(3(r+1))\).

These are test vectors for an analytic inequality. This argument
does not create a production LP or depend on a numerical optimum.

## One arbitrary dihedral component and isolated walls

For a concrete application suppose \(n\ge22,\ A\le1/100\) and
the mark consists of one \(I_2(m)\), \(m\ge3\), and \(n-2\)
isolated walls. The [gap](nearest_gap.md) forces the opposite wall
\(c=Ap-\sqrt{1+A^2}f\) on a singleton. Among the other singleton
directions choose \(u\) with \(y=x\cdot u\le1/\sqrt{n-3}\).
Follow the [orthogonal argument](nearest_diagonal.md) along \(u\).

If the endpoint is finite, the switch there still applies. The
residual cost \(Q\) uses the inverse Gram matrix on the retained
nodes. Each positive contact costs at least \(1/4\), so at most
three singleton components can be affected. At least \(n-7\ge15\)
remain among the original singleton nodes other than \(u,f\).
On their face the same lower bound is
\[
            b\ge(1-10^{-4}-1/\sqrt{19})/\sqrt3-1/100>43/100 .
\]
Thus \(P\ge15\) contradicts (15) with \(b=43/100\).

If the endpoint is ideal, use the same link, variances \(V_T\)
and expected distances \(H_T\) as in the orthogonal argument.
All extra wall coefficients \(G_T\) are at least \(1/(2A)\).
For factors consisting of retained isolated axes and one extra
wall the same bound \(V_T/(G_T H_T)\ge r_T/4\) holds.

For the factor containing \(I_2(m)\), except when \(m=6\), we show
\[
                V_T/(G_T H_T)\ge r_T/4-1/18 .
\]
Let \(g=G_T(p-u)-v\) be its extra wall, with \(\|v\|=1\).
The contacts with the dihedral pair are \(\beta_1,\beta_2\)
and at least one is positive. With \(K=\cos(\pi/m)\), they cost
\[
       (\beta_1^2+2K\beta_1\beta_2+\beta_2^2)/(1-K^2).
\]
The remainder of the unit cost is a sum of squared contacts on
isolated axes. Here is the complete calculation.

* With both contacts present the minimum is \(1/(2(1-K))\ge1\),
  forcing \(m=3\) and two half contacts. The link triangle has
  side \(2G_T/\sqrt3\) and all altitudes \(G_T\).
  Its uniform vertex distribution gives the ratio \(4/9\).
* With one contact \(\beta\) we must have \(m\le6\).
  For \(m=3\), contacts \(1/2,1/\sqrt2,\cos(\pi/5)\) leave
  \(2/3,1/3\), or a positive remainder below \(1/4\), respectively.
  None is a sum of allowed squares. The next contact \(\sqrt3/2\)
  gives unit cost. For \(m=4\) the possibilities are \(1/\sqrt2\)
  alone or \(1/2\) with remainder \(1/2\). For \(m=5\) only
  \(1/2\) fits and the remainder is strictly between \(1/4\) and
  \(1/2\). For \(m=6\) a half contact gives unit cost.
* For one contact of unit cost on the pair, use the origin and
  the vertex in the direction dual to the untouched node equally.
  The direction has cosine \(K\) with \(v\), so the distance is
  \(G_T/K\) and the omitted altitude there is
  \(G_T\sqrt{1-K^2}/K\). The ratio is
  \(1/(2K(K+\sqrt{1-K^2}))\). This is at least \(1/2\) for
  \(m=3,4\). For \(m=6\) retain the separate estimates
  \(V_T=G_T^2/3,\ H_T\le4G_T/5\).
* For \(m=4\) with remainder \(1/2\), the additional contacts
  are one \(1/\sqrt2\) or two half contacts. Use the vertex along
  the untouched dihedral direction and one along a contacted
  singleton direction, with equal weights. The first has length
  \(2G_T\) since its unit direction has scalar product \(1/2\)
  with \(v\). Its omitted altitude is \(\sqrt2 G_T\).
  The singleton vertex lies in an orthogonal direction at distance
  \(\sqrt2 G_T\) or \(2G_T\) respectively, equal to its omitted
  altitude. Thus \(V_T/G_T^2=3/2\) or 2, and \(H_T/G_T\le2\).
  The ratios are at least \(3/4\) or 1 for ranks 3 or 4 respectively.

To combine the estimates let \(M=1/(2A)\) and \(s=\min H_T\).
For \(m\ne6\) we obtain
\[
        \sum V_T\ge ((n-1)/4-1/18)Ms\ge(187/36)Ms .
\]
For \(m=6\) the other factors have \(H_T\ge G_T\ge M\), so they
supply at least \((19/4)M\max(M,s)\). When \(s\le19M/20\) this
and \(M^2/3\) from the dihedral factor already suffice. When
\(s\ge19M/20\), that factor supplies at least \(25s^2/48\),
again giving the displayed lower bound.

Finally \(F(p-u)\sum V_T<2s\) from the vertical edges implies
\[
      1-1/\sqrt{19}\le 1-y <144/187 ,
\]
which is impossible. The [checker](../../scripts/check_nearest_face.py)
verifies the constants. This application leaves open marks with more
general component structure and other ranges of \(A\).
