# Counting isolated walls at both ends of an edge

This extension keeps every constraint, variable and normalization of the
[angular LP](compact_angular_model.md). We use its actual lift also for the
[ordinary face counts](compact_angular_ordinary_caps.md) and the
[variance of projected signs](compact_angular_projection_signs.md).
Each comparison measures the same chamber with the same centre before
averaging. They therefore hold simultaneously and preserve all 26 free
feature coefficients. This extension uses all meeting labels in
dimensions nine and ten, with dimension eight as a control. Its two
inequalities use only existing measurements. No exclusion is claimed.

## Why change the two prices?

Even in the flag case the [two prices for dimensions eleven and
twelve](compact_angular_uniform.md) cannot prove positivity at every
local vertex in dimension nine by changing their ratio alone. Write the
two vertex contributions as
\[
 A=\sum_{i<j} Z_{ij}^2\big(\Delta_{ij}/2-\pi(1+e_{ij})/5\big),
 \qquad E=\sum_i (1-X_i^2)\big(B(c_i)-\operatorname{artanh} X_i\big),
 \qquad B(c)=\tfrac12\operatorname{arcosh}c .
\]
Here the vertex height is one, \(e_{ij}\) indicates a bond, \(C\) is
the inverse unit Gram, \(c_i=C_{ii}\), \(X_i=(Cf)_i/\sqrt{c_i}\) for
wall heights \(f\), and \(K=C_{ij}/\sqrt{c_i c_j}\). The
[angle formula](compact_angular_perspective.md) gives
\[
 Z_{ij}^2=1-\frac{X_i^2+X_j^2-2KX_iX_j}{1-K^2},\qquad
 \Delta_{ij}/2=\pi/4+\tfrac12\arcsin
   \frac{K-X_iX_j}{\sqrt{(1-X_i^2)(1-X_j^2)}} .
\]
Take \(f^\top C f=1\), the limit of timelike local data obtained
by scaling \(f\) down. These tests make no assertion of global realization.

* For \(A_1^9\) take every \(f_i=1/3\). Then
  \(A=28(\pi/20-\tfrac12\arcsin(1/8))\in(2.63,2.65)\) and
  \(E=-8\operatorname{artanh}(1/3)\in(-2.78,-2.77)\).
* For \(A_3^3\) take every \(f_i=1/\sqrt{30}\).
  Each path has \(X_i^2=(1/5,4/15,1/5)\) and diagonals
  \((3/2,2,3/2)\). Both end terms in \(E\) vanish. There are six
  adjacent and three nonadjacent pairs inside paths. The three kinds
  of cross pairs (two ends, one end, no ends) have counts \(12,12,3\).
  Substitution gives
  \[
  \begin{aligned}
  A={}&9\pi/40+\big[42\arcsin(3/\sqrt{44})+21\arcsin(1/6)\\
      &\quad -72\arcsin(1/4)-64\arcsin(1/\sqrt{11})
       -14\arcsin(4/11)\big]/20\in(-0.29,-0.27),\\
  E={}&(11/5)\big[B(2)-\operatorname{artanh}(2/\sqrt{15})\big]
            \in(0.18,0.20).
  \end{aligned}
  \]

For \(A+\lambda E\ge0\) the first test requires \(\lambda<0.96\)
and the second \(\lambda>1.4\). The function example_bounds in the
[row generator](compact_angular_overlap.py) checks both the displayed
intervals and the sharper inequality \(A+7E/5<0\) in the second test with
outward roots, [arctangents](compact_angular_dual.md) and
[logarithms](compact_angular_length.md).

## An exact signed count

Use the same interior vector throughout. At an edge exchanging \(i,j\)
let \(R\) be the retaining forest, \(t\) its component count, and
\(h=H^2-X_i^2=J^2-Y_j^2\) the common squared projection height.
Of the isolated nodes of \(R\), count those joined to \(i\) by a
bond with sign \(+1\) and all others with sign \(-1\). Call the sum
\(u_i\). Define \(u_j\) at the other end. If \(m\) nodes are joined
to both, then
\[
            u_i+u_j\le 2m,\qquad 0\le m\le3.
\]
Nodes touched just once cancel. The degree bound holds in every
spherical component, including every dihedral.

Set \(U_t=\sum_{(e,i):t(e)=t} h_e u_i\), summing edge ends. Divide all
global sums by the same total vertex mass. At a vertex with \(c\) components
let \(i\) belong to an occurrence of \(D\) and have degree \(a\).
Then \(t=c+a-1\). Every singleton fragment of \(D-i\) is touched
and every untouched singleton is a separate \(A_1\) at the vertex.
For each \(c,a\) add to \(U_t\)
\[
 \sum_{D,i:\deg i=a}\#\{\text{singleton fragments of }D-i\}
       (\mathrm{copies}_{c,D}-\mathrm{axis}_{c,D,i})
 -\sum_D\#\{i\in D:\deg i=a\}\,\mathrm{pair}_{c,A_1,D}
 +\mathrm{exposure}_{c,a,0}.
\]
Omit unavailable pairs and exposures. The last two terms subtract
\(H^2-X_i^2\) for every exterior singleton, since degree zero
characterizes these partners. Equal-type pairs are ordered. This uses
the actual common marginals in place of maximizing the number missed
over all possible remaining ranks.

## Avoiding double counting

Use unit normals. Let \(\mu\) be the negative product of the exchanged
walls and \(\alpha,\beta\) their nonnegative contacts with \(R\).
With \(C_R=G_R^{-1}\), put \(q=\alpha^\top C_R\beta,\ s=\mu+q\).
Both self products in \(C_R\) are below one by positive definiteness
at the two endpoints, hence \(q<1\). Projection gives
\[
 c_i=(1-\alpha^\top C_R\alpha)^{-1},\quad
 c_j=(1-\beta^\top C_R\beta)^{-1},\qquad
 \cosh L=s\sqrt{c_ic_j}.
\]
Use the [same chosen minimal intersection](compact_angular_groups.md)
for the whole group simplex. On its nodes other than \(i,j\) compute
the lower versions \(q_0,s_0,a,b\) of \(q,s,c_i,c_j\) as in that
model. A disjoint pair uses \(\mu_0=1\). A core label at least seven
uses contact \(9/10\). The inverse increases entrywise when contacts
or nodes are restored, by the nonnegative walk expansion.

Let \(m_0\) count shared isolated nodes in this smaller retaining set.
At most \(m_0\) actual shared isolated nodes lie there. Every additional
one contributes at least \(1/4\) separately to all three products in
\(C_R\), since each contact is at least \(1/2\) and its block is \([1]\).
For \(d_r=(r-m_0)_+/4\) this proves
\[
 q\ge q_0+d_m,\quad
 \alpha^\top C_R\alpha\ge1-1/a+d_m,\quad
 \beta^\top C_R\beta\ge1-1/b+d_m .
\]
In particular the true \(m\) belongs to the range in
\[
 \rho=93/500,\qquad
 \Gamma=\max_{\substack{0\le r\le3,\ r\ \mathrm{integer}\\
                q_0+d_r<1,\ \max(a,b)d_r<1}}
       \big\{\rho r-\log(1+d_r/s_0)\big\}\ge0 .
\]
For the disjoint core \(\Gamma=m_0=0\), since
\(\log(1+r/4)\ge r\log(7/4)/3\ge\rho r\) by concavity and
\(\log(7/4)>2(3/11+(3/11)^3/3)>3\rho\).

Put \(L_0=\operatorname{arcosh}(s_0\sqrt{c_i c_j})\).
The [length comparison](compact_angular_length.md), where \(q\)
denotes the present \(s_0\), checks
\(s_0\sqrt{ab}\ge1\) and gives \(L_0\ge B(c_i)+B(c_j)+\kappa\)
with its existing correction \(\kappa\). Since the derivative of
\(\operatorname{arcosh}(e^x)\) is at least one for \(x>0\),
\(L-L_0\ge\log(1+d_m/s_0)\ge\rho m-\Gamma\).
Thus for **any** set \(T\) of retained counts, with
\(\chi=\mathbf1_{t\in T}\), we have
\[
 L\ge B(c_i)+B(c_j)+\kappa-\Gamma+\chi\,\rho(u_i+u_j)/2,\qquad
 s\ge s_0-m_0/4+\chi\,(u_i+u_j)/8 .
\]
For the second inequality use \(s\ge s_0+d_m\) directly.

## Rows on the existing columns

Projection of the centre off \(R\) adds a nonnegative combination of
its normals, preserving all remaining strict wall inequalities. The two
distances to this projection therefore add to \(L\). The distance column
at \(i\) sums \(D_i=h\operatorname{artanh}(X_i/H)\). Also
\(HJ+X_iY_j=h\cosh L\). Applying \(2xy\le x^2+y^2\) separately to
the two products after division by \(\sqrt{c_ic_j}\) gives the second
row below. Sum over all ends and count each edge once on the right.
\[
 \begin{aligned}
 \sum_{\rm ends}(D_i-B(c_i)h)&\ge
   \sum_{\rm edges}(\kappa-\Gamma)h +(\rho/2)\sum_{t\in T}U_t,\\
 \sum_{\rm ends}(H^2+X_i^2)/c_i&\ge
   \sum_{\rm edges}(2s_0-m_0/2)h +\tfrac14\sum_{t\in T}U_t .
 \end{aligned}
\]
Use the group side weights avoiding both exchanged nodes for \(h\)
on each edge. Round \(B,\kappa\) down and \(1/c_i,\Gamma\) up.
The pooled dihedral uses the diagonal lower bound at label five.
The original distance_match, group_schur and [endpoint
comparisons](compact_angular_endpoint_prices.md) remain in force.
The latter use the two matched component descriptions. Here \(U_t\)
also records the isolated components outside each such description.
The new rows can be weaker when the signed total is negative.

Use singletons and prefixes of the range \(2\le t\le\lfloor(n+4)/2\rfloor\).
At \(t=1\) there are no isolated nodes. There are at least
\(2t-(n-1)\) singletons, so \(u_i\le n+5-2t\) and larger \(t\)
cannot give a positive charge. In the two flag tests above, \(T=\{4\}\)
leaves \(A_1^9\) unchanged. Each middle node of \(A_3^3\) has
\(u_i=2\) and \(h=11/15\), hence \(U_4=22/5\) per unit vertex mass.
Now \(A+(E+\rho U_4/2)/2>-0.29+(0.18+0.4092)/2>0\).
This repairs those two tests only.

The dimension-eight control reconstructs both orientations of each
edge, checks the shared contact estimate and compares the direct
\(U_t\) with the column expression in the quadratic field. For the
new rows it uses a lower enclosure of each distance, which only
makes the checks stronger. The geometric argument awaits review.
