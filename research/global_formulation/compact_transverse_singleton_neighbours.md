# Two short singleton edges at the same transverse maximum

Use the three original diameter and transverse marks, coordinates and simultaneous edge cap of the [fork-neighbour inequality](compact_transverse_neighbour_cut.md). The following separate comparison tests all three pairs of singleton directions of the numbered \(D_6+3A_1\) link. An explicit Gram penalty below makes each row valid for every marked spherical link in every dimension-nine chamber, with every possible Coxeter label.

At a vertex with this link let \(W=dv+w\) be a nonincident outward wall normal, with \(d=-v\cdot W>0\) and \(w\in v^\perp\), and put \(c_i=-W\cdot\nu_i\). Then
\[
 1+d^2=c_{D_6}^T G_{D_6}^{-1}c_{D_6}+c_6^2+c_7^2+c_8^2.
\]
A positive contact is either a finite Coxeter cosine or exceeds one. Compactness excludes parallel hyperplanes. The inverse \(D_6\) diagonal in this numbering is \(2,4,6,8,3,3\), and each off-diagonal entry is at least one. Two positive \(D_6\) contacts give energy at least \(3/2\). With at most one such contact the expression is a sum of the three singleton squares and at most one squared cosine multiplied by its inverse diagonal.

The interval \((1,101/100)\) can occur only for one dotted singleton contact and zero other contacts. For a direct exhaustive check, give each squared contact the possible intervals \(0,1/4,1/2,[13/20,2/3],3/4,[4/5,1],(1,\infty)\). They cover the zero contact, orders 3, 4, 5, 6, all orders at least 7, and dotted contacts respectively: \(\cos(\pi/7)\ge 1-(22/49)^2/2>\sqrt{4/5}\). The [implementation](compact_transverse_singleton_neighbours.py) covers every ordered triple of singleton intervals, with no \(D_6\) contact or one of each allowed order at every distinct inverse diagonal. Exact addition of interval endpoints leaves only the three single dotted singleton supports. This includes arbitrarily large finite labels and simultaneous large labels. In particular their limiting square of one is not used as a positive excess above one.

If the edge on singleton axis \(i\) has length \(L_i\) and closes on \(W\), then \(d\le\sinh L_i\). Indeed \(d=\tanh L_i(w\cdot d_i)\le\tanh L_i\sqrt{1+d^2}\). Thus \(\sinh L_i<1/10\) implies \(W=dv+\sqrt{1+d^2}\,d_i\) along this very axis. Such a wall cannot close another singleton axis, and for two different axes their two short closing walls would have inner product \(-d_i'd_j'\) with \(0<d_i'd_j'<1/100\), where \(d_i',d_j'\) are the respective mirror heights. This is a forbidden Coxeter wall product. In each pair of singleton axes at least one actual neighbour therefore has \(\sinh L_i\ge1/10\), or \(\tanh^2L_i\ge1/101\).

For \(i,j\) distinct in \(\{6,7,8\}\), write \(T_i=X_i+Y_i\). In the notation of the fork row put
\[
 B_{ij}=25(T_i+T_j)+10^4[(a-a_0)^2+(b-a_0)^2+(r-r_0)^2]
             +100\sum_{k<l}(C_{kl}-C^*_{kl})^2 .
\]
Then \(B_{ij}\ge1\). Otherwise the Gram gaps force precisely the named marked link, \(T_i+T_j<1/25\), and the three diameter coordinates lie within \(1/100\) of their respective centers. All four endpoint coefficients are nonnegative. For either singleton, bound the numerator of the common edge cap by \(2(a_0+1/100)/25\). Its denominator is at least \(2(a_0-1/100)^2-2(r_0+1/100)((a_0+1/100)^2+1/25^2)>0\). The squared quotient is strictly below \(1/101\), violating the length bound on this pair. Expectations give nine affine rows over the three endpoint cells. Each uses the same common marks as the fork rows retained from the parent.

## Positive heights at a repaired mark

Keep the central \(D_6\) coefficient of the [preceding repair](compact_transverse_neighbour_cut.md). Write \(t=(1-r)/2\), \(\gamma^2=r(1-r)\). In the three-dimensional Euclidean singleton space take the orthonormal columns \(o_0,o_1,o_2\) of
\[
 \frac13\begin{pmatrix}1&2&2\\2&1&-2\\2&-2&1\end{pmatrix}.
\]
Both endpoints have common singleton component \((t/3)o_0\). Give each endpoint a residual of size exactly \(\gamma\) along distinct columns \(o_1,o_2\), with independent uniform signs and a uniform exchange of those two columns. All eight atoms have positive heights on every singleton. Coordinatewise these heights are between \(t/9-1/150\) and \(2t/9+1/150\), since \(\gamma<1/100\). On each atom both complete marked tangent vectors have precisely squared norm \(a^2-r^2\) and mutual product \(a^2-r\). Indeed the norm of their common part is \(t^2\) after including the \(D_6\) component and the residuals are orthogonal. Sign averaging removes the irrational linear terms, producing an exact rational moment point. Thus the previous rare amplitude of size \(a\) is no longer necessary.

At every atom the exact three singleton upper caps exceed the cutoff \(1/\sqrt{101}\). This follows by using the two displayed positive height bounds in the cap formula with \(a=b=a_0\), \(D_{ii}=1\). The three earlier fork caps are unaffected. These are checks that the necessary comparisons permit the longer edge lengths. Realizing the entering walls simultaneously remains a geometric condition.
