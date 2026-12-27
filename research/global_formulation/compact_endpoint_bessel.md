# Orthogonality at the diameter endpoint

Take the compact dimension-nine diameter pair \(p,q\) and the selected vertex \(v\) at maximum distance from their line. Use unit future vectors in the hyperboloid model, \(r=-1/(p\cdot q)\), \(a=-rp\cdot v\), \(b=-rq\cdot v\). At a \(D_9\) endpoint \(p\), the two tangent projections
\[
             F=rq-p,\qquad H=rv-ap
\]
belong to the same positive definite nine-dimensional space \(p^\perp\). Their Gram entries are
\[
             E=F^2=1-r^2,\qquad N=H^2=a^2-r^2,\qquad K=F\cdot H=a-rb.
\]
Let \(d\) be the inward unit tangent to the second edge from the long tip of this \(D_9\) link. If \(C\) is the inverse endpoint Gram, its diagonal entry at this edge is 4. Hence \(x=F\cdot d=(Cf)_1/2,\ y=H\cdot d=(Ch)_1/2\) use rational coefficients in zero-based flow numbering. The geometry gives
\[
 P=\det\operatorname{Gram}(F,H,d)=EN-K^2-Nx^2-Ey^2+2Kxy\ \ge 0.
\]
This holds for every location of the other endpoint and transverse vertex in the chamber. It applies with every possible marked wall diagram or set of wall heights. A mixed cell uses its \(D_9\) end. The observation in the equal \(D_9,D_9\) cell averages the two orders of the ends, as in the parent. The \(E_8+A_1,E_8+A_1\) cell retains the complete parent. [Normalization and endpoint averaging](compact_diameter_pair.md) · [Marked vertex and height coordinates](compact_diameter_transverse_mark.md)

## A fixed-degree lift

In each of these two cells retain the moments of all monomials of degree at most four in \(z=(r,a,b,x,y)\). Every entry of degree at most two is evaluated in the original registry. The 105 higher-degree moments are new in each cell. Take the positive semidefinite moment matrix on the 21 monomials of degrees at most two and, for each \(j\), the six-by-six matrix of moments of \((1-z_j^2)tt^\top\) with \(t=(1,z)\). The bounds \(|z_j|\le1\) follow from the diameter, \(F^2=1-r^2,\ H^2=a^2-r^2,\ |d|=1\). The seventh cone in each cell is the scalar expectation of \(P\). Actual chambers lift by evaluation and averaging. All 26 potentials and every parent cone remain available.

If \(s\) is one of \(r,a,b\) with zero variance and mean \(s_0\) on a unit-mass cell, positive semidefiniteness first gives \(\mathbb E[(s-s_0)^2]=0\). Testing every localizer against \(s-s_0\) gives \(\mathbb E[(s-s_0)^2z_j^2]\le0\). These last moments are squares in the 21-dimensional moment matrix, so they equal zero. Its kernel therefore contains both \(s-s_0\) and \((s-s_0)z_j\) for every \(j\). Pairing these rows with the degree-at-most-two rows proves \(\mathbb E[(s-s_0)m]=0\) for every monomial \(m\) of degree at most three. Every degree-four term of \(P\) can consequently use the actual constants wherever \(r,a,b\) have zero variance. Its value at that original assignment is forced for every extension. No determinacy is assumed in the geometric lift.

## A failure across an entire repair family

When the three scalar distances are deterministic let \(k=K/E\), \(L=H-kF\), and \(V=N-K^2/E\). Thus \(L\perp F,\ L^2=V\). With a positive transverse radius \(V>0\). Bessel's inequality on the two perpendicular unit directions gives
\[
 \frac{\mathbb E[(F\cdot d)^2]}{E}+
 \frac{\mathbb E[(L\cdot d)^2]}{V}\ \le 1.
\]
This is the forced determinant row divided by \(EV\). The archived signed endpoint repair has \(a=b\), \(k=a/(1+r)\). Its \(F,H\) mixed moments and \(H,H\) square moments satisfy \(\mathbb E[xy]=k\mathbb E[x^2]\) and \(\mathbb E[y^2]=(N/E)\mathbb E[x^2]\) for every time parameter having positive radius: the parent chooses scalar noise times the same endpoint heights and the time update scales these two sets of moments by \(a/a_{\rm old}\) and \(N/N_{\rm old}\), respectively. Therefore both fractions on the left equal \(\mathbb E[x^2]/E\), independently of the time parameter. The exact checker finds this exceeds one half for the fixed \(D_9\) endpoint data. The entire signed endpoint covariance prescription then fails for every \(V>0\), even after arbitrary changes to the marked wall heights which leave these endpoint-direction moments unchanged. [Original assignment](../../scripts/register_compact_transverse_mark.py) · [Time update](../../scripts/repair_compact_transverse_mark_time.py)
