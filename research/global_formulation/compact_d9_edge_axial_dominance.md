# Coupling a half-edge time to the diameter direction

For a \(D_9\) marked diameter endpoint take the same far-end displacement \(F\) on every edge. Write \(w=\tanh(L_i/2)\) and \(x=F\cdot d_i\), where \(d_i\) is the inward unit edge tangent. Comparing both endpoints of this edge with the far diameter endpoint gives \(w\le x\) at every observation. The existing observations give \(s_j=\int w^j/(1+w^2)^2\) through degree five, and the mean and square of \(x\) from the original heights and square moments. [Half-edge moments and supported intervals](compact_half_edge_support.md)

A positive semidefinite Hankel matrix on \(1,w,w^2,w^3\) bounds \(s_6\) from below by every nonsingular principal Schur complement at its last entry. The Hankel matrix on \(1,w,w^2\) with weight \((w-l)(h-w)/(1+w^2)^2\) similarly bounds \(s_6\) from above, where \([l,h]\) is the certified interval for \(w\). These bound \(\int w^2=s_2+2s_4+s_6\). If \(x\le b\), then
\[
 2l\int(x-w)\le \int x^2-\int w^2\le(b+h)\int(x-w).
\]
Use \(b=1\), or the tighter pure first cap at axis zero. These tests depend on the actual first two axial moments and the six half-edge observations.

For \(t\in[l,h]\) use the additional monotonicity \(\int(w-t)_+\le\int(x-t)_+\). Write the quartic \(D(w)=(1+w^2)^2\) in the Bernstein basis of \([l,h]\) as \(\sum_{j=0}^4d_jB_j(w)\). The coefficients \(d_j\) are positive. The nonnegative weights \(d_j B_j(w)/D(w)\) sum to one. Their individual means and their integrals against \(w\) are determined by \(s_0,\ldots,s_5\). Jensen's inequality on each of these five weighted laws gives a lower bound on the left positive-part integral. On the right, the identity \(2(x-t)_+=x-t+|x-t|\) and Cauchy–Schwarz bound it from above using the first two axial moments. The upper chord of the positive-part function on \([l,b]\) gives another upper bound. The checker compares both bounds at 101 thresholds per axis with rational outward rounding. Any negative slack would separate all joint representations of the existing axial and half-edge marginal data.
