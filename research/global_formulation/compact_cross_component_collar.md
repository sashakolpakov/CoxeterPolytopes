# A collar shared by a singleton and each complementary \(D_6\) edge

Let \(p,q\) be diameter endpoints in a compact Coxeter nine-polytope and \(v\) a vertex maximizing distance to their complete line. Use \(a,b,r,G,X,Y\) from the [transverse comparison](compact_mixed_singleton_owners.md), so the endpoint tangent vectors are \(-\sum X_jn_j,-\sum Y_jn_j\). Put \(S=X+Y\). Consider the numbered \(D_6+3A_1\) link with old bonds \(01,12,23,34,35\). Write \(C=G^{-1}\). Choose any singleton \(i\in\{6,7,8\}\) and any \(D_6\) edge \(k\in\{0,\ldots,5\}\).

## The forbidden simultaneous intervals

Suppose \(r,a,b\) differ by less than \(10^{-10}\) from \(r_*=1/10000\), \(a_*=b_*=(1+r_*)/2\). No compact chamber with that frame can have both properties
\[
 .185<S_i<.235,\qquad 0\le S_k/\sqrt{C_{kk}}<.403 .
\]
There is no assumption on the orientations or amplitudes of the other two singleton projections, the actual closing walls, or the facet count.

To prove this let \(a_\pm=a_*\pm10^{-10}\), \(r_\pm=r_*\pm10^{-10}\), \(J=(2\cdot10^{-10})^2+2r_+-2r_-^2\), \(A=2a_-^2-2r_+a_+^2-(1+r_+)J/2,\ B=(1-r_+)/2\). Along each unit edge direction \(d_j\), the sum of tangent projections is \(y=S_j/\sqrt{C_{jj}}\). Their squared difference is at most \(J\) by Cauchy–Schwarz and the exact two-endpoint Gram identities. The other endpoint of that edge belongs to the same transverse tube. Thus for \(\tau_j=\tanh L_j\),
\[
 \tau_j\le T(y)=\frac{2a_+ y}{A+By^2}.
\]
The denominator is positive for every \(y\). The quantity \(R(y)=(A+By^2)/(4a_+^2)\) bounds \(g_j/\tau_j\) below on singleton \(j\), where \(g_j=S_j/(a+b)\). The function \(T\) is increasing through .403. Consequently \(x_i=\sinh L_i<1/2\) and \(x_k=\sinh L_k<.98\). [Edge comparison](compact_transverse_neighbour_cut.md)

The genuine closing wall on \(i\) has the form \(w=hv+u\), \(c_j=-w\cdot n_j\), \(c_i=h/\tau_i\). Positive definiteness of the replacement at the other end gives \(P=c_{-i}^{\mathsf T}C_{-i,-i}c_{-i}<1\), with \(h=x_i\sqrt{1-P}\) since \(i\) is isolated. A positive old \(D_6\) contact is impossible whenever \(x_i\le .55\), regardless of the marked heights or even the choice of line. Indeed the diagonal entries of the inverse \(D_6\) Gram are \(2,4,6,8,3,3\) and all entries are nonnegative. A positive contribution with \(P<1\) must be a single simple bond at a node of diagonal 2 or 3. A second core contact contributes at least another \(1/2\), while an order-four bond alone contributes at least one. Thus the core cost is either \(1/2\) or \(3/4\). The only possible positive addition from the two retained singletons is one simple bond when the core cost is \(1/2\), again giving total \(P=3/4\).

The released magnitude satisfies \(c_i^2=(1-P)(1+x_i^2)>1-P\). If \(P=1/2\), the next allowed squared magnitude above \(1/2\) is \(\cos^2(\pi/5)=(3+\sqrt5)/8>163/250\), so \(x_i^2>38/125>.55^2\). If \(P=3/4\), the next magnitude squared above \(1/4\) is \(1/2\), giving \(x_i^2\ge1\). Both contradictions include ultraparallel released walls.

Consider either other singleton \(j\). The two diameter halfspaces require \(\sum c_jg_j\le h\). If the same wall closes both \(i,j\), its halfspace requires \(g_i/\tau_i+g_j/\tau_j\le1\), whereas \(R(.185)+R(0)>1\). Thus its actual wall \(w'=h'v+u'\) is distinct and has its own contact \(c'_j=h'/\tau_j\). The nonpositive Gram product between \(w,w'\) and entrywise nonnegativity of \(C\) give \(hh'\ge c^\mathsf TCc'\ge c_jh'/\tau_j\). If \(c_j>0\) this entails \(h>1/2\), contrary to \(h\le x_i<1/2\). This rules out both singleton contacts, regardless of which other edges the two owners close.

It follows that \(w=x_iv-\sqrt{1+x_i^2}\,n_i\) is pure. A pure wall on \(i\) cannot also close a \(D_6\) edge, since its tangent part is orthogonal to that edge. For its distinct genuine closer \(w_k\), the collar gives \(x_i(-v\cdot w_k)\ge1/2\). Indeed if \(-n_i\cdot w_k=0\), the Gram magnitude with \(w\) is the positive product \(x_i(-v\cdot w_k)\). Otherwise \(-n_i\cdot w_k\ge1/2\), and \(w\cdot w_k\le0\) gives the same lower bound. The distance to the hyperplane of \(w_k\) is at most \(L_k\), hence \(x_i x_k\ge1/2\). The simultaneous upper bound is \(x_i x_k<.49\), a contradiction. [Short-edge collar](compact_short_edge_collar.md)

## Existing-coordinate rows

For \(0\le k<6\), let \(H_k=\lfloor10^4\sqrt{C_{kk}}\rfloor/10^4\) use the fixed diagonals \((2,4,6,8,3,3)\). For every pair \(i,k\) use the sum of squares
\[
\begin{split}
 B_{ik}={}&100\sum_{j<l}(-G_{jl}-c^*_{jl})^2+
 10^{20}\big[(a-a_*)^2+(b-a_*)^2+(r-r_*)^2\big]\\
 &+\left(\frac{S_i-.21}{.025}\right)^2
  +\left(\frac{S_k/H_k-.39}{.013}\right)^2,
\end{split}
\]
where \(c^*\) is the specified numbered link. If \(B_{ik}<1\), the Coxeter gaps from zero to \(1/2\) and from \(1/2\) to \(1/\sqrt2\) force that precise link. Positivity and \(H_k\le\sqrt{C_{kk}}\) give both forbidden intervals. Thus \(B_{ik}\ge1\) for every marked point of every hypothetical chamber in the registered dimension-nine scope, including points of any other spherical type. Taking cell expectations of \(B_{ik}-1\) gives 54 scalar rows, symmetric under endpoint exchange. The [proof and row constructor](compact_cross_component_collar.py) use rational bounds throughout. The [pricing worker](../../scripts/check_compact_cross_component_collar.py) evaluates the signed prices on the complete stored covariance point. A negative price applies to every representing distribution of that point.
