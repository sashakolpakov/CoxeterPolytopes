# One H9 inequality for both \(D_6\) height allocations at orientation \(O_{97}\)

In the notation of the [robust owner comparison](compact_singleton_owner_neighborhood.md), keep the Gram and scalar penalties fixed. Put
\[
 S=X+Y,\quad D_1=S_1-(S_0+S_2)/2,\quad
 \Omega=o\cdot S_s+(85/363)D_1-2t(7/11),\qquad t=(1-r_*)/2.
\]
Replace its axial penalty by \(\Omega^2/(1/250)^2\); use radial denominator \(H=.00048\), minimum \(D_6\) coefficient \(g_D=.48\), and centers \((.60,1.20,1.70,2.18,1.10,1.10)\). Call the resulting sum \(B\). Every actual mark satisfies \(B\ge1\).

Indeed \(B<1\) forces the specified whole Gram as before. Then \(D_1=l_1+m_1\) is the sum of the direct nonnegative heights on old wall 1. Thus
\(\lambda=o\cdot S_s<\Lambda=2t(7/11)+1/250\)
and \(\|S_s-\lambda o\|^2<H\), without fixing either singleton allocation. The six \(D_6\) coefficients \(g_k\) exceed .48. The scalar identity
\(367/601+(85/363)(66/601)=7/11\)
explains why the same axial functional applies to the central and two-node reference laws.

Write \(c,b_0,J,a_\pm,r_\pm\) as in the robust proof. At a singleton height \(y=S_i>0\) the true edge satisfies
\[
 t_i\le T(y)=2a_+y/(c+b_0 y^2),\quad
 x_i=\sinh L_i\le X(y)=T(y)/\sqrt{1-T(y)^2},\quad
 g_i/t_i\ge R(y)=(c+b_0y^2)/(4a_+^2).
\]
Both upper bounds increase over the tested intervals. Of any two actual edges at least one has \(t_i\ge.21\), by the [uniform short-edge theorem](compact_universal_short_edges.md) and the [sharp edge comparison](compact_short_edge_matching.md). Since \(T(.1)<.21\), at least one of the two heights exceeds .1. The pair cannot share a closer because \(R(0)+R(.1)>1\).

In the following bounds \(i=6,\ j=7\) or 8. A direct scalar range is \(S_i\le \Lambda o_i+\sqrt{H(1-o_i^2)}\) and likewise for \(j\). Divide the former interval from zero into 96 equal intervals \([l,h]\). The upper bound \(X(h)(1-R(l))/\sqrt2<g_D/2\) throughout excludes any \(D_6\) contact at owner 6. Any contact from 6 to \(j\) needs \(x_6\sqrt{3/4}\ge1/(2t_j)\), which contradicts the two coordinatewise upper bounds.

Two sharper simultaneous bounds exclude contacts into 6 and eliminate \(D_6\) contacts at the other owners. Put \(A=S_s-\lambda o\). When \(A_i=u\), orthogonal projection in \(o^\perp\) gives
\[
 A_j\le-\frac{o_i o_j}{1-o_i^2}u+
 \sqrt{\left(H-\frac{u^2}{1-o_i^2}\right)
 \left(1-o_j^2-\frac{o_i^2o_j^2}{1-o_i^2}\right)} .
\]
The checker partitions the complete possible interval of \(u\) into 96 closed rational slices. For \([l,h]\), replace \(u\) in the linear term by \(l\) and \(u^2\) by \(\min_{[l,h]}u^2\). If the resulting square-root argument is negative the slice is empty. Otherwise obtain \(A_j\le U\). With \(S_i\le\Lambda o_i+h,\ S_j\le\Lambda o_j+U\), the checker verifies both \(3x_j^2t_i^2<1\) and \(x_i^2 x_j^2<1/2\). The first contradicts the necessary \(x_j\sqrt{3/4}\ge1/(2t_i)\) for a contact from \(j\) to 6. Thus 6 is pure and its wall is spatially orthogonal to both other owners. The second bound shows \(s_6s_j<1/\sqrt2\), hence \(s_6s_j=1/2\) for both. Since the owner 6 is pure \(s_6=x_6\), an old \(D_6\) contact on \(j\) would give \(s_j\le x_j/\sqrt2<1/(2x_6)\), impossible.

The remaining owners therefore have only axes 7,8 available. A retained singleton contact of magnitude \(c'\ge1/\sqrt2\) would require \(s_j\ge c'/t_k\) and \(s_j\le x_j/\sqrt2\), impossible since the global coordinatewise bounds give \(x_jt_k<1\). Only simple arrows remain. In an arrow case \(s_7=s_8\le x_j\sqrt{3/4}<1\). This rules out reciprocal arrows and makes the Gram magnitude on a single arrow \(s_7s_8-c_{\rm released}/2<1/2\), hence zero. The old classification is exhaustive, including dotted distances and all integer Coxeter labels.

In the pure case use the compulsory point \(x=.6435(d_7+d_8)\). In the mixed case use the finite three-wall vertex from the [central argument](compact_central_singleton_owners.md). Let \(n_\pm\) enclose \(\|x\|^2\), \(o_\pm\) enclose \(o\cdot x\). One upper bound for \(P+Q=S_s\cdot x\) is \(K=\Lambda o_++\sqrt{(n_+-o_-^2)H}\); this quantity is nonnegative and \((P-Q)^2\le Jn_+\). Because \((1-r_+)K<2a_+\), the function \((1-r_+)z^2/2-2a_+z\) decreases on \(0\le z\le K\). The checker therefore needs no lower bound on \(\lambda\). The transverse increase is bounded below by
\[
 (2a_-^2-2r_+a_+^2)n_-+(1-r_+)K^2/2-2a_+K-(1+r_+)Jn_+/2>0 .
\]
This contradicts maximality in both cases. Taking the three cell expectations of \(B-1\) gives three rows, including one common scalar on the occupied \(D_9,D_9\) cell. [Compiler and exact cover](compact_unified_singleton_owners.py)
