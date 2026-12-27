# Three singleton edges and the same transverse comparison

Consider a compact nine-dimensional chamber at a vertex farthest from the complete line through diameter endpoints, with link \(D_6+3A_1\). Write \(F\) and \(D\) for the half-sum and half-difference of the ideal endpoint directions in the marked Klein chart, and \(b=\|F\|^2\). If \(b\ge4999/5000\), put \(x=F/b\). The [virtual-vector calculation](compact_close_line_d6.md) gives, for every compulsory Klein displacement \(y\),
\[
 2x\cdot y\ge\|y\|^2+(x\cdot y)^2 .
\]
In fact the tube inequality gives \(2F\cdot y\ge\|y\|^2+(F\cdot y)^2-(D\cdot y)^2\); use \(F\perp D\), \(\|D\|^2=1-b\) and orthogonal projection. The spatial Klein coordinate of the foot of the perpendicular from the mark to the line is \(F\). The foot is between the diameter endpoints, since the angles at both ends of the triangle with the mark are acute by the diameter inequalities. Thus the halfspace of every closing normal \(hv+u\) gives \(x\cdot u\le h/b\).

Write \(e_i=(x\cdot d_i)^2\) for the three singleton axes and suppose their sum is at most \(.424\). For a test point in any subspace on which the squared projection of \(x\) is \(e<1\), its squared Klein radius is at most \(T(e)=4e/(1+e)^2\). In particular \(t_i=\tanh L_i\) satisfies \(t_i^2\le T(e_i)\) and \(s_i^2=\sinh^2 L_i\le H(e_i)=4e_i/(1-e_i)^2\). The [four-component edge floor](compact_short_edge_collar.md) gives \(t_i\ge.21\).

Let \(W_i=h_iv+u_i\) close axis \(i\), and write \(c_{ij}=-W_i\cdot n_j\). Its projection onto the released singleton is \(c_{ii}=h_i/t_i>0\), at least one half. Its other squared spatial energy is \(Q_i=1+h_i^2-c_{ii}^2<1\) by spherical replacement. The three owners are distinct. A wall closing singleton edges \(i,j\) would have to satisfy
\[
 1/b\ge (x\cdot d_i)/t_i+(x\cdot d_j)/t_j
 \ge 2/(1+\sqrt{1-.21^2}) .
\]
The first inequality uses the true foot halfspace and the nonnegative contribution of the remaining components, by inverse Gram positivity in the old tangent cone. The second follows from the angular comparison on both true edges.

In fact \(Q_i<h_i^2\). Put \(K=c_{ii}^2\), \(Q=Q_i\), \(h=h_i\), and write \(u_i=u_K+u_Q\) for the two orthogonal spatial components. If \(K=1\), then \(hv+u_Q\) is a feasible future null ray: subtracting the singleton spatial component adds a nonnegative multiple of the old normal to \(W_i\), and the released and closing inequalities hold with equality. Compactness excludes this. If \(K<1\), both projected normals \(hv+u_K,hv+u_Q\) are spacelike since \(K+Q=1+h^2\). For each projected spatial part \(u_A\), \(A=K,Q\), the Klein point \(hu_A/A\) belongs to the chamber. Projecting away the other old component adds a nonnegative combination of old walls to the closing normal. The unnormalized point is \((1-h^2/A)v+(h/A)(hv+u_A)\), with nonnegative coefficients; the removed walls and the original closer are checked directly. Applying the angular comparison to these two points gives
\[
 x\cdot u_i\ge\frac{h}{1+\sqrt{1-h^2/K}}+
                 \frac{h}{1+\sqrt{1-h^2/Q}}
        \ge h(1+h^2/4)>h/b ,
\]
since \(h=c_{ii}t_i\ge.105\). This contradiction proves \(K>1\).

If \(c_{ij}>0\), call this an arrow from \(i\) to \(j\). Distinct owners and nonpositive Gram products give \(h_i h_j\ge c_{ij}c_{jj}=c_{ij}h_j/t_j\). Put \(\beta=c_{ij}^2/(1-Q_i)\). Then \(H(e_i)T(e_j)\ge\beta\), with \(\beta\ge1/3\). If there is another retained contact, or the contact to \(j\) is stronger than simple, then \(\beta\ge1/2\). For \(S=e_i+e_j\), rearrangement and Cauchy–Schwarz give
\[
 1\le e_i-e_j+e_ie_j+4\sqrt{e_ie_j/\beta}
      \le S\sqrt{1+4/\beta}+S^2/4 .
\]
In particular every arrow forces \(S>2-\sqrt3\). If \(S<.314\), it can only be a sole simple retained contact.

Suppose instead that neither owner contacts the other's old singleton. The two owners' entire spatial overlap is at most \(\sqrt{Q_iQ_j}<h_i h_j\). Their negative Gram product is therefore at least one half, so \(s_i s_j\ge1/2\), increasing to \(1/\sqrt3\) if either owner has any retained contact. Projecting both owners away from the other old components supplies the clipped Klein corner with squared radius \(\min(R,1/R)\), \(R=t_i^2+t_j^2\), by the same nonnegative-coefficient argument as in the [two-component proof](compact_projection.md#releasing-two-directions). For \(R>1\) one would have \(1\le 2T(S/2)T(S)\) by concavity of \(T\); this fails even at \(S=.424\). The case \(R=1\) gives an ideal ray. For \(R<1\), a lower bound \(d\le s_i s_j\) gives \(R\ge2d/(1+d)\). Hence \(T(S)\ge2d/(1+d)\). In particular \(S\ge2-\sqrt3\), and \(S<.314\) excludes \(d=1/\sqrt3\).

All pairs now have sum at least \(2-\sqrt3\), so each \(e_i<.157\) and every pair has sum below \(.314\). Each of the three pairs therefore consists of two pure owners or has a sole simple arrow between its members. If two owners are pure, a nonpure third would have to point to both, which is impossible. If all are pure, at least one pair has Gram magnitude at least \(1/\sqrt2\), since three simple bonds form a parabolic triangle. That pair already exceeds its energy cap. In every other case, three arrows are needed to cover the three pairs; each owner has at most one outgoing arrow, so the arrows form a directed cycle. Multiplying the three inequalities \(H(e_i)T(e_j)\ge1/3\) gives
\[
 \prod_i\frac{4e_i}{1-e_i^2}\ge 3^{-3/2}.
\]
The logarithm of each factor is increasing and strictly concave on \((0,.157)\), by differentiation. At \(.424/3\) the factor is less than \(1/\sqrt3\), contradicting Jensen's inequality. Thus \(\sum e_i>.424\).

Finally the [verified component calculation](../../results/compact_close_line_d6_20261226.json) gives \(\|x_{D_6}\|^2\ge.5773501\) for the very same vector. Their sum exceeds \(1.0013501\), whereas \(\|x\|^2=1/b\le5000/4999\). Thus **no transverse maximum of type \(D_6+3A_1\) can have \(b\ge4999/5000\)** when the foot lies in the chamber. No upper or lower assumption on the distribution of its nine tangent coordinates enters this conclusion. The [checker](../../scripts/check_compact_close_line_triple.py) verifies the numerical bounds and composes the two comparisons.
