# A transverse comparison which excludes an interval of interior marked frames

Fix a compact chamber in dimension nine and the same two diameter ends \(p,q\) and transverse maximum \(v\) used in the [three-owner proof](compact_mixed_singleton_owners.md). Keep its constants \(a_*,r_*,o,e,d,\epsilon\) and bond pattern \(C^*\). Put \(S=X+Y,\ a_+=a_*+\epsilon,\ H=6/10000,\ g_D=3/5,\ h_k=2d_k\). All \(h_k-2a_+g_D\) are positive. Define
\[
\begin{split}
B={}&100\sum_{i<j}(C_{ij}-C^*_{ij})^2+
\epsilon^{-2}\big[(a-a_*)^2+(b-a_*)^2+(r-r_*)^2+(o\cdot S_s-2e)^2\big]\\
&+\frac{\|S_s-(o\cdot S_s)o\|^2}{H}+
\sum_{k<6}\frac{(S_k-h_k)^2}{(h_k-2a_+g_D)^2}.
\end{split}
\]
Every actual transverse maximum satisfies \(B\ge1\). Averaging \(B-1\) yields one existing-coordinate scalar row for each of the three diameter cells, invariant under reversing endpoint labels. These rows require only fixed dimension nine.

If \(B<1\), all 36 Gram entries have the depicted \(D_6+3A_1\) values. Every old \(D_6\) coordinate has \(S_k>2a_+g_D\), hence \(g_k=S_k/(a+b)>3/5\). In the three-dimensional singleton subspace,
\[
 \lambda_-=2e-\epsilon< o\cdot S_s <2e+\epsilon=\lambda_+,\qquad
 \|S_s-(o\cdot S_s)o\|^2<H.
\]
For \(i=6,7,8\), this bounds \(l_i<S_i<h_i'\) with
\(l_i=\lambda_-o_i-\sqrt{(1-o_i^2)H}\), \(h_i'=\lambda_+o_i+\sqrt{(1-o_i^2)H}\).
Let \(J=(2\epsilon)^2+2r_+-2r_-^2,\ r_\pm=r_*\pm\epsilon,\ a_-=a_*-\epsilon\). The two true endpoint norms and cross product give \(\|X_s-Y_s\|^2\le J\). Write \(c=2a_-^2-2r_+a_+^2-(1+r_+)J/2,\ b_0=(1-r_+)/2\).
The actual first neighbour on each singleton \(i\) has \(t_i=\tanh L_i>0,\ x_i=\sinh L_i\), and the common line bound from the three-owner proof implies
\[
 t_i\le\frac{2a_+ S_i}{c+b_0 S_i^2}
 \le\frac{2a_+h_i'}{c+b_0(h_i')^2},\qquad
 \frac{g_i}{t_i}\ge \rho_i=\frac{c+b_0 l_i^2}{4a_+^2}.
\]
Here \(c>b_0(h_i')^2\). Keeping \(S_i\) in both factors gives the latter bound without replacing its numerator and denominator independently.

The checker gives \(t_6<.58,\ t_7,t_8<.69,\ x_6<.715,\ x_7,x_8<.955\). It verifies \(\rho_i+\rho_j>1\) on each pair. Consequently the three edges have distinct closing walls. A \(D_6\) contact in any owner \(w_i=s_i v+u_i\) incurs a height cost at least \(g_D/2\) and gives \(s_i\le x_i/\sqrt2\). Both diameter ends satisfy the closing halfspace, so this cost is at most \(x_i(1-\rho_i)/\sqrt2\). All three upper bounds are strictly below \(g_D/2\).

For any contact to another singleton \(j\), the spatial overlap with \(w_j\) forces \(s_i\ge1/(2t_j)\), whereas \(s_i\le x_i\sqrt{3/4}\). The preceding bounds exclude every contact out of or into 6, even with more contacts present. Thus 6 is pure, \(s_6s_7=s_6s_8=1/2\) by the Coxeter gap, and \(s_7=s_8\). As in the [central cases](compact_central_singleton_owners.md), every positive retained contact has magnitude at most \(t_i<1/\sqrt2\), reciprocal arrows have spatial overlap \(>1>s_7s_8\), and a surviving single arrow between 7 and 8 makes its two owners perpendicular. The remaining possibilities are exhaustive, including arbitrarily large Coxeter labels.

For three pure owners the three simple bonds would form a forbidden affine triangle, so \(t_7=t_8\ge\sqrt{\sqrt2-1}\). The point \(.6435(d_7+d_8)\) is compulsory even for ultraparallel owners. For one arrow take the three-wall intersection using \(s_7^2=s_8^2=(1+\sqrt{17})/8\). Both the proof of containment under all chamber walls and the formula for the squared projection are given in the central-case argument. The new control evaluates that formula with the displayed \(H,J,\lambda_\pm\) for each of the two points. Each has strictly greater distance from the line than \(v\), contradicting maximality. [Exact bounds](compact_singleton_owner_neighborhood.py)

For the [rationally rotated law](compact_rotated_d6_mark.md) at parameter \(u\), the singleton residual-square expectation is exactly \(2r_*(1-r_*)\). The other error terms vanish except the six \(D_6\) coordinate terms. Write \(b,h,C,k\) for the old height, rotation direction, inverse Gram and squared rotation factor there. Relative to the original coordinates,
\[
 S_k-h_k^{\rm center}
 =4t\,[u(Ch)_k-k(Cb)_k]/(1+k).
\]
For every \(0\le u\le1/500\) the checker bounds the absolute difference by replacing \(u,k\) with their upper endpoints in \(4t(u|(Ch)_k|+k|(Cb)_k|)\). The sum of the resulting six penalties plus \(2r_*(1-r_*)/H\) is strictly below one. Thus the new affine row excludes all these moment assignments and their convex hull, including \(u=0\) and \(u=1/1000\). The pointwise proof applies to all actual compact chambers, without requiring that a chamber lie on the rational curve.
