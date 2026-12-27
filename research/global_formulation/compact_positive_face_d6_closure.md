# Two \(D_6\) edges cannot close at the chosen line maximum

Keep the thirteen facets and the points \(p,q,v\) of the [positive singleton-face configuration](compact_positive_singleton_face_line.md), throughout its stated range \(0<r\le10^{-8}\). If a compact completion retains \(v\) as a vertex farthest from this particular line, then every incident \(D_6\) edge must reach another vertex no farther from the line. Two axes contradict this, independently of which new facets are added.

The old pure cap on singleton 6 is \(w_6=s_6v+c_6d_6\), \(d_6=-n_6\), \(s_6^2=\sqrt2/4\). The thirteen original inequalities allow the entire \(D_6\) ray on each old axis. Any finite endpoint there requires another wall \(W\), with \(h=-v\cdot W>0\). Put \(c=-n_6\cdot W\ge0\). Since all distinct chamber walls pair nonpositively,
\[
 -w_6\cdot W=s_6h-c_6c\ge0 .
\]
If \(c=0\), this is a strictly positive Coxeter Gram magnitude, hence \(s_6h\ge1/2\). If \(c>0\), \(c\ge1/2\) by the same gap, so \(s_6h\ge c_6c\ge1/2\). The argument includes all finite labels and ultraparallel distances at both contacts. The distance from \(v\) to the hyperplane of \(W\) has hyperbolic sine \(h\). Every edge of length \(L\) closed by it must have \(\sinh L\ge h\), giving
\[
 \tanh^2 L\ge\frac1{1+4s_6^2}=\sqrt2-1>.64^2.
\]
This is the pure-edge collar applied to a wall at a different end of the star. A wall cannot close any of the six rays while passing through \(v\), since it must meet such a geodesic ray a second time and would then contain the edge. [General collar](compact_short_edge_collar.md)

Write \(d_i\) for the old unit edge direction at \(i\), \(z_p=(r/a)\,p\cdot d_i,\ z_q=(r/a)\,q\cdot d_i\). For the proposed fixed line, \(a=-r p\cdot v=-r q\cdot v=(1+r)/2\). The transverse comparison from \(v\) to the genuine neighbouring endpoint requires
\[
 \tanh L_i\le
 \frac{2(1-r)(z_p+z_q)}
 {2(1-r)(1+z_p z_q)-r(z_p-z_q)^2}.
\]
This follows by expanding the squared norm of the projection perpendicular to \(\operatorname{span}(p,q)\) at \(v\cosh L_i+d_i\sinh L_i\). [Common edge cap](compact_transverse_neighbour_cut.md)

For the original \(D_6\) construction put \(C=G_{D_6}^{-1}\), \(b=(1,1,1,1,100,1)\), \(N=b^TCb\), \(e_D^2=1-(4/5)^2\sum_{j=6}^8t_j^2\). Let \(e_-^2,e_+^2\) be its rational bounds obtained from the saved squared singleton lengths. For \(r_m=10^{-8}\) the two projections lie in the same interval \([l,u]\) with
\[
 l=\frac{1-r_m}{1+r_m}\frac{(Cb)_i e_-}{\sqrt{C_{ii}N}}-2\sqrt{r_m},
 \qquad u=\frac{(Cb)_i e_+}{\sqrt{C_{ii}N}}+2\sqrt{r_m}.
\]
Indeed each signed perturbation has norm \(\sqrt{r(1-r)}/a\le2\sqrt{r_m}\). The checker evaluates outward rational intervals and verifies \(0<l\le u<1\). A uniform upper bound for \(\tanh L_i\) is
\[
 \frac{4u}{2(1-r_m)(1+l^2)-r_m(u-l)^2}.
\]
The denominator is strictly positive. On zero-based axes 0 and 1 the upper bounds are respectively below .46 and .61. Both are less than the .64 floor forced by the retained singleton wall. No finite neighbour on either axis can satisfy the required maximum comparison. This rules out every compact completion retaining the stated fixed line and transverse maximum, even when an arbitrary number of new walls is allowed. The verified three-face, its first neighbours, and the possibility of a different line are unaffected. [Exact verifier](../../scripts/check_compact_positive_face_d6_closure.py)
