# Retaining both ideal directions in a common-line comparison

For compulsory tangent Klein points \(x_j\) use weights \(w_j\ge0\), \(A=\sum w_jx_jx_j^\top\), \(b=\sum w_jx_j\), and \(T=\operatorname{tr}A\). The two ideal unit directions \(p,q\) to one common line must satisfy \(T\le b\cdot(p+q)-p^\top A q\) at a transverse maximum. At each fixed \(p\), maximizing over unit \(q\) gives \(b\cdot p+\|b-Ap\|\). If \(T>\|b\|\), then a positive definite matrix
\[
 \begin{pmatrix}
 T^2-\|b\|^2-\gamma &(Ab-Tb)^\top\\
 Ab-Tb &bb^\top-A^2+\gamma I
 \end{pmatrix}
\]
for any real \(\gamma\) excludes every line. Its quadratic value at \((1,p)\) is \((T-b\cdot p)^2-\|b-Ap\|^2\) for every unit \(p\). This uses the separate normalization of the two ideal directions. [Original product formula](compact_stencil_actual_line.md)

## Four equal perpendicular closures

Let four orthogonal pure singleton edges at the mark have identical hyperbolic length \(L\) and set \(t=\tanh L\). Every permutation of the pair comparison \(x=r(e_1+e_2)\) is compulsory at \(r=\min(t,1/(2t))\) by the [clipped-box inclusion](compact_pure_axes_boxes.md). In particular \(0<r\le1/\sqrt2<3/4\). For the uniform distribution on the six pairs, \(h=(e_1+e_2+e_3+e_4)/2\) has unit norm and \(b=rh\). The eigenvalue of \(A\) on \(h\) is \(\lambda=r^2\), its other three eigenvalues in this block are \(\mu=r^2/3\), and it vanishes on the complement.

Put \(F=(p+q)/2\), \(D=(p-q)/2\), \(f=|F\cdot h|\). Then \(F\perp D\) and \(\|F\|^2+\|D\|^2=1\). Also \(|D\cdot h|\le1-f\), since both \(|(F+D)\cdot h|\) and \(|(F-D)\cdot h|\) are at most one, and their maximum is \(f+|D\cdot h|\). From \(F^\top AF\ge\lambda f^2\) and \(D^\top AD\le\mu(1-f^2)+(\lambda-\mu)(1-f)^2\), the necessary average bound becomes
\[
 2r^2=T\le \lambda+2(r-\lambda+\mu)f-2\mu f^2.
\]
Since \(r\ge\lambda+\mu\) for \(r\le3/4\), the right side is increasing on \(0\le f\le1\). Its value at one is \(2r-r^2\). Thus \(r\le 2/3\).

If the four closing walls meet pairwise at an angle \(\pi/m\), then \(\sinh^2 L=\cos(\pi/m)\) and \(r=t\). An order-three triple is parabolic. Every \(m\ge5\) satisfies \(\cos(\pi/m)\ge\cos(\pi/5)>4/5\), hence \(r>2/3\), impossible. The [four-closure calculation](compact_four_order_four_axes.md) and its [two-component complement](compact_four_order_four_reducible.md) test the remaining order four by including the actual complementary edges. For an ultraparallel equal-length quartet the same average condition rules out \(t<3/4\); the single-edge comparison on four orthogonal directions gives \(t<4/5\). [Orthogonal single-edge comparison](compact_transverse_extrema.md#a-third-vertex-selected-by-hyperbolic-distance-to-the-diameter-line)
