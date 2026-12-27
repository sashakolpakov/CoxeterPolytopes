# The orthant weight at both ends of every diameter

Let \(A\) be the unit Gram of the nine normals at one end of the marked
diameter, \(C=A^{-1}\), \(f\) its normalized nonnegative heights at the
other end, and \(r=\operatorname{sech}\Delta\). The original joint
observations give \(f^\top C f=1-r^2\), \(0<r\leq1/11\).
Set \(b_i=\lceil 10^7\sqrt{C_{ii}}\rceil/10^7\) in each of the two
possible frames. The norm triangle inequality and the diameter prior give
\[
 \sum_i b_i f_i\ \geq\sqrt{1-r^2}\ \geq 1-r^2\ \geq 1-r/11.
\]
Thus \(L=\sum_i b_i f_i-1+r/11\) is nonnegative. In each unordered
endpoint pair and in each orientation let
\(a=\int L,\ b=\int Lr,\ y=\int Lf\). The Euclidean vector
\((r,C^{1/2}f)\) has unit length at each observation, so
\[
  \begin{pmatrix}a&b&y^\top\\ b&a&0\\ y&0&a A\end{pmatrix}\succeq0.
\]

The integration uses the existing pair-conditioned joint moments. A
zero-mass cell gives the zero matrix. The two equal-frame cells and the
mixed cell each supply two oriented blocks. Symmetric labels in the
equal-frame cell use the inherited identification. Every hypothetical
chamber in the parent has this lift for all facet counts and labels.
[Selection of the diameter pair and height identities](compact_diameter_pair.md) · [Earlier endpoint weights](compact_endpoint_weighted_heights.md)
