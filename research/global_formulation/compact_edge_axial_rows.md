# An edge length and its direction use the same diameter endpoint

Let \(p\) be one of the uniformly selected diameter endpoints, \(q\) the other, and \(d_i\) an inward unit edge direction. Write \(r=\operatorname{sech}d(p,q)\), \(x=(rq-p)\cdot d_i\), \(w=\tanh(L_i/2)\), and let \(p_i=p\cosh L_i+d_i\sinh L_i\) denote the neighboring vertex. The diameter comparison \(-q\cdot p_i\le-q\cdot p\) says exactly \(x\ge(\cosh L_i-1)/\sinh L_i=w\). Thus \(0\le w\le x\le1\) on each occurrence of this edge. For every surviving endpoint type and every edge, the second moment of \(x\) is the linear contraction of the measured height squares against \(C_{i\cdot}C_{i\cdot}^T/C_{ii}\), with \(C\) the inverse endpoint Gram in flow order. The parent records the mean of \(x\) in the corresponding component slot. The six quantities \(s_j=\int w^j/(1+w^2)^2\) for \(0\le j\le5\) are existing linear observations in the same endpoint measure. All formulas are homogeneous in the measure. [Time observations](compact_half_edge_support.md) · [Common endpoint measure](compact_diameter_pair.md)

A direct rational certificate follows from
\[
 x^2-w^2+\frac{(w-3/4)^6}{(1+w^2)^2}\ge0 .
\]
In the numerator of \(w^2-(w-3/4)^6/(1+w^2)^2\), the two terms of degree six cancel. The remaining polynomial uses exactly \(s_0,\ldots,s_5\). Thus the measured edge times alone give an explicit lower bound on \(\int x^2\). This certificate compares the original data before any auxiliary moment is chosen.

Write \([l,h]\) for the certified half-edge interval of the given axis. Since \(x+w\ge2l\), the inequality \(x^2-w^2\ge2l(x-w)\) also gives
\[
 s_6\le \int x^2-2l\int(x-w)-s_2-2s_4.
\]
The four-by-four Hankel matrix \((s_{i+j})_{0\le i,j\le3}\) is positive semidefinite by integration of cubic squares against \(1/(1+w^2)^2\). Replacing its last diagonal \(s_6\) by this upper bound preserves positivity, without any new coordinate.

For an additional direct comparison, set \(c=4/5\), \(d=1/20\). On the certified \(w\)-interval write \((1+w^2)^2=\sum_{k=0}^4 d_k B_k(w)\) in its degree-four Bernstein basis, where all \(d_k>0\). For each suffix of indices \(k\ge j\), the function \(R_j=\sum_{k\ge j}d_k B_k(w)/(1+w^2)^2\) is between zero and one. Pointwise \((w-c)R_j\le(w-c)_+\le(x-c)_+\). The inequality \(|x-c|\le((x-c)^2+d^2)/(2d)\) yields the affine row
\[
 \int \left(x^2+(2d-2c)x+(c-d)^2\right)-4d\int(w-c)R_j\ge0 .
\]
Each integral on the right involving \(w\) again needs only its six original observations. The same five rows are imposed at every axis.

The compiler retains the full dimension-nine parent, adding eighteen Hankel matrices, eighteen rational cubic-square tests and ninety positive-part rows. At D9 it uses the old nine slots. At \(E_8+A_1\) it uses the eight component slots and the singleton slot with the original flow numbering. These tests require neither a marked transverse vertex nor any assumption about the number of facets, other wall labels, or diameter. The local control compares all sixteen diameter-incident edges of the compact Bugaenko eight-dimensional example with the opposite diameter endpoint in its stored quadratic field. The ninth-dimensional half-edge interval bounds are inherited geometric inputs. [Exact distribution comparisons](compact_d9_edge_axial_dominance.md)
