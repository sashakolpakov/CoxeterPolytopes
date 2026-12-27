# A packing bound in the other direction

These proposed rows concern a \(d\)-face \(X\) of any compact Coxeter
chamber in dimensions eight to ten. All counts are on \(X\) before
taking a weighted sum. Write \(F_j=f_{d-j}(X)\), the number of
codimension \(j\) faces. In addition to the
[facet ranks](compact_angular_separating_faces.md), we can obtain
comparisons for several successive differences using one elementary
graph. Review of both arguments is pending.

## Pick disjoint faces

Fix \(1\le k\le i,\ 2i\le d-k,\ i+4\le d-k\). Then **every**
family of pairwise disjoint codimension \(k\) faces has size at
most \(g_i(X)\). Indeed take the simplicial polar boundary of \(X\)
in a Klein chart, with one common generic placement for the stresses.
A codimension \(k\) face has a dual \((k-1)\)-simplex \(\tau\).
Its link is the polar boundary of that face. Its \(i\)-th difference
is positive by the [missing-face bound](compact_angular_links.md#the-same-count-in-each-face)
in dimension \(d-k\). Thus [Novik and Zheng, Corollary 3.4](https://arxiv.org/pdf/2604.16905#page=8)
gives an affine \(i\)-stress on the closed star of \(\tau\) with
a nonzero term whose support contains \(\tau\), since \(k\le i\).
Extend the stress by zero. For any disjoint face, the two simplices
have union outside the polar boundary. No term in the other star
can contain \(\tau\). The chosen stresses are therefore linearly
independent. Their ambient dimension is \(g_i(X)\) by Theorem 3.2
of the same paper. This argument requires no realization of a
generic placement by the original wall normals.

## Count the intersecting pairs exactly

In the graph of these codimension \(k\) faces, join two that meet.
At a vertex of degree \(t-1\), the probability of being first
in its closed neighborhood in a uniform random order is \(1/t\).
The selected vertices are independent. For every positive integer
\(q\), the integer inequality \((t-q)(t-q-1)\ge0\) gives
\(q(q+1)/t\ge2q+1-t\). The ordered adjacent pairs whose intersection
has codimension \(\ell\) number
\(\binom{\ell}{k}\binom{k}{\ell-k}F_\ell\), by choosing the first
\(k\) walls and then the second set with union all \(\ell\) walls.
This uses simplicity. Averaging gives
\[
 q(q+1)g_i\ \ge\ 2q F_k-
 \sum_{\ell=k+1}^{2k}\binom{\ell}k\binom k{\ell-k} F_\ell .      \tag{1}
\]

For example, in dimensions nine and ten, choose \(k=2,\ i=3\).
Then
\[
 q(q+1)g_3 \ge 2qF_2-6(F_3+F_4).
\]
The face identities imply
\(F_3+F_4\le\binom d2 F_2+(d-1)g_3+g_4\).
Indeed for the coefficient of \(g_j\), \(0\le j\le2\), compare
\(\sum_{h=j}^{d-j}\binom{h}{d-s}\) at \(s=3,4\) with the same
sum at \(s=2\). The ratio is at most
\(\binom{d-1}{s-2}\). In fact the sums are
\(\binom{d-j+1}{s-j}\), and the ratio is largest at \(j=2\).
The coefficients on \(g_3,g_4\) are exact.
Take \(q=3d(d-1)\). In the pooled whole-chamber
class the [upper growth row](compact_angular_pooled_growth.md)
\(G_4\le L_3 G_3\) gives
\[
  [q(q+1)+6(d-1+L_3)]G_3\ \ge\ q\sum_X F_2(X)
\]
with the same weights on the right. This remains valid at zero
chamber mass and puts a positive lower slope on \(G_3\) in terms
of \(G_2\). In particular the upper and lower comparisons have
different jobs. The lower one prevents the loss of all higher
differences while a facet or ridge count remains.

## Coordinates

Apply (1) with the same nonnegative weight on every entry belonging
to one face, as in [the common walk construction](compact_angular_weighted.md).
The [generator](compact_angular_face_stresses.py) uses
\(F_s=\sum_{j=0}^{\lfloor d/2\rfloor}g_j\sum_{h=j}^{d-j}\binom h{d-s}\).
It uses \(g_1=(b-1)g_0\) at fixed surplus \(b<d\), keeping the
actual \(g_1\) when \(b\ge d\). It also implements the
[three second-difference estimates](compact_angular_separating_faces.md).
It adds no columns or restrictions on the 26 feature prices.
The argument covers every face in the stated classes in dimensions
nine and ten, including the chamber. Only a finite selection of
valid \(q\)'s is needed. The eight-dimensional example is a control.
None of these inequalities claims a dimension exclusion.
