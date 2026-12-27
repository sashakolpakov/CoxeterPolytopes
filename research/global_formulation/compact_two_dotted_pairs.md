# Distances between two pairs of disjoint facets

Let \(P\) be a compact hyperbolic Coxeter polytope of any dimension, \(\Delta\) its diameter and \(r=\operatorname{sech}\Delta\). Let \(A,B\) be distinct unordered pairs of ultraparallel facet normals. Write \(d_A,d_B\) for their interfacet distances and \(e_A=\cosh d_A-1,\ e_B=\cosh d_B-1\). Then
\[
 \tanh d_A\,\tanh d_B\ge r/2,\qquad e_Ae_B>r^2/16.
\]
If the pairs share a facet, \(\tanh d_A\,\tanh d_B\ge r\). In particular the entire chamber contains at most one pair with \(\cosh d-1<(1-r/2)^{-1/2}-1\). This threshold exceeds \(r/4\) for \(r>0\).

## Midpoints

For \(A=\{N,W\}\) let \(a=-N\cdot W=1+e_A\). Its normalized sum \(z_A=(N+W)/\sqrt{2e_A}\) is a future unit point, since its product with any interior point of the chamber is negative. Its products with \(N,W\) are negative, and acuteness makes its product with every other wall nonpositive. Define \(z_B\) likewise, and put \(S=-(N_A+W_A)\cdot(N_B+W_B)\). Thus
\[
 0<S=2\sqrt{e_Ae_B}\cosh d(z_A,z_B)\le 2\sqrt{e_Ae_B}/r .
\]
For disjoint supports all four summands in \(S\) are nonnegative. One is positive since \(S>0\), so some cross contact is at least \(1/2\) by the Coxeter angle spectrum. If the pairs both include \(U\) and have remaining walls \(V,W\), then \(S=a_A+a_B-1-V\cdot W\ge1+e_A+e_B>1\). This gives \(e_Ae_B\ge r^2/16\) directly. The estimate using feet below gives strict inequality.

## The four feet

The foot of \(A\) on the hyperplane with normal \(N\) is the point
\[
 X_A(N)=\frac{W+aN}{\sqrt{a^2-1}}.
\]
It is future unit, perpendicular to \(N\), and its product with \(W\) is \(-\sqrt{a^2-1}\). Each other facet inequality follows from the nonpositive Gram entries. Thus both possible feet belong to \(P\). Their mean equals \(\sqrt{1+e_A/2}\,z_A\), by direct substitution. Averaging the four diameter comparisons on the feet of both pairs gives
\[
 4\frac{e_A}{1+e_A/2}\frac{e_B}{1+e_B/2}\ \ge\ r^2 S^2 .
\]
Its left side is strictly below \(4e_Ae_B\), proving the strict elementary gap.

For four different facets orient each pair so that \(k=-N_A\cdot N_B\) is a largest cross contact. Write \(c_{uv}=-u\cdot v\). The product \(-X_A(N_A)\cdot X_B(N_B)\), multiplied by \(\sqrt{(a_A^2-1)(a_B^2-1)}\), is
\[
 c_{W_A,W_B}+a_A c_{N_A,W_B}+a_B c_{W_A,N_B}+a_Aa_B k .
\]
All four summands are nonnegative and \(k\ge1/2\). The two feet are within \(\Delta\), so division by \(a_A a_B\) gives \(\tanh d_A\tanh d_B\ge kr\). When \(N_A=N_B=U\), use the two feet on \(U\) instead. The numerator becomes \(a_Aa_B-V\cdot W\ge a_Aa_B\), giving the common-facet bound. These arguments also allow \(k>1\) when a cross pair is itself ultraparallel. The one-exception assertion follows by comparing the two distances with \(\tanh^2 d=r/2\).

## The dotted second opening at a \(D_9\) endpoint

Use one-based numbering from the long tip and let \(a_i=-n_i\cdot w_i\). The inherited first-opening reduction gives \(w_1\ne w_2\), \(w_1\perp n_2\), \(w_2\perp n_1\), and \(n_1\cdot n_2=-1/2\). The pure first wall satisfies \(\ell_1 w_1=t_1p-U_1\), \(\ell_1=y_1/\sqrt2\), \(U_1\cdot n_1=1/\sqrt2\), and \(y_1\ge7/8\). In particular \(a_1=1/y_1\le8/7\). These are localized inputs for the following specialization. [Opening and time identities](compact_d9_opening_rows.md) · [Coverage records](compact_height_certificates.md#a-disjoint-first-opening-in-d_9)

On the dotted second branch set \(v=1/a_2\) and \(k=-w_1\cdot w_2\ge0\). The second reciprocal \(v\) is defined directly from the Gram entry, as the general stored opening parameter can also contain a retained-wall contribution. The midpoint product gives \(4e_1e_2\ge r^2(1/2+k)^2\), hence \(e_2\ge 7r^2/16\). The two feet on \(n_1,n_2\) give the stronger bound
\[
 (1-y_1^2)(1-v^2)\ge r^2(1/2+k y_1v)^2,\qquad
 a_2\ge(1-16r^2/15)^{-1/2}>1+8r^2/15 .
\]
Here \(1-y_1^2\le15/64\); the feasibility of the first inequality itself makes \(1-16r^2/15>0\). This supplies a radius-dependent bound at the second wall alongside the [radius-independent exclusion](compact_d9_second_disjoint_gap.md).

## Scope and exact controls

The one-pair feet and their containment were established in the [local comparison](compact_walls/README.md#a-gap-at-both-feet). The [perpendicular edge counting lemma](compact_angular_perpendicular_pairs.md) identifies edges that determine different pairs. The argument here compares the distances of every two distinct unordered pairs in the chamber. Felikson and Tumarkin use a product of hyperbolic sines for selected side distances in a planar Lambert-quadrilateral argument. They also classify compact polytopes having exactly one dotted pair. [Essential hyperbolic Coxeter polytopes, pp. 8–9](https://preprints.ihes.fr/storage/fewdots_.pdf#page=8) · [Coxeter polytopes with a unique pair of non-intersecting facets](https://arxiv.org/abs/0706.3964)

The [exact checker](../../scripts/check_compact_two_dotted_pairs.py) examines the complete set of unordered pairs in each control and records every minimizer of \(16e_Ae_B\cosh^2\Delta\). Bugaenko’s original eight-dimensional chamber has the single dotted pair \(\{9,10\}\) in zero-based wall numbering and therefore supplies no pair-of-pairs comparison. In the regular right-angled pentagon all five nonadjacent side pairs are dotted. Each gap has \(\cosh d=\varphi\), and the diameter between nonneighboring vertices has \(\cosh\Delta=\varphi^2\) by the right-triangle cosine rule. Thus all ten comparisons, including five with a common wall, give the same ratio \(16\varphi^2\). The known six-dimensional chamber \(P_{6,10}\) supplies a further control with three distinct comparisons and unequal distances.
