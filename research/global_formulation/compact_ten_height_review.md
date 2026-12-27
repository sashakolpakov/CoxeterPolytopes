# Review of the compact dimension-ten exclusion

The scaled dimension-ten LP is exactly infeasible. The working geometric
argument uses its certificate to exclude a compact hyperbolic Coxeter
ten-polytope with arbitrary facet count. For every hypothetical chamber
it suffices to construct one choice of centre and farthest vertex whose
data satisfy the LP rows. Independent author review of the inherited
geometric estimates and their implementations remains open.

The registered calculations retain their original proof inputs. Read the
centre prescription below with the detailed derivations of the local
inequalities, their combination into three rank inequalities and their
scaling into a closed LP.
[Local linear certificate](compact_walls/linear_program.md#local-linear-certificate) · [Rank inequalities](compact_walls/linear_program.md#projection-onto-the-original-lp) · [Scaling](compact_walls/linear_program.md#a-feasibility-test-without-a-strict-inequality) · [Terminal cases](compact_height_certificates.md#dimension-ten)

## The choice available in every hypothetical chamber

The earlier bound gives \(\tanh^2 R(c)\ge19/20\) for every interior
centre \(c\), where \(R(c)\) is the greatest vertex distance. Continuity
extends it to the closed chamber. Apply it at the centre of a smallest
enclosing ball. At most eleven farthest directions have a positive
weighted sum of zero, with weights \(\lambda_i\) summing to one. If
\(\Delta\) is the chamber diameter, taking the Lorentz square of the
weighted sum of the vertices gives
\[
 20\le\cosh^2 R(c)
 \le\cosh\Delta-(\cosh\Delta-1)\sum_i\lambda_i^2 .
\]
Since \(\sum_i\lambda_i^2\ge1/11\), this gives \(\cosh\Delta\ge219/10\).
Choose an interior \(z\) sufficiently close to a diameter endpoint.
Indeed, \(\tanh^2\Delta\ge 1-(10/219)^2=47861/47961>9979/10000\);
continuity gives \(E=\tanh^2 R(z)>9979/10000\) for such a \(z\).
Fix this \(z\) and one farthest vertex \(p\) throughout. This is the
centre prescription for the final energy-one LP. The arbitrary choice of
centre in the generic specification applies to the earlier \(19/20\)
calculation. The final family registration points to the near-diameter
construction.
[Earlier calculation](compact_walls/linear_program.md#reading-the-verification-records) · [Choice and proof](compact_walls/projections.md#choosing-one-centre-near-a-diameter-endpoint) · [Registration](../../results/compact_distance_20261223/n10/height1lp/family.json)

## What supplies the three new rows

The rank reductions at \(p\) leave three connected diagrams
\(A_{10},B_{10},D_{10}\), three rank-nine diagrams with a singleton,
and four rank-eight diagrams with a dihedral of one of six orders
\(3,4,5,7,8,9\). These give \(3+3+4\cdot6=30\) types. The six orders
restrict the old dihedral under the low-energy hypothesis. The new
opposite walls can have arbitrarily large labels or disjoint distances.
For a disjoint wall the parameter \(y=1/(\mu+\rho)\) covers the entire
tail \(\mu>1\). The two last ambient types have explicit splits. In
\(D_{10}\) they exhaust the finite labels and both sides of the disjoint
distance threshold. In \(D_9+A_1\) they exhaust both sides of the
singleton threshold and the remaining wall orthogonality choices.
[Rank reduction](compact_small_side.md#coverage-of-triples) · [Opposite wall domain](compact_walls/coverage.md#complete-contact-domain) · [Final cases and saved results](compact_height_certificates.md#dimension-ten)

The marked-wall bound uses \(F(Y)=-\langle z,Y\rangle/\cosh d(z,p)\).
At the maximum \(q\) on a highest wall \(d\), dividing this same
functional by \(H=F(q)\le1\) preserves the centre. Edges in the wall
obey the facet maximum comparison. The argument for the remaining
direction uses the separate half-edge inequality. A ridge of type
\(I_2(m)\) with \(m\ge4\), and the terminal \(D_4\) face used in the
last ambient cases, meet the Coxeter-face criterion. Thus the
lower-dimensional estimates used there have the required face type.
The marked table accounts for 1,897 direct and 3,140 ridge cases at
the height bound \(21/50\).
[Facet maximum](compact_walls/projections.md#a-half-edge-estimate-using-both-maxima) · [Ridge bound](compact_walls/marked_ridges.md) · [Face theorem, §2](https://web.ma.utexas.edu/users/allcock/research/doubling.pdf#page=8) · [Marked table](../../results/compact_mr10h420v4_data_20261225.json)

For example, when a branch closes by a linear price, it gives
\(v^\top\xi\ge h>0\) and \(h^2\ge v^\top Gv\). For the actual
vertex, \(G\) is positive definite and \(E=\xi^\top G^{-1}\xi\).
Cauchy–Schwarz then forces \(E\ge1\). Other branches can close through
an impossible wall configuration. Excluding \(E<1\) on each branch
justifies an energy inequality \(s_R\ge m_R\) for each of the three
remaining rank patterns, with energy \(s_R\) and mass \(m_R\).
[Local price and aggregation](compact_walls/linear_program.md#local-linear-certificate)

## The arithmetic and the comparison with 21

A separate rational calculation read the original LP and its parent,
recovered precisely those three new inequalities, and expanded the
saved multipliers. The normalized sum is \(E-1\). Homogenize by
\(M=\cosh^2 d(z,p)\) and put \(T=ME\). The sum gives \(T-M\ge0\),
where the unit norm of \(z\) gives \(M-T=1\). The constant in the
combined sum is exactly \(-1\), and every variable cancels.
[Review checker](../../scripts/review_compact_ten_height_certificate.py) · [Execution and input hashes](../../results/compact_ten_height_source_review_20261225.json)

The finite-volume proof of 21 has the same two steps. After descent,
Lemma 3.4 assigns a hypothetical counterexample to one of 5,706 systems
with a strictly positive gap. The LP calculation bounds that gap by zero.
Its verification section explicitly assigns the link classification and
wall eliminations to the geometric proof. For dimension ten this review
checked the centre choice, marked-facet normalization, terminal splits,
the two coverage totals and the final rational sum. It used the archived
local calculations across 19 ambient checker versions. A rule-by-rule
review of those implementations and the inherited rank and radius
inequalities is still outstanding.
[Finite-volume coverage](../../arxiv/linear_programming_dimension_bounds/main.pdf#page=11) · [Finite-volume verification scope](../../arxiv/linear_programming_dimension_bounds/main.tex#L5594) · [Compact ambient coverage](../../results/compact_energy10galea2_20261225.json)
