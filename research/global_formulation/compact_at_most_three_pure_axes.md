# At most three pure singleton edges at a transverse maximum in dimension nine

Let \(P\) be a compact hyperbolic Coxeter nine-polytope, and let \(v\) be a vertex maximizing distance to a fixed complete geodesic. Call a singleton edge **pure** here if its released wall is an isolated \(A_1\) in the spherical diagram at \(v\) and its entering wall is perpendicular to its eight retained walls. Then **at most three such edges meet at \(v\)**. The line can in particular join any two diameter endpoints. The proof applies to every choice of edge lengths, Coxeter orders, remaining vertex factors and number of facets. A hypothetical compact nine-polytope could still have a maximizing vertex with fewer pure closures.

## One line must satisfy all comparisons

Use the Klein chart at \(v\). Directions \(p,q\) to the two ideal ends of the line have unit norm. Every chamber point with Klein coordinate \(x\) obeys
\[
 (p+q)\cdot x-(p\cdot x)(q\cdot x)\ \ge\ \|x\|^2.
\]
Indeed, the squared hyperbolic cosine of its distance to the line, divided by that at \(v\), is \((1-p\cdot x)(1-q\cdot x)/(1-\|x\|^2)\). The maximum over chamber vertices bounds the distance throughout the chamber by geodesic convexity. This comparison includes nonadjacent vertices and interior comparison points. [Line distance formula](compact_stencil_actual_line.md)

For an explicit certificate, take nonnegative weights on comparison points and form \(T=\sum w\|x\|^2\), \(b=\sum wx\), and \(A=\sum wxx^\top\). Maximizing the weighted right-hand allowance over the second unit direction gives \(T\le b\cdot p+\|b-Ap\|\). To disprove this, check \(T>\|b\|\) and find \(\gamma>0\) such that
\[
 \begin{pmatrix}
 T^2-\|b\|^2-\gamma &(Ab-Tb)^\top\\
 Ab-Tb &bb^\top-A^2+\gamma I
 \end{pmatrix}\succ0 .
\]
For unit \(p\) the quadratic value at \((1,p)\) is \((T-b\cdot p)^2-\|b-Ap\|^2>0\). The same witnesses work in any extra orthogonal directions because the additional block is \(\gamma I\). [Product certificate](compact_pure_closure_line_moments.md)

## The necessary points for four closures

Suppose four pure edges exist. Write their unit wall normals as \(w_i=s_i v+c_i e_i\), with \(s_i=\sinh L_i\), \(c_i=\cosh L_i\), and \(t_i=s_i/c_i\) in increasing order. The \(e_i\) are mutually orthogonal. Each point with \(0\le x_i\le t_i\) and \(\sum_i t_i x_i\le1\) is compulsory: its ray has positive expression \((1-\sum_i t_i x_i)v+\sum_i(x_i/c_i)w_i\). The known walls satisfy their inequalities by the coordinate bounds, and every other wall has nonpositive product with each summand. The same construction allows a segment in the five-dimensional complement to occupy the remaining coefficient of \(v\). [Clipped comparisons](compact_five_pure_box_duals.md)

A single entering wall can close at most four edges out of a vertex. Any minimal nonface among this wall and the original incident walls must contain each released axis on an edge it closes, and compact minimal nonfaces have at most five nodes. Thus the five complementary edges have at least two owners. A large wall height gives a long comparison along its edge. When the owners are small, the pure-axis angle gaps force their spatial vectors into the complementary space. Two nonincident walls of heights \(h_1,h_2\) and Gram entry \(-g\), \(0\le g<1\), have a common perpendicular foot from \(v\) at squared hyperbolic sine \((h_1^2+2g h_1h_2+h_2^2)/(1-g^2)\). Its positive wall expression keeps it inside every other halfspace. This supplies a larger complementary comparison in the alternative case. [Interval-specific lower bound and proof](compact_four_unequal_products.md)

## Exhausting all lengths and labels

For distinct pure owners the product magnitude is \(s_i s_j\). Its square is either \(\cos^2(\pi/m)\) or greater than one. The cover uses rational bounds through order 32 and the whole remaining interval extending to infinity. Updating intervals for \(z_i=s_i^2\) uses \(P_{ij}=z_i z_j\), \(z_i^2=P_{ij}P_{ik}/P_{jk}\) and equality of the three opposite-pair products. Impossible labels, parabolic simple triangles, equal lengths already covered, additive comparisons and the rational product matrices remove boxes. Every division and rounding encloses all possible exact values. [Complete interval rules](compact_four_unequal_products.md)

Four equal lengths with common finite order reduce to three cases. Order three contains an affine triangle. For orders at least five, averaging the six pure-axis pair diagonals while using \(F=(p+q)/2\perp D=(p-q)/2\) forces \(t\le2/3\), contradicting \(\cos(\pi/m)>4/5\). At order four the complementary rank-five diagram is either irreducible, has exactly two factors, or has at least three. In those cases the closing wall contacts or the collar enforce an additional orthogonal comparison. The case with an \(A_1\) and a rank-four factor uses the independently established impossibility of five pure singleton edges. Equal ultraparallel owners also have a separate six-interval product verification. [Order four](compact_four_order_four_axes.md) · [Two factors](compact_four_order_four_reducible.md) · [Five pure axes](compact_five_pure_axes.md) · [Equal ultraparallel owners](compact_four_equal_dotted_product.md)

The sorted four-dimensional cube was subdivided to denominator 1024. The three frozen batches left successively 91, six and one box. Its lower indices are \((523,659,659,659)\). Here the short-long products must all be \(1/2\), and the common long-long product must be \(1/\sqrt2\). The smallest complementary closing height is \(s\), where \(s^2=1/\sqrt2\), and every closer below \(\sqrt2s\) has precisely that height and no old singleton contact. The two-owner argument supplies a point at squared Klein parameter at least \(2-\sqrt2\). It and three clipped points, one for each pair of the three long directions, give the last strictly positive rational product matrix. [First batch](../../results/compact_four_unequal_products1_20261226.json) · [Second batch](../../results/compact_four_unequal_products2_20261226.json) · [Third batch](../../results/compact_four_unequal_products3_20261226.json) · [Last case](compact_four_pure_last_box.md) · [Last four weights](../../results/compact_four_pure_last_box_20261226.json)

The [verification-only composition](../../scripts/verify_compact_four_pure_axis_cover.py) starts again from the full sorted cube. It independently splits each side at its exact dyadic midpoint, tracks the volume of all permutations of every box, and checks every original exclusion count and remaining box. It replays the exact interval screening and independently forms the full homogeneous product matrix from the saved point weights, using rational leading determinants rather than the generator's elimination pivots. It also replays the five-axis continuum and its 132 residual duals, both order-four contact audits, all six equal-dotted certificates in five tangent coordinates, and the terminal cell. It verifies all retained source hashes before and after the replay. No numerical optimizer or new weight search participates.
