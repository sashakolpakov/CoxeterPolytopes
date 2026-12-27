# A single affine H9 comparison for the entire nonnegative 601 rotation

Use the [open three-owner inequality](compact_singleton_owner_neighborhood.md) with precisely one change. In its six last terms replace \(h\) by
\[
 (.74,\ 1.40,\ 1.78,\ 2.07,\ 1.07,\ 1.07).
\]
Every new center is strictly larger than \(2a_+(3/5)\). Thus a sum below one still forces \(S_k>2a_+(3/5)\) on all six coordinates. This is the only use of these six terms in the geometric proof. Consequently the new sum is at least one at every actual transverse maximum, giving a second valid row per diameter cell.

For the normalized direct D6 heights \(b\), rotation tangent \(h\) and inverse Gram \(C\) of the [601 perturbation](compact_rotated_d6_mark.md), let \(k=(h^TCh)/(b^TCb)>0\). The moment assignment along the entire rotation has
\[
 S_D=2t\frac{(1-ku^2)Cb+2uCh}{1+ku^2}.
\]
If \(u<0\), each of the four new heights on old zero axes is negative. For \(u\ge0\), the numerator of the direct height 3 is \((1-ku^2)b_3+2u h_3\), which strictly decreases. Its value at \(u=1/24\) is strictly negative. Hence every parameter for which all heights are nonnegative lies in \([0,1/24]\).

Subdivide this closed interval into 32 equal rational intervals \([l,h']\). For each coordinate write \(v=(Cb)_i,\ w=(Ch)_i\). A rational lower bound for the numerator is \((1-k h'^2)v+\min(2lw,2h'w)\), and an upper bound is \((1-k l^2)v+\max(2lw,2h'w)\). All lower bounds are positive, so division by the extremal positive denominators and multiplication by \(2t\) give bounds for \(S_i\). Sum the worst six squared penalties on each interval and add the constant \(2r_*(1-r_*)/H\) from the singleton second moments. The exact maximum over all 32 interval bounds is strictly below one. Linearity excludes the convex hull of the whole physically admissible rotation, including signed-atom reexpressions preserving the same moments. The conclusion concerns this family of frames.

For a separate repair, begin at the central direct heights \((0,0,0,3/11,0,0)\), singleton amplitude \(7/11\) and the same \(o=(47,60,60)/97\). Apply the \(C\)-orthogonal rational rotation construction there at \(u=1/1000\). This preserves the D6 and singleton total energy and makes all direct marked heights exceed \(r_*/6\). Its different singleton axial length enters the two robust rows through the existing axial deviation term. The verifier prices this assignment directly and checks all cones before making a feasibility claim. [Exact interval and point constructor](compact_full_rotation_neighborhood.py)
