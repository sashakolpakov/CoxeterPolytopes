# A Coxeter cover of the one-skeleton of the Bugaenko facet

The [60-wall chamber](conway_bugaenko_ridge_and_facet.md) has a
compact facet \(P_8\) with 41 vertices and 164 edges. A further
45,624 mirrors cover the ideal directions above **all 164 edges**.
Successive new mirrors along each strip alternate between angles
\(\pi/3\) and \(\pi/4\). The chamber still contains ideal directions
above a two-dimensional face of \(P_8\).
[Complete strip parameters](../../results/conway_nine_nonright_edge_chains_20261226.json)

Write \(a\) for the outward unit normal to \(P_8\). A covering wall
whose ball has center \(p\) and hyperbolic radius \(R\) has norm-two
normal
\[
 c=\frac{\sqrt2}{\sinh R}\bigl(p-\cosh(R)\,a\bigr).
\]
For two centers on an edge at distance \(d\), an angle \(\pi/m\)
requires
\[
 \cosh d=\cosh R_1\cosh R_2+\cos(\pi/m)\sinh R_1\sinh R_2 .
\]
This gives \(\max(R_1,R_2)<d<R_1+R_2\). The two open balls therefore
cover the segment between the centers. For nonconsecutive members of
a chain, the center distance exceeds the sum of the two radii.

Parametrize a base edge as \(p(t)=p_0\cosh t+u\sinh t\), where \(u\)
is its forward unit tangent. For each of the 48 outer walls \(C\),
with \(b_C=-\langle a,C\rangle>0\), put
\[
 H_C(t)=-\langle p(t),C\rangle/b_C=h_C\cosh(t-f_C).
\]
The wall cuts the ideal ray \([p(t)-a]\) when \(H_C(t)<1\).
Intersecting these open intervals with every edge gives exactly 162
closed gaps. Every gap lies strictly inside its edge, since all the
endpoints were cut in the 60-wall chamber.
[All interval boundaries](../../results/conway_nine_edge_cover_20261226.json)

Use an even number \(n\) of centers per gap. Assign \(\sinh R=z\)
at each interior center and \(\sinh R_e=4z\) at the two terminal
centers. The terminal center nearest \(C\) is placed at
\(H_C(t)=\cosh R_e\), giving a right angle to \(C\). If the
gap extends from \(f_L+\operatorname{arcosh}(1/h_L)\) to
\(f_R-\operatorname{arcosh}(1/h_R)\), its first center is at
\(t_L=f_L+\operatorname{arcosh}(\cosh R_e/h_L)\) and its last is
at \(t_R=f_R-\operatorname{arcosh}(\cosh R_e/h_R)\).
The terminal balls overlap the existing open intervals. This is
checked by the strict inequalities \(t_L-R_e\) below the left
boundary and \(t_R+R_e\) above the right one.

Choose \(z\) by setting \(t_R-t_L\) equal to the sum of all
\(n-1\) prescribed spacings, beginning and ending with order three.
The left side strictly decreases with \(z\) and the right side
strictly increases. Choosing the unique root between certified
rational brackets enforces the prescribed contacts exactly. Directed
interval bounds check the other wall products strictly below \(-2\).
The seven original sides containing the edge are perpendicular to
every new wall centered on that edge.

For two different edges, a supporting facet of one separates its
gap from the closed gap on the other. Lower bounds on distance to
such a hyperplane give explicit separations between the strips.
Two different gaps on the same edge use their geodesic separation.
Every chain radius is smaller than half its relevant inter-gap
separations. This proves that walls on different strips are mutually
ultraparallel. The new chamber has 22,812 order-three and 22,650
order-four pairings between successive new mirrors.
[Distance and separation checks](../../results/conway_nine_entire_one_skeleton_20261226.json) · [Mixed-angle verification](../../scripts/check_conway_nine_nonright_edge_chains.py)

Let \(p\) be the future unit normalization of the sum of the archived
unit vertices 0, 1 and 2. It is in the relative interior of their
two-face. The old outer wall products with \(p-a\) are strictly
negative. For each closed edge gap the checker bounds the maximum
new radius strictly below the distance from \(p\) to that gap.
Thus \(p-a\) satisfies every new wall strictly as well.
Moving \(p\) towards the interior of \(P_8\) keeps these strict
inequalities. Every vertical two-face over an edge is now compact,
and the nine-dimensional chamber still has infinite volume.
