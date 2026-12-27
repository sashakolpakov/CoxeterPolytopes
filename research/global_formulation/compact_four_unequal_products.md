# Covering unequal lengths on four arbitrary pure singleton axes

At a transverse maximum of a compact Coxeter nine-polytope, let four isolated singleton directions have entering normals \(w_i=s_i v+c_i e_i\), with orthonormal \(e_i\), \(s_i=\sinh L_i\), \(c_i=\cosh L_i\), and order \(t_i=\tanh L_i\) increasingly. No equality of lengths is assumed. The [checker](../../scripts/check_compact_four_unequal_products.py) treats the entire sorted unit cube by closed dyadic boxes, retaining every region where its sufficient exclusion tests fail.

## Coxeter intervals and exact contractions

Write \(z_i=s_i^2\), \(P_{ij}=z_i z_j\). Each \(P_{ij}\) equals \(\cos^2(\pi/m)\) for some integer \(m\ge3\), or exceeds one. Positive rational enclosures through order 32, followed by the entire interval from a lower enclosure at 33 to infinity, cover this spectrum. The identities \(P_{12}P_{34}=P_{13}P_{24}=P_{14}P_{23}\) and \(z_i^2=P_{ij}P_{ik}/P_{jk}\) give interval contractions with divisions only by positive quantities, with unbounded endpoints allowed. Each pass rounds outwards. A bound from finitely many passes remains a necessary enclosure. Three forced simple bonds are impossible in a compact chamber. If two products on bonds sharing an index are forced to the same finite label, the other positive heights coincide. Propagating these identities can reduce a cell to the [equal finite quartet](compact_pure_closure_line_moments.md); the order-four exclusion is used only when its complete verification receipt is present.

## A larger point in the complementary space

Let the interval give \(t_i\le u_i\) and \(T=u_4\). The [collar](compact_short_edge_collar.md) of the shortest pure edge gives a uniform lower bound \(B\) on the squared height of every other exterior wall. A complementary closer \(q=hv+y\) with \(h^2<K=1/(4T^2)\) has no old singleton contact, since its contact with old axis \(i\) is at most \(s_i h/c_i=t_i h<1/2\). All four positive products \(s_i h\) with the four entering walls then belong to the Coxeter spectrum. Intersecting their possible intervals with \([B,K]\) can increase the lower bound to \(B'\). If that interval is empty, a valid lower bound is \(\max(B,K)\).

There is a complementary point of squared hyperbolic sine at least
\[
 H=\max\{B',\min(K,1,2B')\}.
\]
Each complementary edge is long enough for the bound \(B'\). For the possible improvement, at least two distinct walls close the five complementary edges, because a minimal nonface containing one closer contains every old axis released onto that closer and has order at most five. If some closing height is at least \(\sqrt H\), its edge gives the point. Otherwise two such distinct walls \(q_1,q_2\) have heights \(h_1,h_2<\sqrt H\le1\), both in the zero-old-contact range. Their spatial parts are in the complementary space and have nonnegative inner product by the nonnegative inverse spherical Gram. Consequently \(g=-q_1\cdot q_2\) lies in \([0,h_1h_2]\) and \(g<1\). Projecting \(v\) onto both walls gives the future ray
\[
 v+\frac{h_1+g h_2}{1-g^2}q_1+
     \frac{h_2+g h_1}{1-g^2}q_2.
\]
The positive expression satisfies all other walls; the displayed ray has products zero with those two walls. Its squared hyperbolic sine of radial distance from \(v\) after normalization is \((h_1^2+2g h_1h_2+h_2^2)/(1-g^2)\ge2B'\). This proves the claim for every spherical type in the remainder and provides a complementary subsegment of squared Klein parameter at least \(H/(1+H)\).

## Exact shared-direction certificate

Using these enclosures the checker constructs the [rational clipped extrema and mixed points](compact_five_pure_box_duals.md), with one guaranteed complementary point. The individual orthogonal-block sum is a first test. For the other boxes the [shared ideal-directions matrix](compact_pure_closure_line_moments.md) is applied in dimension five (four axes and one orthogonal direction). Any remaining perpendicular coordinates contribute a positive diagonal \(\gamma I\). Each certificate contains nonnegative rational weights indexed by the chosen shape and a positive rational \(\gamma\). Before rejecting a cell it verifies \(T>0,\ T^2>\|b\|^2\) and all six rational positive-definiteness pivots. Numerical proposals never decide a cell. A capped batch can be resumed from its exact list of remaining dyadic boxes. The recorded point weights and deterministic geometric contractions allow the exclusions to be replayed.
