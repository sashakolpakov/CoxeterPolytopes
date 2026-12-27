# Nine-dimensional faces at the two projective-plane corners of Borcherds' chamber

Every positive-dimensional face containing either of the two specified
all-right vertices of Borcherds' 21-dimensional chamber contains an
ideal vertex. More precisely, each of the 293,930 nine-faces at either
vertex contains **at least nine distinct ideal vertices**. This removes
587,860 distinct nine-faces from the compactness search. The conclusion
applies to the underlying faces irrespective of their dihedral angles.
[210 original wall normals](../../data/enumerations/borcherds_d4_h21_og10_carrier_obstruction.json) · [Dolgachev and Kondō's projective-plane configuration](https://arxiv.org/abs/math/0112283)

## The ideal endpoints

Use the ambient form with signature \((21,1)\) and outward wall normals
\(r_i\), so every wall inequality reads \((x,r_i)\leq0\). Forty-two
norm-two walls are indexed by the points and lines of \(\mathrm{PG}(2,4)\).
Normals of different points are orthogonal, as are normals of different
lines. The point-line product is \(-1\) for incidence and zero otherwise.
The 21 point walls meet in a simple finite corner whose other 189 wall
inequalities are strict. There is a second corner with the two roles
reversed. [Exact corner and adjacent-edge verification](../../results/fresh_h20_allright_edge_gate_20261013.md#exact-source-geometry)

For a point \(p\) choose any of its five lines \(L\). Define the vector
\[
  \delta=2r_L+\sum_{q\in L,\;q\ne p}r_q .
\]
There are four summands after \(2r_L\). The incidence products give
\((\delta,r_L)=0\) and \((\delta,r_q)=0\) for each of the four
points. Consequently \(\delta^2=0\). For the remaining point walls
the product is zero except at \(p\), where it equals \(-2\). Every
other original wall pairs nonpositively with \(\delta\), because its
products with the five root summands are nonpositive. The strict
timelike centre pairs negatively with their positive combination,
so \(\delta\) is nonzero and future null. Thus the edge obtained by
releasing \(p\) runs from the finite corner to a cusp. Different
released points yield distinct cusps by the location of the negative
point-wall product. [Recorded edge witnesses and independent check](../../results/fresh_h20_allright_edge_gate_20261013_review.json)

A nine-face at this corner retains twelve of the 21 independent walls.
It contains each of the nine incident edges obtained by releasing
one of the complementary walls, hence all nine associated cusps.
For a general positive dimension \(k\) the same reasoning supplies
\(k\) distinct cusps. Duality gives the statement at the line corner.
The two collections of nine-faces are disjoint. A face from the point
corner lies on twelve point walls, whereas the line corner lies on
none of them.

## Direct check of every twelve-wall support

A separate certificate reconstructs the incidence and all 210-by-210 wall
products from the Lorentz coordinates, verifies both finite corner rays,
and constructs ideal witnesses directly from each twelve-point set \(S\).
A line meeting \(S\) in four points gives the null combination above.
When no such line exists, write \(n_j\) for the number of lines meeting
\(S\) in \(j\) points. Count all 21 lines, the 60 point-line incidences
on \(S\), and the 66 unordered pairs in \(S\). This gives
\[
 n_0=3-n_5-n_1/3,\qquad n_3=24-5n_5+n_1/3\geq9.
\]
The three-point lines therefore have at least 27 incidences on twelve
points. Some two such lines \(L,M\) share a selected point. Sum the two
vectors \(2r_N+\sum_{q\in N\cap S}r_q\) for \(N=L,M\). The point
at their intersection occurs twice. The sum is orthogonal to both
lines and to all twelve retained walls. It is null, future directed
and feasible against every original wall by the same positive-combination
argument.

For each corner the run used a four-point line on 292,810 supports and
a pair of three-point lines on the remaining 1,120. It verified the
ambient halfspaces once for each distinct chosen combination and the
twelve required equalities for every support. The other finite corners of
the 21-dimensional chamber are outside this calculation.
[Checker](../../scripts/check_borcherds_nine_plane_corners.py) · [Exact output and examples](../../results/borcherds_nine_plane_corners_20261225.json) · [Execution receipt](../../results/borcherds_nine_plane_corners_run_20261225.json)
