# Transferring facet counts to the next dimension

We propose lower bounds of **132 vertices in dimension nine** and
**232 vertices in dimension ten** for compact hyperbolic Coxeter
chambers. The proof uses the [bounds on small faces](compact_angular_small_facets.md)
and the [disjoint-facet estimates](compact_angular_min_vertices.md).
The [linear rows](compact_angular_facet_transfer.py) use the same
measurements, with no new coordinates. These are necessary conditions.
The geometric inputs and the argument here remain subject to review.

Throughout, a side of a simple polytope is a facet, labelled in a
face of the chamber by its unique additional original wall. Write
\(v(X)\) for the vertex count and \(D(X)\) for the number of disjoint
pairs of facets of \(X\). If \(X\) has dimension \(d\) and \(d+b\)
facets, call \(b\) its surplus. We reserve *product facet* of an
eight-face for a seven-face of type \(\Delta^4\times\Delta^3\).

## Summing first differences over facets

Use \(h_X(t)=\sum_k f_k(X)(t-1)^k\) with \(f_d=1\), and put
\(g_i=h_i-h_{i-1}\) for its coefficients, taking \(h_{-1}=0\).
Thus \(g_0=1\), \(g_1=b-1\), \(g_2=\binom b2-D(X)\) and
\[
 v(X)=\sum_{j=0}^{\lfloor d/2\rfloor}(d+1-2j)g_j(X).
\]
Each \(k\)-face belongs to \(d-k\) facets, so
\(\sum_{Y\text{ facet}} h_Y=d h_X-(t-1)h'_X\). Taking differences
gives
\[
 \sum_{Y\text{ facet}}g_j(Y)=(d-j+1)g_j(X)+(j+1)g_{j+1}(X).
 \tag{1}
\]
In odd dimension \(d=2j+1\) the last difference \(g_{j+1}\)
vanishes by symmetry.

We use the [face-vector results in the parent](compact_angular_links.md#the-same-count-in-each-face).
In particular every seven-face has \(g_3\ge1\) and every eight-face
has \(g_4\ge1\), since all missing faces of the polar have dimension
at most four. We also use the Macaulay inequalities from the
\(g\)-theorem on each individual simple polytope. Here are the
small entries needed below. If \(g_j\le j\), then \(g_{j+1}\le g_j\).
If \(g_j\le j+1\), then \(g_{j+1}\le j+2\). Indeed in the first
case the degree-\(j\) binomial expansion consists of \(g_j\)
terms \(\binom ii\), all still one after increasing both indices.
At \(g_j=j+1=\binom{j+1}j\) the next bound is \(\binom{j+2}{j+1}\).

Thus every eight-face satisfies \(6g_3+4g_4\ge8+b\) by (1).
It has at least eleven facets, so \(g_3\ge2\), since \(g_3\le1\)
would also give \(g_4\le1\). Every nine-face has at least thirteen
facets and \(6g_4\ge9+b\). It follows that \(g_4\ge3\) and
then \(g_3\ge3\).

## An eight-face with twelve facets

Let \(X\) be such a face. We claim
\[
 D(X)\le2,\qquad 2v(X)\ge134-3D(X)=116+3g_2(X).
 \tag{2}
\]
In fact \(v=30+5g_2+3g_3+g_4\ge64\) by the
[seven-face argument](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions).
If \(g_2\le3\), then \(g_3\le4,\ g_4\le5\), giving at most
62 vertices. Thus \(g_2\ge4\). At \(D=0\) use \(g_2=6\),
\(g_3\ge2\) and \(g_4\ge1\) to get 67 vertices. At \(D=2\)
we already have 64. It remains to prove at least 66 when \(D=1\).

We give the incidence argument in detail because its equality case
will also be used for the whole nine-chamber. Recall the
[size-32 description](compact_angular_small_facets.md#facet-sizes-in-a-seven-face-with-32-vertices).
A seven-face with 32 vertices has ten sides and a unique disjoint
pair, of sizes 15 or 16. Uniqueness also follows from \(g_2\ge2\)
at surplus three. All its other sides have at least 23 vertices.

Suppose \(X\) has a disjoint pair \(Y,Z\), neither a product facet,
and \(v(X)\le65\). The sides \(Y,Z\) are both of size 32 by
the seven-face bound and parity. Each has ten sides, so both use
the same ten other labels. If \(v=64\), the two facets cover the
vertices. The [prism argument](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions)
makes \(X\) a prism over \(Y\), giving a second disjoint pair.

If \(v=65\), denote the sole vertex outside \(Y,Z\) by \(p\).
Its eight edges split four to each by the
[simplex group bound](compact_angular_groups.md#partition-the-directions).
The other 28 vertices of \(Y\) match the other 28 of \(Z\)
along their unique edges leaving the respective facet. Each
matched pair retains the same seven of the ten labels. Of the
four neighbors of \(p\) on each side, each retains seven of
the eight labels at \(p\), releasing a different one along
each of the eight edges. Therefore the two side sizes for any
one label differ by exactly one when it occurs at \(p\), and
are equal otherwise.

The two labels of sizes 15 or 16 must consequently be the same
in \(Y,Z\). Call them \(D,E\). Both cannot occur at \(p\),
since some neighbor in \(Y\) would retain both. Neither can
both be absent, since \(Y\) has at most two vertices outside
its pair and all four neighbors would be outside. Hence \(D,E\)
are disjoint in \(X\), as their intersection could have no vertex.
This gives a second disjoint pair again. If \(D(X)=1\) the
endpoints of its pair cannot be product facets, since a product
facet has only nine sides and so is disjoint from two others.
This proves (2).

## Nine-faces and the overlap of two small facets

Let \(X\) be a nine-face. With at least fourteen facets it has
at least 120 vertices. A disjoint pair gives this by the
[earlier estimate](compact_angular_sections8.md#how-disjoint-facets-constrain-the-next-two-dimensions).
Otherwise \(g_1\ge4,\ g_2\ge10,\ g_3,g_4\ge3\), giving at least
\(10+32+60+12+6=120\).

For exactly fourteen facets, no facet has eleven sides by the
[mark bound](compact_angular_disjoint_child.md#consequences-for-the-existing-counts).
The graph joining disjoint pairs is a matching, since a node of
degree at least two would have at most eleven sides. An endpoint
of any edge has twelve sides, and every other edge survives as
a disjoint pair in this facet. By (2) there are at most three
edges. If there is any edge its two endpoints already contain
at least \(64+64\) vertices. In all cases
\[
 g_2(X)\ge7,\qquad 3v(X)\ge360+8D(X)=440-8g_2(X).
 \tag{3}
\]

Call a nine-face with thirteen facets small. It has no disjoint
pair by the same mark bound, and all its facets have twelve sides.
The [small-face bound](compact_angular_small_facets.md#nine-dimensions)
gives \(v(X)\ge94\). Since
\(v(X)=70+4g_3+2g_4\), Macaulay gives \(g_3\ge4\). Summing
\(D(Y)=6-g_2(Y)\) over its facets gives by (1)
\[
 \sum_Y D(Y)=13\cdot6-8\cdot6-3g_3(X)\le18.
\]
In particular, if \(v(X)=94\), any one facet \(W\) has
\[
 v(W)=9v(X)-\sum_{Y\ne W} v(Y)
       \le 9\cdot94-12\cdot67+\tfrac32\cdot18=69
 \tag{4}
\]
by (2).

## The whole ten-chamber

Use the [disjointness argument for the ten-chamber](compact_angular_small_facets.md#the-whole-ten-chamber).
There are at least sixteen facets and at least two disjoint pairs.
If a component of the disjointness graph is a single edge, each end
meets the two members of another pair. Thus each has a disjoint
pair of its own and the two ends give at least 240 vertices.

Otherwise every nonisolated node occurs on a path of two edges.
Let \(x\) be the size of the middle facet and \(y\ge z\) the
sizes of the ends. Their ends overlap in at most \(4z/5\) vertices
by the simplex group bound. Writing \(w\) for that overlap and
\(t\) for the number outside all three, the
[edge count](compact_angular_min_vertices.md#an-eight-face-without-product-facets)
gives \(x\le y+z-2w+4t\). Therefore
\[
 4v(P)\ge5x+3(y+z)-2w\ge5x+3y+7z/5.
\]
If any node on the path is not small, its size is at least 120,
while the others have at least 94. This gives \(4v(P)\ge
5\cdot94+3\cdot120+7\cdot94/5>960\).

On the remaining nonisolated nodes all facets are small. Meeting
is transitive there since within a small facet all its sides
meet pairwise. Thus the disjointness graph on these nodes is
complete multipartite. Three parts give \(3\cdot94\) vertices.
With two parts each has at least two members since the degree
of a small node is at least two. In one part take two facets of
sizes \(x\le y\). If \(x=94\), their union has size at least
\(188-69=119\) by (4). Otherwise \(x\ge96\) by parity, so
the size is at least \(y+x/5\ge576/5\), hence at least 116.
Unions in opposite parts are disjoint. This proves **232**.

## Fourteen facets in dimension nine

For the whole nine-chamber \(P\) we need only exclude 130
vertices at fourteen facets. The [previous whole-chamber argument](compact_angular_min_vertices.md#the-whole-nine-chamber)
gives at least 130 in this case and at least 144 for more facets.
It gives at least 164 if a mark or a product occurs. Thus suppose
\(v(P)=130\) and neither occurs. There are at least two disjoint
pairs by the [whole-chamber inputs](compact_angular_disjoint_child.md#the-whole-chamber-and-the-two-published-inputs),
and they form a matching as in (3).

Each disjoint pair leaves at most two vertices outside its union.
One outside vertex is impossible since it has degree nine and
at most four edges into each facet. If every pair left two outside,
each endpoint would have 64 vertices. In such an endpoint the
two facets from a second disjoint pair have at least 32 vertices
each, since no product occurs. They therefore cover the endpoint.
Exchanging the pairs shows that their two unions coincide. Neither
outside vertex could enter that union along an edge, since two
new walls would have to be acquired. This contradicts connectivity.

Thus one pair covers all vertices, and \(P\) is combinatorially
a prism over an eight-face \(X\) with 65 vertices. Every other
disjoint pair gives one in \(X\), so we can use the notation
\(Y,Z,p,D,E\) in the proof of (2). In a prism, an intersection
of side facets is empty precisely when the corresponding
intersection in the base is empty. Every minimal missing set of
labels in \(X\) is therefore an **ambient** Lannér diagram.

### The two partitions

Let \(D\) occur at \(p\) and \(E\) be absent. The two sizes
of \(D\) differ by one. Choose \(Y\) so that \(Y\cap D\) has
15 vertices and \(Z\cap D\) has 16. The contributions to \(E\)
are equal and sum to at least 32, so each is 16. Write \(h\)
for the other label missing at \(p\) among the ten common labels.
In \(Y\) the vertex outside \(D,E\) is one of the four neighbors
of \(p\) since exactly three of them retain \(D\).

The six-face \(Y\cap D\) has side blocks of sizes five and three.
The label \(h\) is in the five-block, since otherwise \(p\) would
carry that entire block, forbidden by the
[five-wall rule](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).
Write \(T\) for the triple, \(Q\cup\{h\}\) for the five-block.
The three neighbors in \(Y\cap D\) omit \(h\) and respectively
one member of \(T\). Thus the four releases into \(Y\) are
\(T\cup\{D\}\), and those into \(Z\) are \(Q\).

The seven-face \(Z\) is a prism over
\(\Delta^3\times\Delta^3\), since its two size-16 facets cover
it. The four releases into \(Z\) show that \(Q\) is one block
of \(Z\cap D\), since each of its labels can be omitted with \(h\).
The other block is \(T\cup\{h\}\), and the same holds at
\(Z\cap E\). Every vertex on \(E\) is on a matched edge between
\(Y,Z\) since \(p\) misses \(E\). Thus \(Y\cap E\) has those
same blocks. The two remaining vertices of \(X\), outside the
four intersections of \(Y,Z\) with \(D,E\), are \(p\) and the
vertex in \(Y\) outside \(D,E\). Each carries \(T\cup Q\) and
misses \(h\).

### A short Gram obstruction

The preceding incidence description gives three minimal missing sets
\[
 L=Q\cup\{h\},\qquad N=T\cup\{h\},\qquad M=T\cup\{Y,D\}.
\]
Indeed the four intersections and two remaining vertices show that
none of these sets meets. The proper subsets of \(L\) and those
of \(N\) missing a member of \(T\) meet in \(Y\cap D\), and
\(T\) meets at \(p\). Deleting \(Y\) or \(D\) from \(M\) gives
a set meeting at one of the two remaining vertices. Deleting a
member of \(T\) gives a set meeting in \(Y\cap D\).

Use the [small Gram calculations](compact_angular_surplus.md#two-small-gram-calculations)
with unit outward normals. Let \(d_L(h)\) denote the largest inverse
diagonal at \(h\) on a proper subset. Choose a deletion of \(q\in Q\)
attaining it, using monotonicity of spherical inverse diagonals.
Then \(d_L(h)\ge8/5\). For every \(t\in T\) the set
\((L-\{q\})\cup(T-\{t\})\) meets in \(Y\cap D\).
Delete any bonds between \(Q-\{q\}\) and \(T-\{t\}\), preserving
positive definiteness. On eliminating \(Q-\{q\}\) the pivot left at
\(h\) is \(1/d_L(h)\). Eliminating \(T-\{t\}\) must subtract
strictly less than this, at most \(5/8\). Hence on \(N-\{t\}\)
the pivot at \(h\) is greater than \(3/8\). This gives
\(d_N(h)<8/3\).

The four-node calculation therefore forces \(N\) to be a four-cycle
with one double bond and \(h\) off it. Indeed all alternatives in
that calculation have a proper triple giving diagonal at least
three. Write \(T=\{1,2,3\}\) with a double bond \(1,2\), a
simple bond \(2,3\) and \(h\) attached to \(1,3\).

The two prism ends span a Lorentz plane, so at least one of
them has a bond to the indefinite diagram \(M\). Either end
meets every proper subset of \(M\) by the prism structure.
The contact cosine is at least \(1/2\), so at the contacted node
the largest proper inverse diagonal in \(M\) is strictly below
four. The five-node calculation leaves only the path with labels
\(5,3,3,3\) or the five-cycle with one double bond. Since \(M\)
contains \(1,2\), it is the cycle in order \(1,2,3,4,5\)
where \(4,5\) are \(Y,D\) in some order. But
\(\{h,1,2,5\}\) meets in \(Y\cap D\), by omitting 3 and
one member of \(Q\). The bonds at 1 have squared cosines summing
to at least \(1/2+1/4+1/4=1\), contradicting positive definiteness.
This excludes 130. The vertex count is even by the degree sum,
proving **132**.

## Lift and control

Use the same [joint lift](compact_angular_small_facets.md#joint-lift-and-rows)
and all 26 free feature coefficients. The occurrence counts and
first differences come from the full chamber, or from the
[same support face with its walk weight](compact_angular_weighted.md).
Each inequality on a face holds before summation. The class of
surplus at least the dimension uses the actual sum of \(g_1=b-1\)
in the facet count. In particular the Macaulay implications refer
to individual integral face vectors before multiplication by
nonnegative weights. All chambers in each stated dimension are
covered, without restrictions on the labels or on the number of
facets.

Use 132 only for a whole nine-chamber, including one obtained
by the [development of an active tree](compact_angular_sections8.md#a-vertex-count-for-the-same-trees).
There the same upper prices on active edges and the same vertex
charges apply. Proper nine-faces use (1), (3) and the thirteen-side
bound on \(g_3\). In dimension ten use 232 on the whole chamber
and on each of its possible surplus classes. The control computes
the \(h\)-vectors of the stored eight-chamber and all its facets
directly from the actual incidences, checks (1) through degree
three and evaluates every generated dimension-eight row. Only
surplus three is occupied at dimension eight in that example.
It does not test the hypothetical higher-dimensional cases.
