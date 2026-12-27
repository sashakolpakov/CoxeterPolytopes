# How many vertices can lie outside a disjoint pair?

**Proposed refinement pending independent review.** A compact Coxeter
nine-chamber with at least fifteen facets has at least **164 vertices**.
Together with the [fourteen-facet exclusion](compact_angular_fourteen.md)
this would apply to every compact Coxeter nine-chamber. The argument
also explains why the minimum from counting two facets separately
need not be attainable.

Write \(v(X)\) for a vertex count. We join facets by an edge in a
graph when they are disjoint. All graph degrees below refer to this
graph. A facet of degree \(r\) in an \(m\)-facet polytope has
\(m-1-r\) facets of its own. These are labelled by the other facets
it meets. This uses simplicity alone.

## Two counts in a simple face

Suppose that \(A\) is disjoint from \(B,C\) and write
\(x=v(A), y=v(B), z=v(C), w=v(B\cap C)\), with \(y\ge z\)
and \(v(\varnothing)=0\). If \(t\) vertices lie outside their
union and there are \(V\) in all, then
\[
 x\le y+z-2w+4t,\qquad V=x+y+z-w+t.
\]
The \(x\) edges leaving \(A\) cannot go to \(B\cap C\), because
an edge acquires just one new facet. At most one can end at each
vertex of exactly one of \(B,C\), along the edge leaving that
facet. Each remaining vertex can receive at most four by the
[simplex group bound](compact_angular_groups.md#partition-the-directions).
The same count for \(B\cap C\) inside \(C\) gives \(w\le4z/5\).
Consequently
\[
 4V\ge 5x+3(y+z)-2w \ge 5x+3y+7z/5 .                         \tag{1}
\]

Here is a second way to use the edges leaving a facet. If \(X,Y\)
are disjoint and \(t\) vertices lie outside them, **every face**
\(Z\) disjoint from \(X\) and meeting but not contained in \(Y\)
satisfies
\[
                              v(Z)\le5t .                     \tag{2}
\]
Indeed the edges of \(Z\) leaving \(Z\cap Y\) must end outside
both \(X,Y\), and at most four have the same endpoint. This
also holds if \(Z\) misses \(Y\), by direct counting.

## The possible sizes of the facets

Let \(P\) be the nine-chamber. If a seven-face of type
\(\Delta^4\times\Delta^3\) or an eight-face with eleven sides
occurs, the [earlier argument](compact_angular_min_vertices.md#the-whole-nine-chamber)
already gives at least 164 vertices. Exclude both for the rest of
the proof. Every seven-face has at least ten facets and
[32 vertices](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions).
With at least eleven facets it has
[40 vertices](compact_angular_prism_rigidity.md#eleven-facets-in-dimension-seven)
or more, and with at least twelve it has at least 42 by the same
argument. We will use the [face-vector formulas](compact_angular_facet_transfer.md#summing-first-differences-over-facets)
in all three dimensions.

Each facet \(X\) of \(P\) has at least twelve sides. With twelve
it has [at least 66 vertices](compact_angular_prism_rigidity.md#the-one-remaining-vertex-in-an-eight-face).
With thirteen or more we have the following alternatives.

* If the disjointness graph of \(X\) has no edges, then
  \(g_1\ge4,\ g_2\ge10\), giving \(v(X)\ge9+28+50=87\).
* If its edges form a nonempty matching, both ends of an edge
  have at least eleven facets. Thus \(v(X)\ge2\cdot40=80\).
* If some component has at least three nodes, we claim
  \(v(X)\ge78\). Suppose instead that \(v(X)\le77\). Every
  node in the component occurs on a path of two edges. If any of
  the three facets has at least 40 vertices, (1) gives
  \(4v(X)\ge5\cdot32+3\cdot40+7\cdot32/5>308\).
  Thus every node in the component has exactly ten sides,
  hence degree \(s-11\ge2\) where \(s\) is the number of sides
  of \(X\). The two ends of any such path meet, since three
  disjoint facets already give 96 vertices. If the ends have
  different neighborhoods, their union of neighbors has at least
  \(s-10\) labels. The intersection of the two ends therefore has
  at most \(s-2-(s-10)=8\) sides. It is a six-face and has at
  most 16 vertices by the [two-simplex product description](compact_angular_sections8.md#vertex-lower-bounds-in-dimensions-six-through-eight).
  Now (1) gives \(4v(X)\ge11\cdot32-32=320\).
  Otherwise the component is complete bipartite. Indeed, for an
  edge the neighborhoods of its ends are disjoint, and each member
  of either neighborhood has the entire other neighborhood as
  its set of neighbors. Each part contains two or more facets.
  Two in one part cover at least \(\lceil32+32/5\rceil=39\)
  vertices by the intersection estimate in (1). The two parts
  give disjoint unions, proving the claim.

The estimate of 78 for an eight-face uses just the absence of
product facets in that face and the cited counts on seven- and
six-faces. It holds in ambient dimensions eight through ten.

## Applying the counts to the chamber

Suppose \(V=v(P)<164\), so \(V\le162\) by the degree sum in
dimension nine. There is a [pair of disjoint facets](compact_angular_disjoint_child.md#the-whole-chamber-and-the-two-published-inputs).

**A matching.** If the graph of \(P\) is a matching, take any
edge \(XY\). Each end has at least thirteen sides, hence at least
78 vertices, leaving \(t\le6\) outside. If two disjoint sides of
\(X\) come from facets of \(P\) that meet, those facets intersect
in a seven-face \(Z\) avoiding \(X\). Neither label is \(Y\),
and \(Z\) cannot be contained in \(Y\) by simplicity. Thus
\(32\le v(Z)\le5t\le30\) by (2). This rules out every such
additional pair. The disjointness graphs inside \(X,Y\) are
therefore matchings as well, giving at least 80 vertices each.

There are at least two disjoint pairs by the same whole-chamber
input. Each pair other than \(XY\) survives in both ends. Some
endpoint must have exactly 80 vertices. Indeed, otherwise both
ends of every edge would have 81 each and cover the chamber.
The chamber would then be a prism over \(X\), by
[matching the edges leaving each base](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions).
Inside \(X\) the two sides inherited from another pair each
have at least 40 vertices and their sizes are even. Both must
therefore have 40 vertices. Their prisms in the chamber give the
required endpoints of size 80.

Now choose \(X\) of size 80. The two sides of an inherited pair
cover it, so \(X\) is itself a prism over a seven-face \(F\) with
40 vertices. Each end of the inherited pair has
at least eleven facets. Thus \(F\) has exactly eleven, \(X\) has thirteen
and \(P\) has fifteen. In \(F\) we have
\(40=26+4g_2+2g_3\), \(g_2\ge3,\ g_3\ge1\), so \(g_2=3\).
This gives three disjoint pairs in \(F\), hence four in \(X\).
As proved above, these are exactly the pairs in \(P\) other than
\(XY\). This contradicts the [exclusion of a matching of size
five at fifteen facets](compact_angular_fifteen.md).

**A node with two neighbors.** Take a component with at least
three nodes. Every node in it lies on a path \(B,A,C\) of two
edges. For any such path use (1). If any one of \(x,y,z\) is
at least 78, then
\[
     4V\ge5\cdot66+3\cdot78+7\cdot66/5>648 .
\]
Consequently all nodes of this component have twelve sides and
the same degree \(m-13\ge2\), where \(m\) is the facet count of
\(P\). The ends of any such path meet, since three pairwise
disjoint facets would already give \(3\cdot66\) vertices.

If the ends have different neighborhoods, there is a facet
disjoint from \(B\) that meets \(C\), by equality of degrees.
Within \(C\) its intersection is a seven-face disjoint from
\(B\cap C\). Hence \(w\le z-32\), giving
\(4V\ge5x+3y+z+64\ge658\) by (1).

Otherwise the component is complete bipartite as before. We show
that any two members of a part cover at least 82 vertices.
Let \(s\) be the smaller vertex count. For \(s\ge68\) the
intersection estimate gives at least \(\lceil6s/5\rceil\ge82\).
For \(s=67\) the intersection has at most \(4s/5\) vertices,
and hence at most 52 since its dimension is odd.

For \(s=66\) the smaller eight-face has two disjoint pairs by the
[zero-pair estimate](compact_angular_facet_transfer.md#an-eight-face-with-twelve-facets)
and [one-pair estimate](compact_angular_prism_rigidity.md#one-disjoint-pair-among-twelve-facets-in-dimension-eight).
They use four different labels, since a side disjoint from two
others would be a product. The four ends have ten sides and
inherit one pair, so their second differences are at most two.
The other eight have eleven sides and inherit both pairs, so their
second differences are at most four. The facet sum gives
\(7\cdot4+3g_3\le4\cdot2+8\cdot4=40\), hence \(g_3\le4\).
The first four entries of the eight-face's \(h\)-vector are
bounded by \(1,4,8,12\). A facet has no larger entries, by
[orienting edges towards a slightly tilted supporting functional](compact_angular_pair_union_ten.md#missing-sets-containing-a-given-facet).
By symmetry its seven-dimensional facet has at most
\(2(1+4+8+12)=50\) vertices. The union has at least
\(2\cdot66-50=82\) vertices in this case too.

The two parts have disjoint unions, giving at least 164 vertices.
This proves the proposed refinement for all \(m\ge15\).

## Linear use

On ordinary counts in dimension nine impose \(f_0\ge164 f_9\)
after the fourteen-facet exclusion. On a developed **Coxeter**
nine-chamber use the same minimum in the
[tree comparison](compact_angular_sections8.md#a-vertex-count-for-the-same-trees).
This is not an assertion about arbitrary nine-faces in dimension ten.
The [first joint Gale model](compact_angular_gale_extension.md)
uses 144. Increasing that coefficient requires a new registration.

## Joint extension and checks

Use all the [common Gale measurements](compact_angular_gale_extension.md).
In dimension nine retain their registered model. In dimension ten
append the same component families to the rank model in the same
registration as the following rows. All 26 free feature coefficients,
the common center and the weight of each support are unchanged.

For every supporting dimension from eight to the dimension of the
chamber, apply the eight-face count above in each surplus class
\(b=5,6,7,\ge8\). If \(N,V,A\) count eight-faces, their vertices
and those containing a product, with the same weight, impose
\[
                        V+14A\ge78N .
\]
Indeed the [general eight-face bound](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions)
is 64 even in the product case. Add the
[thirteen-sided comparison](compact_angular_fifteen.md#consequences-for-the-lp-counts)
on the same supports. The two further rows for a fifteen-facet
nine-chamber use only the ordinary counts in dimension nine.

In dimension ten use the [separate count](compact_angular_pair_union_ten.md)
\(f_0\ge240 f_{10}\). In each dimension apply the whole-chamber
minimum separately in each possible surplus class, using the actual
sum of first differences in the pooled class. Thus the correction
still covers every facet count. No dimension-ten facet is assumed
to be a Coxeter chamber.

The [generator](compact_angular_pair_union.py) checks the identities
for pairs, the bound on faces outside a disjoint pair, and the
polynomial and entering-edge formulas for each facet of the stored
six- and eight-dimensional examples. The new eight-face classes
are empty in the latter. These tests cannot verify the exclusions
in dimensions nine and ten. Neither the proposed counts nor the
registration of their LP rows proves infeasibility.
