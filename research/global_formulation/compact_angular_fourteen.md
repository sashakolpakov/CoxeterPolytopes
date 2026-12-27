# Fourteen facets in dimension nine

**Proposed exclusion, pending independent source review.** A compact
hyperbolic Coxeter nine-chamber would need at least **fifteen facets**
and hence at least **144 vertices**. The argument below addresses the
entire fourteen-facet class without enumerating nine-dimensional
Coxeter diagrams. It leaves the unbounded range of larger facet
counts open.

## From the chamber to one seven-face

Suppose the chamber has fourteen facets. By the
[whole-chamber pair results](compact_angular_disjoint_child.md#the-whole-chamber-and-the-two-published-inputs)
it has at least two disjoint pairs. By the
[facet counts](compact_angular_facet_transfer.md#nine-faces-and-the-overlap-of-two-small-facets)
there are at most three, forming a matching. Indeed every facet
has at least twelve sides, leaving room for at most one disjoint
partner. Every paired facet has exactly twelve sides and accommodates
the other disjoint pairs, of which it can have at most two.
Use [Burcroff, Lemma 10.10](https://arxiv.org/pdf/2201.03437#page=42)
for the absence of minimal missing triples and of meeting labels
above five. These inputs concern the whole chamber.

1. The [endpoint argument](compact_angular_fourteen_endpoints.md)
   shows that every bond at a paired endpoint is simple, apart
   from the disjoint pair itself. A larger meeting label would
   give a seven-dimensional Coxeter section with eleven sides.
   Its forced \(H_4\) leaves too few possible projections for
   its neighbours.
2. In the presence of an \(H_4\) or \(F_4\), the perpendicular
   [five-dimensional section](compact_angular_fourteen_sections.md)
   keeps the original angles. Its side count and the possible
   positions of its two pairs force a seven-sided prism.
3. In that [prism](compact_angular_fourteen_seven.md) each of
   the three lost neighbours forces a further disjoint pair,
   exceeding the allowance of three. Hence there is no \(H_4\)
   or \(F_4\). In particular no five-wall minimal empty set remains.
4. Choose a bond between two different disjoint pairs. Its
   [seven-dimensional face](compact_angular_fourteen_intersections.md)
   has ten sides. In its Gale diagram \(10k\le4(2k+1)\), leaving
   just \(4,4,2\), \(4,3,3\), or five runs of two. Each contradicts
   the Gram conditions on the original walls. The seven-face here
   need not itself be Coxeter.

This excludes fourteen facets. The [previous pair argument](compact_angular_disjoint_child.md#the-whole-chamber-and-the-two-published-inputs)
already excludes fewer. The [earlier count for fifteen or more](compact_angular_min_vertices.md#the-whole-nine-chamber)
therefore gives at least 144 vertices.

## A separate constraint for proper nine-faces

The next argument is useful in dimension ten. It also provides an
alternative way to exclude three pairs in a whole nine-chamber.
It uses no assumption on the angles in a proper nine-face.

## Three disjoint pairs force a missing set or intersecting prisms

Let \(X\) be a nine-face with fourteen facets in a compact hyperbolic
Coxeter chamber of dimension nine or ten. We identify its facets with
their additional ambient walls. Two ingredients from the
[facet counts](compact_angular_facet_transfer.md#nine-faces-and-the-overlap-of-two-small-facets)
will be used.

* The disjoint pairs in \(X\) form a matching. Every endpoint has
  twelve sides. Such an eight-face has at most two disjoint pairs.
* A seven-face with ten facets and at least one disjoint pair has
  exactly one such pair and 32 vertices. Indeed the
  [lower bound](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions)
  is 32. Its first differences satisfy \(g_1=2,\ g_2\le2\), hence
  \(g_3\le2\) by Macaulay. The upper bound is
  \(8+6g_1+4g_2+2g_3\le32\), with equality forcing \(g_2=2\).

Every pair other than a chosen one survives inside each endpoint of
that pair. Thus there are at most three pairs. Suppose there are
three, and let \(U\) denote the eight remaining labels. In an endpoint
the two other pairs exhaust its allowance of disjoint pairs. There
is consequently no missing triple of facets of \(X\) containing a
paired label. Such a triple would create an additional disjoint pair
inside that facet.

Choose one endpoint from each pair, giving a triple \(s\).
Any two of these endpoints meet in a seven-face \(Y\) with ten
facets. Indeed the two mates drop out and no other facet is lost,
by the absence of the indicated missing triples. The last pair is
the unique disjoint pair of \(Y\). Its two ends each have precisely
the eight side labels \(U\). Hence the six-face \(Z\) on the triple
\(s\) has eight facets. A simple six-polytope with eight facets is
a product of two simplices. The [missing-set bound](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls)
limits each block of side labels to at most five. The only block
sizes are \(5,3\) or \(4,4\), giving 15 or 16 vertices.

Suppose \(Z\) has blocks \(L,T\) of sizes five and three respectively.
The five walls of \(L\) already form an ambient minimal empty set,
since any minimal empty extension would have at most five members.
Now delete **any one** label of \(s\), and consider the resulting
seven-face \(Y\). At most \(15+16<32\) of its vertices belong to
\(Z\) or to the opposite end of \(Y\). A remaining vertex must use
seven labels of \(U\). It cannot use every member of \(L\), so it
uses all of \(T\). This witnesses the meeting of \(T\) with the two
chosen labels of \(s\). Conversely \(s\) meets each proper subset of
\(T\) on \(Z\). Thus \(s\cup T\) is minimally empty in \(X\) and has
six members. Any ambient minimal empty set using those labels and the
retainers of \(X\) must contain all six. This is impossible.

Therefore every \(Z\) has 16 vertices. The two ends of each \(Y\)
cover its 32 vertices, making \(Y\) a prism over
\(\Delta^3\times\Delta^3\) by
[matching its leaving edges](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions).
Two different choices of a pair in \(s\) now give distinct prisms
meeting in \(Z\), contrary to [prism rigidity](compact_angular_prism_rigidity.md).
This proves the bound of two disjoint pairs even for a proper nine-face.

For a **whole** nine-chamber there is a shorter last step independent
of prism rigidity. Every edge at a vertex of a triple intersection
keeps at least two of its three paired labels. Its other endpoint is
then in a seven-face \(Y\) as above, so it too belongs to a triple
intersection. Connectedness gives exactly \(8\cdot16=128\) vertices,
contrary to the [earlier bound](compact_angular_min_vertices.md#the-whole-nine-chamber).
Equivalently the paired ends of each prism have identical partitions
of \(U\), so changing one choice at a time gives the same partition at
all eight triples. This would be the product of three intervals and
two tetrahedra, excluded for a [whole chamber](compact_angular_surplus.md#the-incompatible-pairs).

## LP lift

The [rows](compact_angular_fourteen.py) use the ordinary counts and
their common walk weights. In dimension nine impose
\[
      G_{9,5,0}=0,\qquad f_8\ge15 f_9,\qquad f_0\ge144 f_9 ,
\]
where \(G_{d,b,0}\) counts \(d\)-faces with \(d+b\) facets,
and the \(f_i\) use the same ordinary unit. This removes a single
class while leaving the entire pooled tail in place. In dimension
ten impose \(G_{9,5,2}\ge8G_{9,5,0}\) on the ordinary counts and
on every walk slice. This follows from the separate pair bound and
\(g_2=\binom52-p\), where \(p\) is the number of disjoint pairs.
Also replace 132 by 144 in the [developed chamber comparison](compact_angular_facet_transfer.md#lift-and-control)
since it uses bona fide compact Coxeter nine-chambers. The
fourteen-facet exclusion is never applied to an arbitrary facet of
a ten-chamber. The parent rows and all 26 free feature prices remain.
The eight-dimensional regression tests the lower-rank input and
finite algebra. It cannot exhibit a nine-face. No full LP conclusion
follows from these rows alone.

The exact [earlier count point](../../results/compact_distance_20261223/n9/tube1lp/edgecount1/points.json)
has chamber count and fourteen-facet count both equal to \(1/132\).
It violates the new facet and vertex inequalities by \(1/132\)
and \(1/11\), respectively. More importantly, the saved ray has
both chamber counts zero. Every mixture of the two with a positive
weight on the count point still violates the new equation. This
rules out that particular family even where the two inequalities
alone would permit mixing. The earlier point was feasible only
for the selected ordinary-count comparisons.
