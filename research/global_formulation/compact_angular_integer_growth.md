# Integer growth before averaging

**Proposed LP comparisons, pending review.** These rows use the
[164 and 240 vertex hypotheses](compact_angular_pair_union.md#joint-extension-and-checks)
of the two registered Gale models. We do not need any further
improvement to those numbers. The new observation is that an integer
growth test on the face numbers of a **single** face can survive as
a linear comparison on their sums.

## A short example on the dimension-nine LP

Let \(g_0=1,g_1,\dots,g_4\) be the first differences of the
\(h\)-vector of a simple nine-chamber. Write \(9+b\) for its facet
count, so \(g_1=b-1\). The [vertex formula](compact_angular_links.md#the-same-count-in-each-face)
gives
\[
       V=10+8g_1+6(g_2+g_3)+2(g_4-g_3).
\]
Use the Macaulay bound \(g_{i+1}\le M_i(g_i)\). In the binomial
expansion of \(x\) in degree \(i\), replace each \(\binom ar\)
by \(\binom{a+1}{r+1}\) to get \(M_i(x)\). For reference, the values
of \(M_3(x)\) for \(x=0,\ldots,10\) are
\[
          0,\ 1,\ 2,\ 3,\ 5,\ 6,\ 7,\ 9,\ 10,\ 12,\ 15 .
\]
This use of Macaulay is on integers before any weighting or addition.
The ordinary Macaulay inequalities follow from the same
[graded quotient](compact_angular_pooled_growth.md#from-meeting-sets-to-first-differences)
used for packing.

* With fifteen facets, [the disjoint-pair bound](compact_angular_fifteen.md#consequences-for-the-lp-counts)
  gives \(g_2\ge10\). If \(g_2+g_3\le18\), then \(g_3\le8\)
  so \(g_4-g_3\le2\). Thus \(V\le50+6\cdot18+4=162\).
* With sixteen facets, if \(g_2+g_3\le15\) then \(g_3\le9\).
  Indeed \(g_3\ge10\) would require \(g_2\ge6\) since
  \(M_2(5)=7\). Thus \(V\le58+6\cdot15+6=154\).

Both contradict \(V\ge164\). In the notation of the
[surplus classes](compact_angular_surplus.md), this proves
\[
 G_{6,2}+G_{6,3}\ge19G_{6,0},\qquad
 G_{7,2}+G_{7,3}\ge16G_{7,0}.
\]
The [new count maximizer](../../results/compact_distance_20261223/n9/gale2lp/edgecount1/points.json)
has positive mass in both classes. The ratios of the two left sides
to their respective chamber counts are \(67/4\) and
\(10+4\cdot532937192095/393910098505\), both too small.
A direction with zero chamber count satisfying the
[fixed-class bounds](README.md#why-adding-a-zero-chamber-direction-no-longer-repairs-those-two-points)
has zeros in all these entries. It cannot repair either comparison.
The saved direction itself has \(G_3=0<G_4\) on the unbounded
class, contrary to the [packing row](compact_angular_graded_growth.md).
These observations concern the saved solutions of a restricted LP.
A different positive solution may exist.

## A single rule for every class, including unbounded surplus

Consider a \(d\)-face with \(d+b\) facets, \(t=\lfloor d/2\rfloor\),
and at least \(L\) vertices. Write \(w_i=d+1-2i\).
For \(2\le j<t\) use the linear count
\[
 T=\sum_{i=1}^j c_i g_i,\qquad
 c_i=w_i\ (i<j),\quad c_j=\sum_{i=j}^t w_i .
\]
For each possible \(x=g_j\), start at \(y_j=x\) and set
\(y_{i+1}=M_i(y_i)\). Since each \(M_i\) is increasing, the vertex
formula gives
\[
 T\ge L-d-1-\sum_{i>j} w_i(y_i-x).
\]
Independently start with \(\ell_j=x\) and go down in degree,
taking \(\ell_i=\min\{a\ge0:M_i(a)\ge\ell_{i+1}\}\). Apply the
fifteen-facet lower bound on \(g_2\) only to that whole-chamber
class. At \(i=1\) also use \(\ell_1\ge b-1\) for the lower end of
the class. In an exact class discard \(x\) when these lower bounds
are incompatible with \(g_1=b-1\). The second comparison is
\(T\ge\sum_{i=1}^j c_i\ell_i\).

Take the larger lower bound for each \(x\) and then the minimum over
\(x\). All \(x\) with \(c_j x\ge L-d-1\) are covered by the single
bound \(T\ge L-d-1\), so this requires only finitely many integer
tests. There is **no upper bound** on \(b\) in the pooled class.
In an exact class subtract the known term \(c_1(b-1)\). Divide by
the gcd of the remaining coefficients and round up. In the pooled
class retain the actual \(g_1\) term in that division. This is valid
pointwise and hence after summing with every [common nonnegative
support weight](compact_angular_weighted.md).

## Inputs and checks

* For an eight-face with eleven sides use [40 vertices](compact_angular_sections8.md#vertex-lower-bounds-in-dimensions-six-through-eight)
  on proper faces and 41 for the example chamber. For at least
  twelve sides use [64 vertices](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions).
* On a proper nine-face use [96 vertices with thirteen facets](compact_angular_nine_links.md)
  and [120 with more](compact_angular_facet_transfer.md#nine-faces-and-the-overlap-of-two-small-facets).
* On the whole chamber use [164 in dimension nine](compact_angular_pair_union.md)
  or [240 in dimension ten](compact_angular_pair_union_ten.md) at
  every surplus of at least six. No new comparison on smaller
  surpluses is needed for the argument.

The [generator](compact_angular_integer_growth.py) keeps the same
normalization, diagrams, contacts, rank conditions and all 26 free
feature prices. These are scalar inequalities with no new variables.
It checks small binomial expansions by independently generating
strictly increasing upper indices, reconstructs the eight-dimensional
example's \(g\)-vector from vertex incidences and compares only
ordinary counts on the saved LP projections. These comparisons are
separate from registering or optimizing an extended model.

## Additional rows from equality cases

The separate arguments [at 164](compact_angular_equal_nine.md) and
[at 240](compact_angular_equal_union.md) propose \(V\ge166\) and
\(V\ge244\), respectively. The generator includes these as additional
whole-chamber rows, both globally and after summing the vertex formula
within each class \(b\ge6\). These stronger hypotheses are unnecessary
for the integer comparisons above. As in the
[original transfer](compact_angular_pair_union.md#linear-use), the
new nine-dimensional coefficient may also be used on a developed
Coxeter chamber in the ten-dimensional tree comparison. It is never
applied to an arbitrary nine-face. These inputs await independent
review. None changes the constraints in an earlier frozen LP.

## Joint tests

The same extension also includes [packing](compact_angular_pooled_growth.md)
and the [projected perpendicular-edge prices](compact_angular_perpendicular_prices.md).
The full exchange table used to derive the latter is auxiliary.
Its individual channels are absent from the registered inputs.
Only rows in the existing rank, edge and support coordinates enter
the proposed LP.
