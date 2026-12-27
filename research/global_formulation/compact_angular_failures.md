# Counting failed exchanges by the sizes of their groups

This proposed refinement of the [long-corner count](compact_angular_long_sections.md)
uses the existing [ordinary face counts](compact_angular_links.md) and
[walk weights](compact_angular_weighted.md). The [row generator](compact_angular_failures.py)
adds no columns. The result is a necessary inequality for each face,
pending independent review. It does not give a dimension exclusion by itself.

## A missing set gives a family of failures

Fix a simple \(d\)-face \(X\) with \(d+b_0\) facets in a compact
hyperbolic Coxeter chamber of dimension \(n=9,10\). We also use the
argument in dimension eight, without the theorem on facets. Use the
original walls, including all those retaining \(X\). Group the
directions of \(X\) at a vertex \(p\) by the wall \(h_i\) arriving on
releasing \(i\). Write \(A=(a_1,\ldots,a_\ell)\) for the sizes in
decreasing order, keeping equal occurrences distinct. The
[simplex argument](compact_angular_groups.md#partition-the-directions)
gives \(a_i\le4\), and \(\ell\le b_0\) since each group has a distinct
arriving facet. Two directions give a triangle exactly when they belong
to the same group.

With \(I=I(p)\) the full wall set, select directions \(D\) from
distinct groups and predict the vertex with walls
\[
                  I_D=(I-D)\cup\{h_i:i\in D\}.
\]
Use inclusion-minimal failures as in the
[exchange argument](compact_angular_outer_polygon.md#counting-failed-exchanges).
Every proper subset of a failure succeeds. Failures of size two are
precisely corners of polygons with at least five sides, called long
corners. If there are no failures, the successful choices exhaust the
edges at every predicted vertex. By connectivity \(X\) is a product of
simplices with dimensions \(A\), in particular \(b_0=\ell\).
Restricting to a subface through \(p\) just removes directions, and
keeps all minimal failures avoiding those directions.

For a failure of size \(t\) every minimal empty subset \(F\) of \(I_D\)
contains all \(t\) arrivals, by success on proper subsets. The
[Lannér bound](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls)
gives \(|F|\le5\). We also have
\[
                           t\le b_0-1.                         \tag{1}
\]
Indeed at \(q_j=I_{D-\{j\}}\) release \(j\). Its arrival is not \(h_j\)
because the prediction failed. Nor is it an old \(i\in D-\{j\}\).
At \(q_j\) releasing \(h_i\) brings back \(i\), and these two releases
lie on a long polygon. To see the latter, start at
\(I_{D-\{i,j\}}\). Its two releases bring in \(h_i,h_j\) and its
predicted fourth vertex fails. Equal arrivals at \(q_j\) would instead
give a triangle. All other old walls except \(j\) and all other chosen
arrivals are present at \(q_j\). Thus the last arrival requires one
further facet of \(X\) beyond the original \(d\) and the \(t\) arrivals.
In particular three extra facets permit only size-two failures.

Suppose \(D\) has **minimum cardinality** among failures in the
face under consideration, and its group sizes are \(B=(b_1,\ldots,b_t)\).
In each group release any direction outside \(F\). The new choices
have the same arrivals and still contain the missing set in their
predicted wall set. Each choice is again a minimal failure, since no
smaller failure exists. The choices therefore contain a Cartesian
product of sizes \(u_i=b_i-s_i\), where
\[
           0\le s_i<b_i,\qquad \sum_i s_i\le5-t.              \tag{2}
\]
The strict upper bounds follow because the original releases lie outside
\(F\). In particular a long pair between groups of sizes three and
three forces at least two long pairs between those groups.

For the counting argument choose a positive integer \(K\). Select at
most one unit of each larger failure and at most \(K\) units of
**triples** containing a given pair of directions at a source vertex.
For \(t=3\) put the sizes in increasing order \(a\le b\le e\).
The choices
\[
             (i,j,i+j+h\bmod e),\qquad
             0\le i<a,\quad 0\le j<b,\quad
             0\le h<\min(K,e)
\]
respect the pair limit. Any two coordinates determine the third
uniquely for a fixed \(h\), if it exists. Write \(M_K(B)\) for the
minimum over (2) of \(ab\min(K,e)\) for triples and of \(\prod_i u_i\)
otherwise. A minimum failure on three groups of size three supplies
at least \(3,6,9\) triples for \(K=1,2,4\), respectively.

## A lower bound at the source

At \(p\) let \(c\) count the long corners. We bound the total weight
\(D(p)\) that can be selected from failures of size at least three.
Whenever several selections are available, use just one attaining
the largest guarantee. They are never added together.

For \(c=0\) use the following rules in the face being considered.

* If a failure is required, take the minimum of \(M_K(B)\) over
  all sublists of the groups of sizes \(3\le t\le5\) allowed by (1).
  An empty range is impossible. A failure is required if \(\ell<b_0\),
  if \(X\) is the chamber, or if \(X\) is a facet of a chamber in
  dimension nine or ten. The last two cases use the
  [product exclusions](compact_angular_outer_polygon.md#every-facet-contains-a-polygon-with-at-least-five-sides).
* Two groups of four are impossible here. Otherwise the face
  releasing just these two groups would be the forbidden
  [product of two four-simplices](compact_angular_surplus.md#the-incompatible-pairs).
  On any three groups of sizes \(4,a,b\), \(a\ge2,\ b\ge1\), some
  triple must fail. Otherwise their product has the forbidden
  [seven-face](compact_angular_small_facets.md#why-a-seven-face-cannot-be-a-prism-over-a-four-simplex-times-a-triangle)
  \(\Delta^4\times\Delta^2\times\Delta^1\). Use \(M_K(4,a,b)\)
  for any one such choice, even without a general nonproduct hypothesis.
* In the chamber in dimension nine or ten the selected weight can
  always reach two when \(c=0\). Every facet is a nonproduct, so the
  intersection of all minimal failures is empty. Take two distinct
  failures including one of size at least four if possible. If all
  are triples take two sharing at most one direction. If this fails,
  two triples can be named \(123,124\). Every other triple contains
  \(12\) or is \(134,234\). The empty intersection forces both latter
  triples. Half of each of these four respects even \(K=1\).

For \(c>0\) only pairs of groups \(i,j\) with
\(M_K(a_i,a_j)\le c\) can support long pairs. Each supports at most
\(a_i a_j\). Discard a value of \(c\) if these capacities cannot
reach it. For \(c\ge3\) select no larger failures.

For \(c=1\) retaining either endpoint of the long pair leaves a facet
with no long pair at \(p\). Use the larger of the two guarantees
from the rules for zero pairs, minimizing over possible group pairs.
For \(c=2\) two disjoint long pairs require both group pairs to have
\(M_K=1\). Indeed a nontrivial rectangle of replacements would
contain two pairs sharing a direction. Check that two such group
pairs fit with multiplicity in \(A\). If they can, allow zero payment.
Otherwise the two long pairs share a direction. Retain that direction
and apply the zero-pair rules, minimizing over possible groups for
the shared direction with room for two eligible neighbors.

In these facet restrictions delete one member of the retained
direction's group. Only use the general nonproduct guarantee if
the starting face was the chamber in dimension nine or ten. The
new failures are still failures in \(X\), so (1) for \(X\) still
applies. These rules give the lower estimate \(D_*(A,c)\) in the
generator.

## Two upper bounds at the receiver

Send \(1/t\) of each selected unit of size \(t\ge3\) to each
\(q_j\) above. Write \(L(q)\) for the total received. At \(q=q_j\)
put \(v=j\). The \(t-1\) reverse directions
\(B=\{h_i:i\in D-\{j\}\}\) each span a long polygon with \(v\),
as in (1). Any two members of \(B\) span a square by reversal
of two successful exchanges. In particular \(B\cup\{v\}\) uses
distinct groups at \(q\). For fixed \(v,B\) there is at most one
source and one failure. Reversing each direction singly gives its
old wall, so reversing the whole subset recovers \(p,D\).

Form the simple graph of long pairs on the \(d\) directions at \(q\).
For fixed \(v\), partition its neighbors \(u\) by the wall \(w_u\)
arriving on release of \(v\) after first releasing \(u\) at \(q\).
Every \(B\) above lies in one class, since \(w_u=h_j\) for all
\(u\in B\). Each class has size at most four. Indeed
\((I(q)-\{v\})\cup\{w_u\}\) is a failed vertex, since the polygon
on \(u,v\) is long and therefore \(w_u\) differs from the arrival
on releasing \(v\) directly. Every minimal empty subset of this
set must contain \(w_u\) and also every neighbor in its class.
Deleting any such neighbor gives a subset of the successful
two-step vertex. Apply the bound of five once to the whole class.

First divide each \(1/t\) payment equally among the \(t-1\)
graph edges from \(v\) to \(B\). At a graph edge \(uv\) there are
at most three possible extras on the side centered at \(v\), by
the class bound. Each extra is adjacent to \(v\) and nonadjacent
to \(u\). Extras for the other side have the reverse pattern.
All extras are outside the two endpoint groups and account for
distinct graph edges other than \(uv\). For group sizes \(a_i,a_j\)
the two numbers \(s,s'\) of extras therefore satisfy
\[
       s,s'\le3,\qquad s+s'\le\min(c-1,d-a_i-a_j).
\]
From one side allow \(s/6\) for triples, \(\binom{s}{2}/12\)
for fours and \(\binom{s}{3}/20\) for fives. Only use allowed
sizes \(t\le\min(5,\ell,b_0-1)\). When just two groups remain
outside the endpoints there are at most \(\lfloor s^2/4\rfloor\)
pairs of extras in distinct groups. Use that bound for fours.
Maximize the sum from the two sides and take the \(c\) largest
such prices with the group capacities used at the source.

For a second bound charge each \(1/t\) directly at \(v\).
For degree \(k=4a+e,\ 0\le e<4\), the classes of neighbors give
at most
\[
                  B_j(k)=a\binom4j+\binom ej
\]
subsets of size \(j\ge2\) within a class. Transferring one
member from a smaller class to a larger one of size below four
cannot decrease the sum of the binomial coefficients. Thus
at a node of degree \(k\) allow \(T(k)=B_2(k)/3\) for triples
and \(H(k)=B_3(k)/4+B_4(k)/5\) for the allowed larger sizes,
again omitting forbidden sizes.

Alternatively assign the triple payment equally to its two
reverse directions. At a node \(u\) of degree \(k\), there
are at most \(3k\) choices of the center and the second reverse
direction, by the class bound. Also the second reverse direction
lies outside the group of \(u\), in the same connected graph
component, and is a nonneighbor. Hence there are at most
\(r-k\) possible second directions, where \(r=\min(d-\min A,c)\).
Indeed the graph component has at most \(c+1\) nodes. A fixed
reverse pair determines the source vertex and the pair of old
directions by reversing both exchanges, even as the center
varies. The selected weight on that pair is at most \(K\).
This gives the alternative bound
\[
                  T'(k)=\min(3k,K(r-k))/6.
\]
Use a fraction \(x\) of this charge and \(1-x\) of the first.
The degree sum is \(2c\), so the upper bound becomes
\[
           2c\max_{1\le k\le r}
             \frac{(1-x)T(k)+xT'(k)+H(k)}{k}.
\]
Use \(20x=0,5,10,15,18,19,20\) and the first, edge-based
bound, taking the least. Denote it by \(L^*(A,c)\). It is zero
if \(c\le1\) or no larger sizes are allowed.

## Rows and control

For each surplus bin \(b=\min(d,b_0)\ge3\), fix \(K=1,2,4\)
and a positive price \(\tau=1,11/10,13/10,3/2,2\) in turn.
When \(b=d\) ignore the upper bound from (1) and only infer
\(\ell<b_0\) from \(\ell<b\). Put
\[
       \pi_A=\min_c\left(c+\frac{D_*(A,c)-L^*(A,c)}{\tau}\right).
\]
The range includes every possible \(c\), up to the number of
pairs between different groups. An impossible partition may
receive any value, for which we use zero if the range is empty.
Every sent unit is received exactly once in total. Therefore
\[
   4Q(X)\le
       \sum_A\left(\binom d2-\sum_{a\in A}\binom a2-\pi_A\right)
       V_A(X),
\]
where \(Q\) counts quadrilaterals once and \(V_A\) counts
vertices of pattern \(A\). Here the first two terms count
nontriangular corners, and subtracting \(4Q\) leaves exactly
the long ones. We discard duplicate price vectors and those
dominated coordinatewise by another. Nonpositive price vectors
add nothing to nonnegativity of long corners.

Sum in each dimension and surplus bin for the ordinary rows.
For a supporting \(m\)-face, sum over its \(d\)-subfaces first,
multiply by the same nonnegative walk weight of the supporting
face throughout, then sum over all supports. These are precisely
the existing face-group and quadrilateral columns, with the walk
prefix for \(m<n\). Thus no transport between unequal weights
is used. All labels, distances and feature coefficients retain
the scope and freedom of the parent.

The eight-dimensional control reconstructs the face poset and
all minimal failures. It checks replacements, (1), source prices
and the generated rows on each support before weighting. Its
eleven walls leave only three extra facets in the chamber and
at most that many in each face. Hence it cannot test a geometric
transfer from larger failures. Separate rational checks cover the
example of three equal groups, the degree bounds for class sizes
and comparison with the earlier chamber estimate \(13C\ge20V\).
