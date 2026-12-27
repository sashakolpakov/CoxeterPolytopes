# Faces with two or three extra facets

These proposed constraints for the [ordinary](compact_angular_links.md)
and [weighted](compact_angular_weighted.md) face counts await independent
source review. They do not exclude dimensions nine or ten.

Use the full [parent lift](compact_angular_subsets.md) at a fixed
dimension \(n=9\) or 10. Every compact chamber, with arbitrary labels
and lengths, gives all the same observations. We add only rows on
existing counts. For each supporting \(m\)-face use its common
nonnegative walk weight on **all** its subfaces. At \(m=n\) this
is the ordinary count scaled by the squared centre norm. The
arguments below are pointwise before summation. They also apply
to the eight-dimensional regression example.

Let \(F\) be a \(d\)-face of a compact hyperbolic Coxeter chamber,
with \(d+b\) facets. We prove the following restrictions.

* No face is a product of simplices with two factors of dimension four.
* If the **whole chamber** is a product of simplices, at most one
  factor has dimension at least three.
* A chamber in dimension nine or ten, and every facet of a
  ten-dimensional chamber, has at least four more facets than
  its dimension.

Products here and below are combinatorial. Only the original chamber
walls are used for Coxeter diagram arguments.

## From a missing set to the original walls

Write \(R\) for the walls retaining \(F\). By simplicity each facet
of \(F\) is specified by one further wall. If \(A\) is a minimal
set of facets with empty intersection in \(F\), every minimal empty
subset of \(R\cup A\) contains all of \(A\). It is an ambient
Lannér diagram and has at most five nodes by the classical Lannér
bound used in the [simplex argument](compact_angular_groups.md#partition-the-directions).
Indeed a positive definite Gram gives a meeting by projecting an
interior point off the normals, adding a nonnegative combination
of them. A positive semidefinite singular Gram gives a feasible
ideal ray by the [null-vector argument](compact_angular_affine.md).
Thus a minimal empty set is indefinite with every proper subset
spherical. Conversely every collection of walls meeting in the
chamber has positive definite Gram by simplicity.

In particular \(|A|\le5\), and if \(|A|=5\) then \(A\) itself
is an ambient Lannér diagram. In a product of simplices the minimal
empty sets are exactly the sets of side facets of single factors.
Hence every factor has dimension at most four. A three-dimensional
factor gives four walls, which need not be an ambient Lannér diagram
when \(R\ne\varnothing\).

## Two small Gram calculations

Use unit outward normals. For a Lannér diagram \(A\) and node \(x\)
write
\[
 d_A(x)=\max_{x\in T\subsetneq A}(G_T^{-1})_{xx},\qquad
 s_A(x)=1-u^\top G_{A-x}^{-1}u,\quad u=-G_{A-x,x}.
\]
All inverses here are of spherical diagrams. If a node \(y\) outside
\(A\) meets every proper subset of \(A\) and has a bond of cosine
\(\mu\) to \(x\), the Schur complement gives \(\mu^2d_A(x)<1\).
For disjoint \(A,B\) such that every union of proper subsets meets,
a bond between \(x\in A,y\in B\) satisfies
\[
                         \mu^2 d_A(x)d_B(y)<1 .                \tag{1}
\]
Indeed, on such a union remove all other cross bonds. Positive
definiteness persists by testing the original quadratic form on
absolute values. Now eliminate the two spherical blocks in turn.
Every bond here has \(1/2\le\mu<1\).

A connected diagram of order four or five that is minimally
indefinite is a tree or a chordless cycle on all its nodes, since
any cycle is nonspherical. A tree with labels only three and four
is spherical or contains an affine subtree by the
[path and fork test](compact_angular_omitted.md#two-elementary-diagram-facts).
Thus with these labels only, the diagram must be a cycle with at
least one four. For path calculations below the successive leading
determinants satisfy \(D_0=D_1=1,\ D_j=D_{j-1}-c_{j-1}^2D_{j-2}\)
for bond cosines \(c_i\). An inverse diagonal is the product of the
two determinants on deleting its node, divided by the full determinant.

**Five nodes.** Every \(d_A(x)\ge8/5\), by taking a connected
four-node subset through \(x\) and using the finite diagrams.
There is at most one node with \(d_A(x)<4\). The only possibilities
for such a node are

| Diagram | Node | \(s_A(x)\) |
|---|---|---|
| Path \(5,3,3,3\) | End opposite the five | \(-(1+\sqrt5)/2\) |
| Five-cycle with one four and all other bonds simple | Node opposite the four | \(-1-\sqrt2\) |

Indeed if a bond has label at least five, any connected four-node
subset containing it is \(H_4\), whose least inverse diagonal is
\(6+2\sqrt5>4\). Such a subset contains \(x\) whenever \(x\) is
within distance two of either end of the bond. Otherwise the diagram
is a path \(5,3,3,m\) ending at \(x\). For \(m\ge4\) the terminal
four-node path gives diagonal at least four. On the five-cycle with
labels three and four, a node on a four has diagonal at least four
in the triple centered there. A node one step from the four is
internal in a four-node path starting with that four, giving diagonal
at least four. Thus the node must be opposite every four, forcing
just one. To obtain the table, deleting the tip of \(5,3,3,3\)
leaves the indicated terminal diagonal of \(H_4\). Deleting the
opposite node in the cycle leaves \(F_4\) with end diagonals four
and end-to-end inverse entry \(2\sqrt2\). In both cases the
deleted node has only simple bonds.

**Four nodes.** Every \(d_B(y)\ge2\). The only possibility below
\(5/2\) is a four-cycle with one four, at one of the two adjacent
nodes off that bond. If there is a bond of label at least five, a
connected triple containing it is \(H_3\), with least inverse
diagonal \((5+\sqrt5)/2\). A node outside all such triples must
be the far tip of a path \(5,3,m\). The choice \(m=3\) is spherical,
and \(m\ge4\) gives terminal diagonal at least three on the last
triple. On a four-cycle with labels three and four, the triple
centered at \(y\) gives diagonal at least two, and at least four
on a double bond. At either eligible node deleting \(y\) leaves
\(B_3\) with end diagonals three and two and end-to-end entry
\(\sqrt2\), so \(s_B(y)=1-(5+2\sqrt2)/4\).

## The incompatible pairs

First let \(A,B\) be disjoint five-node Lannér diagrams such that
each node of either meets every proper subset of the other.
Every endpoint of a cross bond must have \(d<4\). Thus there
is at most one such bond. With no bond the two indefinite diagrams
already give two negative directions. With one bond eliminate all
nodes except its endpoints. The residual two-by-two Gram has both
diagonals below \(-1\) by the table and off-diagonal \(-\mu\).
It is negative definite, again impossible in Lorentz signature.
This proves the first claim for any product face.

For a product equal to the whole chamber the four-node sets of
three-dimensional factors are ambient Lannér diagrams too.
Two such sets cannot have a cross bond by (1) and \(d\ge2\).
For a five-node and a four-node set, (1) forces \(\mu=1/2\),
\(d_A(x)<2\) and \(d_B(y)<5/2\). Only the far tip of
\(5,3,3,3\) is possible on the first side, since the opposite
node in the five-cycle already has diagonal two in a centered
simple triple. This tip cannot bond to both eligible nodes on the
four-cycle, as the resulting triangle would have to be spherical.
For a single bond the two residual diagonals are negative and
their product is
\[
                \frac{1+\sqrt5}{2}\frac{1+2\sqrt2}{4}>1/4.
\]
Again there are two negative directions. This proves the second claim.

## Three extra facets

For \(b=3\) take the ordinary simplicial polar of \(F\) in a bounded
affine model. Its \(d+3\) vertices \(v_i\) give a matrix with rows
\((v_i,1)\). Choose a basis for the kernel of its transpose as the
columns of a two-column matrix with rows \(g_i\). A proper subset
of vertices spans a face exactly when the complementary rows
admit a linear relation with all coefficients strictly positive.
Indeed this says a vector vanishing on the subset and positive
elsewhere is the evaluation of an affine functional. No \(g_i\)
vanishes and no pair has opposite directions, since otherwise
a proper face would have more than \(d\) vertices.

Sort the directions of \(g_i\) and of \(-g_i\) on a circle,
calling the former positive and the latter negative. Group
consecutive directions of the same sign into maximal runs.
The half-turn shifts the cyclic order of runs by half their
number and exchanges signs. Thus the number of positive runs
is odd, say \(2k+1\). Each open semicircle meets at most \(k+1\)
consecutive positive runs, and every such block fits in an open
semicircle by starting just before its first run. In particular
\(k\ge1\), since the full set of rows sums to zero. By separation
and absence of opposite directions, a nonempty collection has
no strictly positive relation precisely when it fits in an open
semicircle. Thus the minimal missing sets of the polar, or minimal
empty facet sets of \(F\), are exactly the blocks of \(k\)
consecutive positive runs.

Let \(w_i\) count the rows in a positive run. Every block of \(k\)
runs has total weight at most five. Adding gives
\[
                  k(d+3)\le5(2k+1),\qquad k(d-7)\le5 .
\]
For \(d=10\) only \(k=1\) remains. For \(d=9\) also \(k=2\)
is possible numerically. Then five adjacent sums \(w_i+w_{i+1}\)
total 24, so four equal five and one equals four. The run sizes
are \(2,3,2,3,2\) up to rotation. Call the runs \(A,B,C,D,E\)
in this order. The disjoint missing sets \(A\cup B,C\cup D\)
give ambient five-node Lannér diagrams. Every proper subset of
one together with a single node of the other meets in \(F\).
Indeed the only other possible missing set in their union is
\(B\cup C\), requiring at least two nodes from each side. This
contradicts the five-node comparison above.

With \(k=1\) the three disjoint runs are the only minimal missing
sets. They specify a product of three simplices, of dimensions
\(w_i-1\) between one and four. In dimension nine the partitions
are \(441,432,333\), and in dimension ten \(442,433\), writing
one digit per dimension. The two four-dimensional factors exclude
\(441,442\) for every face. For the whole chamber the second
claim excludes the rest. In particular a chamber in dimension
nine or ten must have **at least \(n+4\) facets**, since the
[one- and two-extra-facet cases](compact_angular_links.md#corners-and-groups)
already require \(n\le8\).

## The extra wall at a nine-dimensional facet

In dimension ten let \(R\) be the one wall retaining the facet.
Suppose a tetrahedron factor with four sides \(B\) has spherical
ambient diagram. Then \(U=B\cup\{R\}\) is a five-node Lannér diagram.
For a side \(c\) of any other factor, each diagram
\((U-b)\cup\{c\}\), \(b\in B\), is spherical by the product structure.

**Claim.** If \(c\) has a bond to \(R\), then for every \(y\in U\)
there is a \(b\in B\) different from \(y\) for which the inverse
diagonal at \(y\) on \((U-b)\cup\{c\}\) is at least \(8/3\).
We can use any subdiagram for a lower bound. This follows from
the block inverse formula. We can also lower bond labels or
erase bonds by the nonnegative series for the inverse Gram.

If \(U\) has a bond of label at least five, every connected
four-node subdiagram containing it is \(H_4\). None can contain
\(R\), as the bond to \(c\) would extend it to a connected spherical
diagram of rank five. The spherical list contains no such diagram
with a five. Thus \(R\) has distance at least three from the
nearer end of that bond. This forces a path on all five nodes,
numbered \(1,2,3,4,5=R\) starting with the five. Nodes 1 through 3
are covered by the \(H_3\) bound above, taking \(b=4\).
For the last two nodes take \(b=1\). The path \(2,3,4,5,c\)
with all bonds reduced to simple ones gives inverse diagonals
3 and \(8/3\) at nodes 4 and 5 respectively.

Otherwise \(U\) is a five-cycle. There can be only one four,
since two would give the affine path \(4,4\) or \(4,3,4\).
Deleting the opposite node gives \(F_4\), which cannot be extended
to a connected spherical diagram of rank five. Hence that opposite
node is \(R\). At \(R\) the three incident bonds including the
one to \(c\) give diagonal at least four by the simple fork.
At an endpoint of the four the centered triple suffices.
At either remaining node take the path of four nodes starting
with the double bond and ending at \(R\) through the given node.
Its third node has inverse diagonal four. In each calculation
we may keep \(R\) and omit at least one member of \(B\).
This proves the claim.

**Product \(432\).** Write \(A,B,C\) for the side sets of the
three factors, in descending dimension. The five walls of \(A\)
are ambient Lannér. If \(B\) itself is Lannér the earlier
five- and four-node comparison applies. Otherwise \(U=B\cup\{R\}\)
is as above. There must be a bond from \(A\) to \(U\), since
orthogonal timelike spans are impossible. All contacts from \(A\)
to \(U\cup C\) use a single node \(x\) of \(A\), by \(d_A(x)<4\).
Fix a neighbor \(y\) of \(x\) in \(U\).

There is no bond from \(x\) to any \(c\in C\). Indeed take a
connected triple through \(y\) in \(U\), adjoin \(R\) if needed
and choose \(b\in B\) outside this set. The triple gives inverse
diagonal at least \(3/2\) at \(y\), the minimum for \(A_3\).
The proper subset of \(A\) attaining \(d_A(x)\) meets \(U-b\)
and \(c\) simultaneously. A second contact at \(c\) would require
\[
       1 > d_A(x)\,\frac{3/2+1}{4}\ \ge\ 1
\]
by deleting the other cross bonds and clearing the two spherical
blocks. Thus \(C\) is orthogonal to \(A\). It cannot itself be
Lannér, so some \(c\in C\) is joined to \(R\), since \(R\cup C\)
is nonspherical. Apply the claim at \(y\) with that \(c\).
The original bond \(xy\) alone now costs at least
\((8/5)(8/3)/4>1\), a contradiction.

**Product \(333\).** At most one four-wall factor is ambient
Lannér, by (1). If there is one, take \(U\) from a second factor
and a neighbor \(c\) of \(R\) in the third. The claim forbids
every contact of the first factor with \(U\), since
\(2(8/3)/4>1\). Again this makes two timelike spans orthogonal.
If all three factors have spherical ambient diagrams, \(R\)
has a neighbor in each. Four neighbors chosen across all three
factors would give a nonspherical star inside a meeting set.
Hence there is exactly one in each. By connectedness of each
five-node Lannér diagram we can extend the three bonds from
\(R\) by one step in their respective factors. The three arms
of length two, even with only simple bonds, give central pivot
\(1-3(4/3)/4=0\). All these walls should meet, a contradiction.

## A bound for larger numbers of facets

Draw a graph on the \(d+b\) facets of a face \(F\) by joining
**disjoint** facets. Let \(M(d,b)\) be an upper bound for the
number of edges. In the boundary of the polar the number of edges
is the complementary count. Expanding the first three terms of
its \(h\)-vector gives
\[
                       g_2(F)\ge {b\choose 2}-M(d,b).
\]
Suppose a facet \(A\) has maximum degree \(q>0\). Its own surplus
is \(b-q\), since each of its facets comes from a different facet
meeting it. Every edge outside the closed neighborhood of \(A\)
survives as a missing pair in \(A\). All other edges are incident
to the \(q\) neighbors, so there are at most \(q^2\) of them.
If \(\beta_j\) is a lower bound on the surplus in dimension \(j\),
we may therefore take
\[
 M(d,b)=\max_{0\le q\le b-\beta_{d-1}}
 \min\big\{\lfloor(d+b)q/2\rfloor,\ q^2+M(d-1,b-q)\big\}.
\]
For \(q=0\) take zero without invoking the lower-dimensional bound.
This argument works inside a proper face as it uses the usual
incidences of simple polytopes.

For the two dimensions in question, take \(\beta_j=1\) through
dimension four, 2 from five through seven, 3 in eight, and 4 in
nine and ten. These follow from the preceding exclusions and
the limit of four on each simplex factor. Start in dimension two
with the exact polygon count \((b+2)(b-1)/2\). Whenever \(b=2\)
and \(d\ge 4\), the product description gives at most one missing
pair, and none for \(d\ge6\) since both factors then have
dimension at least two. Use these bounds to sharpen the recurrence.
For example \(M(8,3)\le1\) and \(M(9,4)\le2\), while
\(M(10,4)=0\) as every facet has surplus at least four.
Consequently the following lower bounds hold.

| Dimension | \(b=4\) | \(b=5\) | \(b=6\) |
|---|---:|---:|---:|
| 9 | 4 | 5 | 5 |
| 10 | 6 | 7 | 9 |

## Two groups of four at a vertex

If a vertex has two groups of four edge directions, let \(A,B\)
be their two sets of five simplex sides, each including its arriving
wall. They are disjoint ambient Lannér diagrams. Retain the other
walls of the vertex, and join \(i\in A\) to \(j\in B\) if all the
retaining walls and the walls of \((A-i)\cup(B-j)\) meet.
The two arriving walls give a row and a column of degree five.
If every row and column has degree at least two, every node of
either set meets every proper subset of the other. Indeed for any
deletion from one side, choose a neighbor different from the node
to be kept on the other. This contradicts the five-node comparison.

A degree-one row or column therefore forces at least four absent
entries in the remaining four-by-four array. Each absent entry is
a pair of directions whose polygon has at least five sides, by the
[omitted pair test](compact_angular_gale.md#reading-off-the-groups-and-quadrilaterals).
The same proof works for the restricted groups at a face vertex,
since a group of four there is already a full group upstairs.
In a class with fixed \(d,b\), write \(Y_P\) for its vertex counts
by partition, \(T,Q\) for triangle and quadrilateral counts and
\(a(P)\) for the number of fours in \(P\). Different pairs of
groups use disjoint pairs of directions. Hence
\[
       {d\choose2}\sum_P Y_P-3T-4Q
          \ \ge\ 4\sum_P {a(P)\choose2} Y_P .
\]
This also holds in the pooled surplus class and with any common
nonnegative weight on a face.

## Counting across a cutoff

Each time we pass to a facet, the surplus can only decrease.
Fix an \(m\)-dimensional supporting face and \(4\le d\le m\).
Put \(k=d-1\), and choose \(\max(2,\beta_k)\le B<k\).
Start with \(m-d+1\) copies of every \(k\)-face of surplus at
most \(B\). Remove one copy for each incident \(d\)-face of
surplus at most \(B\). The result counts precisely the incidences
where the surplus crosses the cutoff. Indeed each \(k\)-face has
exactly \(m-k\) parents and none of the removed copies is missing.

The following counts of the remaining copies are linear and nonnegative.

* For each vertex partition, count vertices of that type. To compute
  the removed term, delete each direction in turn from each parent
  partition and sort the remaining nonzero parts. A part of size
  \(a\) gives \(a\) choices of a direction.
* Count quadrilaterals. In a parent each belongs to \(d-2\) facets.
  The inequality for long polygons above holds on the remaining
  copies as well.
* Count each \(g_i\) through \(\lfloor k/2\rfloor\), including
  \(g_0=1\). The sum on the facets of one parent \(F\) is
  \[
     \sum_{A\text{ facet of }F} g_i(A)
        =(d-i+1)g_i(F)+(i+1)g_{i+1}(F).
  \]
  Indeed each \(j\)-face occurs \(d-j\) times. With
  \(f(x)=\sum f_j x^j=h(1+x)\), the summed face polynomial is
  \(df(x)-xf'(x)\). Translate and take consecutive differences,
  using \(h_{-1}=0\) and the central equality in odd dimension.
  At \(i=0\) the right hand side is \(d+b\), as required.
  On the remaining copies \(g_1\) lies between
  \((\beta_k-1)g_0\) and \((B-1)g_0\).

For a parent of surplus \(B+1\), a facet of positive disjointness
degree contributes to the remaining copies. Its degree is at most
\(B+1-\beta_k\). Consequently this number times the remaining
mass is at least
\[
     2\left({B+1\choose2}g_0-g_2\right)_{d,B+1},
\]
by counting both ends of every missing pair in this parent class.
All terms use exact surplus classes, including the simplex and
two-factor products. No cutoff splits the pooled class.

One more fixed-surplus row follows directly from the \(g\)-theorem
used for the [parent counts](compact_angular_links.md). Choose a
divisor-closed collection of monomials in \(b-1\) variables with
degree counts \(g_j\). Give multiplication of a degree-\(j\)
monomial by variable \(i\) weight one plus its exponent at \(i\).
The outgoing weight is at most \(b-1+j\) per monomial. All divisors
of every child occur, so its incoming weight is \(j+1\). This proves
\((j+1)g_{j+1}\le(b-1+j)g_j\) up to the middle degree. We use
this for \(j\ge2\) and \(3\le b<d\).

## Rows for the face counts

Use the variables of [the face budget](compact_angular_links.py)
and the identical rows in each [walk slice](compact_angular_weighted.py).
Apply a row to a slice only when that face dimension is present.
Write \(g_j\) for the class totals in `link_g_d_3_j`, \(Y_A\)
for `face_groups_d_3_A`, and \(Q\) for `link_quads_d_3`. In the
code \(g_1=2g_0\) is implicit. All masses use the same weight
as the corresponding face counts.

* In dimension eight set `link_product_8_44` to zero, also
  with each applicable `walks_m_` prefix. This concerns \(b=2\).
  It makes no exclusion of the \(b=3\) class in dimension eight.
* For \(d=n=9,10\) set the whole \(b=3\) class to zero, including
  every \(g_j,Y_A,Q\). The unprefixed counts of the whole chamber
  already represent the empty walk support.
* For \(d=9<n=10\) the entire \(b=3\) class also vanishes, both
  in the ordinary count and in the slice with prefix `walks_9_`.
  This uses the extra wall argument, since a tetrahedron factor
  in a proper face can have spherical ambient diagram.
