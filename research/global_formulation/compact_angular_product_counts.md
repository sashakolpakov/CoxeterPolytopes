# Seven-dimensional products in the entire chamber

These [additional rows](compact_angular_product_counts.py) use the
[four-simplex and tetrahedron lemma](compact_angular_four_three.md)
and the [marked eight-face lemma](compact_angular_disjoint_child.md).
They apply to every compact hyperbolic Coxeter chamber of dimension
\(n=8,9,10\), with arbitrary labels and lengths. We keep every parent
measurement, the same centre and all 26 feature coefficients. Geometric
review and separation remain open.

Call a seven-face combinatorially equivalent to
\(\Delta^4\times\Delta^3\) a **product**, and an eight-face with
eleven facets a **mark**. Here and below a side of a face is identified
with its unique additional original wall. This uses simplicity. In
particular a set of sides that meet cuts out a face of the expected
codimension. For the ambient walls the positive definite Gram test
checks all other chamber inequalities. Project an interior point
off the indicated normals. The inverse Gram is entrywise nonnegative,
so the projection adds a nonnegative combination of those normals and
keeps all remaining inequalities strict. Normalize the projected
future timelike vector. We use the Coxeter labels only on ambient
walls.

## Products are pairwise disjoint

Write \(K\) for the \(n-7\) walls retaining a product, and \(L=A\cup V\)
for its nine side walls, with \(|A|=5,\ |V|=4\). The minimal empty
sets of sides are \(A,V\). By the
[forced path](compact_angular_four_three.md#the-forced-path),
\(A=U\cup\{x\}\), where \(U,V\) are orthogonal \(H_4\) paths.
Index each from the five-bond end. Their labels are \(5,3,3\).
There is a unique \(R\in K\) such that
\[
 u_1-u_2-u_3-u_4-x-v_4-v_3-v_2-v_1,\qquad R-v_4
\]
is the full diagram on the ten walls \(T=L\cup\{R\}\), with all
remaining bonds simple. The walls \(E=K\setminus\{R\}\) are
orthogonal to this entire tree. For \(U,x,R\) this follows from the
forced path proof. For \(V\) use the spherical diagram \(V\cup E\)
and the fact that \(H_4\) has no connected spherical extension.
Thus \(K\cup L\) determines \(K\). The tree is the unique component
of order ten and \(R\) is the end of its shortest arm, the three
lengths being \(1,3,5\).

Suppose two products meet. Put \(D=K_2\setminus K_1\) and \(r=|D|\).
We have \(D\subseteq L_1\) and \(r\le3\). Every member of
\(L_1\setminus D\) meets their intersection unless \(D\) contains
three of the four members of \(V_1\). When all meet, they are sides
of the second product too. So are the members of \(K_1\setminus K_2\).
Hence \(K_1\cup L_1\subseteq K_2\cup L_2\), and equality follows
by cardinality. The recovered retaining sets coincide.

In the exceptional case \(n=10,\ r=3,\ D=K_2\). The common face is
a four-simplex with side set \(A_1\). Counting its five sides from
the second product forces the same exception there, with
\(A_2=A_1\). But \(K_2\) is orthogonal to \(A_2\), whereas \(v_4\)
of the first product touches its \(x\). Thus \(K_2\) consists of the
first three nodes of \(V_1\), a connected diagram. This contradicts
the isolation of \(R_2\) in \(K_2\).

## The extra vertex and the marks

The eight-face \(Y\) retaining \(E\) contains the product and the
additional vertex \(q\) on \(E\cup U\cup V\). This vertex lies on
no product. Indeed at any product vertex the incident walls are
\[
       E\cup\{R\}\cup(A\setminus\{i\})\cup(V\setminus\{j\}).
\]
The orthogonal part \(E\) has size at most two. Two \(H_4\) components
would have to use all eight remaining walls, including \(R\). No
connected set of four in the tree containing \(R\) reaches a five-bond.

By the [eleven-facet argument](compact_angular_eleven.md) and
[the structure of a mark](compact_angular_disjoint_child.md#the-eight-face),
each mark has walls \(U,V,x,a,b\), all orthogonal to its retainers.
The minimal empty side sets are \(ab,Ub,Ux,Vx,Va\), using
juxtaposition for union. For \(n=8\) a disjoint pair in the whole
chamber also follows directly from the
[mutually intersecting facets theorem](compact_angular_disjoint_child.md#the-whole-chamber-and-the-two-published-inputs),
and the same proof applies with empty retaining set. The two product
facets are precisely those at \(a,b\), the only walls missing any
neighbor. They have the same \(q\) on the two \(H_4\) blocks.
The marks themselves are
[pairwise disjoint](compact_angular_disjoint_child.md#disjointness-in-the-whole-chamber).

Every product meeting a mark is one of its two facets. To see this,
write \(J_0\) for the retainers of the mark and \(r=|K\setminus J_0|\).
For \(r=1\) the product is contained in the mark. For \(r=2,3\) their
intersection has codimension \(r-1\) in the product and hence \(10-r\)
facets, since its defining sides have size at most two. In the mark
the intersection has codimension \(r\), giving \(11-r\) facets unless
one defining side is \(a\) or \(b\). All other missing sets have size
five. Thus the product meets a product facet of the mark and must be
that facet by disjointness.

Conversely, two distinct products sharing \(q\) force a mark. Their
two \(H_4\) blocks are the only such components there, so the residual
set \(E\) is fixed. Once the blocks are ordered, the normals \(x,R\)
are determined. In \(E^\perp\) their projections onto the eight
orthogonal-to-\(q\) directions are prescribed by the tree and their
unit norms and negative products with \(q\) fix the last coefficients.
Thus the second product must exchange the blocks. This leaves \(x\)
unchanged and supplies the opposite wall \(b\) in place of \(a=R\).

To see that \(Y\) has exactly eleven sides, use connectivity of its
edge graph. The two products supply forty vertices, with \(q\) a
forty-first. At any vertex of the first product the seven edges of
that product are accounted for. The eighth releases \(a\). If the
omitted \(i\) is \(x\), the other endpoint is \(q\), obtained by
adjoining \(j\). Otherwise adjoin \(b\) to reach the second product.
The same argument works with the blocks exchanged. At \(q\) the eight
edges releasing individual members of \(U,V\) are precisely the ones
just described. All asserted endpoints are actual vertices sharing
seven sides in \(Y\). This closes the graph and proves the claim.
Finally, if a mark contains \(q\), its retainers are a union of whole
components there by orthogonality, and their number is \(|E|\le2\).
They must be exactly \(E\), so the mark is \(Y\).

## Incidence rows

Work in a supporting \(m\)-face \(X\), \(8\le m\le n\), retaining
\(J\). Let \(P,L\) count products and marks contained in \(X\).
Each mark contains two products, so \(P\ge2L\). If \(p_j,h_j\)
count the \(j\)-faces of a product and a mark respectively, then
\[
 f_j(X)\ \ge\ p_jP+(h_j-2p_j)L,\qquad 0\le j\le7 .
\]
Indeed the products are disjoint and the other subfaces of the marks
avoid repetition by the intersection argument. Here
\(p_j=\sum_{i=0}^j\binom5{i+1}\binom4{j-i+1}\), and \(h_j\) counts
the \((8-j)\)-subsets avoiding the five minimal empty sets. In
particular \(f_0(X)\ge20P+L\).

Use the [walk weight](compact_angular_walks.md#the-common-weights-on-subfaces)
\(w_J\) on each supporting face, including the ordinary weight
\(\delta\) at \(J=\varnothing\). If \(m\ne n-1\) and \(w_J>0\),
every contained product has \(J\subseteq E\). Indeed \(R\) is isolated
in \(K\) and disconnected supports have weight zero. Thus \(X\) also
contains every associated \(Y\) and \(q\). There are exactly \(P-L\)
distinct extra vertices, one per unpaired product and one per pair.
We therefore use
\[
                  f_0(X)\ge21P-L\qquad(m\ne n-1,\ w_J>0).
\]
For a facet support we retain \(20P+L\) since \(J=\{R\}\) loses \(q\).
Sum all these rows with their common weights. The weighted slices
have no independent edge count, so omit \(j=1\) there.

For ordinary single components and pairs of components use the
same decomposition at every rank. In the mark template take the
subsets containing \(a\) for one product, those containing neither
\(a\) nor \(b\) except \(U\cup V\) for the residual faces, and
\(U\cup V\) alone for \(q\). For a given coordinate let their three
counts be \(A_0,B_0,C_0\), respectively. The ambient count is at least
\[
             A_0P+B_0L+C_0(P-L).
\]
Each chosen set of sides \(S\) contributes at rank \(n-8+|S|\).
Count each component separately and count distinct pairs in the
[parent convention](compact_angular_disjoint_child.py), including
both orders for equal types. The extra retainers \(E\) are orthogonal,
so discarding their components only lowers these counts.

## Height and component energy

For the common timelike centre \(z\), write \(H_v=-z\cdot v\)
at a future unit vertex, and \(Z_Y^2\) for the negative square of
its centre projection onto \(E^\perp\). In an unpaired product
choose the vertex \(p\) omitting \(u_1,v_1\). The incident tree
there is \(E_8\). The
[two-block coordinates](compact_angular_disjoint_child.md#three-vertices-and-a-midpoint)
give \(-p\cdot q=t=\phi^6=9+4\sqrt5>143/8\), with
\(\phi=(1+\sqrt5)/2\). Only the ten walls of the tree are needed
for this formula. In the notation there \(a=R\) and \(p=P'\).
The \(E_8\) energy at \(p\) and the two \(H_4\) energies at \(q\)
are respectively \(H_p^2-Z_Y^2\) and \(H_q^2-Z_Y^2\), since those
components span the tangent space of \(Y\) at each point.
Cauchy and reverse Lorentz give
\[
       H_p^2+H_q^2\ge (H_p+H_q)^2/2\ge (1+t) Z_Y^2 .
\]
Thus the joint energy is at least \(135Z_Y^2/8\). Including the
other nineteen vertices adds at least \(19Z_Y^2\) to the squared
height sum, giving at least \(303Z_Y^2/8\). For each mark use its
[three-vertex estimates](compact_angular_disjoint_child.md#using-the-lp-coordinates)
of \(46Z_Y^2\) in joint energy and \(87Z_Y^2\) in vertex mass.
All vertex sets used in these charges are disjoint.

Let \(P_m,L_m\) now denote the corresponding weighted counts summed
over supports of dimension \(m\). Write
\[
   L_*=\sum_{m=8}^n L_m,\qquad
   W_*=\sum_{\substack{8\le m\le n\\m\ne n-1}}P_m+2L_{n-1},
\]
omitting the last term for \(n=8\). By
\(\sum_{J\subseteq E}w_J=Z_Y^2\), \(L_*\) is the sum of \(Z_Y^2\)
for marks. For each support retained in the sum over \(P_m\), both
products of a mark are counted exactly when the mark is counted,
up to zero weights. Thus \(W_*-2L_*\) is at most the sum of \(Z_Y^2\)
for unpaired products, since the facet supports are omitted there.
For aggregate vertex energies and mass the resulting rows are
\[
 8(\mathcal E_{E_8}+\mathcal E_{H_4})\ge135W_*+98L_*,
 \qquad 8\sum_v H_v^2\ge303W_*+90L_* .
\]
The common normalization is suppressed throughout.

## Eight-dimensional parents

In an eight-face of surplus \(b\ge4\), draw an edge for each disjoint
pair of facets. Write \(e\) for the number of edges and \(N\) for the
number of product facets. A facet of degree \(q\) has surplus \(b-q\).
Degree \(b-2\) is maximal, and by the
[surplus classification](compact_angular_surplus.md) the facets
attaining it are precisely the products. They form a clique.
Each product has nine meeting neighbors, all nonproducts. We
claim that two products have at most seven common neighbors.

Suppose eight neighbors are shared. They form a set \(S\) obtained
by deleting one node from each nine-node side path. The component
sizes identify the deleted position up to reversal. If the middle
node \(x\) was deleted, \(S=U\cup V\). For each product the wall
defining it in this eight-face is either its \(R\) or a member of
its \(E\). Two of the first kind give the same \(q\) on \(S\)
and the same residual set \(E\), making this eight-face a mark.
The two kinds cannot coexist, since a retained \(R\) touches
\(v_4\) in \(S\) whereas every retainer for the first kind is
orthogonal to \(S\). In the second kind the product normal is
orthogonal to \(S\) even after projection off the retaining walls.
This follows from the orthogonal split of those walls into \(R\)
and a subset of \(E\). Two such disjoint facets span a Lorentz
plane by the [projected Gram test](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).
The eight projected normals of \(S\) would lie in its positive
definite seven-dimensional complement. They must be independent.
Otherwise taking absolute values in a dependence gives a nonzero
nonnegative kernel vector of their Gram, since its off-diagonals
are nonpositive. The resulting nonnegative dependence contradicts
strict inequalities at a relative interior point.

This already rules out sharing all nine neighbors. Otherwise the
omitted normals \(u,u'\) are distinct. Number the omitted position
\(i\le4\) from the nearer end. In the Gram of the full path, the
inverse diagonal there is
\[
   D=C_{ii}-C_{i4}^2/(4\phi^3)
        \ge C_{ii}(1-1/\phi)\ge4 .
\]
Indeed eliminating the two \(H_4\) blocks gives the central pivot
\(1-C_{44}/2=-\phi^3\). Use Cauchy on their inverse \(C\) and the
[displayed entries](compact_angular_disjoint_child.md#three-vertices-and-a-midpoint).
The set \(S\) spans a nondegenerate Lorentz space, since its longer
path contains the five-node Lannér path. Each omitted normal has
orthogonal residual of squared length \(1/D\). The two projections
to this span coincide unless the shorter component has size two
and its endpoints are exchanged. All other nontrivial paths
have their unique five at one end and at least three nodes.
In the exceptional case the mixed product of the projections
decreases by \(1/(4(1+\phi/2))\), by inverting the two-node
Gram and using the single simple contact to that block.
In either case the residual space is positive definite, so
\(u\cdot u'\ge1-2/D-1/4>0\), impossible for distinct original
walls. This proves the claim.

For \(N\ge2\) there are therefore at least eleven nonproducts.
Since \(b\ge4\), the following bounds hold also for \(N\le1\).
\[
      N\le b-3,\qquad
      e\ge N(b-2)-\binom N2\ge Nb/2 .
\]
In a supporting \(m\)-face the sum of \(N\) over eight-faces is
\((m-7)P\). Use \(2L\) for surplus three, and for each exact class
\(4\le b\le7\) use either \((b-3)g_0\) or
\((b-1)g_0-2g_2/b\) as an upper bound, from
\(g_2=\binom b2-e\) per face. On the pooled class \(b\ge8\) use
\(g_1-2g_0\) since \(g_1=b-1\) per face. These two sums yield
the parent incidence rows in all slices.

## Disjoint-pair bounds

Use the [missing-pair recurrence](compact_angular_surplus.md#a-bound-for-larger-numbers-of-facets)
for the upper bound \(M(d,b)\). For a facet of maximum degree \(q>0\),
at most \(q^2\) edges are incident to its \(q\) graph neighbors.
Other edges trace to the facet. Thus maximize
\(\min(\lfloor(d+b)q/2\rfloor,q^2+M(d-1,b-q))\) over allowed \(q\),
including zero as the bound when \(q=0\).

* For \(d=8,\ q=b-2\), the chosen facet is a product. Its nine
  meeting neighbors meet pairwise inside the product, so its \(q\)
  disjoint neighbors cover every edge. If \(s\) of them are also
  products, their total degree together with the remaining neighbors
  is at most \(q(q-1)+s\). At least \(\binom s2\) edges were counted
  twice. Thus \(e\le q(q-1)+1\).
* For \(d=8,\ b=4\), at \(q=2\) we have \(s=0\) by \(N\le1\),
  so \(e\le2\). At \(q=1\) the recurrence gives \(e\le1+M(7,3)\le2\).
* For \(d=9,\ b\le7\), the [mark exclusion](compact_angular_disjoint_child.md#consequences-for-the-existing-counts)
  gives \(q\le b-4\). Thus \(M(9,5)\le1+M(8,4)\le3\).
* For \(d=9,\ b=8\), \(q\le5\). At \(q=5\) the chosen facet is
  the unique mark by the [count of marks](compact_angular_disjoint_child.md#counting-the-marked-facets).
  Its five disjoint neighbors have degree at most four. Replace
  \(q^2\) by \(q(q-1)\) in this case. At \(d=10\) use \(q\le b-4\)
  with the improved nine-face bounds.

For each improved exact class use
\(g_2\ge(\binom b2-M(d,b))g_0\) with the same support weights.
The [control](compact_angular_product_counts.py) reconstructs the
products, their common vertex, the two \(E_8\) tips and the ordinary
component counts from the stored eight-dimensional example. It checks
the rows in the exact quadratic field, dropping other nonnegative
\(H_4\) energies. Higher-dimensional supports and nonempty unpaired
classes require the general proof above.
