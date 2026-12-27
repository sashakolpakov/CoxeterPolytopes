# How many short dotted pairs can occur in one chamber?

Let \(P\) be a compact hyperbolic Coxeter nine-polytope, let \(r=\operatorname{sech}\Delta\) for its diameter, and count distinct **unordered** ultraparallel facet pairs. For interfacet distance \(\ell_i\), put \(t_i=\tanh\ell_i,\ w_i=\tanh(\ell_i/2)\). Then:

* At most nine pairs have \(w_i^2<r/4\).
* At most six pairs have \(t_i^2<r/\sqrt2\), using \(r\le1/11\).

The [two-pair foot comparison](compact_two_dotted_pairs.md) gives the inputs. It bounds \(t_i t_j\) below by \(r\) for distinct pairs sharing a facet, and by \(r\beta\) for two wall-disjoint pairs with largest cross contact \(\beta\). Also \(S_{ij}\le4w_iw_j/r\), where \(S_{ij}\) is the sum of the four negative normal products. Indeed the sum of the two normals of each pair equals its \(w_i\) times the sum of its two feet, and all four foot distances are at most \(\Delta\).

## Facets at one foot

Suppose \(w_i^2<r/4\) for all pairs being counted. Distinct pairs cannot share a wall since \(t_i<2w_i\) implies \(t_it_j<r\). Every off-pair table satisfies \(0<S_{ij}<1\). Its four entries are nonnegative, and every positive one is at least \(1/2\). Thus exactly one of the four is positive.

Fix one pair \(A\). Each other pair has one facet perpendicular to both normals of \(A\). These facets are all distinct and pass through the same perpendicular foot of \(A\). At that foot they and its endwall form part of a positive definite incidence diagram, as for every finite face of a compact Coxeter chamber. Their normals belong to the eight-dimensional Euclidean complement of the span of \(A\), giving at most eight of them in addition to \(A\). At a marked \(E_8+A_1\) singleton edge the eight transverse walls are exactly its \(E_8\) walls. For a marked \(D_9\) first pair they contain its seven retained \(D_7\) walls. [Common-foot spherical diagram](compact_two_endpoint_pairs_review.md)

## One simple bond between every two pairs

Now suppose \(t_i^2<r/\sqrt2\). This implies \(t_i^2<3r/4\), and \(r\le1/11\) gives \(\sqrt{1-t_i^2}>9/10\). Hence \(w_i^2=t_i^2/(1+\sqrt{1-t_i^2})^2<75r/361<r/4\). Every off-pair table has one positive contact as above. Its magnitude satisfies \(\beta\le t_it_j/r<1/\sqrt2\). It must therefore be \(1/2\), a simple Coxeter bond.

Choose one of the two walls in each pair. The selected ordinary-bond graph must be a forest. Any cycle of minimum length would be chordless, with Gram the affine cycle having null vector \(\mathbf1\), which compactness forbids. Each individual wall has at most three simple neighbors across the other pairs. If it had four, they belong to distinct pairs, so all four could be chosen together with the central wall. The induced graph is a forest, so the four neighbors have no mutual edges. The five-node simple star is affine, with null vector \((2,1,1,1,1)\). Thus a pair's two walls carry at most six bonds to other pairs, giving a preliminary bound of seven.

Suppose there were seven pairs. Each of the fourteen walls must then have exactly three neighbors. Make the seven choices independently and uniformly, write \(e\) for the edges retained and \(I\) for the isolated chosen walls. Each of the 21 bonds survives with probability \(1/4\), giving \(\mathbb E e=21/4\). Conditional on selecting a wall, its three neighbors belong to three different pairs, so it is isolated with probability \(1/8\) and \(\mathbb E I=7/8\).

A forest on seven vertices obeys \(e\le(6/7)(7-I)\). Indeed its nonisolated part is either empty or has at most \(7-I-1\) edges. The inequality is strict whenever \(e>0\) and \(I>0\). Such an outcome exists: choose any wall and exclude its three neighbors by selecting their opposite representatives. Three pairs are still free. Choose the endpoints of the bond between any two of those pairs, obtaining an edge while the first wall remains isolated. Thus \(\mathbb E e<(6/7)(7-\mathbb E I)\), whereas both sides equal \(21/4\). This proves the bound of six.

## Consequences for the dimension-nine moment model

Let \(Z=-r n_i\cdot e_j\) be one of the 81 existing cross contacts between the two marked incident frames. A dotted slot has \(A=Z-r>0\). Such slots describe distinct unordered pairs: a duplicate in reverse orientation would put the two disjoint facets through the same marked vertex. The broad criterion is \(0<A<2r^2/(4-r)\), with at most nine occupied slots; the narrow one is
\[
 0<A<r[(1-r/\sqrt2)^{-1/2}-1],
\]
with at most six. In particular the bounds apply to the smaller polynomial intervals \(0<A<br^2\) for \(b=1/2\) and \(b=7/20\), respectively. For the second inclusion use \((1-x)^{-1/2}>1+x/2\) and \(7/20<1/(2\sqrt2)\).

These give linear inequalities on the already stored second moments. In the notation of the [occupancy pricing worker](../../scripts/price_compact_dotted_pair_occupancy.py), fix \(t>0\), put \(L=b(2tr-t^2)\), \(\lambda=bt/2\), and \(Q=A(L-A)-\lambda^2(r-t)^2\). A positive \(Q\) requires \(0<A<br^2\): for \(L<0\) complete the square using \(-L\le2\lambda(t-r)\); for \(L\ge0\) use \(L\le br^2\). Every \(Q\le L^2/4\). For **any** slot subset \(J\) the actual chamber therefore satisfies
\[
 \sum_{ij\in J} Q_{ij}\ \le\ kL^2/4,\qquad
 (b,k)=(1/2,9)\ \text{or}\ (7/20,6).
\]
Integration gives an affine row using the same pair-cell mass and moments as the earlier one-slot bound. The upper capacities apply separately near either endpoint type and across the entire chamber. Existing geometry guarantees two distinct marked dotted pairs. It supplies no lower bound of seven in the narrow interval or ten in the broad interval. Counts of dotted contacts without a distance threshold do not establish that demand. Pricing and registration of these new rows are separate steps.
