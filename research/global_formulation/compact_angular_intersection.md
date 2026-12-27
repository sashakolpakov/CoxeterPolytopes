# Why a maximal group sometimes needs two obstructions

Let \(F\) be a maximal [group simplex](compact_angular_groups.md),
with sides \(S\) and retaining walls \(R\). Let \(\mathcal L\)
be the family of minimal empty intersections in \(S\cup R\).
Then
\[
                        \bigcap_{L\in\mathcal L}L=S.           \tag{1}
\]
Each member contains \(S\), since every deletion of a side gives
a vertex. To see the reverse inclusion, suppose \(r\in R\)
belongs to every member. Deleting \(r\) from \(S\cup R\)
then gives a nonempty intersection of \(n\) walls, hence a
vertex. From any vertex of \(F\) the edge releasing \(r\)
ends at this new vertex and acquires the same missing wall as
the other edges of \(F\). That contradicts maximality.

## A finite test, independent of the dimension

Choose the marked minimal intersection \(L\) as in the parent LP.
For every \(r\in L-S\), (1) supplies a second minimal empty
intersection \(L'\subseteq R\cup S\) with \(r\notin L'\).
Mark the same side walls in \(L'\). Identify every shared node,
using any bijection of the common retaining nodes that preserves
all common labels. Give the remaining pairs of nodes from
\(L-L'\) and \(L'-L\) product zero. The resulting diagram
\(U\) satisfies
\[
        |U|\le 10-|S|,\qquad U-s\text{ spherical for every }s\in S .
\]
Indeed \(U-s\) occurs inside the vertex at the missing side \(s\)
after possibly reducing some bond weights to zero. Sphericity
is preserved by such reductions. This gives a short test on two
marked minimal intersections with at most eight nodes in total.
We also impose \(|U|\le n+1\). The test does not require the
vertex diagrams themselves.

If no admissible partner exists for even one \(r\), that marking
of \(L\) has zero measure. Otherwise one may use every necessary
lower bound obtained by taking the minimum over the partners for
\(r\), then the maximum over \(r\). The partner must work
simultaneously at all vertices of \(F\). Different retaining
nodes can use different partners. We impose no independence
between the events of choosing partners.

In particular the [edge computation](compact_angular_extension.md)
on the enlarged diagram gives lower bounds on \(\cosh L_e\),
\(\tanh L_e\), both inverse diagonals and the unnormalized
negative product for every edge of \(F\). Reduce the weights
of the two minimally empty diagrams as before. The entries of
the inverse on retained nodes are monotone under this reduction
and deletion of other nodes. The same inequality holds when a
label is in the folded dihedral tail. At a triangle the three
cosines are bounded below by the corresponding correlations
on the three enlarged diagrams with one vertex deleted.

For a given carrier component \(D\) we can also test whether
each marked pair has somewhere to occur. The connected component
of \(i\) in \(U-h\) embeds in the actual component of \(i\).
Only positive bonds need be preserved in this embedding.
Additional bonds are allowed on pairs whose product was
replaced by zero. Since the required component is connected
and the target is a tree, no such extra bond between two of
its nodes can occur. Thus the connected component embeds
as an induced labelled subtree, with the same mark. This
avoids having to specify the omitted cross pairs. A successful
embedding supplies only a necessary condition.
