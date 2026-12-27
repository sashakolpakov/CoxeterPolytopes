# An eleven-wall ordinary diagram through every vertex at fifteen facets

Let a compact hyperbolic Coxeter nine-polytope have fifteen facets, and
let \(R\) be the nine original facets at any vertex. There exist two more
original facets \(u,v\) such that every pair among the eleven meets.
This includes the case of five dotted edges. The input specific to
fifteen facets is the [disjoint-pair bound and its equality
case](compact_angular_fifteen.md#disjoint-pairs-of-the-chamber).
The published few-disjoint-pairs argument applies through four dotted
edges here. [Felikson–Tumarkin, Lemmas 3.6–3.7](https://arxiv.org/pdf/0906.4111#page=12)

Write \(p\le5\) for the number of dotted edges. At equality some dotted
edge joins two vertices of dotted degree two. None of the nine vertices
of the dotted graph in \(R\) are joined to each other. Of the six
vertices outside \(R\), let \(k\) have no dotted edge to \(R\). If
these \(k\) are pairwise dotted there must be at least
\[
                 6-k+\binom{k}{2}
\]
dotted edges. This exceeds five for \(k=0\) and for \(k\ge3\).
For \(k=1\) or \(2\) the count is exactly five. Each outside vertex
that touches \(R\) then has a single dotted edge. The clean vertices
have dotted degree zero or one, and every dotted edge has an endpoint
outside \(R\). This contradicts the adjacent degree-two vertices
required at equality. Thus two outside vertices \(u,v\) are both
ordinary to \(R\) and to one another. Orthogonality is included.

## A signed determinant with a nonzero quadratic coefficient

The unit Gram matrix \(G_R\) is positive definite. The vertex
\(x\) is timelike and perpendicular to \(R\). Every original
facet outside \(R\) has strictly negative product with \(x\) by
simplicity. Hence \(B=R\cup\{u\}\) spans the full Lorentz space,
has inertia \((9,1)\), and has strictly negative determinant.
All entries of \(G_B\) are ordinary. The eleven-wall determinant on
\(R,u,v\) vanishes. As a polynomial in the angle weight \(-g_{uv}\)
its quadratic coefficient is \(-\det G_R<0\). This gives an equation
with an actual nonzero coefficient at every vertex. Writing
\(a=-G_{R,u}, b=-G_{R,v}, C=G_R^{-1}\), the physical sign gives
\[
      -g_{uv}=\sqrt{(a^\mathsf TC a-1)(b^\mathsf TC b-1)}
                     -a^\mathsf TC b .
\]
It must be zero or an ordinary cosine \(\cos(\pi/m)\).

## The five remaining walls

Order the original Gram by \(B,T\), with \(T\) the five remaining
walls. The nonsingular ordinary basis yields one simultaneous identity
\[
       (\det G_B)G_{TT}
          = G_{TB}\operatorname{adj}(G_B)G_{BT}.
\]
The five diagonal and ten mixed equations use the actual wall labels
throughout. A mixed equation can exclude data even when the separate
diagonal equations hold. Given this basis, the zero Schur complement
is equivalent to rank ten, and the inertia of the full matrix is
\((9,1,5)\). Face incidences and compactness still impose additional
conditions. The [checker](../../scripts/check_compact_fifteen_vertex_extension.py)
examines every nine-element independent set of each admissible
disjointness graph in the [previous count](compact_fifteen_local_determinants.md).
It also reconstructs the Gram on the remaining walls from ordinary
bases in the complete six- and eight-dimensional examples.
