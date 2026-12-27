# A matching of short edges and a common transverse comparison in dimension nine

At a compact Coxeter vertex, at most one incident edge has \(\tanh L<21/100\). Consequently these edges form a matching in the chamber's graph. For any such edge the old wall released at one end and the new wall entered at the other are ultraparallel and perpendicular to all the retained walls. The edge is their common perpendicular. The two spherical vertex links have the same retained diagram and an orthogonal singleton at both ends.

To see the gap, let \(G\) be the Gram of the walls incident at a vertex \(v\), and \(w\) the outward unit normal of another wall. Put \(\beta_i=-w\cdot n_i\ge0\). Decomposition in the vertex frame gives \(\sinh^2 d(v,w^\perp)=\beta^\top G^{-1}\beta-1\). The incident walls and the new wall contain a minimal nonface, which includes \(w\). In a compact chamber it is a Lannér diagram. [Compact missing-face correspondence, §2](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v14i1r69/pdf/0#page=8)

If this diagram has order at least three, let \(T\) be its nodes other than \(w\). Orthogonal projection to the span of \(T\) gives

\[
 \beta^\top G^{-1}\beta-1\ \ge\
 -\frac{\det G_{T\cup\{w\}}}{\det G_T}
 \ \ge\ \frac{\sqrt5-2}{8}>\frac1{35}.
\]

The small-rank check bounds the infinite triangle families by monotonicity at \((2,3,7),(2,4,5),(3,3,4)\). For ranks four and five it generates the minimal indefinite diagrams, checks every deletion and compares the resulting diagrams with the independent catalogue. The last algebraic minimum occurs at a deletion of the rank-five path with labels \(3,3,3,5\). [Exact gap calculation](../../results/compact_universal_short_edges_20261226.json)

The **actual adjacent vertex** gives a stronger constant. Its new wall is \(w\); write \(i\) for the released old wall. The minimal nonface must contain \(i\), since all the walls other than \(i\) in the edge diagram meet at the neighbouring vertex. Nearest projection to the Lorentz span of the minimal nonface takes the two chamber vertices to the simplex vertices opposite \(w\) and \(i\). Distances contract under that projection. The 104 marked pairs of nodes in the rank-four and rank-five compact simplex diagrams, together with the unbounded triangle comparison, give \(\sinh^2 L\ge(\sqrt5-2)/5\), hence \(\tanh L>21/100\). [Projection proof and complementary minors](compact_universal_short_edges.md) · [Exact simplex-edge calculation](../../results/compact_universal_simplex_edge_gap_20261226.json)

If the minimal nonface is a pair, some \(\beta_i>1\). If this node is joined to another old wall, the corresponding two-node inverse bounds \((G^{-1})_{ii}\ge4/3\). If any other contact \(\beta_j\) is nonzero, it adds at least \(1/4\), since \(G^{-1}\) is entrywise nonnegative with diagonal at least one. Either case gives \(\sinh^2 L\ge1/4\). The exception is a pure dotted contact on an isolated node \(i\). Its wall normal is \(sv-\sqrt{1+s^2}\,n_i\), where \(s=\sinh d(v,w^\perp)>0\), and it can close only the edge that releases \(i\). Two such short edges at different isolated nodes would give distinct walls with inner product \(-s_1s_2\in(-1/2,0)\), forbidden for Coxeter walls. Here \(s_i^2<441/9559<1/2\) because a wall's distance is at most the length of an edge reaching it. This proves the matching assertion for every facet count and all Coxeter labels.

On a matched edge there is also an exact transport law. Put \(c=\cosh L,\ s=\sinh L\). The other endpoint and entering normal are \(v'=cv-sn_i,\ w=sv-cn_i\). For either diameter endpoint \(z\) let \(H=-z\cdot v,\ h=-z\cdot n_i,\ H'=-z\cdot v',\ h'=-z\cdot w\). Then

\[
 H'=cH-sh,\qquad h'=sH-ch .
\]

Every retained wall has the same unnormalized \(z\)-height at both ends. The transformation is its own inverse. Both diameter endpoints use the same \(c,s\), so their two height pairs cannot be chosen independently at the neighbouring vertex. Containment gives \(0\le h/H\le\tanh L\). The subset rows below use the matching cardinality. The full transport law would also require joint heights at both ends of each matched edge.

## The rows at one farthest vertex

Fix the diameter endpoints \(p,q\) and the same vertex \(v\) farthest from their line as in the [three-frame construction](compact_diameter_transverse_mark.md). Use \(r=\operatorname{sech}d(p,q)\), \(a=-rp\cdot v\), \(b=-rq\cdot v\), \(W=(1-r^2)\sinh^2 d(v,pq)\), and the original inverse-Gram coordinates \(X_i,Y_i\) of the two endpoint projections at \(v\). If \(d_i\) is the inward unit edge tangent and \(P_\perp\) is projection orthogonal to the diameter line's Lorentz plane, the actual neighbouring vertex gives

\[
 2[(b-ra)X_i+(a-rb)Y_i]
 \ \ge\ \tanh L_i\, r(1-r^2)\sqrt{(G^{-1})_{ii}}
        \big(\|P_\perp v\|^2+\|P_\perp d_i\|^2\big)
 \ \ge\ \tanh L_i\,rW .
\]

The first inequality expands the transverse maximum comparison along the whole edge. For the second use \(\|P_\perp v\|^2=W/(1-r^2)\) and \((G^{-1})_{ii}\ge1\). Write \(t_i=\tanh L_i\) and \(U_i=2(bX_i+aY_i)\). Then \(U_i\ge rWt_i\). The [closing-wall argument](compact_short_edge_collar.md) gives \(79t_i+21t_j\ge21\) for distinct incident edges. Adding the two orientations shows \(t_i+t_j\ge42/100\). Summing over pairs in any subset \(I\) of size at least two gives the two families

\[
 \sum_{i\in I}U_i\ \ge\ |I|(21/100)rW,
 \qquad 79U_i+21U_j\ge21rW .
\]

Every term already has a joint moment in the parent SDP. Take its expectation separately in each of the three diameter endpoint-type cells. Empty cells contribute zero. Each cell has \(2^9-1-9=502\) subsets and 72 ordered pairs, giving 1,722 rows across the three cells. The subset rows are explicit nonnegative sums of ordered-pair inequalities. The argument applies to every numbered spherical link. The separate restrictions for a fork and for orthogonal singletons in a \(D_6+3A_1\) link remain in the model.

The local control at the balanced point attaches one short edge to isolated axis 6 in each of its eight marked tangent configurations. The half-length parameter \(\tanh(L/2)=2/25\) gives \(\tanh L=100/629\). The same edge transports both diameter endpoints' heights, with the adjacent vertex strictly closer to the diameter line. Checking this ten-wall configuration leaves open the existence of the other eight closing walls.
