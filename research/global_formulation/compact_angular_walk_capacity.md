# Which corners remain after fixing a walk support?

Use the single interior vector \(z\) and normalization of the
[angular model](compact_angular_model.md) for a compact chamber in
dimension nine or ten. The dimension-eight control uses the same
construction. All parent rows, moment coordinates and 26 feature
prices remain in force. We suppress the common multiplier \(1/M\)
and any overall rescaling. The [proposed extension](compact_angular_walk_capacity.py)
requires no bound on labels, distances or the number of facets.

At a vertex \(p\) the [walk weights](compact_angular_walks.md)
\(w_J\) of subsets of the incident walls are nonnegative. Their
sum is \(H_p^2\), with \(w_\varnothing=-z^2=\delta\). Each nonempty
support of positive weight belongs to exactly one connected
component \(T\) of the vertex diagram. Write \(k=|J|\), \(m=n-k\).
The same weight applies at every vertex of the supporting face
\(P_J\). The existing [weighted counts](compact_angular_weighted.md)
record its vertex partitions, triangles and quadrilaterals summed
over \(J\) at each \(m\). We give these counts bounds using the
directions that actually survive.

## Two moments of the support size

Within a component \(T\) the sum of the nonempty weights is its
energy \(e_T=f_T^\top G_T^{-1}f_T\). For a node \(i\in T\),
deleting \(i\) removes precisely the walks visiting \(i\). By the
orthogonal projection onto the corresponding edge the drop in
squared height is \(X_i^2\), the square of the unit dual height.
Thus
\[
 \sum_{\varnothing\ne J\subseteq T}w_J=e_T,\qquad
 \sum_{\varnothing\ne J\subseteq T}|J|w_J=\sum_{i\in T} X_i^2 .
\]

At vertices with \(c\) components, mark **ordered distinct
occurrences** \(T,U\). Let \(F_{k,T,U}\) sum \(w_J\) for
\(J\subseteq T\) of size \(k>0\) over these marks. Suppress \(c\)
in the notation. Even if the types agree, the first occurrence
contains the support and the second lies outside it. In the
[edge measurement convention](compact_angular_retentions.md)
the two identities become
\[
 \sum_k F_{k,T,U}=v_{TU},\qquad
 \sum_k k F_{k,T,U}=A_{TU}.
\]
Here \(v_{TU}\) is the existing `charge` and \(A_{TU}\) is
`retained_forward`. For \(t=|T|=1\) both equal \(F_1\).
For \(t\ge2\) keep only the nonnegative cells \(1<k<t\).
Require nonnegativity of both expressions
\[
\begin{aligned}
 (t-1)F_1 &= t v_{TU}-A_{TU}-\sum_{1<k<t}(t-k)F_k,\\
 (t-1)F_t &= A_{TU}-v_{TU}-\sum_{1<k<t}(k-1)F_k .
\end{aligned}
\]

Let \(P_{k,T}\) count the same weights with only the first
occurrence marked. For \(c>1\) impose
\[
 \sum_U F_{k,T,U}=(c-1)P_{k,T},\qquad
 \sum_U |U| F_{k,T,U}=(n-t)P_{k,T}.
\]
Use the first equality to eliminate \(P_{k,T}\) and bound it on
both sides by the walk matrices below. For \(u=|U|>1\), at most
\(\min(c-1,\lfloor (n-t-c+1)/(u-1)\rfloor)\) copies of \(U\)
fit outside \(T\), since each remaining component needs one node.
For \(u=1\) at most \(c-1\) fit, reduced by one if \(n-t>c-1\).
Multiply these bounds by \(P_{k,T}\) to bound each cell.

## Counting directions and corners

Fix \(P_J\) of dimension \(m\ge2\). At a vertex, its directions
are the incident nodes outside \(J\). Count the following in the
**full** vertex diagram, summed over the vertices of \(P_J\).

* \(B\) counts surviving nodes at or adjacent to a heavy bond
  (label at least four). Let \(D,X\) count heavy bonds with two
  and one surviving endpoints respectively.
* For each pair of surviving directions use the two
  [polygon prices](compact_angular_polygon_types.md) \(a,b\).
  Write \(A,P\) for their sums. Let \(H\) count pairs lying in
  a connected set of at most four nodes containing a heavy bond.
  In these three tests the connecting nodes may belong to \(J\).

Let \(G_j\) count parts of size \(j\) in the restricted vertex
partitions and \(T_3,Q_4\) count triangles and quadrilaterals.
The [group argument](compact_angular_flag_groups.md) and the
polygon prices hold separately on this face. They give
\[
\begin{aligned}
 B&\ge \tfrac23G_2+\tfrac34G_3+\tfrac65G_4,&
 D&\ge\tfrac35G_4,&
 3D+2X&\ge\tfrac32G_3+\tfrac95G_4,\\
 A&\ge 2T_3+Q_4,&
 P&\ge4T_3+2Q_4,&
 H&\ge T_3.
\end{aligned}
\]
In particular each triangle supplies a pair counted by \(H\).
Start with a heavy bond of a minimal empty intersection on the
three sides and at most two retaining walls. Grow a connected
subset until two sides occur. At most four nodes have been used,
and they all survive at the corner missing the third side.
No Coxeter property of the supporting face is needed.

Multiply by \(w_J\) and sum at fixed \(m\), for \(2\le m<n\).
For any one of the six left sides let \(h(T,J)\) be its
contribution from a component \(T\) with directions in \(J\)
removed. A pair in distinct components has right angle and
cannot occur in a connected witness. No pair charge crosses
components. The exact available amount is therefore
\[
 \sum_{p,T}\ \sum_{\substack{J\subseteq T\\ |J|=n-m}}
                  h(T,J) w_J
 \;+\; \sum_{c,T,U}h(U,\varnothing) F_{n-m,T,U}.
\]
The first sum counts the part inside the supporting component.
The second counts every other occurrence once. A sum over the
whole uncut vertex in the first term would count those occurrences
twice. Both sums use nonempty supports, so their common weight
can remain positive as the normalized ordinary mass tends to zero.

## Bounds and control

Use a single identification of every occurrence with its labelled
component template for the wall products and all marked subsets.
Each identification gives the comparisons above. One may average
over automorphisms by averaging the complete measurements together.
In the second sum all directions in \(U\) survive, so its coefficient
is the sum over the entire template.

For a fixed \(c,T,J\), the walk lower and upper matrices act on
the existing sums of \(f_i f_j\), counting off-diagonal terms twice.
The upper form is valid for the first sum since \(h(T,J)\ge0\).
For the pooled dihedral of label at least five, the two singleton
weights together are \(2e_T-X_1^2-X_2^2\) and the full weight is
\(X_1^2+X_2^2-e_T\). The two singleton choices have identical
capacities. With both directions surviving, the pair has the same
prices throughout this label range. Thus the pool requires neither
a cutoff nor a replacement Gram.

The control uses one actual interior vector of the eight-dimensional
example. It recovers the walk weights by subtraction on the face
poset, the direction squares by differences of projected heights,
and the groups by the entering walls. It checks the individual
support inequalities even on zero-weight faces, then compares the
reconstructed cells and all rows in the exact quadratic field.
The draft makes no exclusion claim.
