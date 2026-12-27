# A collar for a pure dotted edge at a compact Coxeter vertex

Let \(v\) be a finite vertex of a compact hyperbolic Coxeter polytope, with outward unit incident normals \(n_i\). The universal short-edge calculation provides the threshold \(\tau=21/100\). [Short-edge proof and exact check](compact_universal_short_edges.md)

Suppose the edge releasing \(i\) has the pure closing normal \(w=s v-c n_i\), with \(s=\sinh L_i\) and \(c=\cosh L_i\). Let \(q\) be any exterior wall distinct from \(w\), and set \(h=-v\cdot q=\sinh d(v,H_q)>0\) and \(b=-n_i\cdot q\ge0\). If \(b>0\), the Coxeter angle spectrum gives \(b\ge1/2\). The identity \(w\cdot q=-sh+cb\le0\) then gives \(sh\ge c/2\). If \(b=0\), then \(w\cdot q=-sh<0\), and the same angle spectrum gives \(sh\ge1/2\). In both cases,
\[
  \sinh L_i\,\sinh d(v,H_q)\ge\frac12 .
\]
Each other incident edge \(j\) ends on such a wall and has length at least the distance to that mirror. In particular, if \(t_i=\tanh L_i<\tau=21/100\), the true-edge result above makes its closing wall pure, and every other edge satisfies
\[
 t_j=\tanh L_j\ \ge\ f(t_i),\qquad
 f(x)=\sqrt{\frac{1-x^2}{1+3x^2}}.
\]
The lower bound \(f(\tau)=\sqrt{9559/11323}>9/10\) applies throughout this interval.

For every **ordered** pair of distinct incident edges this yields the unconditional linear inequality
\[
                        79t_i+21t_j\ge21.
\]
If both lengths have \(t\ge\tau\), their weighted sum is at least \(100\tau=21\). If \(t_j<\tau\), the collar gives \(t_i>9/10\). If \(t_i<\tau\), then
\[
 1-f(t_i)=\frac{4t_i^2}{(1+3t_i^2)(1+f(t_i))}
 \le 4\tau t_i\le\frac{79}{21}t_i .
\]
Adding both ordered inequalities gives \(t_i+t_j\ge2\tau\). Summing over the pairs in any subset of \(k\ge2\) incident edges gives \(\sum_j t_j\ge k\tau\).

## Four spherical components at a transverse maximum

Suppose \(v\) maximizes distance to a fixed geodesic among chamber vertices and the spherical diagram at \(v\) has at least four components. Every edge at \(v\) has \(\tanh L_i\ge21/100\). Indeed, any shorter edge would release an isolated component. Its hyperbolic sine would be less than \(1/4\). The collar then gives \(x_j=\sinh L_j>2\) on all other axes. Choose one edge from each of three other components. These edges are mutually orthogonal. In the common transverse comparison they obey \(\sum_j z_j^2\le1\), whereas each satisfies \(z_j^2\ge(1-x_j^{-2})/2>3/8\). These inequalities are incompatible. [Orthogonal comparisons and the bound for long edges](compact_transverse_orthogonal_edges.md#an-additive-inequality-for-edges-of-different-lengths)

The same edge floor holds at a vertex \(v\) maximizing distance to a fixed point \(p\), including either diameter endpoint when \(p\) is its opposite endpoint. Put \(D=d(v,p)\), and let \(F\) point toward \(p\) with norm \(\tanh D\). For an outgoing unit direction \(u_j\), the hyperbolic cosine law and maximality give \(F\cdot u_j\ge(\cosh L_j-1)/\sinh L_j=\tanh(L_j/2)\). Each of the three orthogonal directions above would have \(F\cdot u_j>(\sqrt5-1)/2>1/\sqrt3\). Bessel's inequality bounds the sum of their squared projections by \(\lVert F\rVert^2<1\), again a contradiction.

## Eight remaining directions at a maximum in dimension nine

Fix a pure edge with \(h=\sinh L_i\). All eight other edge directions share two unit tangent vectors at a transverse maximum. In the notation of the [original transverse comparison](compact_transverse_extrema.md#a-third-vertex-selected-by-hyperbolic-distance-to-the-diameter-line) they are \(v_\pm=F\pm\sqrt{1-\lVert F\rVert^2}\,e\), with \(F\perp e\). Write \(f_j=F\cdot u_j\). The original length cap and the collar give
\[
 (1-v_+\cdot u_j)(1-v_-\cdot u_j)
 \le 2f_j(\coth L_j-1)
 \le 2\bigl(\sqrt{1+4h^2}-1\bigr)\le 4h^2 .
\]
Here \(0\le f_j<1\), and both factors are nonnegative. Thus each direction belongs to one of the two caps \(v_\pm\cdot u_j\ge1-2h\). For example, if three of the remaining directions have pairwise inner products at most \(c<1\), two must belong to the same cap. Their mutual distance is at most \(4\sqrt h\), which implies \(h\ge(1-c)/8\).

The full Gram calculation uses all nonnegative direction weights. For a nonempty set \(S\) of axes with Gram matrix \(K_S\), define
\[
 C(S)=\sup_{a\ge0,\,a\ne0}\frac{(\sum a_j)^2}{a^\top K_S a},\qquad C(\varnothing)=0.
\]
If all projections to a common unit vector are at least \(b\ge0\), then \(b^2 C(S)\le1\) by Cauchy–Schwarz. For a disjoint union of mutually orthogonal components their capacities add. To see the lower bound needed here, normalize each component's chosen vector so that its denominator equals its numerator's square root, namely \(a^\top K a=\sum a_j\). Their union then has capacity quotient equal to the sum of the individual quotients. With an entrywise upper bound on each component's Gram, the same normalization gives a certified lower bound on the combined quotient.

Let \(C\) be a certified lower bound on the eight-axis capacity. Let \(D\) be the minimum, over partitions of the eight axes into two classes, of the greater of their two certified capacity lower bounds. The common-cap comparison gives \(h\ge(1-1/\sqrt D)/2\), including when \(h\ge1/2\). The positive vector inequality at the transverse maximum also gives \(m^2C\le1\) whenever all eight transverse comparison coordinates have \(z_j\ge m\). If \(h<1/(2\sqrt3)\), the collar gives \(\sinh L_j>\sqrt3\), so one can take \(m^2=(1-4h^2)/2\). Hence
\[
 h\ \ge\ \frac12\sqrt{\min\{1/3,\,\max(0,1-2/C)\}}.
\]
At a farthest vertex from a fixed point the single common vector bound \(F\cdot u_j\ge\tanh(L_j/2)\ge1/(\sqrt{1+4h^2}+2h)\) gives \(h\ge(C-1)/(4\sqrt C)\).

The [dimension-nine Gram checker](../../scripts/check_compact_short_edge_collar_grams.py) uses the existing rational upper enclosures on the normalized spherical inverse Grams. For each nonempty subset it records nonnegative rational test weights, and includes all weights supported on its proper subsets. For \(I_2(m)\) with unbounded order it uses one axis at a time, valid for every finite \(m\). It examines every decomposition of the rank-eight complement and all 128 partitions up to sign interchange. Each resulting bound for a pure edge can be converted to a floor on every edge by truncating its hyperbolic tangent to \(21/100\), since every shorter edge is pure. [Spherical Gram enclosures](compact_distances.py)
