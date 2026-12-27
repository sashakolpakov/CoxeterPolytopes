# A circuit of original wall normals at a compact missing face

Let \(N\) consist of the outward unit normals of the **whole** compact hyperbolic Coxeter \(d\)-polytope, let \(J\) denote the Lorentz form, and put \(G=N^{\mathsf T}JN\). The normals span \(\mathbb R^{d,1}\), so \(\ker G=\ker N\). Let \(S\) be a minimal empty intersection of facets with nonempty complement \(T\). Then a circuit of the column configuration has negative side exactly \(S\) and a positive side \(U\subseteq T\). In particular,

\[
 \sum_{s\in S}a_s n_s=\sum_{u\in U}b_u n_u=v,
 \qquad a_s,b_u>0,\qquad |S|+|U|\le d+2.
\]

To see this, take a matrix \(B\) with columns spanning \(\ker N\). The full-chamber Gale criterion would require a vector \(y_T>0\) with \(B_T^{\mathsf T}y_T=0\) for \(S\) to be a face. In its absence, the subspace form of Stiemke’s alternative gives a vector \(z=Bc\) with \(z_T\ge0\) and some \(z_t>0\). Decompose \(z\) into support-minimal kernel vectors conforming to its signs. At least one summand is positive at \(t\), and its negative support \(A\) lies in \(S\). A strict interior point pairs negatively with every wall normal, so \(A\) is nonempty. If \(A\subsetneq S\), simplicity and minimality give a point on exactly the walls of \(A\). Its pairing with the negative side of this relation is zero and its pairing with the positive side is strictly negative. Thus \(A=S\). A minimally dependent set has at most \(\operatorname{rank}N+1=d+2\) columns. [Full homogeneous Gale criterion](compact_mcleod_constraints.md#the-face-predicate-for-any-facet-count) · [Conformal circuit decomposition](https://arxiv.org/abs/1512.00267)

The Gram matrix on \(S\) is nonsingular and Lannér. From the representation on \(U\) and acuteness we have \(\langle v,n_s\rangle\le0\) for every \(s\in S\). They cannot all vanish, since that would give \(G_S a=0\). Consequently \(v^2=\sum_s a_s\langle v,n_s\rangle<0\). Pairing with an interior point shows that \(v\) is future timelike. Its representation on \(S\) supplies the half-space inequalities at the remaining walls. Normalizing \(v\) gives a point of the original chamber. In particular \(|U|\ge2\). For the whole-facet missing face of a simplex the complement is empty, so the positive Gale alternative above does not apply. [McLeod, Proposition 2.2](https://arxiv.org/html/2608.02894v2#S2)

Let \(K\) be a connected spherical diagram of other walls perpendicular to every member of \(S\). For \(j\in K\setminus U\), the equality \(0=\langle v,n_j\rangle=\sum_{u\in U} b_u\langle n_u,n_j\rangle\) forces each term to vanish. By connectedness, either \(K\subseteq U\), or every member of \(U\) is perpendicular to \(K\).

## The singleton at \(E_8+A_1\)

Here \(K=E_8\). Let \(S\) consist of the old singleton and the pure disjoint wall at the other end of the edge cut out by \(K\). Every original wall outside \(K\) perpendicular to \(K\) cuts that edge, since its union with \(K\) is spherical. The only such walls are its two end walls. Thus \(U\) contains \(K\). It must also contain a further wall because \(v\) is timelike, and \(|U|\le9\). [Singleton edge and opposite wall](compact_e8_opening_rows.md)

In fact every wall \(u\notin K\cup S\) supplies such a circuit, including the old vertex’s closers along its eight \(E_8\) axes. Write \(g_{Au}=(\langle n_i,n_u\rangle)_{i\in A}\). Both \(g_{Ku}\) and \(g_{Su}\) are nonpositive. The former is nonzero by the edge argument. If \(g_{Su}=0\), then \(n_u\in\operatorname{span}K\). Its coefficients \(G_K^{-1}g_{Ku}\le0\) contradict pairing with an interior point. The inverse of the irreducible spherical Gram \(G_K\) is entrywise positive. The two disjoint unit walls have Gram \(G_S=\left(\begin{smallmatrix}1&-h\\-h&1\end{smallmatrix}\right)\), \(h>1\), with entrywise negative inverse. Hence the basis expansion gives

\[
 N_S G_S^{-1}g_{Su}=n_u+N_K(-G_K^{-1}g_{Ku}),
\]

and all coefficients on both sides are positive. The basis \(K\cup S\) has ten independent members, so this is a circuit.

## The first two edges at \(D_9\)

Use the long tip \(n_1\), its neighbor \(n_2\), and \(K=\{n_3,\ldots,n_9\}\) of type \(D_7\). The marked vertex is \(q=(n_1,n_2,K)\). Write \(w_i\) for the opposite facet across the edge releasing \(n_i\). The first opposite \(w_1\) is perpendicular to \(\{n_2\}\cup K\) and disjoint from \(n_1\). The opposite vertex on the first edge is \(q'=(w_1,n_2,K)\). Put \(S=\{n_1,w_1\}\). [First-opening restrictions](compact_d9_opening_rows.md) · [Retained edge and its endpoints](compact_walls/joint_returns.md#a-disjoint-opening-at-the-long-tip-of-d_9)

The face \(F\) retained by \(K\) is a compact polygon in the Lorentz three-space \(K^\perp\). Every wall perpendicular to \(K\) outside \(K\) cuts a side, by positive definiteness of the augmented diagram. Each side comes from a unique additional ambient wall by simplicity. Suppose \(U\perp K\). The whole circuit lies in that three-space, so it has at most four members, and timelikeness forces \(|U|=2\). Positively rescale the side normals by the reciprocals of their inward support heights at a point in the interior of \(F\). In that point’s Klein chart the spatial parts are the vertices of the polar polygon, in cyclic order. The relation becomes two convex combinations with strictly positive coefficients after normalization, so the chord on \(S\) and the chord on \(U\) cross in their interiors. The two pairs must alternate. But the side \(n_2\) runs from \(q\) to \(q'\), so one open boundary interval of the polar from \(n_1\) to \(w_1\) contains only \(n_2\). This is impossible because \(\langle n_2,n_3\rangle=-1/2\). Hence every such circuit contains all of \(K\) and one or two more walls on its positive side.

There is a circuit with **both remaining walls already marked**. The side \(n_1\) runs from \(q\) to the vertex \((n_1,w_2,K)\). Since \(n_1\) and \(w_1\) are disjoint, \(w_2\) lies on the complementary open boundary interval. The chords \((n_1,w_1)\) and \((n_2,w_2)\) therefore cross in the polar. Project the original normals of these four walls onto \(K^\perp\) for this calculation. Undoing the positive normalizations of the polar gives \(a n_1+b w_1=c\,\mathrm{proj}_{K^\perp} n_2+e\,\mathrm{proj}_{K^\perp}w_2\) with \(a,b,c,e>0\). In the original Lorentz space this reads

\[
 a n_1+b w_1=c n_2+e w_2+N_K\eta,
 \qquad \eta=-G_K^{-1}(c g_{K,n_2}+e g_{K,w_2})>0.
\]

Strict positivity of every component of \(\eta\) uses the irreducible \(D_7\) inverse and the bond joining \(n_2\) to \(n_3\). Any three of the four distinct polar vertices are affinely independent. Thus the original eleven columns have rank ten with a unique dependence up to scale, and its full support proves minimality. This argument uses only the polygon’s original bounding walls and its cyclic order. Its intrinsic angles can be arbitrary.

Let \(I=K\cup S\) and \(H_{ij}=G_{ij}-g_{Ii}^{\mathsf T}G_I^{-1}g_{Ij}\). The span of \(I\) has signature \((8,1)\), with a one-dimensional spacelike orthogonal complement. In a circuit involving just one further positive wall \(u\), \(H_{uu}=0\). For two walls \(u,v\), both residuals are nonzero by minimality and have opposite signs because their positive linear combination vanishes. Thus \(H_{uu},H_{vv}>0\), \(H_{uv}<0\), and \(H_{uv}^2=H_{uu}H_{vv}\). In particular \(H_{n_2,w_2}<0\) on the marked circuit. Write \(h=-\langle n_1,w_1\rangle>1\), \(\gamma=-\langle n_2,w_2\rangle\), \(a'=-\langle n_1,w_2\rangle\), \(b'=-\langle w_1,w_2\rangle\), \(\delta=-g_{K,w_2}\). The block inverse of \(G_I=G_K\oplus G_S\) then gives

\[
     a'+h b'<(h^2-1)\big(2\gamma+(G_K^{-1}\delta)_{n_3}\big).
\]

## Encoding the conditions

For a general finite chamber use the actual facet registry. For each marked minimal nonface select an unordered support of up to \(d+2-|S|\) other distinct original facets. Record their existing identities, including coincidences with walls in other marked supports. The selected set may include walls outside the diameter frames. On each support take a signed coefficient vector \(c\), negative on \(S\), positive on \(U\), with \(\sum_{S\cup U}|c_i|=1\). Require \(G_{S\cup U}c=0\). These rows suffice for dependence of the actual normals since their span contains a timelike vector from the indefinite \(S\) block and thus is nondegenerate. To impose circuit minimality exactly on a realizable Gram, require rank \(|S|+|U|-1\) and full support of \(c\). The Boolean part records the same facet identities, missing faces and shared labels wherever a wall reappears. The metric part uses the original wall Gram entries, or their common positive rescaling on one observation. Equations involving products lift to joint moments of these entries and coefficients on that same support. Strict support signs can be relaxed to weak signs in necessary convex constraints. No common upper bound on wall distances or total facet count enters the lift.

At the two surviving vertex types the explicit circuits above avoid a search for the extra witnesses. In particular the closed form of the \(D_9\) Schur inequality can be integrated using the marked \(n_1,n_2,K,w_1,w_2\) products from one observation. The [polygon return comparison](compact_d7_polygon_return.md) treats the stronger metric and transition conditions on its remaining sides. Any use of it in a reduced SDP requires verifying its relation to the existing Gram identities and moments and testing the whole registered input. The circuit argument by itself does not exclude the vertex type.
