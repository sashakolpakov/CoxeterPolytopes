# Transport to the singleton's opposite wall

Use the full joint endpoint model with its [finite reciprocal radius](compact_diameter_reciprocal.md). Keep all four ordered cases through the same uniformly oriented endpoint measure. For old normalized endpoint normals, let \(Z_{ij}=-r n_i\cdot e_j\) and \(A_{ik}=n_i\cdot n_k\). A remote wall distinct from both old walls gives \(Z_{ij}Z_{kj}\ge0\). If it equals one of the two, its product is \(r^2 A_{ik}\). Since \(A_{ik}\le0\) for \(i\ne k\), every row pair satisfies \(Z_{ij}Z_{kj}\ge r^2 A_{ik}\). Exchanging endpoints gives the column conditions. These equations involve existing first-wall cross moments for every frame pair.

When \(q\) has type \(E_8+A_1\), denote its singleton outward normal by \(e\). Its actual first opposite wall \(e'\) is perpendicular to the large component by the [pure singleton comparison](compact_small_side.md#a-singleton-beside-rank-eight-or-nine). It is a property of the fixed edge and holds at the limiting diameter endpoint. The two unit outward normals lie in the Lorentz plane spanned by \(q,e\). Let \(L\) be this edge length, \(T=\tanh L\), \(H=\operatorname{sech}L\), and \(W=\tanh(L/2)\). Resolving the unit wall and its actual edge endpoint gives
\[
 H e'=Tq-e,\qquad H q'=q-Te .
\]
In particular \(T^2+H^2=1\) and \(W(1+H)=T\). The same actual edge supplies the parent first moments of \(T,W,(1-H)/2,T^2\), and \( (T-TH)/4 = W^3/(1+W^2)^2 \), using the [edge moment definitions](compact_distances.md).

Use \(g=-r p\cdot e\) and write \(z_i=Z_{i8}\) for the singleton column in zero-based flow order. Set
\[
 P_i=T f_i-z_i=-rH\,n_i\cdot e',\quad F_i=f_i-Tz_i=-rH\,q'\cdot n_i,\quad
 G=T-g=-rH\,p\cdot e',\quad V=rH,\quad K=1-Tg=-rH\,p\cdot q'.
\]
The actual distance belongs to \(1\le\cosh d(p,q')\le\cosh\Delta\), so \(V\le K\le H\). Containment and the projection of \(q'\) onto \(p^\perp\) give \(0\le F_i\le K\) and \(G\ge0\). The normalized cross product of a unit normal at \(p\) and one at \(q'\) has absolute value at most \(\cosh d(p,q')\). Thus \(-V\le P_i\le H\). The value is \(-V\) for a shared wall and otherwise zero or at least \(V/2\). It follows that \(P_i(P_i-V/2)\), \(P_iF_i\) and \(P_iG\) are nonnegative. The two pointwise Lorentz identities are
\[
 P_i^2-F_i^2=(Hz_i)^2-(Hf_i)^2,\qquad K^2-G^2=H^2-(Hg)^2 .
\]

The new wall is perpendicular to every large-component normal \(e_j\) at \(q\). Consequently \(P_i Z_{ij}\ge0\) for each large-component column: if \(n_i\) equals either facet the other cross entry vanishes. The preceding old-wall argument also gives \(P_i P_k\ge A_{ik}V^2\) for \(i\ne k\). Among all old facets \(n_i\), the product \(z_i P_i\) can be negative only at \(n_i=e\) or \(n_i=e'\). In either case the two hyperbolic-plane formulas give exactly \(-r^2\). Each \(z_iP_i\ge-r^2\); each subset sum is at least \(-2r^2\).

Both \(q\) and \(q'\) have the same complete \(E_8\) wall set. The [exterior-wall displacement estimate](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8) gives squared projection \(K_8\ge(3+\sqrt5)/2=\varphi^2\) for every exterior wall contacting this component. At either endpoint \(v\), whose remaining normal is orthogonal to \(E_8\), the tangent projection of such a unit wall \(w\) has square \(1+(v\cdot w)^2\ge K_8\). Therefore its unnormalized height \(u=-v\cdot w\) is at least \(\sqrt{\varphi}>5/4\), using \(\varphi^2-1=\varphi>25/16\). An incident facet has height zero. Among external facets a wall with zero contacts to \(E_8\) is unique and equals the singleton's actual mate, by the [two-dimensional Lorentz-plane argument](compact_diameter_pair.md#heights-of-external-walls). For each subset of the old \(p\)-facets, this gives
\[
\sum_i\big(f_i^2-\tfrac54r f_i\big)+\tfrac{25}{64}r^2\ \ge 0,\qquad
\sum_i\big(F_i^2-\tfrac54V F_i\big)+\tfrac{25}{64}V^2\ \ge 0 .
\]
Indeed each ordinary term is nonnegative and even the one possible exception is at least minus the square-completion allowance. These strengthen the original endpoint height gaps. All their original rows are retained.

The extension takes joint moments on each displayed support, keeping the original joint endpoint submatrices as entries of the new moment matrices. For a mixed frame pair the singleton endpoint contributes with weight one half to the parent's edge moments. For two \(E_8+A_1\) endpoints its randomly chosen oriented endpoint has the same marginal law as its reverse, so one copy of the formulas represents both directions. The \(D_9\)-only pair retains the original-wall sign constraints.

The nonvacuous H8 control uses the actual adjacent vertices 11 and 12. They share seven walls perpendicular to both singleton normals 9 and 10. For each anchor 32 or 33, take the farther of 11 and 12 as \(q\) and the other as \(q'\). Their measured distances give the required comparison at those anchors. The control evaluates the square-root normalizations in their finite real algebraic extension, checks the transported normals and squared heights against the stored Lorentz coordinates, and tests the generated local rows and every entry of the rank-one moment blocks. It identifies the anchor's full simply laced \(E_8\) by its arm lengths, and tests there the nonzero remote-wall heights, the shared-wall zeros, the subset sums and the exchanged wall. Vertices 11 and 12 supply a local singleton-edge control; no \(E_8\) incidence type or chamber diameter is assumed at those vertices.
