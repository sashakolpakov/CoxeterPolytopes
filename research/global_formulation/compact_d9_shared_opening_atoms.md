# The two possible joint times when the second wall also closes axis three

Use the one-based marked \(D_9\) opening and its [finite-mask classification](compact_d9_opening_rows.md#second-wall-masks). If one physical wall \(w\) closes axes two and three, its old contact column has just \(\gamma=\cos(\pi/m)\) at \(n_2\) and \(1/2\) at \(n_3\), with \(m=4,5\). Indeed the old \(n_1\) is perpendicular to \(w\), the retained \(D_7\) attachment is simple at \(n_3\), and retaining \(n_1,n_2,w\) at the third-axis vertex restricts \(m\). These identities apply for every number of facets.

The unit \(D_9\) Gram inverse has stem entries \(C_{ij}=2\min(i,j)\). At the original vertex, \(D=-1+\beta^\mathsf TC\beta=4\gamma^2+4\gamma+1/2\) is the squared vertex height of \(w\). Its positive slopes on the two unit dual rays are \(A_2=(C\beta)_2/\sqrt{C_{22}}=2\gamma+1\) and \(A_3=(4\gamma+3)/\sqrt6\). The common wall is reached when \(t_i=\tanh L_i=\sqrt{D}/A_i\). Since the second opening is finite, the first and second times obey \(t_1t_2=1/\sqrt2\). In particular
\[
 t_1^2=\frac{(2\gamma+1)^2}{2D},\qquad
 t_3^2=\frac{6D}{(4\gamma+3)^2}.
\]
Writing \(r_i=\sqrt{1-t_i^2}\), the function \(F=(1,t_1,r_1)\otimes(1,t_3,r_3)\) thus has two explicit point values \(F_4,F_5\) on this shared-wall event. For any rational vector \(a\) and rational \(c\le\min((a^\mathsf TF_4)^2,(a^\mathsf TF_5)^2)\), the necessary linear inequality on the *total* joint moment matrix \(G=\mathbb E[FF^\mathsf T]\) is
\[
                 a^\mathsf TGa\ \ge\ c\,m_{\{2,3\}}.
\]
It is invariant under arbitrary reclassification of the conditional angle tables that preserves their total table. The [checker](../../scripts/check_compact_d9_shared_opening_atoms.py) searches for a rational test vector and independently checks the lower coefficient using outward exact intervals for both atoms. It returns the literal linear row and rational slack on the input point. Failure to find a separating vector with the tested finite list of candidates establishes no feasibility conclusion for the full two-atom lift.
