# Three actual neighbouring vertices in a twelve-wall configuration

Use the endpoint distances and central \(D_6\) weight of the [three-singleton repair](compact_transverse_singleton_triple.md), with \(r=1/10000, a=b=(1+r)/2,t=(1-r)/2\) and \(\gamma=\sqrt{r(1-r)}\). In the three singleton coordinates use the orthonormal columns
\[
 o_0=(47,60,60)/97,\qquad o_1=(-60,72,-25)/97,\qquad o_2=(-60,-25,72)/97.
\]
Both endpoints have common singleton component \((7t/11)o_0\). Give them signed independent fluctuations of size \(\gamma\) on distinct columns \(o_1,o_2\), with uniform exchange of these columns. Their common marked height on the central \(D_6\) wall is \(3t/11\). Its inverse-Gram column is \((2,4,6,8,4,4)^T\). Hence the squared length of the common tangent component is \((7t/11)^2+8(3t/11)^2=t^2\). All eight choices realize both tangent squared norms \(a^2-r^2\) and the mutual scalar product \(a^2-r\) exactly. With incident unit normals \(\nu_i\) at the mark one may reconstruct \(p=(av-\sum X_i\nu_i)/r\) and \(q=(av-\sum Y_i\nu_i)/r\). In particular both are future unit points and \(-p\cdot q=1/r\).

Let \(d_i=-\nu_i\) on the three singleton axes \(i=6,7,8\), where the \(d_i\) are mutually orthogonal. Take
\[
 s_6=2^{-3/4},\qquad s_7=s_8=2^{-1/4},\qquad c_i=\sqrt{1+s_i^2},\qquad
 w_i=s_i v+c_i d_i,\qquad v_i=c_i v+s_i d_i.
\]
Add the three halfspaces with outward unit normals \(w_i\) to all nine halfspaces at \(v\). Each \(w_i\) has scalar product \(-c_i<-1\) with the released wall and is perpendicular to each of the other eight. The three mutual products of new normals are \(-1/2,-1/2,-1/\sqrt2\), yielding Coxeter orders \(3,3,4\).

These inequalities enclose \(v\) and all three candidate neighbours. At \(v_i\) the eight retained old walls and \(w_i\) have zero scalar product and independent tangent normals, giving an actual simple vertex. Its released old wall has product \(-s_i<0\), and the other new walls have products \(-c_i s_j<0\). On \(v\cosh z+d_i\sinh z\) the sole new wall becoming tight is \(w_i\), at \(z=\operatorname{arsinh}(s_i)\). Thus these are simultaneously three genuine edges of the very same twelve-halfspace intersection. The signs of all 48 vertex-halfspace pairs follow from the formulas. All twelve inequalities also hold at both diameter data points in every atom. For \(w_i\) these are exactly \(X_i/a\le s_i/c_i\) and \(Y_i/a\le s_i/c_i\); the original wall heights are nonnegative by construction.

Each neighbour obeys the transverse maximum comparison against \(v\) for its actual edge length. The checker bounds \(\gamma\), \(\sqrt2\), the two endpoint heights, and their maximality cap using outward rational enclosures in each of the 24 instances. It also verifies both endpoint distances to every new neighbour are smaller than the selected diameter. Thus these particular line comparisons and halfspace conditions can hold together. The six outgoing rays in the \(D_6\) directions have no closing wall among these twelve mirrors. Any such direction is perpendicular to all three singleton directions, stays in all the old walls' halfspaces, and has \(w_i\cdot(v\cosh z+d\sinh z)=-s_i\cosh z<0\). The partial configuration is unbounded. Its two endpoint data points need not be vertices of this twelve-wall intersection.

The degree-two moments are rational because the signs cancel terms linear in \(\gamma\). The [point and geometry checker](../../scripts/check_compact_three_singleton_walls.py) compares the signed-atom moments against their formula, leaves the parent endpoint data intact, and tests every equation and cone in the full registered dimension-nine model separately from the twelve-wall calculation.
