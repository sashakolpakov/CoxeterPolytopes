# A complete compact singleton three-face inside one transverse tube in dimension nine

There is a \(D_6+3A_1\) vertex with three actual finite singleton neighbours, all higher vertices of their compact three-face, and a single line through two contained finite points for which the original vertex is farthest on that face. In this example the other six directions remain unbounded. It shows why testing only those three edges and their compulsory face vertices cannot exclude every allocation of the two endpoint directions.

## Thirteen walls and ten vertices

Take a unit future vector \(v\) in Lorentz signature \((9,1)\). Its positive tangent space contains the nine incident unit normals \(n_0,\ldots,n_8\), with the old \(D_6\) tree \(01,12,23,34,35\); the last three old walls are isolated. Write \(d_i=-n_i\) for \(i=6,7,8\). Choose
\[
  s_6^2=\sqrt2/4,\qquad s_7^2=s_8^2=\sqrt2/2,\qquad
  c_i=\sqrt{1+s_i^2},\quad t_i=s_i/c_i,\quad w_i=s_i v+c_i d_i .
\]
Put \(x_*=\sum t_i d_i,\ \delta=\|x_*\|^2-1>0,\ w_*=(v+x_*)/\sqrt\delta\). Add the four mirrors \(w_6,w_7,w_8,w_*\). The checker verifies all 78 off-diagonal Gram entries. The three new walls \(w_i\) have mutual Coxeter orders \(3,3,4\); their own opposite old walls are ultraparallel. The polar wall is perpendicular to all three \(w_i\) and to the old \(D_6\). Its other three Gram products are \(-t_i/\sqrt\delta<-1\). The formulas give unit Lorentz norm to each new wall. These mirrors were also used in the [eighteen-wall configuration](compact_eighteen_wall_d6_face.md).

In the Klein chart \(v+x\) the common \(D_6\) face is exactly the octant box \(0\le x_i\le t_i\) cut by \(x\cdot x_*\le1\). All proper box corners have \(\|x\|^2=x\cdot x_*<1\); the far corner alone violates the polar inequality. On the three edges incident to that corner the new vertex has \(x_i=t_i-\delta/t_i>0\) on its changed axis and \(x_j=t_j\) otherwise. Its squared norm is \(1-\delta+\delta^2/t_i^2<1\). This lists all ten vertices and their nine independent active walls, including the old six \(D_6\) walls. The three corners with exactly one positive coordinate are true first neighbours of \(v\) in the full intersection. Every new facet is realized at one of these finite vertices. The old facets are realized at \(v\).

## Two finite endpoints inside every wall

Fix any \(0<r\le10^{-8}\); \(r=10^{-8}\) gives one explicit pair. Put \(a=(1+r)/2,\ t=(1-r)/2,\ \gamma=r(1-r),\ \alpha=4/5\).
On the singleton subspace let \(e_s=\alpha x_*\). Let \(C\) be the inverse \(D_6\) Gram and \(b=(1,1,1,1,100,1)\), \(N=b^TCb\). Define the inward tangent unit direction
\[
 e=e_s-\sqrt{1-\|e_s\|^2}\, \sum_{i<6} (Cb)_i n_i/\sqrt N .
\]
The tangents \(u=(n_0-n_2)/\sqrt2\) and \(w=(n_0+n_2-2n_5)/\sqrt6\) are orthonormal and perpendicular to \(e\), since \(0,2,5\) are pairwise orthogonal and have equal direct \(e\)-heights. Set
\[
 rp=av+te+\sqrt\gamma\,u,\qquad rq=av+te+\sqrt\gamma\,w .
\]
Since \(t^2=a^2-r\) and \(t^2+\gamma=a^2-r^2\), these give unit future \(p,q\) with \(p\cdot q=-1/r\). Every signed noise projection on an old unit wall has absolute value at most \(\sqrt\gamma\). The common inward height on each old \(D_6\) wall before division by \(r\) is \(t\sqrt{1-\|e_s\|^2}b_i/\sqrt N>\sqrt\gamma\) over the whole interval. The old singleton wall products are strictly negative directly. For either endpoint the product times \(r\) with \(w_i\) is \(s_i(-a+t\alpha)<0\); its product with \(w_*\) times \(r\sqrt\delta\) is \(-a+t\alpha\|x_*\|^2<0\). Thus \(p,q\) are distinct interior points of all 13 indicated halfspaces.

## One comparison line on the whole face

For \(x\) in the singleton span the two unnormalized scaled endpoint projections onto \(x\) coincide, both equal to \(t\alpha\, x_*\cdot x\). Writing \(z=(t/a)\alpha\,x_*\cdot x\), expansion of the projection orthogonal to \(\operatorname{span}(p,q)\) shows \(v+x\), after unit normalization, is closer to that line than \(v\) exactly when
\[
 1-\|x\|^2-(1-z)^2>0 .
\]
At a nonzero box vertex \(x_*\cdot x=\|x\|^2=n\); its margin is \(n[2\alpha(t/a)-1-\alpha^2(t/a)^2 n]\). At a polar vertex \(x_*\cdot x=1\); its margin is \(1-n-(1-\alpha t/a)^2\). The checker encloses the three exact \(t_i^2\) and the ten squared norms with rational intervals and uses the single lower bound \(t/a\ge(1-10^{-8})/(1+10^{-8})\). All nine nonzero vertices have strictly positive margins. Every face point is no farther from the line than its farthest vertex, by convexity of the norm of the orthogonal projection along normalized geodesic segments.

The same endpoints pass one necessary \(D_6\) fork test. On the outgoing old tip 4, both noise projections vanish. Its true two-end squared edge cap is \(4z_4/(1+z_4)^2\), with
\[
 z_4=(t/a)^2(1-\alpha^2\|x_*\|^2)(Cb)_4^2/(C_{44}N).
\]
The exact lower bound exceeds \(25/36>2/3\). Thus the common-fork comparison alone does not force the impossible shared closing wall on all four old fork axes. The checker makes no choice of an additional \(D_6\) closing mirror. The points \(p,q\) are interior comparison points, not diameter vertices of a compact nine-dimensional chamber. Along each old \(D_6\) ray the defining halfspaces permit escape to infinity. [Exact checker](../../scripts/check_compact_positive_singleton_face_line.py)
