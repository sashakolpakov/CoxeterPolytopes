# A second vertex beyond each marked transverse maximum

In either of the 324-wall Coxeter chambers, consider the sixteen marked vertices at distance \(R=\operatorname{arcosh}(10\,000)\) from the fixed diameter line of its finite vertices. All nine immediate neighbors of each mark are closer to the line. **In every compact Coxeter completion retaining these walls, at each of the sixteen marks a path of two edges ends strictly farther from the line than the mark.** Six of its 70 unfinished outgoing directions after one step have this property in the \(D_9\) chamber, and one of 72 in the \(E_8+A_1\) chamber. These statements require no bound on the number of added facets and are uniform in the permitted rotations at the marked sites. [Source constructions](compact_transverse_closed_stars.md)

A completion retains the given supporting mirrors with their chamber side and uses them as facets. The nine incident mirrors at each marked original vertex have positive definite Gram. The elliptic-subdiagram face criterion therefore retains their vertex and each original first neighbor. Compact Coxeter vertices are simple, so the eight-wall intersection defining an unfinished edge at that neighbor still determines an outgoing edge there. This uses the actual angles between original walls; cutting their halfspaces with arbitrary non-Coxeter hyperplanes would not have the same consequence.

## The length floor imposed by a wall outside the edge

At a finite vertex \(Y\) let \(d\) be a unit outgoing tangent of an edge with compact endpoint \(X=Y\cosh L+d\sinh L\). Its eight retained outward unit normals have positive definite Gram matrix \(G\) and span \(\{Y,d\}^{\perp}\). Let \(W\) be the new outward unit normal at \(X\). Write \(b_k=-W\cdot n_k\ge0\) at the eight retained mirrors. Then
\[
 W=-\sum_k(G^{-1}b)_k\,n_k+c\left(Y\sinh L+d\cosh L\right),\qquad c>0 .
\]
Indeed the spatial projection onto the retained normals is the indicated term; the remaining vector lies in the Lorentz plane of the edge, is perpendicular to \(X\), and points toward increasing edge parameter since \(Y\) satisfies \(W\) strictly. The coefficients \(G^{-1}b\) are nonnegative by inverse positivity of the spherical Gram. Any other old wall \(n\), distinct from \(W\) and the retained walls, has \(n\cdot n_k\le0\) and \(n\cdot W\le0\). Hence \(n\cdot(Y\sinh L+d\cosh L)\le0\). With \(-Y\cdot n>0\) this gives the explicit lower bound
\[
                       \tanh L\ge\frac{d\cdot n}{-Y\cdot n}.
\]
It is valid for every Coxeter attachment of the closing wall. Geometrically the slack to each such wall has nonnegative forward derivative at the second endpoint. The bound can be positive even though the edge ray never meets the old mirror.

There is a useful interpretation independent of an unknown closing wall. For any old wall \(n\) outside the retained support, let \(b'_k=-n\cdot n_k\) and let \(n_\perp=n+\sum_k(G^{-1}b')_k n_k\) be its Lorentz projection onto \(\operatorname{span}(Y,d)\). If \(0<d\cdot n<-Y\cdot n\), the projection is future timelike. The unit point \(X_0=n_\perp/\sqrt{-n_\perp^2}\) lies precisely at the floor parameter, since \(n_\perp=(-Y\cdot n)Y+(d\cdot n)d\). It satisfies every old and added wall inequality. For retained normals this is orthogonality; for \(n\) its unnormalized product is \(n_\perp^2<0\); and for any other wall it follows from the nonnegative coefficients and the pairwise nonpositive Coxeter products. Thus this finite point is compulsory in every acute completion retaining the stated mirrors, regardless of the other walls. The same construction works for any elliptic support whose projection of the competing wall is timelike, in any dimension.

## The upper bound from the original transverse mark

At a source star let \(v\) be its center, \(u_i\) its original outgoing unit tangents, \(K_{ij}=u_i\cdot u_j\), and \(h\) the calibrated unit direction toward the midpoint of the ambient construction. Write \(p_i=h\cdot u_i\), \(t_i=\tanh L_i\) and \(r_i=\sqrt{1-t_i^2}\). The first neighbor and the next tangent that leaves original wall \(j\) are
\[
  Y_i=(v+t_i u_i)/r_i,\qquad
  d_{ij}=(u_j-K_{ij}u_i)/\sqrt{1-K_{ij}^2},\quad j\ne i.
\]
Here the first cap is perpendicular to its retained walls. For example, applying the floor to the old first cap \(n=(t_jv+u_j)/r_j\) gives
\[
                    \tanh L\ \ge\
  \frac{r_i\sqrt{1-K_{ij}^2}}{t_j-t_iK_{ij}} .
\]

In the orthogonal 324-wall placement, project the point on the second edge onto the signed transverse coordinate of the original mark and divide by \(\sinh R\). The resulting coordinate is
\[
 s(L)=\alpha\cosh L-\beta\sinh L,\qquad
 \alpha=\frac{1-\coth R\,t_i p_i}{r_i},\quad
 \beta=\coth R\,\frac{p_j-K_{ij}p_i}{\sqrt{1-K_{ij}^2}} .
\]
The formula uses just the radial coordinate, which is invariant under all local rotations about the radial axis. Each \(0<\alpha<1\). Remaining in the tube of radius \(R\) requires \(s(L)\le1\). With \(m=\tanh(L/2)\) this is \((1+\alpha)m^2-2\beta m+\alpha-1\le0\), giving an explicit upper bound for \(\tanh L\). If \(s(L_0)>1\) at the certified minimum length \(L_0\), then \(s(L)>1\) for all \(L\ge L_0\). This follows from the unique positive root of the quadratic. In fact \(s\) is increasing once it crosses one: its derivative is positive at the crossing and \(s''=s>0\) thereafter.

| Link | First step \(i\) | Wall released on second step \(j\) | Lower bound on \(\tanh L\) | Tube upper bound on \(\tanh L\) | Lower bound on \(s(L)\) |
|---|---:|---:|---:|---:|---:|
| \(D_9\) | 1 | 3 | \(>0.9810\) | \(<0.9727\) | \(>1.1697\) |
| \(D_9\) | 2 | 3 | \(>0.9529\) | \(<0.9058\) | \(>1.3322\) |
| \(D_9\) | 3 | 1 | \(>0.8373\) | \(<0.7068\) | \(>1.2737\) |
| \(D_9\) | 3 | 2 | \(>0.8640\) | \(<0.7099\) | \(>1.3716\) |
| \(D_9\) | 7 | 8 | \(>0.80119\) | \(<0.79985\) | \(>1.0029\) |
| \(D_9\) | 7 | 9 | \(>0.80119\) | \(<0.79985\) | \(>1.0029\) |
| \(E_8+A_1\) | 1 | 9 | \(>0.7640\) | \(<0.6766\) | \(>1.1146\) |

For the last row \(K_{1,9}=0\), since the ninth direction is the isolated \(A_1\). Thus the ninth cap forces \(\tanh L\ge r_1/t_9>0.7640\). At this length the second endpoint already has signed transverse coordinate greater than \(1.1146\sinh R\). Its distance to the original line exceeds \(\operatorname{arsinh}(1.1146\sinh R)\). In all seven rows the first cap numbered \(j\) is sufficient. The checker additionally tests every old wall with positive slack at \(Y_i\). In all other unfinished directions this radial inequality and these length floors are compatible. No existence of a closing Coxeter wall on any of those directions follows just from this comparison. [All 142 bounds](../../results/compact_second_edge_floors_20261226.json) · [Checker](../../scripts/check_compact_second_edge_floors.py) · [Bounded run](../../results/compact_second_edge_floors_run_20261226.json)

## The old endpoint pair must lose the diameter

Place the two source stars at the old axial endpoints of a marked segment of length \(\Delta\), with \(\cosh\Delta=10^{12}\), as in both the 36- and 324-wall constructions. In each star the same compulsory point \(X_0\) from the table has signed axial coordinate divided by \(\sinh(\Delta/2)\) equal to
\[
        -v\cdot X_0-\coth(\Delta/2)\,h\cdot X_0.
\]
Here \(h\cdot X_0\ge0\) since \(X_0\) is in the incident chamber sector, whose positive edge directions all pair positively with \(h\). Since \(\Delta/2>R=\operatorname{arcosh}10\,000\), the ratio is at least its computed value for the transverse stars at radius \(R\). In the two axial stars the signed directions point toward opposite ideal ends. The two mandatory points therefore lie on opposite sides of the original midpoint bisector, each at distance greater than \(\operatorname{arsinh}(\kappa\sinh(\Delta/2))\), where \(\kappa=1.3716\) for \(D_9\) and \(1.1146\) for \(E_8+A_1\). Their connecting geodesic crosses that bisector. In particular every compact completion has
\[
                 \operatorname{diam} P>
              2\operatorname{arsinh}\!\bigl(\kappa\sinh(\Delta/2)\bigr)>\Delta .
\]
This holds even when the orientations on the two sides differ. The same conclusion holds at sufficiently large axial placement radii in the 435-wall construction. Thus the old pair realizes the diameter of the hull of the original finite vertices, but cannot realize the diameter of any compact completion of these mirrors. It remains possible that an unrelated chamber has the same endpoint link types or that the fixed mirrors extend with a larger diameter.

## Tilted sites in the 435-wall construction

The same seven obstructions hold for all sufficiently large placements in the 435-wall gluing, independently of the rotations about each site's tangent. Here let the boost radius be \(R_b\) and \(d_0\) the original unit placement direction, tilted by a fixed angle \(\theta>0\) from the diameter axis. The marked transverse radius has hyperbolic sine \(\sinh R_b\sin\theta\). For any fixed local point \(X\), its signed projection onto \(\Pi_T d_0/\sin\theta\), divided by \(\sinh R_b\sin\theta\), converges to \(-v\cdot X-h\cdot X\). Indeed the boosted radial component has this limit after division by \(\sinh R_b\); the perpendicular contribution stays bounded, uniformly over the possible local rotations.

At \(Y_i\) the limit is strictly below one. At the point on the second ray with \(\tanh L\) equal to the old-cap floor, it is strictly above one in each listed case, as checked using the same \(\alpha,\beta\) with \(\coth R\) replaced by one. At sufficiently large \(R_b\) these strict signs hold already at finite radius. The signed coordinate along the ray still has the form \(A\cosh L+B\sinh L\), hence cannot fall back below one after it first crosses it. This argument evaluates only the fixed floor point before passing to sufficiently large radius; it does not take a limit along endpoints of unbounded unknown length. The original source paths and the far end of every such compact continuation then satisfy the same strict comparison. [Tilted construction](compact_transverse_closed_stars.md#keeping-the-whole-projected-polytope-and-every-column-exchange)

These results force additional, farther vertices in any compact completion of the specified configurations. The line is fixed by the original construction; a completion may acquire a different diameter or a larger transverse maximum. The calculation imposes no restriction on the local edge lengths of an unrelated \(D_9\) or \(E_8+A_1\) star beyond the general length-floor lemma.
