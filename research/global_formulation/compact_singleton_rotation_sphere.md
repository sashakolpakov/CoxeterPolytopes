# A common H9 obstruction across the entire singleton rotation sphere

Let \(v\) be a vertex farthest from the line through diameter endpoints \(p,q\) in a compact chamber in dimension nine. Keep the [transverse comparison's](compact_transverse_neighbour_cut.md) definitions \(a,b,r,G,X,Y\); put \(S=X+Y\) and \(C=G^{-1}\). Write \(r_*=1/10000,\ a_*=(1+r_*)/2,\ t_*=(1-r_*)/2,\epsilon=10^{-10}\). With \(G^*\) the numbered Gram of \(D_6+3A_1\) with bonds \(01,12,23,34,35\), consider
\[
 B=100\sum_{i<j}(G_{ij}-G^*_{ij})^2+
 \epsilon^{-2}[(a-a_*)^2+(b-a_*)^2+(r-r_*)^2]+
 \left(\frac{S_0-.55}{.006}\right)^2+
 \left(\frac{S_3-2t_*(24/11)}{.002}\right)^2.
\]
Then \(B\ge1\). The integrated inequality \(E[B]\ge E[1]\) uses existing moments in each diameter cell. It contains no singleton height, orientation, covariance or signs. In particular all probability mixtures over singleton orientations at fixed protected first and second moments have the same price.

## Uniform estimates

Suppose \(B<1\). All Gram entries are exactly those of \(G^*\) by the Coxeter gaps. The six old \(D_6\) directions are numbered \(0,\ldots,5\); the three old singleton axes are \(6,7,8\). In the rest of the proof \(i,j,k\) range over those last three unless stated otherwise. Write \(R\) for an upper bound on \(\sum S_i^2\). Let \(a_\pm=a_*\pm\epsilon,\ r_\pm=r_*\pm\epsilon\). The exact two-endpoint Gram identities and Cauchy–Schwarz in the \(D_6\) Gram give
\[
 \sum S_i^2\le R=(2a_+)^2-2r_-^2-2r_--[2t_*(24/11)-.002]^2/8<.407 .
\]
Indeed the squared norm of the \(D_6\) component is at least \(S_3^2/C_{33}=S_3^2/8\). The squared endpoint difference in all nine tangent directions is at most \(J=(2\epsilon)^2+2r_+-2r_-^2\).

For a real edge let \(\tau_i=\tanh L_i,\ x_i=\sinh L_i\). Put \(A=2a_-^2-2r_+a_+^2-(1+r_+)J/2,\ D=(1-r_+)/2\). If \(y\) is the summed projection on its unit tangent, then
\[
 \tau_i\le T(y)=2a_+y/(A+Dy^2),\qquad
 x_i\le X(y)=T(y)/\sqrt{1-T(y)^2}.
\]
On singleton axes \(y=S_i\); on old node 0 it is \(S_0/\sqrt2\). The functions increase on all intervals used. On singletons, \(g_i=S_i/(a+b)\) satisfies \(g_i/\tau_i\ge U(S_i)=(A+DS_i^2)/(4a_+^2)\). The distinct-owner and cap derivations are in the [crossing argument](compact_unified_singleton_owners.md). Specifically at least one of any pair of edges has \(\tau\ge.21\) by the [short-edge theorem](compact_short_edge_matching.md); since \(T(.1)<.21\) and \(U(0)+U(.1)>1\), two singletons cannot share their closing wall.

Write an owner of singleton \(i\) as \(W_i=h_i v+z_i\), \(c_{ia}=-n_a\cdot W_i\), \(P_i=c_{i,-i}^{T}C_{-i,-i}c_{i,-i}<1\). Unit norm and its incident edge give
\[
 h_i=x_i\sqrt{1-P_i},\qquad c_{ii}=h_i/\tau_i,\qquad c_{ii}^2=(1-P_i)(1+x_i^2).
\]
If another singleton \(j\) has nonzero contact with \(W_i\), its distinct owner and nonpositive wall product give \(h_i\ge c_{ij}/\tau_j\). The halfspaces containing both diameter endpoints give \(\sum_{a\ne i}c_{ia}S_a/(a+b)\le h_i(1-g_i/\tau_i)\).

First every \(S_i>1/4\). Otherwise \(x_i\le X(1/4)\). For any \(D_6\) attachment the inverse diagonals \((2,4,6,8,3,3)\), nonnegative inverse entries, and \(P_i<1\) leave one simple attachment at 0,4 or 5. Only the attachment at node 0 leaves room for one further simple singleton bond. Hence \(P_i=1/2\) or \(3/4\). In the former case \(1/2<c_{ii}^2<.65<\cos^2(\pi/5)\); in the latter \(1/4<c_{ii}^2<1/2\). Both spectral gaps are impossible. Any nonzero retained singleton contact would force \(h_i>1/2\) whereas \(h_i\le X(1/4)\sqrt{3/4}<1/2\). Thus \(W_i\) is pure. The [pure collar](compact_short_edge_collar.md) requires \(x_i x_0\ge1/2\) with old axis 0, contradicted by \(X(1/4)X(.556/\sqrt2)<1/2\).

Now \(S_i\le u=\sqrt{R-2(1/4)^2}\). A \(D_6\) tip 4 or 5 would give \(P_i\ge3/4\), and \(2C_{lj}\ge C_{3j}\) on those two rows gives cost at least \(S_3/(8a_+)\). A node 0 attachment together with another singleton contact gives \(P_i\ge3/4\) and cost at least \((S_0+1/4)/(4a_+)\). Both exceed \(X(u)(1-U(1/4))/2\). The only remaining \(D_6\) attachment is a single simple bond to old 0.

For any \(S_i\in[l,h]\) in a uniform cover of \([1/4,u]\), use
\[
 S_j\le\sqrt{R-(1/4)^2-l^2},\qquad
 \min(S_j,S_k)\le\sqrt{(R-l^2)/2}.
\]
The 256 rational slices and upward square-root bounds verify all of
\[
 x_i x_j<11/10,\qquad x_i\tau_j<1,\qquad
 2x_i^2\min(\tau_j,\tau_k)^2<1,\qquad (\sqrt3/2)x_i x_j<1 .
\]
A retained bond \(c_{ij}\ge1/\sqrt2\) would require \(h_i\ge c_{ij}/\tau_j\) and \(h_i\le x_i/\sqrt2\), contradicting the second inequality. Two retained singleton bonds would require \(h_i\ge1/(2\min(\tau_j,\tau_k))\) and \(h_i\le x_i/\sqrt2\), contradicting the third inequality. The three possibilities for each owner are therefore pure, one simple bond to old node 0, or one simple bond to another singleton \(j\). Denote the last choice by an arrow \(i\to j\).

## The two-dimensional and radial comparisons

A compulsory point with singleton Klein vector \(y\) of squared norm \(n_0=.827\) already contradicts the transverse maximum. Put \(P=X_s\cdot y,\ Q=Y_s\cdot y\). Then \(0\le P+Q\le K=\sqrt{R n_0}\) for the nonnegative coordinates used below, and \((P-Q)^2\le J n_0\). The signed increase after normalization is positive, since it is bounded below by
\[
 (2a_-^2-2r_+a_+^2)n_0+(1-r_+)K^2/2-2a_+K-(1+r_+)J n_0/2>0 .
\]
Here \((1-r_+)z^2/2-2a_+z\) decreases through \(z=K\). The same argument bounds the projection at every point of the compact chamber by the maximum over its vertices, by geodesic convexity. Any compulsory singleton vector of larger norm supplies the test point by scaling down along the geodesic from \(v\).

If neither \(i\to j\) nor \(j\to i\), project the two owner normals off the seven retained old walls. Each projection adds a nonnegative combination of retained normals, by inverse positivity. The projections are spacelike and normalize to \(x_i v+\sqrt{1+x_i^2}d_i,\ x_j v+\sqrt{1+x_j^2}d_j\), because cross contact vanishes in this two-dimensional face. Its clipped rectangle contains every nonnegative \(y_i\le\tau_i,\ y_j\le\tau_j\) with \(\tau_i y_i+\tau_j y_j\le1\): the ray is a nonnegative combination of \(v\) and the projected normals and satisfies both known walls by its coordinates. This verifies every additional wall without hypothesizing a face angle. If \(m=x_i x_j\ge1/\sqrt2\), take the diagonal \((\tau_i,\tau_j)\) for \(m\le1\), or divide it by \(\tau_i^2+\tau_j^2\) for \(m>1\). In the former case its squared norm is at least \(2m/(1+m)\), in the latter at least \((1+m)/(2m)\). These follow by inserting \(x_i^2+x_j^2\ge2m\) in \(\tau_i^2+\tau_j^2\), with the inequality direction reversed on opposite sides of one. Both bounds exceed \(n_0\), using \(m<11/10\). Even at \(m=1\) the scaled interior point is timelike. Thus **every pair without an arrow between its axes must have \(x_i x_j<1/\sqrt2\)**.

## Exhausting the directed graphs

If two arrows end at the same old singleton, the two owners have spatial product \(1/4\). Their two heights each exceed \(1/2\), so \(h_i h_j-1/4\) is a strictly positive Coxeter magnitude, hence at least \(1/2\). Consequently \(x_i x_j\ge1\), contrary to the pair test. A node-0 owner paired with another node-0 owner has spatial overlap \(1/2\), so \(x_i x_j\ge1\). When just one has this attachment and no arrow connects the pair, the spatial overlap vanishes and \(h_i h_j\ge1/2\) forces \(x_i x_j\ge1/\sqrt2\). Thus both other axes would have to point to a node-0 owner, already excluded. No owner uses \(D_6\).

Reciprocal arrows are impossible. With \(z=h_i h_j\), their spatial overlap is \((\sqrt{3/4+h_i^2}+\sqrt{3/4+h_j^2})/2\ge\sqrt{3/4+z}\). Hence \(z\ge3/2\) and \(x_i x_j\ge2\). On a one-way arrow the spatial overlap is exactly half of the released contact of its target \(j\). That released contact is \(>1\): a pure owner has \(c_{jj}^2=1+h_j^2\), and one with an outgoing arrow has \(h_j>1/2\), giving \(c_{jj}^2=3/4+h_j^2>1\). Here \(h_i h_j\le(\sqrt3/2)x_i x_j<1\). The Gram magnitude between the two owners is therefore nonnegative and less than \(1/2\), forcing zero and the equality \(h_i=1/(2\tau_j)\).

* With zero arrows all three products must equal \(1/2\) by the pair test and the Coxeter spectrum. The three owners form a forbidden affine triangle.
* With just \(i\to j\), both non-arrow pairs with \(k\) have zero spatial overlap. Their positive height products are \(1/2\) by the pair test. Thus \(h_i=h_j=h\), \(h^2=(1+\sqrt{17})/8\). The three-owner vertex of the [mixed-face calculation](compact_central_singleton_owners.md) has squared norm between \(n_0\) and one and is compulsory.
* Two arrows must form a chain \(i\to j\to k\). The non-arrow pair gives \(h_i h_k=1/2\), hence \(h_k=\tau_j\). Also \(h_j=1/(2\tau_k)\). Since \(k\) is pure and \(j\) has one simple contact,
  \(h_i^2=h_k^2=1/2,\ h_j^2=3/4\) and \((\tau_i^2,\tau_j^2,\tau_k^2)=(2/5,1/2,1/3)\).
  The middle edge forces \(S_j>2/5\) by \(T(2/5)<1/\sqrt2\). The non-arrow diagonal \((\tau_i,\tau_k)\) is compulsory in their two-face and has squared norm \(11/15\). On its plane the available radial squared mass is at most \(R-(2/5)^2\). With these two values in the radial comparison formula the signed increase is again strictly positive.
* Three arrows must form a directed cycle. Its squared heights satisfy \(h_i^2=1/4+3/(16h_j^2)\). The map on the right and its third iterate are strictly decreasing, so the third iterate has at most one positive fixed point. All three squared heights equal \(z=(1+\sqrt{13})/8\). Then \(\tau_i^2=z/(3/4+z)>T(.37)^2\) on all three axes. This contradicts \(R<3(.37)^2\).

All unknown labels and arbitrary extra facets are covered. The result excludes protected neighborhoods of a particular \(D_6\) state at a marked maximum. It does not require that every compact chamber has such a state. [Exact controls and row compiler](compact_singleton_rotation_sphere.py)
