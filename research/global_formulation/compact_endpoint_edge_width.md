# Common transverse radius along every diameter endpoint edge

Use either of the two uniformly selected diameter endpoints \(p\), the other endpoint \(q\), \(r=\operatorname{sech}d(p,q)\), \(h=rq-p\), \(u=r^2\), and \(W=(1-u)\sinh^2 R\) for the common maximum distance from their complete line. In the notation of the fixed-nine endpoint lift let \(d_i\) be the inward unit tangent to edge \(i\), \(X_i=h\cdot d_i\), \(s_i=\tanh^2L_i\). Put \(Z_i=1-u-X_i^2\). It is the squared length of the component of \(h\) normal to \(d_i\). It is nonnegative. The other endpoint of edge \(i\) has tangent spatial component \(d_i\sqrt{s_i/(1-s_i)}\) at \(p\). Its distance from the diameter line gives the pointwise comparison
\[
                     (1-s_i)W\ge s_i Z_i .
\]
Thus the same \(W\), the same \(h\) and the actual edge length must work on all nine rays of either endpoint type. An all-label lower floor \(a_i\le s_i\) yields the two linear-in-products consequences
\[
 (1-s_i)W\ge a_i Z_i,\qquad
 (1-s_i)W\ge s_i(1-u)-X_i^2.
\]
The second uses \(s_i X_i^2\le X_i^2\). For the \(D_9\) component use \(a_0=1/2\) at the first edge and \(a_i=(1+\rho_i^2/\varphi)/\varphi\) at the other edges rounded down, where \(\rho_i=d_0\cdot d_i\). For \(E_8+A_1\), \(s_i\ge1/\varphi\) at the eight component edges, and \(s_i>1/26^2\) at the singleton. [D9 edge bounds](compact_d9_retained.md) · [E8 and singleton bounds](compact_e8_bounded_star.md)

## A second comparison independent of the second closer

At every \(D_9\) endpoint, the second edge contains the point at hyperbolic tangent \(1/(\sqrt2\,\tanh L_0)\). This uses the acute inequality \(\tanh L_0\tanh L_1\ge1/\sqrt2\) and includes the dotted and finite second openings. Its squared spatial length at \(p\) is \(1/(2s_0-1)\), where \(1/2<s_0\le79/128\). Its distance from the same line gives
\[
                            (2s_0-1)W\ge Z_1 .
\]
This comparison also applies when the second and third edges have distinct closing walls. [Compulsory two-face](compact_d9_compulsory_face_probe.md)

## Moment encoding

For each endpoint type \(F\) and each labelled ray split its three-by-three conditional moment matrix \(B_F=\int_F tt^\top\) with \(t=(1,u,W)\) into \(B_{Fi}=\int_F s_i tt^\top\) and \(B_F-B_{Fi}\). Fix the upper-left entry of \(B_{Fi}\) to the retained time square of this ray, and require both matrices positive semidefinite. One can also impose \(B_{Fi}-a_i B_F\succeq0\). All entries of \(\int_F X_i^2\) are linear combinations of the given squared height moments, since \(X_i=(C f)_i/\sqrt{C_{ii}}\) with \(C\) the inverse finite Gram. The three displayed comparisons are integrated in these same coordinates; e.g. the last uses \(2(B_{F0})_{13}-(B_F)_{13}\) on the left. Take the type-conditioned diagonal entries of both endpoint cells with their original orientation weights. A mixed cell contributes one half to each occurring type. Thus the rows use exactly the marginals matched to the marked endpoint flow. The same split applies to repeated closers, arbitrarily many original walls and any marking of the transverse vertex. Existing features and constraints can all be retained.

At a supplied solution with \(u\) and \(W\) constant, each split is forced by its upper-left entry. Writing \(\mu_F\) for the type mass, \(S_i=\int_F s_i\), \(K_i=\int_F X_i^2\), the new necessary conditions are
\[
 W(\mu_F-S_i)\ge a_i\big((1-u)\mu_F-K_i\big),\qquad
 W(\mu_F-S_i)\ge(1-u)S_i-K_i,\qquad
 W(2S_0-\mu_{D_9})\ge(1-u)\mu_{D_9}-K_1 .
\]
The last applies only to \(D_9\). These tests can be priced against the original trained endpoint data while varying the transverse radius. The resulting lower threshold is specific to those endpoint moments.
