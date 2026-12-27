# A gap on the second edge at a high-order bond

Let \(p,q\) realize the diameter \(\Delta\) of a compact hyperbolic Coxeter nine-polytope. Suppose \(p\) has the marked \(D_9\) frame, with stem numbered from one. Write \(N=n_2\), let \(d\) be its inward unit edge direction and let \(W\) be the wall entering at the other end \(p'\) of that edge. Put

\[
 r=1/\cosh\Delta,\qquad H=rq-p,\qquad x=H\cdot d,
 \qquad w=\tanh(L/2),\qquad L=d(p,p').
\]

The common diameter comparison gives \(x\ge w\), since
\(-rq\cdot p'=\cosh L-x\sinh L=1-(x-w)\sinh L\le1\).
Consider a finite bond \(-N\cdot W=\gamma=\cos(\pi/m)\). **For every \(m\ge71\), the fork attachment is impossible and the long-tip attachment requires \(x-w>1/50\).** This uses the project's seven-dimensional radius estimate. For \(m\ge900\) the diameter comparison on the ridge alone gives both conclusions. The argument allows every number and placement of other walls. [Marked frame and finite attachment classification](compact_walls/joint_returns.md#a-disjoint-opening-at-the-long-tip-of-d_9) · [Seven-dimensional radius estimate](compact_walls/projections.md#full-coverage-at-four-fifths-in-dimension-seven)

## Projection onto the physical ridge

Let \(S=\operatorname{span}(N,W)\), with Gram diagonal one and off-diagonal \(-\gamma\). Its inverse is entrywise nonnegative. For the Lorentz-orthogonal projection \(z=q-\Pi_Sq\), the vector \(-\Pi_Sq\) is a nonnegative combination of \(N,W\), since \(q\) satisfies both wall inequalities. Thus \(z\) is perpendicular to both and satisfies the halfspace of every other wall by acuteness. It is timelike with \(-z^2=1+\|\Pi_Sq\|^2\). It is future pointing since \(q\cdot z=z^2<0\). The normalized point \(z_0=z/\sqrt{-z^2}\) belongs to the compact ridge. In particular \(-q\cdot z_0=\sqrt{-z^2}\le \cosh\Delta\), hence

\[
 \|\Pi_S(rq)\|^2\le 1-r^2<1.
\]

For the sharper bound, the finite rank-two subdiagram for \(m\ge4\) gives a Coxeter ridge by the face descent theorem. The seven-dimensional estimate gives a chamber point \(y\) of that ridge with \(-z_0\cdot y\ge\sqrt5\). Consequently \(-q\cdot y=(-z_0\cdot y)\sqrt{-z^2}\le\cosh\Delta\) and \(\|\Pi_S(rq)\|^2\le1/5-r^2\). [Ridge descent](compact_walls/linear_program.md#descending-two-dimensions) · [Radius input and projection comparison](compact_walls/diameter_walls.md#a-diameter-bound-from-a-visible-distance)

Take \(B=1\) for the first estimate or \(B=1/\sqrt5\) for the second. With \(s=\sqrt{2(1-\gamma)}=2\sin(\pi/(2m))\le\pi/m\), Euclidean Cauchy–Schwarz in \(S\) gives

\[
 0\le-rq\cdot(N+W)\le B s.
\]

## A neighborhood of the entire ridge

Put \(\theta=\pi/m\) and assume \(m>6\). The physical ridge has dimension seven. Indeed, projecting a strictly interior chamber point off \(S\) gives strict inequalities at every other wall, so its normalized projection is interior relative to \(S^\perp\). For an arbitrary other unit wall normal \(T\) let \(a=-T\cdot N,b=-T\cdot W\). The squared length of its projection to \(S\) is

\[
 K=\|\Pi_S T\|^2=(a^2+2\gamma ab+b^2)/\sin^2\theta.
\]

If either contact is positive, it is at least \(1/2\) by the Coxeter spectrum, hence \(K\ge1/(4\sin^2\theta)>1\). Then \(T-\Pi_S T\) is timelike, future pointing because it equals \(T\) plus a nonnegative combination of \(N,W\) and pairs negatively with a strict interior point. Its product with every point of the ridge is strictly negative. Consequently only walls orthogonal to \(S\) can induce its facets. Their unit normals already lie in \(S^\perp\), so their mutual Gram products there equal the original ones. The ridge is compact as a face of the chamber and is a Coxeter seven-polytope.

For any unit ridge point \(y\), choose a unit vector \(v\in S\) with \(v\cdot N,v\cdot W\le0\). Let \(\cosh R=1/(2\sin\theta)\). The point \(Y=y\cosh R+v\sinh R\) belongs to the chamber. Orthogonal walls keep their signs, and for all the others reverse Lorentz Cauchy and Euclidean Cauchy give

\[
 Y\cdot T\le-\sqrt{K-1}\cosh R+\sqrt K\sinh R\le0,
\]

since \(\cosh^2R\le K\). This supplies the same displacement above every point of the compact ridge.

Write \(q=z_0\cosh t+v_q\sinh t\), with \(v_q\in S\) unit when \(t>0\). Choose \(y\) in the ridge such that \(-z_0\cdot y\ge\sqrt5\) by the seven-dimensional radius estimate. Since \(v_q\cdot v\le1\),

\[
 \cosh\Delta\ge-q\cdot Y
 \ge\sqrt5\cosh t\cosh R-\sinh t\sinh R
 >(\sqrt5-1)\cosh t\cosh R.
\]

This also holds when \(t=0\). Thus \(B=\varphi\sin\theta\) bounds \(\|\Pi_S(rq)\|=r\sinh t\), with \(\varphi=(1+\sqrt5)/2=2/(\sqrt5-1)\). In particular \(-rq\cdot(N+W)\le\varphi s^2\), since \(\sin\theta\le s\). [Inherited exact radius coverage for 486 cases](../../results/compact_rad7scope1_20261223.json)

## The two attachments have opposite signs

Let \(u\) be the squared projection of \(W\) onto the span of the eight retained normals at \(p\) and \(k=\sqrt{1-u}\). Its projection onto the Lorentz plane through the edge is \(k(\sinh L\,p+\cosh L\,d)\). The positive sign follows from \(p\cdot W<0\) and \(p'\cdot W=0\). Thus \(h=-p\cdot W=k\sinh L\). In the two classified attachments the established length identity gives

\[
  h^2=4(\gamma+c)^2+u-1,\qquad
  (c,u)=(1/2,1/2)\text{ on the long tip},\quad
  (c,u)=(1/4,7/8)\text{ on the fork}.
\]

In particular \(0<h<3\) in both cases. The respective strict upper bounds for \(h^2\) are \(17/2\) and \(49/8\). These formulas hold for the full finite opening, before sorting its allowed wall masks. [Finite opening identities](compact_d9_opening_rows.md#both-opening-times) · [Length formula](compact_d9_finite_unshared_axis.md)

Write \(N+W=hp+V\), with \(V\perp p\). Then \(\|V\|^2=h^2+s^2\) and \(h-H\cdot V=-rq\cdot(N+W)\). Since \(\|H\|^2=1-r^2\),

\[
 \|V-hH\|^2=s^2+2h(h-H\cdot V)-h^2r^2\le s^2+2hBs.
\]

The inverse unit \(D_9\) Gram has second diagonal entry four, so \(N\cdot d=-1/2\). It follows that \(V\cdot d=k\cosh L-1/2\) and \(hw=k(\cosh L-1)\). Taking the scalar product with the same unit vector \(d\) yields the quantitative estimate

\[
 \big| h(x-w)-(k-1/2)\big|\le\sqrt{s^2+2hBs}.
\]

For \(m\ge900\) and \(B=1\), the square of the right side is less than \((11/3150)^2+6(11/3150)<(73/500)^2\), using \(\pi<22/7\). For \(m\ge400\) and \(B=1/\sqrt5<56/125\), the corresponding bound is \((11/1400)^2+6(56/125)(11/1400)<(73/500)^2\). The whole-ridge displacement gives \(Bs\le\varphi s^2\). Thus for **every \(m\ge71\)** the error is less than

\[
 \sqrt{1+6\varphi}\,s < \frac{82}{25}\frac{22}{7\cdot71}<\frac{73}{500},
\]

using \(\varphi<13/8\). On the fork, \(k=1/\sqrt8<177/500\), so \(h(x-w)<0\), contradicting the edge comparison. On the long tip, \(k=1/\sqrt2>707/1000\), hence \(h(x-w)>61/1000\). Since \(h<3\), this implies \(x-w>1/50\). Equivalently, with \(a'=-rq\cdot p'\), the same estimate gives \(|k a'-1/2|\le\sqrt{s^2+2hBs}\) and therefore controls the height of the actual neighbor. [Exact rational cutoffs and inherited-source check](../../scripts/check_compact_d9_second_bond_gap.py)

## A pure disjoint opening

When \(W\) is perpendicular to all eight retained normals, \(W=\sinh L\,p+\cosh L\,d\). The common wall-height bound \(-rq\cdot W\le21/50\) gives

\[
 x-w\ge \operatorname{sech}L\,(w-21/50).
\]

The working second-axis bounds give \(\tanh L\ge8/\sqrt{79}\) and \(w\le x\le249/250\). In particular \(w\ge8/(\sqrt{79}+\sqrt{15})>313/500\), using \(\sqrt{79}<889/100\) and \(\sqrt{15}<388/100\). They imply \(x-w\ge (499/124501)(103/500)>0\) on this whole branch. [Second-axis bounds](compact_d9_opening_rows.md#both-opening-times) · [Wall-height input](compact_surviving_openings.md)
