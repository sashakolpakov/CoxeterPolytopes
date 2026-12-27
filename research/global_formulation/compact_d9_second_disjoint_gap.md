# A gap on the disjoint side of the second \(D_9\) opening

Let \(p,q\) be the selected diameter endpoints of a compact Coxeter nine-polytope, with the marked \(D_9\) frame at \(p\). Write \(N=n_2\) for the second old normal counted from the long tip, \(W\) for the entering wall on this edge, and \(\gamma=-N\cdot W\). **A disjoint second opening must have \(\gamma>1+1/524288\) using the diameter alone.** The chamber-wide disjoint-pair midpoint estimate strengthens this to **\(\gamma>1+1/26112\)**. Both bounds allow every spherical replacement, including the pure one. They bound the contact at the **second** opening itself. The [earlier opening estimates](compact_d9_opening_rows.md) bound the first opening parameter and both edge times.

## All possible replacements

Use the same diameter vector \(H=rq-p\), \(r=1/\cosh\Delta\), inward unit edge tangent \(d\), length \(L\), axial height \(x=H\cdot d\) and half-length tangent \(w=\tanh(L/2)\). We have \(x\ge w\). At the new endpoint \(W\) retains the isolated \(n_1\) together with \(D_7\). The existing marked second-wall comparison gives \(W\perp n_1\) on the entire opening domain. Its positive definite extension of \(D_7\) is isolated, simply attached to the long tip to give \(D_8\), or simply attached to one of the two fork leaves to give \(E_8\). Indeed, the old trivalent tree prevents a multiple-bond connected finite extension and the finite simply-laced classification gives these three possibilities. [Full spherical replacement domain](compact_d9_retained.md#all-spherical-replacement-types)

Write \(u\) for the squared projection of \(W\) onto the span of the retained normals. The orthogonal projection of \(W\) to the Lorentz plane of the geometric edge is \(k(\sinh L\,p+\cosh L\,d)\), with \(k=\sqrt{1-u}>0\). In particular \(h=-p\cdot W=k\sinh L\). For the pure case \(u=0\), so \(\gamma=\cosh L/2\) because \(N\cdot d=-1/2\). The prior lower bound \(\tanh^2 L\ge64/79\) gives \(\gamma^2\ge79/60\). [Second-axis time floor](compact_d9_opening_rows.md#both-opening-times)

For the long and fork attachments \((c,u)\) equals \((1/2,1/2)\) or \((1/4,7/8)\), respectively. Their wall heights satisfy \(h^2=4(\gamma+c)^2+u-1\). This formula follows directly from the spatial projection of the entering unit normal. In the standard stem coordinates its first two components both equal \(\sqrt2(\gamma+c)\) by \(W\perp n_1\) and its product with \(n_2\). The remaining components form the \(D_7\) projection of squared norm \(u\). For a long-tip simple attachment the third component is \(1/\sqrt2\) and the other six vanish. For a fork attachment all seven components have magnitude \(1/(2\sqrt2)\), with the last sign determined by the fork leaf. These calculations also establish the identity for arbitrary disjoint \(\gamma\), without using the finite-opening identity \(W\perp w_1\).

## A timelike sum of disjoint walls

Let \(\delta=\gamma-1>0\), \(s=\sqrt{2\delta}\), and write \(N+W=hp+V\), \(V\perp p\). The unit vector \(z=(N+W)/s\) is future timelike, since \((N+W)^2=-s^2\) and it pairs negatively with a strict interior point. Its products with \(N,W\) are negative. All other wall products are nonpositive by acuteness. Hence \(z\in P\), and the common diameter comparison gives \(0\le\epsilon=-rq\cdot(N+W)\le s\). The [whole-chamber midpoint estimate](compact_disjoint_wall_midpoint.md) also gives \(\epsilon\le51\delta\).

The identities \(\|V\|^2=h^2-s^2\) and \(H\cdot V=h-\epsilon\) imply

\[
 \|V-hH\|^2=-s^2+2h\epsilon-h^2r^2\le2h\epsilon.
\]

Taking the product with \(d\) and using \(hw=k(\cosh L-1)\) gives \(|h(x-w)-(k-1/2)|\le\sqrt{2h\epsilon}\).

## A common threshold for both mixed attachments

Assume \(1<\gamma\le101/100\) and \(\epsilon\le1/512\). On both mixed attachments \(h<3\). On the fork, \(k=1/\sqrt8\), and \(\sqrt{6/512}<1/2-1/\sqrt8\), giving \(x<w\).

On the long-tip attachment let \(U=V/\|V\|\). In the stem coordinates \(V=(2\gamma+1,2\gamma,2,0,\ldots,0)/\sqrt2\), so \(\|V\|>291/100\). The component of \(H\) perpendicular to \(U\) satisfies

\[
 \|H_\perp\|^2\le 1-\frac{(h-\epsilon)^2}{h^2-s^2}
     \le\frac{2h\epsilon}{\|V\|^2}
     <\frac{6}{512(291/100)^2}.
\]

At the hub and the two fork leaves the direction cosine with \(U\) is \((4\gamma+3)/\sqrt{j(8\gamma^2+4\gamma+5)}\), for \(j=7\) and \(j=9\), respectively. As in the [finite-side comparison](compact_d9_second_order_cutoff.md), this decreases with \(\gamma\) here. Throughout \([1,101/100]\) the two upper bounds are \(.642,.567\) and the orthogonal fractions are less than \(.77,.83\). Consequently the hub height is less than \(.671\) and both fork heights are less than \(.598\). These trigger the three triangular two-faces and the impossible common closer of the four-node \(D_4\). [Three-face link contradiction](compact_d9_third_edge_cap.md)

The pure bound \(\gamma^2\ge79/60\) excludes the same interval. If \(\delta\le 1/524288\), the elementary estimate gives \(\epsilon\le\sqrt{2\delta}\le1/512\). The midpoint estimate instead gives that conclusion for \(\delta\le1/26112\). On the intersecting side, the [finite cutoff](compact_d9_second_order_cutoff.md) yields \(\gamma\le\cos(\pi/95)<1-1/2048\). Equality \(\gamma=1\) would give a feasible ideal direction by the nonzero future null vector \(N+W\), contrary to compactness. Thus these estimates give a two-sided exclusion around one for this individual Gram entry. [Rational checks](../../scripts/check_compact_d9_second_disjoint_gap.py)
