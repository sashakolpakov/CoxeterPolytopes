# Three exterior facets and the two feet of the marked \(D_7\) polygon

Let \(K=D_7\), \(F=P\cap K^\perp\), \(n=n_1\), \(w=w_1\), \(\chi=-n\cdot w\) and \(D=\chi^2-1\). The [marked diameter opening](compact_d7_polygon_return.md) gives \(1<\chi\le8/7\). An exterior facet is an original facet disjoint from the entire face \(F\). Call a return side exceptional here if it is attached to \(K\) and perpendicular to **both** \(n,w\). With such a side present \(F\) is a quadrilateral with a single return side, by the [projection and endpoint argument](compact_d7_polygon_completion.md). A return side perpendicular to \(K\) causes no exception.

If there are exactly three exterior facets, there must be an exceptional return side. In particular every polygon with five or more sides, and every quadrilateral with a return perpendicular to \(K\), needs at least four exterior facets. More generally the four-facet conclusion holds whenever every attached return side has a nonzero contact with an endwall. For \(m\) polygon sides this gives at least \(m+11\) original facets in those branches. The proof below uses fixed labels of physical walls across two different spherical links.

## Escape from both feet

Suppose there is no exceptional return. The two feet of the common perpendicular are
\[
      x=(w+\chi n)/\sqrt D,\qquad y=(n+\chi w)/\sqrt D .
\]
They are future unit points in \(F\) on \(n,w\), respectively. Each is perpendicular to \(K\). The indicated positive combinations pair nonpositively with every other original outward normal, including the other endwall. Fix either \(Y=x\) or \(Y=y\), and any negative-chamber unit \(z\in\operatorname{span}K\). The ray \((\cosh t)Y+(\sinh t)z\) satisfies the half-spaces from \(K,n,w\) for all \(t\ge0\). It also satisfies every half-space corresponding to a side of \(F\). Indeed:

* For a side perpendicular to \(K\), \(z\) is orthogonal to its normal.
* A \(D_8\)-attached side \(u\) has \(\|\operatorname{proj}_{K}u\|=1/\sqrt2\). At least one of its endwall contacts \(a=-n\cdot u,b=-w\cdot u\) is at least \(1/2\), including the old side \(n_2\). Both heights \((a+\chi b)/\sqrt D,(b+\chi a)/\sqrt D\) are at least \(1/(2\sqrt D)\ge7/(2\sqrt{15})>1/\sqrt2\).
* An \(E_8\)-attached side has \(\|\operatorname{proj}_{K}u\|=\sqrt{7/8}\). An endwall orthogonal to \(K\) with a single bond to \(u\) would give the affine \(1,3,3\) three-arm subdiagram of the extended \(E_8\). Hence any nonzero endwall contact has magnitude at least \(1/\sqrt2\). The two heights are both at least \(1/\sqrt{2D}>\sqrt{7/8}\).

Thus from **each** foot and for **each** of the seven unit dual directions \(z_j\), compactness gives a first exterior facet \(U\). It retains \(K-j\) and the endwall containing the foot. Its pairings satisfy \(-Y\cdot U<z_j\cdot U\), since the first hit is at a finite hyperbolic parameter and \(Y\cdot U<0\).

## Only one triple of deletion masks survives the height bound

For any exterior wall \(U\), its projection to \(K^\perp\) is timelike. In fact \(K+U\) is nonspherical, a semidefinite singular diagram is excluded by compactness, and its scalar Schur complement over \(G_K\) is consequently negative. The span of \(n,w\) is a Lorentzian two-plane in \(K^\perp\). A timelike vector cannot be orthogonal to both. At least one of the contacts between \(U\) and \(n,w\) therefore has magnitude at least \(1/2\), and
\[
             -x\cdot U,\ -y\cdot U \ \ge\ \frac7{2\sqrt{15}} .
\]
The [complete enumeration](../../results/compact_d7_exterior_cover_20261225.json) lists the possible deletion masks \(J(U)=\{j:(K-j)+U\text{ is spherical}\}\), including upper allowances for arbitrarily large or divergent contacts. The sole mask with four nodes is \(\{1,2,3,4\}\), realized only by label five at the long tip and orthogonality elsewhere. The sole label assignments for \(\{5,6,7\}\) have labels three and four at the two fork leaves and orthogonality elsewhere. This uniqueness follows directly from the enumeration count **before** the common-anchor test: there are exactly two labeled pairs covering all seven directions and the two specified masks together form such a pair. The fork swap already provides both pairs.

For the long-tip label five put \(\alpha=\cos(\pi/5)\). At its four available stem directions one has \(z_j\cdot U=\alpha\sqrt{2/j}\), which for \(j=2,3,4\) is at most \(\alpha<7/(2\sqrt{15})\). At either foot this wall can therefore serve only direction 1. Replace its mask by \(\{1\}\), and keep all the mask allowances of the enumeration for the other walls. The reduced list has exactly one unordered cover of all seven directions by three masks,
\[
                \{1,2\},\quad\{3,4\},\quad\{5,6,7\}.
\]
To see this directly, at least two masks must cover \(1,2,3\). No mask covering any of these contains \(5,6,7\) or any one of these three final nodes. Thus exactly two masks must cover \(1,2,3\) and the third mask must cover \(5,6,7\). It must equal \(\{5,6,7\}\). The first two must also cover 4. Of the reduced masks meeting \(1,2,3\), only \(\{3,4\}\) contains 4, which forces the other mask to be \(\{1,2\}\). The same masks are required at both feet. In particular the one original wall \(B\) bearing the fork labels three and four must truncate direction 5 at both feet.

## The two spherical links force incompatible orthogonalities

Direction 5 releases the hub of \(K\). Its two fork leaves \(e_6,e_7\) remain, perpendicular to each other and to each of \(n,w\). At the finite hit from \(x\), the spherical link contains \(e_6,e_7,n,B\). If \(q=-n\cdot B\), the scalar Schur complement of the three orthogonal unit roots in this four-root Gram is
\[
            1-\tfrac14-\tfrac12-q^2=\tfrac14-q^2>0 .
\]
Since a nonzero Coxeter contact has magnitude at least \(1/2\), this forces \(n\perp B\). At the hit from \(y\), the same calculation gives \(w\perp B\). The timelike projection of \(B\) to \(K^\perp\) cannot be orthogonal to the Lorentzian plane spanned by \(n,w\). This excludes three exterior facets in the stated branches.

When an attached exceptional return is present, it cuts the tested rays at the common-perpendicular feet. The argument in this note gives no exclusion there. The [two-wall obstruction](compact_d7_exterior_pair_gap.md) continues to require at least three exterior facets in those quadrilaterals.
