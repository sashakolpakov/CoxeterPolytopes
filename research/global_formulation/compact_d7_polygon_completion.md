# Facets required beyond the entire \(D_7\) polygon

Keep the [spherical transitions and diameter notation](compact_d7_polygon_return.md). Let \(\chi=-n_1\cdot w_1\), \(D=\chi^2-1\le15/49\), \(y=(n_1+\chi w_1)/\sqrt D\), and \(K=\{e_1,\ldots,e_7\}\) with unit Gram \(G\), inverse \(C\), numbered with the five stem nodes from the long tip to the hub and the two leaves last. Write \(z_j=-\sum_i C_{ij}e_i/\sqrt{C_{jj}}\) for the unit vector orthogonal to \(K-j\) and having negative product with \(e_j\). For any wall \(w\), put \(\beta_i=-e_i\cdot w\). Then \(z_j\cdot w=(C\beta)_j/\sqrt{C_{jj}}\).

## Escape from the foot on \(w_1\)

Take any unit \(z\in\operatorname{span}K\) with \(e_i\cdot z\le0\). Along the ray \(X(t)=(\cosh t)y+(\sinh t)z\), a side wall \(v\) of the polygon allows every \(t\ge0\) if \(-y\cdot v\ge z\cdot v\). For a wall perpendicular to \(K\), this follows from \(y\in F\). At \(n_2\) the left side is \(1/(2\sqrt D)>1/\sqrt2=\|\operatorname{proj}_{K}n_2\|\). At an attached return side put \(a=-n_1\cdot v\), \(b=-w_1\cdot v\). If \(a+b>0\), then \(-y\cdot v=(a+\chi b)/\sqrt D\) dominates \(\|\operatorname{proj}_{K}v\|\). For a \(D_8\) attachment this follows from \(1/(2\sqrt D)>1/\sqrt2\). For an \(E_8\) attachment a nonzero contact with either end wall must have magnitude at least \(1/\sqrt2\): a single simple bond to \(v\) would extend the two-node arm of this \(E_8\) to three nodes, giving an affine simply laced subdiagram with arm lengths \(1,3,3\). The original walls of a compact chamber contain no affine subdiagram. Hence \(-y\cdot v\ge 1/\sqrt{2D}>\sqrt{7/8}\). This proof allows every other ambient bond and distance.

The sole exception is an attached side with \(a=b=0\). Its unit projection is the common perpendicular of the end walls. Both feet lie in \(P\) by acuteness. They are the endpoints of its polygon side, so the entire return path consists of this one wall \(v=w_2\), and \(F\) is a quadrilateral. Outside this exception every \(z\), including all seven \(z_j\), defines a ray satisfying every half-space from \(K\) and every side of \(F\).

Take \(z=z_j\). Since \(P\) is compact some different original wall \(w\) first truncates that ray. Any wall of a simple polytope that meets \(F\) either contains it or cuts one of its sides, so this \(w\) is disjoint from \(F\). The starting point cannot be on such a wall. Its first hit has \(z_j\cdot w>0\) and \(-y\cdot w=\tanh(t)z_j\cdot w\). It retains \(K-j,w_1\), so \((K-j)+w_1+w\) is spherical. Since \(p\perp K\), \(-p\cdot X(t)=(-p\cdot y)\cosh t\le\cosh\Delta\). Therefore, with \(a_w=-n_1\cdot w\), \(b_w=-w_1\cdot w\), and \(r=\operatorname{sech}\Delta\),
\[
  (a_w+\chi b_w)\sqrt{C_{jj}}
    \le \sqrt{D-r^2\chi^2(2\chi^2-1)}\,(C\beta)_j .
\]
The radicand is nonnegative by the [foot comparison](compact_d7_polygon_return.md#bounds-involving-the-actual-diameter). Different directions may first hit the same wall. Each positive support must refer to that wall's actual normals and incidences.

## Attached common-perpendicular return in a quadrilateral

Write \(s\) for the length of the \(w_1\) side from the foot \(y\) on \(v\) to its corner on \(n_2\). Let \(\widehat v=\bar v/\|\bar v\|\) and give \(\widehat n_2\) the corresponding normalization. Both are perpendicular to \(w_1\). Their projected contact gives
\[
 \cosh s=\frac{g+c_v}{\|\bar n_2\|\,\|\bar v\|},\qquad g=-n_2\cdot v.
\]
For \(Y\) on this \(w_1\) side at distance \(t\) from \(y\), its two normalized heights against \(v,n_2\) are \(\sinh t\) and \(\sinh(s-t)\). Define
\[
 A_j=\frac{(C\beta_{n_2})_j}{\sqrt{C_{jj}}\,\|\bar n_2\|},\qquad
 B_j=\frac{(C\beta_v)_j}{\sqrt{C_{jj}}\,\|\bar v\|}.
\]
The ray from \(Y\) in direction \(z_j\) satisfies all the polygon and \(K\) half-spaces as soon as \(s\ge\operatorname{arsinh} A_j+\operatorname{arsinh} B_j\). Here and below \(Y\) may depend on \(j\). The other two polygon walls are perpendicular to \(K\). For all these anchors one obtains the same finite spherical truncation condition, and the exact height inequality \(-Y\cdot w\le\sqrt{1-r^2(-p\cdot Y)^2}\,(C\beta)_j/\sqrt{C_{jj}}\).

* For \(D_8\) attachment, \(\cosh s=1+2g\). On the stem \(A_j=B_j=1/\sqrt j\); at either leaf both equal \(1/\sqrt7\). Thus a \(w_1\) anchor exists for each \(j\) with \(g\ge A_j^2\). This covers six directions for any nonzero Coxeter contact, and seven for a dotted contact. In this quadrilateral \(g>0\) since \(s>0\).
* For \(E_8\) attachment, \(\cosh s=1+4g\). On the stem \(A_j=1/\sqrt j\), \(B_j=\sqrt j\). On the two leaves \(A_j=1/\sqrt7\); \(B_j=\sqrt7\) at the attachment and \(5/\sqrt7\) at the other leaf. The five stem thresholds are \(4g\ge\sqrt j+1/\sqrt j\). The threshold at the attached leaf is \(4g\ge8/\sqrt7\); the other leaf requires only \(4g\ge2\). The bond \(n_2,v\) cannot have label three: with the old path from the long tip to the chosen fork leaf it gives an affine simple cycle. A label four gives the induced affine path with labels \(3,4,3,3\) on the old long tip, \(n_2,v\), the chosen fork leaf and the old hub. These are distinct and the extra pairs are orthogonal. Thus \(g\ge\cos(\pi/5)>2/\sqrt7\), covering all seven directions.

For the long-tip direction in the \(D_8\) case one can also take an anchor on \(n_1\). Let \(x\) be the other foot on \(v\), and let \(u\) be the length of this side from \(x\) to \(p\). The angles with \(n_2\) on \(n_1,w_1\) are \(\pi/4,\pi/2\), respectively, and the angles with \(v\) are right angles. Resolving the end-wall normals along \(v\), or the [Lambert-coordinate calculation](compact_d7_polygon_return.md#a-local-quadrilateral-satisfying-the-short-edge-data), gives \(\cosh u=\sqrt2\cosh s\). At distance \(t\) from \(x\) along \(n_1\), the normalized heights against \(v,n_2\) are \(\sinh t\) and \(\sinh(u-t)/\sqrt2\). At the long tip \(A_1=B_1=1\); the two tests can hold precisely when \(u\ge\operatorname{arsinh}1+\operatorname{arsinh}\sqrt2\), equivalently \(g\ge\sqrt3/2\). Here the finite truncation retains \(n_1\) in place of \(w_1\).

This threshold is sharp for a long-tip null direction in this local window. For any anchor at distance \(t\) from the \(v\) side write \(Y=(\cosh t)\eta-(\sinh t)\widehat v\). Perpendicularity to the end walls puts \(\eta\) on the segment from \(y\) to \(x\). Since \(\widehat n_2=(\sinh s)y-(\cosh s)\widehat v\), the normalized \(n_2\) height is
\[
 \sinh(s)\cosh(t)\cosh d(y,\eta)-\cosh(s)\sinh(t).
\]
For fixed \(t\) it is maximized at \(\eta=x\). The preceding \(n_1\) test is therefore necessary too. The known finite second-opening condition gives \(g\ge1/\sqrt2\), and \(g=\sqrt3/2\) would give the forbidden affine triple with labels \(2,3,6\) on \(n_1,n_2,v\). Only finite labels four and five in this \(D_8\)-attached quadrilateral leave six guaranteed directions. Every other branch has seven.

## Multiplicities and the finite label test

In each branch let \(J\) be the guaranteed set of six or seven directions. For each \(j\in J\), compactness requires a truncating wall \(w\) disjoint from the entire polygon, with \((K-j)+w\) spherical. The set \(K+w\) has empty intersection. Choose a minimal subset \(T\subset K\) with \(T+w\) a nonface. It is a compact Coxeter missing face and has at most five members by Lannér's classification. Thus \(|T|\le4\). Every direction served by the same wall belongs to \(T\), by sphericity of \((K-j)+w\). **At least two distinct walls disjoint from \(F\) are required in every branch.** In particular \(K\), all \(m\) polygon sides and those two new walls already require at least \(m+9\) original facets. This bound permits arbitrary total facet count.

For a single prospective wall define its full availability set \(A(w)=\{j:(K-j)+w\text{ is spherical}\}\). Its actual truncation set can be smaller. If a contact of \(w\) with \(K\) is dotted, only deletion of that node could give sphericity. A finite contact with label at least six can survive deletion of a different node only in a rank-two dihedral component: the old node must be isolated in \(K-j\), hence is a leaf with unique neighbor \(j\). Such a wall has at most two available directions. Therefore any prospective wall required to serve three or more directions has only labels \(2,3,4,5\) on \(K\). A finite test on all \(4^7\) labeled assignments is complete for such masks, with the additional compatibility checks on the rest of the original chamber handled separately. In the six-direction case a split of sizes two and four still permits an unbounded label on the two-direction wall.
