# The area, widths and radial integrals of the same polygon

This [comparison](compact_angular_polygon_flux.py) applies to all polygons
of a compact hyperbolic Coxeter chamber in dimension nine or ten, with
dimension eight for control. Use the same incenter vector \(z\), the same
overall scale and the same divisor \(\sum_p H(p)^2\) as in the
[weighted four-face comparison](compact_angular_weighted_four.md).
Write \(H(x)=-z\cdot x\), \(\delta=-z^2\), and suppress the scale and
divisor below. The zero lift satisfies the homogeneous rows. All earlier
constraints and all 26 free feature prices remain. This is a proposed
extension awaiting independent review.

## Three lower bounds from the original walls

Let \(I\) be the incident walls at a vertex, \(i,j\) the released
pair, \(R=I-\{i,j\}\) the walls retaining a polygon \(G\).
For any subset \(S\) put \(W_S=\delta+f_S^\top C_S f_S\),
where \(f_a=-z\cdot n_a\) and \(C_S\) is the inverse Gram of the
outward unit normals. The [size measurements](compact_angular_sizes.md)
are the sums of
\[
 W=W_R,\qquad b=W_{I-i}+W_{I-j}-2W,\qquad
 c=W_I-W_{I-i}-W_{I-j}+W.
\]
These count the [walks](compact_angular_walks.md) visiting respectively
neither, exactly one or both of \(i,j\). Indeed the positive definite
Gram is \(1-A\) with \(A\) symmetric nonnegative of spectral radius
less than one. Expanding its inverse in powers of \(A\) gives the
three sets of walks by inclusion and exclusion.

For the first sum use \(W\ge m_R\delta\) with
\(m_R=1+\sum_{T\subseteq R}a_T\), counting the
[component floors](compact_angular_contact_moments.md) with multiplicity.
For the other two replace every \(f_a f_b\) in the walks by its lower
bound \(\rho\delta\) and every pooled dihedral label by five.
Every individual walk decreases weakly. Compute the resulting amounts
by substituting unit heights in the inverse formulas and multiplying
by \(\rho\delta\). Deleting a single node in each of two components
gives the sum of the two one-node differences for \(b\), and zero for
\(c\). When the two nodes are in the same component only that component
enters either difference. Use the outward inverse enclosures on each
term according to its sign. On the pooled pair the full minimum-label
inverse has entry sum \(2/(1-\cos(\pi/5))\). Thus no cutoff on actual
labels is involved.

Sum at fixed size key \(k\), over all sizes. The
[ordinary series](compact_angular_face_series.md) gives exact linear
forms for all the required multiplicities. At rank \(n\) take the
coefficient of each complete monomial, restore the isolated nodes,
and count all unordered pairs. Deleting both nodes determines the
component count of \(R\). The label, path distance and cosine bin
use the original vertex diagram. All three dihedral tags use the
same pooled key and lower bounds, so taking the tag expectation
leaves these inequalities unchanged. Write \(Z_k\) for the sum of
\(W\) and \(Z_k^0\) for the ordinary incidence sum of \(m_R\delta\)
at key \(k\). In particular \(Z_k\ge Z_k^0\).

Group polygons by the number of retaining components. For each group
let \(\Theta=\sum W\theta\), where \(\theta\) is the corner turn
divided by \(2\pi\). Write \(N=\sum_G m_R\delta\), now counting each
polygon once by the same series at rank \(n-2\). The turns sum to
one on every polygon, and the sum of the hyperbolic exterior fractions
\(\beta\) is one plus its normalized area. With \(U_k\) the upper
bound for \(\beta\) at key \(k\), this gives
\[
               0\le \Theta-N\le \sum_k U_k(Z_k-Z_k^0).
\]
Indeed multiplying both angular sums by the nonnegative residual
\(W-m_R\delta\) preserves their order. The constancy of this residual
on the polygon is essential.

## A third moment on the boundary circle

Normalize the projected center of \(G\) to a point \(o\). Its perpendicular
feet are inside their sides by projection on the original walls.
On the angular circle about \(o\) use measure \(d\phi/(2\pi)\) and let
\(X(\phi)=\cosh R(\phi)\) for the radial distance to the boundary.
The right triangles between the feet and vertices divide that circle
into sectors. On the sector of a corner the integrals of \(1,X\)
are \(\theta,\beta\) respectively by angle defect. On the whole circle,
the integrals of \(X-1,1-X^{-1},(1-X^{-3})/3\) give \(V,E,J\), the
normalized integrals of \(1,\eta,\eta^2\) over \(G\) with
\(\eta=W/H^2\). This follows by integrating in polar distance \(r\)
with \(H=\sqrt W\cosh r\) and area density \(\sinh r\).

There is one more available moment. The [sector computation](compact_angular_sectors.md)
integrates \(\operatorname{div}(H\nabla H)=3H^2-W\). A radial side has
zero flux. The two halves of polygon sides at a corner contribute
\[
 L=\begin{cases}
 D-W & \text{if the dual cosine } k=0,\\
 c\sqrt{1-k^2}/k & \text{if } k>0,
 \end{cases}
\]
where \(D\) is its measured width. Therefore
\[
                 \sum_{p\in G} L_p/(2\pi)=W\int(X^3-X).
\]
In the positive case bound the decreasing factor at the lower cosine
endpoint of its class. The endpoint is positive for each connected
pair, including the dihedral pool. In the zero case use the width
directly. Rounding the common reciprocal \(1/(2\pi)\) upwards is
valid because the whole flux is nonnegative.

## A polynomial comparison

Take \(z_0,u,v\ge1\), \(a=3z_0^2-1\), \(b_0=2z_0^3\),
\(s=u+v,\ t=uv,\ R_0=s^2-t\). For the residual weight
\(W-m_R\delta\) use the tangent \(X^3-X\ge aX-b_0\).
For \(m_R\delta\) use instead
\[
 X^3-X\ge (3R_0-1)X-2s^3+3tR_0/X-t^3/X^3.
\]
The difference is exactly
\((X-u)^2(X-v)^2(X^2+2sX+t)/X^3\).
Let \(p=3R_0-1-a\), \(h=p-2s^3+3tR_0-t^3+b_0\).
Adding the weighted inequalities, integrating, and summing over the
group gives
\[
 \sum L/(2\pi)\ \ge\
 a\sum W\beta-b_0\Theta+
 \sum_G m_R\delta\,[h+pV_G-3tR_0E_G+3t^3J_G].
\]
Use lower endpoint prices for \(\beta\) because \(a>0\).
The last sum uses the actual retaining types of the ordinary volume
columns. Only the choice of prices is finite. The proof allows every
radial distance, all dihedral labels and every number of sides.
