# Correlating the two distances across a quadrilateral

The [rows](compact_angular_opposites.py) use all quadrilaterals of a
compact hyperbolic Coxeter chamber in dimensions nine and ten, with
dimension eight as a control. They add no variables and keep every
parent measurement and all 26 feature coefficients. The lift uses the
same interior vector throughout the [angular model](compact_angular_model.md).
There is no restriction on labels, distances or numbers of facets.
The estimates concern necessary data pending review.

## Two timelike vectors in the plane

Clear the original walls retaining a quadrilateral and normalize its
four side normals \(n_1,\ldots,n_4\) in cyclic order. In the resulting
Lorentz space let \(\sqrt z\,o\) be the projection of the centre,
with \(o\) a future unit point. Projection adds a nonnegative combination
of the retaining normals by inverse positivity, so all remaining original
wall inequalities stay strict. The same argument projects to each
edge. The projected side products are nonpositive and opposite sides
have disjoint lines by the
[compactness and projection tests](compact_angular_speed.md#proof-in-the-plane).
In particular the proof applies when the quadrilateral has arbitrary
nonobtuse angles arising by projection.

Write \(a,b,c,d\) for the four consecutive interior cosines starting
with \(a=-n_1\cdot n_2\), and \(s=a+b+c+d\). Put
\[
 A=-n_1\cdot n_3>1,\qquad B=-n_2\cdot n_4>1,\qquad
 P=\sqrt{(A-1)(B-1)},\qquad R=A+B-2 .
\]
Thus \(A,B\) are the hyperbolic cosines of the two distances across
the quadrilateral. The side heights and two moments are
\[
 u_i=-\sqrt z\,o\cdot n_i,\qquad
 U=\sum_i u_i^2,\qquad
 W=\sum_i u_i u_{i+1}=(u_1+u_3)(u_2+u_4).
\]
The two vectors \(r_1=n_1+n_3,\ r_2=n_2+n_4\) are future timelike,
of negative squares \(2(A-1),2(B-1)\) and product \(-s\).
Normalize them to future unit points \(v_1,v_2\). Then
\[
 \frac Wz=2P\cosh d(o,v_1)\cosh d(o,v_2)
     \ge P(1+\cosh d(v_1,v_2))=P+s/2 .                     \tag{1}
\]
Indeed \(2\cosh x\cosh y=\cosh(x+y)+\cosh(x-y)\) and the distances
obey the triangle inequality. Reverse Lorentz applied to \(r_1+r_2\)
gives \((\sum_i u_i)^2\ge 2z(R+s)\). As
\((u_1+u_3)^2+(u_2+u_4)^2\le2U\), this also gives
\[
                       zR\le U+W-zs .                       \tag{2}
\]

## Removing the distances

The four side normals have singular Gram in a three-dimensional
space. Expanding the determinant and putting
\(T=\sqrt{(A^2-1)(B^2-1)}\) gives
\[
 T^2=s^2+2(A-1)(ab+cd)+2(B-1)(ad+bc)
          +2(AB-1)(ac+bd)-(ac-bd)^2 .
\]
Since \((AB-1)^2-T^2=(A-B)^2\), we obtain
\((T-ac-bd)^2\ge s^2+4abcd\).
The lower branch is impossible because \(s>ac+bd\), using at least
one positive cosine. Thus \(T\ge s\). In particular, when there
is just one positive cosine \(k\) this comparison gives the exact
[Lambert relation](compact_angular_lambert.md) \(T=k\).

For nonnegative prices \(p,r\) with \(r>0\) put
\[
 K(s)=\min_{y\ge1}\left[(p+2ry)\sqrt{s+y^2}-py-2r\right].
\]
If \(A=\cosh l,\ B=\cosh h\), write
\(x=\cosh((l+h)/2),\ y=\cosh((l-h)/2)\).
Then \(T=x^2-y^2,\ P=x-y,\ R=2xy-2\).
Substituting \(x\ge\sqrt{s+y^2}\) proves \(pP+rR\ge K(s)\).
Together with (1) this yields
\[
                   pW+rzR \ge z(ps/2+K(s)).                \tag{3}
\]
The function \(K\) is increasing and concave as the infimum of
increasing concave functions of \(s\), and \(K(0)=0\).
The function minimized in \(y\) is convex. Its first two derivatives are
\[
 \frac{py+2rs+4ry^2}{\sqrt{s+y^2}}-p,\qquad
 \frac{(p+2ry)s}{(s+y^2)^{3/2}}+\frac{4ry}{\sqrt{s+y^2}} .
\]
At \(p=0\), \(K(s)=2r(\sqrt{1+s}-1)\). More generally the minimum
is at \(y=1\) whenever \(2r(s+2)\ge p(\sqrt{1+s}-1)\).
The free variable \(y\) allows arbitrarily unequal distances.

### Retaining the contribution of a small positive angle cosine

Let \(k\) range over the four cosines and let \(j\) count the right
corners. There is a corner with cosine at least \(D_0=1/8\), and
we may take \(D_0=1/2\) if there is any direct ambient bond between
adjacent side walls. Indeed [one corner has a connecting path of
length at most seven](compact_all_vertices.md#which-corners-have-positive-cosine).
The [inverse Gram estimate](compact_angular_areas.md#a-uniform-area-estimate)
gives the reciprocal of one plus the path length as a lower bound
at that corner. A direct bond gives length one.
We use
\[
 K(s)\ge \tfrac14\sum_k K(4k)+j\,\gamma(D_0),
 \qquad \gamma(D_0)=\frac{4K(D_0)-K(4D_0)}{12}.              \tag{4}
\]
For the proof, combine one such corner \(k\ge D_0\) with the \(j\)
zeros before applying Jensen to all four arguments \(4k\). This gains
\(\big((j+1)K(4k/(j+1))-K(4k)\big)/4\) over ordinary Jensen.
The gain increases with \(k\), since the slopes of a concave function
decrease. It is concave in \(j\), by concavity of the perspective
\(tK(x/t)\), and vanishes at zero. The chord from zero to three
proves (4). In particular \(\gamma\) increases with the threshold.
With just one positive cosine equal to the threshold, (4) is exact,
including for \(D_0=1/8\).

## A second upper estimate from the actual edges

Take an edge with endpoint cosines \(k,k'\), actual length \(L\)
and squared projected height \(h_e=z+u_i^2\). Let \(C\) be \(A\)
or \(B\) for the two sides meeting the edge at its ends. In the
plane, clearing \(n_i\) from those two normals gives the unit endpoint
normals after normalization, of product \(-\cosh L\). Hence
\[
           C=\sqrt{1-k^2}\sqrt{1-k'^2}\cosh L-kk'.
\]
Write \(M=H^2=h_e+X^2\) at the first endpoint and \(M'=h_e+Y^2\)
at the other, with the same perpendicular foot. The
[addition estimate](compact_angular_coshes.md#two-edges-and-their-common-corner)
gives \(h_e\cosh L\le h_e+X^2+Y^2\). Bound the product of square
roots by \(1-(k^2+k'^2)/2\). Since \(C>1\), this proves
\[
 z(C-1)\le
 \left(1-\frac{k^2+k'^2}{2}\right)(X^2+Y^2)
                          -\frac{(k+k')^2}{2}h_e .
\]
For the last coefficient use either \(k^2+k'^2\) or the tangent
\(2t(k+k')-t^2\) as a lower bound on the square. At one corner,
in the [size columns](compact_angular_sizes.md), write \(b_i\) for
the sum of its two squared side heights and \(c_i=M-z-b_i\).
The outgoing squares there sum to \(b_i+2c_i\). The reverse squares
sum to the observation \(y_i\) in the [speed table](compact_angular_speed.md).
Every opposite pair is used on two edges and every edge has two
endpoints. Thus
\[
 zR\le\frac14\sum_i\left[(1-k_i^2)(b_i+2c_i+y_i)
                                  -v(k_i)(2z+b_i)\right],    \tag{5}
\]
where \(v(k)=k^2\) or \(2tk-t^2/2\), with \(t=1/2,1\).
This upper estimate uses the measured endpoint data of each edge.

## Rows and control

Use (3) with (4) on the right and either (2) or (5) on the left.
Here \(U=\sum b_i/2\). The actual width \(D_i\) and the energy
coordinate \(c_i\) give the two formulas
\[
 2u_i u_{i+1}=(1+k_i)^2 D_i-(1-k_i^2)z-k_i b_i
           =(1/k_i-k_i)c_i-k_i b_i ,
\]
where only the first formula is used at \(k_i=0\).
For each [cosine interval](compact_angular_coshes.py) use its upper
endpoint in the positive width term and the coefficient of \(z\)
in this identity, and its lower endpoint everywhere else. This
increases the upper bounds on the left of (3) and decreases its
lower bound on the right, including when a dihedral label is pooled.
For the correction in (4) use its smaller value on all right corners
and the increment on the existing bonded share of \(z\).
Sum by the common retaining component count with the parent
normalization. No observation is rescaled separately.

The [generator](compact_angular_opposites.py) brackets the minimizer
of \(K\) by testing the derivative sign after squaring nonnegative
terms. It evaluates the increasing part of the objective at the
lower endpoint and \(-py\) at the upper endpoint for a lower bound.
Evaluation at the upper endpoint gives an upper bound. Square roots
are enclosed by integer arithmetic. Round the two terms in
\(\gamma\) in opposite directions to bound it below, keeping
nonnegativity and monotonicity in the threshold. Round every final
coefficient upward in a nonnegative row on nonnegative columns.

The control projects the original normals of the stored
eight-dimensional example off each quadrilateral's retaining walls.
It checks disjointness of both opposite pairs and the squared
endpoint identity against the actual vertex rays. It reconstructs
the heights, angle cosines, reverse squares and the bonded shares
from one common centre. All checks use the exact quadratic field,
with lower width bounds since the width coefficients are positive.
The finite example provides a local regression. The argument above
is the proposed uniform lift.
