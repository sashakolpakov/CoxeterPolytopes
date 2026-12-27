# A mixed two-face excludes the pure \(H_4\) alternative

Assume the [component reduction](compact_exceptional_ridge_components.md)
at a maximizing vertex \(y\) of the order-nine ridge \(R\).
Suppose the remaining diagram is \(H_4\) plus a rank-three component.
The wall \(U\) closing the four axes in the ridge has just one old
contact, simple at the fourth node of \(H_4\) numbered from the bond
of order five. The rank-three component costs at least .414.
We show that this alternative is impossible.

Interchange the names \(N,W\) of the order-nine pair if needed so that
the exceptional triangular wall \(T=h y+M u\) is perpendicular to \(W\).
Then \(u\) is the inward unit tangent releasing \(N\) at \(y\). In
particular \(u\cdot N=-s\), \(s=\sin(\pi/9)\). Write \(D\) for the
unit tangent releasing the first \(H_4\) wall \(n_1\).
These two vectors are orthogonal. Keep the two-face releasing
\(N,n_1\), retaining the other seven incident walls throughout.

## Distance bound on the whole two-face

As in the [ridge edge argument](compact_exceptional_ridge_edges.md),
use \(rq=A(y+X)+\Pi_L(rq)\), \(A>.8347\) and \(P=\|\Pi_L(rq)\|\).
The squared length of the component of \(rq/A\) on \(D,u\) is below
\[
           (.831-.414)+P^2/A^2\le .617 .
\]
For any point of the two-face of hyperbolic cosine \(c\) from \(y\),
Cauchy and the diameter bound therefore give
\[
           c-\sqrt{.617(c^2-1)}\le 1/A < 1/.8347 .
\]
The left side exceeds the right side at 5.3 and increases thereafter.
Thus \(c<5.3\). This uses the original chamber diameter, since these
points may be outside the ridge.

## The next corner along \(U\)

Here is the [first-corner calculation](compact_terminal_distances.md#the-first-corner-beyond-a-pure-h_4-edge)
on this face. Write
\[
 \phi=(1+\sqrt5)/2,\qquad H=\sqrt\phi,\qquad
 U=H y+Y D+U',\qquad Y^2=\phi+5/8,\quad t=H/Y<.85.
\]
The residual \(U'\) is in the retained \(A_3\) on nodes two through
four. Its squared norm is \(3/8\) by the inverse diagonal at the
simple attachment. The formulas follow from unit norm and the full
\(H_4\) inverse diagonal \(4(1+\phi)\) at node four.
On the two-face \(U\) is disjoint from \(T\) since
\(-U\cdot T=Hh>1\).

Follow the side on \(U\) from its endpoint on \(D\) to the next
corner, and let \(V\) be the new wall there. Put
\[
 V=b y+X_0 D+Z u+V',\qquad
 w=\|V'\|^2,\quad e=-V\cdot U,\quad k=e+V'\cdot U',\quad a=5/8 .
\]
Residuals are orthogonal projections onto the retained normals.
By inverse positivity \(X_0\ge0,\ w\ge0,\ k\ge e\ge0\).
The corner has Klein coordinates \(tD+z u\) for \(z>0\),
and \(b>tX_0\) because \(V\) misses the starting endpoint.
Thus \(Z>0\). If \(X_0=0\), the positive denominator below gives
\(w<1\) and hence \(Z>b\), contradicting \(h b\ge M Z\) from
acuteness against \(T\). So \(X_0>0\).

Indeed the projected Gram matrix at the corner and its inverse
give
\[
 \begin{pmatrix}a&-k\\-k&1-w\end{pmatrix}>0,\qquad
 b=X_0/t+k/H,\qquad
 c^2=1+H^2/a+\frac{(b+Hk/a)^2}{1-w-k^2/a}.                  \tag{1}
\]
The matrix is the Schur complement of the retained normals in
the spherical vertex diagram. Projecting \(y\) off the two projected
wall normals adds the quadratic form of the inverse matrix on
\((H,b)\) to one for the squared hyperbolic cosine. The resulting
unit point is the corner, by its incidences.

## Two possible projections, both forbidden

Let \(R_1=\sqrt{(G_{H_4}^{-1})_{11}}\).
The four leading determinants of \(G_{H_4}\) are
\(1,\ 1-\phi^2/4,\ 3/4-\phi^2/4,\ 1/2-3\phi^2/16\).
Thus \(R_1^2=(1/2)/(1/2-3\phi^2/16)\) and
\(7.40<R_1<7.41\).

If \(V\) contacts node one, \(X_0\ge R_1/2>3.7\).
Then \(b>4.35\). Any retained contact gives \(w\ge1/4\),
so (1) gives \(c^2>1+\phi/a+4.35^2/(3/4)>5.3^2\).
Hence \(w=0\). A positive \(e\) forces \(k\ge1/2\) and gives
the same contradiction. A multiple bond or disjoint contact at
node one would give \(X_0\ge R_1/\sqrt2\) and \(b>6\).
Thus \(X_0=R_1/2,\ b=X_0/t\), and
\[
                  Z^2=1+b^2-X_0^2=1+\frac{aR_1^2}{4\phi}.
\]
Since \(V\) is perpendicular to \(W\), this requires
\(.85<-V\cdot N=s Z<.865\), strictly between orders five and six.

If node one is untouched, \(X_0>0\) requires a contact with the
retained \(A_3\). There is at most one by sphericity. For a simple
bond at position \(l=1,2,3\) in that path, respectively, the
contributions are
\[
 X_0=R_1(\phi/2)(4-l)/4,\qquad
 k\ge l/8,\qquad w\ge l(4-l)/8 .
\]
These are obtained from the first and last rows of the inverse
\(A_3\) Gram matrix. For a heavier bond the first two contributions
increase by at least \(\sqrt2\) and the third at least doubles.
For \(l=1,2\), (1) gives \(c>5.3\) already for a simple bond.
For \(l=3\) a heavier bond makes \(1-w-k^2/a\) negative, as does
\(e\ge1/2\). With a simple bond and \(e=0\), any additional retained
contact would give \(w\ge5/8\) and \(c>5.3\) by (1).

The remaining case has the same \(H_4\) projection as \(U\),
and \(V\) is perpendicular to \(U,W\) and the rank-three component.
Hence \(b=(1+\phi)/H\), \(Z^2=b^2-\phi=\phi^2\).
This time \(.55<-V\cdot N=s\phi<.56\), strictly between orders
three and four. Both contradictions use the original Coxeter
products. This excludes \(H_4\) plus rank three.
