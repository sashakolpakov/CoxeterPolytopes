# Common containment of both endpoints at the transverse marked vertex

Use the normalization of the parent marked-frame construction. At a marked
vertex \(v\) let the outward unit spacelike normals of the incident walls
be numbered \(0,\ldots,8\), with Gram matrix \(G\). Let \(p,q\) be the
diameter endpoints, \(r=1/\cosh d(p,q)\), and set

\[
a=-r\langle p,v\rangle,\quad l_i=-r\langle p,n_i\rangle,\quad X=G^{-1}l.
\]

Use \(b,m,Y\) for the corresponding data at \(q\). Containment gives
\(l_i\ge0\). In the positive definite space \(v^\perp\), the vector
\(-rp+av\) has squared norm \(a^2-r^2\) and scalar product \(l_i\)
with the unit vector \(n_i\). Thus \(a-l_i\ge0\). The spherical Coxeter
Gram matrix is positive definite with nonpositive off-diagonals, so its
inverse has nonnegative entries. In particular \(X\ge0\) and
\(X_i-l_i=\sum_{j\ne i}(-G_{ij})X_j\ge0\). The same proof applies to
\(m_i,b-m_i,Y_i-m_i\).

At each chamber the product of any two of these 54 nonnegative quantities
is nonnegative, including across the two endpoints. Every product already
has a coordinate expansion in the parent marked-frame moment block.
Integration over actual data gives homogeneous linear inequalities. Squares
are in the parent positive semidefinite cone. Endpoint exchange identifies
the same literal row in equal-type cells. The compiler includes every wall
numbering through the full set of index pairs, for each parent endpoint
cell. The lift requires no assumptions on the number of facets or on the
marked spherical diagram.

## A continuous range of rejected moment laws

In the archived signed residual construction write \(o\) for a nonnegative
unit vector on the three mutually orthogonal singleton wall normals,
\(s=137/201\), \(r=1/10000\), \(\gamma=r(1-r)\),
\(t=(\lambda-r/\lambda)/2\) and \(a=(\lambda+r/\lambda)/2\).
For either endpoint the direct singleton heights have mean \(ts\,o\)
and second-moment matrix

\[
(ts)^2oo^T+\tfrac{\gamma}{2}(I-oo^T).
\]

If \((ts)^2<\gamma/2\), every distinct pair of positive entries of \(o\)
gives a negative wall-height product. This also excludes arbitrary
mixtures of the nonnegative orientations at fixed \(t,s,r\). Indeed the
sum of the three off-diagonal slacks is nonpositive for every orientation
and strictly negative except on the three coordinate axes. A mixture
passing this row must be supported on those axes. There

\[
\sum_{i=6}^8 \mathbb E[l_i(a-l_i)]=ats-(ts)^2-\gamma<0.
\]

To verify the last sign put \(y=(ts)^2/\gamma\). It suffices to compare
\(y/(1-r)+y^2/s^2\) to \((1+y)^2\), since \(a^2=t^2+r\).
Their difference, right minus left, is
\(1+(2-1/(1-r))y-(1/s^2-1)y^2\), positive on \(0\le y\le1/2\):
the linear coefficient is positive and \((1/s^2-1)/4<1\).
Both classes of rows are explicit constraints on the same moment vector.
The claim about mixtures fixes \(t,s,r\). Other moment laws can have
different covariance.
