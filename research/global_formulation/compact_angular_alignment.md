# The exchange label from a common section

Keep the [two endpoint partitions](compact_angular_section.md).
Take an edge on \(R=K-h\), releasing \(j\) at one end and acquiring
\(w\) at the other. Suppose both legs on this edge are positive
and at both ends the class containing \(h\) has size at least
three. Use only the classes with the small-field measurements.
The calculations below are necessary conditions on this pair
of observations. A missing observation, including a zero leg,
keeps its previous tests.

## The same components in the two observations

Both ends see the same spherical diagram \(R\), with inverse
\(C\), and the same contact vector \(u\) of \(h\) with \(R\).
Let \(x,y\) be the negative products of \(j,w\) with \(R\).
The old components touched by \(h\) contain \(j\) at the first
end and \(w\) at the second, by positivity of both legs.
Hence erasing the corresponding node at each end gives every
component with an entry of \(u,x\) and \(u,y\), respectively.

Match the components with nonzero \(u\) in a bijection,
preserving the contacts of \(h\) under the same symmetries
as those used to compare \(x,y\). On the remaining components
touched only by \(x\) or \(y\) allow every partial matching,
including coincidences on the identical type. The total rank
used is at most \(n-1\). Components with none of these three
contacts contribute nothing. Record
\(Q=x^\top Cy\), the common marks on each component,
and the triples \((C_{ii},(Cx)_i,(Cy)_i)\) for the test below.

## Computing the exchange

Put \(G=u^\top Cu-1\) and write
\[
 a=(1-x^\top Cx)^{-1},\quad
 \alpha=-n_j\cdot n_h+x^\top Cu,\quad
 g=G+a\alpha^2,\quad d=1-G/g .
\]
Use \(b,\beta,g',e\) for the other end. Let
\(\lambda=1/(a(1-d))\), \(\lambda'=1/(b(1-e))\).
By the addition formula for the two lengths and the projected
edge Gram,
\[
 \mu+Q=\frac{\cosh L}{\sqrt{ab}}
      =\sqrt{\lambda\lambda'}+\frac{\alpha\beta}{G},
 \qquad \mu=-n_j\cdot n_w .
\]
Thus \(\mu=t+\sqrt{T}\) with \(t,T\) in
\(E=\mathbb Q(\sqrt2,\sqrt3,\sqrt5)\), \(T>0\).
This includes \(\mu>1\), the entire disjoint range. Equality
at one is impossible in a compact chamber.

If \(\mu=\cos(\pi/m)\), then \(m\) divides 120. Indeed the
real cyclotomic field \(F=\mathbb Q(\mu)\) has degree at
most two over \(F\cap E\), since \(E/\mathbb Q\) is Galois
and \([EF:E]\le2\). Its quotient acting on \(F\cap E\)
has exponent at most two. Thus the fourth power of every
unit modulo \(2m\) is \(1\) or \(-1\). For an odd prime power
dividing \(2m\) the cyclic unit group consequently has order
dividing eight. This leaves three and five to the first power.
The factor 32 is impossible since \(3^4=17\bmod32\). Hence
\(2m\mid240\).

For \(\mu\in E\) use the [cosine list](compact_angular_conjugates.md).
When \(t=0\), use the square list. Otherwise work in
\(E[\sqrt T]\), testing the Chebyshev values
\(1,\mu,2\mu^2-1,\ldots\) through degree 120. A true
\(\cos(\pi/m)\) decreases strictly along the list up to the
first value \(-1\) at degree \(m\). The sign test for
\(v+w\sqrt T\) compares \(v^2\) and \(w^2T\) only when the
two terms have opposite signs. All these computations are
exact and local. They impose no field condition on the whole
reflection group.

## Triangles and quadrilaterals

Deleting a retaining node \(i\) from \(R\), with triple
\((r,z,z')\), changes the projected determinant to
\[
        (1/a+z^2/r)(1/b+{z'}^2/r)
                   -(\mu+Q-zz'/r)^2 .
\]
A zero determinant is parabolic. A positive determinant
means a triangle on the edge releasing \(j\), since
\(R-i+j+w\) is spherical. Then this direction cannot also
acquire \(h\) at either end. Directions with \(z=z'=0\)
leave the determinant negative. The number of positive
determinants plus one is the size of the group exchanging
\(j,w\). It is at most four and equals one for disjoint
walls. The number of marks common to the \(h\) groups at
the two ends is the number of corresponding quadrilaterals.

The [control](../../scripts/check_compact_angular_alignment.py)
tests the actual label and both counts at every measured
two-sided occurrence with positive legs in dimension eight.
It also tests the nontrivial offset at label fifteen and the
singular boundary. The pair test neither imposes a list of
whole vertex diagrams nor optimizes a restricted set of
feature coefficients.
