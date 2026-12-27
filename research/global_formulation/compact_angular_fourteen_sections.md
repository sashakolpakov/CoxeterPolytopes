# Five-dimensional sections at fourteen facets

**Proposed lemma, pending independent review.** In a compact hyperbolic
Coxeter nine-chamber with fourteen facets, every \(H_4\) or \(F_4\)
has exactly three neighbours. In particular, the section perpendicular
to this block must be a five-dimensional prism with seven sides.
This note excludes the options with eight or nine sides. It uses no
arithmetic hypothesis and leaves the seven-side case to a separate
argument.

## A count on the section

Use the [matching of disjoint pairs](compact_angular_facet_transfer.md#nine-faces-and-the-overlap-of-two-small-facets),
the [endpoint restriction](compact_angular_fourteen_endpoints.md), and
[Burcroff, Lemma 10.10, p. 42](https://arxiv.org/pdf/2201.03437#page=42)
for the absence of missing triples and labels at least six. Here a
neighbour of a block means an outside node with a nonzero product
with at least one member, including a dotted edge.

Let \(S\) be an \(H_4\) or \(F_4\) block. Neither has a connected
spherical extension, so the sides of the section \(X=P(S)\) are
precisely the other walls perpendicular to \(S\). Their normals
already lie in the Lorentz space of the section. The Gram criterion
for meeting on those walls is unchanged on adjoining \(S\). In
particular the disjoint pairs of \(X\) form a matching and \(X\)
has no missing triples. At least one neighbour of \(S\) exists.
Otherwise the negative sum of its duals is a spacelike vector with
nonpositive product with every wall. Adding positive multiples of
this vector to an interior timelike vector until the first null point
contradicts compactness.

Thus \(X\) has \(m\le9\) sides, and \(m\ge7\) by the
[Lannér bound](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).
Write \(l\) for its number of disjoint pairs. Its simplicial polar
has \(f_0=m,\ f_1=\binom m2-l\) and \(f_2=\binom m3-l(m-2)\),
since a triple fails precisely when it contains one disjoint pair.
Dehn–Sommerville \(h_3=h_2\) gives \(f_2=4f_1-10f_0+20\), hence
\[
                \binom m3-4\binom m2+10m-20=l(m-6).
\]
At \(m=9\) this requires \(3l=10\), impossible. For \(m=7\)
one gets \(l=1\), giving \(\Delta^4\times\Delta^1\) by the
two-simplex-factor description.

Suppose \(m=8\), so \(l=2\). By the
[Gale description](compact_angular_surplus.md#three-extra-facets)
the minimal missing sets are \(k\) consecutive runs among \(2k+1\)
nonempty runs. A missing pair forces \(k\le2\). For \(k=2\) the
two disjoint missing pairs use four singleton runs among five.
Those four include three consecutive singletons, violating the
matching. Thus \(k=1\) and
\[
                    X=\Delta^3\times\Delta^1\times\Delta^1
\]
combinatorially. Write \(D\) for the four walls of the first factor,
and \(A,A'\) and \(B,B'\) for the two pairs of opposite ends.
Use unit outward normals in the six-dimensional space of \(X\).
The diagram \(D\) is Lannér. Any proper subset of \(D\) meets
simultaneously with either member of each pair.

## Two contact sites

Every nonzero bond from an end to \(D\) or to the other pair is
simple by the endpoint restriction. Call an end attached if it has
a bond to \(D\). Each pair has an attached member, since its Lorentz
plane cannot be perpendicular to the indefinite span of \(D\).
Similarly there is at least one bond between the two pairs.

For \(i\in D\) let \(d_D(i)\) be the largest inverse diagonal at \(i\)
on a proper subset. By the [four-node calculation](compact_angular_surplus.md#two-small-gram-calculations)
it is at least two, and a contact requires \(d_D(i)<4\). Two ends
from different pairs cannot both touch \(i\). Keeping only their
two bonds to \(i\) on a maximizing subset would require
\(2d_D(i)/4<1\) by the Schur complement. Deleting bonds preserves
positive definiteness by testing on absolute values.

There must therefore be two distinct eligible sites \(i,j\).
The following short check gives all possibilities. Two heavy bonds
cannot be adjacent, since such a triple would be nonspherical.
A diagram with only simple bonds is spherical or affine. A tree
with only simple and double bonds cannot be Lannér by the
[path and fork test](compact_angular_omitted.md#two-elementary-diagram-facts).
On a four-cycle the endpoints of each heavy bond have centred triples
with inverse diagonal at least four. Thus only one heavy bond is
possible there. In a tree containing a five, both endpoints of the
five have diagonal above four in a connected triple containing it.
If a second heavy bond occurs, the path has labels \(5,3,4\) or
\(5,3,5\). The internal endpoint of the second heavy bond also
fails the centred triple test. A path \(5,3,3\) is spherical.
We are left with exactly the following possibilities, each with
only the two nodes off the heavy bond eligible.

* A cycle with one four or one five.
* The path \(3,5,3\).
* The star with labels \(5,3,3\).

Relabel to make \(A,B\) attached. Every attachment in the first
pair is to \(i\) alone, and in the second pair to \(j\) alone.
In the cases with a five, \(d_D(i),d_D(j)\ge3\) since both sites
belong to \(H_3\) triples with least inverse diagonal
\((5+\sqrt5)/2\). An attached end then has no bond at all to
the other pair. On a maximizing proper subset such a bond would
leave a pivot at most \(1-3/4-1/4=0\) at the attached end.
On the cycle with one four, \(i,j\) are adjacent, so a bond between
two attached ends would make a nonspherical cycle on a meeting set.
In all cases two attached ends from different pairs are orthogonal.

## The two-dimensional calculation

The orthogonal complement of \(D\) in the section space is a
positive plane. Write \(\alpha,\alpha',\beta,\beta'\) for the
projections of the four ends to this plane. For \(C=G_D^{-1}\) put
\[
              g=-C_{ii}/4=-C_{jj}/4,\qquad q=-C_{ij}/4 .
\]
An attached projection has squared length \(1+g\), an unattached
one has squared length one. Attached projections across the two
pairs have product \(q\), by subtracting the inner product on
\(\operatorname{span}D\). All other cross products are zero or
\(-1/2\). When one member of a disjoint pair is unattached, their
projected product is strictly below \(-1\).

Here are the constants. Let \(c\) be the heavy cosine,
\(r=1/[4(1-c^2)]\), \(u=1-r\). Eliminating the heavy edge leaves
the matrix with diagonals \(u\) and off-diagonal \(-v\), where
\[
 v=\begin{cases}
        cr+1/2 &\text{on a cycle},\\
        cr &\text{on the path},\\
        r &\text{on the star}.
    \end{cases}
 \qquad
      g=\frac{u}{4(v^2-u^2)},\qquad q=\frac{v}{4(v^2-u^2)} .
\]
Indeed each site has one simple bond to a heavy endpoint, the
same endpoint for the star and different ones otherwise.
For a five, \(c=(1+\sqrt5)/4,\ u=(5-\sqrt5)/10\).
Thus \(0<u<28/100\) and \(v\ge cr>58/100\), by
\(2.23<\sqrt5<2.24\) and \(cr=(5+3\sqrt5)/20\).
Consequently \(3u<4(v^2-u^2)\). For the cycle with one four,
\[
      g=\frac1{1+2\sqrt2},\qquad
      q=\frac{2+\sqrt2}{2+4\sqrt2},\qquad
      \frac{2q}{1+g}=\frac1{\sqrt2}.
\]
In particular \(0<g<1/3\) in all cases.

If \(A',B'\) are unattached and joined by a simple bond, then
\(\alpha',\beta'\) are unit vectors of product \(-1/2\).
The two products of \(\alpha\) with them are respectively below
\(-1\) and nonpositive. The inverse of their Gram has diagonal
\(4/3\) and positive off-diagonal, forcing
\(\|\alpha\|^2>4/3\), impossible. This disposes of every case
with a five, since there the required cross bond could only join
two unattached ends.

For the cycle with one four we have \(0<q<1/2\). If \(A',B'\)
are both unattached and orthogonal, expand
\[
    q=(\alpha\cdot\alpha')(\beta\cdot\alpha')
       +(\alpha\cdot\beta')(\beta\cdot\beta').
\]
The right side is zero or strictly above \(1/2\). If all four
ends are attached, no cross bond is possible. The only remaining
case up to exchange has \(A,A',B\) attached and \(B'\) unattached.
The vectors \(\alpha,\alpha'\) are distinct because they have
identical components on \(\operatorname{span}D\) before projection
and represent distinct walls. Both have product \(q\) with
\(\beta\) and the same length. Their components perpendicular to
\(\beta\) in the plane are therefore opposite, giving
\[
                \alpha+\alpha'=\frac{2q}{1+g}\beta .
\]
Taking the negative product with \(\beta'\) yields a sum in
\(\{0,1/2,1\}\). Yet its value is
\(-(\beta\cdot\beta')/\sqrt2\), strictly above \(1/\sqrt2\)
and at most \(\sqrt{(1+g)/2}<1\). This last contradiction
excludes eight sides and proves the proposed lemma.
