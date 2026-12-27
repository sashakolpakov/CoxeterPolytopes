# Endpoints of disjoint pairs at fourteen facets

**Proposed lemma, pending independent review.** Let \(P\) be a compact
hyperbolic Coxeter nine-chamber with fourteen facets. Every facet with
a disjoint partner meets all its intersecting neighbours at angles
\(\pi/2\) or \(\pi/3\). The proof makes no arithmetic assumption.
It leaves open the configuration with two disjoint pairs and all
labels four and five supported on the other ten facets.

Use [Burcroff, Lemma 10.10, p. 42](https://arxiv.org/pdf/2201.03437#page=42)
for the absence of minimal missing triples and labels at least six.
A compact Coxeter seven-polytope with at most eleven sides must
have eleven. For ten use [Tumarkin, Lemma 4.2](https://arxiv.org/pdf/math/0406226#page=14).
Eight would give a forbidden simplex. Nine would require a product
of simplices of dimensions four and three, excluded by the
[whole-chamber product argument](compact_angular_surplus.md#the-incompatible-pairs). We will only use the following
part of its classification. By
[Felikson–Tumarkin, Lemma 6.5, p. 29](https://arxiv.org/pdf/math/0510238#page=29)
there is an \(H_4\) or \(F_4\), and
[Lemma 6.8, p. 33](https://arxiv.org/pdf/math/0510238#page=33)
excludes \(F_4\). By
[Lemma 6.7, p. 31](https://arxiv.org/pdf/math/0510238#page=31)
each \(H_4\) has three neighbours. These results concern the
seven-dimensional Coxeter chamber itself. We check the passage back
to the original walls below.

## Lifting an \(H_4\) block

Write \(A,A'\) for a disjoint pair. Suppose \(A\) has a bond of
label \(m=4\) or \(5\) with \(U\). Use unit outward normals.
The seven-face \(G=A\cap U\) has at most eleven sides since \(A'\)
is lost. The following calculation also proves \(G\) is Coxeter.

Every wall giving a side of \(G\) either is perpendicular to both
retainers or attaches simply to exactly one, by the spherical triples
containing the \(m\)-bond. Call the latter walls attached. Set
\[
        h=\cos(\pi/m),\qquad d=\frac1{4(1-h^2)},\qquad p=1-d .
\]
Projecting a side normal off the two retainers leaves squared norm
\(p\) for an attached wall and one otherwise. In the negative inner
product of two attached normals the projection adds \(d\) if they
attach on the same side and \(hd\) otherwise. It adds zero if either
wall is perpendicular to both. This follows by inverting the two by
two retainer Gram.

For \(m=4\), \(p=d=1/2\). A meeting pair with exactly one attached
wall has projected cosine zero or \(1/\sqrt2\). With two attached
walls it must have opposite attachments and zero original cosine,
giving \(1/\sqrt2\). For \(m=5\), \(p=(5-\sqrt5)/10\) and \(hd>p\).
Two attached walls cannot meet in \(G\). With exactly one attached
wall the only possible positive cosine for a meeting pair is
\(1/(2\sqrt p)=\cos(\pi/10)\). In these checks a meeting requires
the projected cosine strictly below one by compactness. All other
angles are unchanged.

Thus \(G\) is a compact Coxeter seven-polytope with exactly eleven
sides. The missing wall is precisely \(A'\). Take the \(H_4\) block
\(S\) in \(G\) given above. Each of its four nodes is incident to a
label three or five in that block, impossible for an attached node.
The block therefore lies perpendicular to \(A,U\), with its original
Gram. Each of its three neighbours in \(G\), including any joined by
a dotted edge, is a neighbour already in \(P\). Indeed projection
does not change its inner products with \(S\) before normalization.

## The five-dimensional prism

There is no connected spherical extension of \(H_4\). Hence the face
retaining \(S\) has exactly the original sides perpendicular to \(S\),
with their original Gram. It is a compact Coxeter five-polytope with
at most \(14-4-3=7\) sides. A six-sided one would be a compact
Coxeter five-simplex, contrary to the
[Lannér bound](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).
Consequently \(S\) has exactly the three neighbours already found.
In particular \(A'\) too is perpendicular to \(S\).

This simple five-polytope with seven sides is a product of two
simplices by the [two extra facets argument](compact_angular_surplus.md).
Since \(A,A'\) are disjoint, the factors are a segment with those
ends and a four-simplex. The remaining five walls form a Lannér
diagram \(M\) containing \(U\). Either end meets every proper
subset of \(M\). In particular the maximum \(d_M(U)\) of the inverse
diagonal at \(U\) on a proper subdiagram satisfies
\[
        h^2 d_M(U)<1 .
\]
Indeed keep just the bond from \(A\) to \(U\) before taking the
Schur complement, which preserves positive definiteness.
By the [five-node calculation](compact_angular_surplus.md#two-small-gram-calculations)
\(d_M(U)\ge8/5\), excluding \(m=5\). Thus \(h=1/\sqrt2\).
The only possible shapes with \(d_M(U)<2\) are given by the same
table. Its cycle is impossible, since the three-node path centred at
the eligible node has inverse diagonal two. The remaining shape is
the path \(5,3,3,3\) with \(U\) the end opposite the five.
Every other node has maximum inverse diagonal at least four.
Consequently both \(A,A'\) are perpendicular to
\(S'=M\setminus\{U\}\), another \(H_4\).

This first part applies at every disjoint pair. In particular **no
endpoint has a five-bond**. Write \(l=-A'\cdot U\). It lies in
\(\{0,1/2,h\}\), since \(A'\) meets \(U\) in the prism.

## Three neighbours cannot fit

The mutually orthogonal spans of \(S,S'\) and the Lorentz plane of
\(A,A'\) account for all ten coordinates. Put \(t=-A\cdot A'>1\).
For a unit wall \(C\) with \(a=-A\cdot C,\ b=-A'\cdot C\), inversion
of this last Gram gives
\[
 \|C_S\|^2+\|C_{S'}\|^2=1+f(a,b),\qquad
 f(a,b)=\frac{a^2+2tab+b^2}{t^2-1}.                              \tag{1}
\]
Here subscripts indicate orthogonal projections.

For an \(H_4\) numbered from its five-bond, the inverse Gram diagonals
are
\[
     8\phi^4,\quad 12\phi^4,\quad 4\phi^4(3-\phi),\quad 4\phi^2,
     \qquad \phi=(1+\sqrt5)/2 ,
\]
by the [path calculation](compact_angular_disjoint_child.md#three-vertices-and-a-midpoint).
Every inverse entry is positive. As all wall products are nonpositive,
a nonzero projection costs at least \(\phi^2\) in squared norm,
attained only by a single simple bond to the fourth node. This also
holds for dotted contacts. The wall \(U\) realizes this minimum on
\(S'\) and is perpendicular to \(S\), so \(f(h,l)=\phi\).

Now take any of the three neighbours \(C\) of \(S\). The pair graph
is a matching by the [fourteen-facet count](compact_angular_facet_transfer.md#nine-faces-and-the-overlap-of-two-small-facets).
Thus \(C\) meets \(A,A'\), and \(b\in\{0,1/2,h\}\). As a side of
\(G\) it meets \(A,U\) together, so \(a\in\{0,1/2\}\).
The required contact with \(S\) gives \(f(a,b)\ge\phi\).

If \(l\ge1/2\), symmetry and strict increase in each nonnegative
argument give \(f(a,b)\le f(1/2,h)\le f(h,l)\). Equality fixes
\(a=1/2,\ b=h,\ l=1/2\). Then \(C\) has exactly the minimum contact
on \(S\) and is perpendicular to \(S'\). All its projections are
fixed, allowing at most one such wall.

If \(l=0\), then \(t^2=1+1/(2\phi)\), so \(t=\phi/\sqrt2\).
When either argument vanishes, \(f(a,b)\ge\phi\) is possible only
at \((0,h)\), again allowing at most one wall. For \(a=1/2\) and
\(b=1/2,h\), respectively, (1) requires
\[
       1+\phi(1+\phi/\sqrt2)\in(4,5),\qquad
       2+5\phi/2\in(6,13/2).
\]
These intervals follow already from \(1.61<\phi<1.62\) and
\(1.41<\sqrt2<1.42\). Neither can occur. A bond to any of the first
three nodes in either block costs more than nine. At the fourth
node a simple bond costs \(\phi^2\), a double costs \(2\phi^2\),
and any stronger contact costs at least \(\phi^4>13/2\).
The only total strictly between four and \(13/2\) is therefore
\(2\phi^2\in(5,6)\). In both cases there is room for at most one
neighbour of \(S\), contradicting the required three.

This proves the endpoint restriction under the cited geometric inputs.
It assumes no special diagram or induced Coxeter property for a
seven-face retained by two endpoints with bond label two or three.
