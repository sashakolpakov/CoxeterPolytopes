# Long-tip labels in a fifteen-facet chamber with a held \(E_8\) edge

Suppose a compact hyperbolic Coxeter nine-polytope has an edge retained
by an \(E_8\) diagram, with the two singleton end walls \(n,n'\)
perpendicular to that diagram. At the \(n\) end take the opposite wall
\(w\) on releasing the long tip \(\ell\) of \(E_8\). Write \(s\) for the
neighbor of \(\ell\), \(t\) for its next old neighbor along the stem,
\(R=E_8-\{\ell\}=E_7\), and \(Q=E_8-\{\ell,s\}=E_6\).

**Claim.** A finite opening of label \(m\ge6\) requires at least sixteen
original facets. A finite opening of *any* label whose wall \(w\) is
attached to \(R\) also requires at least sixteen. With fifteen facets,
the only remaining finite opening has label five and has \(w\perp R\).
There is no hypothesis on the length of the held edge or on which
vertex maximizes a distance.

## The seven-dimensional section

For finite \(m\ge4\) let \(F=P(\ell,w)\). The elliptic diagram \(I_2(m)\)
has no \(A_n\) or \(D_5\) component, so \(F\) is a compact Coxeter
seven-polytope. Each original facet other than \(\ell,w\) either cuts
one side of \(F\) or misses \(F\). It cuts a side precisely when its
normal with \(\ell,w\) spans a spherical diagram. Two side walls
perpendicular to both retainers keep their original angle. When \(m\ge6\),
only perpendicular walls can cut a side, since a finite diagram of rank
at least three has no such bond in a connected component.
[Felikson–Tumarkin, Propositions 1.10–1.11 and Corollary 1.1](https://arxiv.org/html/math/0510238#S1)

Every compact Coxeter seven-polytope has at least eleven facets. The
simplex and \(d+2\) classifications exclude eight and nine. The \(d+3\)
classification excludes ten in dimension seven. Equality at eleven gives
Bugaenko's unique diagram. [Small facet classifications](https://arxiv.org/pdf/2201.03437#page=39) ·
[Tumarkin, Lemma 4.2](https://arxiv.org/pdf/math/0406226#page=14) ·
[Felikson–Tumarkin, Theorem 3 and Figure 7](https://arxiv.org/html/math/0510238#S6)

That eleven-node diagram has exactly one induced \(E_6\) and no
induced \(E_6+A_1\). In the numbering of the independent CoxIter input,
its nonorthogonal pairs are

| Label | Pairs |
|---|---|
| 3 | \(23,34,45,56,48,(2,10),(6,11)\) |
| 4 | \((9,10),(9,11)\) |
| 5 | \(12,67\) |
| Dotted | \(89,(10,11)\) |

Here \(23\) denotes the unordered pair \(2,3\). Node \(4\) is the only
one with three simple neighbors. The simple arms of lengths \(2,2,1\)
therefore force the nodes \(2,3,4,5,6,8\). Each of the five remaining
nodes contacts this \(E_6\). Nodes \(1,7,9,10,11\) contact \(2,6,8,2,6\),
respectively. Thus a compact Coxeter seven-polytope containing a
spherical \(E_6+A_1\) has at least twelve facets. The same lower bound
holds if it contains an ordinary bond of label ten. [Published Figure 7](https://arxiv.org/html/math/0510238v2/p7.png) ·
[Independent CoxIter input, pinned revision](https://github.com/rgugliel/CoxIter/blob/b800be48d8240fbabd2d1c9542e61054584ad7fe/graphs/cocompact/7-Bugaenko.coxiter)

## Counting the walls that miss the section

The vertex across the released axis retains \(R,n\). The finite
extensions of \(E_7\) give two possibilities. Either \(w\perp R\), or
\(w\) has a single simple bond to \(s\), giving another \(E_8\) with
\(w\) as long tip. In particular \(Q\perp\{\ell,w\}\) in both cases.
At least one of \(n,n'\) has nonzero contact with \(w\). Indeed the
projection of \(w\) to the held edge's Lorentz plane is future timelike
and its normalization lies on the edge. Its two contacts cannot both
vanish since the endpoints are distinct. [Spherical replacements](compact_e8_first_masks.md) ·
[Two-ended edge calculation](compact_e8_two_end.md)

For \(m\ge6\), \(s\) misses \(F\) since it touches \(\ell\). Every
singleton with nonzero contact to \(w\) also misses \(F\). If both
singletons do, there are at least three missed walls and at least
\(2+3+11=16\) facets. If just one does, the other singleton cuts \(F\)
and with \(Q\) gives an unchanged \(E_6+A_1\). The two missed walls
and the twelve sides then give \(2+2+12=16\). This covers the entire
finite label tail.

Suppose now that \(w\) attaches to \(R\). Its finite label on \(\ell\)
is at least four. Label three gives an affine triangle on \(\ell,s,w\).
For label two there is an affine simply laced tree with two trivalent
nodes. Retain the path from \(s\) to the old hub, both \(\ell,w\) at
the \(s\) end and one node of each other old arm at the hub end.
It follows that \(s\) misses \(F\), since the triangle with labels
\(3,3,m\) is indefinite. The singleton \(n\) is perpendicular to
\(R+w\), as that connected \(E_8\) has no connected spherical extension.
The contact \(b'=-n'\cdot w\) is positive, and is the sole contact of
\(n'\) to this alternate \(E_8\), at its long tip. The existing
\(E_8\) exterior-wall estimate gives \(4(b')^2\ge4\cos^2(\pi/5)\).
Thus the determinant on \(\ell,w,n'\) is
\[
       1-\cos^2(\pi/m)-(b')^2
          \ \le\ 1-\tfrac12-\cos^2(\pi/5)<0.
\]
Consequently \(n'\) is a second missed wall. The perpendicular \(Q,n\)
still give an unchanged \(E_6+A_1\) in \(F\), including for finite
labels four and five where other side normals can project differently.
Again there are at least sixteen original facets.
[Exterior-wall estimate at an \(E_8\) component](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8)

Finally suppose \(w\perp R\). Its only old \(E_8\) contact then has
square cost \(4\cos^2(\pi/m)\). That same exterior-wall estimate
requires \(m\ge5\). For the residual label five, \(s\) cuts \(F\)
with the \(H_3\) extension, while \(t\perp\ell,w\). On normalizing
the projection of \(s\) their new cosine is
\[
 \frac{1}{2\sqrt{1-1/[4(1-\cos^2(\pi/5))]}}=\cos(\pi/10).
\]
Equivalently these four walls form \(H_4\). Hence this remaining
seven-section has at least twelve sides. If \(P\) has fifteen facets,
at most one original facet misses the section apart from the two
retainers. The preceding count leaves this case and dotted openings
open. At a marked farthest vertex the separate dimension-nine
[pure label-five exclusion](compact_e8_first_masks.md) also forces a
nonzero bond to \(n\) in this remaining finite case.

## Exact input and replay

The local [numerical graph](../../data/known_examples/ft_compact_h7_11.coxiter)
is the 89-byte CoxIter input from the pinned revision above. The original
published Figure 7 PNG has SHA-256
\(\texttt{0021cd0d873940cb8aabd4e524794d523197aaf142935a963b5233fb7a654e5e}\).
The [checker](../../scripts/check_compact_e8_fifteen_facets.py) compares
a second positional transcription of that figure against the graph,
checks all 462 six-node subsets and all five remaining contacts, and
checks the finite rank-three determinant bounds and the projected
label ten over \(\mathbb Q(\sqrt5)\). Passing the optional local figure
path checks its exact byte digest. The literature classification and the
geometric lift are separate premises.
