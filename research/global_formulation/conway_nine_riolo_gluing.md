# Cutting and gluing the compact twelve-wall deformation

Let \(P(k)\), \(9/10<k<1\), be the compact nine-polytope obtained
by deforming the one-cusped Conway face. Its dihedral angles consist
of 54 right angles, eight angles \(\pi/3\), and the exceptional
angle \(\theta=\arccos(\sqrt{k}/2)\) between facets 2 and 3.
The other facets relevant to the following calculations are 9 and
11, both orthogonal to 3 and meeting 2 at \(\pi/3\).
[Compactness, full Gram matrix and actual facet incidences](conway_one_angle_motion.md)

Martelli and Riolo close a singular ridge in dimension four by
assembling six copies at the parameter where its dihedral angle is
\(\pi/3\). Their construction also uses a smaller chamber obtained
using symmetry. Twelve ideal vertices persist in their deforming
four-polytope at every positive parameter. Lee, Marquis and Riolo
obtain a closed manifold in a different construction by using a
convex projective deformation. The following tests concern
the hyperbolic metric of \(P(k)\).
[Martelli–Riolo, §§3.2, 3.5 and 5](https://msp.org/gt/2018/22-3/gt-v22-n3-p09-p.pdf) · [Six-piece ridge gluing](https://msp.org/gt/2018/22-3/gt-v22-n3-p09-p.pdf#page=57) · [Lee–Marquis–Riolo](https://arxiv.org/abs/1910.11649)

## Any number of whole compact pieces

Take a finite face-to-face assembly of any of the \(P(k)\), allowing
different parameters and arbitrary compatible identifications. At a
generic point of an exceptional ridge the transverse sectors must fill
\(2\pi\) in the interior, \(\pi\) at a smooth boundary point, or
\(\pi/m\), \(m\ge2\), at a Coxeter boundary ridge. A sector from
any piece there has angle \(\pi/3,\pi/2,\theta\) or a straight
angle. Every exceptional sector has
\[
              0<\theta-\pi/3<\pi/36 .
\]
Indeed \(\cos\theta>3/\sqrt{40}\), while concavity gives
\(\cos(\pi/3+\pi/36)<1/2-\sqrt3\pi/72<3/\sqrt{40}\).
At most five exceptional sectors can fit around the point. Their total,
including the regular sectors, is an integer multiple of \(\pi/6\)
plus a strictly positive correction below \(\pi/6\). It cannot be
\(\pi\), \(2\pi\), or \(\pi/2\). All other possible Coxeter boundary
angles are already at most \(\pi/3\). Thus no finite assembly of these
whole compact pieces gives a Coxeter polytope. The same local argument
allows auxiliary pieces whose sector angles there are all nonnegative
integer multiples of \(\pi/6\).

## A new mirror through the exceptional ridge

Write \(e_i\) for the outward unit normals. A hyperplane containing
the entire exceptional ridge and strictly dividing its transverse wedge
has a normal in \(\mathrm{span}(e_2,e_3)\). Orient it outward on the
piece containing the old facet 2. If its interior angle with that
facet is \(\alpha\in(0,\theta)\), its normal is
\[
       u=\frac{\sin\alpha\,e_3-\sin(\theta-\alpha)e_2}{\sin\theta}.
\]
At the intersection with wall 9 its pairing is
\[
       (u,e_9)=\frac{\sin(\theta-\alpha)}{2\sin\theta}
                           \ \in (0,1/2).
\]
One half therefore has an obtuse ridge. The other half, with normal
\(-u\), has a ridge angle strictly between \(\pi/3\) and \(\pi/2\).
These are actual ridges. The original triple \(\{2,3,9\}\) is
spherical, so the relative interior of their common face has exactly
those three active walls. There the three-normal tangent cone is linearly
equivalent to the positive octant. The cut through the \(2,3\) ridge
meets wall 9 in both cut pieces, independently of the coordinate
transverse to wall 9. Every individual new mirror in a fan of such
cuts gives the same obstruction on each of its two sides. In particular,
angular bisection does not produce a compact Coxeter half.

## Symmetry quotients

The unique exceptional edge in the Gram diagram distinguishes the
pair of walls 2 and 3. In the diagram of meeting angles other than
\(\pi/2\), wall 2 has degree three and wall 3 has degree one. Their
other two arms are identical four-node paths. The two further facets
are distinguished by which arm endpoint they face across an
ultraparallel pair. Thus any isometry preserving \(P(k)\) either
fixes every facet or interchanges these arms. A facet-fixing
isometry fixes a basis of ten outward normals and is the identity.
The arm exchange preserves the Gram matrix and is realized by a
Lorentz isometry preserving the chamber. On the independent basis
of the nine path normals and wall 3 it makes four transpositions.
Its fixed subspace has codimension four. Consequently this symmetry
does not cut out a fundamental chamber by a hyperplane reflection.

## Changing the incidence by two face cuts

Starting from the 26 finite vertices, the first truncation can cut
any of 2,030 faces of codimension at least two. Across two successive
cuts, 6,127,332 ordered choices leave a minimal nonface of size above
five. Another 112,378 have the forbidden disjoint pair of minimal
nonfaces tested by the checker. The remaining 18,760 choices, in ten
representatives under the permutations used in the search, pass these
two tests. No Gram realization follows from them. The separate
seventeen-wall construction changes the ridge incidence and realizes
all its wall pairings.
[Two-cut counts and surviving representatives](../../results/conway_nine_two_face_cuts_20261225.json) · [Realized ridge and facet](conway_bugaenko_ridge_and_facet.md)
