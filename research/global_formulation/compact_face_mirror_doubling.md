# Compact Coxeter faces under mirror doubling

Let \(H\) be a hyperbolic hyperplane, let \(r\) be reflection in \(H\),
and let \(P\) be a convex hyperbolic polyhedron on one side of \(H\).
Suppose its mirror double \(D=P\cup r(P)\) is convex, so \(P\) is the
intersection of \(D\) with its original closed halfspace. For a Coxeter
parent a sufficient condition for a Coxeter double is that \(H\) supports
a facet with all incident dihedral angles of the form \(\pi/(2m)\).
[Allcock, definition of a doubling wall and Lemma 1.3](https://web.ma.utexas.edu/users/allcock/research/doubling.pdf)

**Lemma.** If \(D\) has a compact \(k\)-dimensional face \(F\) that is
Coxeter with its intrinsic metric, for \(k\ge2\), then \(P\) has a
compact intrinsically Coxeter face of dimension \(k\).

**Proof.** Work in the projective ball model so that an exposing
supporting hyperplane of a proper face restricts to either half. If
\(F\) lies in one closed halfspace, it is contained in the corresponding
copy of \(P\). Its exposing hyperplane cuts that copy in precisely \(F\),
so it remains a face with its given metric. This includes a face lying
entirely in \(H\). Reflect back to \(P\) if necessary.

Suppose \(F\) has points in both open halfspaces. There are points of
its relative interior on both sides, and hence a relative interior point
\(p\) on \(H\). The isometry \(r\) fixes \(p\) and preserves \(D\).
Since \(F\) is the unique face of \(D\) having \(p\) in its relative
interior, \(r(F)=F\). In the intrinsic hyperbolic span of \(F\), the
restriction of \(r\) is reflection in
\(J=H\cap\operatorname{span}_{\mathbb H}F\). Indeed \(J\) has
codimension one there, is fixed pointwise and the restriction exchanges
its sides. Thus \(B=F\cap P\) is a compact \(k\)-polytope with a new
facet on \(J\). Restricting the same exposing hyperplane to \(P\)
shows that \(B\) is a face of \(P\).

Every ridge of \(B\) away from the cutting plane keeps its angle in
\(F\). Consider a ridge on the new facet, and take a small transverse
two-dimensional tangent plane at a relative interior point of the ridge.
The tangent sector of \(F\) there is symmetric about the line of \(J\).
If the point lies in the interior of a facet of \(F\), this sector is a
halfplane and the half-sector angle is \(\pi/2\). If it lies in a ridge
of \(F\), the sector has angle \(\pi/m\) and the half-sector has angle
\(\pi/(2m)\). These exhaust the cases because a ridge of \(B\) has
dimension \(k-2\) and lies in the boundary of \(F\) as well as on
\(J\). Every ridge angle of \(B\) is therefore a Coxeter angle.

If the whole polyhedron is counted as a face, the same argument applies
with \(F=D\) and \(B=P\), without an exposing hyperplane. This
completes the proof.

**Consequence.** If a parent has no compact intrinsically Coxeter
\(k\)-face, all its descendants obtained by finitely many convex mirror
doublings have that same property. One may also take faces between
doublings, since a face of a face is a face of the original polyhedron.
For \(k=9\) this applies to the
[higher-dimensional chambers checked here](compact_nine_ambient_faces.md).
The reflection symmetry of the glued chamber is essential to the
half-angle step. A gluing of two distinct pieces can have a seam angle
equal to the sum of two different angles.

## Angle orders in asymmetric assemblies

Consider a finite face-to-face assembly of hyperbolic pieces into a
convex polytope. Suppose that at a generic point of a boundary ridge
the incident pieces contribute transverse wedges of interior angles
\(\theta_1,\ldots,\theta_s>0\), with
\(\cos^2\theta_j\in\mathbb Q\) for every \(j\). This rationality
holds for a ridge of any piece whose wall normals have a rational
unnormalized Gram matrix. If the assembled ridge has Coxeter angle
\(\Theta=\sum_j\theta_j=\pi/m\), then
\[
m\in\{2,3,4,6\}.
\]

Indeed \(c_j=\cos(2\theta_j)\) is rational. Put
\(s_j=\sqrt{1-c_j^2}\). Each constituent angle is at most
\(\Theta\le\pi/2\), so \(s_j=\sin(2\theta_j)\).
A piece contributing a smooth halfplane of angle \(\pi\) cannot
occur at such a point. In the multiquadratic extension obtained by
adjoining \(i\) and all \(s_j\), the product of
\(c_j+i s_j\) equals \(\exp(2i\Theta)\). Each conjugate of
\(\cos(2\Theta)\) is thus of the form
\(\cos(2\sum_j\varepsilon_j\theta_j)\) with
\(\varepsilon_j\in\{-1,1\}\). Since
\(2|\sum_j\varepsilon_j\theta_j|\le 2\Theta\le\pi\), every
conjugate is at least \(\cos(2\Theta)\).

On the other hand, \(\cos(2\pi/m)\) is the largest conjugate of
that cyclotomic value: its conjugates have the form
\(\cos(2\pi a/m)\) with \(a\) coprime to \(m\). The physical
value must therefore equal all its conjugates and be rational. Twice
the value is an algebraic integer between \(-2\) and \(2\), with
the right endpoint excluded for finite \(m\ge2\). Its possible
integer values \(-2,-1,0,1\) give precisely the four listed orders.
This restricts angles at assembled boundary ridges. Products between
disjoint facet normals depend on distances, to which the argument
does not apply.
