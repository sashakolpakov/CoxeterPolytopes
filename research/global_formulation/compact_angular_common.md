# One set of retained marks on both sides of an edge

Use the [two lists of branches](compact_angular_strips.md)
for the ends of an edge on no triangle, with exchanged walls
\(i,h\) meeting at a finite label. A branch is a whole component
of the retaining walls, meeting \(i\) or \(h\) or both at one
node apiece. The old rooted component is \(T,i\) and the new
one \(U,h\). The chosen minimal empty intersection \(K\)
contains \(i,h\) and at most three other nodes. The following
calculation makes two further checks at each partial matching.
The comparison in the parent still applies. Dotted exchanges
are unrestricted here.

## The same marks

Every retained component of \(K-\{i,h\}\) has a contact to at
least one exchanged node, since \(K\) is connected. Thus it lies
on one of the branches. Embed a union of such components in one
branch, preserving all its labels and all its contacts and
noncontacts with the two ends. An arbitrary dihedral label
of at least five allows all corresponding symbols. Two branches
may use disjoint unions. Keep the possible covered subsets as a
set of at most eight masks. Require coverage of the full subset.
This admits all actual embeddings, including two disconnected
parts that occur in the same branch.

An unmatched branch of \(U-h\) has no contact with \(i\), so
it is a *whole additional component* at the old vertex. This
remains true with the two ends interchanged. For each spherical
type retain the minimum required multiplicity of these extra
components over all the surviving partial matchings. There
may be any other components outside the two lists.

## Strictness under deletion

Write \(C\) for the inverse Gram of the retaining walls,
\(u,v\) for their contacts with \(i,h\) (negatives of products),
and \(\mu=-n_i\cdot n_h\). Put
\[
 A=1-u^\top C u,\qquad B=1-v^\top C v,\qquad
 q=\mu+u^\top C v .
\]
After deleting a retaining node \(r\), put
\(s=(Cu)_r,\ t=(Cv)_r,\ d=C_{rr}\). The two remaining
normals after projection have Gram
\[
 \begin{pmatrix}
  A+s^2/d & -q+st/d\\
  -q+st/d & B+t^2/d
 \end{pmatrix}.
\]
By [maximality of the group](compact_angular_intersection.md)
the deletion still has a negative eigenvalue. Thus
\[
              (q-st/d)^2>(A+s^2/d)(B+t^2/d).                \tag{1}
\]
The increments at \(r\) use only the contacts on its branch.

For this test increase a pooled contact of an exchanged node
in a dihedral to one. Increase an exchanged label at least
seven to cosine one as well. Proper endpoint Grams are then
positive semidefinite, since an increased dihedral is an
isolated pair within its endpoint. The two projected diagonals
after any retaining deletion remain nonnegative, and can only
decrease. The negative mixed product can only increase by
inverse positivity. Thus the enlarged data must still satisfy
(1). Branches themselves have labels at most five as they
belong to larger spherical components.

## A rational separation from equality

Let \(m\le10\) be the size of the enlarged Gram after deletion.
Twice this Gram has algebraic integer entries in
\(\mathbb Q(\sqrt2,\sqrt3,\sqrt5)\), and the absolute value of
each entry in every conjugate is at most two. Thus every
conjugate of its determinant has absolute value at most
\(m!2^m<2^{32}\). A nonzero determinant has nonzero integral
norm, so its absolute value in the chosen embedding exceeds
\(2^{-224}\). The cleared retaining determinant is positive
and at most one by Hadamard. Dividing by it and by \(2^m\)
shows that the difference in (1) must be at least \(2^{-236}\).

The program rounds \(A,B\) down and replaces negative lower
bounds by zero. It rounds the three deletion increments down
and \(q\) up. With these one-sided bounds, (1) implies the
upper endpoint of \(q\) lies above each lower threshold
\[
             st/d+\sqrt{(A+s^2/d)(B+t^2/d)+2^{-236}} .
\]
Use the least point of the grid \(2^{-296}\mathbb Z\)
at or above this threshold. The upper endpoint of \(q\) is
itself on the same grid. The recurrence needs the largest
threshold only. It records the used rank, possible masks,
interval for the mixed sum, this threshold and multiplicities
saved by matching. It never prescribes a vertex forest.
Finally use the original endpoint inverse diagonals to enclose
\(\cosh^2 L\) and intersect with the parent enclosure.
