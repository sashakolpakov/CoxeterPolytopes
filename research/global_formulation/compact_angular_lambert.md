# The two distances across a quadrilateral with three right angles

Consider a quadrilateral with no bonds between adjacent ambient
side walls. Its angles need not be right after projection.
At least one has positive cosine by the
[short path argument](compact_all_vertices.md#which-corners-have-positive-cosine).
Here is a test for there to be only one such corner. It uses
one marked spherical component at that corner and two independent
calculations on possible roots at the opposite sides.

## The plane identity

Let \(i,j\) be the sides at the positive corner and \(h,w\)
their respective opposites. Let \(R\) be the retaining walls.
Project the four normals off \(R\) and normalize. If the other
three angles are right, their Gram in the order \(i,j,h,w\) is
\[
    \begin{pmatrix}
    1&-k&-A&0\\
    -k&1&0&-B\\
    -A&0&1&0\\
    0&-B&0&1
    \end{pmatrix},
        \qquad A>1,\quad B>1 .
\]
Opposite sides have disjoint supporting lines, so \(A,B\)
are the hyperbolic cosines of the two distances. Clearing the
last two rows shows that the rank-three condition gives
\[
                  (A^2-1)(B^2-1)=k^2.                          \tag{1}
\]
The old spherical component \(T\) containing \(i,j\) determines
\(k\) exactly through its inverse Gram. A positive cosine and
the absence of a direct bond imply \(|T|\ge3\).

## Which components can meet the opposite side?

Call a component of \(R\) private to \(i\) if it is joined to
\(i\) and misses \(j\). The new wall \(h\) cannot touch any
component joined to \(j\). Otherwise the normalized projections
of \(h,j\) would have strictly negative product, by inverse
positivity within that component. Thus the component at \(h\)
in \(R+h\), after removing \(h\), has only two kinds of branches.
Each coincides with a private component of \(i\) or lies outside
\(T\). The same assertion holds for \(w,j\). Moreover \(h,w\)
cannot both touch any one component, as their projected product
is zero too. In particular the **sum** of the ranks needed
outside \(T\) by these two computations is at most \(n-|T|\).

Compute the possible \(A^2-1\) for each used rank. The old
component gives \(u\), the contacts of \(i\) with \(R\).
Take every spherical type and root for the component containing
\(h\) and form its contact list \(v\). Use partial matchings
with the private branches and all placements under their
automorphisms. This is the same
[addition of branch contributions](compact_angular_common.md)
as for an edge. With \(C=G_R^{-1}\), and
\(\mu=-n_i\cdot n_h\), one has
\[
 A^2-1=
 \frac{(\mu+u^\top C v)^2}
      {(1-u^\top C u)(1-v^\top C v)}-1 .
\]
Only the matched branches contribute to \(u^\top C v\).
Keep the whole label tail starting at seven for a pooled
dihedral contact, as well as for \(\mu\). For the strict
inequality \(A^2>1\) apply the [determinant separation](compact_angular_common.md)
after increasing both tail cosines to one. The number of
walls is at most \(n\le10\). A vanishing lower endpoint for
a denominator gives an infinite upper bound. If the ambient
walls are disjoint, allow every value above the lower estimate
obtained from \(\mu=1,\ v=0\) and no additional rank.

Repeat the calculation for \(B^2-1\). Pair the intervals
subject to the sum of the used ranks. The two ambient opposite
pairs cannot both be disjoint because they would span orthogonal
subspaces each containing a timelike vector. Require the product
interval to intersect the interval for \(k^2\). This covers
all possibilities for (1). Passing these tests does not imply
the existence of a chamber.

## A check and an angular estimate

With three nodes in a simple path and \(i,j\) its ends, one has
\(k=1/3\). A label eight opposite the first end and no further
contacts gives \(A^2=(2+\sqrt2)/3\). Equation (1) then requires
the square of the other ambient product to be
\((4+\sqrt2)/4>1\), allowed by the disjoint interval.
A label six in place of eight gives \(A^2=1\), which is excluded
when no additional rank is available.

For each number of retaining components take the minimum
positive cosine over the full corner family and the minimum
over the corners passing the three-right-angle test. With
two or more positive corners, one has cosine at least \(1/8\)
by the path bound, and a second has at least the first minimum.
With just one use the second minimum. This gives a lower bound
on the sum over the four corners, usable in the
[plane length comparison](compact_angular_speed.md).
